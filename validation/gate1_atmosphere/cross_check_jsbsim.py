"""Gate 1: cross-verification of yf23_physics USSA 1976 against JSBSim's standard atmosphere (code vs code).

JSBSim (pinned 1.3.3) works in English units and takes geometric altitude above sea level. Units are converted
with exact factors. JSBSim stores sea-level pressure as 2116.228 psf where 101325 Pa = 2116.2166 psf, a
5.4e-6 relative offset, so pressure and density are compared as ratios to their sea-level values.

Tolerances (set before running):
  T, a, P/P_SL, rho/rho_SL: 1e-6 relative. Both codes use the same model and the 1976 constants, but JSBSim
  converts them to English units with rounded factors (e.g. Earth radius 20855531.5 ft vs 6356766 m / 0.3048
  = 20855531.496 ft, 2e-10; R* in ft-lbf units) and integrates layer bases from those. Expected agreement
  ~1e-9 to 1e-7; 1e-6 is the bound above which we would investigate.
Finding (first run, 2026-12-09): raw differences up to 4.4e-5 (P, rho at 86 km) and 1.73e-6 (a). Hypothesis:
JSBSim uses a molar mass of air M = 28.9645 kg/kmol instead of the 1976 value 28.9644. Since ln(P/P0) is
proportional to g0 M / R*, that predicts P_ratio_JSB = P_ratio_ours^(28.9645/28.9644) and
a_JSB = a_ours sqrt(28.9644/28.9645). The test below checks the residual after that single correction
against the same 1e-6 tolerance; the raw differences are reported too.
Run from the repo root after gate1_atmosphere_table:
  .venv\\Scripts\\python.exe validation\\gate1_atmosphere\\cross_check_jsbsim.py
"""
import datetime
import json
import os
import platform
import subprocess
import sys

import jsbsim

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
TOL = 1e-6
FT = 0.3048
R_PER_K = 1.8

table = json.load(open(os.path.join(RES, "ussa1976_table.json")))
cols = table["columns"]
rows = [dict(zip(cols, r)) for r in table["rows"]]
ours_sl = next(r for r in rows if r["Z_m"] == 0.0)

fdm = jsbsim.FGFDMExec(None)
fdm.set_debug_level(0)
fdm.load_model("J3Cub")  # any model without file output: only the atmosphere is used
fdm.disable_output()


def jsb(z_m):
    fdm["ic/h-sl-ft"] = z_m / FT
    fdm.run_ic()
    return dict(T=fdm["atmosphere/T-R"] / R_PER_K, P=fdm["atmosphere/P-psf"], rho=fdm["atmosphere/rho-slugs_ft3"],
                a=fdm["atmosphere/a-fps"] * FT)


sl = jsb(0.0)
M_1976, M_JSB = 28.9644, 28.9645
worst = {"T": 0.0, "a": 0.0, "P_ratio": 0.0, "rho_ratio": 0.0}
raw = dict(worst)
where = {}
compared = 0
for r in rows:
    z = r["Z_m"]
    if z < 0.0:
        continue  # JSBSim's table starts at sea level
    j = jsb(z)
    Pr, rr = r["P_Pa"] / ours_sl["P_Pa"], r["rho_kg_m3"] / ours_sl["rho_kg_m3"]
    raw_d = {
        "T": abs(j["T"] - r["T_K"]) / r["T_K"],
        "a": abs(j["a"] - r["a_m_s"]) / r["a_m_s"],
        "P_ratio": abs(j["P"] / sl["P"] - Pr) / Pr,
        "rho_ratio": abs(j["rho"] / sl["rho"] - rr) / rr,
    }
    # Same model with JSBSim's M: P/P0 -> (P/P0)^q; rho/rho0 = (P/P0)(T0/T) -> scales the same way.
    q = M_JSB / M_1976
    Pq = Pr ** q
    d = {
        "T": raw_d["T"],
        "a": abs(j["a"] - r["a_m_s"] * (M_1976 / M_JSB) ** 0.5) / r["a_m_s"],
        "P_ratio": abs(j["P"] / sl["P"] - Pq) / Pq,
        "rho_ratio": abs(j["rho"] / sl["rho"] - rr * Pq / Pr) / (rr * Pq / Pr),
    }
    for k in d:
        raw[k] = max(raw[k], raw_d[k])
        if d[k] > worst[k]:
            worst[k], where[k] = d[k], z
    compared += 1

ok = all(v <= TOL for v in worst.values())
print(f"JSBSim {jsbsim.__version__}: {compared} altitudes from 0 to {rows[-1]['Z_m']:.0f} m")
for k, v in worst.items():
    print(f"  {k:<10} raw rel diff {raw[k]:.2e}   after the M correction {v:.2e} (at Z = {where.get(k, 0):.0f} m)")
print(f"  sea-level pressure offset (JSBSim 2116.228 psf vs 101325 Pa): {(sl['P'] * 4.4482216152605 / FT**2 - 101325) / 101325:.2e}")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
json.dump({
    "meta": {
        "git_commit": git("rev-parse", "HEAD"), "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(), "dependencies": {"python": platform.python_version(), "jsbsim": jsbsim.__version__},
        "method": "JSBSim FGStandardAtmosphere via ic/h-sl-ft (geometric); ratios to sea level for P and rho",
        "tolerances": {"rel": TOL}, "assumptions": ["R-023"], "evidence": "cross-verification (code vs code)",
        "units": "SI", "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "altitudes_compared": compared, "worst_raw_rel_diff": raw, "worst_rel_diff_after_M_correction": worst,
    "jsbsim_constants_differing": {"M_air_kg_kmol": M_JSB, "P_SL_psf": 2116.228}, "worst_at_Z_m": where, "pass": ok,
}, open(os.path.join(RES, "cross_check_jsbsim.json"), "w"), indent=2)
print("PASS" if ok else "FAIL", f"(tolerance {TOL:g} relative)")
sys.exit(0 if ok else 1)
