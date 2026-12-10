"""Gate 5: cross-verification of the compressible (Prandtl-Glauert-Goethert) vortex lattice against VSPAERO's
compressibility correction (code vs code, not validation).

VSPAERO does not converge with the mesh on this planform (REGISTER R-027), so absolute values are only a band check.
The Mach effect is compared as ratios on the same mesh, where much of each code's discretisation error cancels:
  R(M) = CL_alpha(M) / CL_alpha(0)   and   dx(M) = x_np(M) - x_np(0).
Criterion, stated before running: for M = 0.6 and 0.8, our Richardson-extrapolated R and dx (each extrapolated as a
ratio/difference on our own mesh ladder) lie inside VSPAERO's [min, max] over its 3x3 mesh sweep, widened by our U.
Same OpenVSP twin, reference values and alpha (0.5 deg) as validation/gate3_vlm/cross_check_vspaero.py.
Run from the repo root after gate5_compressible_report:
  .venv\\Scripts\\python.exe validation\\gate5_compressible\\cross_check_vspaero_mach.py
"""
import datetime
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
VSP_DIR = os.environ.get("OPENVSP_DIR") or os.path.join(os.environ["LOCALAPPDATA"], "Programs", "OpenVSP-3.57.1-win64")
VSPSCRIPT = os.path.join(VSP_DIR, "vspscript.exe")
P = {k: v["value"] for k, v in json.load(open(os.path.join(HERE, "..", "gate0_geometry", "results", "planform.json")))["values"].items()}
VSP3 = os.path.join(HERE, "..", "gate0_geometry", "results", "yf23_planform.vsp3")
ours_run = json.load(open(os.path.join(RES, "compressible.json")))
ALPHA = 0.5
MACHS = (0.0, 0.6, 0.8)
mac, x_ref = P["mac_m"], P["mac_le_x_m"] + 0.25 * P["mac_m"]

TEMPLATE = """
void D( string n, double v ) {{ array<double> a = {{ v }}; SetDoubleAnalysisInput( "VSPAEROSweep", n, a ); }}
void I( string n, int v ) {{ array<int> a = {{ v }}; SetIntAnalysisInput( "VSPAEROSweep", n, a ); }}
void main()
{{
    Print( "OUT_VERSION " + GetVSPVersion() );
    ReadVSPFile( "yf23_planform.vsp3" );
    string wid = FindGeoms()[0];
    SetParmVal( wid, "Tess_W", "Shape", {tess_w} );
    SetParmVal( wid, "SectTess_U", "XSec_1", {tess_u} );
    Update();
    SetAnalysisInputDefaults( "VSPAEROComputeGeometry" );
    ExecAnalysis( "VSPAEROComputeGeometry" );
    SetAnalysisInputDefaults( "VSPAEROSweep" );
    D( "AlphaStart", {alpha!r} ); I( "AlphaNpts", 1 ); D( "MachStart", {mach!r} ); I( "MachNpts", 1 ); I( "FixedWakeFlag", 1 );
    I( "RefFlag", 0 ); D( "Sref", {S!r} ); D( "bref", {b!r} ); D( "cref", {c!r} ); D( "Xcg", {x!r} );
    ExecAnalysis( "VSPAEROSweep" );
    string rid = FindLatestResultsID( "VSPAERO_Polar" );
    Print( "OUT CLi = " + formatFloat( GetDoubleResults( rid, "CLi" )[0], "", 0, 17 ) );
    Print( "OUT CMiy = " + formatFloat( GetDoubleResults( rid, "CMiy" )[0], "", 0, 17 ) );
    Print( "OUT Mach = " + formatFloat( GetDoubleResults( rid, "Mach" )[0], "", 0, 17 ) );
}}
"""


def richardson(f):
    d1, d2 = f[-2] - f[-3], f[-1] - f[-2]
    if d1 == 0 or d2 == 0 or d1 / d2 <= 0:
        return float("nan"), f[-1], max(abs(d1), abs(d2))
    p = math.log2(d1 / d2)
    ext = f[-1] + d2 / (2 ** p - 1)
    return p, ext, abs(f[-1] - ext)


MESHES = [(nc, ns) for nc in (8, 16, 32) for ns in (64, 128, 256)]
rows, version = [], "unknown"
with tempfile.TemporaryDirectory() as tmp:
    shutil.copy(VSP3, tmp)
    for nc, ns in MESHES:
        row = {"nc": nc, "ns": ns, "tess_w": 2 * nc + 1, "sect_tess_u": ns // 2 + 1}
        for M in MACHS:
            script = TEMPLATE.format(tess_w=2 * nc + 1, tess_u=ns // 2 + 1, alpha=ALPHA, mach=M, S=P["area_m2"],
                                     b=P["span_m"], c=mac, x=x_ref)
            open(os.path.join(tmp, "run.vspscript"), "w").write(script)
            run = subprocess.run([VSPSCRIPT, "-script", "run.vspscript"], capture_output=True, text=True, cwd=tmp)
            text = run.stdout + run.stderr
            vals = {m.group(1): float(m.group(2)) for m in re.finditer(r"OUT (\w+) = ([-0-9.eE+]+)", text)}
            version = (re.search(r"OUT_VERSION (.+)", text) or [None, version])[1].strip()
            if "CLi" not in vals:
                print(text[-3000:])
                sys.exit("VSPAERO run failed")
            s = math.sin(math.radians(ALPHA))
            CLa, Cma = vals["CLi"] / s, vals["CMiy"] / s
            row[f"M{M}"] = {"mach_reported": vals.get("Mach"), "CL_alpha": CLa, "x_np_m": x_ref - Cma / CLa * mac}
        for M in MACHS[1:]:
            row[f"M{M}"]["R"] = row[f"M{M}"]["CL_alpha"] / row["M0.0"]["CL_alpha"]
            row[f"M{M}"]["dx_np_m"] = row[f"M{M}"]["x_np_m"] - row["M0.0"]["x_np_m"]
        rows.append(row)
        print(f"VSPAERO {nc:2d}x{ns:<3d} CLa(0) {row['M0.0']['CL_alpha']:.5f}  "
              + "  ".join(f"M {M}: R {row[f'M{M}']['R']:.5f} dx {row[f'M{M}']['dx_np_m']:+.4f} m" for M in MACHS[1:]))

by_mach = {round(m["M"], 6): m for m in ours_run["yf23_trapezoid"]["mach"]}
m0 = by_mach[0.0]["meshes"]
summary, ok = {}, True
for M in MACHS[1:]:
    mm = by_mach[M]["meshes"]
    ours = {"R": richardson([a["CL_alpha"] / b["CL_alpha"] for a, b in zip(mm, m0)]),
            "dx_np_m": richardson([a["x_np_m"] - b["x_np_m"] for a, b in zip(mm, m0)])}
    for q, (p, ext, U) in ours.items():
        lo, hi = min(r[f"M{M}"][q] for r in rows), max(r[f"M{M}"][q] for r in rows)
        passed = lo - U <= ext <= hi + U
        ok = ok and passed
        summary[f"M{M}_{q}"] = {"ours": {"order": p, "extrapolated": ext, "U": U}, "vspaero_band": [lo, hi], "pass": passed}
        print(f"M {M} {q:<8} ours {ext:+.5f} (p {p:.2f}, U {U:.1e})  VSPAERO [{lo:+.5f}, {hi:+.5f}]: {'PASS' if passed else 'FAIL'}")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
out = {
    "meta": {
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(),
        "dependencies": {"python": platform.python_version(), "openvsp": version},
        "method": "VSPAERO VLM on yf23_planform.vsp3 at Mach 0, 0.6, 0.8 (its compressibility correction), fixed wake, "
                  "CLi and CMiy at 0.5 deg; 3x3 mesh sweep; Mach effect as same-mesh ratios",
        "criterion": "our Richardson-extrapolated R = CL_alpha(M)/CL_alpha(0) and dx_np = x_np(M) - x_np(0) inside "
                     "VSPAERO's [min, max] over the sweep, widened by our U (stated before running)",
        "assumptions": ["R-001", "R-002", "R-026", "R-027"],
        "evidence": "code vs code (cross-verification of the Mach effect); not validation",
        "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "vspaero": rows,
    "comparison": summary,
    "pass": ok,
}
json.dump(out, open(os.path.join(RES, "cross_check_vspaero_mach.json"), "w"), indent=2)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
