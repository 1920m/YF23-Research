"""Gate 3 figure: VLM mesh convergence, cross-checks against AeroSandbox and VSPAERO, YF-23 loading, Polhamus.
Run from the repo root after gate3_vlm_report and both cross-checks:
.venv\\Scripts\\python.exe validation\\gate3_vlm\\plot_vlm.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
load = lambda n: json.load(open(os.path.join(RES, n)))
conv, asb, vsp, pan = load("vlm_convergence.json"), load("cross_check_aerosandbox.json"), load(
    "cross_check_vspaero.json"), load("yf23_panels.json")
COL = {"rectangle_AR2": "#1f5fa8", "delta_AR1": "#c0392b", "delta_AR2": "#e67e22", "yf23_trapezoid": "#2e8b57"}
fig, ax = plt.subplots(1, 4, figsize=(19, 4.6), constrained_layout=True)

# (a) observed convergence: |CL_alpha - extrapolated| vs spanwise panel count
for name, rows in conv["cases"].items():
    ext = conv["extrapolated"][name]["CL_alpha"]["value"]
    ns = [r["ns"] for r in rows]
    ax[0].loglog(ns, [abs(r["CL_alpha"] - ext) / ext for r in rows], "o-", color=COL[name], label=name)
ns = [8, 128]
ax[0].loglog(ns, [0.1 * 8 / n for n in ns], "k--", lw=0.8, label="slope −1 (first order)")
ax[0].set_xlabel("spanwise panels ns (nc = ns/4)")
ax[0].set_ylabel("|CLα − Richardson value| / value")
ax[0].set_title("Mesh convergence of the lift slope")
ax[0].legend(fontsize=7)

# (b) YF-23 lift slope: three codes against mesh size
ours = conv["cases"]["yf23_trapezoid"]
ax[1].plot([1 / r["ns"] for r in ours], [r["CL_alpha"] for r in ours], "o-", color="#2e8b57", label="yf23_physics (rings)")
ax[1].plot([1 / r["ns"] for r in asb["aerosandbox"]], [r["CL_alpha"] for r in asb["aerosandbox"]], "s-", color="#1f5fa8",
           label="AeroSandbox (horseshoes)")
for nc, mk in ((8, "v"), (16, "^"), (32, "D")):
    pts = [r for r in vsp["vspaero"] if r["nc"] == nc]
    ax[1].plot([1 / r["ns"] for r in pts], [r["CL_alpha"] for r in pts], mk + ":", color="0.45", ms=5,
               label=f"VSPAERO, nc = {nc}")
e = conv["extrapolated"]["yf23_trapezoid"]["CL_alpha"]
ax[1].axhline(e["value"], color="#2e8b57", lw=0.8, ls="--")
ax[1].axhspan(e["value"] - e["U"], e["value"] + e["U"], color="#2e8b57", alpha=0.12, label="ours: Richardson ± U")
ax[1].set_xlim(left=0)
ax[1].set_xlabel("1 / ns")
ax[1].set_ylabel("CLα [1/rad]")
ax[1].set_title("YF-23 trapezoid: cross-check (wing alone)")
ax[1].legend(fontsize=7)

# (c) YF-23 pressure jump at 5 deg on the planform (G frame: x aft, y right) seen from above
polys = [[(c[1], c[0]) for c in p["corners_G"]] for p in pan["panels"]]
dcp = sorted(p["dCp"] for p in pan["panels"])
vmax = dcp[int(0.95 * len(dcp))]  # the leading-edge row is singular (1/sqrt(x)); clip at the 95th percentile
pc = PolyCollection(polys, array=[p["dCp"] for p in pan["panels"]], cmap="viridis", edgecolors="none")
pc.set_clim(0, vmax)
ax[2].add_collection(pc)
ax[2].autoscale()
ax[2].invert_yaxis()
ax[2].set_aspect("equal")
fig.colorbar(pc, ax=ax[2], shrink=0.8, label=f"ΔCp = Cp,lower − Cp,upper (clipped at {vmax:.2f})")
ax[2].set_xlabel("y [m]")
ax[2].set_ylabel("x from nose [m]")
ax[2].set_title(f"YF-23 trapezoid, α = 5°, CL = {pan['CL']:.3f} (16 × 64)")

# (d) Polhamus: potential and vortex lift
for name in ("delta_AR1", "yf23_trapezoid"):
    pol = conv["extrapolated"][name]["polhamus"]
    a = [r["alpha_deg"] for r in pol["curve"]]
    ax[3].plot(a, [r["CL_potential"] for r in pol["curve"]], "--", color=COL[name])
    ax[3].plot(a, [r["CL_polhamus"] for r in pol["curve"]], "-", color=COL[name],
               label=f"{name}: Kp {pol['Kp']:.2f}, Kv {pol['Kv']:.2f} (Λ {pol['le_sweep_deg']:.0f}°)")
ax[3].plot([], [], "k--", label="potential (attached) only")
ax[3].set_xlabel("α [deg]")
ax[3].set_ylabel("CL")
ax[3].set_title("Polhamus vortex lift (upper bound)")
ax[3].legend(fontsize=7)
for x in ax[[0, 1, 3]]:
    x.grid(alpha=0.3, which="both")
fig.suptitle("Gate 3: vortex-lattice method (yf23_physics) — numerically verified, cross-checked; experimentally unvalidated",
             fontsize=11)
fig.savefig(os.path.join(RES, "vlm.png"), dpi=120)
print("wrote", os.path.join(RES, "vlm.png"))
