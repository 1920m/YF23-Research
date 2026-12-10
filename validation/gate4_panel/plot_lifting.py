"""Gate 4 part 2 figure: lifting wing (AR 6 rectangle, NACA 00tt) with the Kutta wake. Run from the repo root after
gate4_lifting_report:  .venv\\Scripts\\python.exe validation\\gate4_panel\\plot_lifting.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
d = json.load(open(os.path.join(RES, "lifting_wing.json")))
BLUE, RED, GREY = "#1f5fa8", "#c0392b", "#555555"
fig, ax = plt.subplots(1, 4, figsize=(21, 4.9), constrained_layout=True)

# (a) convergence for t/c = 0.12: chordwise ladder (ns = 16) and spanwise ladder (nc = 24) against 1/n
ex = d["extrapolated"]["0.12"]
ch, spn = d["chordwise"]["0.12"], [d["chordwise"]["0.12"][0]] + d["spanwise"]["0.12"]
for key, ls, lab in (("CLa_T", "-", "Trefftz"), ("CLa_p", "--", "surface pressure")):
    ax[0].plot([1 / r["nc"] for r in ch], [r[key] for r in ch], "o" + ls, color=BLUE, label=f"{lab}: chordwise, n = n_c (n_s = 16)")
    ax[0].plot([1 / r["ns"] for r in spn], [r[key] for r in spn], "s" + ls, color=RED, label=f"{lab}: spanwise, n = n_s (n_c = 24)")
    v, U = ex[key]["value"], ex[key]["U"]
    ax[0].errorbar([0], [v], yerr=[U], fmt="D" if key == "CLa_T" else "v", color="k", capsize=3,
                   label=f"{lab}: both extrapolated, {v:.3f} ± {U:.3f}")
ax[0].set_xlabel("1 / n (panels per surface chordwise, or spanwise strips)")
ax[0].set_ylabel("lift slope CL_α (1/rad)")
ax[0].set_xlim(left=-0.003)
ax[0].set_title("(a) Mesh convergence, NACA 0012, AR 6")
ax[0].legend(fontsize=7)

# (b) thickness effect and the thin-wing limit against the vortex lattice
pts = d["thin_limit"]["points"]
t = np.array([p["t"] for p in pts])
for key, mk, col, lab in (("CLa_T", "o", BLUE, "panel, Trefftz"), ("CLa_p", "s", RED, "panel, surface pressure")):
    y, U = np.array([p[key] for p in pts]), np.array([p["U_" + key] for p in pts])
    ax[1].errorbar(t + (0.0015 if key == "CLa_p" else 0), y, yerr=U, fmt=mk, color=col, capsize=3, label=lab)
    c = np.polyfit(t, y, 2)
    tt = np.linspace(0, 0.125, 50)
    ax[1].plot(tt, np.polyval(c, tt), ":", color=col, lw=1)
vl = d["thin_limit"]["vortex_lattice_CLa"]
ax[1].errorbar([0], [vl["value"]], yerr=[vl["U"]], fmt="D", color="k", capsize=3,
               label=f"vortex lattice (Gate 3, zero thickness) {vl['value']:.3f} ± {vl['U']:.3f}")
tl = d["thin_limit"]["CLa_T"]
ax[1].errorbar([-0.002], [tl["value"]], yerr=[tl["U"]], fmt="o", mfc="none", color=BLUE, capsize=3,
               label=f"panel extrapolated to t = 0: {tl['value']:.2f} ± {tl['U']:.2f}")
ax[1].set_xlabel("thickness t/c")
ax[1].set_ylabel("CL_α (1/rad), mesh-extrapolated")
ax[1].set_title("(b) Thickness raises the lift slope; thin limit")
ax[1].legend(fontsize=7)

# (c) span loading per radian: thick panel wing vs thin vortex lattice
pl, vlm = d["detail_t012_48x64"]["span_loading"], d["vortex_lattice_span_loading"]
ax[2].plot([p["y"] for p in vlm], [p["cl_c_over_cref_per_rad"] for p in vlm], "-", color=GREY, lw=1.5,
           label="vortex lattice, zero thickness (32 × 128)")
ax[2].plot([p["y"] for p in pl], [p["cl_c_over_cref_per_rad"] for p in pl], "o", ms=3, color=BLUE,
           label="panel, NACA 0012, wake circulation (48 × 64)")
ax[2].set_xlabel("y (span 6, chord 1)")
ax[2].set_ylabel("c_l c / c_ref per radian = 2 Γ / (V c_ref α)")
ax[2].set_title("(c) Span loading from the Kutta wake")
ax[2].legend(fontsize=7)

# (d) chordwise Cp at mid-span, alpha = 5 deg
cp = d["detail_t012_48x64"]["midspan_cp_alpha5"]
up = sorted((p["x"], p["cp"]) for p in cp if p["z"] > 0)
lo = sorted((p["x"], p["cp"]) for p in cp if p["z"] < 0)
ax[3].plot(*zip(*up), "-o", ms=2.5, color=BLUE, label="upper surface")
ax[3].plot(*zip(*lo), "-o", ms=2.5, color=RED, label="lower surface")
ax[3].invert_yaxis()
ax[3].set_xlabel("x / c")
ax[3].set_ylabel("Cp")
ax[3].set_title("(d) Mid-span pressure, α = 5°, NACA 0012 (48 × 64)")
ax[3].legend(fontsize=7)
fig.suptitle("Gate 4: lifting panel method with the Morino Kutta wake (numerically verified; experimentally unvalidated)",
             fontsize=10)
out = os.path.join(RES, "lifting_wing.png")
fig.savefig(out, dpi=130)
print("wrote", out)
