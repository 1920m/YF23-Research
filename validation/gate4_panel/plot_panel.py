"""Gate 4 figure: closed-body panel method, mesh convergence and the 4:1 spheroid surface pressure vs the exact
solution. Run from the repo root after gate4_panel_report:
.venv\\Scripts\\python.exe validation\\gate4_panel\\plot_panel.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
d = json.load(open(os.path.join(RES, "panel_convergence.json")))
COL = {"sphere": "#1f5fa8", "spheroid_4to1": "#c0392b", "egg": "#2e8b57"}
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8), constrained_layout=True)

# (a) error norms vs mesh size
for name in ("sphere", "spheroid_4to1"):
    rows = d["bodies"][name]
    nt = [r["n_theta"] for r in rows]
    ax[0].loglog(nt, [r["mu_err"] for r in rows], "o-", color=COL[name], label=f"{name}: max |μ error| / (k a V)")
    ax[0].loglog(nt, [r["cp_rms"] for r in rows], "s--", color=COL[name], label=f"{name}: area-RMS Cp error")
nt = [6, 48]
ax[0].loglog(nt, [0.1 * (6 / n) ** 2 for n in nt], "k:", lw=1, label="slope −2 (second order)")
ax[0].set_xlabel("panels along the meridian n_θ (n_φ = 2 n_θ)")
ax[0].set_ylabel("error vs exact solution")
ax[0].set_title("(a) Mesh convergence, sphere and 4:1 spheroid")
ax[0].legend(fontsize=7)

# (b) d'Alembert: net force on the egg -> 0
rows = d["bodies"]["egg"]
ax[1].loglog([r["n_theta"] for r in rows], [r["force"] for r in rows], "o-", color=COL["egg"],
             label="egg (y, z scaled by 1 + 0.3 x): |Fx| / (q π b²)")
for name in ("sphere", "spheroid_4to1"):
    r = d["bodies"][name]
    ax[1].loglog([x["n_theta"] for x in r], [max(x["force"], 1e-17) for x in r], "x", color=COL[name],
                 label=f"{name} (zero by symmetry, rounding only)")
ax[1].loglog(nt, [0.02 * (6 / n) ** 2 for n in nt], "k:", lw=1, label="slope −2")
ax[1].set_xlabel("n_θ")
ax[1].set_ylabel("net force / (q × frontal area)")
ax[1].set_title("(b) d'Alembert: no net force in potential flow")
ax[1].legend(fontsize=7)

# (c) spheroid surface pressure along a meridian at level 2 (24 x 48)
m = d["spheroid_meridian"]
ax[2].plot([p["x"] for p in m], [p["cp_exact"] for p in m], "-", color="k", lw=1.2, label="exact (Lamb), Cp = 1 − (1+k)²(1 − n_x²)")
ax[2].plot([p["x"] for p in m], [p["cp"] for p in m], "o", color=COL["spheroid_4to1"], ms=4, label="panel method, 24 × 48 panels")
ax[2].set_xlabel("x along the body axis (semi-axes a = 2, b = 0.5)")
ax[2].set_ylabel("Cp")
ax[2].invert_yaxis()
ax[2].set_title(f"(c) 4:1 prolate spheroid, axial flow (k = {d['spheroid_k']:.4f})")
ax[2].legend(fontsize=7)
fig.suptitle("Gate 4: constant-strength source + doublet panel method on closed bodies (numerically verified)", fontsize=10)
out = os.path.join(RES, "panel.png")
fig.savefig(out, dpi=130)
print("wrote", out)
