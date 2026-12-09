"""Gate 2 figure: integrator convergence on the torque-free body, adaptive tolerance proportionality, orbit closure.
Run from the repo root after gate2_rigid_body_report: .venv\Scripts\python.exe validation\gate2_rigid_body\plot_rigid_body.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
c = json.load(open(os.path.join(RES, "convergence.json")))
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4), constrained_layout=True)

for m, col in (("RK4", "#1f5fa8"), ("DP5", "#c0392b")):
    h = [r["h"] for r in c["fixed_step"][m]]
    e = [r["max_error_w"] for r in c["fixed_step"][m]]
    ax[0].loglog(h, e, "o-", color=col, label=f"{m} (fixed step)")
    p = 4 if m == "RK4" else 5
    ax[0].loglog(h, [e[-3] * (x / h[-3]) ** p for x in h], "--", color=col, lw=0.8, label=f"slope {p}")
ax[0].set_xlabel("step h [s]")
ax[0].set_ylabel("max |ω − ω_exact| over 0–10 s [rad/s]")
ax[0].set_title("Order of accuracy vs the Jacobi solution")
ax[0].legend(fontsize=8)

a = c["adaptive_dp54"]
ax[1].loglog([r["tol"] for r in a], [r["error_w_at_T"] for r in a], "o-", color="#c0392b", label="DP5(4) error at t = 10 s")
ax[1].loglog([r["tol"] for r in a], [r["tol"] for r in a], "k--", lw=0.8, label="error = tolerance")
ax2 = ax[1].twinx()
ax2.semilogx([r["tol"] for r in a], [r["evaluations"] for r in a], "s:", color="0.5", ms=4)
ax2.set_ylabel("function evaluations", color="0.4")
ax[1].set_xlabel("rtol = atol")
ax[1].set_ylabel("error [rad/s]")
ax[1].set_title("Adaptive step: error ∝ tolerance")
ax[1].legend(fontsize=8, loc="upper left")

o = c["orbit_closure"]
ax[2].loglog([r["tol"] for r in o], [r["closure_error_rel"] for r in o], "o-", color="#2e8b57")
ax[2].set_xlabel("rtol = atol")
ax[2].set_ylabel("|r(P) − r(0)| / r")
ax[2].set_title(f"Circular orbit r = 7000 km, P = {c['orbit_period_s']:.1f} s")
for x in ax:
    x.grid(alpha=0.3, which="both")
fig.suptitle("Gate 2: rigid-body integrators (yf23_physics)", fontsize=11)
fig.savefig(os.path.join(RES, "convergence.png"), dpi=130)
print("wrote", os.path.join(RES, "convergence.png"))
