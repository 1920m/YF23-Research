"""Gate 5 part 1 figure: 2D supersonic aerofoil theories (verification) and the YF-23 trapezoid at subsonic Mach
numbers (Prandtl-Glauert-Goethert vortex lattice). Run from the repo root after gate5_compressible_report:
  .venv\\Scripts\\python.exe validation\\gate5_compressible\\plot_compressible.py
"""
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
d = json.load(open(os.path.join(RES, "compressible.json")))
BLUE, RED, GREEN, GREY = "#1f5fa8", "#c0392b", "#2e8b57", "#555555"
STYLE = {"linear": (BLUE, "--", "linear (Ackeret)"), "second_order": (GREEN, "-.", "second order (Busemann)"),
         "shock_expansion": ("k", "-", "shock-expansion (exact, inviscid)")}
fig, ax = plt.subplots(2, 3, figsize=(17, 9.4), constrained_layout=True)
s2 = d["sections_2d"]

# (a) flat plate cl(alpha) at M = 2
a = ax[0, 0]
rows = s2["flat_plate_M2_cl"]
for k, (c, ls, lab) in STYLE.items():
    a.plot([r["alpha_deg"] for r in rows], [r[k] for r in rows], ls, color=c, label=lab)
a.axvline(22.97, color=GREY, lw=0.8, ls=":")
a.text(22.6, 0.05, "shock detaches\n(θ_max = 23.0°)", ha="right", fontsize=8, color=GREY)
a.set_xlabel("angle of attack α (deg)")
a.set_ylabel("section lift coefficient c_l")
a.set_title("(a) Flat plate at M = 2")
a.legend(fontsize=8)

# (b) per-panel Cp error against shock-expansion: orders 2 (linear) and 3 (second order)
a = ax[0, 1]
rows = s2["cp_error_M2"]
al = np.array([r["alpha_rad"] for r in rows])
for k, c, mk in (("linear", BLUE, "o"), ("second_order", GREEN, "s")):
    for side, fill in (("lower", "full"), ("upper", "none")):
        a.loglog(al, [r[f"{k}_{side}"] for r in rows], mk + "-", color=c, fillstyle=fill, ms=5,
                 label=f"{STYLE[k][2].split(' (')[0]}, {side} surface ({'shock' if side == 'lower' else 'expansion'})")
for p, y0, c in ((2, rows[-1]["linear_lower"], BLUE), (3, rows[-1]["second_order_lower"], GREEN)):
    a.loglog(al, y0 * (al / al[-1]) ** p, ":", color=c, lw=1)
    a.text(al[3], y0 * (al[3] / al[-1]) ** p / 6, f"slope {p}", color=c, fontsize=9)
a.set_xlabel("angle of attack α (rad)")
a.set_ylabel("|Cp − Cp(shock-expansion)| on the plate")
a.set_title("(b) Error of the approximate theories, M = 2")
a.legend(fontsize=7)

# (c) zero-lift drag of a 4 % diamond vs Mach
a = ax[0, 2]
rows = s2["diamond_t004_cd0"]
M = np.array([r["M"] for r in rows])
for k, (c, ls, lab) in STYLE.items():
    y = np.array([np.nan if r[k] is None else r[k] for r in rows])
    a.plot(M, y * 1e4, ls, color=c, label=lab)
det = [r["M"] for r in rows if r["shock_expansion"] is None]
if det:
    # detachment Mach: theta_max(M) = nose deflection, interpolated between the last detached and first attached rows
    i = next(k for k, r in enumerate(rows) if r["shock_expansion"] is not None)
    g0, g1 = (rows[k]["theta_max_deg"] - rows[k]["nose_deflection_deg"] for k in (i - 1, i))
    Md = rows[i - 1]["M"] + (rows[i]["M"] - rows[i - 1]["M"]) * (-g0) / (g1 - g0)
    a.axvspan(1.0, Md, color=GREY, alpha=0.15)
    a.text(Md + 0.04, 3, f"bow shock detached below M = {Md:.2f}", fontsize=8, color=GREY)
a.set_ylim(0, 70)
a.set_xlim(1.0, 4.0)
a.set_xlabel("free-stream Mach number")
a.set_ylabel("zero-lift wave drag c_d (counts, 1e-4)")
a.set_title("(c) Symmetric diamond, t/c = 0.04")
a2 = a.twinx()
lin = np.array([r["linear"] for r in rows])
for k, c, ls in (("second_order", GREEN, "-."), ("shock_expansion", "k", "-")):
    y = np.array([np.nan if r[k] is None else r[k] for r in rows])
    a2.plot(M, (y / lin - 1) * 100, ls, color=c, lw=0.9, alpha=0.7)
a2.set_ylabel("difference from linear theory (%, thin lines)")
a2.set_ylim(-0.5, 3.0)
a.legend(fontsize=8, loc="upper center")

# (d)-(f) YF-23 trapezoid
yf = d["yf23_trapezoid"]["mach"]
Mm = np.array([r["M"] for r in yf])
beta = np.sqrt(1 - Mm**2)
CLa = np.array([r["CL_alpha"]["value"] for r in yf])
U = np.array([r["CL_alpha"]["U"] for r in yf])
helm = np.array([r["helmbold_CL_alpha"] for r in yf])
a = ax[1, 0]
a.fill_between(Mm, CLa - U, CLa + U, color=BLUE, alpha=0.2, lw=0)
a.plot(Mm, CLa, "o-", color=BLUE, label="vortex lattice + Goethert (extrapolated, ±U)")
a.plot(Mm, helm, "s--", color=RED, label="Helmbold–Diederich formula (semi-empirical)")
a.plot(Mm, CLa[0] / beta, ":", color=GREY, label="CL_α(0)/β (2D Prandtl–Glauert rule)")
a.set_ylim(2.3, 3.6)
a.set_xlabel("free-stream Mach number")
a.set_ylabel("wing lift slope CL_α (1/rad)")
a.set_title("(d) YF-23 wing trapezoid: lift slope")
a.legend(fontsize=8)

a = ax[1, 1]
xnp = np.array([r["x_np_m"]["value"] for r in yf])
Ux = np.array([r["x_np_m"]["U"] for r in yf])
mac = d["yf23_trapezoid"]["reference"]["mac_m"]
a.fill_between(Mm, (xnp - Ux - xnp[0]) / mac * 100, (xnp + Ux - xnp[0]) / mac * 100, color=BLUE, alpha=0.2, lw=0)
a.plot(Mm, (xnp - xnp[0]) / mac * 100, "o-", color=BLUE)
xc = os.path.join(RES, "cross_check_vspaero_mach.json")
if os.path.exists(xc):
    v = json.load(open(xc))
    for M in (0.6, 0.8):
        lo, hi = v["comparison"][f"M{M}_dx_np_m"]["vspaero_band"]
        a.plot([M, M], [lo / mac * 100, hi / mac * 100], color=RED, lw=4, alpha=0.6,
               label="VSPAERO range over its meshes" if M == 0.6 else None)
    a.legend(fontsize=8)
a.axhline(0, color=GREY, lw=0.6)
a.set_xlabel("free-stream Mach number")
a.set_ylabel("neutral-point shift x_np(M) − x_np(0) (% MAC, + aft)")
a.set_title(f"(e) Neutral point (x_np(0) = {xnp[0]:.3f} m from the nose)")

a = ax[1, 2]
e = np.array([r["e"]["value"] for r in yf])
Ue = np.array([r["e"]["U"] for r in yf])
ARp = np.array([r["analogue_AR"] for r in yf])
a.errorbar(Mm, e, yerr=Ue, fmt="o-", color=BLUE, capsize=3, label="span efficiency e (Trefftz plane)")
a.set_xlabel("free-stream Mach number")
a.set_ylabel("span efficiency e")
a.set_title("(f) Span efficiency and the Goethert analogue")
a2 = a.twinx()
a2.plot(Mm, ARp, "s:", color=GREY, label="analogue aspect ratio β·AR")
a2.set_ylabel("analogue aspect ratio β·AR", color=GREY)
h1, l1 = a.get_legend_handles_labels()
h2, l2 = a2.get_legend_handles_labels()
a.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower left")

fig.suptitle("Gate 5 (part 1): linear compressibility — numerically verified, experimentally unvalidated; "
             "YF-23 values are for our approximate wing alone (class D section), valid only below the critical Mach number",
             fontsize=10)
out = os.path.join(RES, "compressible.png")
fig.savefig(out, dpi=130)
print("wrote", out)
