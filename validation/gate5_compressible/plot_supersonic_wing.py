"""Gate 5 part 2 figure: linearised supersonic lifting surface (constant-pressure boxes). Verification against exact
linear theory, and the YF-23 trapezoid across Mach (subsonic: Prandtl-Glauert-Goethert vortex lattice from part 1;
supersonic: box method). Run from the repo root after gate5_compressible_report and gate5_supersonic_wing_report:
  .venv\\Scripts\\python.exe validation\\gate5_compressible\\plot_supersonic_wing.py
"""
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
sup = json.load(open(os.path.join(RES, "supersonic_wing.json")))
sub = json.load(open(os.path.join(RES, "compressible.json")))
maps = json.load(open(os.path.join(RES, "supersonic_wing_loads.json")))
BLUE, RED, GREEN, GREY, ORANGE, PURPLE = "#1f5fa8", "#c0392b", "#2e8b57", "#555555", "#d35400", "#7d3c98"
fig = plt.figure(figsize=(17, 9.6), constrained_layout=True)
gs = fig.add_gridspec(2, 3)

# (a) verification: |CL_alpha - exact| against boxes across the span
a = fig.add_subplot(gs[0, 0])
labels = {"rectangle_A3": ("rectangle, A = 3", BLUE, "o"),
          "delta_supersonic_le": ("delta, supersonic LE (m = 1.25)", GREEN, "s"),
          "delta_subsonic_le": ("delta, subsonic LE (m = 0.50)", RED, "^"),
          "delta_nearly_sonic_le": ("delta, nearly sonic LE (m = 0.95)", ORANGE, "D"),
          "reversed_delta_supersonic_te": ("reversed delta, supersonic TE", PURPLE, "v"),
          "reversed_delta_subsonic_te": ("reversed delta, subsonic TE (m = 0.50)", GREY, "x")}
for k, v in sup["verification"].items():
    if k not in labels:
        continue  # local-load checks: printed by the report
    lab, c, mk = labels[k]
    n = [r["ny"] for r in v["ladder"]]
    e = [abs(r["error"]) for r in v["ladder"]]
    a.loglog(n, e, mk + "-", color=c, label=lab, ms=5, lw=1)
n = np.array([32, 256])
a.loglog(n, 0.4 * 32 / n, ":", color="k", lw=0.8)
a.text(140, 0.4 * 32 / 140 * 1.3, "slope −1", fontsize=8)
a.set_xlabel("boxes across the span n_y")
a.set_ylabel("|C_Lα − exact linear theory| (per rad)")
a.set_title("(a) Verification at M = 1.6 (first order)")
a.legend(fontsize=7)

# (b) CL_alpha(M) for the YF-23 trapezoid, subsonic and supersonic
a = fig.add_subplot(gs[0, 1])
ms = sub["yf23_trapezoid"]["mach"]
Msub = [r["M"] for r in ms]
a.errorbar(Msub, [r["CL_alpha"]["value"] for r in ms], yerr=[r["CL_alpha"]["U"] for r in ms], fmt="o-", color=BLUE,
           ms=4, capsize=2, label="vortex lattice + Göthert (part 1)")
a.plot(Msub, [r["helmbold_CL_alpha"] for r in ms], "--", color=GREY, lw=1, label="Helmbold (semi-empirical)")
mp_ = sup["yf23_trapezoid"]["mach"]
Msup = [r["M"] for r in mp_]
cl = [r["CL_alpha"]["value"] for r in mp_]
U = [r["CL_alpha"]["U"] for r in mp_]
a.errorbar(Msup, cl, yerr=U, fmt="s-", color=RED, ms=4, capsize=2, label="supersonic boxes (this part)")
for r in mp_:
    if not r["CL_alpha"]["asymptotic"]:
        a.plot(r["M"], r["CL_alpha"]["value"], "s", mfc="none", mec="k", ms=9)
Mx = np.linspace(1.15, 2.6, 100)
a.plot(Mx, 4 / np.sqrt(Mx**2 - 1), ":", color="k", lw=0.8, label="2D Ackeret 4/B")
a.axvspan(0.9, 1.2, color="0.9")
a.text(1.05, 4.45, "transonic:\nlinear theory\ninvalid\n→ Gate 6", ha="center", va="top", fontsize=8, color=GREY)
mle = sup["yf23_trapezoid"]["reference"]["le_sonic_mach"]
a.axvline(mle, color=GREY, lw=0.8, ls="--")
a.text(mle + 0.03, 4.6, f"edges sonic, M = {mle:.3f}", fontsize=8, color=GREY)
a.set_ylim(1.0, 4.8)
a.set_xlabel("Mach number")
a.set_ylabel("C_Lα (per rad), S = 88.26 m²")
a.set_title("(b) YF-23 trapezoid: lift slope vs Mach")
a.legend(fontsize=7, loc="lower left")

# (c) neutral point (wing alone) in % MAC
a = fig.add_subplot(gs[0, 2])
ref = sup["yf23_trapezoid"]["reference"]
mac, xle_mac = ref["mac_m"], ref["x_ref_m"] - 0.25 * ref["mac_m"]
pct = lambda x: 100 * (x - xle_mac) / mac
a.errorbar(Msub, [pct(r["x_np_m"]["value"]) for r in ms], yerr=[100 * r["x_np_m"]["U"] / mac for r in ms], fmt="o-",
           color=BLUE, ms=4, capsize=2, label="vortex lattice + Göthert")
a.errorbar(Msup, [pct(r["x_np_m"]["value"]) for r in mp_], yerr=[100 * r["x_np_m"]["U"] / mac for r in mp_],
           fmt="s-", color=RED, ms=4, capsize=2, label="supersonic boxes")
for r in mp_:
    if not r["x_np_m"]["asymptotic"]:
        a.plot(r["M"], pct(r["x_np_m"]["value"]), "s", mfc="none", mec="k", ms=9)
a.plot([], [], "s", mfc="none", mec="k", ms=9, label="ladder not asymptotic (U = 3 × last step)")
a.axvspan(0.9, 1.2, color="0.9")
a.axvline(mle, color=GREY, lw=0.8, ls="--")
a.set_xlabel("Mach number")
a.set_ylabel("neutral point (% MAC from the MAC leading edge)")
a.set_title("(c) Aft shift of the neutral point (wing alone)")
a.legend(fontsize=7, loc="lower right")


# (d), (e) lifting-pressure maps
def loadmap(ax, key, title):
    L = maps[key]
    D = np.array(L["dcp_per_rad"])
    nx, ny = D.shape
    x = L["x0"] + (np.arange(nx) + 0.5) * L["dx"]
    y = -ref["b_m"] / 2 + (np.arange(ny) + 0.5) * L["dy"]
    Dm = np.ma.masked_where(D == 0.0, D)
    vmax = np.percentile(D[D > 0], 98)
    im = ax.pcolormesh(y, x, Dm, shading="nearest", cmap="viridis", vmin=0, vmax=vmax)
    ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.set_xlabel("y (m)")
    ax.set_ylabel("x_G (m, aft)")
    ax.set_title(title)
    return im


a = fig.add_subplot(gs[1, 0])
im = loadmap(a, "M1.2", "(d) ΔCp/α at M = 1.2: subsonic edges")
fig.colorbar(im, ax=a, shrink=0.8, label="ΔCp per rad")
a = fig.add_subplot(gs[1, 1])
im = loadmap(a, "M1.6", "(e) ΔCp/α at M = 1.6: supersonic edges")
fig.colorbar(im, ax=a, shrink=0.8, label="ΔCp per rad")

# (f) chordwise load at mid semi-span for both Mach numbers
a = fig.add_subplot(gs[1, 2])
for key, c in (("M1.2", RED), ("M1.6", BLUE)):
    L = maps[key]
    D = np.array(L["dcp_per_rad"])
    nx, ny = D.shape
    j = int(ny * 0.75)
    x = L["x0"] + (np.arange(nx) + 0.5) * L["dx"]
    on = D[:, j] != 0
    a.plot(x[on], D[on, j], "-", color=c, lw=0.8, alpha=0.6,
           label=f"{key.replace('M', 'M = ')}, raw boxes, y = {-ref['b_m'] / 2 + (j + 0.5) * L['dy']:.2f} m")
    k = max(1, round(0.05 * ref["mac_m"] / L["dx"]))  # moving average over +-5 % MAC
    xs, ds = x[on], D[on, j]
    avg = np.convolve(ds, np.ones(2 * k + 1) / (2 * k + 1), mode="valid")
    a.plot(xs[k:len(xs) - k], avg, "-", color=c, lw=2, label=f"{key.replace('M', 'M = ')}, average ±5 % MAC")
    B = math.sqrt(float(key[1:]) ** 2 - 1)
    a.axhline(4 / B, color=c, ls=":", lw=0.8)
a.set_xlabel("x_G (m)")
a.set_ylabel("ΔCp per rad")
a.set_title("(f) Chordwise load at 3/4 semi-span (dotted: 2D 4/B)")
a.text(0.97, 0.55, "behind subsonic edges single boxes\noscillate at O(1) and do not converge;\n"
       "averages and integrals do (verified)", transform=a.transAxes, ha="right", fontsize=8, color=GREY)
a.legend(fontsize=7)

out = os.path.join(RES, "supersonic_wing.png")
fig.savefig(out, dpi=130)
print("wrote", out)
