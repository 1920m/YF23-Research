"""Gate 1 figure: temperature, pressure, density and speed of sound of the 1976 standard, from the C++ table.
Run from the repo root after gate1_atmosphere_table: .venv\\Scripts\\python.exe validation\\gate1_atmosphere\\plot_atmosphere.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
t = json.load(open(os.path.join(RES, "ussa1976_table.json")))
c = {k: [r[i] for r in t["rows"]] for i, k in enumerate(t["columns"])}
z = [v / 1000 for v in c["Z_m"]]
bases_km = [0, 11, 20, 32, 47, 51, 71, 84.852]  # geopotential
layer_names = ["troposphere", "tropopause", "stratosphere 1", "stratosphere 2", "stratopause", "mesosphere 1", "mesosphere 2"]

fig, ax = plt.subplots(1, 4, figsize=(13, 5.2), sharey=True, constrained_layout=True)
panels = [("T_K", "Temperature T [K]", False), ("P_Pa", "Pressure P [Pa]", True),
          ("rho_kg_m3", "Density ρ [kg/m³]", True), ("a_m_s", "Speed of sound a [m/s]", False)]
for a, (key, label, log) in zip(ax, panels):
    a.plot(c[key], z, color="#1f5fa8", lw=1.8)
    if log:
        a.set_xscale("log")
    a.set_xlabel(label)
    a.grid(alpha=0.3, which="both")
    for hb in bases_km[1:-1]:
        zb = 6356.766 * hb / (6356.766 - hb)  # geopotential -> geometric km
        a.axhline(zb, color="0.6", lw=0.6, ls="--")
ax[0].set_ylabel("Geometric altitude Z [km]")
ax[0].axhspan(0, 19.8, color="#f2a541", alpha=0.15, lw=0)
ax[0].text(ax[0].get_xlim()[0] + 3, 16.5, "YF-23 envelope\n(ceiling ~19.8 km)", fontsize=8, color="#8a5a00")
for i, name in enumerate(layer_names):
    lo = 6356.766 * bases_km[i] / (6356.766 - bases_km[i])
    hi = 6356.766 * bases_km[i + 1] / (6356.766 - bases_km[i + 1])
    ax[3].text(ax[3].get_xlim()[1] - 2, (lo + hi) / 2, name, fontsize=7.5, ha="right", va="center", color="0.35")
fig.suptitle("U.S. Standard Atmosphere 1976 (yf23_physics, Gate 1): dashed lines = layer bases", fontsize=11)
out = os.path.join(RES, "ussa1976.png")
fig.savefig(out, dpi=130)
print("wrote", out)
