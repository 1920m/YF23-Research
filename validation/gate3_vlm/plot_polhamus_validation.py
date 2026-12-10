"""Gate 3 validation figure: vortex lattice + Polhamus vortex lift against wind-tunnel data for sharp-edge deltas.
Run from the repo root after gate3_polhamus_validation:
.venv\\Scripts\\python.exe validation\\gate3_vlm\\plot_polhamus_validation.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
val = json.load(open(os.path.join(RES, "polhamus_validation.json")))
REF_STYLE = {"Ref. 4": "o", "Ref. 11": "o", "Ref. 12": "s", "Ref. 13": "o"}
wings = list(val["wings"].values())
fig, ax = plt.subplots(2, len(wings), figsize=(19, 7.4), constrained_layout=True,
                       gridspec_kw={"height_ratios": [2.3, 1]}, sharex=True)
for c, w in enumerate(wings):
    a = [p["alpha_deg"] for p in w["curve"]]
    top, bot = ax[0, c], ax[1, c]
    top.plot(a, [p["CL_model"] for p in w["curve"]], color="#c0392b", lw=1.8,
             label=f"ours: Kp {w['Kp']['value']:.3f}, Kv {w['Kv']['value']:.2f}")
    top.plot(a, [p["CL_potential_only"] for p in w["curve"]], "--", color="#c0392b", lw=1.0,
             label="ours, potential lift only (no vortex)")
    th = w["cross_check_polhamus_1966"]
    import math
    his = [th["Kp"] * math.sin(math.radians(x)) * math.cos(math.radians(x)) ** 2
           + th["Kv"] * math.cos(math.radians(x)) * math.sin(math.radians(x)) ** 2 for x in a]
    top.plot(a, his, ":", color="0.35", lw=1.2, label=f"Polhamus 1966: Kp {th['Kp']:.3f}, Kv {th['Kv']:.2f}")
    seen = set()
    for p in w["points"]:
        ref = p["source_ref"].split(" (")[0]
        lab = None if ref in seen else f"wind tunnel, {p['source_ref']}"
        seen.add(ref)
        mk = REF_STYLE.get(ref, "o")
        top.errorbar(p["alpha_deg"], p["CL_data"], yerr=p["u_D"], fmt=mk, mfc="white", mec="k", ecolor="k", ms=5,
                     label=lab)
        bot.errorbar(p["alpha_deg"], p["E"], yerr=p["u_val"], fmt=mk, mfc="white", mec="#c0392b", ecolor="#c0392b", ms=5)
        bot.plot(p["alpha_deg"], p["CL_polhamus_1966"] - p["CL_data"], "x", color="0.35", ms=5)
    s = w["stats_polhamus"]
    top.set_title(f"A = {w['aspect_ratio']:.1f} (LE sweep {w['le_sweep_deg']:.1f}°)\n"
                  f"rms error {100 * s['rms_rel_E_alpha_ge_5deg']:.1f} % of CL (α ≥ 5°)", fontsize=10)
    top.set_xlim(0, 26)
    top.set_ylim(0, None)
    top.grid(alpha=0.3)
    bot.axhline(0, color="k", lw=0.7)
    bot.grid(alpha=0.3)
    bot.set_xlabel("α (deg)")
    if c == 0:
        top.set_ylabel("lift coefficient CL")
        bot.set_ylabel("model − data\n(o ours, x Polhamus 1966)")
    top.legend(fontsize=6.5, loc="upper left")
fig.suptitle("Gate 3 validation: vortex lattice (Kp, Ki) + Polhamus suction analogy vs low-speed wind-tunnel data for "
             "sharp-edge delta wings (data digitized from NASA TN D-3767 Fig. 12; error bars: digitization and "
             "numerical uncertainty only)", fontsize=10)
out = os.path.join(RES, "polhamus_validation.png")
fig.savefig(out, dpi=130)
print("wrote", out)
