"""
YF-23 starter aerodynamic model (AeroSandbox).

What this does
  1. Builds a simplified YF-23: diamond wing, two canted all-moving tails,
     forebody + two engine nacelles, from data/yf23_specs.json.
  2. Vortex Lattice Method (VLM) alpha sweep at low speed -> lift-curve
     slope, pitching moment slope, neutral point, static margin.
  3. Hand-calculation check of the lift slope (Helmbold formula).
  4. Static margin versus CG position (why it needs fly-by-wire).
  5. Area rule: cross-section area along the body vs a Sears-Haack
     body, and the resulting Mach 1 wave drag.

Everything marked ESTIMATE in the specs file is a guess. Treat results as
"order of magnitude right, shape right", not as Northrop's numbers.

Run:  python aero/yf23_aero.py      (writes aero/results/*.png and .json)
"""
import json, os
import numpy as np
import aerosandbox as asb
import aerosandbox.numpy as anp

def f(x):
    """AeroSandbox can return 1-element arrays; make a plain float."""
    return float(np.asarray(x).ravel()[0])
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)
spec = json.load(open(os.path.join(HERE, "..", "..", "data", "yf23", "yf23_specs.json")))
W = spec["wing"]["derived_wing"]; T = spec["tail"]

# ---------------------------------------------------------------- geometry
b = spec["dimensions"]["span_m"]["value"]
tan40 = np.tan(np.radians(spec["wing"]["le_sweep_deg"]["value"]))
wing = asb.Wing(
    name="Wing", symmetric=True,
    xsecs=[
        asb.WingXSec(xyz_le=[W["apex_x_m"]["value"], 0, 0], chord=W["root_chord_m"], airfoil=asb.Airfoil("naca0005")),
        asb.WingXSec(xyz_le=[W["apex_x_m"]["value"] + b / 2 * tan40, b / 2, 0], chord=W["tip_chord_m"], airfoil=asb.Airfoil("naca0004")),
    ],
)

cant = np.radians(T["cant_from_vertical_deg"]["value"])
span_t = T["panel_span_m"]["value"]
x_root, y_root = T["root_le_x_m"]["value"], T["root_y_m"]["value"]
tail = asb.Wing(
    name="V-tail", symmetric=True,
    xsecs=[
        asb.WingXSec(xyz_le=[x_root, y_root, 0.05], chord=T["root_chord_m"]["value"], airfoil=asb.Airfoil("naca0004")),
        asb.WingXSec(xyz_le=[x_root + 2.0, y_root + span_t * np.sin(cant), 0.05 + span_t * np.cos(cant)],
                     chord=T["tip_chord_m"]["value"], airfoil=asb.Airfoil("naca0004")),
    ],
)

def body(name, stations, y0=0.0):
    """stations: (x, width, height, z_centre) -> elliptical cross sections (ESTIMATE, from the FG mesh)."""
    return asb.Fuselage(name=name, xsecs=[
        asb.FuselageXSec(xyz_c=[x, y0, zc], width=w, height=h, shape=2.0) for x, w, h, zc in stations])

forebody = body("Forebody", [
    (0.0, 0.02, 0.02, 0.0), (1.5, 0.86, 0.82, 0.05), (2.5, 1.18, 1.10, 0.15),
    (4.5, 1.58, 1.30, 0.25), (6.5, 1.98, 1.60, 0.30), (8.5, 2.0, 1.55, 0.30),
    (11.5, 1.6, 1.0, 0.25), (14.5, 1.0, 0.5, 0.1), (17.0, 0.4, 0.3, 0.05)])
nacelles = [body(f"Nacelle {s}", [
    (7.5, 0.4, 0.4, -0.2), (9.0, 1.3, 1.3, 0.0), (11.5, 1.4, 1.35, 0.15),
    (15.5, 1.3, 0.9, 0.2), (19.5, 1.1, 0.35, 0.2)], y0=s * 1.75) for s in (-1, 1)]

S_ref = spec["dimensions"]["wing_area_ft2"]["value"] * 0.3048**2  # 950 ft2, exact conversion
c_ref = W["mac_m"]
x_cg_guess = W["mac_le_x_m"] + 0.25 * c_ref  # placeholder; real CG not published
airplane = asb.Airplane(name="YF-23 (study model)", xyz_ref=[x_cg_guess, 0, 0],
                        wings=[wing, tail], fuselages=[forebody, *nacelles],
                        s_ref=S_ref, c_ref=c_ref, b_ref=b)

# 3-view drawing
try:
    airplane.draw_three_view(show=False)
    plt.gcf().savefig(os.path.join(OUT, "geometry_three_view.png"), dpi=120)
    plt.close("all")
except Exception as e:  # drawing API differs across versions; non-fatal
    print("three-view skipped:", e)

# ---------------------------------------------------------------- 1. VLM
alphas = np.linspace(-2, 14, 9)
CL, Cm = [], []
for a in alphas:
    r = asb.VortexLatticeMethod(airplane, asb.OperatingPoint(velocity=100, alpha=a),
                                spanwise_resolution=12, chordwise_resolution=10).run()
    CL.append(f(r["CL"])); Cm.append(f(r["Cm"]))
CL, Cm = np.array(CL), np.array(Cm)
CLa = np.polyfit(np.radians(alphas), CL, 1)[0]
Cma = np.polyfit(np.radians(alphas), Cm, 1)[0]
x_np = x_cg_guess - Cma / CLa * c_ref
static_margin = (x_np - x_cg_guess) / c_ref

# ---------------------------------------------------------------- 2. hand-calc check
# Helmbold low-aspect-ratio lift slope. For a diamond wing (LE +40, TE -40)
# the half-chord line is unswept, so the formula reduces to the AR-only form.
AR = b ** 2 / S_ref
CLa_helmbold = 2 * np.pi * AR / (2 + np.sqrt(AR ** 2 + 4))

# ---------------------------------------------------------------- 3. relaxed stability
cg_x = np.linspace(W["mac_le_x_m"], W["mac_le_x_m"] + 0.6 * c_ref, 50)
sm = (x_np - cg_x) / c_ref * 100

# ---------------------------------------------------------------- 4. area rule / wave drag at Mach 1
# Cross-sectional area A(x) from the voxelised FlightGear model (intakes and
# nozzles filled solid, so it over-counts the inlet stream tube: ESTIMATE).
vz = np.load(os.path.join(HERE, "..", "..", "data", "yf23", "geometry", "yf23_voxels_20mm.npz"))
shape = tuple(vz["shape"]); p = float(vz["pitch"])
solid = np.unpackbits(vz["solid"])[: np.prod(shape)].reshape(shape).astype(bool)
Ax = solid.sum(axis=(1, 2)) * p * p
x = float(vz["origin"][0]) + (np.arange(len(Ax)) + 0.5) * p
nz = np.where(Ax > 0)[0]; x, Ax = x[nz[0]: nz[-1] + 1], Ax[nz[0]: nz[-1] + 1]
# Air flows THROUGH the engines, so the inlet stream tube is not "body". Standard
# area-rule practice: subtract the inlet capture area from the intake face aft.
# The filled intakes show up as a jump in A(x); use that jump as the capture area.
win = (x > 8) & (x < 10.5)
j = np.argmax(np.diff(Ax[win])) ; i_in = np.where(win)[0][0] + j + 1
A_capture = float(Ax[i_in + 2] - Ax[i_in - 3])
Ax_raw = Ax.copy()
Ax = np.where(np.arange(len(Ax)) >= i_in, np.maximum(Ax - A_capture, 0.02), Ax)
L = x[-1] - x[0]; V = np.trapezoid(Ax, x)

def wave_drag_over_q(x, A, n_terms=40, smooth_m=0.5):
    """von Karman slender-body wave drag: x = L/2 (1 - cos t), S'(x) = sum a_n sin(n t),
    D/q = pi/4 * sum n a_n^2."""
    L = x[-1] - x[0]
    t = np.linspace(0, np.pi, 2000)
    xs = x[0] + L / 2 * (1 - np.cos(t))
    from scipy.ndimage import gaussian_filter1d
    dA = np.gradient(gaussian_filter1d(A, smooth_m / (x[1] - x[0])), x)  # smooth voxel steps first
    dAt = np.interp(xs, x, dA)
    a = [2 / np.pi * np.trapezoid(dAt * np.sin(n * t), t) for n in range(1, n_terms + 1)]
    return np.pi / 4 * sum(n * an ** 2 for n, an in enumerate(a, start=1))

Dq_yf23 = wave_drag_over_q(x, Ax)
# The answer depends on how much the stair-stepped voxel areas are smoothed:
# sharp steps make huge A'' and blow the integral up. It only settles once the
# smoothing is ~0.5 m and 40+ terms are kept, which is why that is the default.
sensitivity = {f"smooth {sm} m": {f"{n} terms": round(wave_drag_over_q(x, Ax, n, sm) / S_ref, 4) for n in (10, 20, 40, 80)}
               for sm in (0.08, 0.16, 0.32, 0.5)}
Dq_sh = 128 * V ** 2 / (np.pi * L ** 4)                   # Sears-Haack body, same L and V
xi = (x - x[0]) / L
A_sh = (16 * V / (3 * np.pi * L)) * (4 * xi * (1 - xi)) ** 1.5

# ---------------------------------------------------------------- outputs
fig, ax = plt.subplots(2, 2, figsize=(12, 9))
ax[0, 0].plot(alphas, CL, "o-", label=f"VLM: {CLa:.2f} /rad")
ax[0, 0].plot(alphas, CLa_helmbold * np.radians(alphas), "--", label=f"Helmbold hand calc: {CLa_helmbold:.2f} /rad")
ax[0, 0].set(xlabel="alpha (deg)", ylabel="CL", title="Lift curve, low speed"); ax[0, 0].legend()
ax[0, 1].plot(alphas, Cm, "o-", c="C1")
ax[0, 1].set(xlabel="alpha (deg)", ylabel="Cm", title=f"Pitching moment about x = {x_cg_guess:.2f} m (25% MAC)")
ax[1, 0].plot(cg_x, sm, c="C2"); ax[1, 0].axhline(0, c="k", lw=.8)
ax[1, 0].axvline(x_np, c="C3", ls="--", label=f"neutral point x = {x_np:.2f} m")
ax[1, 0].fill_between(cg_x, sm, 0, where=sm < 0, color="C3", alpha=.15, label="unstable: needs fly-by-wire")
ax[1, 0].set(xlabel="CG position x (m from nose)", ylabel="static margin (% MAC)", title="Where the CG goes decides stability"); ax[1, 0].legend()
ax[1, 1].plot(x, Ax_raw, c="C0", alpha=.35, label="YF-23 model, intakes filled")
ax[1, 1].plot(x, Ax, c="C0", label=f"minus inlet stream tube ({A_capture:.2f} m$^2$ from x = {x[i_in]:.1f} m)")
ax[1, 1].plot(x, A_sh, "--", label="Sears-Haack body, same length and volume")
ax[1, 1].set(xlabel="x (m)", ylabel="cross-section area (m$^2$)",
             title=f"Area rule at M1:  CD_wave = {Dq_yf23 / S_ref:.3f} vs ideal {Dq_sh / S_ref:.3f}"); ax[1, 1].legend()
for a in ax.flat: a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "aero_summary.png"), dpi=120)

res = {
    "reference": {"S_ref_m2": S_ref, "c_ref_m": c_ref, "b_ref_m": b, "aspect_ratio": round(AR, 3), "x_ref_m": round(x_cg_guess, 3)},
    "vlm_low_speed": {"CL_alpha_per_rad": round(CLa, 3), "CL_alpha_helmbold_per_rad": round(CLa_helmbold, 3),
                      "Cm_alpha_per_rad_about_x_ref": round(Cma, 3), "neutral_point_x_m": round(x_np, 2),
                      "neutral_point_pct_mac": round(100 * (x_np - W["mac_le_x_m"]) / c_ref, 1)},
    "area_rule_mach1": {"length_m": round(L, 2), "volume_m3": round(V, 1), "max_area_m2": round(Ax.max(), 2), "inlet_capture_area_m2_estimate": round(A_capture, 2), "intake_face_x_m": round(float(x[i_in]), 2),
                        "wave_D_over_q_m2": round(Dq_yf23, 3), "sears_haack_D_over_q_m2": round(Dq_sh, 3),
                        "CD_wave": round(Dq_yf23 / S_ref, 4), "CD_wave_sears_haack": round(Dq_sh / S_ref, 4),
                        "CD_wave_sensitivity": sensitivity},
    "caveats": ["Wing/tail airfoils and all fuselage shapes are estimates.",
                "VLM is inviscid and linear: no stall, no vortex lift, no compressibility.",
                "Inlet capture area is read off the model, not published. Voxel steps are smoothed before differentiating; the result is a first estimate, not a calibrated number."],
}
json.dump(res, open(os.path.join(OUT, "aero_results.json"), "w"), indent=2)
print(json.dumps(res, indent=1))
