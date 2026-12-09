"""Gate 3: cross-verification of the vortex lattice against AeroSandbox's VLM (code vs code, not validation).

Same flat YF-23 trapezoid (numbers from validation/gate0_geometry/results/planform.json), wing alone, alpha = 0.5 deg.
AeroSandbox uses horseshoe vortices, ours uses vortex rings: two discretisations of the same continuous model, so
their mesh-converged values must agree; individual meshes need not.
Criterion: each code is refined by factors of 2 and Richardson-extrapolated (observed order); the two extrapolated
values must agree within U_ours + U_asb, where U = |finest - extrapolated| is each code's discretisation-error
estimate.
Run from the repo root after gate3_vlm_report: .venv\\Scripts\\python.exe validation\\gate3_vlm\\cross_check_aerosandbox.py
"""
import datetime
import json
import math
import os
import platform
import subprocess
import sys

import aerosandbox as asb
import aerosandbox.numpy as anp

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
P = {k: v["value"] for k, v in json.load(open(os.path.join(HERE, "..", "gate0_geometry", "results", "planform.json")))["values"].items()}
ours_run = json.load(open(os.path.join(RES, "vlm_convergence.json")))
ALPHA = 0.5

b, cr, ct, tle, x0 = P["span_m"], P["root_chord_m"], P["tip_chord_m"], math.tan(P["le_sweep_rad"]), P["apex_x_m"]
mac, x_ref = P["mac_m"], P["mac_le_x_m"] + 0.25 * P["mac_m"]
wing = asb.Wing(name="yf23_trapezoid", symmetric=True, xsecs=[
    asb.WingXSec(xyz_le=[x0, 0, 0], chord=cr, airfoil=asb.Airfoil("naca0010")),  # symmetric: flat camber line
    asb.WingXSec(xyz_le=[x0 + b / 2 * tle, b / 2, 0], chord=ct, airfoil=asb.Airfoil("naca0010")),
])
plane = asb.Airplane(wings=[wing], s_ref=P["area_m2"], c_ref=mac, b_ref=b, xyz_ref=[x_ref, 0, 0])


def richardson(f):
    """Observed order and extrapolated value from the last three of a ratio-2 ladder."""
    d1, d2 = f[-2] - f[-3], f[-1] - f[-2]
    p = math.log2(d1 / d2)
    ext = f[-1] + d2 / (2 ** p - 1)
    return p, ext, abs(f[-1] - ext)


rows = []
for nc, ns_half in [(2, 4), (4, 8), (8, 16), (16, 32)]:
    r = asb.VortexLatticeMethod(plane, asb.OperatingPoint(velocity=10.0, alpha=ALPHA), xyz_ref=[x_ref, 0, 0],
                                spanwise_resolution=ns_half, chordwise_resolution=nc,
                                chordwise_spacing_function=anp.linspace).run()
    CLa = float(r["CL"]) / math.sin(math.radians(ALPHA))
    Cma = float(r["Cm"]) / math.sin(math.radians(ALPHA))
    rows.append({"nc": nc, "ns": 2 * ns_half, "CL_alpha": CLa, "Cm_alpha": Cma, "x_np_m": x_ref - Cma / CLa * mac})
    print(f"AeroSandbox {nc:2d}x{2 * ns_half:<3d} CLa {CLa:.5f}  Cma {Cma:+.5f}  x_np {rows[-1]['x_np_m']:.4f} m")

ours = ours_run["cases"]["yf23_trapezoid"]
summary, ok = {}, True
for q in ["CL_alpha", "x_np_m"]:
    po, eo, uo = richardson([r[q] for r in ours])
    pa, ea, ua = richardson([r[q] for r in rows])
    diff = abs(eo - ea)
    passed = diff <= uo + ua
    ok = ok and passed
    summary[q] = {"ours": {"order": po, "extrapolated": eo, "U": uo, "finest": ours[-1][q]},
                  "aerosandbox": {"order": pa, "extrapolated": ea, "U": ua, "finest": rows[-1][q]},
                  "abs_diff": diff, "allowed": uo + ua, "pass": passed}
    print(f"{q:<9} ours {eo:.5f} (p {po:.2f}, U {uo:.1e})  AeroSandbox {ea:.5f} (p {pa:.2f}, U {ua:.1e})"
          f"  diff {diff:.1e} <= {uo + ua:.1e}: {'PASS' if passed else 'FAIL'}")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
out = {
    "meta": {
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(),
        "dependencies": {"python": platform.python_version(), "aerosandbox": asb.__version__},
        "method": "AeroSandbox VortexLatticeMethod (horseshoes), flat trapezoid wing alone, cosine spanwise per half, "
                  "uniform chordwise; CL_alpha = CL/sin(0.5 deg); Richardson with observed order on the last 3 meshes",
        "criterion": "|ext_ours - ext_asb| <= |finest-ext|_ours + |finest-ext|_asb",
        "assumptions": ["R-001", "R-002", "R-026"],
        "evidence": "cross-verification (code vs code)",
        "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "aerosandbox": rows,
    "comparison": summary,
    "pass": ok,
}
json.dump(out, open(os.path.join(RES, "cross_check_aerosandbox.json"), "w"), indent=2)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
