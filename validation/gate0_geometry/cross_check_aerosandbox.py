"""Gate 0 step 0.1c: cross-verification of the planform against AeroSandbox (code vs code, not validation).

Reads validation/gate0_geometry/results/planform.json (written by gate0_planform_values), builds the same
trapezoid as an AeroSandbox wing, compares, writes results/cross_check_aerosandbox.json. Exit code 1 on failure.
Run from the repo root: .venv\\Scripts\\python.exe validation\\gate0_geometry\\cross_check_aerosandbox.py

Tolerance 1e-12 relative: both codes evaluate the same trapezoid in double precision with < 50 operations
per quantity; the worst conditioning (tip chord, a subtraction) is ~22, so the expected difference is
<= 50 * 22 * 1.1e-16 ~ 1.2e-13. 1e-12 leaves a margin of ~8.
"""
import datetime
import json
import math
import os
import platform
import subprocess
import sys

import aerosandbox as asb

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
TOL = 1e-12

ours = {k: v["value"] for k, v in json.load(open(os.path.join(RES, "planform.json")))["values"].items()}
b, cr, ct, x0 = ours["span_m"], ours["root_chord_m"], ours["tip_chord_m"], ours["apex_x_m"]
x_tip = x0 + b / 2 * math.tan(ours["le_sweep_rad"])

foil = asb.Airfoil("naca0004")  # planform quantities do not depend on the airfoil
wing = asb.Wing(
    symmetric=True,
    xsecs=[asb.WingXSec(xyz_le=[x0, 0, 0], chord=cr, airfoil=foil),
           asb.WingXSec(xyz_le=[x_tip, b / 2, 0], chord=ct, airfoil=foil)],
)
theirs = {
    "span_m": wing.span(),
    "area_m2": wing.area(),
    "aspect_ratio": wing.aspect_ratio(),
    "taper_ratio": wing.taper_ratio(),
    "mac_m": wing.mean_aerodynamic_chord(),
    # Area-weighted centroid of the LE line (chord fraction 0) = LE of the MAC for one trapezoid.
    "mac_le_x_m": float(wing.aerodynamic_center(chord_fraction=0.0)[0]),
}

rows, ok = {}, True
print(f"{'quantity':<14} {'yf23_physics':>22} {'AeroSandbox':>22} {'rel diff':>10}")
for k, v in theirs.items():
    v = float(v)
    rel = abs(v - ours[k]) / abs(ours[k])
    ok = ok and rel <= TOL
    rows[k] = {"yf23_physics": ours[k], "aerosandbox": v, "rel_diff": rel, "pass": bool(rel <= TOL)}
    print(f"{k:<14} {ours[k]:>22.15g} {v:>22.15g} {rel:>10.1e}")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
out = {
    "meta": {
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(),
        "dependencies": {"python": platform.python_version(), "aerosandbox": asb.__version__},
        "method": "AeroSandbox Wing geometry methods on the same trapezoid",
        "tolerances": {"rel": TOL},
        "assumptions": ["R-001", "R-002"],
        "evidence": "cross-verification (code vs code)",
        "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "comparison": rows,
    "pass": ok,
}
json.dump(out, open(os.path.join(RES, "cross_check_aerosandbox.json"), "w"), indent=2)
print("PASS" if ok else "FAIL", f"(tolerance {TOL:g} relative)")
sys.exit(0 if ok else 1)
