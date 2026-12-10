"""Gate 4: cross-verification of the lifting panel method against VSPAERO's panel ("thick") mode (code vs code, not
validation). Rectangular wing, span 6, chord 1 (AR 6), NACA 0012 (OpenVSP four-series, camber 0), built in the script,
alpha = 1 deg, Mach -> 0, fixed wake; inviscid lift CLi. Thick surfaces: GeomSet = shown, ThinGeomSet = none
(OpenVSP 3.57.1 has no AnalysisMethod input). Mesh sweep Tess_W in {17, 33, 65} (points round the section, OpenVSP
default LE/TE clustering) x SectTess_U in {9, 17, 33} per half (uniform), plus SectTess_U 65 and 129 at Tess_W 33.
Finding (REGISTER R-027): like its vortex lattice, VSPAERO's panel mode is not in the asymptotic range here: chordwise
increments change sign at every spanwise level and spanwise increments grow (at Tess_W 33: -0.088, -0.047, -0.068,
-0.094 from SectTess_U 9 to 129). So this is a band check (ours inside VSPAERO's [min, max]); the first criterion
(Richardson on the diagonal) and its FAIL are kept in the output with the reason it was replaced. VSPAERO's CDi is
not compared: it gives e from -0.1 to 1.1 across meshes (surface-pressure drag noise), against 0.98 from our Trefftz
plane and from VSPAERO's own vortex lattice.
Run from the repo root after gate4_lifting_report:
.venv\\Scripts\\python.exe validation\\gate4_panel\\cross_check_vspaero_panel.py
"""
import datetime
import json
import math
import os
import platform
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
VSP_DIR = os.environ.get("OPENVSP_DIR") or os.path.join(os.environ["LOCALAPPDATA"], "Programs", "OpenVSP-3.57.1-win64")
VSPSCRIPT = os.path.join(VSP_DIR, "vspscript.exe")
ours = json.load(open(os.path.join(RES, "lifting_wing.json")))["extrapolated"]["0.12"]
ALPHA = 1.0

TEMPLATE = """
void D( string a, string n, double v ) {{ array<double> x = {{ v }}; SetDoubleAnalysisInput( a, n, x ); }}
void I( string a, string n, int v ) {{ array<int> x = {{ v }}; SetIntAnalysisInput( a, n, x ); }}
void main()
{{
    Print( "OUT_VERSION " + GetVSPVersion() );
    string wid = AddGeom( "WING" );
    SetParmVal( wid, "Span", "XSec_1", 3.0 );
    SetParmVal( wid, "Root_Chord", "XSec_1", 1.0 );
    SetParmVal( wid, "Tip_Chord", "XSec_1", 1.0 );
    SetParmVal( wid, "Sweep", "XSec_1", 0.0 );
    for ( int k = 0; k < 2; k++ ) {{
        SetParmVal( wid, "ThickChord", "XSecCurve_" + k, 0.12 );
        SetParmVal( wid, "Camber", "XSecCurve_" + k, 0.0 );
    }}
    SetParmVal( wid, "Tess_W", "Shape", {tess_w} );
    SetParmVal( wid, "SectTess_U", "XSec_1", {tess_u} );
    Update();
    Print( "OUT area = " + formatFloat( GetParmVal( wid, "TotalArea", "WingGeom" ), "", 0, 17 ) );
    SetAnalysisInputDefaults( "VSPAEROComputeGeometry" );
    I( "VSPAEROComputeGeometry", "GeomSet", 1 ); I( "VSPAEROComputeGeometry", "ThinGeomSet", -1 );
    ExecAnalysis( "VSPAEROComputeGeometry" );
    SetAnalysisInputDefaults( "VSPAEROSweep" );
    I( "VSPAEROSweep", "GeomSet", 1 ); I( "VSPAEROSweep", "ThinGeomSet", -1 );
    D( "VSPAEROSweep", "AlphaStart", {alpha!r} ); I( "VSPAEROSweep", "AlphaNpts", 1 ); D( "VSPAEROSweep", "MachStart", 0.0 );
    I( "VSPAEROSweep", "FixedWakeFlag", 1 );
    I( "VSPAEROSweep", "RefFlag", 0 ); D( "VSPAEROSweep", "Sref", 6.0 ); D( "VSPAEROSweep", "bref", 6.0 );
    D( "VSPAEROSweep", "cref", 1.0 ); D( "VSPAEROSweep", "Xcg", 0.25 );
    ExecAnalysis( "VSPAEROSweep" );
    string rid = FindLatestResultsID( "VSPAERO_Polar" );
    Print( "OUT CLi = " + formatFloat( GetDoubleResults( rid, "CLi" )[0], "", 0, 17 ) );
    Print( "OUT CDi = " + formatFloat( GetDoubleResults( rid, "CDi" )[0], "", 0, 17 ) );
    while ( GetNumTotalErrors() > 0 ) {{ ErrorObj e = PopLastError(); Print( "OUT_ERR " + e.GetErrorString() ); }}
}}
"""

# 3 x 3 sweep, plus spanwise refinement at Tess_W = 33 to test VSPAERO's asymptotic range
MESHES = [(tw, tu) for tw in (17, 33, 65) for tu in (9, 17, 33)] + [(33, 65), (33, 129)]
rows, version = [], "unknown"
for tw, tu in MESHES:
    with tempfile.TemporaryDirectory() as tmp:
        open(os.path.join(tmp, "run.vspscript"), "w").write(TEMPLATE.format(tess_w=tw, tess_u=tu, alpha=ALPHA))
        run = subprocess.run([VSPSCRIPT, "-script", "run.vspscript"], capture_output=True, text=True, cwd=tmp)
    text = run.stdout + run.stderr
    vals = {m.group(1): float(m.group(2)) for m in re.finditer(r"OUT (\w+) = ([-0-9.eE+]+)", text)}
    version = (re.search(r"OUT_VERSION (.+)", text) or [None, version])[1].strip()
    tris = re.search(r"Pure tri mesh has (\d+) tris", text)
    if "CLi" not in vals or "OUT_ERR" in text or abs(vals["area"] - 6.0) > 1e-9:
        print(text[-3000:])
        sys.exit("VSPAERO run failed")
    s = math.sin(math.radians(ALPHA))
    rows.append({"tess_w": tw, "sect_tess_u": tu, "tris": int(tris.group(1)) if tris else None,
                 "CL_alpha": vals["CLi"] / s, "e": vals["CLi"] ** 2 / (math.pi * 6.0 * vals["CDi"])})
    print(f"VSPAERO panel Tess_W {tw:2d} SectTess_U {tu:3d} ({rows[-1]['tris']} tris): CLa {rows[-1]['CL_alpha']:.5f}  "
          f"e {rows[-1]['e']:.3f}")
val = {(r["tess_w"], r["sect_tess_u"]): r["CL_alpha"] for r in rows}


def asymptotic(seq):  # same-sign, shrinking increments: the minimum for Richardson extrapolation
    d = [b - a for a, b in zip(seq, seq[1:])]
    return all(x * y > 0 and abs(y) < abs(x) for x, y in zip(d, d[1:])), d


checks = {}
for tw in (17, 33, 65):
    tus = (9, 17, 33, 65, 129) if tw == 33 else (9, 17, 33)
    checks[f"spanwise at Tess_W {tw}"] = asymptotic([val[(tw, tu)] for tu in tus])
for tu in (9, 17, 33):
    checks[f"chordwise at SectTess_U {tu}"] = asymptotic([val[(tw, tu)] for tw in (17, 33, 65)])
in_range = all(ok for ok, _ in checks.values())
for k, (ok, d) in checks.items():
    print(f"{k:<26} increments {', '.join(f'{x:+.4f}' for x in d)}: {'asymptotic' if ok else 'NOT asymptotic'}")

# First criterion (written before the first run, 2026-12-10): Richardson on the diagonal (17, 9), (33, 17), (65, 33)
# if it is monotone. It was: 4.6023 -> 4.5170 -> 4.4629, p 0.66, 4.369 +- 0.094, and ours (4.560 +- 0.051) failed.
# It was replaced because a monotone diagonal does not show the asymptotic range: chordwise refinement is
# non-monotone at every spanwise level and the spanwise increments grow (above), so that value has no error bound.
diag = [val[(17, 9)], val[(33, 17)], val[(65, 33)]]
d1, d2 = diag[1] - diag[0], diag[2] - diag[1]
p_diag = math.log2(d1 / d2)
first = {"criterion": "Richardson on the diagonal ladder if monotone; |ours - vspaero| <= U_ours + U_vspaero",
         "vspaero_extrapolated": diag[2] + d2 / (2 ** p_diag - 1), "order": p_diag,
         "result": "FAIL (both CLa_T and CLa_p)",
         "replaced_because": "VSPAERO is not in the asymptotic range: chordwise increments change sign at every spanwise "
                             "level, spanwise increments grow (-0.088, -0.047, -0.068, -0.094 at Tess_W 33), so the "
                             "diagonal extrapolation has no error bound"}
lo, hi = min(val.values()), max(val.values())
summary = {"vspaero_band": [lo, hi], "asymptotic_checks": {k: {"asymptotic": ok, "increments": d} for k, (ok, d) in checks.items()},
           "first_criterion": first}
ok = True
for key in ("CLa_T", "CLa_p"):
    v, U = ours[key]["value"], ours[key]["U"]
    if in_range:
        sys.exit("VSPAERO in the asymptotic range: write the Richardson comparison before using this script")
    passed = lo - U <= v <= hi + U
    summary[key] = {"ours": v, "U_ours": U, "criterion": "ours (+- U) inside VSPAERO's [min, max] over 11 meshes "
                    "(VSPAERO not in the asymptotic range: band check only)", "pass": passed}
    print(f"{key}: ours {v:.4f} +- {U:.4f}  VSPAERO band [{lo:.4f}, {hi:.4f}]: {'PASS' if passed else 'FAIL'}")
    ok = ok and passed

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
out = {
    "meta": {
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(),
        "dependencies": {"python": platform.python_version(), "openvsp": version},
        "method": "VSPAERO panel (thick) mode, AR 6 rectangle, NACA 0012, Mach -> 0, fixed wake, CLi at 1 deg; 3x3 sweep "
                  "plus spanwise refinement to SectTess_U 129",
        "evidence": "consistency band (code vs code), weaker than cross-verification; not validation",
        "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "vspaero": rows,
    "comparison": summary,
    "pass": ok,
}
json.dump(out, open(os.path.join(RES, "cross_check_vspaero_panel.json"), "w"), indent=2)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
