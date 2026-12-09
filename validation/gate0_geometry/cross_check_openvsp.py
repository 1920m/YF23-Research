"""Gate 0 step 0.5: cross-verification of the planform against OpenVSP (code vs code, not validation).

OpenVSP gets only span, root chord, tip chord, LE sweep and apex x from yf23_physics
(results/planform.json). It must give back the published area (950 ft2) and TE sweep (-40 deg),
plus the same AR, taper and MAC. Also saves results/yf23_planform.vsp3, the start of the OpenVSP twin.
Run from the repo root: .venv\\Scripts\\python.exe validation\\gate0_geometry\\cross_check_openvsp.py
OpenVSP location: OPENVSP_DIR, else %LOCALAPPDATA%\\Programs\\OpenVSP-3.57.1-win64 (docs/SETUP.md).

Tolerance 1e-12 relative: same reasoning as the AeroSandbox check (double precision, < 50 operations,
conditioning <= 22). The TE sweep goes through atan of a difference of chords; d(atan)/dx <= 1, so the
bound holds for it too.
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
TOL = 1e-12
VSP_DIR = os.environ.get("OPENVSP_DIR") or os.path.join(os.environ["LOCALAPPDATA"], "Programs", "OpenVSP-3.57.1-win64")
VSPSCRIPT = os.path.join(VSP_DIR, "vspscript.exe")

ours = {k: v["value"] for k, v in json.load(open(os.path.join(RES, "planform.json")))["values"].items()}
vsp3 = os.path.join(RES, "yf23_planform.vsp3").replace("\\", "/")

script = f"""
void Out( string k, double v ) {{ Print( "OUT " + k + " = " + formatFloat( v, "", 0, 17 ) ); }}
void main()
{{
    Print( "OUT_VERSION " + GetVSPVersion() );
    string wid = AddGeom( "WING", "" );
    SetGeomName( wid, "YF23_trapezoid" );
    SetDriverGroup( wid, 1, SPAN_WSECT_DRIVER, ROOTC_WSECT_DRIVER, TIPC_WSECT_DRIVER );
    Update();
    SetParmVal( wid, "Span", "XSec_1", {ours['span_m'] / 2!r} );
    SetParmVal( wid, "Root_Chord", "XSec_1", {ours['root_chord_m']!r} );
    SetParmVal( wid, "Tip_Chord", "XSec_1", {ours['tip_chord_m']!r} );
    SetParmVal( wid, "Sweep", "XSec_1", {math.degrees(ours['le_sweep_rad'])!r} );
    SetParmVal( wid, "Sweep_Location", "XSec_1", 0.0 );
    SetParmVal( wid, "Sec_Sweep_Location", "XSec_1", 1.0 );
    SetParmVal( wid, "X_Rel_Location", "XForm", {ours['apex_x_m']!r} );
    Update();
    Out( "span_m", GetParmVal( wid, "TotalSpan", "WingGeom" ) );
    Out( "area_m2", GetParmVal( wid, "TotalArea", "WingGeom" ) );
    Out( "aspect_ratio", GetParmVal( wid, "TotalAR", "WingGeom" ) );
    Out( "mac_m", GetParmVal( wid, "MAC", "WingGeom" ) );
    Out( "taper_ratio", GetParmVal( wid, "Taper", "XSec_1" ) );
    Out( "te_sweep_deg", GetParmVal( wid, "Sec_Sweep", "XSec_1" ) );
    WriteVSPFile( "{vsp3}", SET_ALL );
}}
"""

with tempfile.TemporaryDirectory() as tmp:
    path = os.path.join(tmp, "planform.vspscript")
    open(path, "w").write(script)
    run = subprocess.run([VSPSCRIPT, "-script", path], capture_output=True, text=True, cwd=tmp)
text = run.stdout + run.stderr
theirs = {m.group(1): float(m.group(2)) for m in re.finditer(r"OUT (\w+) = ([-0-9.eE+]+)", text)}
version = (re.search(r"OUT_VERSION (.+)", text) or [None, "unknown"])[1].strip()
if "te_sweep_deg" not in theirs:
    print(text)
    sys.exit("OpenVSP run failed")
theirs["te_sweep_rad"] = math.radians(theirs.pop("te_sweep_deg"))

rows, ok = {}, True
print(version)
print(f"{'quantity':<14} {'yf23_physics':>22} {'OpenVSP':>22} {'rel diff':>10}")
for k, v in theirs.items():
    rel = abs(v - ours[k]) / abs(ours[k])
    ok = ok and rel <= TOL
    rows[k] = {"yf23_physics": ours[k], "openvsp": v, "rel_diff": rel, "pass": rel <= TOL}
    print(f"{k:<14} {ours[k]:>22.15g} {v:>22.15g} {rel:>10.1e}")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
out = {
    "meta": {
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(),
        "dependencies": {"python": platform.python_version(), "openvsp": version},
        "method": "OpenVSP WING from span, root/tip chord, LE sweep; TotalArea, TotalSpan, TotalAR, MAC, Taper, Sec_Sweep at TE",
        "tolerances": {"rel": TOL},
        "assumptions": ["R-001", "R-002"],
        "evidence": "cross-verification (code vs code)",
        "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "comparison": rows,
    "pass": ok,
}
json.dump(out, open(os.path.join(RES, "cross_check_openvsp.json"), "w"), indent=2)
print("PASS" if ok else "FAIL", f"(tolerance {TOL:g} relative); saved {vsp3}")
sys.exit(0 if ok else 1)
