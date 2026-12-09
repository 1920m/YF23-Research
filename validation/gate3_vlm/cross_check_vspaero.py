"""Gate 3: cross-verification of the vortex lattice against VSPAERO (OpenVSP's VLM; code vs code, not validation).

Uses the Gate 0 OpenVSP twin validation/gate0_geometry/results/yf23_planform.vsp3 (same trapezoid; symmetric NACA
section, so VSPAERO's camber surface is flat), copied to a temporary folder because VSPAERO writes its files next to
the model. alpha = 0.5 deg, Mach -> 0, fixed wake; inviscid coefficients CLi and CMiy.
Finding (REGISTER R-027): VSPAERO shows no asymptotic mesh convergence on this planform. Chordwise refinement raises
CL_alpha, spanwise refinement lowers it, and at 128-256 spanwise panels per half the values scatter by ~2 % with no
consistent direction; a 1000x tighter GMRES tolerance changes them only by ~1e-4, so it is discretisation, not solver
noise. Richardson extrapolation is therefore not possible for VSPAERO, and this is a band check only:
mesh sweep Tess_W = 2 nc + 1 in {17, 33, 65} (LE/TE clustering 0.25, OpenVSP default) x SectTess_U = ns/2 + 1 in
{33, 65, 129} per half (uniform); criterion: our Richardson-extrapolated value lies inside VSPAERO's [min, max].
The quantitative cross-verification is cross_check_aerosandbox.py.
Run from the repo root after gate3_vlm_report: .venv\\Scripts\\python.exe validation\\gate3_vlm\\cross_check_vspaero.py
"""
import datetime
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
VSP_DIR = os.environ.get("OPENVSP_DIR") or os.path.join(os.environ["LOCALAPPDATA"], "Programs", "OpenVSP-3.57.1-win64")
VSPSCRIPT = os.path.join(VSP_DIR, "vspscript.exe")
P = {k: v["value"] for k, v in json.load(open(os.path.join(HERE, "..", "gate0_geometry", "results", "planform.json")))["values"].items()}
VSP3 = os.path.join(HERE, "..", "gate0_geometry", "results", "yf23_planform.vsp3")
ours_run = json.load(open(os.path.join(RES, "vlm_convergence.json")))
ALPHA = 0.5
mac, x_ref = P["mac_m"], P["mac_le_x_m"] + 0.25 * P["mac_m"]

TEMPLATE = """
void D( string n, double v ) {{ array<double> a = {{ v }}; SetDoubleAnalysisInput( "VSPAEROSweep", n, a ); }}
void I( string n, int v ) {{ array<int> a = {{ v }}; SetIntAnalysisInput( "VSPAEROSweep", n, a ); }}
void main()
{{
    Print( "OUT_VERSION " + GetVSPVersion() );
    ReadVSPFile( "yf23_planform.vsp3" );
    string wid = FindGeoms()[0];
    SetParmVal( wid, "Tess_W", "Shape", {tess_w} );
    SetParmVal( wid, "SectTess_U", "XSec_1", {tess_u} );
    Update();
    SetAnalysisInputDefaults( "VSPAEROComputeGeometry" );
    ExecAnalysis( "VSPAEROComputeGeometry" );
    SetAnalysisInputDefaults( "VSPAEROSweep" );
    D( "AlphaStart", {alpha!r} ); I( "AlphaNpts", 1 ); D( "MachStart", 0.0 ); I( "FixedWakeFlag", 1 );
    I( "RefFlag", 0 ); D( "Sref", {S!r} ); D( "bref", {b!r} ); D( "cref", {c!r} ); D( "Xcg", {x!r} );
    ExecAnalysis( "VSPAEROSweep" );
    string rid = FindLatestResultsID( "VSPAERO_Polar" );
    Print( "OUT CLi = " + formatFloat( GetDoubleResults( rid, "CLi" )[0], "", 0, 17 ) );
    Print( "OUT CMiy = " + formatFloat( GetDoubleResults( rid, "CMiy" )[0], "", 0, 17 ) );
}}
"""


def richardson(f):
    d1, d2 = f[-2] - f[-3], f[-1] - f[-2]
    p = math.log2(d1 / d2)
    ext = f[-1] + d2 / (2 ** p - 1)
    return p, ext, abs(f[-1] - ext)


MESHES = [(nc, ns) for nc in (8, 16, 32) for ns in (64, 128, 256)]


rows, version = [], "unknown"
with tempfile.TemporaryDirectory() as tmp:
    shutil.copy(VSP3, tmp)
    for nc, ns in MESHES:
        script = TEMPLATE.format(tess_w=2 * nc + 1, tess_u=ns // 2 + 1, alpha=ALPHA, S=P["area_m2"], b=P["span_m"],
                                 c=mac, x=x_ref)
        open(os.path.join(tmp, "run.vspscript"), "w").write(script)
        run = subprocess.run([VSPSCRIPT, "-script", "run.vspscript"], capture_output=True, text=True, cwd=tmp)
        text = run.stdout + run.stderr
        vals = {m.group(1): float(m.group(2)) for m in re.finditer(r"OUT (\w+) = ([-0-9.eE+]+)", text)}
        version = (re.search(r"OUT_VERSION (.+)", text) or [None, version])[1].strip()
        if "CLi" not in vals:
            print(text[-3000:])
            sys.exit("VSPAERO run failed")
        s = math.sin(math.radians(ALPHA))
        CLa, Cma = vals["CLi"] / s, vals["CMiy"] / s
        rows.append({"nc": nc, "ns": ns, "tess_w": 2 * nc + 1, "sect_tess_u": ns // 2 + 1, "CL_alpha": CLa,
                     "Cm_alpha": Cma, "x_np_m": x_ref - Cma / CLa * mac})
        print(f"VSPAERO {nc:2d}x{ns:<3d} CLa {CLa:.5f}  Cma {Cma:+.5f}  x_np {rows[-1]['x_np_m']:.4f} m")

ours = ours_run["cases"]["yf23_trapezoid"]
summary, ok = {}, True
for q in ["CL_alpha", "x_np_m"]:
    po, eo, uo = richardson([r[q] for r in ours])
    lo, hi = min(r[q] for r in rows), max(r[q] for r in rows)
    passed = lo <= eo <= hi
    ok = ok and passed
    summary[q] = {"ours": {"order": po, "extrapolated": eo, "U": uo, "finest": ours[-1][q]},
                  "vspaero_band": [lo, hi], "band_half_width_rel": (hi - lo) / (hi + lo), "pass": passed}
    print(f"{q:<9} ours {eo:.5f} (p {po:.2f}, U {uo:.1e})  VSPAERO band [{lo:.5f}, {hi:.5f}]: {'PASS' if passed else 'FAIL'}")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=HERE).stdout.strip()
out = {
    "meta": {
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(),
        "dependencies": {"python": platform.python_version(), "openvsp": version},
        "method": "VSPAERO VLM (thin surface) on yf23_planform.vsp3, Mach -> 0, fixed wake, CLi and CMiy at 0.5 deg; "
                  "3x3 mesh sweep (no asymptotic convergence: R-027)",
        "criterion": "our Richardson-extrapolated value inside VSPAERO's [min, max] over the mesh sweep",
        "assumptions": ["R-001", "R-002", "R-026", "R-027"],
        "evidence": "consistency band (code vs code), weaker than cross-verification",
        "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "vspaero": rows,
    "comparison": summary,
    "pass": ok,
}
json.dump(out, open(os.path.join(RES, "cross_check_vspaero.json"), "w"), indent=2)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
