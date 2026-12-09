"""Gate 2: cross-verification of the rotational equations of motion against JSBSim (code vs code).

Body: jsbsim/aircraft/torque_free_body (no aero, engines or gear), principal moments 1000:2000:3000 slug ft^2.
JSBSim integrates I dw_i/dt = M - w_i x I w_i for the inertial body rate w_i = (pi, qi, ri), the same equation as
ours. We take JSBSim's w_i at t = 0 as our initial condition and compare 10 s of tumbling.

JSBSim settings: rotational-rate integrator Adams-Bashforth 4 (property value 5), dt = 1e-4 s.
Tolerance (set before running): 1e-6 rad/s absolute (|w| ~ 1.4 rad/s).
  AB4 starts from a constant derivative history, so its first ~3 steps are only Euler-accurate: local error
  ~ dt^2/2 |w''| ~ 0.5e-8 x 2 each, ~3e-8 in total, carried without growth (motion on a torus). AB4's own global
  error ~ C dt^4 T is negligible, and our DP5(4) reference is good to ~1e-10. 1e-6 leaves a margin of ~30.
Run from the repo root after building gate2_rigid_body_report:
  .venv\\Scripts\\python.exe validation\\gate2_rigid_body\\cross_check_jsbsim.py
"""
import datetime
import json
import os
import platform
import subprocess
import sys

import jsbsim

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RES = os.path.join(HERE, "results")
EXE = os.path.join(ROOT, "build", "core-dev", "validation", "gate2_rigid_body_report.exe")
TOL = 1e-6
DT, T, EVERY = 1e-4, 10.0, 100  # sample every 100 steps = 0.01 s

fdm = jsbsim.FGFDMExec(os.path.join(HERE, "jsbsim"), None)
fdm.set_debug_level(0)
fdm.set_aircraft_path("aircraft")
fdm.load_model("torque_free_body")
fdm.disable_output()
fdm.set_dt(DT)
fdm["simulation/integrator/rate/rotational"] = 5  # Adams-Bashforth 4
fdm["ic/h-sl-ft"] = 300000.0
fdm["ic/p-rad_sec"], fdm["ic/q-rad_sec"], fdm["ic/r-rad_sec"] = 1.0, 0.0, 1.0
fdm.run_ic()


def wi():
    return [fdm["velocities/pi-rad_sec"], fdm["velocities/qi-rad_sec"], fdm["velocities/ri-rad_sec"]]


times, jsb = [fdm.get_sim_time()], [wi()]
n_steps = int(round(T / DT))
for k in range(1, n_steps + 1):
    fdm.run()
    if k % EVERY == 0:
        times.append(fdm.get_sim_time())
        jsb.append(wi())
w0 = jsb[0]

ours_file = os.path.join(RES, "torque_free_ours.json")
os.makedirs(RES, exist_ok=True)
subprocess.run([EXE, "torque_free", "1000", "2000", "3000", *(repr(c) for c in w0), repr(T), str(len(times) - 1),
                ours_file], check=True)
ours = json.load(open(ours_file))
worst, worst_t = 0.0, 0.0
for t_j, w_j, t_o, w_o in zip(times, jsb, ours["t"], ours["w"]):
    assert abs(t_j - t_o) < 1e-9, (t_j, t_o)
    d = max(abs(a - b) for a, b in zip(w_j, w_o))
    if d > worst:
        worst, worst_t = d, t_j
ok = worst <= TOL
print(f"JSBSim {jsbsim.__version__}, AB4, dt = {DT:g} s: initial inertial rate {w0}")
print(f"  worst |w_JSBSim - w_ours| = {worst:.2e} rad/s at t = {worst_t:.2f} s over {len(times)} samples")
print("PASS" if ok else "FAIL", f"(tolerance {TOL:g} rad/s)")

git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=ROOT).stdout.strip()
json.dump({
    "meta": {
        "git_commit": git("rev-parse", "HEAD"), "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
        "os": platform.platform(), "dependencies": {"python": platform.python_version(), "jsbsim": jsbsim.__version__},
        "method": "JSBSim torque_free_body, AB4 rotational-rate integrator, dt 1e-4 s, vs yf23_physics DP5(4) 1e-13",
        "tolerances": {"abs_rad_s": TOL}, "evidence": "cross-verification (code vs code)", "units": "SI",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    },
    "initial_inertial_rate_rad_s": w0, "samples": len(times), "worst_abs_diff_rad_s": worst, "worst_at_t_s": worst_t,
    "pass": ok,
}, open(os.path.join(RES, "cross_check_jsbsim.json"), "w"), indent=2)
sys.exit(0 if ok else 1)
