"""Stage 4 warm-up: prove JSBSim works and see what a flight model run looks like.

Uses the F-16 that ships inside the jsbsim Python package (a real, well-built
JSBSim model) as the template the YF-23 model will copy the structure of.
Run:  python sim/jsbsim_check.py
"""
import os
import jsbsim
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = jsbsim.get_default_root_dir()
print("JSBSim data folder:", root)
print("Example aircraft to study:", os.path.join(root, "aircraft", "f16", "f16.xml"))

fdm = jsbsim.FGFDMExec(None)
fdm.set_debug_level(0)
fdm.load_model("f16")
fdm["ic/h-sl-ft"] = 20000
fdm["ic/vc-kts"] = 350
fdm.run_ic()
fdm["propulsion/set-running"] = -1
fdm.run()
fdm["simulation/do_simple_trim"] = 1   # trim: find throttle + elevator for steady level flight
de_trim = fdm["fcs/elevator-cmd-norm"]
print("trimmed: alpha %.2f deg, elevator %.3f, throttle %.2f" % (fdm["aero/alpha-deg"], de_trim, fdm["fcs/throttle-cmd-norm"]))

t, alt, mach, theta = [], [], [], []
while fdm.get_sim_time() < 30:
    s = fdm.get_sim_time()
    fdm["fcs/elevator-cmd-norm"] = de_trim + (-0.2 if 5 < s < 6 else 0.0)  # short pull: a pitch "doublet" input
    fdm.run()
    t.append(s); alt.append(fdm["position/h-sl-ft"]); mach.append(fdm["velocities/mach"]); theta.append(fdm["attitude/theta-deg"])

fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
for a, y, lab in zip(ax, (alt, mach, theta), ("altitude (ft)", "Mach", "pitch angle (deg)")):
    a.plot(t, y); a.set_ylabel(lab); a.grid(alpha=.3)
ax[-1].set_xlabel("time (s)")
fig.suptitle("JSBSim F-16 example: trimmed level flight, then a 1 s pull at t = 5 s")
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "jsbsim_check.png")
fig.savefig(out, dpi=110); print("saved", out)
