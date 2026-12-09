# Research Roadmap — YF-23 Flight & Signature Simulator

> Companion to the README. Each gate is one module: the question it answers, the method, and the pass/fail targets it must hit before we build on it. Gates are done in order; we write each one together.

---

## Gate 0 — Geometry and reference values
**Question:** Is our YF-23 the right shape and size?
**Method:** Planform from published span, area and ±40° sweeps; model refined in Blender against photos and 3-views.
**Targets:** length 20.55 m, span 13.28 m, height 4.24 m; wing area within the published 900–950 ft²; tail cant 50°. Reference chord, aspect ratio and neutral-point inputs derived by hand and by code, agreeing exactly.

## Gate 1 — Atmosphere
**Question:** What air is the aircraft flying through?
**Method:** ISA 1976, hydrostatic equation layer by layer.
**Targets:** match the published ISA tables (sea level, 11 km tropopause, 20 km) to 5 significant figures.

## Gate 2 — Rigid-body flight dynamics
**Question:** Does the 6-DOF integrator move a body correctly?
**Method:** Newton–Euler in body axes, quaternion attitude, RK4 then adaptive RK45.
**Targets:** free fall matches ½gt²; torque-free spinning body conserves energy and angular momentum; quaternion stays unit length; convergence order measured.

## Gate 3 — Low-speed aerodynamics (vortex lattice)
**Question:** How much lift and pitching moment does the wing make?
**Method:** Horseshoe-vortex lattice (Biot–Savart, Katz & Plotkin).
**Targets:** high-aspect-ratio limit → 2π per rad; classic textbook swept-wing case; YF-23 lift slope vs Helmbold formula; mesh-convergence study.

## Gate 4 — Compressibility and drag
**Question:** What happens near and above Mach 1?
**Method:** Prandtl–Glauert and Ackeret corrections, skin-friction build-up, von Kármán slender-body wave drag (area rule).
**Targets:** Sears–Haack body exact result; drag rise in the right Mach range; comparison with published supercruise (Mach 1.5 with PAV-1, about Mach 1.7 with PAV-2).

## Gate 5 — Trim, stability and the flight model
**Question:** Can it fly steady, and how does it respond?
**Method:** Trim solver, linearisation, eigenvalues (short period, phugoid, Dutch roll).
**Targets:** cross-check against JSBSim with the same coefficients; modes behave as theory predicts.

## Gate 6 — Fly-by-wire
**Question:** How do you fly an aircraft that is unstable in pitch?
**Method:** Pitch stability augmentation (PID, then LQR), ruddervator mixing.
**Targets:** stable, damped response across the speed range; handling-quality criteria from the literature.

## Gate 7 — Radar cross-section
**Question:** How visible is this shape to radar, and why?
**Method:** Physical optics (PO) on surface facets → Ufimtsev's Physical Theory of Diffraction (edge waves) → shooting-and-bouncing rays on the GPU for multi-bounce (intakes, tail/body corners).
**Targets:** sphere vs the exact Mie series; flat plate vs closed form; dihedral and trihedral corner reflectors; then YF-23 RCS maps vs frequency and angle.

## Gate 8 — Fly it and validate
**Question:** Does the whole thing match the real aircraft?
**Method:** End-to-end flights in our sim, JSBSim and Flyout; visualised in Blender.
**Targets:** every published YF-23 figure tabulated against our result, with error bars and a stated reason for each difference.
