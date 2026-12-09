# Research Roadmap: YF-23 Flight & Signature Simulator

> The master plan: 20 gates in six parts, done in order, each written together. A gate is one module: the question it answers, the method, and the evidence it must produce before anything is built on it.
>
> The research purpose, questions and scope are in [`docs/research/CHARTER.md`](docs/research/CHARTER.md). How every gate is done (13 stages, test classes, tolerances, evidence labels, uncertainty, reproducibility) is in [`docs/research/METHODOLOGY.md`](docs/research/METHODOLOGY.md). Units and frames are in [`docs/CONVENTIONS.md`](docs/CONVENTIONS.md). Open limits are in [`docs/research/REGISTER.md`](docs/research/REGISTER.md).

## How to read a gate
- **Verification tags:**
  - **[E]** exact solution of the model;
  - **[A]** asymptotic or approximate result;
  - **[C]** convergence;
  - **[P]** property (conservation, symmetry);
  - **[R]** published reference table or implementation;
  - **[S]** statistical.
- **Three kinds of evidence, never mixed:**
  - **Cross-check** = our code vs another code;
  - **Validation** = vs independent experiment;
  - **Calibration** data never doubles as validation.
- **No experiment, no "validated":** a result with no independent experiment is labelled *numerically verified, experimentally unvalidated*.
- **Reference configurations first:** the YF-23 has no public wind-tunnel or flight-test data, so each method is validated on a public case first, then applied to the YF-23 with its uncertainty. The specific reports are confirmed in each gate's literature review.
- **Cost** figures are order-of-magnitude estimates for the development laptop (4-core i7-8650U, 16 GB). Each gate replaces them with measured numbers.
- **Status** follows `METHODOLOGY.md` §5. All gates are currently **Planned**.

## Dependencies
```
0 → 1 → 2 ──────────────────────────────────────┐
0 → 3 → 4 → 5 → 6 → 7 ─┐                         │
0 → 8 ─────────────────┼→ 10 → 11 → 12            │
1 → 9 ─────────────────┴→ 13 (needs 7, 9, 10) ←──┘
3 (unsteady) + 8 → 14 → aero database v2 → recheck 10–13
0 → 15 → 16 → 17          (radar: independent of the flight chain)
all → 18 → 19
```
We follow 0 → 19 in order. The radar gates need only Gate 0, so they may move earlier if useful.

## Public reference configurations
| Part | Reference with public experimental or published data | Gates |
|---|---|---|
| Aerodynamics | NACA/NASA low-aspect-ratio delta and diamond wings (candidate: NASA 65° delta wing, VFE-2); Polhamus vortex-lift data (NASA TN D-3767) | 3–6 |
| CFD | ONERA M6 wing (AGARD AR-138, wind tunnel) | 6 |
| Flight chain | F-16 model of Stevens, Lewis & Johnson (data from NASA TP-1538): published trim, linear models, control examples | 7, 8, 10, 11 |
| Propulsion | Mattingly's worked examples; NASA pyCycle example cycles; a public engine with published off-design data | 9 |
| Aeroelasticity | AGARD 445.6 wing (AGARD-R-765, measured flutter); Goland wing (code-to-code) | 14 |
| Radar | Mie sphere; measured flat plates; EMCC benchmark targets (Woo et al. 1993) | 15–17 |

---

# Part I: Foundations

### Gate 0: Geometry and reference values
- **Status:** Planned (next).
- **Question:** Is our YF-23 the right shape and size, and what are its reference values?
- **Prerequisites:** plane geometry, integration over an area, centroids.
- **Steps:**
  - **0.1** Planform mathematics: the first C++ module; creates `physics/CMakeLists.txt`.
  - **0.2** Provenance schema (A–D classes) for `yf23_specs.json`, plus its loader.
  - **0.3** Mesh I/O (tinygltf) and mesh measurement.
  - **0.4** Master shape refined in `blender/yf23_master.blend`.
  - **0.5** OpenVSP parametric twin, for VSPAERO.
- **Assumptions:** the wing is a trapezoid extended through the fuselage with ±40° edges; S = 950 ft² by definition; frames as in `CONVENTIONS.md`.
- **Verification:**
  - [E] hand = code for c_r 12.2175 m, c_t 1.0743 m, λ 0.0879, AR 1.9982, MAC 8.2029 m, ȳ 2.3922 m, x_LE(MAC) 7.9173 m, with tolerance from rounding × conditioning;
  - [E] the general formulas at λ = 1 (rectangle) and λ = 0 (triangle);
  - [P] the half-chord line is unswept for ±40° edges;
  - [E] mesh volume and area of exact solids (divergence theorem);
  - [P] G↔B frame round trip.
- **Cross-check:** AeroSandbox and OpenVSP reference values of the same planform.
- **Validation:** none possible for the planform: span, area and sweeps are *inputs*. The mesh's length (published 20.55 m), span (13.28 m), height (4.24 m) and tail cant (50°) are a consistency check of a hobby model (class C), not validation.
- **Uncertainty:** apex position (R-001), 900 vs 950 ft² (R-002), airfoil (R-003), mesh fidelity (R-004).
- **Cost:** seconds.
- **Outputs:** planform figure, reference-value table, mesh dimension table.
- **Acceptance:** all [E]/[P] tests pass; the SymPy audit of the planform formulas matches; the specs are migrated; mesh dimensions are reported with their class.

### Gate 1: Atmosphere
- **Question:** What air is the aircraft flying through?
- **Prerequisites:** hydrostatics, the ideal-gas law, first-order ODEs.
- **Method:** US Standard Atmosphere 1976, 0–86 km, layer by layer (geopotential altitude); speed of sound; Sutherland viscosity; Reynolds number per metre.
- **Assumptions:** dry air, hydrostatic equilibrium, a standard day.
- **Verification:**
  - [R] the USSA 1976 tables at 0, 11, 20, 32 and 47 km to 5 significant figures;
  - [E] hydrostatic residual dp/dH + ρg₀ = 0;
  - [P] continuity at layer boundaries;
  - [E] geometric ↔ geopotential altitude conversion.
- **Validation:** ISA is a defined standard, not a measurement. Its model-form uncertainty is the real day, handled with ±ΔT scenarios. Sutherland's law vs measured air viscosity.
- **Cost:** negligible.
- **Acceptance:** the tables are reproduced; the scenario interface exists for later gates.

### Gate 2: Rigid-body 6-DOF
- **Question:** Does the integrator move a rigid body correctly?
- **Prerequisites:** Newton–Euler equations in a rotating frame, quaternion algebra, Runge–Kutta theory, error and order.
- **Method:** equations of motion in the flight body frame B; quaternion attitude; RK4, then adaptive Dormand–Prince RK45. Flat Earth (NED) first, then a round, rotating Earth (WGS-84) for long supercruise legs.
- **Verification:**
  - [E] free fall and the vacuum projectile;
  - [E] torque-free asymmetric body vs the Jacobi elliptic-function solution;
  - [E] symmetric-top precession rate;
  - [A] intermediate-axis growth rate (linearised);
  - [C] observed order 4 (RK4) and 5 (DP5, fixed step); global error ∝ tolerance when adaptive;
  - [P] energy and angular-momentum drift shrinking at the method's order (Runge–Kutta methods do not conserve them exactly);
  - [P] quaternion norm with and without renormalisation;
  - [E] circular-orbit period under spherical gravity (round-Earth step).
- **Cross-check:** a JSBSim ballistic case.
- **Validation:** not applicable (Newtonian mechanics taken as established).
- **Cost:** seconds.
- **Acceptance:** observed orders within the stated band; every [E] passes.

# Part II: Aerodynamics

### Gate 3: Vortex lattice (steady and unsteady)
- **Question:** How much lift, moment and stability do the wing and tails make?
- **Prerequisites:** potential flow, circulation, Kutta condition, the Biot–Savart law, dense linear systems.
- **Method:**
  - horseshoe and ring-vortex lattice for the full configuration, including the 50° canted tails;
  - static, lateral and rate derivatives;
  - Polhamus leading-edge-suction analogy for vortex lift;
  - unsteady vortex lattice (time-stepping wake), for rate derivatives and Gate 14.
- **Assumptions:** incompressible, inviscid, attached flow; thin lifting surfaces; small disturbances.
- **Verification:**
  - [E] Biot–Savart of a straight segment vs closed form;
  - [E] 2D lumped vortex (vortex at ¼ chord, control point at ¾) gives exactly 2π;
  - [A] high-aspect-ratio elliptic wing → 2πA/(A+2); low-aspect-ratio → πA/2 (limits, not exact);
  - [P] symmetry;
  - [C] mesh convergence with Richardson extrapolation where monotone;
  - [A] unsteady: the Wagner indicial response for a 2D impulsive start.
- **Cross-check:** VSPAERO; AeroSandbox (2.68/rad, neutral point ≈ 10.56 m); the semi-empirical Helmbold formula (2.60/rad).
- **Validation:** delta- and diamond-wing tunnel data; Polhamus. YF-23 results are labelled "validated on similar planforms, unvalidated for the YF-23".
- **Uncertainty:** airfoil and camber (R-003); vortex lift is semi-empirical; apex position (R-001).
- **Cost:** N ≈ 10³–5·10³ panels: seconds to minutes.
- **Acceptance:** [E]/[A] tests pass; the convergence study is done; validation on at least one reference wing, with discrepancies explained.

### Gate 4: 3D panel method
- **Question:** What do thickness and the fuselage add, and where is the pressure?
- **Prerequisites:** Green's identities, source and doublet singularities, boundary integral equations.
- **Method:** constant-strength source–doublet panels with Dirichlet boundary condition, Kutta condition and wake; surface pressure coefficient Cp.
- **Verification:**
  - [E] sphere Cp = 1 − (9/4)sin²θ;
  - [E] prolate spheroid;
  - [E] Rankine body;
  - [P] zero net force on a closed body (d'Alembert);
  - [C] convergence;
  - thin-wing limit → vortex lattice (approximate; conditioning documented).
- **Cross-check:** VSPAERO panel mode.
- **Validation:** measured pressure distributions on wings and bodies. Separated flow is outside the model.
- **Cost:** N ≈ 10⁴ panels: dense storage ~1–3 GB, minutes with multithreaded LAPACK.
- **Acceptance:** exact cases pass; YF-23 Cp map produced with its limits stated.

### Gate 5: Compressibility and drag (linear theory)
- **Question:** What happens near and above Mach 1?
- **Prerequisites:** linearised potential equation, characteristics, Mach cones, boundary-layer basics.
- **Method:**
  - Prandtl–Glauert/Göthert;
  - supersonic linear theory: Ackeret, plus swept-edge rules (the 40° leading edge becomes supersonic above M = 1/cos 40° ≈ 1.305);
  - van Driest II skin friction with form factors;
  - supersonic area rule with oblique Mach-plane cuts (Harris method);
  - drag polars vs Mach.
- **Verification:**
  - [E] within linear theory: Ackeret flat plate and diamond aerofoil, and the Sears–Haack body D/q = 128V²/(πL⁴);
  - [R] van Driest II tables.
- **Cross-check:** OpenVSP wave-drag tool; the AeroSandbox prototype.
- **Validation:** Harris (NASA TM X-947) measured vs computed wave drag; measured flat-plate friction.
- **Validity limit:** linear theory fails for 0.8 < M < 1.2 → Gate 6.
- **Cost:** seconds to minutes.
- **Acceptance:** linear-theory exact cases pass; the YF-23 zero-lift drag vs Mach curve is produced with its uncertainty.

### Gate 6: CFD, our own Euler solver
- **Question:** Where are the shocks, and what is the transonic drag rise?
- **Prerequisites:** conservation laws, hyperbolic PDEs, Riemann problems, finite volumes, TVD limiters, implicit time stepping.
- **Method:**
  - compressible Euler equations: 1D → 2D unstructured → 3D unstructured;
  - Roe and HLLC fluxes; MUSCL reconstruction with limiters; implicit time stepping;
  - Gmsh meshes;
  - viscous drag added from Gate 5's friction model;
  - **GPU backend** for the 3D solver only after the CPU version passes.
- **Verification:**
  - [E] Sod shock tube;
  - [E] quasi-1D nozzle with a normal shock;
  - [E] oblique shock and Prandtl–Meyer expansion;
  - [E] shock-expansion diamond aerofoil;
  - [E] Ringleb flow;
  - [C] manufactured solutions for the order on smooth flow; first order expected near shocks;
  - GCI only where its assumptions hold.
- **Cross-check:** SU2 on identical meshes; AGARD AR-211 NACA 0012 cases (code-to-code reference solutions, not experiment).
- **Validation:**
  - ONERA M6 wind-tunnel data. The experiment is viscous and the model is not, so shock-position differences are model-form error, documented.
  - A sharp-edged delta-wing vortex case.
- **Uncertainty:** inviscid model (R-020); mesh; geometry (R-004).
- **Cost:** 3D: 10⁵–10⁶ cells, hours per case on the laptop; GPU tier for sweeps.
- **Acceptance:** all exact cases pass with the observed order; ONERA M6 compared; YF-23 transonic drag rise with uncertainty and limits.

### Gate 7: Aerodynamic database
- **Question:** What are all the coefficients the flight model needs?
- **Method:**
  - C_L, C_D, C_m, C_Y, C_l, C_n vs α, β, Mach, control deflections (all-moving canted tails, flaps, ailerons) and rotation rates;
  - each region comes from its best validated source, with documented blending;
  - control sign conventions fixed in the theory note;
  - versioned: v2 after Gate 14;
  - JSBSim XML export.
- **Verification:**
  - [P] reproduces the source values at the table points;
  - [E] multilinear interpolation is exact for linear data;
  - [P] C_Y, C_l, C_n are odd in β;
  - seams between sources documented.
- **Cross-check:** JSBSim export round-trip (a software check).
- **Reference:** the F-16 data of Stevens, Lewis & Johnson, built in the same format.
- **Uncertainty:** interpolation and blending uncertainty stored as table metadata.
- **Acceptance:** the F-16 database reproduces its source; the YF-23 database v1 is complete with provenance per region.

# Part III: Mass and propulsion

### Gate 8: Mass, CG and inertia
- **Question:** How heavy is it, where is the CG, and how does it resist rotation?
- **Prerequisites:** rigid-body integrals, the inertia tensor, the parallel-axis theorem, the divergence theorem.
- **Method:** component weight build-up (Raymer, Roskam); fuel volume from the master shape → fuel CG travel; inertia tensor.
- **Verification:**
  - [E] box, cylinder and sphere inertias;
  - [E] parallel-axis theorem;
  - [E] divergence-theorem mesh integrals on exact solids.
- **Validation of the method:** the build-up applied to the F-16, compared with its published weights and inertias.
- **YF-23:** calibrated to 29,000 lb (without engines, R-007) and 64,000 lb max take-off (class B). These cannot also validate it. A held-out published figure is used as a consistency check if one exists.
- **Uncertainty:** inertia (R-005) and fuel (R-006), carried as intervals.
- **Cost:** seconds.
- **Acceptance:** method checked on the F-16; YF-23 mass properties reported as calibrated with their intervals.

### Gate 9: Propulsion
- **Question:** How much thrust and fuel flow at each Mach number and altitude?
- **Prerequisites:** thermodynamic cycles, isentropic flow, normal shocks, component efficiencies.
- **Method:**
  - on- and off-design cycle analysis (Mattingly) of a class-representative mixed-flow afterburning turbofan;
  - the variable-cycle YF120 as scenarios;
  - inlet recovery (MIL-E-5008B), S-duct and nozzle losses;
  - installed thrust and fuel-flow tables;
  - spool lag for the simulator.
- **Verification:**
  - [E] isentropic and normal-shock relations;
  - [E] ideal ramjet and turbojet closed forms;
  - [R] Mattingly's worked examples.
- **Cross-check:** NASA pyCycle on the same cycles.
- **Validation of the method:** a public engine with published off-design data, chosen in the literature review.
- **YF-23:** calibrated to the public thrust class (R-008), labelled "class-representative, not a YF119/YF120 reconstruction".
- **Uncertainty:** component efficiencies as intervals.
- **Cost:** seconds per table.
- **Acceptance:** examples reproduced; pyCycle agreement; engine tables with intervals.

# Part IV: Flight

### Gate 10: Trim, stability and the flight model
- **Question:** Can it fly steady, and how does it respond?
- **Prerequisites:** root finding (Newton), Jacobians, eigenvalues, linear systems theory.
- **Method:** trim by Newton iteration across the envelope; numerical linearisation to state space; eigenvalues and mode shapes (short period, phugoid, Dutch roll, roll, spiral); static margin vs CG.
- **Verification:**
  - [E] linearisation of analytic models;
  - [A] Lanchester phugoid ω ≈ √2·g/V and the short-period approximation;
  - [P] trim residual → 0;
  - [R] reproduce the published F-16 trim and linear models.
- **Cross-check:** JSBSim with the identical database.
- **Validation:** none public for the YF-23 → "numerically verified, experimentally unvalidated". The published "unstable in pitch" is a qualitative check; the 60° trimmed angle of attack is weak evidence (R-014).
- **Cost:** seconds.
- **Acceptance:** F-16 published results reproduced; YF-23 modes with intervals from R-001 and R-005.

### Gate 11: Fly-by-wire and turbulence
- **Question:** How do you fly an aircraft that is unstable in pitch?
- **Prerequisites:** feedback, Laplace transform, frequency response, state space, the Riccati equation, nonlinear dynamic inversion, random processes.
- **Method:**
  - actuator and sensor models (rate and position limits, delays, filters);
  - stability augmentation → command augmentation → LQR → incremental nonlinear dynamic inversion;
  - ruddervator mixing, α and g limiting, gain scheduling;
  - Dryden and von Kármán turbulence.
- **Verification:**
  - [E] Riccati solutions of known systems;
  - [P] closed-loop poles where placed;
  - [S] turbulence power spectra vs the analytic spectra within χ² bounds;
  - [R] the published F-16 control examples.
- **Cross-check:** python-control.
- **Evaluation:** handling-quality and margin criteria (MIL-F-8785C, MIL-STD-1797, MIL-F-9490D 6 dB / 45°) are design criteria applied to *our* model, not evidence about the real aircraft.
- **Uncertainty:** actuators (R-013); robustness across the R-005 inertia intervals.
- **Acceptance:** criteria met across the envelope and the uncertainty intervals, or failures documented.

### Gate 12: Piloted real-time simulation
- **Question:** Is the designed aircraft precise and pleasant to fly?
- **Method:**
  - deterministic fixed-step real-time loop; joystick via GLFW;
  - **Vulkan viewer** with a HUD (the first engine job, scaled to the device);
  - evaluation tasks: pitch capture, tracking, approach;
  - flight logs replayed in Blender.
- **Verification:**
  - [P] replay is bit-identical on the same build and machine, and within tolerance across platforms;
  - latency and frame jitter measured against the time-delay budget.
- **Evidence:** Cooper–Harper ratings by a non-test-pilot form a subjective, qualitative study (R-019). Visual realism is not validation.
- **Acceptance:** latency within budget; tasks flown and rated, with limits stated.

### Gate 13: Performance
- **Question:** How fast, how high, how far and how agile, and how sure are we?
- **Method:**
  - specific excess power and energy-manoeuvrability diagrams;
  - turns, climb, acceleration, ceiling;
  - supercruise (thrust = drag at dry power);
  - take-off and landing;
  - range (Breguet and integrated segments).
- **Verification:**
  - [E] Breguet closed form;
  - [P] point-mass equations = 6-DOF in steady flight.
- **Cross-check:** JSBSim.
- **Evidence:** published supercruise Mach 1.5 (PAV-1, class A/B) and ~1.72 (PAV-2, class B), Mach 1.8 flown, ceiling and range. These are **consistency checks with calibrated and class-D inputs**, reported as intervals and **never used for tuning**.
- **Acceptance:** every comparison made, with intervals and explanations.

### Gate 14: Aeroelasticity and loads
- **Question:** How do loads bend the wing, and what does that do to the aerodynamics?
- **Prerequisites:** beam theory (bending and torsion), the typical section, unsteady aerodynamics, Theodorsen's function, eigenvalue problems.
- **Method:**
  - V–n envelope;
  - spanwise loads → shear, bending and torsion;
  - estimated wing-box beam;
  - flexible lift slope, control effectiveness and reversal, divergence;
  - flutter with the unsteady vortex lattice;
  - feeds aero database v2.
- **Verification:**
  - [E] cantilever beam formulas;
  - [E] typical-section divergence q_D = K_α/(e·S·C_Lα);
  - [E] Theodorsen function values;
  - [R] a textbook flutter case (Hodges & Pierce).
- **Cross-check:** Goland wing.
- **Validation of the method:** AGARD 445.6 measured flutter boundary.
- **YF-23:** stiffness (R-012) as scenarios. The published Mach 1.8 flutter surge (30 Nov 1990) is discussed, not fitted.
- **Cost:** minutes per flutter sweep.
- **Acceptance:** AGARD 445.6 compared; YF-23 scenarios with stated limits; database v2 issued and Gates 10–13 rechecked.

# Part V: Radar (electromagnetics)
Scope: shape-only scattering of an approximate public shape, plus benchmark objects. Exclusions are in `CHARTER.md`.

### Gate 15: Exact references and physical optics
- **Question:** How do surfaces scatter radar, and how good is physical optics?
- **Prerequisites:** Maxwell's equations, plane waves, vector spherical harmonics, the Stratton–Chu integrals, surface currents.
- **Method:** Mie series; physical-optics currents J = 2n̂×H; closed-form polygon-facet integral (Gordon); monostatic and bistatic; polarisation.
- **Verification:**
  - [E] Mie series (exact for a conducting sphere), optical limit πa²;
  - [E] Gordon's integral vs numerical quadrature;
  - [A] flat plate 4πA²/λ² at broadside (exact *within* physical optics).
- **Validation:** measured flat-plate patterns (candidate: Ross 1966, to be confirmed); measured sphere data.
- **Acceptance:** exact cases pass; physical optics' edge errors quantified against measurement.

### Gate 16: Method of Moments
- **Question:** What is the numerically exact answer for shapes with no formula?
- **Prerequisites:** integral equations (EFIE, MFIE, CFIE), Galerkin methods, basis functions, singular integrals, a little functional analysis.
- **Method:** RWG triangle basis (Rao–Wilton–Glisson), singularity extraction, multithreaded dense LU sized to the available memory, ACA compression to reach larger problems; GPU step optional after the CPU version passes.
- **Verification:**
  - [E] sphere vs Mie as the mesh refines;
  - [C] mesh convergence;
  - [P] EFIE internal-resonance failures removed by CFIE.
- **Validation:** EMCC benchmark targets (NASA almond, ogives, cone-sphere; Woo et al. 1993, measured).
- **Cost:** memory ∝ N²; on 16 GB N ≲ 25,000 unknowns (bodies a few wavelengths across); LU minutes. Memory is estimated before allocating.
- **Acceptance:** Mie and EMCC comparisons within the combined uncertainty.

### Gate 17: Edge waves, multiple bounces and the YF-23 shape
- **Question:** What do edges and multiple reflections add, and which features of the shape cause each peak?
- **Prerequisites:** wedge diffraction, Ufimtsev's PTD, equivalent edge currents, geometrical optics and ray tubes, BVH ray tracing.
- **Method:**
  - PTD fringe currents and Michaeli equivalent edge currents;
  - shooting and bouncing rays on the CPU (Ling, Chou & Lee 1989), **then on the GPU** (hardware ray tracing if present, otherwise a compute-shader BVH);
  - maps vs angle, frequency and polarisation; ISAR images.
- **Verification:**
  - [A] dihedral and trihedral peak values (geometrical/physical-optics approximations, not exact);
  - PTD vs MoM on plates, wedges and strips;
  - GPU SBR = CPU SBR within a float32 phase-error bound.
- **Cross-check:** MoM on small cavities.
- **Validation:** EMCC measured targets with edges and cavities.
- **YF-23:** educational maps of our approximate shape, shape-only (R-011), with estimated intake interiors (R-010), labelled "not representative of the real aircraft".
- **Cost:** one 360° cut at 10 GHz ≈ 10¹⁰ ray steps, about 10 minutes on the CPU; full-sphere maps take hours to days (GPU tier).
- **Acceptance:** benchmark comparisons pass; CPU = GPU within tolerance; YF-23 maps with stated limits.

# Part VI: Integration

### Gate 18: Uncertainty and sensitivity
- **Question:** How sure are we of each result, and which unknowns matter most?
- **Prerequisites:** probability, Monte Carlo error, polynomial chaos, variance-based sensitivity, interval arithmetic.
- **Method:**
  - consolidate every gate's uncertainty;
  - aleatoric → Monte Carlo, polynomial chaos, Sobol indices;
  - epistemic → intervals, scenarios, probability boxes where justified;
  - surrogates for expensive models;
  - ASME V&V 20-style validation uncertainty where experiment exists.
- **Verification:**
  - [E] variance of a linear model;
  - [E] analytic Sobol indices of the Ishigami function;
  - [E] exact interval bounds of monotone functions.
- **Acceptance:** every key output has an uncertainty statement traceable to the register.

### Gate 19: Credibility assessment
- **Question:** What can be defended about the YF-23 from public evidence, and what cannot?
- **Method:**
  - end-to-end missions in our simulator, JSBSim and Flyout;
  - every result labelled verified / cross-checked / validated / calibrated / estimated / hypothetical / not establishable;
  - every published YF-23 figure next to ours with its uncertainty and a reason for each difference;
  - discrepancies kept, not forced to agree.
- **Verification:** one command regenerates every number and figure.
- **Acceptance:** comparison table complete; register reviewed; thesis complete.
