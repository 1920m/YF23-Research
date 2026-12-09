# Theory syllabus: the maths and physics we will learn and derive

This is the map, not the derivations. It has two parts:
- **Part A:** the mathematical toolkit, with what each topic depends on and which gate needs it.
- **Part B:** the physics of each gate.

Each gate's topics become a theory note `docs/theory/NN_<topic>.md` when we work through them together, and then a thesis chapter.

**How a topic is learned** (stages 3–4 of [`../research/METHODOLOGY.md`](../research/METHODOLOGY.md)):
1. definitions;
2. the essential derivation, done together;
3. a worked example;
4. two or three exercises Albert solves on his own (written when the gate starts, kept in the theory note);
5. a short self-check: explain the result without notes and re-derive its key step.

Code does not run ahead of understanding.

Textbooks are named per topic. Exact chapters and pages are pinned in each gate's literature review rather than guessed here.

## Part A: Mathematical toolkit
"Likely familiar" is based on Albert's GR and classical-mechanics background. It is confirmed with the self-check, never assumed.

| Topic | Builds on | Needed by gates | Status | Books / notes |
|---|---|---|---|---|
| A1 Vector calculus (div, grad, curl, Gauss, Stokes, Green) | Multivariable calculus | 0, 3, 4, 6, 8, 15 | Likely familiar | Kreyszig; Tong (vector calculus) |
| A2 Linear algebra (eigenproblems, conditioning, LU/QR, SVD) | — | 3, 4, 10, 11, 16 | Partly familiar; conditioning is new | Strang; Trefethen & Bau |
| A3 Tensors and rotations (DCMs, quaternions, frames) | A2 | 0, 2, 8, 10 | Tensors familiar (GR); quaternions new | Stevens, Lewis & Johnson; Goldstein |
| A4 Ordinary differential equations and dynamical systems (stability, linearisation, phase space) | A2 | 2, 10, 11, 14 | Likely familiar | Strogatz; Goldstein |
| A5 Numerical analysis (floating point, round-off, Runge–Kutta, order, root finding, quadrature, interpolation) | A2, A4 | All | New in depth | Burden & Faires |
| A6 Complex analysis (analytic functions, conformal maps, contour integrals) | A1 | 3, 14, 15 | Likely familiar | Kreyszig |
| A7 Fourier and Laplace transforms, frequency response | A6 | 11, 14, 17 | Partly familiar | Kreyszig; Stevens, Lewis & Johnson |
| A8 Partial differential equations (elliptic, hyperbolic, characteristics) | A1, A4 | 3–6, 15 | Partly familiar; hyperbolic systems new | LeVeque; Kreyszig |
| A9 Finite-volume methods and conservation laws (Riemann problems, TVD, CFL) | A5, A8 | 6 | New | LeVeque; Toro; Anderson (CFD) |
| A10 Integral equations and boundary-element methods (Green's functions, Galerkin, singular integrals) | A1, A8 | 4, 16 | New | Katz & Plotkin; Gibson (Method of Moments) |
| A11 A little functional analysis (function spaces, convergence of Galerkin methods) | A2, A10 | 16 | New, light touch | Gibson; selected notes |
| A12 Probability and statistics (distributions, Monte Carlo error, hypothesis bounds, PSDs) | — | 11, 18 | Partly familiar | Smith, *Uncertainty Quantification* |
| A13 Uncertainty quantification (polynomial chaos, Sobol, intervals, p-boxes) | A12 | 18 (and every gate lightly) | New | Smith; Oberkampf & Roy |
| A14 Dimensional analysis and similarity (Buckingham π, Reynolds and Mach scaling) | — | 1, 3, 5, 6 | New | Anderson (*Fundamentals*) |
| A15 Continuum mechanics and thermodynamics (conservation laws, equations of state, entropy) | A1 | 1, 5, 6, 9 | Partly familiar | Anderson (*Modern Compressible Flow*); Mattingly |
| A16 Electromagnetism (Maxwell's equations, potentials, radiation, boundary conditions) | A1, A6, A8 | 15–17 | Familiar (GR background); scattering is new | Balanis (*Advanced Engineering Electromagnetics*); Tong (electromagnetism) |
| A17 Verification and validation (order of accuracy, manufactured solutions, GCI, validation metrics) | A5 | All | New | Oberkampf & Roy; Roache |

## Part B: Physics by gate

### Part I: Foundations
**Gate 0: Geometry, frames and reference values** (A1, A3)
- Body, geometry, stability and wind frames, and why the geometry frame (x aft, z up) differs from the flight frame (x forward, z down) (`../CONVENTIONS.md`).
- Planform geometry: area S, aspect ratio AR = b²/S, taper λ, mean aerodynamic chord, sweep at any chord fraction.
- Why the YF-23's diamond wing (+40° leading edge, −40° trailing edge) has an unswept half-chord line, and what that does to lift.
- Areas, volumes and centroids of meshes with the divergence theorem.

**Gate 1: Atmosphere** (A4, A14, A15)
- Hydrostatic equation and ideal-gas law → pressure, density and temperature vs altitude, layer by layer.
- Geopotential vs geometric altitude; speed of sound, viscosity (Sutherland), Mach and Reynolds numbers, dynamic pressure q = ½ρV².

**Gate 2: Rigid-body motion** (A3, A4, A5)
- Newton–Euler equations in a rotating body frame; Euler's equations and their exact solution for torque-free motion (Jacobi elliptic functions).
- Quaternion kinematics, and why quaternions avoid gimbal lock.
- Runge–Kutta methods: local and global error, order, adaptivity; why RK methods do not conserve energy exactly.
- Round, rotating Earth: Coriolis and centripetal terms, WGS-84.

### Part II: Aerodynamics
**Gate 3: How a wing makes lift** (A1, A2, A6, A8)
- Circulation, the Kutta condition, the Kutta–Joukowski theorem.
- Thin-airfoil theory (2π per radian), Prandtl lifting line, low-aspect-ratio and slender-wing theory, Helmbold's correction.
- Biot–Savart law → horseshoe vortices → the vortex-lattice linear system; forces, moments, neutral point and static margin.
- Leading-edge vortices and the Polhamus suction analogy.
- Unsteady wakes: Wagner's indicial function, the unsteady vortex lattice.

**Gate 4: Panel methods** (A1, A10)
- Green's third identity; sources and doublets; Dirichlet vs Neumann boundary conditions; the wake and Kutta condition in 3D.
- Exact potential flows (sphere, spheroid, Rankine body) and d'Alembert's paradox.

**Gate 5: Compressible flow and drag** (A8, A14, A15)
- Linearised potential equation; Prandtl–Glauert and Göthert rules.
- Supersonic flow: Mach cones, Ackeret theory, subsonic vs supersonic leading edges.
- Boundary layers and skin friction (laminar, turbulent, compressible: van Driest II); form factors.
- Wave drag: the von Kármán slender-body integral, the Sears–Haack body, the supersonic area rule with oblique cuts.

**Gate 6: Computational fluid dynamics** (A5, A8, A9, A17)
- The Euler equations as a hyperbolic conservation law; characteristics and Riemann invariants.
- Exact Riemann solver; Roe and HLLC approximate solvers; MUSCL, TVD limiters, Godunov's theorem.
- Shocks and expansions: normal and oblique shock relations, Prandtl–Meyer, shock-expansion theory.
- Unstructured meshes, implicit time stepping, convergence acceleration; manufactured solutions.

**Gate 7: The aerodynamic database** (A5)
- Non-dimensional coefficients and stability derivatives; control-surface sign conventions.
- Multivariate interpolation and its error; blending data from different models.

### Part III: Mass and propulsion
**Gate 8: Mass properties** (A1, A3)
- Inertia tensor, principal axes, parallel-axis theorem; volume integrals by the divergence theorem.
- Statistical weight estimation and why it is calibration, not validation.

**Gate 9: Jet propulsion** (A15)
- Brayton cycle; ideal ramjet and turbojet; turbofan and mixed-flow turbofan cycle analysis; afterburners.
- On-design vs off-design (component matching); inlet recovery and S-ducts; nozzles; variable-cycle engines.

### Part IV: Flight
**Gate 10: Flight dynamics and stability** (A2, A4, A5)
- Trim as a root-finding problem; linearisation into state-space form.
- Eigenvalues and the classic modes: short period, phugoid, Dutch roll, roll, spiral.
- Relaxed static stability: why an unstable aircraft can be faster and more agile.

**Gate 11: Fly-by-wire** (A4, A7, A12)
- Feedback, transfer functions, frequency response, gain and phase margins.
- PID, pole placement, LQR (Riccati), nonlinear and incremental dynamic inversion; V-tail (ruddervator) mixing.
- Handling-quality criteria (CAP, bandwidth/phase delay, Gibson); actuator rate limits and pilot-induced oscillation.
- Atmospheric turbulence as a random process: Dryden and von Kármán spectra.

**Gate 12: Real-time piloted simulation**
- Real-time scheduling, determinism, latency budgets; human-in-the-loop evaluation and the Cooper–Harper scale.

**Gate 13: Performance** (A4)
- Specific excess power, energy manoeuvrability, turn performance, climb, supercruise, take-off and landing, Breguet range.

**Gate 14: Aeroelasticity and loads** (A4, A6, A7)
- Euler–Bernoulli bending and Saint-Venant torsion; load envelopes (V–n).
- Static aeroelasticity: divergence, control reversal. Dynamic aeroelasticity: Theodorsen's function, flutter as an eigenvalue problem.

### Part V: Radar (electromagnetics)
**Gate 15: Scattering and physical optics** (A1, A6, A16)
- RCS definition: σ = lim 4πR² |E_s|²/|E_i|² (an area, in m² or dBsm).
- Mie series for a sphere; the Stratton–Chu integrals.
- Induced surface current on a conductor, J = 2 n̂ × H (physical optics). The PO integral over flat facets in closed form (Gordon). Exact checks: sphere → πa²; flat plate at broadside → 4πA²/λ².

**Gate 16: Method of Moments** (A10, A11, A16)
- Electric, magnetic and combined field integral equations; RWG basis functions; Galerkin testing; singularity extraction; internal resonances.

**Gate 17: Edges and multiple bounces** (A7, A16)
- **Edges, and Ufimtsev's idea:** PO gets the surface right but the current near an edge wrong. Ufimtsev's 1962 Physical Theory of Diffraction adds the "fringe" (edge-wave) current. Its coefficients depend on the incidence angle φ₀, the observation angle φ, the wedge angle of the edge and the wavelength λ.
- Keller's Geometrical Theory of Diffraction and the diffraction cone; Michaeli's equivalent edge currents.
- Multi-bounce: geometrical optics, ray tubes, shooting and bouncing rays; BVH ray tracing on CPU and GPU.
- Curved surfaces: why the F-117 had to be faceted (1970s codes could only do flat panels) and how later designs used curvature.
- What shape-only modelling can't capture: radar-absorbing materials, internal ducts, coatings.

### Part VI: Integration
**Gate 18: Uncertainty quantification** (A12, A13)
- Aleatoric vs epistemic uncertainty; Monte Carlo convergence; polynomial chaos; Sobol indices; interval analysis and probability boxes; validation metrics.

**Gate 19: Verification, validation and credibility** (A17)
- Verification: does the code solve the equations correctly? (exact solutions, convergence)
- Validation: are they the right equations? (wind-tunnel data, flight-test figures)
- Cross-checks: other codes, which are not validation.
- Calibration vs validation; error bars; what can and cannot be concluded from partial evidence.
