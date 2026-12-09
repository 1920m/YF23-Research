# CLAUDE.md — working notes for Claude Code

## What this project is
A from-the-equations-up study of the Northrop YF-23 "Black Widow II": geometry, aerodynamics (up to our own Euler CFD), mass, propulsion, 6-DOF flight dynamics, fly-by-wire, piloted simulation, loads and aeroelasticity, and radar scattering. Every result is labelled with how far it can be trusted. It is Albert's second portfolio project for university applications, after the Sgr A* black hole simulator (`github.com/1920m/SgrA-BlackHole-Reaserch`). That repo is the template for structure, build setup and rigour. The aim is PhD-level completeness, with no deadline.

## How we work (important)
- **Albert is learning aerodynamics through this project.** He has strong C++, GR and classical-mechanics background, but this is his first aerospace project.
- **Teach, don't just do.** Before writing a module: explain the physics, write out the maths, and agree the plan. Then build in small steps he can follow. Never write a whole module in one go and report "done".
- **Follow the gate stages** in `docs/research/METHODOLOGY.md`: theory note → independent audit (Albert re-derives; SymPy; textbook; the AI agreeing with itself doesn't count) → classified tests with justified tolerances → small CPU steps → verification → cross-check → validation → uncertainty → outputs → acceptance.
- **Label evidence correctly.** Cross-checks against other codes are not validation; calibration data never validates; with no experiment, say "numerically verified, experimentally unvalidated".
- Explain what each command and file change is for. He wants to see and understand every step. **Show documentation changes for review before committing.**
- **Writing comes last** (Albert, 2026-12-09, because long writing costs a lot of tokens). While building the gates, keep chat explanations short and skip the long write-ups: thesis chapters, `writeup/` logs, full theory notes and long doc updates all wait until the simulator is complete. These stay during the build: the maths explained briefly in chat, tests, short comments on the key equations in the code, and a one-line `REGISTER.md` entry whenever a new limit appears.

## Current state
- Structure and plan only: no physics code yet.
- Tools set up 2026-12-09, see `docs/SETUP.md`: `cmake --preset core-dev` configures (vcpkg baseline pinned), `.venv` holds the Python packages, MCP servers `blender` and `sculta` are in `.mcp.json`.
- Master plan agreed 2026-12-09:
  - `RESEARCH_ROADMAP.md`: 20 gates in six parts;
  - `docs/research/` (`CHARTER.md`, `METHODOLOGY.md`, `REGISTER.md`);
  - `docs/CONVENTIONS.md`.
- Next step: **Gate 0 step 0.1, the planform mathematics**, together. It is the first C++ module and creates `physics/CMakeLists.txt`. Then 0.2, the specs provenance schema (A–D classes).

## Stack and conventions
- C++20, CMake 3.25+, Ninja, vcpkg manifest mode, MSVC on Windows. Catch2 v3, Eigen, spdlog, nlohmann-json, tinygltf. Engine: Vulkan 1.3, vk-bootstrap, VMA, volk, GLFW, Dear ImGui, GLSL compute.
- The simulator is C++. Python is only for figures, geometry prep (`scripts/`) and Blender (`blender/`).
- Namespace `yf23`. Library `yf23_physics` (validated CPU maths), never modified by `science/`, `engine/` or `validation/`.
- SI units everywhere; angles in radians inside the code. **Two frames** (details in `docs/CONVENTIONS.md`):
  - **geometry frame G**: x aft from the nose tip, y right, z up, metres. Used by OpenVSP, the GLB in `data/yf23/geometry/` and the specs.
  - **flight body frame B**: x forward, y right, z down, origin at the CG. Used by the equations of motion and the aero coefficients.
  - **r_B = diag(−1, 1, −1)(r_G − r_cg)**.
- No fast-math (`/fp:precise`). Double precision is the reference; float only inside GPU backends.
- Every YF-23 number comes from `data/yf23/yf23_specs.json` with its source and confidence class (A–D, migrating in Gate 0 step 0.2). Estimates stay labelled; open limits go in `docs/research/REGISTER.md`.

## Decisions already made
- Own solvers for learning and the thesis; **JSBSim** (open, documented) and the game **Flyout** (closed, fun) are cross-checks only.
- Blender is for perfecting the shape and showing results (force arrows, pressure/RCS colouring, flight animation), not for running physics.
- Radar scattering: Mie and physical optics → Method of Moments (numerical reference) → Ufimtsev's PTD edge waves → shooting-and-bouncing rays, on the CPU first, then the GPU. Shape only: radar-absorbing materials are not modelled.
- **Scope (2026-12-09):** educational analysis of a retired public design. Excluded:
  - radar-signature reduction or shape optimisation;
  - detection-range or threat analysis;
  - combat or mission effectiveness;
  - radar-absorbing materials.

  See `docs/research/CHARTER.md`.
- **Reference configurations first.** Northrop's data is not public, so each method is validated on public cases with real data, then applied to the YF-23 with uncertainty. The cases: the F-16 of Stevens, Lewis & Johnson; NASA/NACA delta and diamond wings; ONERA M6; AGARD 445.6; EMCC radar targets. A small home-built wind tunnel may be added later, compared at matching Reynolds number.
- **All four extensions are in scope:** own Euler CFD, piloted real-time sim, Method of Moments, aeroelasticity and loads. **Also added:** mass and inertia, propulsion, performance, turbulence, uncertainty.
- **GPU after its CPU reference,** using the machine's best hardware: capability plus a measured micro-benchmark, hardware ray tracing if present, fp64 when fast, multi-GPU. Same tests on every backend; missing hardware = skipped, never passed. See `engine/README.md`.

## Prototypes already done (in `scripts/prototypes/`)
A quick AeroSandbox run gave lift slope 2.68/rad (Helmbold hand formula 2.60), neutral point about 10.56 m from the nose (32% MAC), and a rough Mach 1 wave-drag estimate. These are cross-checks for the C++ gates, not results.

## References
Anderson, *Fundamentals of Aerodynamics*; Katz & Plotkin, *Low-Speed Aerodynamics*; Stevens, Lewis & Johnson, *Aircraft Control and Simulation*; David Tong's free lecture notes (fluid mechanics, electromagnetism); Ufimtsev, *Method of Edge Waves in the Physical Theory of Diffraction* (free English translation on DTIC, AD0733203); Oberkampf & Roy, *Verification and Validation in Scientific Computing*. Per-topic books are in `docs/theory/SYLLABUS.md`. Never cite a source that wasn't actually checked. Sources for YF-23 data: `data/yf23/SOURCES.md`.
