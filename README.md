# YF-23 — Flight & Signature Research Simulator

*The Northrop YF-23 "Black Widow II", rebuilt from public data and simulated from the equations up: aerodynamics, propulsion, flight dynamics, fly-by-wire, structural loads and radar scattering, with an honest account of how far each result can be trusted.*

> **Status: plan agreed, no physics code yet.** The master plan is [`RESEARCH_ROADMAP.md`](RESEARCH_ROADMAP.md) (20 gates in six parts). Its purpose and limits are in [`docs/research/CHARTER.md`](docs/research/CHARTER.md). The physics, code and derivations are written step by step, together.

---

## Research question
*How can a reproducible, multi-fidelity computational physics framework quantify the reliability and limits of its predictions when the physical system, here the YF-23, is only partially documented?*

The YF-23's wind-tunnel data, airfoils, mass distribution, engine data and structure were never published. So every method is first proven on public reference cases with real experimental data (an F-16 model, AGARD and ONERA wings, radar benchmark targets), then applied to the YF-23 with its uncertainty stated.

## What this project will do (six parts, 20 gates)

1. **Foundations:** the geometry and reference values of the YF-23, derived by hand and by code; the standard atmosphere; a six-degree-of-freedom rigid-body integrator.
2. **Aerodynamics:** our own solvers at increasing fidelity: vortex lattice (steady and unsteady), 3D panel method, linear compressible theory and wave drag (area rule), and a compressible Euler CFD solver. All of it is assembled into an aerodynamic database.
3. **Mass and propulsion:** mass, centre of gravity and inertia; a class-representative afterburning turbofan from cycle analysis.
4. **Flight:** trim and stability modes; the fly-by-wire controller that makes a pitch-unstable aircraft flyable; a piloted real-time simulator; performance; aeroelasticity and loads.
5. **Radar scattering (shape only):** exact references (Mie), physical optics, a Method of Moments solver, Ufimtsev's edge waves and multi-bounce ray tracing, CPU first, then GPU.
6. **Integration:** uncertainty and sensitivity analysis, then a credibility assessment. Every result is labelled verified, cross-checked, validated, calibrated, estimated or not establishable.

Excluded by design: radar-signature reduction or shape optimisation, detection-range or threat analysis, combat or mission effectiveness, and radar-absorbing materials (see the charter).

## Repository map

| Folder | What lives there |
|---|---|
| `physics/` | `yf23_physics`: the CPU static library of validated maths. Headers in `include/yf23_physics/<module>/`, sources in `src/<module>/`, Catch2 tests in `tests/` |
| `physics/…/core` | Vectors, quaternions, frames, units, constants |
| `physics/…/atmo` | US Standard Atmosphere 1976 |
| `physics/…/geometry` | Planform reference values, mesh loading (OBJ/STL/GLB), aircraft config |
| `physics/…/aero` | Vortex lattice (steady and unsteady), panel method, compressibility, wave drag, drag build-up, aero database |
| `physics/…/cfd` | Compressible Euler finite-volume solver (CPU reference) |
| `physics/…/mass` | Mass, CG and inertia |
| `physics/…/prop` | Engine cycle analysis and installed thrust |
| `physics/…/flight` | 6-DOF equations of motion, integrators, trim, linearisation |
| `physics/…/control` | Actuators, filters, LQR/Riccati, dynamic inversion, turbulence |
| `physics/…/struct` | Beams, loads, aeroelasticity |
| `physics/…/em` | Radar scattering: Mie, physical optics, Method of Moments, edge waves, ray bouncing (CPU) |
| `physics/…/uq` | Monte Carlo, polynomial chaos, Sobol indices, interval methods |
| `engine/` | `yf23_gpu` (headless GPU compute: ray bouncing, 3D Euler) and `yf23_viewer` (Vulkan real-time viewer for piloted flight), both built after their CPU references |
| `science/` | Studies built on the library: stability, fly-by-wire, performance, loads, radar maps, uncertainty, credibility |
| `validation/` | One folder per gate: tools that produce the numbers proving each module correct |
| `data/` | YF-23 specs with sources and confidence classes, geometry, and reference datasets (public experiments, exact solutions) |
| `blender/` | Blender add-on: load results, draw force arrows, colour the skin by pressure or radar hot-spots, animate flights |
| `scripts/` | Python for figures, symbolic audits (SymPy) and geometry preparation (the simulator itself stays C++) |
| `paper/` | LaTeX thesis: chapters, figures, `refs.bib`, generated `numbers.tex` |
| `docs/` | `research/` (charter, methodology, credibility register), `CONVENTIONS.md` (units and frames), `theory/` (the maths we derive), `SETUP.md` (tools) |
| `writeup/` | Development log and screenshots per phase |

## Stack

Same as the Sgr A* project: **C++20, CMake 3.25+ with Ninja, vcpkg manifest mode, Catch2 v3, Eigen, spdlog, nlohmann-json**. For the engine: Vulkan 1.3, vk-bootstrap, VMA, volk, GLFW, Dear ImGui, GLSL compute (SPIR-V). We add **tinygltf** to load the GLB model. Python is only for figures and Blender.

## Build

```
cmake --preset core-dev
cmake --build --preset core-dev
ctest --preset core-dev
```
(Presets mirror the Sgr A* project: `core-dev`, `core-rel`, `sci-rel`, `engine-dev`, `engine-rel`.)

## Ground rules

- **Verify, cross-check, validate, and never confuse the three.** Agreement with another program is not evidence about the real aircraft. No module is used until its gate passes ([`docs/research/METHODOLOGY.md`](docs/research/METHODOLOGY.md)).
- **Every number has a source.** See `data/yf23/SOURCES.md` and the confidence classes in `data/yf23/yf23_specs.json`.
- **Calibration is not validation.** A number used to tune a model can't also prove it.
- **State the limits.** Public data has gaps (airfoils, mass distribution, engines, structure, materials). Estimates are labelled as estimates and tracked in [`docs/research/REGISTER.md`](docs/research/REGISTER.md).
- **One set of conventions.** Units and frames are in [`docs/CONVENTIONS.md`](docs/CONVENTIONS.md).
