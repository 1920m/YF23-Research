# YF-23 — Flight & Signature Research Simulator

*The Northrop YF-23 "Black Widow II", rebuilt from public data and simulated from the equations up: aerodynamics, flight dynamics, fly-by-wire and radar cross-section.*

> **Status: structure only.** This repo is the agreed layout. The physics, code and derivations get written step by step, together, following [`RESEARCH_ROADMAP.md`](RESEARCH_ROADMAP.md).

---

## What this project will do

1. **Geometry:** an accurate YF-23 model built from published dimensions and refined in Blender, with reference values (wing area, mean chord, aspect ratio) derived and checked by hand.
2. **Aerodynamics:** lift, drag and moments from our own solvers: vortex lattice first, then a panel method, plus compressibility and supersonic wave drag (the area rule).
3. **Flight dynamics:** a six-degree-of-freedom rigid-body simulator (Newton–Euler equations, quaternions), trimmed and flown.
4. **Fly-by-wire:** the YF-23 was unstable in pitch by design, so we design the stability-augmentation controller that makes it flyable.
5. **Radar cross-section:** physical optics on the surface, Ufimtsev's edge waves (Physical Theory of Diffraction) on the edges, and multi-bounce ray tracing on the GPU.
6. **Validation:** every number is checked against an exact answer (verification) or real data (validation) before anything is built on it. Cross-checks against JSBSim and Flyout.

## Repository map

| Folder | What lives there |
|---|---|
| `physics/` | `yf23_physics`: the CPU static library of validated maths. Headers in `include/yf23_physics/<module>/`, sources in `src/<module>/`, Catch2 tests in `tests/` |
| `physics/…/core` | Vectors, quaternions, frames, units, constants |
| `physics/…/atmo` | International Standard Atmosphere |
| `physics/…/geometry` | Planform reference values, mesh loading (OBJ/STL/GLB), aircraft config |
| `physics/…/aero` | Vortex lattice, panel method, compressibility, wave drag, drag build-up |
| `physics/…/flight` | 6-DOF equations of motion, integrators, trim, linearisation |
| `physics/…/em` | Radar cross-section: physical optics, edge waves (PTD), analytic reference shapes |
| `engine/` | `yf23_engine`: Vulkan 1.3 renderer + GPU compute (RCS ray tracing, flight replay) |
| `science/` | Studies built on the library: stability, performance, supercruise, RCS maps |
| `validation/` | One folder per gate: tools that produce the numbers proving each module correct |
| `data/` | YF-23 specs with sources, geometry, and reference datasets (NACA/NASA wind-tunnel data, exact solutions) |
| `blender/` | Blender add-on: load results, draw force arrows, colour the skin by pressure or radar hot-spots, animate flights |
| `scripts/` | Python for figures and geometry preparation (the simulator itself stays C++) |
| `paper/` | LaTeX thesis: chapters, figures, `refs.bib` |
| `docs/` | Theory notes (the maths we derive) and images |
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

- **Verify, then validate.** No module is used until its gate passes.
- **Every number has a source.** See `data/yf23/SOURCES.md` and the confidence tags in `data/yf23/yf23_specs.json`.
- **State the limits.** Public data has gaps (airfoils, mass distribution, materials); estimates are labelled as estimates.
