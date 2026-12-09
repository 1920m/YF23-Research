# CLAUDE.md — working notes for Claude Code

## What this project is
A from-the-equations-up study of the Northrop YF-23 "Black Widow II": geometry, aerodynamics, 6-DOF flight dynamics, fly-by-wire and radar cross-section, validated against exact solutions and published data. It is Albert's second portfolio project for university applications, after the Sgr A* black hole simulator (`github.com/1920m/SgrA-BlackHole-Reaserch`). That repo is the template for structure, build setup and rigour.

## How we work (important)
- **Albert is learning aerodynamics through this project.** He has strong C++, GR and classical-mechanics background, but this is his first aerospace project.
- **Teach, don't just do.** Before writing a module: explain the physics, write out the maths, and agree the plan. Then build in small steps he can follow. Never write a whole module in one go and report "done".
- **Tests first for each gate.** Define the exact-answer checks (see `RESEARCH_ROADMAP.md`) before the implementation.
- Explain what each command and file change is for. He wants to see and understand every step.

## Current state
- Structure only: folders, root `CMakeLists.txt`, `CMakePresets.json`, `vcpkg.json`, roadmap, syllabus. No physics code yet.
- Tools set up 2026-12-09, see `docs/SETUP.md`: `cmake --preset core-dev` configures (vcpkg baseline pinned), `.venv` holds the Python packages, MCP servers `blender` and `sculta` are in `.mcp.json`.
- Next step: **Gate 0 (geometry and reference values)**, then Gate 1 (ISA atmosphere) as the first C++ module with `physics/CMakeLists.txt`.

## Stack and conventions
- C++20, CMake 3.25+, Ninja, vcpkg manifest mode, MSVC on Windows. Catch2 v3, Eigen, spdlog, nlohmann-json, tinygltf. Engine: Vulkan 1.3, vk-bootstrap, VMA, volk, GLFW, Dear ImGui, GLSL compute.
- The simulator is C++. Python is only for figures, geometry prep (`scripts/`) and Blender (`blender/`).
- Namespace `yf23`. Library `yf23_physics` (validated CPU maths), never modified by `science/`, `engine/` or `validation/`.
- SI units everywhere. Body frame: **x aft from the nose tip, y right, z up, metres** (same as OpenVSP and the GLB in `data/yf23/geometry/`).
- No fast-math (`/fp:precise`).
- Every YF-23 number comes from `data/yf23/yf23_specs.json` with its source and confidence tag; estimates stay labelled as estimates.

## Decisions already made
- Own solvers for learning and the thesis; **JSBSim** (open, documented) and the game **Flyout** (closed, fun) are cross-checks only.
- Blender is for perfecting the shape and showing results (force arrows, pressure/RCS colouring, flight animation), not for running physics.
- Radar cross-section in three layers: physical optics → Ufimtsev's Physical Theory of Diffraction (edge waves) → shooting-and-bouncing rays on the GPU. Shape only: radar-absorbing materials are not modelled.
- Northrop's wind-tunnel data is not public. Validate the aero against published NASA/NACA data on similar low-aspect-ratio and diamond wings. A small home-built wind tunnel may be added later, compared at matching Reynolds number.

## Prototypes already done (in `scripts/prototypes/`)
A quick AeroSandbox run gave lift slope 2.68/rad (Helmbold hand formula 2.60), neutral point about 10.56 m from the nose (32% MAC), and a rough Mach 1 wave-drag estimate. These are cross-checks for the C++ gates, not results.

## References
Anderson, *Fundamentals of Aerodynamics*; Katz & Plotkin, *Low-Speed Aerodynamics*; Stevens, Lewis & Johnson, *Aircraft Control and Simulation*; David Tong's free lecture notes (fluid mechanics, electromagnetism); Ufimtsev, *Method of Edge Waves in the Physical Theory of Diffraction* (free English translation on DTIC, AD0733203). Sources for YF-23 data: `data/yf23/SOURCES.md`.
