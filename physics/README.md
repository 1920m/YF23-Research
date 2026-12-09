# physics/ — `yf23_physics`

The validated CPU library. Everything else (science, engine, validation) links to it and never changes it.

```
include/yf23_physics/
  core/      vectors, quaternions, frames (body / stability / wind), units, constants
  atmo/      ISA 1976 standard atmosphere
  geometry/  planform reference values, mesh loading (OBJ/STL/GLB), aircraft config (JSON)
  aero/      vortex lattice, panel method, compressibility, wave drag, drag build-up
  flight/    6-DOF equations of motion, integrators (RK4, RK45), trim, linearisation
  em/        radar cross-section: physical optics, PTD edge waves, analytic reference shapes
src/<module>/   implementations
tests/          Catch2 tests: one file per gate check (exact answers only)
benches/        Google Benchmark timings
```
The `CMakeLists.txt` for this folder gets written with the first module (Gate 1).
