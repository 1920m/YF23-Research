# physics/ — `yf23_physics`

The validated CPU library, in double precision. It is the numerical reference that every other backend (GPU, external codes) is compared against. Everything else (science, engine, validation) links to it and never changes it. No GPU code lives here.

```
include/yf23_physics/
  core/      vectors, quaternions, frames (geometry G, flight body B, stability, wind, NED), units, constants
  atmo/      US Standard Atmosphere 1976, viscosity                                   (Gate 1)
  geometry/  planform reference values, mesh loading (OBJ/STL/GLB), aircraft config  (Gate 0)
  flight/    6-DOF equations of motion, integrators (RK4, RK45), trim, linearisation  (Gates 2, 10)
  aero/      vortex lattice (steady and unsteady), panel method, compressibility,
             wave drag, drag build-up, aerodynamic database                          (Gates 3–5, 7)
  cfd/       compressible Euler finite-volume solver                                  (Gate 6)
  mass/      mass, CG and inertia                                                     (Gate 8)
  prop/      engine cycle analysis, installed thrust                                  (Gate 9)
  control/   actuators, filters, Riccati/LQR, dynamic inversion, turbulence           (Gate 11)
  struct/    beams, loads, aeroelasticity                                             (Gate 14)
  em/        Mie, physical optics, Method of Moments, edge waves, ray bouncing (CPU)  (Gates 15–17)
  uq/        Monte Carlo, polynomial chaos, Sobol indices, interval methods           (Gate 18)
src/<module>/   implementations
tests/          Catch2 tests, classified [E]/[A]/[C]/[P]/[R]/[S]/[G]/[I] with justified tolerances
benches/        Google Benchmark timings
```

Rules: SI units and the frames in `docs/CONVENTIONS.md`; tests written before the code (`docs/research/METHODOLOGY.md`). Folders are created when their gate starts. `CMakeLists.txt` arrives with the first module (Gate 0 step 0.1).
