# Theory syllabus — the maths we will derive

This is the map, not the derivations. Each topic becomes its own note in `docs/theory/` once we work through it together, and then a thesis chapter.

## 1. Frames, geometry and units (Gate 0)
- Body, stability and wind axes; Euler angles vs quaternions vs direction-cosine matrices
- Planform geometry: area S, aspect ratio AR = b²/S, taper λ, mean aerodynamic chord, sweep at any chord fraction
- Why the YF-23's diamond wing (+40° leading edge, −40° trailing edge) has an unswept half-chord line, and what that does to lift

## 2. The atmosphere (Gate 1)
- Hydrostatic equation + ideal gas law → pressure, density, temperature vs altitude
- Speed of sound, Mach number, dynamic pressure q = ½ρV²

## 3. Rigid-body motion (Gate 2)
- Newton–Euler equations in a rotating body frame
- Quaternion kinematics and why they avoid gimbal lock
- Numerical integration: RK4, adaptive RK45, error and convergence order

## 4. How a wing makes lift (Gate 3)
- Circulation, Kutta condition, Kutta–Joukowski theorem
- Thin-airfoil theory (2π per radian), Prandtl lifting line, low-aspect-ratio (Helmbold) correction
- Biot–Savart law → horseshoe vortices → the vortex lattice linear system
- Forces and moments from the solution; neutral point and static margin

## 5. Compressible flow and drag (Gate 4)
- Prandtl–Glauert and Ackeret (supersonic) corrections; Mach cones and swept edges
- Skin friction and form drag build-up
- Wave drag: von Kármán slender-body integral, the Sears–Haack body, the area rule

## 6. Flight dynamics and stability (Gate 5)
- Non-dimensional force and moment coefficients; stability derivatives
- Trim as a root-finding problem; linearisation into state-space form
- Eigenvalues and the classic modes: short period, phugoid, Dutch roll, roll, spiral

## 7. Fly-by-wire (Gate 6)
- Relaxed static stability: why an unstable aircraft can be faster and more agile
- Feedback, PID, pole placement, LQR; V-tail (ruddervator) mixing for pitch and yaw

## 8. Radar cross-section (Gate 7)
- RCS definition: σ = lim 4πR² |E_s|²/|E_i|² (an area, in m² or dBsm)
- Maxwell's equations → induced surface current on a conductor, J = 2 n̂ × H (physical optics)
- PO integral over flat facets in closed form; exact checks: sphere → πa², flat plate at broadside → 4πA²/λ²
- **Edges, and Ufimtsev's idea:** PO gets the surface right but the current near an edge wrong. Ufimtsev's 1962 Physical Theory of Diffraction adds the "fringe" (edge-wave) current. Its coefficients depend on the incidence angle φ₀, observation angle φ, the wedge angle of the edge, and the wavelength λ. That wedge-and-angles diagram is the one from the stealth video.
- Keller's Geometrical Theory of Diffraction and the diffraction cone; equivalent edge currents
- Multi-bounce: shooting and bouncing rays (intakes, corners between tail and body)
- Curved surfaces: why the F-117 had to be faceted (1970s codes could only do flat panels) and how later designs used curvature
- What shape-only modelling can't capture: radar-absorbing materials, internal ducts, coatings

## 9. Verification and validation
- Verification: does the code solve the equations correctly? (exact solutions, convergence)
- Validation: are they the right equations? (wind-tunnel data, flight-test figures, other codes)
- Error bars and stating limits
