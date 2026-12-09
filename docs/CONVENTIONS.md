# Conventions

The single source for units, frames, rotations, notation, precision and file formats. If code or a document disagrees with this file, one of them is a bug. Tolerance rules and result labels are in [`research/METHODOLOGY.md`](research/METHODOLOGY.md).

## 1. Units
- **SI everywhere inside the code.** Angles in **radians** inside the code.
- **Data files** may use other units only with an explicit key suffix (`_ft2`, `_lb`, `_lbf`, `_deg`, `_kt`, `_nmi`). They are converted once, on load.
- **Exact conversion constants:**
  - 1 ft = 0.3048 m;
  - 1 lb = 0.45359237 kg;
  - 1 lbf = 4.4482216152605 N;
  - 1 nmi = 1852 m;
  - 1 kt = 1852/3600 m/s;
  - g₀ = 9.80665 m/s².
- **Altitude:** geometric altitude *h* and geopotential altitude *H* are never mixed silently; names say which one.

## 2. Frames
All frames are right-handed and orthonormal. The notation **C_AB** means the matrix that turns components in frame B into components in frame A: **v_A = C_AB v_B**.

| Frame | Origin | x | y | z | Used for |
|---|---|---|---|---|---|
| **G** geometry | Nose tip | Aft | Right (starboard) | Up | Shapes, meshes, planform, OpenVSP, Blender, `yf23_specs.json` positions |
| **B** flight body | Centre of gravity | Forward | Right | Down | Equations of motion, aerodynamic forces and moments, control |
| **S** stability | CG | Velocity projected on the B x–z plane | = y_B | In the B x–z plane | Longitudinal derivatives |
| **W** wind | CG | Along the velocity | Completes the triad | = z_S | Lift, drag, side force |
| **N** NED (flat Earth) | Fixed point on the ground | North | East | Down | Position and attitude, Gate 2 onward |
| **E** ECEF, WGS-84 | Earth centre | Standard | Standard | Standard | Round, rotating Earth (Gate 2, later step) |

### Geometry → flight body (the one rotation)
The flight body frame is the geometry frame turned 180° about y and moved to the CG:

  **r_B = C_BG (r_G − r_cg,G)**, with **C_BG = R_y(π) = diag(−1, 1, −1)**

- C_BG has determinant +1: it is a proper rotation, so cross products convert the same way. Velocities, forces, and moments about the CG all use the same matrix.
- C_BG is its own inverse: r_G = C_BG r_B + r_cg,G.
- Tested in Gates 0 and 2: round trips, handedness, and a moment computed in each frame.

### Angle of attack and sideslip
With body-axis velocity (u, v, w) and V = |v|:
- **α = atan2(w, u)**, **β = asin(v/V)**;
- the stability frame is B rotated by α about y_B;
- the wind frame is S rotated by β about z_S, so the x axis of W in B components is (cos α cos β, sin β, sin α cos β).

### Attitude
- **Euler angles: sequence 3-2-1**, yaw ψ, pitch θ, roll φ, from N to B: C_BN = R₁(φ) R₂(θ) R₃(ψ). R_i are frame (passive) rotations, e.g. R₃(ψ) = [[cos ψ, sin ψ, 0], [−sin ψ, cos ψ, 0], [0, 0, 1]].
- **Quaternions:**
  - Hamilton product, scalar first: q = (q₀, q₁, q₂, q₃), unit norm;
  - the attitude quaternion turns body components into NED components: v_N = q ⊗ v_B ⊗ q*, so C_NB = C(q);
  - kinematics: q̇ = ½ q ⊗ (0, ω_B).
- Euler angles are for input and output only. The integrator uses quaternions.

### Rates, moments and coefficients
- **Body rates** p, q, r and **moments** L, M, N are about x_B, y_B, z_B. Positive by the right-hand rule.
- **Force coefficients:** C_X, C_Y, C_Z in B; C_L, C_D in W.
- **Moment coefficients:** C_l, C_m, C_n about the moment reference point. The point is stated, in G coordinates, with every aerodynamic table.
- **Reference values:** S_ref = 950 ft² = 88.257888 m², b = 13.28 m, c̄ = the mean aerodynamic chord (Gate 0).
- **Control-surface sign conventions** are fixed in the Gate 7 theory note, following Stevens, Lewis & Johnson, before any control derivative is computed.

## 3. Numbers and linear algebra
- **Precision:** `double` everywhere on the CPU; `float` only inside GPU backends, as allowed by `METHODOLOGY.md` §7. No fast-math (`/fp:precise`).
- **Eigen:** column-major storage (Eigen's default) and column vectors. Matrices are named after the frames they connect (`C_BG`, `C_NB`).
- **Random numbers:** seeded explicitly, with the seed recorded in the result's metadata.

## 4. Code
- Namespace `yf23`; one module per folder in `physics/include/yf23_physics/<module>/`.
- Files and functions in `snake_case`.
- Units in variable names when ambiguous (`span_m`, `alpha_rad`).
- Physical constants and conversions live in one header (`core/`); never typed inline.

## 5. Files
- **JSON** for specs, configuration and results; keys carry unit suffixes.
- **CSV** for tables, with a header row that includes units.
- **Meshes** (GLB, OBJ, STL) are stored in the **G frame, in metres**.
  - Our GLB files store G-frame coordinates directly. That is *not* glTF's usual y-up convention.
  - Importers must not apply a y-up → z-up conversion (in Blender: untick "+Y Up").
- **Result metadata.** Every result JSON has a `meta` block with:

  ```json
  "meta": {
    "git_commit": "", "git_dirty": false,
    "compiler": "", "compiler_version": "", "os": "",
    "hardware": {"cpu": "", "gpu": "", "ram_gb": 0},
    "dependencies": {}, "datasets": {},
    "method": "", "resolution": {}, "tolerances": {}, "seed": null,
    "assumptions": ["R-001"], "units": "SI", "created_utc": ""
  }
  ```

  `assumptions` lists the `REGISTER.md` IDs the result depends on.
