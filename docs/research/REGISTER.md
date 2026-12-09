# Credibility register

A live list of everything that limits what the project can claim: assumptions, uncertain inputs, missing evidence, known limits, open discrepancies and reproducibility issues. **Items are never deleted when a gate is completed.** They change status, and closed items keep their history. Definitions of the classes and labels are in [`METHODOLOGY.md`](METHODOLOGY.md).

**Status values:** open · mitigated (bounded or worked around, limits stated) · resolved · accepted (a permanent limitation that is understood and stated).

| ID | Category | Item | Origin | Affects gates | Consequence | Status |
|---|---|---|---|---|---|---|
| R-001 | Uncertain parameter | `apex_x_m` = 5.91 m was measured off the FlightGear model (class C) | `yf23_specs.json` | 0, 3, 7, 8, 10 | Sets where the wing sits along x, so the MAC position, neutral point and static margin inherit its uncertainty | open |
| R-002 | Uncertain parameter | Wing area: sources give 900 or 950 ft². 950 ft² chosen as the definition | `yf23_specs.json` | 0, 3–7, 10, 13 | All coefficients scale with S; carried as two scenarios | open |
| R-003 | Missing evidence | Airfoil sections not published; assumed thin symmetric ~4–5 % (class D) | `yf23_specs.json` | 3–7, 14 | Camber and thickness effects on Cm0, drag and pressures are estimates | open |
| R-004 | Uncertain parameter | Fidelity of the FlightGear GPL model (the source of our mesh) is unknown (class C) | `data/yf23/geometry/` | 0, 4–6, 8, 17 | Every mesh-based result inherits shape error; the Gate 0 dimension checks bound it only partly | open |
| R-005 | Missing evidence | Moments of inertia not published (class D) | `yf23_specs.json` | 8, 10–13 | Modes and control design depend on them; carried as intervals | open |
| R-006 | Missing evidence | Internal fuel quantity and tank layout not published | `yf23_specs.json` | 8, 10, 13 | CG travel, range and endurance are estimates | open |
| R-007 | Evidence quality | "Empty weight" 29,000 lb excludes the engines (contractor figure, class B) | `yf23_specs.json` | 8 | Must be combined with an engine-weight estimate; calibration only | open |
| R-008 | Missing evidence | Engine performance known only as a thrust class (~35,000 lbf wet, 23,500 lbf dry YF120, class B); variable-cycle YF120 details not public | `yf23_specs.json` | 9, 13 | The engine model is class-representative and calibrated, not a reconstruction | accepted |
| R-009 | Missing evidence | No public YF-23 wind-tunnel or flight-test data | Public record | 3–7, 10–14 | YF-23 aero and flight results can be "validated on similar configurations", never validated for the YF-23 itself | accepted |
| R-010 | Missing evidence | Intake S-duct interior geometry not public (class D) | Public record | 17 | Multi-bounce radar results for the intakes are scenarios | accepted |
| R-011 | Scope limit | Radar-absorbing materials and coatings not modelled (scope exclusion) | `CHARTER.md` | 15–17 | Radar results are shape-only and not representative of the real aircraft | accepted |
| R-012 | Missing evidence | Structural stiffness and mass distribution not public (class D) | Public record | 14 | Aeroelastic results are scenario studies; the published Mach 1.8 flutter surge is discussed, not fitted | accepted |
| R-013 | Missing evidence | Actuator rates, bandwidths and the flight-control laws not public (class D) | Public record | 11, 12 | The fly-by-wire design is ours, not Northrop's | accepted |
| R-014 | Evidence quality | Trimmed angle of attack 60° (pilot quote via Wikipedia, class B at best); approach speed not published | `yf23_specs.json` | 10, 13 | Qualitative consistency checks only | open |
| R-015 | Convention | One "body frame" in `CLAUDE.md` mixed the geometry convention (x aft, z up) with flight dynamics | Plan audit, 2026-12-09 | 0, 2, 3, 7, 10 | Sign errors in derivatives vs the literature. Fixed by two frames and one rotation (`CONVENTIONS.md`); to be tested in Gates 0 and 2 | mitigated |
| R-016 | Reproducibility | Python requirements are not fully pinned (`numpy>=2.0` etc.) | `scripts/requirements.txt` | All Python outputs | Figures could change with package updates; lock file planned | open |
| R-017 | Reproducibility | Prototype `scripts/prototypes/yf23_aero.py` needs `yf23_voxels_20mm.npz`, which no script in the repo generates | Setup, 2026-12-09 | Prototype cross-checks | The prototype's numbers cannot be regenerated as is | open |
| R-018 | Hardware | On the development PC, Vulkan sees only the Intel UHD 620 (Vulkan 1.2); the GTX 1050's driver (461.40) is too old to be seen and the card has no ray-tracing hardware | Setup check, 2026-12-09 | 6, 12, 16, 17 (GPU steps) | The driver must be updated before the first GPU step; this PC uses the compute-shader BVH tier | open |
| R-019 | Model limit | Cooper–Harper ratings by a non-test-pilot | Plan | 12 | Subjective, qualitative evidence only | accepted |
| R-020 | Model limit | Euler CFD is inviscid; viscous drag comes from a separate friction estimate | Plan | 6, 7, 13 | Separation, buffet and vortex breakdown are not predicted | accepted |
| R-021 | Discrepancy | Mesh height 4.61 m vs published 4.24 m (+8.7 %); airframe alone 3.18 m, so the excess is in the landing gear (likely modelled uncompressed). Length −0.04 %, span −0.6 % | `validation/gate0_geometry` (0.3), 2026-12-09 | 0, 12 (ground model) | Gear geometry is not usable for ground contact as is; gear-up aero is unaffected | open |
| R-022 | Model limit | The FlightGear mesh is a visual model: 337 open and 255 non-manifold edges; 18 of 76 parts closed | `validation/gate0_geometry` (0.3), 2026-12-09 | 4, 6, 8, 16, 17 | Not usable for volumes, panel/CFD/MoM meshes until rebuilt watertight (Blender, 0.4 onwards) | open |
