# science/ — studies built on the library

Each subfolder answers one research question using `yf23_physics` (read-only). Methods are first validated on the public reference configurations named in `RESEARCH_ROADMAP.md`, then applied to the YF-23 with uncertainty and evidence labels (`docs/research/METHODOLOGY.md`).
- `stability/`: neutral point, static margin vs CG, modes vs speed and altitude (Gate 10)
- `fcs/`: fly-by-wire design and handling-quality criteria (Gate 11)
- `piloted/`: piloted evaluation tasks and their logs (Gate 12)
- `performance/`: climb, turn, supercruise thrust vs drag, range, as consistency checks against published figures (Gate 13)
- `aeroelastic/`: loads, divergence, flutter scenarios (Gate 14)
- `rcs_maps/`: radar scattering vs angle and frequency of the approximate shape, and which features cause each peak (Gate 17; shape-only, educational, see the exclusions in `docs/research/CHARTER.md`)
- `uncertainty/`: sensitivity and uncertainty propagation (Gate 18)
- `credibility/`: the final comparison table and credibility assessment (Gate 19)

Folders are created when their study starts.
