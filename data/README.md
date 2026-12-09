# data/

- `yf23/yf23_specs.json` — every public YF-23 figure with its source and a confidence tag (today: published / secondary / derived / estimate; migrating to classes A–D plus a provenance type in Gate 0 step 0.2, see `docs/research/METHODOLOGY.md` §11)
- `yf23/SOURCES.md` — official sources, books, tools, printable kits
- `yf23/geometry/` — the 3D model files (GLB/OBJ/STL). Large files are not committed; regenerate them with `scripts/geometry/`
- `reference/<gate>/` — public reference data with full citations (wind-tunnel and benchmark measurements, published reference tables), added per gate
