# validation/ — evidence that each module is right

One folder per gate in `RESEARCH_ROADMAP.md`. Each holds a small tool that writes its numbers to CSV/JSON with a `meta` block (`docs/CONVENTIONS.md`), the reference data it is compared against, and the resulting plots.

Despite the folder name, each comparison is labelled with what it really is (`docs/research/METHODOLOGY.md`):
- **verification**: exact solutions, convergence, properties;
- **cross-verification**: other codes;
- **validation**: independent experiment.

- `gate0_geometry/`: planform reference values (hand vs code), frame round trips, mesh dimensions vs published (a consistency check, class C)
- `gate1_atmosphere/`: USSA 1976 tables
- `gate2_rigid_body/`: exact torque-free solutions, convergence order, conservation drift
- `gate3_vlm/`: exact and limiting cases, mesh convergence, VSPAERO/AeroSandbox cross-checks, delta- and diamond-wing tunnel data
- `gate15_rcs_po/`: Mie sphere, physical-optics facets, measured flat plates

Folder numbers match the gate numbers in the roadmap. Gates 4–14 and 16–19 get their folders when we write them.
