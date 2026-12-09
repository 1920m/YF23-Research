# validation/ — proof that each module is right

One folder per gate in `RESEARCH_ROADMAP.md`. Each holds a small tool that writes its numbers to CSV/JSON, plus the reference data it is compared against and the resulting plots.

- `gate0_geometry/` → planform reference values (hand vs code), model dimensions vs published
- `gate1_atmosphere/` → ISA tables
- `gate2_rigid_body/` → conservation and convergence checks
- `gate3_vlm/` → textbook wings, Helmbold, mesh convergence
- `gate7_rcs/` → sphere (Mie), flat plate, corner reflectors

Folder numbers match the gate numbers in the roadmap. Gates 4, 5, 6 and 8 get their folders when we write them.
