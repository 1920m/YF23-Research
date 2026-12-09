# validation/ — proof that each module is right

One folder per gate in `RESEARCH_ROADMAP.md`. Each holds a small tool that writes its numbers to CSV/JSON, plus the reference data it is compared against and the resulting plots.

- `gate0_atmosphere/` → ISA tables
- `gate1_rigid_body/` → conservation and convergence checks
- `gate2_vlm/` → textbook wings, Helmbold, mesh convergence
- `gate3_rcs/` → sphere (Mie), flat plate, corner reflectors

(Folder numbering will be lined up with the roadmap gates as each is written.)
