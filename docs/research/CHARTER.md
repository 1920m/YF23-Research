# Research charter

What this project is for, what it asks, what it may claim, and where it stops. The rules for *how* each gate is done are in [`METHODOLOGY.md`](METHODOLOGY.md). The live list of assumptions and open problems is in [`REGISTER.md`](REGISTER.md).

## Purpose
To build, from the equations up, a reproducible computational-physics framework covering a supersonic aircraft's geometry, aerodynamics, mass, propulsion, flight dynamics, flight control, structural loads and radar scattering. To learn the mathematics well enough to explain and defend every part of it.

The case study is the Northrop YF-23. It is a retired prototype (1990), publicly documented only in part: dimensions, weights and some performance figures are published, but its wind-tunnel data, airfoils, mass distribution, engine data and structure are not. That gap is the scientific point of the project, not an inconvenience.

## Primary research question
**How can a reproducible, multi-fidelity computational physics framework quantify the reliability and limits of its predictions when the physical system, here the YF-23, is only partially documented?**

## Supporting questions
1. How much do different mathematical approximations (vortex lattice, panel method, linear theory, Euler CFD) change the predictions?
2. How much of the error comes from discretisation, and how does it converge?
3. How does uncertainty propagate between coupled models (geometry → aerodynamics → trim → control → performance)?
4. How does computational cost grow with model fidelity?
5. Do independent CPU and GPU implementations give the same answers, and within what tolerance?
6. Which conclusions about the aircraft can actually be defended with the public evidence, and which cannot?

## Levels of contribution
Each result in the thesis is labelled with one of these. Nothing is presented as a higher level than it is.

| Level | Meaning | Example |
|---|---|---|
| 1. Reproduction | Re-deriving and re-computing known results | Mie series for a sphere; ISA tables |
| 2. Implementation | Writing established methods from scratch and verifying them | Vortex lattice, Euler solver, Method of Moments |
| 3. Comparative experiment | Systematic comparisons between methods, fidelities or hardware | Vortex lattice vs panel vs CFD on the same wing; CPU vs GPU agreement |
| 4. Original contribution | Something not already in the literature | Only claimed once demonstrated. Likely candidate: the end-to-end credibility assessment of a partially documented aircraft (Gates 18–19) |

## How the YF-23 is treated
- **Methods are validated first on public reference configurations** that have real experimental data: the F-16 model in Stevens, Lewis & Johnson, AGARD 445.6, ONERA M6, delta-wing tunnel data, EMCC radar benchmark targets. Only then are they applied to the YF-23.
- **Every YF-23 result is a property of our approximate public reconstruction,** not of the real aircraft. It carries its uncertainty and its evidence label (see `METHODOLOGY.md`).
- **Published YF-23 figures are compared, never fitted.** A number used to calibrate a model cannot also validate it. Disagreements are explained and kept.

## Scope

**In scope (educational analysis of a public, retired design):**
- geometry and reference values;
- aerodynamics at all speeds;
- mass properties;
- a class-representative engine model;
- trim, stability and modes;
- fly-by-wire design and handling qualities;
- piloted real-time simulation;
- performance consistency checks;
- loads and aeroelasticity;
- radar scattering of the approximate shape (shape only);
- uncertainty and credibility assessment.

**Explicitly excluded:**
- radar-signature reduction or any shape optimisation to lower radar cross-section;
- detection-range, threat, jamming or electronic-warfare analysis;
- combat, weapons or mission-effectiveness analysis;
- radar-absorbing materials and coatings (radar results are shape-only);
- any claim that our numbers describe the real aircraft's classified characteristics.

## Authorship and AI assistance
This project is developed with an AI assistant (Claude). To keep the work honest and Albert's own:
- **The theory is learned, not just generated.** Albert re-derives the key steps of every theory note himself before a gate's code is written.
- **Agreement from the same AI is not verification.** Derivations are checked independently: SymPy, textbooks, Albert's own derivation (see `METHODOLOGY.md`, stage 4).
- **The thesis states which parts were AI-assisted** (code drafting, derivation drafts, documentation) and which conclusions are Albert's.

## Guiding principles
Scientific correctness over appearance. Independent evidence over agreement between programs. Understanding over speed. Reproducibility over impressive pictures. Documented limits over unsupported claims.
