# Methodology: how every gate is done and how results are labelled

This is the one place for the project's rules on verification, validation, uncertainty and reproducibility. Other documents link here instead of repeating them. Units, frames and file formats are in [`../CONVENTIONS.md`](../CONVENTIONS.md).

## 1. Words with fixed meanings
| Term | Meaning here | Example |
|---|---|---|
| **Verification** | Does the code solve the *stated mathematical model* correctly? Checked against exact solutions, convergence and properties | Vortex lattice gives exactly 2π for a 2D lumped vortex |
| **Cross-verification** | Our code vs *another code* solving a similar model. Shows consistency, not truth | Our vortex lattice vs VSPAERO |
| **Validation** | The model vs *independent physical measurement*. The only evidence about the real world | Our Euler solver vs ONERA M6 wind-tunnel pressures |
| **Calibration** | Adjusting an uncertain parameter so the model matches a data set. **That data set can then never be used to validate it** | Weight build-up tuned to the published 29,000 lb |
| **Reference implementation** | A published table or code result computed from the same model ([R] tag) | USSA 1976 tables |
| **Aleatoric uncertainty** | Real randomness; described by probability | Turbulence, measurement noise |
| **Epistemic uncertainty** | Lack of knowledge; described by intervals or scenarios unless a distribution can be justified | YF-23 inertia, airfoil, engine efficiencies |
| **Model-form uncertainty** | Error from the equations themselves being an approximation | Inviscid flow has no boundary layer |

## 2. The gate stages
Every gate goes through these stages in order. **Proportionality:** a small gate may merge stages, and a stage that does not apply is written down as "N/A because …". It is never skipped silently.

1. **Question and acceptance criteria.** What the gate must establish and which evidence counts.
2. **Literature review.** For each source: authors, title, year, DOI or permanent URL, the equations, figures or pages used, assumptions, applicability and limits. Entries go into `paper/refs.bib` and the Sources section of the theory note. **Citations are never invented.** Unavailable data is reported as unavailable, never replaced quietly.
3. **Theory note** `docs/theory/NN_<topic>.md` containing:
   - a plain-language explanation and the prerequisites;
   - every variable with its unit;
   - the frames used;
   - the governing equations and step-by-step derivations;
   - boundary and initial conditions, assumptions and limiting cases;
   - where the model becomes invalid;
   - alternatives and why this method was chosen;
   - the numerical method and its cost (complexity).
4. **Independent audit, before any implementation.**
   - Albert re-derives the key steps himself.
   - The algebra is checked symbolically with SymPy (`scripts/audit/`).
   - Units are checked dimensionally.
   - At least one textbook or paper is cross-referenced.
   - Each claimed "exact" solution is checked to be truly exact and not an approximation.
   - **The AI agreeing with its own earlier answer does not count as a check.**
5. **Tests first** (Catch2), each classed and given a justified tolerance (section 3).
6. **CPU implementation** in small, separately testable pieces. The double-precision CPU code is the *numerical* reference, not automatically the physical truth.
7. **Numerical verification.**
   - Observed vs theoretical convergence order, in space and time.
   - Conservation residuals and iterative-solver convergence.
   - Sensitivity to initial and boundary conditions.
   - Richardson extrapolation and the Grid Convergence Index **only where their assumptions hold**: monotone convergence, in the asymptotic range. Near shocks they usually don't hold.
   - Failures and surprises are written down, not hidden.
8. **Cross-verification** against an external code or an independent method of our own. Always called cross-verification, never validation.
9. **Validation** against independent experiment where it exists, with calibration and validation data kept separate. Where no experiment exists, the result is labelled **"numerically verified, experimentally unvalidated"**. Uncertain parameters are never tuned just to hit an expected number.
10. **Gate-level uncertainty** (section 6).
11. **GPU backend,** only where the roadmap plans one and only after stage 9 passes (section 7).
12. **Outputs:**
    - reproducible figures, tables, convergence plots and uncertainty plots;
    - a limitations summary;
    - a dated `writeup/` entry;
    - the thesis chapter (section 9);
    - generated macros in `paper/numbers.tex`.
13. **Acceptance review.** The gate gets a status (section 5). A gate may be completed with restricted claims, but never labelled "validated" without experimental evidence.

## 3. Tests and tolerances
Every test belongs to one class:

| Tag | Class | Typical tolerance justification |
|---|---|---|
| [E] | Exact solution of the model | Rounding: about k·ε·κ, with ε = 2.2e-16 (double), κ the condition number of the computation, k a small stated factor |
| [A] | Asymptotic or approximate analytic result | The size of the neglected terms (e.g. O(1/AR) for lifting-line limits), stated in the test |
| [C] | Convergence | Observed order within a stated band of the theoretical order, over at least three refinements in the asymptotic range |
| [P] | Property (conservation, symmetry, invariance) | Exact properties: rounding. Properties the scheme only approximates (e.g. RK4 energy): drift must shrink at the method's order |
| [R] | Published reference table or code result | The table's printed precision |
| [S] | Statistical | Confidence bounds from the sample size (e.g. χ² bounds for a power spectrum) |
| [G] | Regression | Bitwise or tolerance match with a stored, reviewed result, on the same build |
| [I] | Invalid input and floating-point robustness | Must fail loudly with a clear error, not return a number |

A tolerance with no reason written next to it is a bug.

## 4. Evidence labels for results
Every number in the thesis and every row in Gate 19's table carries one label:
- **Verified:** the code solves its model correctly (stages 5–7).
- **Cross-checked:** agrees with an independent code (stage 8).
- **Validated:** agrees with independent experiment within the combined uncertainty (stage 9).
- **Calibrated:** fitted to data; that data cannot also validate it.
- **Estimated:** depends on class C or D inputs; carries interval or scenario bounds.
- **Hypothetical:** a scenario ("if the stiffness were …").
- **Not establishable:** the public evidence cannot support a conclusion.

## 5. Gate status
Planned → Theory in progress → Theory reviewed → Implementation in progress → Numerically verified → Cross-checked → Experimentally validated → Completed with documented limitations. Or: Blocked by unavailable evidence.

These are not interchangeable. "Numerically verified" says nothing about the real world.

## 6. Uncertainty
- Each gate lists the uncertainty relevant to it:
  - input;
  - measurement;
  - numerical (discretisation, iteration, round-off);
  - model-form;
  - parameter;
  - interpolation;
  - geometry;
  - uncertainty inherited from earlier gates.
- **Aleatoric** uncertainty is treated with probability.
- **Epistemic** uncertainty uses documented intervals or named scenarios. A probability distribution is assigned only when the evidence justifies it. Probability boxes are used where a family of distributions is justified but its parameters are not.
- Gate 18 consolidates and propagates everything (Monte Carlo, polynomial chaos, Sobol indices, interval methods), and computes validation uncertainty in the style of ASME V&V 20 where experiment exists.

## 7. CPU and GPU backends
- **The CPU reference comes first.** The double-precision CPU result is the reference every other backend is compared with.
- **One test suite for every backend.** Each backend passes the same tests, and agrees with the CPU reference within a tolerance justified from its precision (e.g. a float32 phase-error bound).
- **Missing hardware is "skipped", never "passed".**
- **Performance is evaluated:**
  - time, memory and numerical agreement;
  - hardware utilisation, scalability and host↔device transfer cost.

  More utilisation is not assumed to mean better.
- **Profile before optimising,** and keep the scientific interface the same on every device.
- The hardware tiers themselves are described in [`../../engine/README.md`](../../engine/README.md).

## 8. Reproducibility
**Three levels:**
1. **Exact:** the same build on the same machine gives bit-identical results (required for regression tests and flight-log replay).
2. **Numerical:** different compilers, OSes or devices agree within justified tolerances. Bitwise equality across architectures is not demanded.
3. **Scientific:** an independent method reaches the same conclusion.

**Every important result records** (fields defined in `CONVENTIONS.md`):
- git commit and dirty flag;
- compiler and version, OS, hardware;
- dependency versions and input dataset versions;
- method, resolution, solver tolerances and random seed;
- assumptions, units and uncertainty.

**One command regenerates all outputs** (`make reproduce` or an equivalent documented cross-platform command).

## 9. Software quality
- Warnings as errors in CI (`/W4 /permissive-` on MSVC; `-Wall -Wextra -Wpedantic` on GCC/Clang).
- clang-tidy static analysis.
- AddressSanitizer locally with MSVC; AddressSanitizer and UndefinedBehaviourSanitizer on Linux CI.
- Debug and release presets.
- Pinned dependencies: the vcpkg baseline, and a Python lock file.
- Regression tests.
- Validated configuration input with clear error messages.
- Deterministic tests: seeded random numbers.
- Versioned scientific results.
- Public interfaces documented in the headers.
- No premature optimisation or architecture beyond what the current gate needs.

## 10. Thesis chapters
Each gate's chapter contains:
- introduction and research question;
- literature review;
- physical foundations, mathematical derivation and numerical method;
- implementation and verification method;
- validation (if available) and results;
- uncertainty and computational performance;
- discussion, limitations and conclusions;
- references.

Small gates may merge sections. Every number is traceable to a source or a run. Negative results and unresolved discrepancies are reported as results. Originality is claimed only as described in `CHARTER.md`.

## 11. Data provenance
Every physical input in `data/yf23/yf23_specs.json` will carry:
- name, symbol, value and SI unit;
- source and location in the source (page, table);
- confidence class and provenance type;
- bounds where justified;
- applicability limits;
- the date recorded.

| Class | Definition | Today's tag maps to |
|---|---|---|
| **A** | Directly measured or stated in primary documentation | `published` (official or primary sources) |
| **B** | Reliable published secondary information | `secondary` |
| **C** | Inferred from comparable documented systems or measured off a model of unknown fidelity | `estimate` (measured off the FlightGear model) |
| **D** | Assumed, hypothetical or insufficiently constrained | `estimate` (assumed), `unknown` |

**Provenance type** is separate from the class: published / derived / inferred / assumed.
- A **derived** value inherits the class of its weakest input. Example: the mean aerodynamic chord's x-position depends on `apex_x_m`, so it is class C.
- A class-D value never becomes an established fact further down the chain.
- Full precision is kept internally; reported results use justified significant figures.
- Properties of our reconstructed geometry are kept separate from measured properties of the real aircraft.

The migration of the specs file to this schema is **Gate 0 step 0.2**.

## 12. Standards and books that guide this methodology
Used as guidance. Editions and applicability are checked in the literature review, and **no formal compliance is claimed without a compliance assessment.**
- NASA-STD-7009B, *Standard for Models and Simulations*; NASA-HDBK-7009, *Handbook for Models and Simulations*.
- NASA Glenn's CFD verification and validation resources.
- ASME V&V 10 (computational solid mechanics) and V&V 20 (CFD and heat transfer).
- Oberkampf & Roy, *Verification and Validation in Scientific Computing*; Roache on grid convergence and manufactured solutions.
- LeVeque, *Finite Volume Methods for Hyperbolic Problems*; Anderson, *Computational Fluid Dynamics*; Burden & Faires, *Numerical Analysis*; Goldstein, *Classical Mechanics*.
