# Mini State-Space Theory

A collection of **from-scratch, zero-dependency C implementations** of university-level state-space control theory. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating textbook equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|--------|--------|-------------|
| [mini-canonical-forms](mini-canonical-forms/) | Matrix operations, system interconnections, controllable/observable/Jordan canonical forms | MIT 6.241J, Stanford EE363 |
| [mini-controllability](mini-controllability/) | Kalman rank condition, controllability Gramian, PBH tests, decomposition, minimum energy control | MIT 6.241J, MIT 2.151 |
| [mini-minimal-realization](mini-minimal-realization/) | Balanced realization, Ho-Kalman algorithm, Kalman decomposition, model order reduction | MIT 6.241J, Stanford EE363 |
| [mini-observability](mini-observability/) | Observability rank condition, Gramian, PBH test, detectability, nonlinear observability | MIT 6.241J, MIT 2.151 |
| [mini-output-feedback](mini-output-feedback/) | LQG controller, observer-based controllers, static/dynamic output feedback, stability analysis | MIT 6.241J, Stanford ENGR205 |
| [mini-similarity-transform](mini-similarity-transform/) | Balanced realization, canonical forms, modal decomposition, invariance verification | MIT 6.241J, Stanford AA203 |
| [mini-state-feedback](mini-state-feedback/) | Pole placement, LQR, deadbeat control, gain scheduling, integral action | MIT 6.241J, Stanford AA203 |
| [mini-state-space-models](mini-state-space-models/) | State-space representation, transfer function conversion, stability analysis, numerical solvers | MIT 6.241J, MIT 16.30 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes
- **Practical demos** — controllers, observers, canonical decompositions, model reduction, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-canonical-forms
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-state-space-theory/
├── mini-canonical-forms/        # Matrix operations, system interconnections, canonical forms
├── mini-controllability/        # Controllability analysis, Gramian, PBH test, decomposition
├── mini-minimal-realization/    # Balanced realization, Ho-Kalman, model order reduction
├── mini-observability/          # Observability matrix, Gramian, PBH, detectability
├── mini-output-feedback/        # LQG, observer-based controllers, output feedback design
├── mini-similarity-transform/   # Similarity transforms, balanced forms, modal decomposition
├── mini-state-feedback/         # Pole placement, LQR, deadbeat, gain scheduling
└── mini-state-space-models/     # State-space models, conversions, stability analysis
```

## Status

**COMPLETE** ✅ — All 8 sub-modules pass `make test`.

| Sub-Module | Lines (include+src) | Tests | Status |
|--------|------|-------|--------|
| mini-canonical-forms | 3,942 | 13/13 | ✅ |
| mini-controllability | 5,095 | 20/20 | ✅ |
| mini-minimal-realization | 7,837 | 29/29 | ✅ |
| mini-observability | 5,630 | ALL | ✅ |
| mini-output-feedback | 3,782 | 18/18 | ✅ |
| mini-similarity-transform | 4,122 | 41/41 | ✅ |
| mini-state-feedback | 6,560 | 22/22 | ✅ |
| mini-state-space-models | 4,455 | 62/62 | ✅ |
| **TOTAL** | **41,423** | **227+** | **PASS** |

## License

MIT
