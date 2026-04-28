# TODO

This file tracks project-level development tasks for the SLDG C++ repository. Keep short-term engineering work here, while keeping user-facing project information in `README.md` and technical notes in `doc/`.

## High Priority

- [ ] Validate the modern 1D SLDG solver against the legacy convergence tests.
- [ ] Add automated CMake tests for `sldg::Solver1D`.
- [ ] Check long-time mass conservation for periodic 1D advection.
- [ ] Review current changed files before committing the 1D rewrite.

## Solver Development

- [ ] Extend runtime Gauss-Legendre quadrature tables beyond order 5.
- [ ] Make `Params::periodic` explicitly control boundary behavior.
- [ ] Review `DT()` so velocity magnitude can affect time-step selection when needed.
- [ ] Add input validation for required callbacks and solver parameters.
- [ ] Decide the supported maximum polynomial degree for the active CPU path.

## Testing and Validation

- [ ] Port `old_code/tests/sldg/sldg1d/test_sldg_convergence_rate.cpp` to the current API.
- [ ] Port `old_code/tests/sldg/sldg1d/test_sldg_mass_conservation.cpp` to the current API.
- [ ] Add a smoke test for `Testing/advection1D.cpp` or an equivalent minimal driver.
- [ ] Record expected error ranges for representative 1D advection cases.

## Documentation

- [ ] Keep `doc/sldg1d_solver.md` synchronized with API and implementation changes.
- [ ] Add a short numerical-method overview for the SLDG formulation.
- [ ] Document known limitations and supported parameter ranges in one place.
- [ ] Add build and test instructions once automated tests are wired into CMake.

## Future Work

- [ ] Design the modern 2D SLDG API.
- [ ] Implement the 2D SLDG solver after the 1D baseline is stable.
- [ ] Add OpenMP backend support.
- [ ] Add MPI or domain-decomposition planning notes.
- [ ] Add GPU backend planning notes after CPU validation is complete.

## Done

- [x] Add initial 1D SLDG documentation in `doc/sldg1d_solver.md`.
- [x] Normalize the project `README.md`.
