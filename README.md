# SLDG CPP

This repository contains a C++ implementation of Semi-Lagrangian Discontinuous Galerkin (SLDG) methods for transport problems. The active code path currently focuses on a one-dimensional scalar advection solver with a uniform mesh and a modal Legendre DG basis.

## Current Status

- Active 1D solver: `sldg::Solver1D`
- Public API: `include/dg/sldg.h`
- Implementation: `src/dg/sldg1d.cpp`
- Example driver: `Testing/advection1D.cpp`
- Detailed 1D solver notes: `doc/sldg1d_solver.md`
- Legacy reference code and experiments: `old_code/`

The 2D SLDG implementation and full automated test suite are still under development.

## Repository Layout

```text
.
├── CMakeLists.txt
├── README.md
├── Testing/
│   └── advection1D.cpp
├── doc/
│   └── sldg1d_solver.md
├── include/
│   ├── core/
│   ├── dg/
│   │   └── sldg.h
│   ├── mesh/
│   ├── numerics/
│   └── math_utils.h
├── old_code/
├── results/
└── src/
    └── dg/
        └── sldg1d.cpp
```

## Build Requirements

- CMake 3.12 or newer
- A C++17-compatible compiler

## Build and Run

From the repository root:

```bash
cmake -S . -B build
cmake --build build
./build/advection1D
```

The example solves a periodic sine-wave advection problem and prints the final `L2` error, `Linf` error, and number of time steps.

## Minimal Usage

```cpp
#include "dg/sldg.h"

double velocity(double x, double t);
double initial_condition(double x);
double exact_solution(double x, double t);

int main() {
    sldg::Solver1D::Params p;
    p.t = 0.0;
    p.t_final = 1.0;
    p.x_left = 0.0;
    p.x_right = 2.0 * sldg::constants::pi;
    p.cfl = 0.1;
    p.nCell_ = 80;
    p.nDof_ = 3;
    p.periodic = true;

    sldg::Solver1D::Callbacks cb{
        velocity,
        initial_condition,
        exact_solution
    };

    sldg::Solver1D solver(p, cb);
    const auto result = solver.run_return();
}
```

See `Testing/advection1D.cpp` for a complete runnable example.

## Documentation

The main developer-facing documentation for the current 1D implementation is:

- `doc/sldg1d_solver.md`

It describes the solver API, time-stepping workflow, internal data layouts, numerical components, diagnostics, validation scenarios, and current implementation limits.

## Development Notes

- The active solver uses a uniform 1D mesh.
- The DG basis is defined on the reference interval `[-0.5, 0.5]`.
- Characteristic tracing uses fourth-order Runge-Kutta.
- Runtime Gauss-Legendre quadrature currently supports orders `1..5`.
- Backend fields for CPU/GPU/OpenMP/MPI are present as configuration metadata, but only the current CPU path is implemented.
- Legacy tests under `old_code/tests/sldg/sldg1d/` are useful references for convergence, mass conservation, and timing experiments, but they are not yet wired into the current top-level build.

## Roadmap

- Finish and validate the modern 1D SLDG solver.
- Port or rewrite the legacy 1D tests for the current API.
- Add automated CMake/CI test coverage.
- Extend the implementation toward 2D SLDG.
- Add documented CPU parallel and accelerator backends when the numerical baseline is stable.
