# SLDG1D Solver Documentation

## Overview

The one-dimensional semi-Lagrangian discontinuous Galerkin solver is implemented by `sldg::Solver1D`. The current implementation solves scalar one-dimensional advection problems on a uniform mesh with a Legendre modal DG basis on the reference interval `[-0.5, 0.5]`.

The solver traces cell boundaries backward along characteristics, partitions each upstream cell against the background mesh, reconstructs the old DG solution on the resulting sub-intervals, evaluates traced test functions, and assembles the next DG coefficient vector.

Primary files:

- `include/dg/sldg.h`: public `Solver1D` API, parameters, callbacks, diagnostics, and private storage.
- `src/dg/sldg1d.cpp`: full 1D SLDG implementation.
- `Testing/advection1D.cpp`: minimal driver for periodic sine-wave advection.
- `old_code/tests/sldg/sldg1d/`: legacy convergence, mass-conservation, timing, and solver smoke-test drivers.
- `include/mesh/Mesh.h`: uniform mesh and SLDG upstream mesh containers.
- `include/numerics/`: Legendre basis, quadrature, RK4 characteristic tracing, periodic helpers, and small LU solves.

## Mathematical Model

The solver is designed for a scalar transport equation of the form

```text
u_t + a(x, t) u_x = 0
```

where the velocity field `a(x, t)` is provided through a user callback. A semi-Lagrangian step computes the solution at the new time by tracing information backward from the current mesh to the previous time level.

For each physical cell, the numerical solution is represented as

```text
u_h(x)|cell = sum_j u[cell, j] phi_j(xi)
```

where `phi_j` are Legendre basis functions on `[-0.5, 0.5]`, and `xi` is the local reference coordinate.

## Public API

### Namespace and Constants

All solver objects live in the `sldg` namespace. The constant `sldg::constants::pi` is provided for examples and tests.

### `Solver1D::Params`

`Params` defines the physical domain, time stepping settings, polynomial resolution, and backend hints.

| Field | Meaning |
| --- | --- |
| `t` | Initial/current time. |
| `dt` | Current time-step size. It is updated internally. |
| `t_final` | Final simulation time. |
| `x_left`, `x_right` | Physical domain bounds. |
| `cfl` | Time-step factor. The current code uses `dt = cfl * dx`. |
| `nCell_` | Number of uniform mesh cells. |
| `nDof_` | Number of DG basis functions per cell. Polynomial degree is `nDof_ - 1`. |
| `nIntQuad_` | Number of integration quadrature points. It is set to `nDof_ + 1` by the solver. |
| `periodic` | User-level periodicity flag. The current reconstruction path wraps owner-cell indices periodically. |
| `omp_threads` | Placeholder backend hint. |
| `mpi_processor` | Placeholder backend hint. |
| `backend` | Backend label, currently used as configuration metadata. |

### `Solver1D::Callbacks`

The solver receives problem-specific functions through raw function pointers:

```cpp
struct Callbacks {
    double (*velocity)(double x, double t) = nullptr;
    double (*initValue)(double x) = nullptr;
    double (*exact)(double x, double t) = nullptr;
};
```

`velocity` is used for characteristic tracing. `initValue` is projected into the initial DG coefficients. `exact` is optional; when present, it is used by `computeError()` and `run_return()`.

### Running the Solver

The main entry points are:

- `void run()`: executes the full time loop and discards diagnostics.
- `Solver1D::Result run_return()`: executes the full time loop and returns `l2_error`, `linf_error`, and the number of time steps.

Example:

```cpp
#include "../include/dg/sldg.h"
#include <cmath>
#include <iostream>

double velocity(double x, double t) {
    (void)x;
    (void)t;
    return -1.0;
}

double initial_condition(double x) {
    return std::sin(x);
}

double exact_solution(double x, double t) {
    return std::sin(x + t);
}

int main() {
    constexpr double two_pi = 2.0 * sldg::constants::pi;

    sldg::Solver1D::Params p;
    p.t = 0.0;
    p.t_final = 1.0;
    p.x_left = 0.0;
    p.x_right = two_pi;
    p.cfl = 0.1;
    p.nCell_ = 80;
    p.nDof_ = 3;
    p.periodic = true;
    p.backend = "cpu";

    sldg::Solver1D::Callbacks cb{
        velocity,
        initial_condition,
        exact_solution
    };

    sldg::Solver1D solver(p, cb);
    const auto result = solver.run_return();

    std::cout << "L2 error   : " << result.l2_error << "\n";
    std::cout << "Linf error : " << result.linf_error << "\n";
    std::cout << "Steps      : " << result.steps << "\n";
}
```

## Algorithm Flow

`Solver1D::run_return()` owns the complete solve sequence.

1. Build a uniform mesh over `[x_left, x_right]`.
2. Set `nIntQuad_ = nDof_ + 1`.
3. Construct the diagonal mass matrix using `conMassMatrix()`.
4. Project the initial condition onto the DG basis using `initUpStreamCoeff()`.
5. Repeat until `t >= t_final`:
   - Advance time with `DT()`.
   - Trace all mesh nodes backward with `updateUpstreamMesh()`.
   - Count how many background cells each upstream interval crosses with `gridSearch()`.
   - Build interpolation RHS values with `conIntPolyPointValue()`.
   - Assemble interpolation matrices with `conIntPolyMatrix()`.
   - Solve local interpolation systems with `conInterpCoeff()`.
   - Merge upstream nodes and background mesh nodes with `conSubInterval()`.
   - Build flattened sub-interval lookup arrays with `buildSubIndex()`.
   - Evaluate the old DG solution using `conValNumFunc()`.
   - Evaluate traced test functions using `conValTestFunc()`.
   - Assemble the DG right-hand side using `conRHS()`.
   - Divide by diagonal mass entries using `getCoeff()`.
   - Promote the new coefficients to the upstream state using `updateCoeff()`.
6. Compute error diagnostics with `computeError()` when an exact solution callback is available.

## Important Internal Data Layouts

The implementation stores cell-major flattened arrays.

| Buffer | Layout |
| --- | --- |
| `massMatrix_` | `massMatrix_[cell * nDof + dof]` |
| `u_` | Current DG coefficient, `u_[cell * nDof + dof]` |
| `rhs_` | Current RHS entry, `rhs_[cell * nDof + dof]` |
| `upStreamCoeff_` | Previous-time DG coefficient, same layout as `u_` |
| `searchResult_` | Number of local sub-intervals for each current cell |
| `subStart_` | First node index in `upSubInterval_` for each current cell |
| `subOffset_` | Prefix-sum offset into flattened sub-interval buffers |
| `upIntPolyPointValue_` | `cell * nDof * nDof + dof * nDof + point` |
| `upIntPolyMatrix_` | `cell * nDof^3 + dof * nDof^2 + row * nDof + col` |
| `upInterpCoeff_` | `cell * nDof^2 + test_dof * nDof + basis_dof` |
| `valNumFunc` | `valNumFunc[sub_id * nIntQuad + q]` |
| `valTestFunc` | `valTestFunc[(sub_id * nDof + dof) * nIntQuad + q]` |

`subOffset_[nCell_]` is the total number of flattened local sub-intervals.

## Numerical Components

### Legendre Basis

`include/numerics/legendre.h` defines `legendrePoly(k, x)` on `[-0.5, 0.5]`. The current table supports basis indices `0` through `8`.

The diagonal mass entry is computed by

```text
mass(k) = dx / (2k + 1)
```

through `legenMassVal(k, dx)`.

### Quadrature

`include/numerics/quadrature.h` provides runtime and compile-time Gauss-Legendre and Gauss-Lobatto tables on `[-0.5, 0.5]`. The runtime Gauss-Legendre interface currently supports orders `1` through `5`.

Because the solver sets `nIntQuad_ = nDof_ + 1`, the current runtime quadrature tables support production runs with `nDof_ <= 4` unless the quadrature tables are extended. Some helper components support larger sizes, but quadrature is the practical limiting factor in the current code path.

### Characteristic Tracing

`updateUpstreamMesh()` uses `rungeKutta4_host()` with a negative time step to trace each mesh node from the new time level back to the previous time level.

### Interpolation Solve

`conIntPolyMatrix()` samples the backward-traced test function locations and constructs dense per-cell interpolation matrices. `conInterpCoeff()` solves one small LU system for each cell and test basis mode using `solveLU()`.

## Periodicity and Domain Handling

The example driver uses a periodic domain `[0, 2*pi]`. In `conValNumFunc()`, the owner cell for each quadrature point is wrapped with modular indexing:

```text
idxOwner = ((floor((x_mid - x_left) / dx) % nCell) + nCell) % nCell
```

The local cell bounds are then shifted by full domain lengths until they contain the quadrature point. This makes the current reconstruction behavior periodic. The `Params::periodic` flag is present in the API, but the active reconstruction path does not branch on it.

## Diagnostics

### Error Norms

`computeError()` computes:

- `L1`: quadrature approximation of the absolute error integral.
- `L2`: square root of the quadrature approximation of the squared error integral.
- `Linf`: maximum sampled pointwise error at quadrature nodes.

If `Callbacks::exact` is `nullptr`, or if coefficients are not initialized, the error values remain zero.

### Mass

`computeMass()` integrates the current DG solution over the full physical domain using Gauss-Legendre quadrature. The legacy mass-conservation driver in `old_code/tests/sldg/sldg1d/test_sldg_mass_conservation.cpp` indicates that long-time mass behavior is an intended validation target.

## Build and Run

The root `CMakeLists.txt` builds a core library and a minimal executable:

```bash
cmake -S . -B build
cmake --build build
./build/advection1D
```

Targets:

- `dgcore`: static or default CMake library containing `src/dg/sldg1d.cpp`.
- `advection1D`: example executable from `Testing/advection1D.cpp`.

## Validation Scenarios

The available current and legacy drivers suggest the following validation cases:

- Constant-velocity periodic sine advection over `[0, 2*pi]`.
- Mesh refinement convergence using `N = 20, 40, 80, 160, 320`.
- Long-time mass conservation with `t_final = 50`.
- Timing sweeps over polynomial degree and cell count.

For a constant velocity `a = -1` and initial condition `sin(x)`, the example exact solution is

```text
u(x, t) = sin(x + t)
```

For a constant velocity `a = 1`, the legacy tests use

```text
u(x, t) = sin(x - t)
```

## Current Implementation Notes

- The mesh is uniform and one-dimensional.
- The time step is based on `dt = cfl * dx`; the callback velocity magnitude is not included in the current `DT()` calculation.
- The current implementation is CPU-host oriented. Backend fields exist, but OpenMP, MPI, and GPU paths are not implemented in `Solver1D` yet.
- Runtime Gauss-Legendre quadrature supports orders `1..5`; extend `quadrature.h` before using larger `nDof_ + 1`.
- The active reconstruction path wraps periodically even though `Params::periodic` is not used as a conditional switch.
- `Callbacks::velocity` and `Callbacks::initValue` should be valid function pointers before calling `run()` or `run_return()`.
