# Convergence benchmark (scalar hilltop mode)

This benchmark checks that the scalar evolution of InflationEasy converges at the expected order as the time step and the lattice spacing are reduced, and that it reproduces linear theory for small fluctuations. It is described in Appendix A of the InflationEasy paper.

## What it tests

- **Time integration:** leapfrog, RK4 and RK45 converge at orders 2, 4 and 5 as the time step is reduced.
- **Spatial discretization:** the second-, fourth- and sixth-order stencils converge at orders 2, 4 and 6 as the lattice spacing is reduced at fixed box size.
- **Linear limit:** for small amplitudes, the lattice evolution agrees with linear perturbation theory, with a residual that scales as expected from the backreaction of the mode on the expansion.

The test calls the same field-update, integrator and stencil routines used in production runs.

## How to run it

From the repository root:

    make test-hilltop

Requirements: Git, make, a C++17 compiler, and Python 3 with NumPy, SciPy and Matplotlib. The target compiles 12 small builds (16³ to 128³, three stencils) and runs 60 measurements plus the linear check. The reference run took 47 seconds including all builds (macOS, Clang 21.1.2, four OpenMP threads). The benchmark is also part of `make test-release`.

The test passes if the command exits with status 0.

## Expected results

Fitted convergence orders from a reference run (macOS, Clang 21, 4 OpenMP threads):

| Test | Scheme | Expected | Measured |
|---|---|---:|---:|
| Time step (64³ / 128³) | Leapfrog | 2 | 2.001 / 2.001 |
| | RK4 | 4 | 3.995 / 3.995 |
| | RK45 | 5 | 5.037 / 5.068 |
| Lattice spacing (64³ → 128³) | 2nd-order stencil | 2 | 1.994 |
| | 4th-order stencil | 4 | 3.977 |
| | 6th-order stencil | 6 | 5.959 |

The maximum spatial step sensitivity was 0.020%, for the sixth-order stencil.

In the linear check, halving the initial amplitude from 0.002 to 0.001 reduces the normalized residual from 3.98×10⁻⁷ to 9.96×10⁻⁸, a factor of four.

The test fails unless:
- all errors are positive and decrease under refinement;
- each fitted order is within 0.2 of the expected value (time step: fit over all six step counts; lattice spacing: finest pair of lattices);
- halving the number of time steps in the spatial study changes each error by at most 0.1%;
- the linear-check ratio is between 3.5 and 4.5, and the residual at the smaller amplitude is below 10⁻⁶.

## Output files

Each run writes a new directory inside `hilltop-results/` containing:

- `measurements.csv`: the 60 measured and reference amplitudes and velocities, and the error of each measurement;
- `linear.csv`: the lattice and linear-theory results of the linear check;
- `orders.txt`: the fitted orders;
- `hilltop_convergence.pdf` and `.png`: the figure of Appendix A;
- `environment.json`: the tested revision, compiler, build flags, thread count and Python package versions.

To redraw the figure from an existing run:

    python3 tests/convergence_tests/report.py hilltop-results/<run>/measurements.csv <output-directory>

## How the test works

The test uses the hilltop potential with n_s = 0.97, which in code units reads Ṽ(φ) = 1 − 0.0075 φ². Because the force is linear in φ, a homogeneous field plus a single standing wave, φ = b + A cos(kx), keeps this form exactly under the full lattice evolution, including its backreaction on the expansion. The lattice problem then reduces to ordinary differential equations for a, b and A, which are solved with SciPy's DOP853 method at tight tolerances to provide the reference solution.

Setup: a periodic box of side 10 in code units, k = π (five wavelengths), s = 0, and initial values a = 1, b = 0.0935, b′ = 0.000796, A = 0.05 and A′ = 0, with a′ fixed by the Friedmann constraint. Random initial fluctuations, the linear metric correction, the δN stage and the tensor modules are all disabled.

At the final time τ̃ = 0.25, the amplitude A is measured as half the difference between the field at a crest and at a trough, and A′ in the same way from the velocities, synchronized to the same time. The error is E = sqrt[(A − A_ref)² + ((A′ − A′_ref)/k)²].

- **Time refinement** uses the second-order stencil and a reference computed with its discrete eigenvalue, q = [2 sin(kΔx/2)/Δx]², so that only the time-integration error remains. Each integrator takes 8, 10, 12, 16, 24 and 32 equal steps, on 64³ and 128³ lattices. Leapfrog starts and ends with a half drift. For RK45, each step is fixed to the requested size and must be accepted by the controller, so the measured order is that of the fifth-order update.
- **Spatial refinement** uses a reference with the continuum eigenvalue q = k², 32 RK45 steps, and lattices from 16³ to 128³.
- **Linear check** evolves the homogeneous background without the mode and solves the linear mode equation on it, on a 64³ lattice with the matched discrete eigenvalue.

## Scope

The benchmark covers the scalar inflation kernels: the integrators, the spatial stencils and the coupling of the field to the expansion. It does not test the δN stage, the linear metric correction, the tensor modules or the adaptive step selection of RK45 at production tolerances. It does not replace the convergence checks of a given simulation, which depend on the physical scenario and should be repeated for each application.

## Testing a specific revision

By default the test exports and compiles the committed sources at `HEAD`, so uncommitted changes are not tested. To test another commit or tag, or to choose the output directory:

    make test-hilltop REVISION=<commit-or-tag> HILLTOP_OUTPUT=<new-directory>

The output directory must not already exist. An interrupted run can leave partial results.
