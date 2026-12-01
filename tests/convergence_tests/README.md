# Convergence benchmark (scalar hilltop mode)

This benchmark checks that the scalar evolution of InflationEasy converges at the expected order as the time step and the lattice spacing are reduced, and that it reproduces linear theory for small fluctuations.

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
| | RK45 | 5 | 5.037 / 5.069 |
| Lattice spacing (64³ → 128³) | 2nd-order stencil | 2 | 1.994 |
| | 4th-order stencil | 4 | 3.977 |
| | 6th-order stencil | 6 | 5.959 |

The maximum spatial step sensitivity was 0.020%, for the sixth-order stencil.

Across ten initial amplitudes from 10⁻⁵ to 0.2, the maximum normalized lattice–exact residual E/A(0) was 5.48×10⁻¹², at A(0) = 10⁻⁵. The normalized lattice–linear residual had a fitted log–log slope of 1.997474 for A(0) ≥ 10⁻⁴.

The test fails unless:
- all errors are positive and decrease under refinement;
- each fitted order is within 0.2 of the expected value (time step: fit over all six step counts; lattice spacing: finest pair of lattices);
- halving the number of time steps in the spatial study changes each error by at most 0.1%;
- E(lattice, exact)/A(0) is below 10⁻¹¹ at every sampled amplitude;
- the log–log slope of E(lattice, linear)/A(0) against A(0), fitted for A(0) ≥ 10⁻⁴, is within 0.05 of 2.

## Output files

Each run writes a new directory inside `hilltop-results/` containing:

- `measurements.csv`: the 60 measured and reference amplitudes and velocities, and the error of each measurement;
- `linear.csv`: lattice, exact and linear-theory amplitudes and velocities at the ten sampled initial amplitudes;
- `linear_exact_curve.csv`: exact amplitudes and velocities for 50 logarithmically spaced initial amplitudes from 7×10⁻⁶ to 0.3;
- `orders.txt`: the fitted orders;
- `hilltop_convergence.pdf` and `.png`: the convergence figure;
- `hilltop_linear.pdf` and `.png`: mode amplitude and normalized residuals from the amplitude scan;
- `environment.json`: the tested revision, compiler, build flags, thread count and Python package versions.

To redraw the figures from an existing run:

    python3 tests/convergence_tests/report.py hilltop-results/<run>/measurements.csv <output-directory>

## How the test works

The test uses the hilltop potential with n_s = 0.97, which in code units reads Ṽ(φ) = 1 − 0.0075 φ². Because the force is linear in φ, a homogeneous field plus a single standing wave, φ = b + A cos(kx), keeps this form exactly under the full lattice evolution, including its backreaction on the expansion. The lattice problem then reduces to ordinary differential equations for a, b and A, which are solved with SciPy's DOP853 method at tight tolerances to provide the reference solution.

Setup: a periodic box of side 10 in code units, k = π (five wavelengths), s = 0, and initial values a = 1, b = 0.0935, b′ = 0.000796, A = 0.05 and A′ = 0, with a′ fixed by the Friedmann constraint. Random initial fluctuations, the linear metric correction, the δN stage and the tensor modules are all disabled.

At the final time τ̃ = 0.25, the amplitude A is measured as half the difference between the field at a crest and at a trough, and A′ in the same way from the velocities, synchronized to the same time. The error is E = sqrt[(A − A_ref)² + ((A′ − A′_ref)/k)²].

- **Time refinement** uses the second-order stencil and a reference computed with its discrete eigenvalue, q = [2 sin(kΔx/2)/Δx]², so that only the time-integration error remains. Each integrator takes 8, 10, 12, 16, 24 and 32 equal steps, on 64³ and 128³ lattices. Leapfrog starts and ends with a half drift. For RK45, each step is fixed to the requested size and must be accepted by the controller, so the measured order is that of the fifth-order update.
- **Spatial refinement** uses a reference with the continuum eigenvalue q = k², 32 RK45 steps, and lattices from 16³ to 128³.
- **Linear check** uses 32 RK45 steps on a 64³ lattice with the second-order stencil. For each initial amplitude, the exact reference includes the mode energy in the expansion, starting with the Friedmann constraint. The linear reference evolves the mode on the homogeneous background. Both use the matched discrete eigenvalue.

## Scope

The benchmark covers the scalar inflation kernels: the integrators, the spatial stencils and the coupling of the field to the expansion. It does not test the δN stage, the linear metric correction, the tensor modules or the adaptive step selection of RK45 at production tolerances. It does not replace the convergence checks of a given simulation, which depend on the physical scenario and should be repeated for each application.

## Testing a specific revision

By default the test exports and compiles the committed sources at `HEAD`, so uncommitted changes are not tested. To test another commit or tag, or to choose the output directory:

    make test-hilltop REVISION=<commit-or-tag> HILLTOP_OUTPUT=<new-directory>

The output directory must not already exist. An interrupted run can leave partial results.
