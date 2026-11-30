# Scalar hilltop convergence

From the repository root, with Git, make, a C++17 compiler and Python 3 with NumPy, SciPy and Matplotlib installed, run

    make test-hilltop REVISION=650d2c790004e86e66a5bc41c1df06ea530e595d HILLTOP_OUTPUT=hilltop-650d2c7

The harness comes from your checkout. REVISION selects the **committed production sources** to export and compile in temporary directories. Use HEAD to validate a release candidate. Use a new output directory each time, or omit HILLTOP_OUTPUT to create a unique run inside hilltop-results/. The run writes the build settings, compiler, thread setting and package versions, 60 convergence measurements, a separate linear check, fitted orders and the publication figure (PDF and PNG). An interrupted directory can contain partial results. Success requires a zero exit status. The full matrix is part of `make test-release`. Ordinary CI retains its short convergence tests.

## What is measured

On a periodic cube of side 10, initialize the scalar to b + A cos(πx), with b = 0.0935, A = 0.05, b′ = 0.000796 and A′ = 0. Set a = 1 and obtain a′ from the expanding Friedmann constraint. Here primes denote derivatives with respect to rescaled conformal time (s = 0). The potential in code units is 1 − 0.0075 φ². The scalar evolves with the box-averaged background and metric correction disabled. The probe bypasses random initialization and calls the production time and space kernels directly. No separate-universe or tensor stage runs.

At time 0.25, A is half the field difference at opposite phases, and A′ uses the corresponding synchronized velocities. The absolute error E is the Euclidean length of the differences in (A, A′/π) from the reference. Dividing the velocity difference by the continuum wavenumber puts it on the amplitude scale. A quadratic potential preserves the constant and cosine subspace. Its mean potential is 1 − 0.0075 (b² + A²/2), and its gradient energy is qA²/(4a²). The reference evolves both amplitudes and the background using DOP853.

* **Time refinement** uses the second-order discrete eigenvalue q = [2 sin(π Δx/2)/Δx]² on each grid. Fit log E against log step over all six step counts (8, 10, 12, 16, 24, 32). Require decreasing positive errors and fitted orders within 0.2 of 2, 4 and 5 for leapfrog, RK4 and RK45 on both grids. Leapfrog starts and ends with half drifts. RK45 uses its fifth-order update, with unit tolerances and each trial step prescribed and capped. Rejection fails the test. Adaptive step selection under production tolerances requires a separate test.
* **Space refinement** uses the continuum eigenvalue q = π² and 32 RK45 steps at N = 16, 32, 64 and 128. Require decreasing positive errors and an order within 0.2 of the stencil order (2, 4 or 6) on the finest pair. Using 16 steps must change each error by at most 0.1% relative to 32 steps.
* **Linear comparison** evolves a homogeneous FLRW solution without the mode's energy, then solves the linear field equation on that prescribed background with the matched grid eigenvalue. Normalize the state error by the initial amplitude. The finite-mode energy enters the background at quadratic order, so halving the initial amplitude from 0.002 to 0.001 should reduce the normalized residual by about four. Require a ratio between 3.5 and 4.5 and a positive final residual below 10⁻⁶ on the 64³ grid. This tests scalar perturbations with the optional metric term off over the stated time interval.

To redraw the figure from a completed CSV, run `python3 tests/convergence_tests/report.py measurements.csv figure-directory`. Circles and crosses in the time panel indicate 64³ and 128³. The curves nearly coincide. Dashed lines give the theoretical orders.
