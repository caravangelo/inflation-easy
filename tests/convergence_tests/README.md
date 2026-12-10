# InflationEasy convergence benchmarks

The original hilltop benchmark checks scalar time and space convergence and the linear limit. The extended benchmark checks separate-universe crossing times, nonlinear scalar mode coupling, and free inflationary tensor propagation.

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

## Extended benchmark

Run `make test-extended` for tests A–C. Like `make test-hilltop`, it is included in `make test-release`. Use `REVISION=<tag-or-commit>` and `EXTENDED_OUTPUT=<new-directory>` to select the source tree and destination. The default destination is a fresh subdirectory of `hilltop-results/`. Each probe compiles exported source copies. The simulations use the full three-dimensional periodic grid. The four-thread macOS reference run with Clang 21.1.2 took 23 min 29 s including builds and reporting (A 2 s, B 274 s, C 268 s native and 864 s double).

### A — Separate-universe crossing times

On an 8³ lattice let `w = cos(2π id / 512)`, with `id` the flat site index. Set φ = 0.0935 + 0.002w, φ′ = 0.01 + 0.001w, a = 1, s = 0 and stop at φ = 0.097. The initial velocities give a transient before the crossing. In `initializeN()`, each site obtains its own H from its potential and kinetic energies and converts φ′ to u = dφ/dN. In `run_deltaN_loop()` each site independently evolves dφ/dN = u and du/dN = −(3 − u²/2)(u + Vφ/V), counting local e-folds until the first crossing. There are no spatial gradients during this stage. All 512 sites must reach the surface. The probe reads ζ from the production `saveN()` mean subtraction.

An independent DOP853 cosmic-time integration evolves φ, φ̇ and dN/dt = H to a terminal field event at each site. Its Friedmann equation is 3H² = φ̇²/2 + V. For the reference ζ use Nᵢ − ⟨Nᵢ⟩. Both the raw N and ζ RMS errors must decrease, with a fitted order within 0.2 of the expectation over dN = 1/16, 1/24, 1/32, 1/48, 1/64 and 1/96. Leapfrog interpolates linearly within each half drift. RK4 and fixed-step RK45 use cubic Hermite interpolation through the endpoint fields and velocities. This limits RK45 crossing times to fourth order.

| Order | Leapfrog | RK4 | RK45 |
|---|---:|---:|---:|
| Expected crossing time | 2 | 4 | 4 |
| Measured N | 2.029 | 4.080 | 4.009 |
| Measured ζ | 2.029 | 4.077 | 4.036 |

### B — Nonlinear scalar mode coupling

Use the original standing wave and initialization (L = 10, k = π, b = 0.0935, A = 0.05, b′ = 0.000796, A′ = 0). Add 300φ⁴ to the potential **and** 1200φ³ to its derivative in the probe. At τ̃ = 0.25, measure the field and synchronous velocity at x = 0. Project the final field onto cos(mkx) for m = 1, 2, 3. Both higher-harmonic amplitudes must exceed 0.001 times the final fundamental.

Time refinement doubles the step count from 8 to 256 on a 64³ lattice. Space refinement doubles N from 32 to 256 at fixed L and uses 64 RK45 steps, with a 32-step repeat. For either sweep, E is the difference of adjacent resolutions. Record |Δφ|, |Δφ′| and the phase-space norm √(Δφ² + Δφ′²/k²). Report every successive log₂(E_coarse/E_fine) and require the finest triple of resolutions to satisfy the nominal order ±0.2 for each observable. The spatial norm errors must change by at most 0.1% when the time step doubles.

On the 256³ sixth-order lattice the final signed cosine coefficients (fundamental, second, third) were 0.00261626, −0.00523970 and 0.0000400973. The two harmonic-to-fundamental amplitude ratios were **2.00275** and **0.01533**.

| Refinement | Expected | Field | Velocity | Norm |
|---|---:|---:|---:|---:|
| Time, leapfrog | 2 | 2.000 | 2.000 | 2.000 |
| Time, RK4 | 4 | 4.015 | 3.962 | 3.985 |
| Time, RK45 | 5 | 5.048 | 5.133 | 5.119 |
| Space, stencil 2 | 2 | 2.118 | 1.978 | 1.979 |
| Space, stencil 4 | 4 | 3.867 | 3.909 | 3.906 |
| Space, stencil 6 | 6 | 5.850 | 5.890 | 5.885 |

### C — Free inflationary tensor mode

Use the homogeneous scalar hilltop background with a = 1, b = 0.0935 and b′ = 0.000796. Initialize the symmetric xy component to 10⁻³ cos(πz) in the L = 10 periodic box, with zero tensor velocities and all other components zero. The mode is transverse and traceless. The inflationary source ∂ᵢφ ∂ⱼφ vanishes. The manuscript’s tensor evolution and inflationary source equations (`eq:GW_eom_code`, `eq:GW_source_infl`) and `src/evolution/inflation.cpp` give h″ + (2+s)(a′/a)h′ + a⁻²ˢqh = 0 in rescaled time. Here s = 0. In this homogeneous problem, the probe evaluates the initial Friedmann rate directly from the single-site energy. On 128³, explicitly summing 2,097,152 identical energies shifted a′(0) by 1.20×10⁻¹¹ and distorted the finest RK45 residual. DOP853 integrates h and h′ together with the homogeneous scalar and Friedmann expansion (rtol 3×10⁻¹⁴, atol 10⁻¹⁶, also used in A).

The time and space sweeps, discrete and continuum q, crest–trough observable, error norm, monotonicity checks, order tolerance, and spatial step-sensitivity threshold match the original scalar test. Tensor storage defaults to single precision. To resolve all six time-step errors and the finest sixth-order spatial error, test C sets `GW_DOUBLE_PRECISION` to 1 in the exported parameters.h. The native case keeps the default 0. Native-precision builds use the same exact references and repeat the spatial sweep at 32 RK45 steps. At 64³ they check leapfrog over the full time sweep, RK4 over 1, 2 and 4 steps, and RK45 over 1 and 2 steps. These coarse steps keep the RK errors above the native noise floor. For native spatial orders, the accepted pair is 64³–128³ for stencils 2 and 4 and 32³–64³ for stencil 6. The finest sixth-order pair is reported too. `orders.txt` also gives the native slopes over all six standard step counts and the absolute errors at 32 steps. The tensor test covers the inflationary stage only. The post-inflationary stage resets its time, scale factor and tensor data and evolves on a separate perfect-fluid background.

| Tensor order | Leapfrog / stencil 2 | RK4 / stencil 4 | RK45 / stencil 6 |
|---|---:|---:|---:|
| Expected time | 2 | 4 | 5 |
| Expected space | 2 | 4 | 6 |
| Double time, 64³ | 2.001 | 3.995 | 5.039 |
| Double time, 128³ | 2.001 | 3.995 | 5.043 |
| Double space, 64³–128³ | 1.994 | 3.977 | 5.959 |
| Native time, resolved steps | 1.999 | 3.935 | 5.100 |
| Native space, resolved pair | 1.993 | 3.862 | 5.909 |

At native precision the standard six-step time fits for RK4 and RK45 give apparent slopes of 0.256 and −0.271. The finest native sixth-order spatial pair gives 2.230. These values document the loss of a truncation-error slope at the selected resolution.

### Extended output

`crossings.csv` records each local N, production ζ and both references. `extended.csv` records the wave observables, tensor references and scalar Fourier coefficients. `extended_errors.csv` gives the absolute errors plotted in the figure. `orders.txt` contains all order checks, harmonic ratios and spatial step sensitivities. `environment.json`, `build_config.txt` and `elapsed_seconds.json` record the revision, environment, compiler flags and per-test wall times. The three-panel figure is `convergence_extended.pdf` and `.png`.

    python3 tests/convergence_tests/report.py hilltop-results/<run>/extended.csv <output-directory>

### Initial Hubble scale for the distributed presets

At a = 1, L = 10 and N = 128, with the supplied seed 8 and second-order stencil, the values immediately after `initializef()` are:

| Preset | Initial H in code units | L a H |
|---|---:|---:|
| `params.analytic.txt` | 0.577331435900405 | 5.77331435900405 |
| `params.numerical.txt` | 0.575200997680734 | 5.75200997680734 |

Each measurement uses the matching compile-time potential switch and the unmodified preset. The numerical run loads the distributed tables. These are the initialized lattice rates: the code recomputes `hubble_init` from the mean kinetic, potential and gradient energies after adding vacuum fluctuations.

## Scope

The benchmarks leave the linear metric correction, nonlinear GW sourcing beyond free propagation, post-inflationary tensor evolution, and adaptive step selection outside their coverage. Each physical application still requires its own convergence study.

## Testing a specific revision

By default the test exports and compiles the committed sources at `HEAD`, so uncommitted changes are not tested. To test another commit or tag, or to choose the output directory:

    make test-hilltop REVISION=<commit-or-tag> HILLTOP_OUTPUT=<new-directory>

The output directory must not already exist. An interrupted run can leave partial results.
