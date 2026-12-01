# δN calculation of ζ

After the lattice evolution of inflation, InflationEasy can compute the curvature perturbation ζ nonperturbatively with the δN formalism. Each lattice site is evolved as an independent homogeneous universe, using its local number of e-folds N as time, until it reaches a common reference surface selected by φ_ref. The curvature perturbation is then ζ = N − ⟨N⟩, where N is the number of e-folds needed by each site to reach the surface.

The calculation is enabled at compile time with `perform_deltaN 1` in [parameters.h](../src/parameters.h) (the default).

## Parameters

| Parameter | Where | Meaning |
| --- | --- | --- |
| `dN` | `params.txt` | Integration step in e-folds. Nonzero; a negative value integrates backward (see below). |
| `Nend` | `params.txt` | Maximum number of e-folds to integrate (nonnegative, in either direction). |
| `deltaN_integrator` | `params.txt` | `leapfrog` (default), `rk4` or `rk45`. |
| `use_phiref_manual`, `phiref_manual_value` | `params.txt` | Set the reference surface by hand (see below). |
| `incomplete_deltaN_policy` | `params.txt` | What the post-inflationary stage does if some sites never reach the surface (see below). |
| `monotonic_potential`, `antimonotonic_potential` | `parameters.h` | Select the stopping criterion (see below). Require recompilation. |

## Choosing `dN` and `Nend`

- **`dN`** must resolve the differences in N between sites, so it should be much smaller than the typical value of ζ: $|dN| \ll \sqrt{\mathcal{P}_\zeta}$. Convergence can be checked by halving `dN`.
- **`Nend`** must be larger than the spread of N across the lattice, which is of order ζ. Otherwise some sites do not reach the surface (see *Incomplete patches*).
- The loop continues within the `Nend` budget even after all sites have reached the surface. Fixed-step methods take only whole steps, so the cost grows with `Nend/|dN|`. RK45 stops when the remaining budget is below its minimum step or within rounding tolerance. Sites that have reached the surface stay frozen.

The presets use:

| Preset | `dN` | `Nend` |
| --- | --- | --- |
| Numerical ultra-slow-roll example (`params.numerical.txt`, default `params.txt`) | `1e-4` | `2.0` |
| Analytical slow-roll example (`params.analytic.txt`) | `1e-7` | `0.001` |

The analytical example has much smaller ζ, hence the much smaller values. In both cases, check that all sites completed (see *Completion diagnostics*).

## Reference surface

By default (`use_phiref_manual = 0`), φ_ref is set to the field value of the site that is furthest along the trajectory at the end of the lattice evolution, so that every other site evolves until it reaches it. To set it by hand, use `use_phiref_manual = 1` and `phiref_manual_value`. A manual choice is needed for backward integration (`dN < 0`), and can be useful in non-attractor regimes or for potentials with several minima or plateaus, where a constant-field surface may not approximate a uniform-density surface. The code stops with an error if part of the lattice already lies beyond the chosen surface.

The compile-time switches in [parameters.h](../src/parameters.h) select how a site is judged to have reached the surface. By default, `monotonic_potential = 1` for numerical potentials and `antimonotonic_potential = 1` for analytical ones. During forward integration, a site continues while:

| Potential setting | Continue while |
| --- | --- |
| `monotonic_potential=1` | $\lvert\phi\rvert > \lvert\phi_\mathrm{ref}\rvert$ |
| `antimonotonic_potential=1` | $\lvert\phi\rvert < \lvert\phi_\mathrm{ref}\rvert$ |
| Both switches set to zero | $V(\phi) > V(\phi_\mathrm{ref})$ |

Backward integration reverses these inequalities. Equality counts as reaching the surface in either direction. Both field-based criteria work with either potential representation and are faster. The generic criterion (both switches zero) works for any potential: tabulated potentials use the table knots, and for an analytical potential the code uses its derivative to find peaks and valleys along the part of the trajectory being tested. Closely spaced extrema can fall between samples; if the potential has narrow features, reduce the accepted step size to check convergence.

Within the step in which a site crosses the surface, the crossing time is interpolated (linearly for leapfrog, with a cubic Hermite interpolation for RK4 and RK45), and the site is then frozen.

## Outputs

In `results/`:

- `spectraN.dat`: power spectrum of ζ;
- `histogramN.dat` and `histogramtimesN.dat`: one-point distribution of ζ (see below for the normalization);
- `snapshots_2d_deltaN`: a 2D slice of ζ (if 2D outputs are enabled);
- `boxN.dat`: the full 3D field of ζ, written if `output_box3D = 1` (incomplete patches are set to ζ = 0, as in the 2D slice). For large lattices this file is large (about 49 MB in a 128³ analytical run).
- `deltaN_completed.bin` and, if needed, `deltaN_incomplete.dat`: completion diagnostics (below).

## Incomplete patches

A site (patch) is incomplete if it has not reached the surface when `Nend` is used up. It may simply be slow (a larger `Nend` fixes this), or it may be trapped and never reach the surface, in which case its ζ is not defined.

### Completion diagnostics

- `results/deltaN_completed.bin`: one unsigned byte per lattice site in field-array order (1 completed, 0 incomplete).
- `results/deltaN_incomplete.dat`: written only when some patches are incomplete, with one line per incomplete patch giving the site index, the e-folds reached, φ and dφ/dN. On a $256^3$ grid with nearly all patches incomplete, this text file can take about 1 GB.
- `results/output.txt`: the completed, incomplete and total counts, the reference field, the elapsed e-folds and the mean N of completed patches.

ζ = N − ⟨N⟩ uses the mean over completed patches. The histogram contains only completed patches: each value is the fraction of completed patches in that bin, and the last two columns of `histogramtimesN.dat` give the completed and total counts, so multiplying by completed/total gives the unconditional probability. The 2D slice and `spectraN.dat` set incomplete patches to ζ = 0, so with a non-negligible incomplete fraction the spectrum is that of a masked field. If no patch completes, the code writes the mask and counts and stops.

### Post-inflationary stage

The post-inflationary (radiation) stage needs ζ at every site. By default it stops when any patch is incomplete. The optional `params.txt` key `incomplete_deltaN_policy` changes this:

- `stop` (default): write the diagnostics above and stop.
- `zero`: set ζ = 0 on incomplete patches and continue.
- `lower_bound`: set ζ = N_reached − ⟨N⟩ on incomplete patches and continue. Relative to the same completed-patch mean, this is a lower bound for a patch that crosses later in forward evolution, and an upper bound in backward evolution (`dN < 0`).

When initializing Φ, the code subtracts the whole-grid mean of the filled ζ field. Both continuing options are approximations: the linear radiation equations do not describe a patch that is still inflating, `zero` removes the largest curvature and creates sharp edges, and `lower_bound` can give |Φ| ≳ 1. The code prints a warning, records it in `results/output.txt` and writes `results/post_inflation/WARNING_incomplete_deltaN.txt`.
