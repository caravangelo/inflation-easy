# δN evolution

## Integration and stopping criteria

Set `dN` and `Nend` in `params.txt` when `perform_deltaN=1`. The step `dN` must be nonzero. A negative step integrates backward and requires `use_phiref_manual=1`. The integration budget `Nend` is nonnegative in either direction.

The compile-time switches in [parameters.h](../src/parameters.h) select the reference surface. During forward integration a patch continues under the following conditions.

| Potential setting | Continue while |
| --- | --- |
| `monotonic_potential=1` | $\lvert\phi\rvert > \lvert\phi_\mathrm{ref}\rvert$ |
| `antimonotonic_potential=1` | $\lvert\phi\rvert < \lvert\phi_\mathrm{ref}\rvert$ |
| Both switches set to zero | $V(\phi) > V(\phi_\mathrm{ref})$ |

Backward integration reverses these inequalities. Equality counts as reaching the surface in either direction. Both field-based criteria work with either potential representation. For the generic criterion, tabulated potentials use the table knots. For an analytical potential, the code uses its derivative to find peaks and valleys along the part of the trajectory being tested. Closely spaced extrema can fall between samples. Reduce the accepted step size to check convergence if the potential has narrow features.

## Incomplete patches

A patch is incomplete if it has not reached the selected surface when `Nend` is used up. It may simply be slow (a larger `Nend` fixes this), or it may be trapped and never reach the surface, in which case its $\zeta$ is not defined.

### Completion diagnostics

- `results/deltaN_completed.bin`: one unsigned byte per lattice site in field-array order (1 completed, 0 incomplete).
- `results/deltaN_incomplete.dat`: written only when some patches are incomplete, with one line per incomplete patch with the site index, the e-folds reached, $\phi$ and $d\phi/dN$. On a $256^3$ grid with nearly all patches incomplete, this text file can take about 1 GB.
- The completed, incomplete and total counts, the reference field, the elapsed e-folds and the mean $N$ of completed patches in `results/output.txt`.

$\zeta = N - \langle N\rangle$ uses the mean over completed patches. The histogram contains only completed patches: each value is the fraction of completed patches in that bin, and the last two columns of `histogramtimesN.dat` give the completed and total counts, so multiplying by completed/total gives the unconditional probability. The 2D slice and `spectraN.dat` set incomplete patches to $\zeta=0$, so with a non-negligible incomplete fraction the spectrum is that of a masked field. If no patch completes, the code writes the mask and counts and stops.

### Radiation handoff

The radiation stage needs $\zeta$ everywhere. By default it stops when any patch is incomplete. The optional `params.txt` key `incomplete_deltaN_policy` changes this:

- `stop` (default): write the diagnostics above and stop.
- `zero`: set $\zeta=0$ on incomplete patches and continue.
- `lower_bound`: set $\zeta = N_\mathrm{reached} - \langle N\rangle$ on incomplete patches and continue. Relative to the same completed-patch mean, this is a lower bound for a patch that crosses later in forward evolution and an upper bound in backward evolution (`dN < 0`).

When initializing $\Phi$, the code subtracts the whole-grid mean of the filled $\zeta$ field. Both continuing options are approximations. The linear radiation equations do not describe a patch that is still inflating, `zero` removes the largest curvature and creates sharp edges, and `lower_bound` can give $|\Phi| \gtrsim 1$. The code prints a warning, records it in `results/output.txt` and writes `results/post_inflation/WARNING_incomplete_deltaN.txt`.
