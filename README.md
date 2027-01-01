# Magnetic symmetry patterns

A bounded computational investigation of an even-order angular potential acting on five mutually repelling vertices constrained to a circle. The project tests whether competing symmetry constraints produce inequivalent local minima beyond continuous deformation of the pentagonal arrangement.

See [MODEL.md](MODEL.md) for the mathematical model, [METHOD.md](METHOD.md) for numerical methods and limitations, and [RESULTS.md](RESULTS.md) for the latest committed experiment summary.

## Quick start

```bash
python -m pip install -e '.[dev]'
pytest
python -m magnetic_symmetry.sweep --output results
```

The default sweep is intentionally bounded and deterministic. CI runs calibration tests and the complete sweep, then uploads CSV, JSON and PNG outputs as an Actions artifact. Generated results are not committed automatically.

## Scope

- Five point particles on a unit circle; all five angular coordinates remain free under the external potential.
- Pairwise repulsion `V(r) = r**(-6)`.
- Independent external potentials with orders 4, 6 and 8.
- Dimensionless coupling normalised by the internal Hessian eigenvalue in the Fourier mode actually forced by each external potential.
- Multi-start local-minimum search and preliminary straight-line barrier diagnostics.

This is an angular point-particle model, not a quantitative model of real magnetic dipoles. Magnetic dipole orientation, vector-field geometry and translational degrees of freedom are outside the present experiment.

## Current validation status

The calibration suite contains seven tests. The full sweep writes one row per
converged minimum to `results/sweep.csv`, three phase diagrams, and
`results/summary.json`. Angular displacements are serialised as JSON arrays.

The CSV's `linear_path_barrier_diagnostic` is deliberately not called an
activation barrier: a straight interpolation is not a minimum-energy path and
does not establish a saddle. Likewise, multiple optimiser endpoints are
candidate minima until their Hessian stability and connecting barriers are
validated. The summary therefore does not automatically declare the null
hypothesis falsified.

The model is a five-particle angular repulsion model on a unit circle with an
external angular potential. It is a symmetry/energy-landscape test, not a
full magnetostatic dipole-field simulation.
