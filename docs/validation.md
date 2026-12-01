# Validation and differences from the Fortran

[← README](../README.md) · [all pages](README.md)

## Tests

```bash
pytest -q              # everything, about 4 minutes
pytest -q -m smoke     # end-to-end runs of every command and example
```

| area | checked against |
|---|---|
| disc potential, vertical structure | the Freeman closed form; a brute-force convolution for the thick disc; the isothermal sech² sheet |
| gas haloes | hydrostatic balance of every variant, in 2-D with a disc |
| N-body | the distribution function against a run of the Fortran `mk_nbody_comps` (on its energy grid, < 1 %); β(r) measured from samples; the radial Jeans equation; the r_a → ∞ and β → 0, −½ limits; refusal of unrealisable models |
| flattened N-body components | at λ = 0 the sampled shape against quadrature of the density in the full potential; unchanged particle numbers, masses and radial profile; no net rotation |
| stellar disc | sampled Σ, σ_R and thickness against their targets; vertical balance against the force computed from the potentials; the in-plane virial theorem; particle types |
| `botbol` haloes | the paper's closed-form density and slopes; self-consistency of the tables; equilibrium of samples |
| background grid, orbit | conservation of mass, momentum and energy; Kepler energy and angular momentum |
| GalIC workflow, cluster setup | snapshot checks on a stand-in snapshot; the rendered job scripts; the IC job run locally |
| every command and example | tiny inputs: consistent header, finite values, unique IDs, particles inside the box |

One test executes the notebook and is skipped unless `nbclient` and `matplotlib` are installed. There is no Fortran oracle for the
disc: the Fortran `mk_gas_disc` crashes with an out-of-bounds read in `fintrp` (`legacy/mk_gas_disc.f90`, `xp(0)`). Nothing here has
been run through SLURM or AREPO.

## Differences from the Fortran

| area | Fortran | here |
|---|---|---|
| π | 3.14159 | exact |
| compile-time choices (`-DNFW_HALO`, …) | makefile flags | runtime (`[model]`) |
| parameter file | Fortran namelist | TOML (namelists still read; `convert` command) |
| gas halo potential | `a = r200/c200`, mass `M200` | same dark halo as the disc (`--legacy` restores) |
| N-body potential interpolation | extrapolates from the wrong table segment | interpolates correctly |
| N-body taper, several components | taper computed with the global NFW scale, so a component with another scale gets a discontinuous density and a negative f | each component's own scale (identical for one component with `rscale_comp = 1`) |
| negative isotropic f | clipped silently | warning when it changes the density by > 1 % |
| N-body taper, GalIC Hernquist halo | the inside of the taper is normalised to the mass within r200 but the tail to the total mass, so the density jumps down by ((1+x)/x)² = 21 % (c = 10) at rtrunc, f rings negative (isotropic warns; any anisotropy is refused) and the total mass differs from the untapered halo | one normalisation: continuous density, positive f, same mass |
| isotropic velocity sampling | uniform velocity box, restart at a new radius after 1000 failures (depletes a cusp) | the exact sampler of the anisotropic path at β = 0 |
| N-body velocity scale | `√(G·mass_comp(1)/r_scale)` | `√(G·mtot/r_scale)` (identical for NFW/Burkert) |
| N-body energy grid | logarithmic in E: σ is 0.45× Jeans at r = 0.004 r_s in a cusp | one node per radial node (`egrid="log"` restores) |
| N-body `drptab` edge fill | mixes in `dptab` differences | same by default; `--fix-legacy` corrects |
| disc vertical positions | snapped to the 500-point z table | interpolated (`snap_z` restores) |
| disc rotation curve | last radius reads past the array (`i.lt.nr` bug) | fixed |
| bulge scale in rotation curve | `fbulge·rs`, inconsistent with its potential | same scale as the potential |
| halo recentring | shifts by the inner half's mean | not applied |
| output | Gadget binary or HDF5 | HDF5 only |
