# Using the modules directly

[← README](../README.md) · [all pages](README.md)

Every command is a thin layer over these modules.

The package is a set of independent modules, so any piece can be reused on its own. Self-contained, runnable scripts are in
[`examples/`](../examples/) (they need the package installed, or `PYTHONPATH=.` from the repository root); they use
`galaxy_components.presets.example_params()` so no parameter file is needed.

| script | shows |
|---|---|
| [`01_gas_disc.py`](../examples/01_gas_disc.py) | potential → vertical structure → rotation curve → particles |
| [`02_gas_halo.py`](../examples/02_gas_halo.py) | K&S halo vs entropy core vs zero-pressure edge |
| [`03_nbody_halo.py`](../examples/03_nbody_halo.py) | spherical N-body halo and a check against the model mass profile |
| [`04_background_grid.py`](../examples/04_background_grid.py) | AREPO background grid for **any** gas particles (`--input` an HDF5 file) |
| [`05_stitch_systems.py`](../examples/05_stitch_systems.py) | two galaxies, Kepler orbit, interface resolution, stitching |
| [`06_custom_potential.py`](../examples/06_custom_potential.py) | compose potentials; reuse the hydrostatic solver for your own Φ(R,z) |
| [`07_anisotropic_halo.py`](../examples/07_anisotropic_halo.py) | radially / tangentially biased halos (Osipkov–Merritt, constant β) and measured β(r) |

```python
import numpy as np
from galaxy_components.presets import example_params
from galaxy_components.system import build_system
from galaxy_components import merge

a = build_system(example_params(ndisc=20000), "a", halo_core=0.1)                  # one galaxy in memory
b = build_system(example_params(m200=30.0, ndisc=8000), "b", halo_core=0.1)
x1, v1, x2, v2 = merge.orbit_two_body(a.meta["m200"], b.meta["m200"], r_init=700, r_peri=30)
placed, _ = merge.resolve_gas_overlap([merge.place(a, x1, v1), merge.place(b, x2, v2, euler=(0, 60, 0))])
species, box = merge.finalise(merge.stitch(placed), background_grid=True)           # one background grid
merge.write_merged("merger.hdf5", species, box)
```

| module | contents |
|---|---|
| `potentials` | `Hernquist`, `NFW`, `LogarithmicHalo`, `ExponentialDisc` (razor-thin or sech², `z0`), `DiscSum` (thick stars plus thin gas) with `phi(R,z)`, `vc2(R)` |
| `model` | `build_model(params)` – derived radii/masses and the background components; `full_disc` – the disc the halo feels |
| `gas_disc` | `build_gas_disc`, `solve_rings` (any Φ), `sample_particles`, `resolution` |
| `gas_halo` | `build_gas_halo`, `add_entropy_core(..., zero_edge=)`, `sample_gas_halo` |
| `nbody` | `build_nbody`, `sample_nbody`, `particle_types` |
| `stellar_disc` | `build_stellar_disc`, `sample_stars`; the `StellarDisc` gives `vc`, `sigma_r`, `sigma_z`, `toomre` |
| `flatten` | N-body components in the disc's non-spherical potential: `Flattening.weights`, `solve`, `sample` |
| `botbol` | haloes defined by their distribution function: `Solution`, `lowered`, `density`, `shape` |
| `compound` | `truncate_disc`, `excise_halo` (disc ↔ halo pressure balance) |
| `backgroundgrid` | `add_background_grid` (works on any particle arrays) |
| `system` | `build_system`, `read_system` |
| `workflow` | `model_report`, `compare_snapshot`, `add_gas_to_snapshot`, `standin_snapshot` (the GalIC + gas-disc workflow) |
| `merge` | `place`, `orbit_two_body`, `resolve_gas_overlap`, `stitch`, `finalise`, `merge_from_config`, `write_arepo_suggestions` |
| `io`, `params`, `presets` | HDF5 writer, TOML/namelist parameter reader and writer, ready-made parameter sets |
