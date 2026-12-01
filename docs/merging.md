# Merging systems and the background grid

[← README](../README.md) · [all pages](README.md)

Modules `merge`, `system`, `backgroundgrid`.

## Merging systems

A **system** is one galaxy (gas disc + gas halo + N-body parts, already compounded). `merge` reads a TOML file
([`examples/merger.toml`](../examples/merger.toml)) listing any number of systems, each either **built** from a parameter file or
**loaded** from an existing GADGET HDF5 file (including Fortran output), and writes one stitched file.

```toml
output = "merger_ic.hdf5"
seed = 7
[background_grid]            # one grid on the combined gas
enabled = true
[gas_overlap]                # default mode = "pressure"
mode = "pressure"            # or "none"
k = 32
[orbit]                      # positions/velocities of systems 0 and 1 from a Kepler orbit (x-y plane, CM frame)
systems = [0, 1]
r_init = 700.0
r_peri = 30.0
ecc = 1.0
[[system]]
name = "primary"
params = "galaxy_params.toml"         # build ... (a .toml or a legacy namelist file)
[system.options]                      # kwargs of build_system (halo_core, zero_edge, cold_halo, ...)
halo_core = 0.1
[system.overrides]                    # any Params field
ndisc = 40000
[[system]]
name = "secondary"
file = "other.hdf5"                   # ... or load
euler = [0, 60, 0]                    # z-x-z Euler angles [deg]
position = [300, 0, 0]                # (unless an [orbit] sets them)
velocity = [-50, 0, 0]
type_map = { 1 = 2 }                  # keep this system's halo as PartType2
taper_mass = 0.99                     # old merge_comps options: taper_mass,
reduce_stellar_mass = { type = 2, fraction = 0.5 }   #   reduce_stellar_mass,
excise_types = [3]                                   #   excise_types
```

Systems keep their particle types when stitched. Type 2 is the stellar disc and type 3 the bulge, so when a `type_map`
moves a halo, as above, choose a type that no other system uses for something else.

**Gas interfaces between systems.** Where the gas of two systems overlaps, `merge` applies a pairwise pressure-balance rule in the
spirit of Donnert (2013), who resamples the overlapping gas rather than adding it: each gas particle's pressure
P = (γ−1)ρu is estimated from its `k` nearest neighbours, and a particle is removed if any other system's gas would have a higher
pressure at that point, so the higher-pressure gas wins. It needs only particles, so it works for systems loaded from files; the
price is a noisy estimate and a sharp cut. With `mode = "none"` the gas is superposed and a warning is printed if the gas extents
overlap. Choose `r_init` larger than the sum of the gas extents (`rtrunc·r200` each) for the cleanest start.

## AREPO background grid

`--background-grid` (port of AREPO's `ADDBACKGROUNDGRID`, `src/add_backgroundgrid`). An oct-tree is
built on the gas; a massless cell is placed at each leaf-node centre; every particle's mass, thermal energy and momentum are spread
onto the cells within its smoothing length with the cubic-spline kernel (conserved exactly; the smoothing length is the distance to
the `--nngb`-th neighbour, since AREPO recomputes it). The box is `--boxsize-factor` (default 5, clamped to AREPO's 2–15) times the
gas extent, all species are shifted to the box centre, `BoxSize` is written to the header, and the file is double precision with a
`Masses` block (zero-mass cells are expected). Printed AREPO values: `BoxSize`, `ReferenceGasPartMass`; AREPO's `MeanVolume` comes
from its internal `GridSize`, which is not reproduced.

The suggestions are also written next to the IC file, as `<file>.arepo.json`. The gas in such a file is cells of unequal mass:
`ReferenceGasPartMass` is the mass of the original particles, not the mean cell mass.
