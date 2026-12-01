# Workflows

[← README](../README.md) · [all pages](README.md)

End-to-end recipes. Cluster runs are described in full in [`hpc/README.md`](../hpc/README.md).

## GalIC + gas disc workflow

The usual use of this package: a collisionless galaxy (dark halo, bulge, stellar disc) already exists, typically from GalIC, and a
gas disc is added in the analytic potential of those components. [`examples/galic_gas_disc/`](../examples/galic_gas_disc/) has the
whole workflow twice, with the same parameter file ([`galic_m1.toml`](../examples/galic_gas_disc/galic_m1.toml): GalIC Model-M1 plus a gas disc):

* the notebook [`build_gas_disc_ics.ipynb`](../examples/galic_gas_disc/build_gas_disc_ics.ipynb) (needs `pip install ".[notebook]"`) goes
  through it with plots: model and rotation curve, vertical resolution against particle number and temperature, the sampled disc
  against the model, the snapshot checks, and the written IC file;
* the command line does the same, step by step or in one go:

```bash
galaxy-components check   examples/galic_gas_disc/galic_m1.toml            # model, rotation curve, h/H by radius
galaxy-components add-gas examples/galic_gas_disc/galic_m1.toml --snapshot galic.hdf5 --out ic.hdf5 --strict
examples/galic_gas_disc/build.sh galic.hdf5 ic.hdf5                         # both (STRICT=1, NDISC=..., BACKGROUND_GRID=1)
```

`add-gas` first compares the snapshot with the analytic model the gas disc is built in (halo, bulge and stellar-disc mass, the
stellar disc's scale length and thickness measured from its particles, its spin direction and centre), because the gas is in
equilibrium only in *that* potential; `--strict` turns a mismatch into an error. It then samples the gas disc, adds it as
PartType0 and writes one GADGET HDF5 file, optionally with an AREPO background grid. `check` reports the vertical resolution
(see [Vertical resolution](gas_disc.md#vertical-resolution)) and how much lighter the model halo is than GalIC's, since the gas disc is
taken out of M200 here but is not part of GalIC's halo. The Python functions are in `galaxy_components.workflow`.

## Running on a cluster (Arepo)

[`hpc/`](../hpc/) generates a run directory with two SLURM jobs, one that builds the ICs with a background grid and writes the Arepo parameter
file from them, and one that runs Arepo on them (submitted with a dependency). Three ready-made cases: a hot halo plus background grid, the
same plus a cold gas disc, and a GalIC snapshot plus hot halo plus cold gas disc plus background grid.

```bash
cp hpc/cluster.env.example hpc/ozstar.env       # account, modules, Python environment, Arepo binary, resources
python hpc/setup_run.py --galaxy hpc/cases/hot_halo_disc/galaxy.toml --run hpc/cases/hot_halo_disc/run.toml \
    --cluster hpc/ozstar.env --run-dir $SCRATCH/hot_halo_disc --submit             # --scale 0.002 for a quick test
```
A fourth case, [the live-disc test](../hpc/README.md#the-live-disc-test-case-4), runs a stellar disc, bulge and halo with gravity
only. See [`hpc/README.md`](../hpc/README.md) for the cases, what to check first, and the caveat that the Arepo parameter file
for the gas cases is an untested starting point.
