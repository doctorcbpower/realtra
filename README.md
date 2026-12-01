# realtra

![Realtra banner](./realtra_banner.jpg)

Equilibrium initial conditions for galaxy simulations: a **gas disc**, a hot **gas halo**, a **stellar disc** and
**N-body halo/bulge** components, built consistently in one dark-matter potential, stitched together
into one or more **systems** (e.g. for a merger), and optionally converted to an **AREPO** initial condition with a
background grid. 

**Scope.** The value of this package is in building **satellite galaxies** and other gas-rich systems: a small galaxy with its own
gas disc, hot halo, stellar disc and N-body halo, compounded by pressure balance, placed on an orbit around a host, resolved where gas
overlaps, and written with an AREPO background grid. The N-body halo/bulge sampler is spherical (Eddington-type inversion,
isotropic or anisotropic, or an analytic distribution function, optionally flattened approximately by a disc); it is there to be understood and to give a working default, not to
compete with dedicated codes. For a host that needs a live halo responding properly to a disc (flattened, self-consistent,
action-based or made-to-measure), build it with GalIC, AGAMA or similar and load that file; the satellites and the gas come from here.

The maintained implementation is the Python package [`galaxy_components/`](galaxy_components/). The original
Fortran codes it grew out of are kept in [`legacy/`](legacy/) (with their own README).

```
                 ┌─► disc    gas disc in hydrostatic equilibrium (analytic potential)  ┐
                 ├─► halo    hot gas halo, hydrostatic in the same dark halo           │
 params.toml ────┤                                                                     ├─► system ─► merge ─► IC file
                 ├─► stars   warm stellar disc                                         │  (compounded)  (orbit, overlap,
                 └─► nbody   halo and bulge particles                                  ┘                 background grid)
```

## Contents
[Install](#install) · [Quick start](#quick-start) · [Workflows](#workflows) · [Parameter file](#parameter-file) ·
[Commands](#commands) · [Documentation](#documentation) · [Limitations](#limitations) · [References](#references)

## Install

Python ≥ 3.11. From a clone of this repository:

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[test]"        # numpy>=2, scipy>=1.12, h5py (+ pytest, f90nml); editable, so edits take effect
pytest -q                       # 251 tests (one needs jupyter), ~4 min
galaxy-components --help        # console script (also: python -m galaxy_components ...)
```
The only required dependencies are `numpy`, `scipy` and `h5py`; `f90nml` is optional and only needed to read legacy Fortran
namelist parameter files (`pip install ".[namelist]"`). `pip install .` (non-editable) works too, and `pip wheel .` builds a wheel containing only the package. After installing, the scripts in
[`examples/`](examples/) run from anywhere (without installing, run them from the repository root with `PYTHONPATH=.`).

Units throughout: **kpc, km/s, 10¹⁰ M☉** (so G = 4.3×10⁴ kpc (km/s)² / 10¹⁰ M☉).

## Quick start

```bash
# a whole galaxy (gas disc + gas halo + N-body halo), with an AREPO background grid
galaxy-components galaxy examples/galaxy_params.toml --outdir out --background-grid --halo-core 0.1 --zero-edge

# a two-galaxy parabolic merger from a TOML description
galaxy-components merge examples/merger.toml --outdir out

# or script the pieces yourself
python examples/02_gas_halo.py
```
[`examples/galaxy_params.toml`](examples/galaxy_params.toml) is a commented parameter file for a 10¹² M☉ galaxy.

## Workflows

**Add a gas disc to a GalIC snapshot** ([notebook and scripts](examples/galic_gas_disc/), [details](docs/workflows.md)):

```bash
galaxy-components check   examples/galic_gas_disc/galic_m1.toml            # model, rotation curve, vertical resolution
galaxy-components add-gas examples/galic_gas_disc/galic_m1.toml --snapshot galic.hdf5 --out ic.hdf5 --strict
```

**Generate ICs and run AREPO on a cluster** ([`hpc/`](hpc/README.md): hot halo; plus a cold disc; GalIC snapshot plus both):

```bash
cp hpc/cluster.env.example hpc/ozstar.env       # account, modules, Python environment, AREPO binary, resources
python hpc/setup_run.py --galaxy hpc/cases/hot_halo_disc/galaxy.toml --run hpc/cases/hot_halo_disc/run.toml \
    --cluster hpc/ozstar.env --run-dir $SCRATCH/hot_halo_disc --submit             # --scale 0.002 for a quick test
```

## Parameter file

Parameters are a **TOML** file (standard library, no extra dependency): one table per group, real lists and booleans, comments.
See [`examples/galaxy_params.toml`](examples/galaxy_params.toml) for a commented template.

```toml
[halo]
m200 = 100.0            # virial mass [1e10 Msol]
[gas_disc]
ndisc = 20000
[nbody]
npart_comp = [20000]    # lists may be shorter than 5; unset entries keep their defaults
form_comp = ["nfw"]
```
Files are validated strictly: an unknown table or field, a value of the wrong type, or a field in the wrong table is an error
that names the file and suggests the right table, so a typo can never be silently ignored. Omitted fields take their defaults.

**Legacy namelists.** A Fortran namelist file (`&HALO ... /`, e.g. the old `parameters.txt`) is still read if it does not end in
`.toml` and `f90nml` is installed (`pip install ".[namelist]"`). Convert it once with

```bash
galaxy-components convert parameters.txt -o params.toml      # writes only the non-default values; --all writes everything
```
The legacy Fortran programs in [`legacy/`](legacy/) still need the namelist form ([`examples/galaxy_params.txt`](examples/galaxy_params.txt)).

| table | fields | meaning |
|---|---|---|
| `[halo]` | `m200`, `v200`, `c200`, `qflat`, `rcore` | virial mass [10¹⁰ M☉] (or `v200`), concentration; log-halo flattening/core |
| `[disc]` | `mdisc`, `mstar`, `fdisc`, `fhole`, `fdref`, `sigma0`, `zdisc` | disc mass (>0: fraction of M200; ≤0: absolute), stellar fraction, scale length as a fraction of the halo scale, inner hole, stellar-disc thickness z₀/R_d (GalIC `DiskHeight`; 0 = razor-thin), … |
| `[bulge]` | `mbulge`, `fbulge` | Hernquist bulge mass and scale |
| `[gas_disc]` | `temp`, `ndisc`, `sampling` | gas-disc temperature [K], particle count (0 = no gas disc), placement `"poisson"` (default) or `"sobol"` (quasi-random: about 3x less density shot noise, same distribution) |
| `[gas_halo]` | `fbaryon`, `nhalo`, `rtrunc`, `form`, `v_radial` | baryon fraction, particles inside r200 (0 = no gas halo), sampling edge / r200 (set by `rtrunc_comp` when `istaper`), `"nfw"` or `"hernquist"` |
| `[stellar_disc]` | `nstar`, `toomre_q`, `sigma_scale` | star particles (0 = none; needs `mstar` > 0 and `zdisc` > 0), stellar Toomre Q at R_d/2 (default 1.5), scale of σ_R ∝ exp(−R/(sigma_scale·R_d)) (default 2) ([stellar disc](docs/stellar_disc.md)) |
| `[black_hole]` | `mbh` | central black-hole mass |
| `[nbody]` | `ncomp`, `npart_comp`, `fmass_comp`, `form_comp`, `rscale_comp`, `rtrunc_comp`, `raniso_comp`, `beta_comp`, `istaper` | N-body components (`"nfw"`, `"hernquist"`, `"burkert"`, or a [`"botbol1"`–`"botbol3"`](docs/nbody.md#haloes-from-a-distribution-function-botbol1botbol3) halo on its own); lists are per component, at most 5; `raniso_comp`/`beta_comp` set the velocity anisotropy ([N-body](docs/nbody.md#velocity-anisotropy)) |
| `[output]` | `disc_file`, `halo_file`, `nbody_file`, `stars_file`, `snap_format` | output names; **only HDF5 (`snap_format = 3`) is written** |
| `[model]` | `halo_type`, `galic`, `halo_core`, `halo_zero_edge`, `halo_feels_disc`, `halo_flatten`, `halo_flatten_lambda`, `nrbin`, `nzbin`, `log_zmin`, `log_zmax`, `snap_z` | options that replaced the Fortran `-D` compile flags, plus the newer ones |

Parameters that the Fortran namelist carried but that nothing used or implemented (`sigma200`, `lambda_b`, `fdecay`, `glass_file`,
`ispoisson`, `tabfile`, `istabulated`, `exponential_disc`) are not silently accepted: a TOML file that sets one is an error that says
why, and a legacy namelist gives a warning and drops the value (only if it differs from the old default).

`[model]`: `halo_type = "hernquist" | "nfw" | "logarithmic"` (default `"hernquist"`), `galic = true` (GalIC
conventions: the Hernquist halo has total mass `mhalo` and scale `a = r200/c200 · √(2 f(c))`), `halo_core` (entropy
floor), `halo_zero_edge` (zero-pressure edge; both in [gas halo](docs/gas_halo.md)), `halo_feels_disc` (halo equilibrium
includes the disc's gravity), `halo_flatten` with `halo_flatten_lambda` (N-body components
[flattened by the disc](docs/nbody.md#flattening-in-the-discs-potential-halo_flatten)), `nrbin`/`nzbin` (gas-disc mesh, default 150 × 500).

## Commands

`galaxy-components <command> PARAMS [--outdir DIR] [--seed N]` (or `python -m galaxy_components ...`)

| command | builds | notable options |
|---|---|---|
| `disc` | gas disc (+ `vrot_components.txt`, `disc_parameters.txt`) | |
| `stars` | stellar disc (+ `stellar_disc_parameters.txt`) | |
| `nbody` | N-body components (+ `distribution_function.txt`) | `--fix-legacy`, `--log-egrid` |
| `halo` | gas halo | `--halo-core F`, `--zero-edge`, `--legacy`, `--cold` |
| `galaxy` / `system` | gas disc + gas halo + stellar disc + N-body in one file | all `halo` options, plus `--naive-merge`, `--no-nbody`, `--background-grid`, `--boxsize-factor`, `--nngb`, `--name` |
| `merge CONFIG.toml` | several systems stitched into one file | see [Merging](docs/merging.md) |
| `check` | nothing: rotation curve, gas scale heights, vertical resolution | `--ndisc N` |
| `add-gas` | an existing snapshot plus the gas disc, in one file | `--snapshot`, `--out`, `--ndisc`, `--sampling`, `--strict`, `--background-grid` |

Particle types follow GalIC: 0 gas, 1 halo, **2 stellar disc, 3 bulge** (the second N-body component), 4 a third
component, 5 black hole. Before the stellar disc was added, the second component was written as type 2.

With `--background-grid`, `galaxy`, `merge` and `add-gas` also write the AREPO parameter suggestions to `<file>.arepo.json`.

## Documentation

| page | contents |
|---|---|
| [Gas disc](docs/gas_disc.md) | vertical equilibrium, thick stellar disc, **resolution requirements**, particle placement |
| [Stellar disc](docs/stellar_disc.md) | distribution function, thickness and Q, what has been tested |
| [Hot gas halo](docs/gas_halo.md) | entropy core, edges, disc gravity, disc–halo pressure balance |
| [N-body halo and bulge](docs/nbody.md) | inversion, flattening by the disc, anisotropy, cusps, `botbol` haloes |
| [Merging and background grid](docs/merging.md) | merge files, gas interfaces, the AREPO grid |
| [Workflows](docs/workflows.md) · [cluster runs](hpc/README.md) | end-to-end recipes |
| [Python API](docs/python_api.md) | modules and example scripts |
| [Validation](docs/validation.md) | tests and differences from the Fortran |

## Limitations

* **Vertical resolution of cold gas discs.** A 10⁴ K disc is usually thinner than the kernel or cell, so it collapses and rebounds
  ([details](docs/gas_disc.md#vertical-resolution)); the code warns, but cannot cure it.
* N-body halos do not rotate, and by default a disc is not in their potential. `halo_feels_disc` adds only its monopole;
  `halo_flatten` adds an approximate, axisymmetric response to its shape for isotropic components, whose strength (λ) is a
  choice ([details](docs/nbody.md#flattening-in-the-discs-potential-halo_flatten)). It has not been tested with a live disc or
  in AREPO. Anything more is left to dedicated codes (see Scope). Anisotropy is Osipkov–Merritt or constant β in (−3/2, ½];
  the `botbol` haloes are isotropic and stand alone.
* In the GalIC workflow the gas disc is taken out of M200, so the model halo is lighter than GalIC's by the gas mass; a hot gas halo
  adds `fbaryon` × M200 on top of GalIC's total mass. The workflow has been run on a stand-in snapshot, not on GalIC output.
* The sampled stellar disc is built in a rigid, axisymmetric potential. With a live halo it has had only a short,
  low-resolution run: long-term evolution, bars, spirals and stability are untested
  ([cluster test](hpc/README.md#the-live-disc-test-case-4)). It is least accurate near the centre, and a disc that is thick but
  has a low Q does not hold its radial dispersion ([details](docs/stellar_disc.md)).
* A 10⁴ K exponential disc inside a hot halo is pressure-confined at a few scale lengths ([table](docs/gas_halo.md)).
* Systems are superposed, not re-equilibrated, apart from the gas pressure-balance rules.
* Only the gravity-only cluster case has been run through AREPO (locally, at low resolution). The gas outputs and the AREPO
  parameter file for them in `hpc/` have not: that file is a starting point.
* Glass-file sampling, Gadget binary output, `form_comp = "general"` and tabulated gas-halo profiles are not supported.

## References

Komatsu & Seljak 2001, MNRAS 327, 1353 (gas halo) · Donnert 2013, arXiv:1311.7066 (finite-boundary gas, interface handling) ·
Hernquist 1990 · Springel, Di Matteo & Hernquist 2005 · Yurin & Springel 2014, MNRAS 444, 62 (GalIC) · Freeman 1970 (exponential
disc) · Weinberger, Springel & Pakmor 2020 (AREPO) · Botbol, Belokurov, Evans & Zeng 2026, arXiv:2611.35205 (analytic halo
distribution functions).
