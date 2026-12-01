# Generating ICs and running Arepo on a cluster

`setup_run.py` turns a galaxy model into a **run directory** with two SLURM jobs: one builds the initial conditions
(with an Arepo background grid) and writes the Arepo parameter file from them; the other runs Arepo on those ICs.
The Arepo job is submitted with `--dependency=afterok`, so it starts only if the ICs were made.

```
hpc/
  setup_run.py            creates the run directory and renders the job scripts
  cluster.env.example     per-cluster settings: account, modules, Arepo binary, resources (copy and fill in)
  cases/
    hot_halo/               1. hot gas halo + dark matter particles + background grid
    hot_halo_disc/          2. the same + a cold gas disc (self-consistent: no stellar disc)
    hot_halo_disc_galic/    3. a GalIC snapshot (dark matter, bulge, stellar disc) + hot halo + cold gas disc + background grid
    live_disc/              4. no gas: stellar disc, bulge and live dark halo, gravity only (four variants)
  analyse_disc.py         profiles, bar strength and halo/bulge shapes from a disc run's snapshots
  templates/              make_ics.sbatch.in, arepo.sbatch.in, submit.sh.in, arepo_param.txt.in (with gas),
                          arepo_param_collisionless.txt.in (without)
```
Each case is a `galaxy.toml` (the model: the same parameter file `galaxy-components` uses) and a `run.toml` (snapshot, duration,
softenings). Cases 1, 2 and 4 build everything from `galaxy.toml`; case 3 builds the gas and adds it to a snapshot you provide.

## Usage

```bash
# once per machine (OzSTAR, NT, ...): copy and fill in  -- nothing in it is filled in for you
cp hpc/cluster.env.example hpc/ozstar.env       # ACCOUNT, MODULES, ENV_SETUP (the Python environment), AREPO_BIN, resources

# 1. a quick test with 0.2 % of the particles, in the foreground on a login node (no sbatch needed)
python hpc/setup_run.py --galaxy hpc/cases/hot_halo/galaxy.toml --run hpc/cases/hot_halo/run.toml \
    --cluster hpc/ozstar.env --run-dir $SCRATCH/hot_halo_test --scale 0.002
bash $SCRATCH/hot_halo_test/make_ics.sbatch

# 2. the real run: write the directory, then submit both jobs
python hpc/setup_run.py --galaxy hpc/cases/hot_halo_disc/galaxy.toml --run hpc/cases/hot_halo_disc/run.toml \
    --cluster hpc/ozstar.env --run-dir $SCRATCH/hot_halo_disc --submit
```
For case 3 set `[run] snapshot = "/path/to/galic.hdf5"` in a copy of its `run.toml` first (the script stops without it), and use your
GalIC disc scale length for `fdisc` in its `galaxy.toml`.

A run directory contains `galaxy.toml`, `merge.toml` (case 3), `make_ics.sbatch`, `arepo.sbatch`, `submit.sh`, `run_settings.json`,
`logs/`, then `ICs/ic.hdf5` (+ `ic.hdf5.arepo.json`, the BoxSize and reference gas mass the Arepo parameters come from),
`arepo_param.txt` and `output/`. If the Arepo job runs out of time, resubmit `arepo.sbatch`: it restarts from `output/restartfiles`.

## The live-disc test (case 4)

Do the stellar disc, bulge and halo that galaxy-components samples stay as built when all of them are live? The model is
GalIC's M1 (V200 = 200 km/s) with every component sampled here and no gas.

| file | Q | halo and bulge | particles (stars / halo / bulge) | question |
|---|---|---|---|---|
| `galaxy.toml` | 3 | flattened | 200k / 1.31M / 286k | the reference: does the equilibrium hold? |
| `galaxy_q15.toml` | 1.5 | flattened | the same | the default Q: instabilities expected |
| `galaxy_noflatten.toml` | 3 | spherical (`halo_flatten = false`) | the same | what does flattening the halo change? |
| `galaxy_coarsehalo.toml` | 3 | flattened | 200k / 327k / 286k | how much disc heating is numerical (heavier halo particles)? |

Bulge particles weigh as much as stars (3.3×10⁵ M☉), halo particles 4× as much (16× in the coarse variant). Softenings are
0.09 kpc (stars, bulge) and 0.18 kpc (halo); the run lasts 3 Gyr with 30 snapshots. Q is the value at R_d/2.

```bash
# 1. a gravity-only Arepo, built in a COPY of the source tree (other cases need a hydrodynamics build)
cp -r /path/to/arepo $HOME/arepo_gravity && cp hpc/cases/live_disc/Config.sh $HOME/arepo_gravity/
(cd $HOME/arepo_gravity && make clean && make -j8)

# 2. a cluster file pointing at it
cp hpc/ozstar.env hpc/ozstar_gravity.env        # then set AREPO_BIN=$HOME/arepo_gravity/Arepo

# 3. set up and submit all four
for g in galaxy galaxy_q15 galaxy_noflatten galaxy_coarsehalo; do
    python hpc/setup_run.py --galaxy hpc/cases/live_disc/$g.toml --run hpc/cases/live_disc/run.toml \
        --cluster hpc/ozstar_gravity.env --run-dir $SCRATCH/live_disc/$g --submit
done

# 4. compare them (--plot needs matplotlib)
python hpc/analyse_disc.py $SCRATCH/live_disc/* --out $SCRATCH/live_disc_analysis --plot
```

**Cost.** Extrapolated from short runs of 5–10 % of the particles on a few cores: roughly 100–150 core-hours per 3 Gyr run
(less for the coarse variant). Check the first job's timing before relying on it.

**Reading the results** (`summary.txt` compares the runs; the `.npz` files hold every snapshot):

* *Equilibrium:* in the reference, Σ, the dispersions and the thickness should change little, with no jump in the first
  0.1–0.2 Gyr. A jump there points at the initial conditions; a steady drift at heating or instabilities.
* *Numerical heating:* compare the growth of σ_z, σ_R and thickness with the coarse variant. If they grow much faster there, the
  reference is also affected by particle noise.
* *Instabilities:* A2 and the time it first exceeds 0.2. Spirals and bars are physical, so expect them at Q = 1.5.
* *Halo:* c/a with and without flattening. The initial value is a single snapshot and inner shells are noisy: look at the time
  series before reading anything into a change there.

**What has been run.** The reference case at 10 % of the particles for 0.5 Gyr (Arepo built with this `Config.sh`): surface
density stayed within 3 % at all radii, thickness within 5 % inside 1.5 R_d, A2 inside 1.5 R_d stayed below 0.04 and the disc
tilted by under 1°. Thickness grew by 6–14 % beyond 2 R_d, and σ_R by up to 10 % inside 2.5 R_d but 35–40 % at 4.9 R_d, where
σ_R is small; with so few particles that growth cannot yet be separated from numerical heating. The bulge kept its shape. The
other three variants have not been run.

## What the three gas cases model

| case | gas | dark matter / stars | notes |
|---|---|---|---|
| `hot_halo` | hot halo, K&S entropy with a core, in the NFW halo, ending at 1.5 r200 with P = 0 | N-body NFW halo, tapered at 1.5 r200 | background grid fills the box (5 x the gas extent) |
| `hot_halo_disc` | + exponential gas disc at 10⁴ K, 3×10⁹ M☉, scale length 3 kpc, quasi-random (Sobol) sampling | N-body NFW halo of mass 0.997 M200 | halo gas and dark matter are in equilibrium with the disc's gravity (`halo_feels_disc`) |
| `hot_halo_disc_galic` | halo + disc as in `hot_halo_disc`, built in the analytic potential of GalIC Model-M1 | GalIC snapshot | stellar disc thickness (`zdisc`) matches GalIC's `DiskHeight` |

## Things to check before a production run

* **The Arepo parameter file for gas runs is a starting point.** `templates/arepo_param.txt.in` holds the essentials (box, units, softenings, the
  reference gas mass for refinement, output cadence); it has not been run against an Arepo binary (the collisionless template
  of case 4 has). At least one name is likely to need changing: the Arepo source used for case 4 expects
  `UnitVelocity_in_cm_per_s` where this template writes `UnitVelocity_in_cms`. Parameter names and defaults
  differ between versions and depend on your `Config.sh`, so compare it with the example parameter file of your build, or give
  `[arepo] param_template` your own file using the same `@NAME@` placeholders (`IC_FILE`, `OUTPUT_DIR`, `BOXSIZE`, `TIME_MAX`,
  `TIME_BET_SNAP`, `MAX_DT`, `TIMELIMIT_CPU`, `REF_GAS_MASS`, `SOFT_GAS`, `SOFT_DM`, `SOFT_STARS`, `NWRITE`).
* **Gas disc without a stellar disc (case 2).** All the baryons are gas, so Arepo sees the same model the ICs were built in. The disc
  mass is kept at 3×10⁹ M☉ because a cold, gas-only disc is Toomre-unstable at the centre if it is heavier (`galaxy-components disc`
  writes Q(R) to `disc_parameters.txt`). With a stellar disc *as analytic potential only* (`mstar > 0` in case 2) the gas would not be in
  equilibrium in Arepo, which has no such potential: use case 3, where the stars are particles.
* **Vertical resolution of the disc.** At 10⁴ K the disc is a few tens of pc thick, thinner than the gas kernel or cell for any particle
  number you can afford, which makes it collapse and rebound. `galaxy-components check hpc/cases/<case>/galaxy.toml` prints h/H by radius and
  the particle number that would resolve it (see the main README, *Vertical resolution*), and `make_ics.sbatch` warns in its log.
* **Baryon normalisation in case 3.** In the GalIC convention M200 is the Hernquist total mass of the *collisionless* components. The
  hot gas (`fbaryon` x M200) and the gas disc are then added on top, so the system holds more than M200. `check` reports how much lighter the
  model's halo is than GalIC's.
* **Resources.** The defaults in `cluster.env.example` (8 cores, 64 GB, 4 h for the ICs; 2 nodes x 32 tasks, 24 h for Arepo) are guesses.
  Check `sacct -j JOBID --format=MaxRSS,Elapsed` after the first run and adjust. The background-grid step is the memory-hungry one at
  millions of particles.
* The IC job needs the Python environment that has `galaxy-components` installed (`pip install .`), set through `ENV_SETUP`.
