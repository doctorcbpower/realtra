# Stellar disc

[← README](../README.md) · [all pages](README.md)

Module `stellar_disc`. `galaxy-components stars` writes the stars alone (with `stellar_disc_parameters.txt`: Σ, v_c, κ,
σ_R, σ_z and Q against radius); `galaxy` includes them whenever `nstar` > 0.

```toml
[disc]
mdisc = 0.04
mstar = 0.8             # the stars: this fraction of the disc (the rest is gas)
zdisc = 0.2             # required: thickness z0 / Rd (sech^2)

[stellar_disc]
nstar = 200000          # 0 (default) = no sampled stellar disc
toomre_q = 1.5          # stellar Toomre Q = sigma_R kappa / (3.36 G Sigma) at Rd / 2
sigma_scale = 2.0       # sigma_R ~ exp(-R / (sigma_scale Rd))

[model]
halo_feels_disc = true  # if [nbody] samples a halo: let it be in equilibrium with these stars too
halo_flatten = true
```

Stars are equal-mass particles of GADGET type 2, rotating the same way as the gas disc (counter-clockwise about +z). The
surface density is exponential, sampled to 12 R_d.

## The model

The recipe for the motion in the plane is McMillan & Dehnen's (2007), with two changes.

* **In the plane:** Dehnen's (1999) warm-disc distribution function, f ∝ (Ω Σ′/κσ′²) exp[Ω (L − L_c(E))/σ′²], every function
  at the radius of the circular orbit of energy E. Σ′ and σ′ are corrected iteratively until the sample has the target Σ(R)
  and σ_R(R) (to about 1 %). Points are drawn orbit by orbit.
* **Change 1, the rotation curve:** the in-plane motion uses the potential *averaged over the disc's height distribution*.
  A thick disc feels a weaker radial force than the midplane one (for z₀/R_d = 0.2–0.3, v_c is 5–8 % lower at 0.4 R_d).
* **Change 2, the vertical velocities:** the one-dimensional equilibrium of a sech² layer in the total vertical potential at
  each radius (Abel inversion), instead of the isolated sheet's σ_z² = πGΣz₀. The halo, bulge and gas also pull the stars
  towards the plane; with the sheet formula, test discs settled 12–28 % thinner than intended.

**The potential** is the spheroids plus the disc as `halo_feels_disc` sees it (stars of thickness `zdisc`, gas razor-thin).
The spheroids are the N-body components whenever `npart_comp` > 0 (so the stars match the particles that are there), and
otherwise the analytic halo and bulge of `[halo]`, `[bulge]` and `[model]`. The gas disc is always built in the analytic
ones; a warning appears if the two rotation curves differ by more than 5 % at 1–2 R_d.

## Thickness and Q are not independent

`zdisc` fixes the vertical dispersion σ_z, and `toomre_q` fixes σ_R. A thick disc with a low Q has σ_R far below σ_z, and
such a disc is not steady: its radial motions grow, probably because the radial force on a star changes with its height. A
warning appears when σ_R < 0.4 σ_z at R_d and suggests a Q.
Dwarfs are the hard case: for v200 = 50 km/s, 1.5 % disc mass (half of it stars) and z₀/R_d = 0.3, σ_R reaches σ_z only near
Q = 8, and at Q = 1.2 the radial dispersion grew by 40–90 % (measured with the prototype of this sampler). Observed
discs usually have σ_z below σ_R, so such a model is either very hot or should be thinner.

## What has been tested

The test suite checks the sample against its targets (Σ, σ_R, thickness), vertical balance against the force computed from
the potentials, and the in-plane virial theorem. Separately (one realisation of 200 000 stars each, 2 Gyr, orbits in the same
rigid potential, not part of the suite), averaged over 1–2 Gyr:

| model (z₀/R_d), Q | halo and bulge | Σ change, 0.4–5 R_d | σ_R change, 0.4–5 R_d | thickness vs target, 0.4–5 R_d | thickness vs target, 0.17 R_d |
|---|---|---|---|---|---|
| dwarf (0.3), 4 | analytic | < 1 % | +4 to +7 % | −6 to +1 % | −11 % |
| dwarf (0.3), 8 | analytic | < 1 % | within 2 % | −1 to +4 % | −6 % |
| dwarf (0.3), 8 | N-body mass table | < 1 % | within 2 % | −2 to +5 % | −7 % |
| GalIC M1 (0.2), 1.2 | analytic | < 1 % | +4 to +14 % | −5 to +1 % | −12 % |
| GalIC M1 (0.2), 2.5 | analytic | < 1 % | within 2 % | −4 to +3 % | −10 % |

Changes are measured from the start; the target thickness is that of the sech² layer. At 0.17 R_d, Σ stayed within 2 % and
σ_R rose by up to 33 % (M1, Q = 1.2). The dwarf is v200 = 50 km/s, c = 15, 1.5 % disc mass, half of it stars, no bulge.

**Live runs:** a first short, low-resolution run in Arepo with disc, bulge and halo all live, and the cluster case for the full
test, are described in [`hpc/README.md`](../hpc/README.md#the-live-disc-test-case-4). **Not yet tested:** long-term stability,
bars and spirals, and full resolution. The gravity of a hot gas halo is not included, nor is the flattening of an N-body halo (`halo_flatten`) in the stars'
potential. The separation of vertical and radial motion behind change 2 is weakest near the centre and for hot discs.

## References

McMillan & Dehnen 2007, MNRAS 378, 541 · Dehnen 1999, AJ 118, 1201
