# Hot gas halo

[← README](../README.md) · [all pages](README.md)

`galaxy-components halo`; modules `gas_halo`, `compound`.

## Komatsu & Seljak halo

Komatsu & Seljak (2001) polytropic gas, hydrostatic in the dark halo, with Γ matched at r200. With the
default `consistent` mode the gas halo sits in the **same dark halo the disc and N-body parts use**; `--legacy` reproduces the
Fortran (which used a different scale length and mass normalisation). Two options change the halo so it does not overwhelm
the disc:
* `--halo-core F` adds a constant entropy floor K(r) = K_KS(r) + F·K_KS(r200) (K = P/ρ^{5/3}) and re-solves hydrostatic
  equilibrium keeping the gas mass inside r200 (F = 0 is exactly K&S). F = 0.1 raises the fraction of the default disc surviving
  pressure confinement from 18 % to 61 % (untruncated halo; table below); beyond ~3 R_d some truncation of a 10⁴ K disc is unavoidable.
* `--zero-edge` (after Donnert 2013) makes the gas hydrostatic only out to R_max = `rtrunc`·r200 with **P(R_max) = 0**, so the
  density and temperature fall smoothly to zero rather than ending in a pressure cliff. The mass inside r200 is matched by an
  overall entropy scale; the sampled halo then holds ≈ 1.01–1.03 × f_b M200 instead of up to 1.7×.

Fraction of the default disc (`presets.example_params`) that survives pressure confinement by the halo, and the radius it reaches:

| untruncated halo (`istaper = false`) | disc mass kept | disc outer radius |
|---|---|---|
| K&S, free edge | 18 % | 2.4 kpc |
| K&S, zero edge | 16 % | 2.4 kpc |
| core 0.1, free edge | 61 % | 5.2 kpc |
| core 0.1, zero edge | 45 % | 4.3 kpc |

With the preset's truncated N-body halo (below) the edge is always zero-pressure: 19 % (2.4 kpc) for K&S, 50 % (4.3 kpc) with core 0.1.

## Halo options that follow the model

* **Truncated N-body halo (`istaper = true`).** The N-body halo is tapered beyond `rtrunc_comp`·r200 (the largest over the
  components), and the gas halo ends at the same radius with P = 0, whatever `halo_zero_edge` says. The K&S temperature profile is
  the equilibrium of the *untruncated* halo; cut at the taper radius it leaves a pressure cliff and the outskirts expand into the
  tapered potential. So the gas is re-solved in the actual enclosed mass of the N-body model (K&S entropy shape plus `halo_core`,
  mass f_b M200 inside r200): for the default NFW halo tapered at 1.5 r200 it is 1.3× colder at 0.5 r200, 2.4× at r200 and 5.7×
  at 1.3 r200, and falls to zero at the edge. `rtrunc` is then set by `rtrunc_comp`; giving a different value is an error, and
  so is a taper radius inside r200. `--legacy` skips this, as the Fortran did.
* **Halo in the gravity of the disc (`halo_feels_disc = true`).** The disc is a fixed, prescribed mass: exponential in R (mass
  `mdisc`, scale length `rdisc`): the stars (`mstar`) with the thickness `zdisc`, the gas razor-thin, and with
  `zdisc = 0` one razor-thin disc. The halo density targets are unchanged and the halo adapts to the deeper
  potential, as in made-to-measure codes but without iterating.
  *Gas*: the gas keeps the equation of state P(h) of the spherical solution (h = ∫dP/ρ), and equilibrium in halo + disc is
  h + Φ = const, so ρ(R, z) = ρ(h(R, z)) with h = h_dm(r) − [Φ_disc(R, z) − Φ_disc(pole of the edge)]. The gas is axisymmetric,
  hydrostatic to 1–3 % in both R and z (tested), zero at the same edge, and renormalised to f_b M200 inside r200. It needs a
  zero-pressure edge (`halo_zero_edge` with `rtrunc > 1`, or `istaper`); the compounding rule uses the true P_h(R, z).
  *N-body*: the disc enters the spherical potential through its enclosed mass (the monopole of its potential), so the halo
  density is exactly as specified and the distribution function is inverted in halo + disc (sampled halo obeys the radial Jeans
  equation with the disc mass to 8 %, tested). On its own this under-represents the disc's in-plane pull and leaves the halo
  spherical; `halo_flatten` [flattens it](nbody.md#flattening-in-the-discs-potential-halo_flatten).
  How much `halo_feels_disc` matters for the gas (default NFW halo tapered at 1.5 r200, K&S entropy shape, disc scale length
  0.1 r_s, razor-thin disc):

  | disc mass / M200 | gas density at 5 kpc | default disc mass surviving pressure confinement |
  |---|---|---|
  | 0.02 | × 1.7 | 34 % → 9 % |
  | 0.04 | × 2.4 | 58 % → 18 % |
  | 0.10 | × 3.9 | 78 % → 28 % |

  For the 0.10 disc the N-body halo's (3-D) velocity dispersion at 1–3 kpc rises from 185 to 426 km/s. A hot halo that ignored the disc
  was much too thin in the centre; a self-consistent one is so dense that a 10⁴ K disc survives only within a few kpc unless
  the halo entropy is raised (`halo_core`).

## Particle velocities

The Fortran also gives each halo particle a Gaussian velocity with σ = √(2u) per component (about the sound speed, ~250 km/s);
this is kept by default, `--cold` removes it.

## Compounding the disc and the halo

Built independently, the two gas components overlap and the cold disc ignores the pressure of the
hot halo. `galaxy`/`system` therefore apply a pressure-balance rule: the disc exists where its pressure ρ_d c_s² is at least the
halo's P_h(r). The disc is cut at that height (rings whose midplane pressure is below the halo's vanish) and halo particles
inside the disc region are removed. `--naive-merge` just concatenates, as `merge_comps` did. This is approximate: the halo ignores
the disc's gravity and the disc ignores the halo's weight. The disc's pressure is the one it would have with no halo around it,
so the rule removes a disc that a real halo would compress. If it removes every ring, the build stops with an error: this happens
for a light disc in a high-pressure halo, for instance one with a compact bulge in its N-body mass. A larger `halo_core`, a
smaller `fbaryon` or a heavier disc keeps some of it.
