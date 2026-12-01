# N-body halo and bulge

[← README](../README.md) · [all pages](README.md)

Modules `nbody` (inversion and sampling) and `botbol` (analytic distribution functions).

## Spherical components

`galaxy-components nbody`. Spherical, multi-component halo and bulge models (`form_comp` = `"nfw"`, `"hernquist"` or `"burkert"`),
each with a distribution function found by Eddington-type inversion in the potential of all components together. This module does not
sample a disc (see [stellar disc](stellar_disc.md) and [gas disc](gas_disc.md)). By default the disc is not in the potential either, so the halo is in equilibrium only in isolation and is perturbed when a disc
is added; `halo_feels_disc` adds the disc's enclosed mass (its monopole) to the potential ([gas halo](gas_halo.md)), and
[`halo_flatten`](#flattening-in-the-discs-potential-halo_flatten) lets the components respond to its shape. A halo that must
keep a prescribed density or anisotropy in the disc's potential needs a made-to-measure or action-based code (GalIC, AGAMA).
With `istaper` a component is truncated beyond `rtrunc_comp` × r200 by an exponential taper matched in value and slope.

Components are written as GADGET types 1 (first, the halo), 3 (second, the bulge) and 4 (third); a fourth and fifth use
types 5 and 2 only if there is no black hole and no stellar disc (`nbody.particle_types`).

## Flattening in the disc's potential (`halo_flatten`)

```toml
[model]
halo_feels_disc = true      # required: equilibrium in the disc's spherical average
halo_flatten = true         # default false
halo_flatten_lambda = 1.0   # default
```

With `halo_feels_disc` alone each component is a spherical equilibrium, f₀(E), in the potential that includes the disc's
enclosed mass. `halo_flatten` adds the response to the non-spherical remainder δΦ of the disc (stars with thickness `zdisc`,
gas razor-thin): particles drawn from f₀ are reweighted to

f = f₀(E + λ⟨δΦ⟩),

where E is the binding energy in the full potential and ⟨δΦ⟩ the average of δΦ along the orbit in the spherical potential at the
same energy and angular momentum. The components' own change of shape (l = 2, 4, 6) is added to δΦ and the weights are
recomputed five times. Equal-mass particles come from drawing a larger pool (1.5× the particle number, more if the weights are
uneven) and keeping exactly the requested number with probability proportional to weight, so particle numbers and masses are
those of the spherical model and no draw is used twice. The potential is axisymmetric (no bar or spirals), and only isotropic
components are accepted (`botbol` haloes refuse it).

**λ is a choice, not something the disc determines.** λ = 1 is first-order perturbation theory for a disc switched on slowly
(conserved actions). λ = 0, f₀(E) in the full potential, is also a steady state, with a different shape. In two test models the
shape that a relaxation in a rigid disc settled to lay near λ = 1–2; calibrating λ against a low-resolution relaxation gave
1.8 in one (Hernquist halo and bulge, GalIC M1) and values between 1.0 and 2.5 from different realisations in the other (a
dwarf with v200 = 50 km/s, no bulge).

**Check** (λ = 1, 250 000 halo particles, plus 50 000 bulge particles in M1, evolved in a rigid disc with axisymmetric
forces; one realisation of each model, not part of the test suite):

| c/a, average over 1 Gyr minus that of a spherical start relaxed for 3 Gyr | difference |
|---|---|
| dwarf halo, three shells from 0.4 to 3.8 kpc | 0.005 to 0.03 flatter |
| M1 halo, three shells from 2 to 20 kpc | 0.003 to 0.03 flatter |
| M1 bulge, four shells from 0.5 to 20 kpc | 0.01 to 0.06 flatter |

In the same shells c/a at the start and averaged over 0.5–1 Gyr differ by at most 0.03, and the mass inside radii beyond 1 kpc
stays within 2 % of a control run that keeps only the disc's spherical average. Smaller radii hold too few particles to judge
(the central mass grows in the control too). Not tested: a live disc, AREPO, a host's tides.

If more than 0.01 % of the draws reach the largest allowed weight (5), or the pool would have to exceed 8× the particle number,
a warning says so: the disc is then too strong a perturbation for the reweighting somewhere.

## Velocity anisotropy

By default each component is isotropic. Two exact anisotropic equilibria are available, set per component
in `[nbody]` (at most one of the two for a component):

| setting | model | β(r) | valid range |
|---|---|---|---|
| `raniso_comp = [r_a/r_s, …]` | Osipkov–Merritt, f = f(Q), Q = E − L²/2r_a² | r²/(r² + r_a²): isotropic centre, radial outskirts | β ≥ 0; for an NFW cusp r_a ≳ 0.5 r_s |
| `beta_comp = [β, …]` | constant anisotropy, f = L^(−2β) g(E) | β at all radii, **radial or tangential** | −3/2 < β ≤ ½ (β = ½ is the radial limit of an r⁻¹ cusp; β < −½ needs a truncated halo, `istaper` with `rtrunc_comp` > 0); a cored profile cannot be radially biased |

Both reuse the existing inversion on an effective density (ρ(1 + r²/r_a²) or r^(2β)ρ; for constant β the Abel kernel exponent
becomes ½ + β) and are sampled exactly, in a local frame along r̂ (isotropic components use the same sampler at β = 0). A distribution function
that would go negative is refused with an explanation (the test is whether dropping the negative part would change the density by
more than 0.1 %). Measured from samples, β(r) follows the target to ≈ 0.01 where there are enough particles, and the radial Jeans
equation holds to ≈ 1 %, i.e. these are real equilibria, not just correct second moments.
The isotropic path now also *warns* if its distribution function is negative where it matters (it used to clip it silently).
`raniso_comp` is in units of r_s = r200/c200; `beta_comp` is a Python-only field (the Fortran namelist reader would reject it).

## Cusps: energy grid and sampler

The distribution function is tabulated on an energy grid. The Fortran's grid is logarithmic in E, which is too coarse
near the centre of a cusp, where Ψ varies by a fraction of a percent over the inner decades: in an NFW halo it gives a velocity
dispersion of 2.0× the Jeans value at r = 0.00015 r_s, 0.73× at 0.0015 r_s and 0.45× at 0.004 r_s. The default grid here has one energy node at
Ψ(r_i) for every radial table node, so it follows the potential (logarithmic in Ψ(r_min) − E in a cusp, in E in the outer halo) and
gives σ/Jeans = 1.00 ± 0.01 from 0.003 kpc outwards at the same number of points; `egrid="log"` (CLI `nbody --log-egrid`)
restores the Fortran grid, and `egrid` also takes an explicit increasing array. Isotropic components are sampled with the same exact
sampler as the anisotropic ones (β = 0); the Fortran's uniform velocity box with a restart at a new radius after 1000 failed tries
moved particles out of a cusp (29 % of the mass inside 0.5 kpc at 10⁶ particles, in the test halo).

## Haloes from a distribution function (`botbol1`–`botbol3`)

`form_comp = ["botbol1"]`, `"botbol2"` or `"botbol3"`. The isotropic dark-matter halo of
Botbol, Belokurov, Evans & Zeng (2026, preprint), fitted to 30 Milky Way-mass dark-matter-only Auriga haloes:
f ∝ ε̂^ν (1 − ε̂)^(−μ) with ε̂ = E/Ψ(0) (form 1: μ = ν; form 2: free μ; form 3: form 1 times exp(−ε̂₀/ε̂); constants from their
Table 3, Ψ(0) = 11.95 Gρ_s r_s²). The density follows from f and the potential from Poisson's equation
(`galaxy_components.botbol`), so there is no Eddington inversion, energy grid or taper; f is positive and increases with binding
energy. The solutions here reproduce the paper's cusp slopes (0.92, 0.84, 0.87) and its slopes at R200m (3.22, 3.14, 3.34).

* Inputs: `rscale_comp` sets r_s in units of r200/c200, and ρ_s is chosen so that `fmass_comp` × M200 lies inside r200. Here
  r200 is realtra's (200 × critical density); the paper quotes R200m (mean density).
* With `istaper` the halo ends at `rtrunc_comp` × r200: the distribution function is **lowered** as in King models,
  f(ε̂) − f(ε̂_t), and the density and potential solved again, so it is an exact equilibrium with the density falling continuously to
  zero at the edge. This truncation is ours, not the paper's. The edge may lie inside r200 (then `fmass_comp` × M200 is the total
  mass); the gas halo, if any, ends at the same radius (which must then exceed r200).
* Without `istaper` the halo extends to the table edge (10⁴ kpc) and holds about twice M200 in total, so truncate it for simulations.
* A halo of this kind is self-consistent on its own: a second N-body component, anisotropy, a black hole or `halo_feels_disc` are
  refused. It is calibrated on isolated host-mass haloes, not on satellites or stripped subhaloes, and is isotropic, whereas the
  simulated haloes have β ≈ 0.2 (their radial dispersions are 7–14 % above the model's).
