# Gas disc

[← README](../README.md) · [all pages](README.md)

`galaxy-components disc`; modules `gas_disc`, `potentials`.

## Vertical structure and rotation curve

Isothermal gas in hydrostatic equilibrium in the analytic potential of the halo, optional bulge
and stellar exponential disc. At each radius the vertical structure solves
ρ(z) = ρ₀ exp(−(Φ_bg(R,z) − Φ_bg(R,0) + Φ_g(z))/c_s²), Φ_g'' = 4πGρ, with ρ₀ set so the surface density follows the imposed
exponential. The gas's own gravity enters only through that local vertical term and, for the rotation curve, the Freeman
formula; the rotation curve is v_rot² = v_c²(background) + v_c²(gas) + c_s² dlnρ_mid/dlnR. All rings are solved together
with a vectorised RK4 (≈ 2 s for the default mesh). The stellar-disc potential is a Hankel-transform integral.

## Stellar-disc thickness (`zdisc`)

The stellar disc in the background potential is exponential in R and, with `zdisc` = z₀/R_d > 0,
sech²(z/z₀) in height, as in GalIC (`zdisc = DiskHeight`, e.g. 0.2). This matters for the gas disc: a razor-thin stellar disc pulls
on the gas near the plane with a constant 2πGΣ, whereas a thick one gives a force that falls to zero at the plane, so a thin-disc
model makes the gas disc far too thin. For a GalIC Model-M1 stellar disc (z₀ = 0.2 R_d) the half-mass height of the gas disc is
6× the razor-thin value at 0.5 R_d, 5.6× at R_d, 3.9× at 2 R_d, 2.4× at 3 R_d and 1.3× at 5 R_d, and the rotation curve changes by about 2 %. The potential is
the thin-disc Hankel integral plus the exact plane-parallel slab difference 2πGΣ[z₀ ln(2cosh(z/z₀)) − |z|] plus a smooth remainder
tabulated by convolution (agrees with a brute-force convolution to 0.5 % in φ(z) − φ(0); v_c² equals the numerical derivative of φ to
0.2 %). The default `zdisc = 0` is unchanged.

## Vertical resolution

The gas disc's vertical structure is solved in the continuum limit; a particle code only reproduces it if the
kernel (SPH, 64 neighbours) or cell is small compared with the half-mass height H. When h/H is large the midplane density is
smoothed away, the pressure force falls short of gravity, and the disc collapses and rebounds. In a periodic-patch SPH test
(isothermal column, fixed vertical force) the collapse of H was ~0 at h/H = 1, ~7 % at 2 and ~19 % at 4. `sample_particles` therefore
warns when h/H > 2 (`gas_disc.HRES_MAX`) for more than 5 % of the gas mass, with the radii affected and the `ndisc` that would
resolve 90 % of the gas (h ∝ N^(-1/3)); `gas_disc.resolution` returns h/H ring by ring. `sampling = "sobol"` reduces the density
shot noise about 3× but not this smoothing bias; neither a zero-pressure top edge nor matching u to the SPH density helped in the same test.

Since h/H ∝ N^(-1/3) (and the scale height grows with temperature), a cold disc is expensive to resolve: for GalIC Model-M1 with a gas
disc of a quarter of the stellar mass at 10⁴ K, about 1.9 million gas particles resolve 90 % of the gas; at 3×10⁴ K about 170 000,
at 10⁵ K about 40 000. The thresholds come from the toy test, not from a production code. `galaxy-components check PARAMS` prints
h/H by radius.

## Particle placement (`sampling`)

`"poisson"` (default) draws radius, height and azimuth independently. `"sobol"` uses a scrambled Sobol' sequence in (mass inside R,
vertical quantile, azimuth, side of the plane): the same distribution, with less shot noise in the density an SPH or mesh code
estimates. Its balance properties are best for a power-of-two particle number.
