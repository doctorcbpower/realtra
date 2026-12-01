"""A sampled stellar disc: exponential in radius, sech^2 in height, with a warm distribution function.

The recipe is that of McMillan & Dehnen (2007, MNRAS 378, 541) for the motion in the plane, with two changes.

In the plane the distribution function is ``f_new`` of Dehnen (1999, AJ 118, 1201),

    f(E, L) ~ Omega Sigma' / (kappa sigma'^2) exp[ Omega (L - Lc(E)) / sigma'^2 ],

every function evaluated at the radius of the circular orbit of energy E.  Sigma' and sigma' are corrected iteratively
until the surface density and the radial dispersion of the sample match the targets: the exponential disc, and
sigma_R(R) ~ exp(-R / (``sigma_scale`` Rd)) with the Toomre parameter Q = sigma_R kappa / (3.36 G Sigma) equal to
``toomre_q`` at Rd/2.  Draws are made orbit by orbit (Dehnen, section 5), one point per orbit.

Change 1: the motion in the plane takes place in the potential *averaged over the disc's own height distribution*, not
the midplane potential.  A thick disc feels a weaker radial force than the midplane one (v_c 5-8 % lower at 0.4 Rd for
z0/Rd = 0.2-0.3), and with the midplane curve the inner disc rearranges itself.

Change 2: the vertical velocities come from the one-dimensional equilibrium of a sech^2 layer in the total potential,
psi(z) = Phi(R, z) - Phi(R, 0), by Abel inversion,

    f(E_z) = -1 / (sqrt(2) pi) int_E drho/dpsi / sqrt(psi - E) dpsi,

in place of the isolated-sheet dispersion sigma_z^2 = pi G Sigma z0, which ignores the halo, bulge and gas and leaves
the disc too thin.  This is exact only if the vertical and radial motions decouple, which fails near the centre and
for hot discs.

The potential is rigid and axisymmetric: the spheroids (the N-body components if the model samples any, else the
analytic halo and bulge) plus the disc as ``halo_feels_disc`` sees it (stars of thickness ``zdisc``, gas razor-thin).
A hot gas halo's gravity is not included.  Nothing here addresses stability against bars and spirals.
"""
import warnings
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline

from . import flatten, nbody
from .constants import GGDT, PI
from .model import build_model, full_disc
from .potentials import ExponentialDisc

XMAX = 12.0               # the disc is sampled to this many scale lengths (it holds all but 1e-4 of the mass)
SIGMA_RATIO_MIN = 0.4     # warn if sigma_R / sigma_z at Rd is below this
NITER = 4                 # corrections of Sigma' and sigma'
NPOOL = 400_000           # draws per correction
CHUNK = 200_000
NQUAD = 48                # points per half orbit


# ---------------------------------------------------------------- the spheroidal components
class _Analytic:
    """The analytic halo and bulge of the model, plus a central black hole."""

    def __init__(self, components, mbh):
        self.parts, self.mbh = components, mbh

    def phi(self, R, z):
        out = sum(c.phi(R, z) for c in self.parts)
        return out - GGDT * self.mbh / np.hypot(R, z) if self.mbh > 0 else out

    def vc2(self, R):
        return sum(c.vc2(R) for c in self.parts) + GGDT * self.mbh / R


class _Tabulated:
    """A sphere given by its enclosed mass on a radial grid (the N-body components as sampled)."""

    def __init__(self, r, m):
        self.lr, self.m, self.rmax, self.mtot = np.log(r), m, r[-1], m[-1]
        self.spl = CubicSpline(self.lr, -GGDT * nbody._tail_potential(r, m))       # zero at r[-1]

    def phi(self, R, z):
        r = np.maximum(np.hypot(R, z), np.exp(self.lr[0]))
        inside = self.spl(np.log(np.minimum(r, self.rmax)))
        return inside + GGDT * self.mtot * (1.0 / self.rmax - 1.0 / np.maximum(r, self.rmax))

    def vc2(self, R):
        return GGDT * np.interp(np.log(R), self.lr, self.m) / R


def has_nbody(p):
    return any(n > 0 for n in p.npart_comp[:p.ncomp])


def _analytic_spheroids(p, model):
    return _Analytic([c for c in model.components if not isinstance(c, ExponentialDisc)], p.mbh)


# ---------------------------------------------------------------- vertical structure
class _Vertical:
    """Velocities of a sech^2 layer in psi(z) = Phi(R, z) - Phi(R, 0), tabulated on radii and heights."""

    def __init__(self, disc, sph, rd, z0, nr=60, nz=70, nv=240):
        self.z0 = z0
        self.rv = np.geomspace(0.01, 1.05 * XMAX, nr) * rd
        z = 0.05 * z0 * np.sinh(np.linspace(0, np.arcsinh(16.0 / 0.05), 500))
        phi = disc.phi(self.rv, z) + sph.phi(self.rv[:, None], z[None, :])
        rho = 1 / np.cosh(z / z0) ** 2
        self.zq = np.linspace(0, 9.0, nz) * z0
        self.cdf = np.empty((nr, nz, nv))
        self.vmax, self.sig2 = np.empty(nr), np.empty(nr)
        self.error = 0.0                       # worst relative error of the density rebuilt from f, |z| < 3 z0
        for i in range(nr):
            psi = phi[i] - phi[i, 0]
            if not (np.diff(psi) > 0).all():
                raise RuntimeError(f"the vertical potential is not monotonic at R = {self.rv[i]:.3g} kpc")
            drho = np.gradient(rho, psi, edge_order=2)
            top = psi[-1]
            f = -nbody._fabel_integral(top - psi, top - psi[::-1], drho[::-1]) / (np.sqrt(2) * PI)
            f = np.maximum(f, 0.0)
            self.sig2[i] = np.trapezoid(rho * z * np.gradient(psi, z), z) / np.trapezoid(rho, z)   # vertical virial
            self.vmax[i] = 6.5 * np.sqrt(self.sig2[i])
            v = np.linspace(0, self.vmax[i], nv)
            for j, zz in enumerate(self.zq):
                g = np.interp(np.interp(zz, z, psi) + 0.5 * v ** 2, psi, f, right=0.0)
                c = np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] + g[:-1]))))
                if zz <= 3 * z0:
                    rebuilt = 2 * c[-1] * (v[1] - v[0]) * np.cosh(zz / z0) ** 2
                    self.error = max(self.error, abs(rebuilt - 1))
                self.cdf[i, j] = c / c[-1] if c[-1] > 0 else np.linspace(0, 1, nv)

    def sample(self, R, z, rng):
        """v_z at (R, z): the neighbouring table nodes are chosen at random with linear weights."""
        nr, nz, nv = self.cdf.shape
        n = R.size
        fi = np.interp(np.log(R), np.log(self.rv), np.arange(nr))
        fj = np.interp(np.abs(z), self.zq, np.arange(nz))
        i = np.minimum(fi.astype(int) + (rng.random(n) < fi % 1), nr - 1)
        j = np.minimum(fj.astype(int) + (rng.random(n) < fj % 1), nz - 1)
        k = i * nz + j
        flat = (self.cdf.reshape(nr * nz, nv) + 2.0 * np.arange(nr * nz)[:, None]).ravel()   # one increasing array
        u = rng.random(n) + 2.0 * k
        col = np.clip(np.searchsorted(flat, u) - k * nv, 1, nv - 1)
        lo, hi = flat[k * nv + col - 1], flat[k * nv + col]
        t = np.where(hi > lo, (u - lo) / np.where(hi > lo, hi - lo, 1.0), 0.5)
        v = (col - 1 + t) * self.vmax[i] / (nv - 1)
        return v * np.where(rng.random(n) < 0.5, -1.0, 1.0)


# ---------------------------------------------------------------- the disc
@dataclass
class StellarDisc:
    mass: float
    rd: float
    z0: float
    q: float
    sigma_scale: float
    lr: np.ndarray             # ln R of the dense table
    phi: np.ndarray            # height-averaged potential
    omega: np.ndarray
    kappa: np.ndarray
    lcirc: np.ndarray          # R v_c
    vertical: _Vertical = None
    mid: np.ndarray = None     # radii of the correction bins
    fsig: np.ndarray = None    # ln correction of Sigma'
    fvel: np.ndarray = None    # ln correction of sigma'
    sigma0: float = 0.0        # target sigma_R at Rd/2
    error: tuple = (0.0, 0.0)  # rms ln error of Sigma and sigma_R, 0.15-5 Rd

    def at(self, table, R):
        x = np.clip((np.log(R) - self.lr[0]) / (self.lr[1] - self.lr[0]), 0, self.lr.size - 1.000001)
        i = x.astype(int)
        return table[i] + (x - i) * (table[i + 1] - table[i])

    def surface_density(self, R):
        return self.mass / (2 * PI * self.rd ** 2) * np.exp(-np.asarray(R) / self.rd)

    def sigma_r(self, R):
        """Target radial velocity dispersion [km/s]."""
        return self.sigma0 * np.exp(-(np.asarray(R) - 0.5 * self.rd) / (self.sigma_scale * self.rd))

    def sigma_z(self, R):
        """Mass-weighted vertical dispersion that the thickness requires [km/s]."""
        return np.sqrt(np.interp(np.log(R), np.log(self.vertical.rv), self.vertical.sig2))

    def vc(self, R):
        """Circular speed in the height-averaged potential [km/s]."""
        return self.at(self.lcirc, R) / R

    def toomre(self, R):
        return self.sigma_r(R) * self.at(self.kappa, R) / (3.36 * GGDT * self.surface_density(R))

    # ------------------------------------------------------------ orbits
    def _correction(self, f, R):
        return 1.0 if f is None else np.exp(np.interp(np.log(R), np.log(self.mid), f))

    def draw(self, n, rng):
        """Up to ``n`` points of the distribution function, one per orbit, each with a weight.

        The guiding radius comes from the target surface density and the angular momentum from the exponential in
        ``f``; orbits with |L| > Lc(E) are rejected.  The weight is (Sigma'/Sigma) kappa / omega_R.
        Returns R, vR, vphi and the weight.
        """
        x = np.linspace(0, XMAX, 4000)
        cum = 1 - (1 + x) * np.exp(-x)
        re = self.rd * np.maximum(np.interp(rng.random(n) * cum[-1], cum, x), 2e-3)
        sig = self.sigma_r(re) * self._correction(self.fvel, re)
        lc = self.at(self.lcirc, re)
        energy = self.at(self.phi, re) + 0.5 * (lc / re) ** 2         # so that vR^2(re) = (Lc^2 - L^2) / re^2 exactly
        ang = lc + sig ** 2 * np.log(1.0 - rng.random(n)) / self.at(self.omega, re)
        rlo, rhi = np.exp(self.lr[0]), np.exp(self.lr[-1])
        bound = energy - self.phi[-1] - 0.5 * (ang / rhi) ** 2 < 0
        ok = (np.abs(ang) <= lc) & bound
        re, energy, ang = re[ok], energy[ok], ang[ok]
        m = re.size

        def vr2(r):
            shape = (-1,) + (1,) * (r.ndim - 1)
            return 2 * (energy.reshape(shape) - self.at(self.phi, r)) - (ang.reshape(shape) / r) ** 2

        def turning_point(a, b):                      # vR^2 < 0 at a, >= 0 at b (a may lie on either side)
            a, b = np.log(a), np.log(b)
            for _ in range(55):
                c = 0.5 * (a + b)
                forbidden = vr2(np.exp(c)) < 0
                a, b = np.where(forbidden, c, a), np.where(forbidden, b, c)
            return np.exp(b)

        peri = turning_point(np.full(m, rlo), re)
        apo = turning_point(np.full(m, rhi), re)
        eta = (np.arange(NQUAD) + 0.5) * PI / NQUAD    # R = mean - half cos(eta) removes the turning points
        mean, half = 0.5 * (apo + peri), 0.5 * (apo - peri)
        v2 = vr2(mean[:, None] - half[:, None] * np.cos(eta))
        floor = 1e-10 * np.abs(v2).max(axis=1, keepdims=True) + 1e-30
        kap = self.at(self.kappa, re)
        dt = np.where(half[:, None] > 1e-3 * mean[:, None],             # near-circular orbits: dt -> 1 / kappa
                      half[:, None] * np.sin(eta) / np.sqrt(np.maximum(v2, floor)), 1.0 / kap[:, None])
        t = np.concatenate((np.zeros((m, 1)), np.cumsum(dt, axis=1)), axis=1)
        period = 2 * t[:, -1] * PI / NQUAD
        u = rng.random(m) * t[:, -1]                    # a random time on the half orbit
        k = np.clip((t[:, 1:] < u[:, None]).sum(axis=1), 0, NQUAD - 1)
        i = np.arange(m)
        frac = (u - t[i, k]) / (t[i, k + 1] - t[i, k])
        r = mean - half * np.cos((k + frac) * PI / NQUAD)
        vr = np.sqrt(np.maximum(vr2(r), 0.0)) * np.where(rng.random(m) < 0.5, -1.0, 1.0)
        weight = kap * period / (2 * PI) * self._correction(self.fsig, re)
        return r, vr, ang / r, weight

    def _pool(self, n, rng):
        parts = [self.draw(min(CHUNK, n - lo), rng) for lo in range(0, n, CHUNK)]
        return [np.concatenate([q[k] for q in parts]) for k in range(4)]


def _iterate(d: StellarDisc, niter, npool, nbin=28):
    """Correct Sigma' and sigma' (Dehnen, section 3.2.1) with the same random numbers every time."""
    edges = np.geomspace(0.03, 9.0, nbin + 1) * d.rd
    d.mid = np.sqrt(edges[1:] * edges[:-1])
    x = np.linspace(0, XMAX, 40001) * d.rd
    dm = x * np.exp(-x / d.rd)
    dm /= dm.sum()
    target = lambda w: np.histogram(x, edges, weights=w)[0]
    mass_t = target(dm)
    sig_t = np.sqrt(target(dm * d.sigma_r(x) ** 2) / mass_t)
    d.fsig, d.fvel = np.zeros(nbin), np.zeros(nbin)
    use = (d.mid > 0.15 * d.rd) & (d.mid < 5 * d.rd)
    for it in range(niter + 1):
        r, vr, _, w = d._pool(npool, np.random.default_rng(100))
        h = lambda q: np.histogram(r, edges, weights=q)[0]
        mass, msig = h(w), h(w * vr ** 2)
        good = mass > 0
        es = np.where(good, np.log(np.where(good, mass, 1) / w.sum() / mass_t), 0.0)
        ev = np.where(good, 0.5 * np.log(np.where(good, msig, 1) / np.where(good, mass, 1)) - np.log(sig_t), 0.0)
        d.error = (float(np.sqrt(np.mean(es[use] ** 2))), float(np.sqrt(np.mean(ev[use] ** 2))))
        if it < niter:
            d.fsig = np.clip(d.fsig - es, -2.5, 2.5)
            d.fvel = np.clip(d.fvel - ev, -2.5, 2.5)


def check_params(p):
    model = build_model(p, verbose=False)
    if model.mstar <= 0 or model.mdisc <= 0:
        raise ValueError("a stellar disc (nstar > 0) needs mdisc != 0 and mstar > 0")
    if model.mstar > model.mdisc * (1 + 1e-9):
        raise ValueError(f"mstar ({model.mstar:g}) exceeds the disc mass mdisc ({model.mdisc:g})")
    if p.zdisc <= 0:
        raise ValueError("a stellar disc (nstar > 0) needs a thickness: set zdisc > 0 (z0 / Rd)")
    if not (p.toomre_q > 0 and p.sigma_scale > 0):
        raise ValueError("a stellar disc needs toomre_q > 0 and sigma_scale > 0")
    return model


def build_stellar_disc(p, model=None, nb=None, verbose=True, niter=NITER, npool=NPOOL) -> StellarDisc:
    """Potential, frequencies, vertical equilibrium and corrected distribution function of the stellar disc.

    ``nb`` is the ``NBodyModel`` of ``p`` if it has been built already; it is used (and built if needed) whenever
    ``p`` samples N-body particles, so that the stars sit in the potential of the particles that will be there.
    """
    log = print if verbose else (lambda *a, **k: None)
    checked = check_params(p)
    model = checked if model is None else model
    rd, z0 = model.rdisc, p.zdisc * model.rdisc
    disc = full_disc(model, p.zdisc)
    analytic = _analytic_spheroids(p, model)
    if has_nbody(p):
        nb = nbody.build_nbody(p, verbose=False) if nb is None else nb
        sph = _Tabulated(nb.rtab, nb.menc_tab.sum(axis=0) + p.mbh)
        if not p.halo_feels_disc:
            warnings.warn("the N-body components are not in equilibrium with the disc: set halo_feels_disc = true "
                          "(and halo_flatten for their shape)", RuntimeWarning, stacklevel=2)
        if p.ndisc > 0 and model.mdisc > model.mstar:
            r = rd * np.array([1.0, 2.0])
            ratio = np.sqrt((sph.vc2(r) + disc.vc2(r)) / (analytic.vc2(r) + disc.vc2(r)))
            if np.abs(ratio - 1).max() > 0.05:
                warnings.warn(f"the N-body components give a rotation curve {100 * np.abs(ratio - 1).max():.0f} % "
                              "different (at 1-2 Rd) from the analytic halo and bulge in which the gas disc is built; "
                              "make [nbody] agree with [halo], [bulge] and [model]", RuntimeWarning, stacklevel=2)
    else:
        sph = analytic

    # midplane potential (exact integral of v_c^2) plus the mean difference over the disc's height distribution
    r = np.geomspace(1e-3 * rd, 60 * rd, 900)
    vc2 = sph.vc2(r) + disc.vc2(r)
    lr = np.log(r)
    phi = np.concatenate(([0.0], np.cumsum(0.5 * (vc2[1:] + vc2[:-1]) * np.diff(lr))))
    rc = np.geomspace(r[0], r[-1], 240)
    u = (np.arange(40) + 0.5) / 40
    z = np.concatenate(([0.0], z0 * np.arctanh(u)))                    # equal shares of a sech^2 layer
    full = disc.phi_grid(rc, z) + sph.phi(rc[:, None], z[None, :])
    phi = phi + CubicSpline(np.log(rc), (full[:, 1:] - full[:, :1]).mean(axis=1))(lr)
    spl = CubicSpline(lr, phi)
    lr = np.linspace(lr[0], lr[-1], 200000)       # dense, smooth: near-circular orbits see the curvature
    d1, d2 = spl(lr, 1), spl(lr, 2)
    if not ((d1 > 0).all() and (d2 + 2 * d1 > 0).all()):
        raise RuntimeError("the rotation curve has no circular orbits or no epicycle frequency somewhere")
    rr = np.exp(lr)
    d = StellarDisc(model.mstar, rd, z0, p.toomre_q, p.sigma_scale, lr, spl(lr), np.sqrt(d1) / rr,
                    np.sqrt(d2 + 2 * d1) / rr, rr * np.sqrt(d1))
    rs = 0.5 * rd
    d.sigma0 = float(3.36 * GGDT * d.surface_density(rs) * p.toomre_q / d.at(d.kappa, rs))
    d.vertical = _Vertical(disc, sph, rd, z0)
    if d.vertical.error > 0.02:
        warnings.warn(f"the vertical distribution function reproduces the sech^2 density only to "
                      f"{100 * d.vertical.error:.2g} %", RuntimeWarning, stacklevel=2)
    _iterate(d, niter, npool)

    sr, sz = float(d.sigma_r(rd)), float(d.sigma_z(rd))
    log(f"Stellar disc: M={d.mass:.4g}, Rd={rd:.4g} kpc, z0={z0:.4g} kpc; at Rd v_c={float(d.vc(rd)):.4g}, "
        f"sigma_R={sr:.3g}, sigma_z={sz:.3g} km/s, Q={float(d.toomre(rd)):.3g}; "
        f"rms ln error Sigma {d.error[0]:.3f}, sigma_R {d.error[1]:.3f}")
    if sr < SIGMA_RATIO_MIN * sz:
        warnings.warn(f"stellar disc: sigma_R = {sr:.3g} km/s at Rd is only {sr / sz:.2g} of the sigma_z = {sz:.3g} km/s "
                      f"that its thickness needs, so its radial motions will grow. Raise toomre_q (about "
                      f"{p.toomre_q * 0.5 * sz / sr:.2g} gives sigma_R = sigma_z / 2) or reduce zdisc.",
                      RuntimeWarning, stacklevel=2)
    if max(d.error) > 0.05:
        warnings.warn(f"stellar disc: the sample misses the target profiles (rms ln error Sigma {d.error[0]:.2g}, "
                      f"sigma_R {d.error[1]:.2g}); usually the disc is too hot for this distribution function: lower toomre_q.",
                      RuntimeWarning, stacklevel=2)
    return d


def sample_stars(disc: StellarDisc, n, rng):
    """``n`` equal-mass stars: positions, velocities (float32, N x 3) and the particle mass."""
    pool = disc._pool(int(1.6 * n) + 1000, rng)
    while True:
        w = pool[3]
        need = min(max(flatten.weight_cap(w) / w.mean(), 1.1), flatten.POOLMAX)
        if len(w) >= need * n:
            break
        extra = disc._pool(int(1.1 * need * n) - len(w) + 1000, rng)
        pool = [np.concatenate((a, b)) for a, b in zip(pool, extra)]
    w, limit = pool[3], len(pool[3]) / n
    capped = w
    for _ in range(100):
        if capped.max() <= limit * capped.mean() * (1 + 1e-9):
            break
        capped = np.minimum(capped, limit * capped.mean())
    lost = 1.0 - capped.sum() / w.sum()
    if lost > 2 * flatten.TAIL:
        warnings.warn(f"stellar disc: capping uneven orbit weights removes {100 * lost:.2g} % of the weight",
                      RuntimeWarning, stacklevel=2)
    keep = flatten.select(capped, n, rng)
    R, vr, vphi = (a[keep] for a in pool[:3])
    z = disc.z0 * np.arctanh(np.clip(2 * rng.random(n) - 1, -1 + 1e-12, 1 - 1e-12))
    vz = disc.vertical.sample(R, z, rng)
    az = 2 * PI * rng.random(n)
    c, s = np.cos(az), np.sin(az)
    pos = np.column_stack((R * c, R * s, z))
    vel = np.column_stack((vr * c - vphi * s, vr * s + vphi * c, vz))
    return pos.astype(np.float32), vel.astype(np.float32), disc.mass / n
