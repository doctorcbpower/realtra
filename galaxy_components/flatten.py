"""Flatten the spherical N-body components in the potential of the disc (``halo_flatten``).

``halo_feels_disc`` inverts each component's isotropic f0(E) in the spherical potential that includes the disc's
monopole.  The real disc adds a non-spherical part dPhi(x).  To first order in dPhi, and if it is switched on
slowly so that the actions of the orbits are conserved, the distribution function becomes

    f(x, v) = f0( E + lambda <dPhi> ),     E = Psi0(r) - v^2/2 - dPhi(x),

with lambda = 1 and <dPhi> the average of dPhi along the orbit of energy E and angular momentum L in the spherical
potential, over the radial period and the angle in the orbital plane:

    <dPhi> = sum_l <Phi_l(r)>_radial(E, L)  P_l(0)  P_l(L_z / L).

lambda = 0 is f0(E) in the full potential, which is also a steady state: the disc alone does not fix the shape of the
halo, so ``halo_flatten_lambda`` is the user's choice.  In two test models integrated in a rigid disc the shape that
a relaxation settles to lay near lambda = 1 to 2.

Particles drawn from f0 carry the weight w = f / f0.  The components' own response (the l = 2, 4, 6 potential of
m (w - 1)) is added to dPhi and the weights are recomputed a few times.  Equal-mass particles are then obtained by
drawing a larger pool and keeping exactly the requested number with probability proportional to w, which leaves each
component's mass unchanged.

f / f0 has a long tail where first order fails: a particle drawn with E0 close to zero, where f0 vanishes, or almost
at rest in a cusp, where f diverges, can have a very large ratio.  Such particles carry a negligible share of the mass
but a single one could dominate the sums, so the weights are bounded (``WMAX``) and, only where the pool would
otherwise have to be large, capped further; the pool is sized so that this removes about ``TAIL`` of the weight at most.
A warning says if more has to go, or if more than ``TAIL`` of the draws reach ``WMAX``.

The potential is axisymmetric: no bar or spirals.  Isotropic components only.
"""
import warnings

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.special import eval_legendre

from .constants import GGDT
from .model import build_model, full_disc

LDISC = (2, 4, 6, 8, 10, 12)      # multipoles of the disc potential kept in the orbit average
LSELF = (2, 4, 6)                 # multipoles of the components' response
NITER = 5                         # self-consistency iterations
NRESPONSE = 1_000_000             # particles used to find the response (it is smooth)
POOL0 = 1.5                       # first pool size, in units of the requested particle number
POOLMAX = 8.0                     # largest pool, in the same units
WMAX = 5.0                        # hard bound on f / f0 (typical weights lie between 0.5 and 2)
RFAR = 50.0                       # beyond this many Rd the disc is spherical enough: w = 1
TAIL = 1e-4                       # share of a component's weight that capping the largest ones may remove
CHUNK = 500_000


class SelfPotential:
    """Axisymmetric multipoles l = 2, 4, 6 of a set of (signed) particle masses, on a log grid in radius."""

    def __init__(self, r0, r1, n=120):
        self.lr = np.linspace(np.log(r0), np.log(r1), n)
        self.r0 = r0
        self.inner = {l: np.zeros(n + 1) for l in LSELF}
        self.outer = {l: np.zeros(n + 1) for l in LSELF}

    def add(self, pos, mass):
        n = self.lr.size
        r = np.maximum(np.linalg.norm(pos, axis=1), 1e-10)
        mu = pos[:, 2] / r
        j = np.clip(np.ceil((np.log(r) - self.lr[0]) / (self.lr[1] - self.lr[0])).astype(int), 0, n)   # r <= rk[j]
        for l in LSELF:
            mp = mass * eval_legendre(l, mu)
            self.inner[l] += np.bincount(j, weights=mp * r ** l, minlength=n + 1)
            self.outer[l] += np.bincount(j, weights=mp * r ** -(l + 1.0), minlength=n + 1)

    def phi_l(self, l):
        """Phi_l on the radial grid ``lr`` [(km/s)^2]."""
        rk = np.exp(self.lr)
        a = np.cumsum(self.inner[l])[:-1]
        cb = np.cumsum(self.outer[l])
        b = cb[-1] - cb[:-1]
        return -GGDT * (a / rk ** (l + 1) + b * rk ** l)


class Flattening:
    """Weights f / f0 of particles drawn from the spherical model ``nb`` in the full potential of ``disc``."""

    def __init__(self, nb, disc, lam=1.0, ngrid=260):
        self.nb, self.lam, self.rd = nb, float(lam), disc.rd
        self.vs2 = nb.vscale ** 2
        rd = disc.rd
        # disc potential on a sinh grid in (R, |z|), then its multipoles
        self.s, self.rmax = 0.07 * rd, 135.0 * rd
        u = np.linspace(0.0, np.arcsinh(self.rmax / self.s), ngrid)
        g = self.s * np.sinh(u)
        self.spline = RectBivariateSpline(u, u, disc.phi_grid(g, g))
        self.lr = np.linspace(np.log(1e-3 * rd), np.log(0.98 * self.rmax), 220)
        r = np.exp(self.lr)[:, None]
        x, wt = np.polynomial.legendre.leggauss(240)
        mu, wt = 0.5 * (x + 1), 0.5 * wt
        phi = self.disc_phi(r * np.sqrt(1 - mu ** 2), r * mu)
        self.disc_l = {l: (2 * l + 1) * (phi * eval_legendre(l, mu)) @ wt for l in (0,) + LDISC}
        self._orbit_grid()

    def disc_phi(self, R, z):
        return self.spline.ev(np.arcsinh(R / self.s), np.arcsinh(np.abs(z) / self.s))

    def psi(self, r):
        """Spherical relative potential (in units of vscale^2), interpolated as the sampler does."""
        return np.interp(r, self.nb.rtab, self.nb.ptab)

    def _orbit_grid(self, dlrc=0.085, nx=26, nquad=96):
        """For orbits labelled by the radius rc of the circular orbit of the same energy and x = L / Lc: the radii at
        ``nquad`` points between pericentre and apocentre and the fraction of the radial period spent at each."""
        lt, p = np.log(self.nb.rtab), self.nb.ptab
        # out to the far end of the model table: weakly bound orbits there must not inherit the inner orbits' average
        lo, hi = np.log(2e-3 * self.rd), np.log(0.3 * self.nb.rtab[-1])
        rc = np.exp(np.linspace(lo, hi, int(np.ceil((hi - lo) / dlrc)) + 1))
        vc2 = -np.interp(np.log(rc), lt, np.gradient(p, lt))
        self.lrc = np.log(rc)
        self.ec = np.minimum.accumulate(self.psi(rc) - 0.5 * vc2)
        self.lc = rc * np.sqrt(vc2)
        self.x = np.linspace(0.0, 1.0, nx)
        energy = np.repeat(self.ec[:, None], nx, 1)
        ang = self.lc[:, None] * np.clip(self.x, 2e-3, 0.995)[None, :]

        def vr2(r):
            return 2 * (self.psi(r) - energy) - (ang / r) ** 2

        def turning_point(lo, hi):
            lo, hi = np.log(lo), np.log(hi)
            sign = np.sign(vr2(np.exp(lo)))
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                same = np.sign(vr2(np.exp(mid))) == sign
                lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
            return np.exp(0.5 * (lo + hi))

        start = np.repeat(rc[:, None], nx, 1)
        peri = turning_point(np.full_like(energy, 1e-2 * self.nb.rtab[0]), start)
        apo = turning_point(start, np.full_like(energy, 0.9 * self.nb.rtab[-1]))
        eta = (np.arange(nquad) + 0.5) * np.pi / nquad       # r = mean - half cos(eta) removes the turning points
        half = 0.5 * (apo - peri)[:, :, None]
        self.ro = 0.5 * (apo + peri)[:, :, None] - half * np.cos(eta)
        v2 = 2 * (self.psi(self.ro) - energy[:, :, None]) - (ang[:, :, None] / self.ro) ** 2
        tw = half * np.sin(eta) / np.sqrt(np.maximum(v2, 1e-12 * np.abs(energy[:, :, None])))
        self.tw = tw / tw.sum(-1, keepdims=True)
        self.ro[:, -1, :] = rc[:, None]                       # circular orbits

    def orbit_averages(self, response=None):
        """<Phi_l> over the radial period, tabulated on (rc, x), for disc plus response."""
        lro = np.log(self.ro)
        out = {}
        for l in LDISC:
            phil = self.disc_l[l]
            if response is not None and l in LSELF:
                phil = phil + np.interp(self.lr, response.lr, response.phi_l(l))
            out[l] = np.sum(np.interp(lro, self.lr, phil, right=0.0) * self.tw, -1)
        return out

    def weights(self, comp, pos, vel, response=None):
        """w = f / f0, at most ``WMAX``, for particles of component ``comp``; ``vel`` is in units of vscale."""
        tables = self.orbit_averages(response)
        resp = None if response is None else {l: response.phi_l(l) for l in LSELF}
        out = np.empty(len(pos))
        for lo in range(0, len(pos), CHUNK):
            s = slice(lo, lo + CHUNK)
            out[s] = self._weights(comp, pos[s], vel[s], tables, response, resp)
        return out

    def _weights(self, comp, pos, vel, tables, response, resp):
        nb = self.nb
        r = np.maximum(np.linalg.norm(pos, axis=1), 1e-10)
        mu = pos[:, 2] / r
        e0 = self.psi(r) - 0.5 * np.sum(vel ** 2, axis=1)
        dphi = np.zeros_like(r)
        near = r < 0.98 * self.rmax
        dphi[near] = (self.disc_phi(np.hypot(pos[near, 0], pos[near, 1]), pos[near, 2])
                      - np.interp(np.log(r[near]), self.lr, self.disc_l[0]))
        if response is not None:
            lr = np.log(r)
            inner = np.minimum(r / response.r0, 1.0)
            for l in LSELF:
                dphi += np.interp(lr, response.lr, resp[l]) * eval_legendre(l, mu) * inner
        energy = e0 - dphi / self.vs2
        # orbit average at (energy, L, Lz), bilinear in the (rc, x) table
        lvec = np.cross(pos, vel)
        ang = np.linalg.norm(lvec, axis=1)
        cosi = lvec[:, 2] / np.maximum(ang, 1e-30)
        lrc = np.interp(energy, self.ec[::-1], self.lrc[::-1])
        x = np.clip(ang / np.interp(lrc, self.lrc, self.lc), 0.0, 1.0)
        fi = np.clip((lrc - self.lrc[0]) / (self.lrc[1] - self.lrc[0]), 0, len(self.lrc) - 1 - 1e-9)
        fj = np.clip(x * (len(self.x) - 1), 0, len(self.x) - 1 - 1e-9)
        i, j = fi.astype(int), fj.astype(int)
        a, b = fi - i, fj - j
        mean = 0.0
        for l in LDISC:
            t = tables[l]
            v = ((1 - a) * (1 - b) * t[i, j] + a * (1 - b) * t[i + 1, j]
                 + (1 - a) * b * t[i, j + 1] + a * b * t[i + 1, j + 1])
            mean = mean + v * eval_legendre(l, 0.0) * eval_legendre(l, cosi)
        mean = np.where(energy > self.ec[-1], mean, 0.0)      # bigger orbits than tabulated: far outside the disc
        f0 = np.interp(e0, nb.etab, nb.ftab[comp], left=0.0)
        f1 = np.interp(energy + self.lam * mean / self.vs2, nb.etab, nb.ftab[comp], left=0.0)
        w = np.where(f0 > 0, np.minimum(f1, WMAX * f0) / np.where(f0 > 0, f0, 1.0), 1.0)
        # far out, the non-spherical potential is negligible, while f0 can be so small that the ratio is only noise
        return np.where(r > RFAR * self.rd, 1.0, w)

    def solve(self, samples, niter=NITER):
        """The response potential of ``samples`` = [(comp, pos, vel, mass per particle), ...], iterated."""
        response = None
        for _ in range(niter):
            new = SelfPotential(1e-2 * self.rd, self.nb.rtab[-1])
            for comp, pos, vel, mpart in samples:
                new.add(pos, mpart * (self.weights(comp, pos, vel, response) - 1.0))
            response = new
        return response


def weight_cap(w, tail=TAIL):
    """The smallest cap c for which the weight above it, sum(max(w - c, 0)), is at most ``tail`` of sum(w)."""
    s = np.sort(w)
    above = np.cumsum(s[::-1])[::-1]                       # above[k] = sum of s[k:]
    excess = above - s * np.arange(len(s), 0, -1)          # weight above c = s[k]; falls to 0 at the largest
    k = int(np.argmax(excess <= tail * above[0]))
    if k == 0:
        return float(s[0])
    # between s[k-1] and s[k] the excess is linear in c
    return float((above[k] - tail * above[0]) / (len(s) - k))


def select(w, n, rng):
    """Indices of exactly ``n`` of the ``len(w)`` draws, each kept with probability n w / sum(w) (systematic
    sampling; no draw is repeated provided every probability is at most 1)."""
    c = np.cumsum(w)
    u = (rng.random() + np.arange(n)) * (c[-1] / n)
    return np.minimum(np.searchsorted(c, u, side="right"), len(w) - 1)


def sample(p, nb, counts, draw, rng, log=print):
    """Equal-mass particles of the flattened components.

    ``draw(i, n, rng)`` returns ``(pos, vel)`` of n particles of component i from its spherical f0, with ``vel`` in
    units of vscale.  Returns [(pos, vel), ...] with ``counts[i]`` particles for component i.
    """
    model = build_model(p, verbose=False)
    flat = Flattening(nb, full_disc(model, p.zdisc), p.halo_flatten_lambda)

    def pool(i, n):
        parts = [draw(i, min(CHUNK, n - lo), rng) for lo in range(0, n, CHUNK)]
        return [np.concatenate([q[k] for q in parts]) for k in (0, 1)]

    pools = [pool(i, int(np.ceil(POOL0 * n))) for i, n in enumerate(counts)]
    frac = min(1.0, NRESPONSE / sum(len(q[0]) for q in pools))
    samples = []
    for i, (pos, vel) in enumerate(pools):
        m = int(np.ceil(frac * len(pos)))
        mpart = nb.mass_comp[i] / p.npart_comp[i] * counts[i] / m     # the subset carries the component's mass
        samples.append((i, pos[:m], vel[:m], mpart))
    response = flat.solve(samples)

    out = []
    for i, n in enumerate(counts):
        pos, vel = pools[i]
        w = flat.weights(i, pos, vel, response)
        # the pool must be large enough that no draw is needed more than once: n * cap <= sum(w)
        while True:
            need = weight_cap(w) / w.mean()
            if len(w) >= min(need, POOLMAX) * n:
                break
            extra = pool(i, int(np.ceil(1.05 * min(need, POOLMAX) * n)) - len(w))
            w = np.concatenate((w, flat.weights(i, *extra, response)))
            pos, vel = np.concatenate((pos, extra[0])), np.concatenate((vel, extra[1]))
        if np.mean(w >= WMAX) > TAIL:
            warnings.warn(f"component {i + 1}: {100 * np.mean(w >= WMAX):.2g} % of the flattening weights reach the bound "
                          f"of {WMAX:g}, so the disc is too strong a perturbation for the reweighting there "
                          "(a massive disc, a large halo_flatten_lambda, or a sharply truncated halo).",
                          RuntimeWarning, stacklevel=3)
        limit = len(w) / n
        capped = w
        for _ in range(100):                                  # capping lowers the mean: repeat until consistent
            if capped.max() <= limit * capped.mean() * (1 + 1e-9):
                break
            capped = np.minimum(capped, limit * capped.mean())
        lost = 1.0 - capped.sum() / w.sum()
        if lost > 2 * TAIL:
            warnings.warn(f"component {i + 1}: the flattening weights are too uneven for a pool of {POOLMAX:g} times "
                          f"the particle number; capping them removes {100 * lost:.2g} % of the weight, so the density "
                          "is wrong where f falls steeply (e.g. at the edge of a truncated halo, or for a very "
                          "massive disc).", RuntimeWarning, stacklevel=3)
        w = capped
        keep = select(w, n, rng)
        log(f"component {i + 1}: flattened (lambda = {flat.lam:g}); weights {w.min():.3g}-{w.max():.3g}, "
            f"kept {n} of {len(w)} draws")
        out.append((pos[keep], vel[keep]))
    return out
