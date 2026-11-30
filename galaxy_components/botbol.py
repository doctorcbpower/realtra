"""Isotropic dark-matter haloes defined by the analytic distribution functions of Botbol, Belokurov, Evans &
Zeng (2026, "A Simple Analytic Distribution Function for Cosmological Dark Matter Haloes from Symbolic
Regression", arXiv:2611.35205), fitted to 30 Milky Way-mass dark-matter-only Auriga haloes:

    f = C / (G^1.5 rs^3 rho_s^0.5) w(e),     e = E / Psi(0)  (relative binding energy)
    w = [e / (1 - e)]^nu                     form 1  (mu = nu)
    w = e^nu / (1 - e)^mu                    form 2
    w = [e / (1 - e)]^nu exp(-e0 / e)        form 3

The density follows from the distribution function, rho(Psi) = 4 sqrt(2) pi int f sqrt(Psi - E) dE, and the potential
obeys Poisson's equation, which in x = r / rs, rho / rho_s and psi = Psi / Psi(0) reads (Psi(0) = q G rho_s rs^2)

    psi'' + 2 psi' / x = -(4 pi / q) rho(psi),     psi -> 1 - c x^(2 / (mu - 1/2))  at the cusp (their appendix B).

q = 11.95 is the value the paper adopts.  No Eddington inversion, energy grid or taper is involved: f is analytic,
positive and increasing in binding energy.

**Finite haloes** (not in the paper).  The distribution function is lowered as in King models,
f_t = f(e) - f(e_t) for e > e_t and 0 otherwise, and the density and potential are solved again, so the model is an
exact equilibrium with an edge where psi = e_t; the density falls continuously to zero there as (psi - e_t)^(5/2).
``e_t`` is found from the requested edge radius.

Scope: calibrated on isolated Milky Way-mass haloes (not satellites or stripped subhaloes), isotropic (the simulated
haloes have beta ~ 0.2), and self-consistent only on its own -- no disc, black hole or second component.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import gamma as Gamma

Q = 11.95
# Table 3 of the paper: (C, nu, mu, e0)
FORMS = {"botbol1": (1.910e-3, 2.347, 2.347, 0.0),
         "botbol2": (2.47e-3, 2.499, 2.226, 0.0),
         "botbol3": (2.193e-3, 2.276, 2.276, 0.0357)}
X_START = 1e-7          # x = r / rs where the integration starts on the cusp solution
_GL_T, _GL_W = np.polynomial.legendre.leggauss(240)
_GL_T, _GL_W = 0.5 * (_GL_T + 1.0), 0.5 * _GL_W


def shape(form, e):
    """w(e) of ``form`` (the distribution function without its normalisation); zero for e <= 0."""
    _, nu, mu, e0 = FORMS[form]
    e = np.asarray(e, dtype=float)
    ok = (e > 0) & (e < 1)
    x = np.where(ok, e, 0.5)
    w = x ** nu * (1 - x) ** (-mu) * (np.exp(-e0 / x) if e0 else 1.0)
    return np.where(ok, w, 0.0)


def density(form, psi, et=0.0):
    """rho / rho_s as a function of psi for the distribution function lowered at ``et`` (0 = as published).

    Quadrature in ln(1 - e), which resolves the (1 - e)^-mu rise towards the centre, with
    ln(1 - e) = a + (b - a) t^2 to remove the square-root end point at e = psi."""
    C = FORMS[form][0]
    psi = np.atleast_1d(np.asarray(psi, dtype=float))
    out = np.zeros(psi.shape)
    ok = psi > et
    p = psi[ok]
    if p.size:
        a = np.log1p(-p)[:, None]
        b = np.log1p(-et)
        lw = a + (b - a) * _GL_T[None, :] ** 2
        w = np.exp(lw)
        e = -np.expm1(lw)
        # sqrt(psi - e) = sqrt(w - (1 - psi)) without cancellation
        root = np.sqrt(np.maximum(np.exp(a) * np.expm1(lw - a), 0.0))
        f = shape(form, e) - shape(form, et)
        jac = 2.0 * (b - a) * _GL_T[None, :] * w          # |de| = w dln(w)
        out[ok] = 4 * np.sqrt(2) * np.pi * C * Q ** 1.5 * np.sum(_GL_W[None, :] * f * root * jac, axis=1)
    return out


class Solution:
    """The dimensionless model: psi(x), enclosed mass and density, for one form and lowering energy."""

    def __init__(self, form, et=0.0, xmax=1e6):
        if form not in FORMS:
            raise ValueError(f"unknown form {form!r}; choose from {', '.join(FORMS)}")
        C, _, mu, e0 = FORMS[form]
        self.form, self.et = form, float(et)
        # ln rho against z = ln[(psi - et) / (1 - psi)]: linear at both ends (edge and cusp)
        lo = np.log(1e-7)
        if e0 and et == 0.0:                    # exp(-e0 / e) underflows near e = 0
            lo = np.log(2e-4)
        z = np.linspace(lo, np.log(1e9), 1200)
        s = 1.0 / (1.0 + np.exp(-z))
        psi = self.et + (1.0 - self.et) * s
        lr = np.log(density(form, psi, self.et) + 1e-300)
        self._spline, self._z0, self._slope0 = CubicSpline(z, lr), z[0], (lr[1] - lr[0]) / (z[1] - z[0])
        # cusp solution: rho -> A (1 - psi)^(3/2 - mu)
        s_cusp = 2.0 / (mu - 0.5)
        A = 4 * np.sqrt(2) * np.pi * C * Q ** 1.5 * Gamma(1.5) * Gamma(mu - 1.5) / Gamma(mu) * np.exp(-e0)
        c = (4 * np.pi * A / (Q * s_cusp * (s_cusp + 1))) ** (1.0 / (mu - 0.5))
        y0 = [1.0 - c * X_START ** s_cusp, -c * s_cusp * X_START ** s_cusp]

        def rhs(t, y):
            x = np.exp(t)
            return [y[1], -y[1] - x * x * (4 * np.pi / Q) * self.rho(y[0])]

        def edge(t, y):
            return y[0] - self.et - 1e-9 * (1.0 - self.et)
        edge.terminal = True
        sol = solve_ivp(rhs, (np.log(X_START), np.log(xmax)), y0, events=edge, rtol=1e-9, atol=1e-13,
                        dense_output=True)
        if sol.status < 0:
            raise RuntimeError(f"{form}: the Poisson solution failed ({sol.message})")
        self._sol = sol.sol
        self.x_edge = float(np.exp(sol.t[-1]))
        self.has_edge = sol.status == 1

    def rho(self, psi):
        """rho / rho_s at potential psi (spline of ``density``)."""
        if np.ndim(psi) == 0:
            if psi <= self.et:
                return 0.0
            z = np.log((psi - self.et) / max(1.0 - psi, 1e-12))
            return float(np.exp(self._spline(z) if z >= self._z0 else
                                self._spline(self._z0) + self._slope0 * (z - self._z0)))
        return np.array([self.rho(v) for v in np.asarray(psi).ravel()]).reshape(np.shape(psi))

    def __call__(self, x):
        """(psi, m, rho) at x = r / rs <= x_edge;  m = M(<r) / (rho_s rs^3)."""
        x = np.asarray(x, dtype=float)
        if np.any(x < X_START) or np.any(x > self.x_edge * (1 + 1e-9)):
            raise ValueError("radius outside the solved range")
        psi, dpsi = self._sol(np.log(np.minimum(x, self.x_edge)))
        return psi, -Q * x * dpsi, self.rho(psi)


def lowered(form, x_edge):
    """The solution whose edge is at ``x_edge`` (r_edge / rs)."""
    def gap(logit_et):
        s = Solution(form, 1.0 / (1.0 + np.exp(-logit_et)), xmax=50 * x_edge)
        return np.log(s.x_edge / x_edge)
    lo, hi = np.log(1e-6), np.log(1e3)            # e_t from 1e-6 to 0.999
    glo, ghi = gap(lo), gap(hi)
    if glo < 0 or ghi > 0:
        rng = [x_edge * np.exp(g) for g in (ghi, glo)]
        raise ValueError(f"{form}: an edge at r / rs = {x_edge:g} cannot be reached (possible: {rng[0]:.3g} to {rng[1]:.3g})")
    le = brentq(gap, lo, hi, xtol=1e-10, rtol=1e-12)
    return Solution(form, 1.0 / (1.0 + np.exp(-le)), xmax=50 * x_edge)
