"""Haloes defined by the Botbol et al. (2026) distribution functions: the solver, the lowered model and sampling."""
import numpy as np
import pytest
from scipy.special import beta as Beta, hyp2f1

from galaxy_components import botbol, nbody, system
from galaxy_components.constants import GGDT, PI
from galaxy_components.params import Params

ALL = ("botbol1", "botbol2", "botbol3")


def params(form="botbol1", trunc=1.5, n=1000, **kw):
    d = dict(m200=100.0, c200=10.0, ncomp=1, npart_comp=[n, 0, 0, 0, 0], fmass_comp=[1.0, 0, 0, 0, 0],
             form_comp=[form, "", "", "", ""], rscale_comp=[1.0, 0, 0, 0, 0], rtrunc_comp=[trunc, 0, 0, 0, 0],
             istaper=trunc > 0)
    d.update(kw)
    return Params(**d)


# ---------------------------------------------------------------- solver against the paper
def test_density_matches_the_closed_form():
    C, nu, mu, _ = botbol.FORMS["botbol1"]
    for psi in (1e-4, 0.1, 0.5, 0.9, 0.9999999):
        exact = (4 * np.sqrt(2) * PI * C * botbol.Q ** 1.5 * psi ** (nu + 1.5) * Beta(nu + 1, 1.5)
                 * hyp2f1(nu + 1, mu, nu + 2.5, psi))                    # their equation 21
        assert botbol.density("botbol1", psi)[0] == pytest.approx(exact, rel=1e-9)


@pytest.mark.parametrize("form,outer", [("botbol1", 3.22), ("botbol2", 3.14), ("botbol3", 3.34)])
def test_density_slopes_reproduce_table_4(form, outer):
    s = botbol.Solution(form, xmax=100.0)

    def slope(x, h=0.02):
        return -np.log(s(x * np.exp(h))[2] / s(x * np.exp(-h))[2]) / (2 * h)
    assert slope(15.8) == pytest.approx(outer, abs=0.006)               # local slope at R200m
    mu = botbol.FORMS[form][2]
    assert slope(3e-6) == pytest.approx(2 * (mu - 1.5) / (mu - 0.5), abs=2e-3)   # cusp, their equation 22


@pytest.mark.parametrize("form", ALL)
def test_lowered_model_ends_where_asked_with_a_continuous_edge(form):
    inner, outer = botbol.lowered(form, 5.0), botbol.lowered(form, 40.0)
    for s, x in ((inner, 5.0), (outer, 40.0)):
        assert s.x_edge == pytest.approx(x, rel=1e-6) and s.has_edge
        rho = s(np.array([0.9, 0.99, 0.999]) * x)[2]
        assert np.all(np.diff(rho) < 0) and rho[-1] < 1e-2 * rho[0]       # falls to zero at the edge
    assert inner.et > outer.et > 0                                          # a tighter halo is lowered further
    assert botbol.density(form, inner.et, inner.et)[0] == 0.0


def test_unreachable_edge_and_unknown_form_are_errors():
    with pytest.raises(ValueError, match="cannot be reached"):
        botbol.lowered("botbol1", 1e7)
    with pytest.raises(ValueError, match="unknown form"):
        botbol.Solution("botbol9")
    with pytest.raises(NotImplementedError, match="botbol1"):
        nbody.build_nbody(params(form="einasto"), verbose=False)


# ---------------------------------------------------------------- the N-body tables
@pytest.mark.parametrize("form", ALL)
@pytest.mark.parametrize("trunc", [0.0, 1.5, 0.5])
def test_tables_are_self_consistent(form, trunc):
    nb = nbody.build_nbody(params(form, trunc), verbose=False)
    assert np.interp(nb.r200, nb.rtab, nb.menc_tab[0]) == pytest.approx(100.0, rel=1e-4)
    if trunc:
        assert nb.rtab[-1] == pytest.approx(trunc * nb.r200, rel=1e-6)
    rho = np.gradient(nb.menc_tab[0], nb.rtab) / (4 * PI * nb.rtab ** 2)
    for r in (0.5, 5.0, 40.0):                              # density integrated from f equals dM/dr
        psi = np.interp(r, nb.rtab, nb.ptab)
        u = np.linspace(0.0, np.sqrt(psi), 20001)           # E = psi - u^2
        f = np.interp(psi - u * u, nb.etab, nb.ftab[0], left=0.0)
        from_f = 4 * np.sqrt(2) * PI * np.trapezoid(2 * f * u * u, u) * nb.mtot_norm
        assert from_f == pytest.approx(np.interp(r, nb.rtab, rho), rel=3e-3)


@pytest.mark.parametrize("form,trunc", [("botbol1", 1.5), ("botbol2", 0.0), ("botbol3", 0.5)])
def test_sample_is_an_equilibrium(form, trunc):
    p = params(form, trunc, n=200_000)
    nb = nbody.build_nbody(p, verbose=False)
    c = nbody.sample_nbody(p, nb, np.random.default_rng(3), verbose=False)[0]
    pos, vel = c["pos"].astype(float), c["vel"].astype(float)
    r = np.linalg.norm(pos, axis=1)
    assert r.max() <= nb.rtab[-1] * (1 + 1e-6)
    for x in (20.0, 0.4 * nb.r200, nb.r200):
        if x < nb.rtab[-1] * 1.001:
            assert c["mpart"] * (r < x).sum() == pytest.approx(np.interp(x, nb.rtab, nb.menc_tab[0]), rel=0.02)
    # isotropic Jeans equation: rho sigma_r^2 = int_r^edge rho G M / r'^2
    rho = np.gradient(nb.menc_tab[0], nb.rtab) / (4 * PI * nb.rtab ** 2)
    g = rho * GGDT * nb.mtab / nb.rtab ** 2
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(nb.rtab))))
    s2 = (cum[-1] - cum)[:-3] / rho[:-3]
    vr = (pos * vel).sum(1) / r
    vt2 = (vel ** 2).sum(1) - vr ** 2
    for lo, hi in ((4.0, 10.0), (10.0, 25.0), (25.0, 60.0)):
        sel = (r > lo) & (r < hi)
        assert np.mean(vr[sel] ** 2) == pytest.approx(np.mean(np.interp(r[sel], nb.rtab[:-3], s2)), rel=0.05)
        assert 1 - 0.5 * np.mean(vt2[sel]) / np.mean(vr[sel] ** 2) == pytest.approx(0.0, abs=0.05)   # isotropic


@pytest.mark.parametrize("kw,fragment", [
    (dict(ncomp=2, npart_comp=[10, 10, 0, 0, 0], fmass_comp=[1.0, 0.1, 0, 0, 0], form_comp=["botbol1", "nfw", "", "", ""],
          rscale_comp=[1.0, 1.0, 0, 0, 0], rtrunc_comp=[1.5, 1.5, 0, 0, 0]), "ncomp must be 1"),
    (dict(beta_comp=[0.2, 0, 0, 0, 0]), "anisotropy"),
    (dict(raniso_comp=[2.0, 0, 0, 0, 0]), "anisotropy"),
    (dict(halo_feels_disc=True), "disc potential"),
    (dict(mbh=0.01), "black hole"),
    (dict(rscale_comp=[0.0, 0, 0, 0, 0]), "rscale_comp > 0"),
])
def test_combinations_that_break_self_consistency_are_refused(kw, fragment):
    with pytest.raises(ValueError, match=fragment):
        nbody.build_nbody(params(**kw), verbose=False)


def test_energy_grid_argument_is_refused():
    with pytest.raises(ValueError, match="egrid"):
        nbody.build_nbody(params(), verbose=False, egrid="log")


def test_gas_halo_ends_at_the_edge_of_the_lowered_halo():
    p = params(n=2000, nhalo=3000, fbaryon=0.16, form="nfw", halo_type="nfw")
    _, pg = system.build_halo(p)
    assert pg.rtrunc == 1.5
    s = system.build_system(p)
    assert np.linalg.norm(s.species[0]["pos"], axis=1).max() <= 1.5 * s.meta["r200"] * 1.001
    assert s.counts()[1] > 1900
