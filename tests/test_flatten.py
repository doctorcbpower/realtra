"""The disc's thickness under ``halo_feels_disc`` and the flattening of the N-body components (``halo_flatten``)."""
import numpy as np
import pytest

from galaxy_components import flatten, nbody
from galaxy_components.model import build_model, full_disc
from galaxy_components.params import read_params, to_toml
from galaxy_components.potentials import DiscSum, ExponentialDisc
from galaxy_components.presets import example_params
from galaxy_components.system import build_halo

N = 60000
BASE = dict(form="nfw", halo_type="nfw", mdisc=0.1, mstar=0.8, fdisc=0.15, zdisc=0.2, npart_comp=[N, 0, 0, 0, 0],
            fmass_comp=[1.0, 0, 0, 0, 0], rscale_comp=[1.0, 0, 0, 0, 0], ncomp=1, form_comp=["nfw", "", "", "", ""],
            istaper=True, rtrunc_comp=[1.5, 0, 0, 0, 0], halo_feels_disc=True)


def params(**kw):
    return example_params(**dict(BASE, **kw))


def sample(p, seed=5):
    nb = nbody.build_nbody(p, verbose=False)
    return nb, nbody.sample_nbody(p, nb, np.random.default_rng(seed), verbose=False)


def mean_mu2(pos, a, b):
    r = np.linalg.norm(pos, axis=1)
    s = (r >= a) & (r < b)
    return np.mean((pos[s, 2] / r[s]) ** 2), int(s.sum())


# ---------------------------------------------------------------- the disc the halo feels
def test_the_halo_feels_thick_stars_and_thin_gas():
    p = params()
    m = build_model(p, verbose=False)
    d = full_disc(m, p.zdisc)
    assert isinstance(d, DiscSum)
    stars, gas = d.parts
    assert (stars.mass, stars.z0) == pytest.approx((m.mstar, 0.2 * m.rdisc))
    assert (gas.mass, gas.z0) == pytest.approx((m.mdisc - m.mstar, 0.0))
    assert d.mass == pytest.approx(m.mdisc) and d.rd == m.rdisc
    r = m.rdisc * np.array([0.3, 1.0, 3.0])
    assert d.menc_sphere(r) == pytest.approx(stars.menc_sphere(r) + gas.menc_sphere(r))
    assert d.phi(r[1], 0.5)[0, 0] == pytest.approx(stars.phi(r[1], 0.5)[0, 0] + gas.phi(r[1], 0.5)[0, 0])
    thin = ExponentialDisc(m.mdisc, m.rdisc)
    assert d.menc_sphere(r[0]) < 0.9 * thin.menc_sphere(r[0])        # thickness takes mass out of small spheres


def test_full_disc_limits():
    p = params(zdisc=0.0)
    m = build_model(p, verbose=False)
    d = full_disc(m, 0.0)
    assert isinstance(d, ExponentialDisc) and d.z0 == 0.0 and d.mass == m.mdisc      # as before zdisc entered
    allstars = full_disc(build_model(params(mstar=1.0), verbose=False), 0.2)
    assert isinstance(allstars, ExponentialDisc) and allstars.z0 > 0
    allgas = full_disc(build_model(params(mstar=0.0), verbose=False), 0.2)
    assert isinstance(allgas, ExponentialDisc) and allgas.z0 == 0.0


def test_the_thickness_enters_the_nbody_and_gas_potentials():
    p = params()
    m = build_model(p, verbose=False)
    nb = nbody.build_nbody(p, verbose=False)
    iso = nbody.build_nbody(params(halo_feels_disc=False), verbose=False)
    r = nb.rtab[(nb.rtab > 0.1) & (nb.rtab < 100)]
    got = np.interp(r, nb.rtab, nb.mtab) - np.interp(r, iso.rtab, iso.mtab)
    assert got == pytest.approx(full_disc(m, p.zdisc).menc_sphere(r), rel=1e-3, abs=1e-8)
    assert isinstance(build_halo(p)[0].disc, DiscSum)


# ---------------------------------------------------------------- parameters
def test_flatten_is_off_by_default_and_read_from_the_model_table(tmp_path):
    f = tmp_path / "p.toml"
    f.write_text("[disc]\nmdisc = 0.04\n")
    assert read_params(f).halo_flatten is False and read_params(f).halo_flatten_lambda == 1.0
    f.write_text("[model]\nhalo_feels_disc = true\nhalo_flatten = true\nhalo_flatten_lambda = 2\n")
    p = read_params(f)
    assert p.halo_flatten is True and p.halo_flatten_lambda == 2.0
    f.write_text(to_toml(p))
    assert read_params(f) == p


@pytest.mark.parametrize("kw,fragment", [
    (dict(halo_feels_disc=False), "needs halo_feels_disc"),
    (dict(mdisc=0.0), "needs a disc"),
    (dict(beta_comp=[0.2, 0, 0, 0, 0]), "isotropic"),
    (dict(raniso_comp=[1.0, 0, 0, 0, 0]), "isotropic"),
    (dict(halo_flatten_lambda=-0.5), "must be >= 0"),
    (dict(form_comp=["botbol1", "", "", "", ""], halo_feels_disc=True), "disc potential"),
])
def test_flatten_refuses_what_it_cannot_do(kw, fragment):
    with pytest.raises(ValueError, match=fragment):
        nbody.build_nbody(params(halo_flatten=True, **kw), verbose=False)


# ---------------------------------------------------------------- selection
def test_selection_is_exact_in_number_unrepeated_and_proportional_to_weight():
    rng = np.random.default_rng(1)
    w = rng.uniform(0.2, 1.8, 3000)
    n = 1500
    count = np.zeros(w.size)
    for _ in range(2000):
        k = flatten.select(w, n, rng)
        assert k.size == n and np.unique(k).size == n
        count[k] += 1
    assert count / 2000 == pytest.approx(n * w / w.sum(), abs=0.05)


def test_weight_cap_removes_the_requested_share():
    w = np.random.default_rng(2).lognormal(0.0, 0.5, 100000)
    c = flatten.weight_cap(w, 1e-3)
    assert np.maximum(w - c, 0).sum() == pytest.approx(1e-3 * w.sum(), rel=1e-6)
    assert flatten.weight_cap(np.ones(100)) == 1.0


# ---------------------------------------------------------------- the flattened halo
@pytest.fixture(scope="module")
def runs():
    return {name: sample(params(**kw)) for name, kw in (
        ("sphere", {}), ("l0", dict(halo_flatten=True, halo_flatten_lambda=0.0)), ("l1", dict(halo_flatten=True)))}


def test_flattening_keeps_particle_numbers_masses_and_the_radial_profile(runs):
    a = runs["sphere"][1][0]
    for name in ("l0", "l1"):
        b = runs[name][1][0]
        assert len(b["pos"]) == len(a["pos"]) and b["mpart"] == a["mpart"]
        assert b["pos"].dtype == np.float32 and np.isfinite(b["vel"]).all()
        assert len(np.unique(b["pos"], axis=0)) == len(b["pos"])                     # no draw used twice
        ra, rb = (np.linalg.norm(x["pos"], axis=1) for x in (a, b))
        for q in (0.05, 0.2, 0.5, 0.9):
            assert np.mean(rb < np.quantile(ra, q)) == pytest.approx(q, rel=0.06 if q < 0.1 else 0.02)


def test_flattened_halo_is_oblate_and_does_not_rotate(runs):
    rd = build_model(params(), verbose=False).rdisc
    sph = mean_mu2(runs["sphere"][1][0]["pos"].astype(float), 0.5 * rd, 3 * rd)
    assert sph[1] > 2000 and sph[0] == pytest.approx(1 / 3, abs=0.016)
    for name in ("l0", "l1"):
        c = runs[name][1][0]
        pos, vel = c["pos"].astype(float), c["vel"].astype(float)
        got = mean_mu2(pos, 0.5 * rd, 3 * rd)[0]
        assert got < sph[0] - 0.02, name
        R = np.hypot(pos[:, 0], pos[:, 1])
        vphi = (pos[:, 0] * vel[:, 1] - pos[:, 1] * vel[:, 0]) / R
        assert abs(vphi.mean()) < 4 * vphi.std() / np.sqrt(vphi.size)


def test_lambda_zero_density_follows_the_full_potential(runs):
    """f0(E) in the full potential has density rho0(Psi) with Psi the *full* potential: an independent check of the
    weights and the selection against quadrature."""
    p = params(halo_flatten=True, halo_flatten_lambda=0.0)
    nb, comps = runs["l0"]
    disc = full_disc(build_model(p, verbose=False), p.zdisc)
    flat = flatten.Flattening(nb, disc, 0.0)
    pos = comps[0]["pos"].astype(float)
    own = flatten.SelfPotential(1e-2 * disc.rd, nb.rtab[-1])        # the halo's change of shape, from the sample
    own.add(pos, comps[0]["mpart"])
    mh = nb.menc_tab[0]
    rho0 = np.maximum(np.gradient(mh, np.log(nb.rtab)) / (4 * np.pi * nb.rtab ** 3), 1e-300)
    mu = np.linspace(0.0, 1.0, 201)[None, :]
    for a, b in ((0.5, 1.5), (1.5, 3.0)):
        r = np.geomspace(a * disc.rd, b * disc.rd, 40)[:, None]
        R, z = r * np.sqrt(1 - mu ** 2), r * mu
        dphi = flat.disc_phi(R, z) - np.interp(np.log(r), flat.lr, flat.disc_l[0])
        for l in flatten.LSELF:
            dphi = dphi + np.interp(np.log(r), own.lr, own.phi_l(l)) * np.polynomial.legendre.Legendre.basis(l)(mu)
        psi = flat.psi(r) - dphi / flat.vs2
        rho = np.exp(np.interp(np.log(np.interp(psi, nb.ptab[::-1], nb.rtab[::-1])), np.log(nb.rtab), np.log(rho0)))
        w = r ** 3 * rho                                                          # per ln r and per mu
        want = np.trapezoid(np.trapezoid(w * mu ** 2, mu[0], axis=1), np.log(r[:, 0])) / \
            np.trapezoid(np.trapezoid(w, mu[0], axis=1), np.log(r[:, 0]))
        got, n = mean_mu2(pos, a * disc.rd, b * disc.rd)
        assert want < 0.31                                                        # a real signal
        assert got == pytest.approx(want, abs=3.5 * 0.3 / np.sqrt(n))


def test_flattening_is_reproducible_and_warns_when_the_disc_is_too_strong():
    p = params(halo_flatten=True, npart_comp=[3000, 0, 0, 0, 0])
    a, b = sample(p, 9)[1][0], sample(p, 9)[1][0]
    assert np.array_equal(a["pos"], b["pos"]) and np.array_equal(a["vel"], b["vel"])
    with pytest.warns(RuntimeWarning, match="flattening weights"):
        sample(params(halo_flatten=True, halo_flatten_lambda=40.0, npart_comp=[3000, 0, 0, 0, 0]), 9)
