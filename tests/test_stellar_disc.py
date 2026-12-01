"""The sampled stellar disc (``stellar_disc``) and the particle types of the N-body components."""
import warnings

import h5py
import numpy as np
import pytest

from galaxy_components import cli, nbody, stellar_disc
from galaxy_components.constants import GGDT
from galaxy_components.model import build_model, full_disc
from galaxy_components.params import read_params, to_toml
from galaxy_components.potentials import Hernquist
from galaxy_components.presets import example_params
from galaxy_components.system import build_system

N = 60000
KW = dict(v200=200.0, m200=0.0, c200=10.0, halo_type="hernquist", mdisc=0.04, mstar=0.8, fdisc=0.1, mbulge=0.05,
          fbulge=0.1, zdisc=0.15, ncomp=1, npart_comp=[0, 0, 0, 0, 0], nstar=N, toomre_q=2.0, ndisc=0, nhalo=0)
HZ = np.pi / np.sqrt(12.0)                  # rms |z| / z0 of a sech^2 layer


def params(**kw):
    return example_params(**dict(KW, **kw))


@pytest.fixture(scope="module")
def built():
    p = params()
    m = build_model(p, verbose=False)
    d = stellar_disc.build_stellar_disc(p, m, verbose=False, niter=3, npool=150000)
    pos, vel, mpart = stellar_disc.sample_stars(d, N, np.random.default_rng(4))
    return p, m, d, pos.astype(float), vel.astype(float), mpart


def cylindrical(pos, vel):
    R = np.hypot(pos[:, 0], pos[:, 1])
    return R, (pos[:, 0] * vel[:, 0] + pos[:, 1] * vel[:, 1]) / R, (pos[:, 0] * vel[:, 1] - pos[:, 1] * vel[:, 0]) / R


# ---------------------------------------------------------------- the sample against its targets
def test_counts_mass_and_reproducibility(built):
    p, m, d, pos, vel, mpart = built
    assert pos.shape == vel.shape == (N, 3) and np.isfinite(pos).all() and np.isfinite(vel).all()
    assert mpart * N == pytest.approx(m.mstar)
    a = stellar_disc.sample_stars(d, 2000, np.random.default_rng(8))
    b = stellar_disc.sample_stars(d, 2000, np.random.default_rng(8))
    assert a[0].dtype == np.float32 and np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_surface_density_dispersion_and_thickness_match_the_targets(built):
    p, m, d, pos, vel, _ = built
    R, vr, vphi = cylindrical(pos, vel)
    edges = m.rdisc * np.array([0.3, 0.7, 1.2, 2.0, 3.0, 5.0])
    for a, b in zip(edges[:-1], edges[1:]):
        s = (R >= a) & (R < b)
        x0, x1 = a / m.rdisc, b / m.rdisc
        frac = (1 + x0) * np.exp(-x0) - (1 + x1) * np.exp(-x1)
        assert s.mean() == pytest.approx(frac, rel=0.04)
        r = np.linspace(a, b, 400)
        w = r * np.exp(-r / m.rdisc)
        want = np.sqrt(np.sum(w * d.sigma_r(r) ** 2) / w.sum())
        assert np.sqrt(np.mean(vr[s] ** 2)) == pytest.approx(want, rel=0.05)
        assert np.sqrt(np.mean(pos[s, 2] ** 2)) / d.z0 == pytest.approx(HZ, rel=0.04)
        assert 0 < vphi[s].mean() < np.mean(d.vc(R[s]))                    # rotates about +z, with asymmetric drift
    assert d.toomre(0.5 * m.rdisc) == pytest.approx(p.toomre_q)


def test_vertical_velocities_balance_the_total_vertical_force(built):
    """<v_z^2> = <z dPhi/dz> for a steady layer, with the force taken from the potentials themselves."""
    p, m, d, pos, vel, _ = built
    R = np.hypot(pos[:, 0], pos[:, 1])
    disc = full_disc(m, p.zdisc)
    sph = stellar_disc._analytic_spheroids(p, m)
    z = np.linspace(0.0, 12 * d.z0, 600)
    w = 1 / np.cosh(z / d.z0) ** 2
    for a, b in ((0.6, 1.0), (1.5, 2.0), (3.0, 3.6)):
        radii = np.linspace(a, b, 5) * m.rdisc
        phi = disc.phi(radii, z) + sph.phi(radii[:, None], z[None, :])
        virial = np.trapezoid(w * z * np.gradient(phi, z, axis=1), z, axis=1) / np.trapezoid(w, z)
        weight = radii * np.exp(-radii / m.rdisc)
        s = (R >= a * m.rdisc) & (R < b * m.rdisc)
        assert np.mean(vel[s, 2] ** 2) == pytest.approx(np.sum(weight * virial) / weight.sum(), rel=0.05)


def test_in_plane_motion_satisfies_the_virial_theorem_of_the_averaged_potential(built):
    p, m, d, pos, vel, _ = built
    R, vr, vphi = cylindrical(pos, vel)
    assert np.mean(vr ** 2 + vphi ** 2) == pytest.approx(np.mean(d.vc(R) ** 2), rel=0.015)
    assert abs(vr.mean()) < 4 * vr.std() / np.sqrt(N)


def test_the_averaged_rotation_curve_is_slower_than_the_midplane_one(built):
    p, m, d, *_ = built
    disc = full_disc(m, p.zdisc)
    sph = stellar_disc._analytic_spheroids(p, m)
    r = m.rdisc * np.array([0.4, 1.0, 4.0])
    ratio = d.vc(r) / np.sqrt(sph.vc2(r) + disc.vc2(r))
    assert 0.9 < ratio[0] < 0.99 and ratio[0] < ratio[1] < ratio[2] <= 1.001


# ---------------------------------------------------------------- the potential of the N-body particles
def test_tabulated_sphere_matches_the_analytic_hernquist():
    h = Hernquist(50.0, 20.0)
    r = np.logspace(-4, 4, 1000)
    t = stellar_disc._Tabulated(r, h.menc(r))
    x = np.array([0.05, 1.0, 20.0, 300.0])
    assert t.vc2(x) == pytest.approx(h.vc2(x), rel=5e-4)
    assert t.phi(x, 0.0) - t.phi(1.0, 0.0) == pytest.approx(h.phi(x, 0.0) - h.phi(1.0, 0.0), rel=1e-3, abs=1e-6)
    short = stellar_disc._Tabulated(r[r < 100], h.menc(r[r < 100]))              # Keplerian beyond the table
    assert short.phi(500.0, 0.0) - short.phi(250.0, 0.0) == pytest.approx(GGDT * short.mtot * (1 / 250 - 1 / 500))


def test_the_system_holds_stars_in_type_2_and_the_bulge_in_type_3():
    two = dict(ncomp=2, form_comp=["hernquist", "hernquist", "", "", ""], fmass_comp=[0.91, 0.05, 0, 0, 0],
               rscale_comp=[2.3, 0.23, 0, 0, 0], npart_comp=[3000, 1000, 0, 0, 0], istaper=False,
               rtrunc_comp=[0.0] * 5, halo_feels_disc=True, nstar=2000)
    p = params(**two)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        s = build_system(p, "g", seed=2)
    assert sorted(s.species) == [1, 2, 3] and len(s.species[2]["pos"]) == 2000
    m = build_model(p, verbose=False)
    assert s.mass(2) == pytest.approx(m.mstar) and s.mass(3) < s.mass(1)
    s = build_system(params(**dict(two, nstar=0)), "g", seed=2)
    assert sorted(s.species) == [1, 3]


def test_stars_warn_if_the_halo_ignores_the_disc():
    p = params(npart_comp=[1000, 0, 0, 0, 0], form_comp=["hernquist", "", "", "", ""], fmass_comp=[0.91, 0, 0, 0, 0],
               rscale_comp=[2.3, 0, 0, 0, 0], istaper=False, rtrunc_comp=[0.0] * 5)
    with pytest.warns(RuntimeWarning, match="halo_feels_disc"):
        stellar_disc.build_stellar_disc(p, verbose=False, niter=1, npool=20000)


def test_a_disc_too_cold_for_its_thickness_is_flagged():
    with pytest.warns(RuntimeWarning, match="radial motions will grow"):
        stellar_disc.build_stellar_disc(params(toomre_q=0.3), verbose=False, niter=3, npool=100000)


# ---------------------------------------------------------------- parameters, particle types, command
def test_particle_types_follow_galic():
    assert nbody.particle_types(params(ncomp=3)) == [1, 3, 4]
    assert nbody.particle_types(params(ncomp=4, mbh=0.0)) == [1, 3, 4, 5]
    assert nbody.particle_types(params(ncomp=5, mbh=0.0, nstar=0)) == [1, 3, 4, 5, 2]
    with pytest.raises(ValueError, match="particle types"):
        nbody.particle_types(params(ncomp=4, mbh=0.01))


@pytest.mark.parametrize("kw,fragment", [
    (dict(mstar=0.0), "mstar > 0"), (dict(zdisc=0.0), "zdisc > 0"), (dict(toomre_q=0.0), "toomre_q > 0"),
    (dict(sigma_scale=-1.0), "sigma_scale > 0"), (dict(mstar=-100.0), "exceeds"),
])
def test_stellar_disc_refuses_bad_input(kw, fragment):
    with pytest.raises(ValueError, match=fragment):
        stellar_disc.build_stellar_disc(params(**kw), verbose=False)


def test_parameters_and_the_stars_command(tmp_path):
    f = tmp_path / "p.toml"
    f.write_text("[disc]\nmdisc = 0.04\n")
    assert read_params(f).nstar == 0
    p = params(nstar=1500)
    f.write_text(to_toml(p))
    assert "[stellar_disc]" in f.read_text() and read_params(f) == p
    cli.main(["stars", str(f), "--outdir", str(tmp_path)])
    with h5py.File(tmp_path / "stellar_disc.gdt.hdf5") as h:
        assert h["Header"].attrs["NumPart_ThisFile"].tolist() == [0, 0, 1500, 0, 0, 0]
    table = np.loadtxt(tmp_path / "stellar_disc_parameters.txt")
    assert table.shape[1] == 7 and np.isfinite(table).all()
