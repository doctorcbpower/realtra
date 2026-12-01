"""The gravity-only live-disc cluster case (hpc/cases/live_disc) and the script that analyses its runs."""
import importlib.util
from pathlib import Path

import h5py
import numpy as np
import pytest

from galaxy_components.io import write_hdf5
from galaxy_components.model import build_model
from galaxy_components.params import read_params
from galaxy_components.system import read_system
from test_hpc import CASES, make, run_ics, shim  # noqa: F401  (shim is a fixture)

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("analyse_disc", ROOT / "hpc" / "analyse_disc.py")
analyse_disc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analyse_disc)

LIVE = CASES / "live_disc"
VARIANTS = {"galaxy": (3.0, True, 4), "galaxy_q15": (1.5, True, 4), "galaxy_noflatten": (3.0, False, 4),
            "galaxy_coarsehalo": (3.0, True, 16)}


# ---------------------------------------------------------------- the case
@pytest.mark.parametrize("name", VARIANTS)
def test_variants_differ_only_as_stated_and_match_the_analytic_model(name):
    q, flat, ratio = VARIANTS[name]
    p = read_params(LIVE / f"{name}.toml")
    m = build_model(p, verbose=False)
    assert (p.toomre_q, p.halo_flatten, p.halo_feels_disc) == (q, flat, True)
    assert p.ndisc == 0 and p.nhalo == 0 and m.mstar == pytest.approx(m.mdisc)          # no gas
    assert p.fmass_comp[:2] == pytest.approx([m.mhalo / m.m200, m.mbulge / m.m200], rel=1e-4)
    assert p.rscale_comp[:2] == pytest.approx([m.halo_a / m.rs, m.rbulge / m.rs], rel=1e-4)
    star = m.mstar / p.nstar
    assert (m.mhalo / p.npart_comp[0]) / star == pytest.approx(ratio, rel=0.01)
    assert (m.mbulge / p.npart_comp[1]) / star == pytest.approx(1.0, rel=0.01)


def test_ics_and_gravity_only_parameter_file(tmp_path, shim):            # noqa: F811
    cluster = tmp_path / "cluster.env"
    cluster.write_text("AREPO_BIN=/bin/true\nAREPO_NODES=1\nAREPO_NTASKS_PER_NODE=4\nAREPO_MEM_PER_CPU=3G\n")
    d = make("live_disc", tmp_path, cluster, scale=0.01)
    assert "--background-grid" not in (d / "make_ics.sbatch").read_text()
    run_ics(d, shim)
    ic = read_system(d / "ICs" / "ic.hdf5")
    assert sorted(ic.species) == [1, 2, 3] and ic.counts()[2] == 2000
    par = (d / "arepo_param.txt").read_text()
    entries = dict(l.split()[:2] for l in par.splitlines() if l.strip() and not l.startswith("%"))
    assert "@" not in "".join(entries.values())
    assert entries["PeriodicBoundariesOn"] == "0" and float(entries["BoxSize"]) == 1e5
    assert entries["MaxMemSize"] == "2764" and float(entries["TimeMax"]) == pytest.approx(3.0 / 0.9778, rel=1e-3)
    assert (float(entries["SofteningComovingType1"]), float(entries["SofteningComovingType2"])) == (0.18, 0.09)
    assert entries["SofteningTypeOfPartType3"] == "2" and "UnitVelocity_in_cm_per_s" in entries
    assert "ReferenceGasPartMass" not in entries and "MinimumComovingHydroSoftening" not in entries


# ---------------------------------------------------------------- the analysis
RD, Z0 = 3.0, 0.6


def model_disc(rng, n=200000, bar=0.0, sigma=(30.0, 20.0, 15.0), vrot=200.0):
    """Exponential, sech^2 disc with Gaussian velocities; ``bar`` modulates the surface density as 1 + bar cos 2 phi."""
    R = rng.gamma(2.0, RD, n)
    phi = np.empty(0)
    while phi.size < n:
        t = 2 * np.pi * rng.random(2 * n)
        phi = np.concatenate((phi, t[rng.random(t.size) * (1 + bar) < 1 + bar * np.cos(2 * (t - 0.5))]))
    phi = phi[:n]
    z = Z0 * np.arctanh(2 * rng.random(n) - 1)
    c, s = np.cos(phi), np.sin(phi)
    vr, vp, vz = (rng.normal(0, x, n) for x in sigma)
    vp += vrot
    pos = np.column_stack((R * c, R * s, z))
    vel = np.column_stack((vr * c - vp * s, vr * s + vp * c, vz))
    return pos, vel, np.full(n, 5.0 / n)


def test_profiles_are_recovered_from_a_tilted_offset_disc():
    pos, vel, mass = model_disc(np.random.default_rng(1))
    a = np.radians(25.0)
    tilt = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
    off, voff = np.array([40.0, -20.0, 7.0]), np.array([100.0, 5.0, -30.0])
    out = analyse_disc.measure({2: (pos @ tilt.T + off, vel @ tilt.T + voff, mass)}, RD)
    assert out["tilt"] == pytest.approx(25.0, abs=0.3)
    inner = slice(1, 7)
    assert out["sigma_R"][inner] == pytest.approx(30.0, rel=0.04)
    assert out["sigma_phi"][inner] == pytest.approx(20.0, rel=0.04)
    assert out["sigma_z"][inner] == pytest.approx(15.0, rel=0.04)
    assert out["v_phi"][inner] == pytest.approx(200.0, rel=0.01)
    assert out["z0"][inner] == pytest.approx(Z0, rel=0.05)
    x = analyse_disc.R_BINS
    area = np.pi * np.diff((x * RD) ** 2)
    want = 5.0 * -np.diff((1 + x) * np.exp(-x)) / area
    assert out["Sigma"] == pytest.approx(want, rel=0.06)
    assert out["A2_inner"] < 0.01


def test_a_bar_is_measured_with_its_amplitude_and_angle():
    pos, vel, mass = model_disc(np.random.default_rng(2), bar=0.6)
    out = analyse_disc.bar(pos, mass, RD)
    assert out["A2_inner"] == pytest.approx(0.3, abs=0.01) and out["A2_max"] == pytest.approx(0.3, abs=0.02)
    assert out["bar_phase"] == pytest.approx(np.degrees(0.5), abs=2.0)


def test_axis_ratio_of_a_flattened_spheroid():
    rng = np.random.default_rng(3)
    n = 400000
    u = np.sqrt(rng.random(n) * 0.98)                                  # Hernquist radii, a = 1
    d = rng.normal(size=(n, 3))
    x = (u / (1 - u))[:, None] * d / np.linalg.norm(d, axis=1)[:, None] * [1.0, 1.0, 0.7]
    for a, b in ((0.1, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 4.0)):
        assert analyse_disc.axis_ratio(x, np.ones(n), a, b) == pytest.approx(0.7, abs=0.01)


def test_runs_are_analysed_and_compared(tmp_path, capsys):
    rng = np.random.default_rng(4)
    runs = []
    for name, heat in (("steady", 1.0), ("heated", 1.5)):
        d = tmp_path / name
        (d / "output").mkdir(parents=True)
        (d / "galaxy.toml").write_text('[halo]\nm200 = 100.0\n[model]\nhalo_type = "hernquist"\n[disc]\nmdisc = 0.04\n'
                                       'fdisc = 0.1\nzdisc = 0.2\n')
        rd = build_model(read_params(d / "galaxy.toml"), verbose=False).rdisc
        for i in range(5):
            f = 1.0 if i < 2 else heat
            species = {}
            pos, vel, mass = model_disc(np.random.default_rng(10 + i), n=40000, sigma=(30.0 * f, 20.0, 15.0))
            species[2] = dict(pos=pos * rd / RD, vel=vel, mass=mass[0])
            for t in (1, 3):
                species[t] = dict(pos=rng.normal(0, 2 * rd, (20000, 3)), vel=rng.normal(0, 50, (20000, 3)), mass=1e-3)
            path = d / "output" / f"snap_{i:03d}.hdf5"
            write_hdf5(path, species, verbose=False)
            with h5py.File(path, "r+") as h:
                h["Header"].attrs["Time"] = 0.5 * i
        runs.append(str(d))
    out = tmp_path / "analysis"
    analyse_disc.main(runs + ["--out", str(out)])
    text = (out / "summary.txt").read_text()
    assert "steady" in text and "heated" in text and "never" in text and "halo c/a" in text
    a, b = (np.load(out / f"{n}.npz") for n in ("steady", "heated"))
    assert a["t"] == pytest.approx(0.5 * np.arange(5) * 0.9778, rel=1e-3)
    ratio = [analyse_disc.late(dict(t=x["t"], s=x["sigma_R"]), "s")[3] / x["sigma_R"][0][3] for x in (a, b)]
    assert ratio == pytest.approx([1.0, 1.5], rel=0.05)
