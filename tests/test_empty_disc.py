"""A gas disc with nothing left to sample is an explained error, not a crash."""
import numpy as np
import pytest

from galaxy_components.presets import example_params
from galaxy_components.system import build_system

# a compact N-body bulge deepens the centre of the hot halo until its pressure exceeds the disc's at every radius
COMPACT = dict(ncomp=2, npart_comp=[3000, 600, 0, 0, 0], fmass_comp=[0.95, 0.05, 0, 0, 0],
               form_comp=["nfw", "hernquist", "", "", ""], rscale_comp=[1.0, 0.1, 0, 0, 0],
               rtrunc_comp=[1.5, 1.5, 0, 0, 0], ndisc=2000, nhalo=3000)
pytestmark = pytest.mark.filterwarnings("ignore:gas disc is vertically under-resolved")


def build(**kw):
    return build_system(example_params(**dict(COMPACT, **kw)), seed=9)


def gas_disc_mass(system):
    return system.meta["compound"]["disc_mass_after_truncation"]


def test_a_disc_removed_by_the_halo_pressure_is_an_explained_error():
    with pytest.raises(ValueError, match="pressure balance removed the whole gas disc.*halo_core"):
        build()


@pytest.mark.parametrize("remedy", [dict(halo_core=0.05), dict(fbaryon=0.05), dict(mdisc=0.08)])
def test_the_suggested_remedies_keep_a_disc(remedy):
    s = build(**remedy)
    assert gas_disc_mass(s) > 0
    assert np.isfinite(s.species[0]["pos"]).all()


def test_the_other_ways_out_build():
    full = build_system(example_params(**COMPACT), seed=9, naive_merge=True)
    none = build(ndisc=0)
    assert full.counts()[0] - none.counts()[0] >= COMPACT["ndisc"]


@pytest.mark.parametrize("kw,fragment", [
    (dict(mstar=1.0), "has no mass: its gas is the part of the disc that is not stars"),
    (dict(fhole=30.0), "no mass between R ="),
    (dict(fhole=200.0), "has no mass"),
])
def test_a_disc_without_gas_where_particles_go_is_an_explained_error(kw, fragment):
    p = example_params(ndisc=2000, nhalo=0, npart_comp=[0] * 5, **kw)
    with pytest.raises(ValueError, match=fragment):
        build_system(p)


def test_an_all_star_disc_builds_without_a_gas_disc():
    s = build_system(example_params(mstar=1.0, ndisc=0, nhalo=0, npart_comp=[2000, 0, 0, 0, 0]))
    assert list(s.counts()) == [1]
