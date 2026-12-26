# -*- coding: utf-8 -*-
"""Tests for reading halo catalogues, and finding the halos near sightlines."""

import h5py
import numpy as np
import pytest

from fake_spectra import halocat
from fake_spectra import halospectra
from fake_spectra import subfindhdf
from test_units import write_snapshot, DEFAULT, OTHER, BOX

#Halos 1 and 2 are satellites of halo 0: 2 is on the other side of the box.
#Halo 3 is in the corner of the cube around halo 0, but outside the sphere. Halo 4 has a smaller halo, 5, inside it.
POS = np.array([[20., 500., 500.], [50., 510., 500.], [970., 500., 500.], [100., 580., 580.], [600., 200., 300.], [640., 200., 300.]])
#In kpc/h. Halo 0 is not inside the radius of any halo. Halo 5 is too small to reach the center of halo 4.
RADII = np.array([100., 20., 20., 30., 50., 10.])
#In M_sun/h
MASS = np.array([1e12, 1e10, 2e10, 3e10, 1e11, 1e9])

def write_catalogue(base, units, halos_per_file=(3, 3), with_subhalos=True):
    """Write a halo catalogue in some units, with one subhalo for each halo"""
    length = units.UnitLength_in_cm/DEFAULT.UnitLength_in_cm
    mass = units.UnitMass_in_g/1.98892e33
    (base / "groups_003").mkdir()
    start = 0
    for (nn, nhalo) in enumerate(halos_per_file):
        ind = slice(start, start + nhalo)
        start += nhalo
        with h5py.File(base / "groups_003" / ("fof_subhalo_tab_003.%d.hdf5" % nn), 'w') as ff:
            nsub = len(MASS) if with_subhalos else 0
            ff.create_group("Header").attrs.update({"Ngroups_Total": len(MASS), "Nsubgroups_Total": nsub, "Nids_Total": 0})
            (grp, sub) = (ff.create_group("Group"), ff.create_group("Subhalo"))
            #As for real catalogues, there are no arrays if there is nothing in them
            if nhalo == 0:
                continue
            grp["GroupPos"] = POS[ind]/length
            grp["Group_M_Crit200"] = MASS[ind]/mass
            grp["Group_R_Crit200"] = RADII[ind]/length
            grp["GroupVel"] = np.zeros_like(POS[ind])
            grp["GroupMassType"] = np.outer(MASS[ind]/mass, [0.1, 0.8, 0, 0, 0.01, 0])
            if with_subhalos:
                sub["SubhaloPos"] = POS[ind]/length
                sub["SubhaloMass"] = MASS[ind]/mass
                sub["SubhaloHalfmassRad"] = RADII[ind]/length
                sub["SubhaloGrNr"] = np.arange(len(MASS), dtype=np.int32)[ind]
                sub["SubhaloVel"] = np.zeros_like(POS[ind])

def make_halo_assigned(base, units, cofm, axis):
    """Make spectra with a halo catalogue"""
    pytest.importorskip("matplotlib").use("Agg")
    from fake_spectra import haloassigned_spectra
    write_snapshot(base, units)
    write_catalogue(base, units)
    cofm = np.array(cofm)/(units.UnitLength_in_cm/DEFAULT.UnitLength_in_cm)
    return haloassigned_spectra.HaloAssignedSpectra(3, str(base), cofm=cofm, axis=np.array(axis), res=None, nbins=100, reload_file=True, quiet=True)

def test_file_order(tmp_path):
    """Halos should be in order, with more than ten files, some of which are empty"""
    write_catalogue(tmp_path, DEFAULT, halos_per_file=(0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1))
    subs = subfindhdf.SubFindHDF5(str(tmp_path), 3)
    np.testing.assert_allclose(subs.get_grp("GroupPos"), POS)
    np.testing.assert_allclose(subs.get_grp("Group_M_Crit200"), MASS/1e10)
    #This is an index, so has to be an integer
    assert subs.get_sub("SubhaloGrNr").dtype == np.int32
    np.testing.assert_array_equal(subs.get_sub("SubhaloGrNr"), np.arange(len(MASS)))
    assert "GroupPos" in subs.get_grp_names() and "SubhaloPos" in subs.get_sub_names()
    with pytest.raises(KeyError, match="NotAnArray"):
        subs.get_grp("NotAnArray")

def test_no_subhalos(tmp_path):
    """There may be no subhalos at all"""
    write_catalogue(tmp_path, DEFAULT, with_subhalos=False)
    subs = subfindhdf.SubFindHDF5(str(tmp_path), 3)
    assert len(subs.get_sub("SubhaloMass")) == 0
    assert len(subs.get_grp("GroupPos")) == len(MASS)

@pytest.mark.parametrize("units", [DEFAULT, OTHER])
def test_find_halos(tmp_path, units):
    """Halos inside larger ones should be removed, and masses should be in M_sun/h whatever the units."""
    write_catalogue(tmp_path, units)
    length = units.UnitLength_in_cm/DEFAULT.UnitLength_in_cm
    (ind, mass, pos, _) = halocat.find_all_halos(3, str(tmp_path), 0, units=units)
    np.testing.assert_array_equal(ind[0], np.arange(len(MASS)))
    np.testing.assert_allclose(mass, MASS)
    (ind, mass, pos, radii) = halocat.find_wanted_halos(3, str(tmp_path), 0, units=units, box=BOX/length)
    np.testing.assert_array_equal(ind[0], [0, 3, 4])
    np.testing.assert_allclose(mass, MASS[[0, 3, 4]])
    np.testing.assert_allclose(pos*length, POS[[0, 3, 4]])
    np.testing.assert_allclose(radii*length, RADII[[0, 3, 4]])
    #Not periodic
    (ind, _, _, _) = halocat.find_wanted_halos(3, str(tmp_path), 0, units=units)
    np.testing.assert_array_equal(ind[0], [0, 2, 3, 4])
    #A larger radius
    (ind, _, _, _) = halocat.find_wanted_halos(3, str(tmp_path), 0, dist=1.5, units=units, box=BOX/length)
    np.testing.assert_array_equal(ind[0], [0, 4])

@pytest.mark.parametrize("units", [DEFAULT, OTHER])
@pytest.mark.parametrize("header", [True, False])
def test_halospectra_units(tmp_path, units, header):
    """The mass limits are in M_sun/h whatever the units, which can be from the header or the user."""
    base = tmp_path / "snap"
    write_snapshot(base, units, header=header)
    write_catalogue(base, units)
    halo = halospectra.HaloSpectra(3, str(base), min_mass=2.5e10, max_mass=5e11, nbins=50, quiet=True, units=None if header else units)
    np.testing.assert_allclose(halo.sub_mass, MASS[[3, 4]])

@pytest.mark.parametrize("units", [DEFAULT, OTHER])
def test_halo_assigned(tmp_path, units):
    """Check the properties of halos and how they are assigned to sightlines."""
    #Through halos 0, 4 and nothing. The first is on the other side of the box to the halo.
    spec = make_halo_assigned(tmp_path / "snap", units, [[980., 500., 0.], [600., 200., 0.], [300., 800., 0.]], [3, 3, 3])
    length = units.UnitLength_in_cm/DEFAULT.UnitLength_in_cm
    #Circular velocity at the virial radius. G is in kpc (km/s)^2 / M_sun, and z = 3.
    expected = np.sqrt(4.3009e-6*(MASS/0.7)/(RADII/0.7/4))
    np.testing.assert_allclose(spec.virial_vel(), expected, rtol=1e-3)
    np.testing.assert_allclose(spec.virial_vel([4, 0]), expected[[4, 0]], rtol=1e-3)
    np.testing.assert_allclose(spec.virial_vel(subhalo=True), expected, rtol=1e-3)
    #The mass of 400 particles, in M_sun/h: there are 2000 in the box.
    np.testing.assert_allclose(spec.min_halo_mass()*units.UnitMass_in_g/1.98892e33, 400*0.3*2.775e11*(BOX/1e3)**3/2000, rtol=1e-3)
    #Positions near the halos
    (halos, dists) = spec.assign_to_halo([[500./length], [310./length, 900/length], [500./length]], spec.sub_radii, spec.sub_cofm)
    assert halos == [[0], [4], []]
    np.testing.assert_allclose([dists[0][0]*length, dists[1][0]*length], [40., 10.])
    (mass, gsmf) = spec.get_stellar_mass_function()
    dlogm = np.log10(mass[1]/mass[0])
    #Total number of galaxies with more than 10^6 stars
    np.testing.assert_allclose(np.sum(gsmf)*dlogm*(BOX/1e3/0.7)**3, len(MASS))
    assert mass[np.nonzero(gsmf)[0][-1]] == pytest.approx(1e10/0.7, rel=0.2)

def test_plots_use_first_halo(tmp_path):
    """The most massive halo is number 0, and should not be treated as no halo."""
    spec = make_halo_assigned(tmp_path / "snap", DEFAULT, [[20., 500., 0.], [600., 200., 0.], [300., 800., 0.]], [3, 3, 3])
    spec.find_nearest_halo = lambda: (np.array([0, 4, -1]), 0)
    spec.get_metallicity = lambda: np.array([0.1, 0.2, 0.3])
    plotted = []
    spec._plot_2d_contour = lambda xx, yy, *_, **__: plotted.append((xx, yy))
    spec.plot_Z_vs_mass()
    spec._plot_xx_vs_mass(np.array([1., 2., 3.]))
    np.testing.assert_allclose(plotted[0][0], MASS[[0, 4]])
    np.testing.assert_allclose(plotted[0][1], [0.1, 0.2])
    np.testing.assert_allclose(plotted[1][0], spec.virial_vel([0, 4])+0.1)
    np.testing.assert_allclose(plotted[1][1], [1, 2])
    import matplotlib.pyplot as plt
    plt.figure()
    spec._plot_breakdown(np.array([10., 20., 1000.]), np.array([0, 1, 2]), (0,), (1e5,), ("all",), 0.1)
    #Two of the spectra have a halo
    assert np.sum(plt.gca().lines[0].get_ydata()) == 2
    plt.close()
