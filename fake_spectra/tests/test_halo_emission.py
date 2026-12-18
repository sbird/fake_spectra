# -*- coding: utf-8 -*-
"""End to end tests for the classes which need stars or a halo catalogue,
using a small HDF5 snapshot with two files."""

import h5py
import numpy as np
import pytest

from fake_spectra import emission
from fake_spectra import halospectra
from fake_spectra import ratenetworkspectra
from fake_spectra import spectra
from fake_spectra import subfindhdf

BOX = 1000.
#The first halo is at the edge of the box, so that its sightlines wrap around it.
HALO_POS = np.array([[500., 2., 998.], [300., 400., 600.], [700., 700., 200.], [100., 100., 100.]])
#In 1e10 M_sun/h: the last two are too large and too small.
HALO_MASS = np.array([5., 2., 100., 0.01])
HALO_RADII = np.array([50., 40., 100., 5.])

@pytest.fixture(name="base")
def fixture_base(tmp_path):
    """Write a snapshot and halo catalogue."""
    rng = np.random.default_rng(1)
    (tmp_path / "snapdir_003").mkdir()
    (tmp_path / "groups_003").mkdir()
    npart = 2000
    for nn in range(2):
        with h5py.File(tmp_path / "snapdir_003" / ("snap_003.%d.hdf5" % nn), 'w') as ff:
            head = ff.create_group("Header")
            head.attrs.update({"Time": 0.3, "Redshift": 1/0.3-1, "HubbleParam": 0.7, "BoxSize": BOX, "Omega0": 0.3,
                               "OmegaLambda": 0.7, "MassTable": np.array([0, 0.01, 0, 0, 0, 0]),
                               "NumPart_ThisFile": np.array([npart, npart, 0, 0, 3-3*nn, 0]),
                               "NumPart_Total": np.array([2*npart, 2*npart, 0, 0, 3, 0], dtype=np.uint32),
                               "NumPart_Total_HighWord": np.zeros(6, dtype=np.uint32)})
            gas = ff.create_group("PartType0")
            gas["Coordinates"] = BOX*rng.random((npart, 3))
            gas["Velocities"] = 50*rng.normal(size=(npart, 3))
            gas["Masses"] = np.full(npart, 0.002)
            gas["Density"] = np.full(npart, 0.002*2*npart/BOX**3)
            gas["SmoothingLength"] = np.full(npart, 250.)
            gas["InternalEnergy"] = np.full(npart, 200.)
            gas["ElectronAbundance"] = np.full(npart, 1.16)
            gas["NeutralHydrogenAbundance"] = np.full(npart, 1e-5)
            gas["StarFormationRate"] = np.zeros(npart)
            #Only one file has any stars.
            if nn == 0:
                stars = ff.create_group("PartType4")
                stars["Coordinates"] = np.array([[10., 500., 500.], [800., 501., 500.], [10., 200., 200.]])
                stars["GFM_StellarPhotometrics"] = np.repeat([[-10.], [-11.], [-12.]], 8, axis=1)
    with h5py.File(tmp_path / "groups_003" / "fof_subhalo_tab_003.0.hdf5", 'w') as ff:
        ff.create_group("Header").attrs.update({"Ngroups_Total": 4, "Nsubgroups_Total": 0, "Nids_Total": 0})
        ff.create_group("Subhalo")
        grp = ff.create_group("Group")
        grp["GroupPos"] = HALO_POS
        grp["Group_M_Crit200"] = HALO_MASS
        grp["Group_R_Crit200"] = HALO_RADII
    return str(tmp_path)

def test_halo_spectra(base):
    """Generate spectra around halos, save them and load them again."""
    halo = halospectra.HaloSpectra(3, base, repeat=5, res=5., quiet=True)
    #Only the halos in the mass range
    np.testing.assert_allclose(halo.sub_mass, HALO_MASS[:2]*1e10)
    assert halo.NumLos == 10
    assert np.all((halo.cofm >= 0) & (halo.cofm < BOX))
    assert [halo.find_associated_halo(ii)[0] for ii in (0, 4, 5, 9)] == [0, 0, 1, 1]
    offsets = halo.line_offsets()
    assert np.shape(offsets) == (10,)
    assert np.all((offsets > 0) & (offsets <= 1))
    colden = halo.get_col_density("H", 1)
    tau = halo.get_tau("H", 1, 1215)
    temp = halo.get_temp("H", 1)
    assert np.shape(colden) == (10, halo.nbins)
    assert np.all(np.isfinite(tau)) and np.sum(colden) > 0 and np.sum(tau) > 0
    halo.save_file()
    #Load and save repeatedly, to check nothing is lost
    for _ in range(3):
        again = halospectra.HaloSpectra(3, base, quiet=True)
        assert (again.NumLos, again.repeat) == (10, 5)
        again.save_file()
        np.testing.assert_allclose(again.sub_mass, halo.sub_mass)
        np.testing.assert_allclose(again.cofm, halo.cofm)
        np.testing.assert_allclose(again.line_offsets(), offsets)
        np.testing.assert_allclose(again.get_col_density("H", 1), colden)
        np.testing.assert_allclose(again.get_tau("H", 1, 1215), tau)
        np.testing.assert_allclose(again.get_temp("H", 1), temp)
    #We can still make new spectra from the snapshot after loading
    assert np.shape(again.get_velocity("H", 1)) == (10, halo.nbins, 3)

def test_halo_spectra_defaults(base):
    """Check the default arguments work, and the errors are clear"""
    halo = halospectra.HaloSpectra(3, base)
    assert halo.NumLos == 2
    assert np.isclose(halo.dvbin, 1., rtol=1e-2)
    assert halospectra.HaloSpectra(3, base, nbins=64, savefile="other.hdf5").nbins == 64
    with pytest.raises(ValueError, match="No halos"):
        halospectra.HaloSpectra(3, base, min_mass=5e12, max_mass=1e13, savefile="none.hdf5")
    with pytest.raises(IOError):
        subfindhdf.SubFindHDF5(base, 4)

def test_emission_spectra(base):
    """Find the flux from stars, save it and load it again."""
    cofm = np.array([[0., 500., 500.], [0., 200., 200.], [0., 800., 800.]])
    emit = emission.EmissionSpectra(3, base, cofm, np.ones(3), res=5., reload_file=True, savefile="emit.hdf5", quiet=True)
    #Each sightline has two, one and no stars
    (_, _, lumdist) = emission.calculator(70., 0.3, 1/0.3-1)
    mags = emission.maginJy(np.array([-10., -11., -12.]), 'B')
    expected = np.array([mags[0] + mags[1], mags[2], 0])*emission.apparentflux(lumdist)
    #The result should not change when it is called again
    for _ in range(2):
        np.testing.assert_allclose(emit.get_emflux('B'), expected, rtol=1e-5)
    #A pixel too small to contain the second star
    small = np.array([mags[0], mags[2], 0])*emission.apparentflux(lumdist)
    np.testing.assert_allclose(emit.get_emflux('B', pixelsz=0.01), small, rtol=1e-5)
    colden = emit.get_col_density("H", 1)
    #The fluxes are not shared with other objects
    other = emission.EmissionSpectra(3, base, cofm[:1], np.ones(1), res=5., reload_file=True, savefile="other.hdf5", quiet=True)
    assert len(other.stellar) == 0
    for _ in range(2):
        np.testing.assert_allclose(other.get_emflux('B'), expected[:1], rtol=1e-5)
    emit.save_file()
    for _ in range(3):
        again = emission.EmissionSpectra(3, base, None, None, res=None, savefile="emit.hdf5", quiet=True)
        again.save_file()
        assert len(again.stellar) == 2
        np.testing.assert_allclose(again.get_emflux('B'), expected, rtol=1e-5)
        np.testing.assert_allclose(again.get_emflux('B', pixelsz=0.01), small, rtol=1e-5)
        assert len(again.stellar) == 2
        np.testing.assert_allclose(again.get_col_density("H", 1), colden)
    #Load some of the sightlines only
    part = emission.EmissionSpectra(3, base, None, None, res=None, savefile="emit.hdf5", quiet=True, sightlines=[1])
    np.testing.assert_allclose(part.get_emflux('B'), expected[1:2], rtol=1e-5)
    #The parent class can still read it
    spec = spectra.Spectra(3, base, None, None, res=None, savefile="emit.hdf5", quiet=True)
    np.testing.assert_allclose(spec.get_col_density("H", 1), colden)

def test_rate_network_hubble(base):
    """The rate network should use the Hubble parameter from the snapshot, unless it is given another."""
    for nn in range(2):
        with h5py.File(base + "/snapdir_003/snap_003.%d.hdf5" % nn, 'r+') as ff:
            ff["Header"].attrs["HubbleParam"] = 0.6
    args = (3, base, np.array([[500., 300., 400.]]), np.array([1]))
    kwargs = {"res": 5., "reload_file": True, "quiet": True}
    default = spectra.Spectra(*args, **kwargs)
    rates = ratenetworkspectra.RateNetworkSpectra(*args, **kwargs)
    assert rates.gasprop.hubble == rates.hubble == 0.6
    np.testing.assert_allclose(rates.gasprop.get_code_rhoH(0, 0), default.gasprop.get_code_rhoH(0, 0))
    #Total hydrogen does not depend on the neutral fraction.
    np.testing.assert_allclose(rates.get_col_density("H", -1), default.get_col_density("H", -1))
    changed = ratenetworkspectra.RateNetworkSpectra(*args, hubble=0.71, **kwargs)
    assert changed.gasprop.hubble == 0.71
