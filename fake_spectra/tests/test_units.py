# -*- coding: utf-8 -*-
"""Test that the results do not depend on the units used by the simulation."""

import h5py
import numpy as np
import pytest

from fake_spectra import abstractsnapshot as absn
from fake_spectra import spectra
from fake_spectra import unitsystem
from fake_spectra.ratenetworkspectra import RateNetworkGas

BOX = 1000.
NBINS = 100
DEFAULT = unitsystem.UnitSystem()
#Mpc/h, 10^7 M_sun/h, and m/s.
OTHER = unitsystem.UnitSystem(UnitLength_in_cm=3.085678e24, UnitMass_in_g=1.98892e40, UnitVelocity_in_cm_per_s=100.)

def write_snapshot(base, units, header=True):
    """Write an HDF5 snapshot of the same gas in different units, optionally with the units in the header."""
    length = units.UnitLength_in_cm/DEFAULT.UnitLength_in_cm
    mass = units.UnitMass_in_g/DEFAULT.UnitMass_in_g
    vel = units.UnitVelocity_in_cm_per_s/DEFAULT.UnitVelocity_in_cm_per_s
    rng = np.random.default_rng(3)
    npart = 2000
    ones = np.ones(npart)
    base.mkdir()
    with h5py.File(base / "snap_003.hdf5", 'w') as ff:
        head = ff.create_group("Header")
        head.attrs.update({"Time": 0.25, "Redshift": 3., "HubbleParam": 0.7, "BoxSize": BOX/length, "Omega0": 0.3, "OmegaLambda": 0.7})
        head.attrs["MassTable"] = np.array([0, 0.01/mass, 0, 0, 0, 0])
        head.attrs["NumPart_ThisFile"] = np.array([npart, 10, 0, 0, 0, 0])
        head.attrs["NumPart_Total"] = np.array([npart, 10, 0, 0, 0, 0], dtype=np.uint32)
        head.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.uint32)
        if header:
            for name in spectra.UNIT_NAMES:
                head.attrs[name] = getattr(units, name)
        gas = ff.create_group("PartType0")
        gas["Coordinates"] = rng.uniform(0, BOX, (npart, 3))/length
        gas["Velocities"] = rng.normal(0, 200, (npart, 3))/vel
        gas["Masses"] = 0.002*ones/mass
        #Some of the gas is dense enough to form stars
        gas["Density"] = 2e-6*10**rng.uniform(-1, 5, npart)/(mass/length**3)
        gas["SmoothingLength"] = rng.uniform(100, 200, npart)/length
        gas["InternalEnergy"] = rng.uniform(100, 300, npart)/vel**2
        gas["ElectronAbundance"] = 1.16*ones
        gas["NeutralHydrogenAbundance"] = 1e-5*ones

def make_spectra(base, **kwargs):
    """Make some sightlines along each axis, in the same physical place."""
    box = absn.AbstractSnapshotFactory(3, str(base)).get_header_attr("BoxSize")
    cofm = box*np.random.default_rng(5).uniform(0, 1, (15, 3))
    return spectra.Spectra(3, str(base), cofm, np.arange(15) % 3 + 1, res=None, nbins=NBINS, reload_file=True, quiet=True, **kwargs)

def reload_spectra(base, **kwargs):
    """Load spectra from the savefile"""
    return spectra.Spectra(3, str(base), None, None, res=None, quiet=True, **kwargs)

def check_units(spec, units):
    """Check this object has the right units"""
    for name in spectra.UNIT_NAMES:
        np.testing.assert_allclose(getattr(spec.units, name), getattr(units, name), rtol=1e-10)

def check_same(spec, other):
    """Check that two objects have the same spectra"""
    np.testing.assert_allclose(spec.vmax, other.vmax, rtol=1e-10)
    np.testing.assert_allclose(spec.units.absorption_distance(spec.box, 3), other.units.absorption_distance(other.box, 3), rtol=1e-10)
    for func in (lambda ss: ss.get_tau("H", 1, 1215), lambda ss: ss.get_col_density("H", 1), lambda ss: ss.get_velocity("H", 1),
                 lambda ss: ss.get_temp("H", 1)):
        (one, two) = (func(spec), func(other))
        assert np.max(np.abs(two)) > 0
        np.testing.assert_allclose(one, two, rtol=1e-3, atol=1e-4*np.max(np.abs(two)))

@pytest.mark.parametrize("gasprop", [None, RateNetworkGas])
def test_units_header(tmp_path, gasprop):
    """The units in the snapshot header should be used"""
    write_snapshot(tmp_path / "default", DEFAULT)
    write_snapshot(tmp_path / "other", OTHER)
    default = make_spectra(tmp_path / "default", gasprop=gasprop)
    other = make_spectra(tmp_path / "other", gasprop=gasprop)
    check_units(other, OTHER)
    np.testing.assert_allclose(other.gasprop.PhysDensThresh, default.gasprop.PhysDensThresh, rtol=1e-10)
    check_same(other, default)

def test_units_argument(tmp_path):
    """The units argument should override the snapshot, whether or not there are units in its header."""
    write_snapshot(tmp_path / "default", DEFAULT)
    default = make_spectra(tmp_path / "default")
    write_snapshot(tmp_path / "noheader", OTHER, header=False)
    check_units(make_spectra(tmp_path / "noheader"), DEFAULT)
    other = make_spectra(tmp_path / "noheader", units=OTHER)
    check_units(other, OTHER)
    check_same(other, default)
    write_snapshot(tmp_path / "wrong", OTHER)
    with h5py.File(tmp_path / "wrong" / "snap_003.hdf5", 'a') as ff:
        ff["Header"].attrs["UnitLength_in_cm"] = 1.
    check_same(make_spectra(tmp_path / "wrong", units=OTHER), default)

def test_units_partial_header(tmp_path):
    """One missing unit should not mean the others are ignored"""
    write_snapshot(tmp_path / "snap", OTHER)
    with h5py.File(tmp_path / "snap" / "snap_003.hdf5", 'a') as ff:
        del ff["Header"].attrs["UnitMass_in_g"]
    units = absn.AbstractSnapshotFactory(3, str(tmp_path / "snap")).get_units()
    assert units.UnitLength_in_cm == OTHER.UnitLength_in_cm
    assert units.UnitVelocity_in_cm_per_s == OTHER.UnitVelocity_in_cm_per_s
    assert units.UnitMass_in_g == DEFAULT.UnitMass_in_g

def test_units_savefile(tmp_path):
    """The units should be saved, so that they are right even if the snapshot is gone."""
    base = tmp_path / "snap"
    write_snapshot(base, OTHER, header=False)
    spec = make_spectra(base, units=OTHER)
    for func in (lambda: spec.get_tau("H", 1, 1215), lambda: spec.get_col_density("H", 1), lambda: spec.get_velocity("H", 1), lambda: spec.get_temp("H", 1)):
        func()
    spec.save_file()
    #With the snapshot, which does not know its units
    check_units(reload_spectra(base), OTHER)
    (base / "snap_003.hdf5").unlink()
    again = reload_spectra(base)
    check_units(again, OTHER)
    check_same(again, spec)
    #Giving the same units is fine, but they cannot be changed.
    check_units(reload_spectra(base, units=OTHER), OTHER)
    with pytest.raises(ValueError, match="UnitLength_in_cm"):
        reload_spectra(base, units=DEFAULT)

def test_units_old_savefile(tmp_path):
    """Older savefiles do not have units, so get them from the snapshot or the user."""
    base = tmp_path / "snap"
    write_snapshot(base, OTHER)
    make_spectra(base).save_file()
    (savefile,) = base.glob("SPECTRA_003/*.hdf5")
    with h5py.File(savefile, 'a') as ff:
        for name in spectra.UNIT_NAMES:
            del ff["Header"].attrs[name]
    check_units(reload_spectra(base), OTHER)
    (base / "snap_003.hdf5").unlink()
    check_units(reload_spectra(base), DEFAULT)
    check_units(reload_spectra(base, units=OTHER), OTHER)

@pytest.mark.parametrize("units", [DEFAULT, OTHER])
def test_rho_dla(tmp_path, units):
    """rho_DLA should be the same density as omega_DLA, in 10^8 M_sun/Mpc^3"""
    write_snapshot(tmp_path / "snap", units)
    length = units.UnitLength_in_cm/DEFAULT.UnitLength_in_cm
    cofm = np.random.default_rng(5).uniform(0, BOX, (20, 3))/length
    spec = spectra.Spectra(3, str(tmp_path / "snap"), cofm, np.arange(20) % 3 + 1, res=None, nbins=50, reload_file=True, quiet=True)
    spec.colden[("H", 1)] = np.full((20, 50), 1e19)
    rho = spec.rho_DLA()
    #rho_crit is 2.775e11 h^2 M_sun / Mpc^3
    np.testing.assert_allclose(rho*1e8, spec.omega_abs()*2.775e11*0.7**2, rtol=1e-3)
    #Column density of 5e20 over the size of the box, by hand: comoving g/cm^2 / comoving cm, then to M_sun/Mpc^3.
    by_hand = 5e20*1.6735e-24/4**2/(BOX/1e3/0.7*3.0857e24)/1.989e33*3.0857e24**3/1e8
    np.testing.assert_allclose(rho, by_hand, rtol=2e-3)
