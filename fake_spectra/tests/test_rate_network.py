"""Tests for the rate network."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from fake_spectra import rate_network
from fake_spectra import ratenetworkspectra

def _exact_alphaHp():
    """For hydrogen recombination we have an exact answer from Ferland et al 1992 (http://adsabs.harvard.edu/abs/1992ApJ...387...95F).
    This function returns as an array these rates, for testing purposes."""
    #case B recombination rates for hydrogen from Ferland 92, final column of Table 1. For n >= 2.
    f92g2 = np.array([5.758e-11, 2.909e-11, 1.440e-11, 6.971e-12,3.282e-12, 1.489e-12, 6.43e-13, 2.588e-13, 9.456e-14, 3.069e-14, 8.793e-15, 2.245e-15, 5.190e-16, 1.107e-16, 2.221e-17, 4.267e-18, 7.960e-19, 1.457e-19,2.636e-20, 4.737e-21])
    #case B recombination rates for hydrogen from Ferland 92, second column of Table 1. For n == 1.
    f92n1 = np.array([9.258e-12, 5.206e-12, 2.927e-12, 1.646e-12, 9.246e-13, 5.184e-13, 2.890e-13, 1.582e-13, 8.255e-14, 3.882e-14, 1.545e-14, 5.058e-15, 1.383e-15, 3.276e-16, 7.006e-17, 1.398e-17, 2.665e-18, 4.940e-19, 9.001e-20, 1.623e-20])
    tt = 10**np.linspace(0.5, 10, 20)
    return (tt, f92g2+f92n1)

def testRecombRates():
    """Test the recombination rates"""
    (tt, recomb_exact) = _exact_alphaHp()
    recomb = rate_network.RecombRatesVerner96()
    assert np.all(np.abs(recomb.alphaHp(tt)/ recomb_exact-1.) < 1e-2)
    #Cen rates are not very accurate.
    recomb = rate_network.RecombRatesCen92()
    assert np.all(np.abs(recomb.alphaHp(tt[4:12])/ recomb_exact[4:12]-1.) < 0.5)

def testRateNetwork():
    """Simple tests for the rate network"""
    rates = rate_network.RateNetwork(redshift=2.)
    #Complete ionisation at low density
    assert np.abs(rates.get_equilib_ne(1e-6, 200.,helium=0.24) / (1e-6*0.76) - (1 + 2* 0.24/(1-0.24)/4)) < 3e-5
    assert np.abs(rates.get_equilib_ne(1e-6, 200.,helium=0.12) / (1e-6*0.88) - (1 + 2* 0.12/(1-0.12)/4)) < 3e-5
    assert np.abs(rates.get_equilib_ne(1e-5, 200.,helium=0.24) / (1e-5*0.76) - (1 + 2* 0.24/(1-0.24)/4)) < 3e-4
    assert np.abs(rates.get_equilib_ne(1e-4, 200.,helium=0.24) / (1e-4*0.76) - (1 + 2* 0.24/(1-0.24)/4)) < 2e-3

    assert 9500 < rates.get_temp(1e-4, 200.,helium=0.24) < 9510
    #Roughly prop to internal energy when ionised
    assert np.abs(rates.get_temp(1e-4, 400.,helium=0.24) / rates.get_temp(1e-4, 200.,helium=0.24) - 2.) < 1e-3
    #Neutral fraction prop to density.
    for dens in (1e-4, 1e-5, 1e-6):
        assert np.abs(rates.get_neutral_fraction(dens, 200.,helium=0.24) / dens - 0.3113) < 1e-3
    #Neutral (self-shielded) at high density:
    assert rates.get_neutral_fraction(1, 100.,helium=0.24) > 0.95
    assert 0.75 > rates.get_neutral_fraction(0.1, 100.,helium=0.24) > 0.735

    #Check self-shielding is working.
    rates2 = rate_network.RateNetwork(redshift=2., selfshield=False)
    assert rates2.get_neutral_fraction(1, 100.,helium=0.24) < 0.25
    assert rates2.get_neutral_fraction(0.1, 100.,helium=0.24) <0.05

    #Higher temp for same int. energy.
    assert 14500 < rates.get_temp(1, 200.,helium=0.24) < 14900

    #Check self-shielding is working.
    rates2 = rate_network.RateNetwork(redshift=2., selfshield=False)
    dens = np.logspace(-6,1,50)
    neuts = rates.get_neutral_fraction(dens, 100.)/(0.76*dens)
    neuts2 = rates2.get_neutral_fraction(dens, 100.)/(0.76*dens)
    ii = np.where(dens < 1e-4)
    assert np.all(np.abs(neuts[ii]/neuts2[ii] -1.) < 2e-2)
    ntests = 100
    for i in range(ntests):
        nH_bench = ((1.*i)/ntests-1e-6)
        for j in range(ntests):
            uu_bench = ((2.e5*j)/ntests + 200.)
            rates2.get_temp(nH_bench, uu_bench)

def test_heatingcooling_rate():
    """Test the cooling rate."""
    rates = rate_network.RateNetwork(redshift=0., recomb="Cen92", cool="KWH", selfshield=False)

    #Default values from sfr_eff.c translated to cgs.
    #In J/kg.
    egyhot = 2.10492e13/1e10
    dens = 5.45755

    # zero ionization at z=0.
    LambdaNet = rates.get_cooling_rate(dens, egyhot, photoheating=False)

    tcool = 1e10 * egyhot / LambdaNet

#     print("tcool = %g LambdaNet = %g" % (tcool, LambdaNet))
    assert abs(tcool / 2.07589e11 - 1) < 1e-3

    #Now check that we get the desired cooling rate with a UVB

    dens /= 100
    LambdaNet = rates.get_cooling_rate(dens, egyhot/10., photoheating=True)
#     print("LambdaNet = %g" % LambdaNet)
    assert abs(LambdaNet / 0.0406755 - 1) < 1e-3

    LambdaNet = rates.get_cooling_rate(dens/2.5, egyhot/10., photoheating=True)
    print("LambdaNet = %g" % LambdaNet)
    assert LambdaNet < 0
    # Check self-shielding affects the cooling rates
    ratesss = rate_network.RateNetwork(redshift=0., recomb="Cen92", cool="KWH", selfshield=True)
    LambdaNet = ratesss.get_cooling_rate(dens*1.5, egyhot/10., photoheating=True)
    print("LambdaNet = %g" % LambdaNet)
    assert LambdaNet > 0
    assert abs(LambdaNet/ 1.64834 - 1) < 1e-3

def test_compton_cooling():
    """In hot, very thin gas only Compton cooling matters. The rate per electron does not depend on density."""
    redshift = 3.
    helium = 0.24
    ienergy = 1e5
    #Electrons per gram for fully ionised gas
    ne_per_gram = (1 - helium/2) / 1.67262e-24
    tcmb = 2.7255*(1+redshift)
    for cool in ("KWH", "Sherwood", "Nyx"):
        rates = rate_network.RateNetwork(redshift=redshift, cool=cool)
        for dens in (1e-9, 1e-8):
            temp = rates.get_temp(dens, ienergy, helium=helium)
            #4 sigma_T a k_B / (m_e c) T_CMB^4 is 5.41e-36 for T_CMB = 2.7 K, as in KWH 96.
            expected = 5.41e-36 * (tcmb/2.7)**4 * (temp - tcmb) * ne_per_gram
            assert abs(rates.get_cooling_rate(dens, ienergy, helium=helium) / expected - 1) < 2e-3
        #Gas colder than the CMB is heated
        assert rates.cool.InverseCompton(tcmb/2, redshift) < 0

def testRateNetworkGas():
    """Test that the spline is working."""
    gasprop = ratenetworkspectra.RateNetworkGas(3, None, sf_neutral=False)
    dlim = (np.log(1e-6), np.log(3))
    elim = (np.log(20), np.log(3e6))
    randd = (dlim[1] - dlim[0]) * np.random.random(size=2000) + dlim[0]
    randi = (elim[1] - elim[0]) * np.random.random(size=2000) + elim[0]
    spl = gasprop._eval_interp(gasprop.lh0coef, randd, randi)
    rate = np.array([np.log(gasprop.rates.get_neutral_fraction(np.exp(dd), np.exp(ii))) for dd, ii in zip(randd, randi)])
    assert np.all(np.abs(spl - rate) < 1e-5)

def testInterpNodes():
    """The interpolation should reproduce the tabulated values exactly at the grid
    nodes. This pins down the padding offset and the order of the two axes."""
    gasprop = ratenetworkspectra.RateNetworkGas(3, None, sf_neutral=False)
    dgrid, egrid = np.meshgrid(gasprop.densgrid, gasprop.ienergygrid)
    nodes = gasprop._eval_interp(gasprop.lh0coef, dgrid.ravel(), egrid.ravel())
    assert np.all(np.abs(nodes - gasprop.lh0grid.ravel()) < 1e-10)

def testInterpEdges():
    """Check the interpolation is still accurate within a cell of the edge of the
    table, where it depends on the padding rather than on a boundary condition."""
    gasprop = ratenetworkspectra.RateNetworkGas(3, None, sf_neutral=False)
    dd, ii = gasprop.densgrid, gasprop.ienergygrid
    #Points within one grid cell of each of the four edges of the table.
    for (dlim, elim) in ((dd[[0, 1]], ii[[0, -1]]), (dd[[-2, -1]], ii[[0, -1]]),
                         (dd[[0, -1]], ii[[0, 1]]), (dd[[0, -1]], ii[[-2, -1]])):
        randd = np.random.uniform(dlim[0], dlim[1], size=100)
        randi = np.random.uniform(elim[0], elim[1], size=100)
        interp = gasprop._eval_interp(gasprop.lh0coef, randd, randi)
        rate = np.array([np.log(gasprop.rates.get_neutral_fraction(np.exp(dd_), np.exp(ii_))) for dd_, ii_ in zip(randd, randi)])
        assert np.all(np.abs(interp - rate) < 1e-5)

def testInterpParallel():
    """Check that interpolating on a thread pool gives the same answer as in serial."""
    gasprop = ratenetworkspectra.RateNetworkGas(3, None, sf_neutral=False)
    randd = np.random.uniform(gasprop.densgrid[0], gasprop.densgrid[-1], size=4*ratenetworkspectra.MINPARALLEL)
    randi = np.random.uniform(gasprop.ienergygrid[0], gasprop.ienergygrid[-1], size=4*ratenetworkspectra.MINPARALLEL)
    serial = gasprop._eval_interp(gasprop.lh0coef, randd, randi)
    with ThreadPoolExecutor(max_workers=4) as pool:
        gasprop.pool = pool
        parallel = gasprop._eval_interp(gasprop.lh0coef, randd, randi)
    assert np.all(serial == parallel)

def testInterpPrecision(monkeypatch):
    """Check that the neutral fraction and temperature are found in double precision."""
    build = ratenetworkspectra.RateNetworkGas.build_interp
    #A small table is quick to make, and this does not depend on its accuracy
    monkeypatch.setattr(ratenetworkspectra.RateNetworkGas, "build_interp",
                        lambda self, dlim, elim, tsz, dsz: build(self, dlim, elim, tsz=20, dsz=20))
    rng = np.random.default_rng(6)
    data = {"Density": 10**rng.uniform(-8, -6, 100), "InternalEnergy": 10**rng.uniform(2, 4, 100)}
    class FakeSnap:
        """Just enough of a snapshot"""
        def get_data(self, _, name, segment):
            """Get a data array"""
            _ = segment
            return np.array(data[name])
    gasprop = ratenetworkspectra.RateNetworkGas(3, FakeSnap(), sf_neutral=False)
    units = gasprop.units
    density = data["Density"]*(units.UnitDensity_in_cgs*gasprop.hubble**2/units.protonmass*4**3)
    np.testing.assert_allclose(gasprop.get_code_rhoH(0, 0), density, rtol=1e-14)
    ienergy = data["InternalEnergy"]*units.UnitInternalEnergy_in_cgs/1e10
    for (coef, func) in ((gasprop.lh0coef, gasprop.get_reproc_HI), (gasprop.tempcoef, gasprop.get_temp)):
        expected = np.exp(gasprop._eval_interp(coef, np.log(density), np.log(ienergy)))
        np.testing.assert_allclose(func(0, 0), expected, rtol=1e-12)
