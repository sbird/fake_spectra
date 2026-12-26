"""Module to test the flux statistics computation"""

import contextlib
from concurrent.futures import ThreadPoolExecutor
import math
import signal
import numpy as np
import pytest

from fake_spectra import fluxstatistics as stat
from fake_spectra import spectra
from fake_spectra import voigtfit

class _Hang(Exception):
    """Raised by the alarm handler when mean_flux does not come back. Deliberately
    not an AssertionError, so that _assert_rejects_nan cannot mistake a hang for
    the assertion it is looking for."""

def _alarm(_signum, _frame):
    """Turn a hang into a failure"""
    raise _Hang("mean_flux did not return")

@contextlib.contextmanager
def _no_hang(seconds=30):
    """Fail rather than hang if the code inside does not finish."""
    if hasattr(signal, "SIGALRM"):
        signal.signal(signal.SIGALRM, _alarm)
        signal.alarm(seconds)
    try:
        yield
    finally:
        if hasattr(signal, "SIGALRM"):
            signal.alarm(0)

def _assert_rejects_nan(*args, **kwargs):
    """mean_flux must come back rather than iterating forever, and having come
    back it must refuse the NaN scale factor instead of returning it."""
    try:
        scale = stat.mean_flux(*args, **kwargs)
    except AssertionError:
        return
    raise AssertionError("mean_flux returned %s instead of rejecting the nan" % scale)

def testMeanFlux():
    """Test that we scale for the mean flux correctly"""
    tol = 1e-4
    nn = np.arange(1,101)
    #Use log x so that the mean flux is x^(-n) and stat.mean_flux returns n.
    tau = np.log(nn)
    mf = np.mean(np.exp(-tau))
    assert abs(stat.mean_flux(tau, mf,tol) - 1) < tol
    mf2 = np.mean(nn**(-2.))
    assert abs(stat.mean_flux(tau, mf2,tol) - 2) < tol
    mf3 = np.mean(nn**(-0.5))
    assert abs(stat.mean_flux(tau, mf3,tol) - 0.5) < tol

def testMeanFluxNan():
    """A nan optical depth must not send the Newton-Raphson iteration round
    forever waiting for a nan to converge. It cannot be scaled to a mean flux
    either, so mean_flux asserts rather than handing back the nan: all that is
    required here is that control comes back one way or the other."""
    tol = 1e-4
    nn = np.arange(1,101,dtype=np.double)
    tau = np.log(nn)
    #As in testMeanFlux, the mean flux is x^(-n) and mean_flux returns n.
    mf2 = np.mean(nn**(-2.))
    big = np.tile(tau, 20000)
    with _no_hang():
        #A few nans among otherwise good optical depths
        _assert_rejects_nan(np.concatenate([tau, np.nan*np.ones(50)]), mf2, tol)
        #Including on the threaded path, where the nans are not all in one chunk
        _assert_rejects_nan(np.concatenate([big, np.nan*np.ones(1000)]), mf2, tol)
        #Nothing but nans
        _assert_rejects_nan(np.nan*np.ones(10), 0.7)
        #An infinite optical depth absorbs everything but says nothing about how
        #to scale, and the 0 * inf it makes is a nan. numpy rightly complains
        #about that, so quieten it here.
        with np.errstate(invalid='ignore'):
            _assert_rejects_nan(np.array([np.inf, 1., 2.]), 0.7)
        #An empty array has no nan in it and still returns.
        assert stat.mean_flux(np.array([]), 0.7) == 0
        #Good data is unaffected, on both the serial and the threaded path.
        assert abs(stat.mean_flux(tau, mf2, tol) - 2) < tol
        assert abs(stat.mean_flux(big, mf2, tol) - 2) < tol

def testMeanFluxNoSolution():
    """If no scaling gives the desired mean flux, we should say so instead of iterating forever,
    or returning a scaling which does not work."""
    ones = np.ones(50)
    with _no_hang():
        for (tau, desired) in ((np.zeros(10), 0.7), #Nothing to scale
                               (np.concatenate([0*ones, ones]), 0.3), #Half the pixels have no absorption
                               (np.concatenate([-ones[:5], ones]), 0.02), #Scaling makes the negative pixels brighter
                               (np.array([-0.9]*6 + [0.01]*94), 0.7)):
            with pytest.raises(ValueError, match="No scaling"):
                stat.mean_flux(tau, desired)

def testMeanFluxRange():
    """Check that we converge for optical depths with a very wide range, or which are all saturated."""
    rng = np.random.default_rng(4)
    with _no_hang():
        for desired in (0.01, 0.3, 0.7, 0.95):
            for tau in (np.full(10, 1e4), np.full(10, 1e-4), np.exp(5*rng.normal(size=10000)), np.exp(8*rng.normal(size=10000))):
                scale = stat.mean_flux(tau, desired)
                np.testing.assert_allclose(np.mean(np.exp(-scale*tau)), desired, atol=1e-5)

def _trough_spectra():
    """Spectra with a weak forest, and a saturated trough in the first of them."""
    spec = spectra.Spectra.__new__(spectra.Spectra)
    (spec.nbins, spec.vmax, spec.box, spec.velfac, spec.atime, spec.pool) = (400, 2000., 2000., 1., 0.25, None)
    vel = np.linspace(0, spec.vmax, spec.nbins)
    tau = np.array([0.3*(1 + np.sin(2*np.pi*vel/(200.+10*ii))) for ii in range(4)])
    tau[0, (vel > 700) & (vel < 1300)] = 1000
    spec.get_tau = lambda *_: np.array(tau)
    return spec

def testRenormalizeFlux():
    """Sections where noise makes the flux negative everywhere should not become bright."""
    spec = _trough_spectra()
    flux = np.full((2, spec.nbins), 0.5)
    flux[0, :] = -np.linspace(0.01, 0.04, spec.nbins)
    flux[1, :] = np.linspace(-0.1, 0.5, spec.nbins)
    sections = spec.renormalize_flux(flux, spec.box/4)
    assert np.shape(sections)[0] == 8
    assert np.max(sections) == 1
    #Alternate sections are from the first sightline
    assert np.all(sections[::2] == 0)
    np.testing.assert_allclose(np.max(sections[1::2], axis=1), 1)
    #The sign of the flux is kept
    assert np.all(sections[1][:30] < 0)
    #Flux which is exactly zero
    with np.errstate(all="raise"):
        assert np.all(spec.renormalize_flux(np.zeros((2, spec.nbins)), spec.box/4) == 0)

@pytest.mark.parametrize("func", ["get_mean_flux", "get_flux_pdf", "get_flux_power_1D"])
def testTauThreshKeepsTau(func):
    """Masking strong absorbers should not change the stored optical depths, or any later results."""
    spec = spectra.Spectra.__new__(spectra.Spectra)
    (spec.nbins, spec.vmax, spec.dvbin, spec.spec_res, spec.pool) = (1000, 5000., 5., 0, None)
    vel = np.arange(spec.nbins)*spec.dvbin
    tau = np.array([0.3*(1 + np.sin(2*np.pi*vel/(200.+10*ii))) for ii in range(4)])
    #A DLA in one spectrum
    hcd = voigtfit.HCDProfiles(spec.nbins, spec.dvbin)
    tau[1] += np.roll(1e7*hcd.voigt_shape/np.max(hcd.voigt_shape), 70)
    tau = tau.astype(np.float32)
    assert np.max(tau) > 1e6
    stored = np.array(tau)
    (spec.tau, spec._saved_tau) = ({("H", 1, 1215): stored}, {})
    rescales = ({},) if func == "get_mean_flux" else ({}, {"mean_flux_desired": 0.6})
    for rescale in rescales:
        before = getattr(spec, func)(**rescale)
        masked = getattr(spec, func)(tau_thresh=1e6, **rescale)
        np.testing.assert_array_equal(stored, tau)
        #The masking did something, and it is the same the second time.
        assert not np.allclose(np.array(masked), np.array(before))
        np.testing.assert_array_equal(getattr(spec, func)(tau_thresh=1e6, **rescale), masked)
        np.testing.assert_array_equal(getattr(spec, func)(**rescale), before)

def testSplineFit():
    """Check that the spline fit works for noisy spectra, and is closer to the true flux than they are."""
    spec = spectra.Spectra.__new__(spectra.Spectra)
    #Pixel widths such that the smallest segment allowed is two or more pixels.
    for (nbins, vmax) in ((400, 2000.), (401, 2000.), (500, 2000.), (333, 1000.), (250, 2000.)):
        (spec.nbins, spec.vmax) = (nbins, vmax)
        vel = np.linspace(0, vmax, nbins)
        true = np.exp(-0.3*(1 + np.sin(2*np.pi*vel/250.)))
        rng = np.random.default_rng(nbins)
        noisy = true + rng.normal(0, 0.05, (40, nbins))
        fit = spec.spline_fit(noisy)
        assert np.shape(fit) == np.shape(noisy)
        assert np.std(fit - true) < 0.75*np.std(noisy - true)

def testCurvatureNoise():
    """Check that get_curvature finishes when there are saturated sections in noisy spectra."""
    spec = _trough_spectra()
    section_size = 50.
    #Check that this does have sections which are negative everywhere
    noisy = spec.add_noise(np.full(4, 20.), np.exp(-spec.get_tau()))[0]
    sections = spec.renormalize_flux(spec.spline_fit(noisy), section_size)
    assert np.sum(np.all(sections == 0, axis=1)) > 0
    with _no_hang():
        curvature = spec.get_curvature("H", 1, 1215, section_size=section_size, snr_input=np.full(4, 20.))
        clean = spec.get_curvature("H", 1, 1215, section_size=section_size)
    for curv in (curvature, clean):
        assert np.all(np.isfinite(curv)) and np.all(curv > 0)
        #The saturated sections are left out
        assert 0.5*len(sections) < np.size(curv) < len(sections)

def testCalcPdf():
    """Test that we calculate the pdf of the flux correctly"""
    nn = np.arange(1,101,dtype=np.double)
    tau = np.log(nn)
    (bins,hist) = stat.flux_pdf(tau, 20)
    print(bins)
    assert bins[0] == 0.+1/40.
    assert bins[-1] == 1.-1./40.
    assert np.min(hist) == 0.
    assert np.max(hist) > 1.
    print(hist)
    expected = np.array([ 16. ,   2.2,   0.6,   0.2,   0.2,   0.2,   0.2,   0. ,   0. , 0. ,   0.2,   0. ,   0. ,   0. ,   0. ,   0. ,   0. ,   0. , 0. ,   0.2])
    assert np.abs(np.sum(expected) - np.sum(hist)) < 1e-3
    #One of the points moves around from bin 1 to bin 2, depending on roundoff.
    assert np.all(np.abs(hist[3:] - expected[3:]) < 1e-3)
    assert np.abs(hist[0] - expected[0]) < 1e-2

def _sine_tau(npix, freq, amp, phase=0.):
    """Optical depths whose flux is exactly 1 + amp*sin(2 pi freq x), so that
    the mean flux is one and the flux variation d_F is a pure sine wave of
    known amplitude. freq must be a whole number of cycles across the box."""
    xx = np.arange(npix)/npix
    return -np.log1p(amp*np.sin(2*math.pi*(freq*xx + phase)))

def _parseval_sum(power, npix):
    """Sum a flux power spectrum over every DFT mode. The rfft drops the
    negative frequencies, which duplicate all but k=0 and, for an even number
    of pixels, the Nyquist mode."""
    total = 2*np.sum(power) - power[0]
    if npix % 2 == 0:
        total -= power[-1]
    return total

def testFluxPowerSine():
    """A flux variation which is a pure sine wave puts all the power in one
    bin, with an amplitude we know analytically."""
    amp = 0.4
    freq = 50
    #Check both even and odd binning
    for npix in (200, 201):
        taus = np.vstack([_sine_tau(npix, freq, amp),]*10)
        bins, power = stat.flux_power(taus, vmax=1., spec_res=0)
        assert np.shape(power) == (npix//2+1,)
        #A sine of amplitude a has power a^2/4 in its own bin and nothing anywhere else.
        assert np.argmax(power) == freq
        assert abs(power[freq] - amp**2/4) < 1e-12
        #The bins must line up with the power: the peak is at the frequency we
        #put in, in the 2 pi k / vmax convention flux_power returns.
        assert np.shape(bins) == np.shape(power)
        assert abs(bins[freq] - 2*math.pi*freq) < 1e-10
        assert bins[0] == 0.
        assert np.max(np.abs(np.delete(power, freq))) < 1e-20
        #Every sightline has the mean flux, so there is nothing in the k=0 mode.
        assert power[0] < 1e-20
        #vmax just sets the units
        _, power2 = stat.flux_power(taus, vmax=7., spec_res=0)
        assert np.all(np.abs(power2 - 7*power) < 1e-12)

def testFluxPowerParseval():
    """Check the normalisation: summed over modes the power is the variance
    of the flux variation."""
    rng = np.random.default_rng(23)
    for npix in (200, 201):
        taus = np.abs(rng.standard_normal((5, npix)))
        _, power = stat.flux_power(taus, vmax=1., spec_res=0)
        flux = np.exp(-taus)
        dflux = flux/np.mean(flux) - 1.
        assert abs(_parseval_sum(power, npix) - np.mean(dflux**2)) < 1e-14

def testFluxPowerMean():
    """Check that we take the mean of the power over sightlines. Each sine has
    the same mean flux, so they can be averaged without renormalising."""
    npix = 200
    tau1 = _sine_tau(npix, 50, 0.4)
    tau2 = _sine_tau(npix, 20, 0.25)
    _, p1 = stat.flux_power(np.vstack([tau1,]), vmax=1., spec_res=0)
    _, p2 = stat.flux_power(np.vstack([tau2,]), vmax=1., spec_res=0)
    _, both = stat.flux_power(np.vstack([tau1, tau2]), vmax=1., spec_res=0)
    assert np.all(np.abs(both - (p1+p2)/2) < 1e-14)
    #More sightlines than the batch loop has batches, with random phases
    rng = np.random.default_rng(5)
    taus = np.vstack([_sine_tau(npix, 50, 0.4, phase=pp) for pp in rng.random(25)])
    _, many = stat.flux_power(taus, vmax=1., spec_res=0)
    #The power does not care about the phase, so this is the single sightline answer
    assert np.all(np.abs(many - p1) < 1e-12)

def testFluxPowerWindow():
    """Check that the window function is divided out of the power"""
    npix = 200
    taus = np.vstack([_sine_tau(npix, 50, 0.4),]*10)
    bins, wind_power = stat.flux_power(taus, vmax=1., spec_res=0.01, window=True)
    _, power = stat.flux_power(taus, vmax=1., spec_res=0.01, window=False)
    wind = stat._window_function(bins, R=0.01, dv=1./npix)
    assert np.all(np.abs(wind_power*wind**2 - power) < 1e-12)

def testFluxPowerRescaled():
    """Check the power of optical depths rescaled to a desired mean flux."""
    rng = np.random.default_rng(24)
    mean_flux_desired = 0.3
    for npix in (200, 201):
        taus = np.abs(rng.standard_normal((5, npix)))
        _, power = stat.flux_power(taus, vmax=1., spec_res=0, mean_flux_desired=mean_flux_desired)
        scale = stat.mean_flux(taus, mean_flux_desired)
        flux = np.exp(-scale*taus)
        assert abs(np.mean(flux) - mean_flux_desired) < 1e-5*mean_flux_desired
        dflux = flux/mean_flux_desired - 1.
        assert abs(_parseval_sum(power, npix) - np.mean(dflux**2)) < 1e-12
        #Rescaling changed the answer
        _, unscaled = stat.flux_power(taus, vmax=1., spec_res=0)
        assert not np.allclose(power, unscaled)

def _linear_flux(nt, npix, beta, rng):
    """Optical depths on a grid of sightlines, where the power spectrum of the flux is proportional to (1 + beta mu^2)^2."""
    kk = np.meshgrid(np.fft.fftfreq(nt, 1/nt), np.fft.fftfreq(nt, 1/nt), np.fft.rfftfreq(npix, 1/npix), indexing='ij')
    k2 = kk[0]**2 + kk[1]**2 + kk[2]**2
    k2[0, 0, 0] = 1
    #Leave out small scales, which the grid cannot resolve.
    modes = np.fft.rfftn(rng.normal(size=(nt, nt, npix)))*(1 + beta*kk[2]**2/k2)*(k2 < (nt/3)**2)
    modes[0, 0, 0] = 0
    delta = np.fft.irfftn(modes, s=(nt, nt, npix), axes=(0, 1, 2))
    return -np.log(0.7*(1 + 0.05*delta/np.std(delta))).reshape(nt*nt, npix)

#Check both with and without interpolation onto a cube
@pytest.mark.parametrize("npix", [32, 64])
def testFluxPower3D(npix):
    """Check that the angle to the line of sight is right in the 3D flux power spectrum,
    for grids of sightlines along each of the three axes."""
    pytest.importorskip("nbodykit")
    (nt, beta, box) = (32, 1.5, 100.)
    rng = np.random.default_rng(1)
    tau = np.concatenate([_linear_flux(nt, npix, beta, rng) for _ in range(3)])
    #The default communicator should work
    (kk, mu, power) = stat.flux_power_3d(None, tau, box, Nmu=10)
    #The bins are from -1 to 1, but only those with mu > 0 are used: the others are nan.
    (kk, mu, power) = (kk[:, 5:], mu[:, 5:], np.real(power[:, 5:]))
    #Scales with many modes which are well resolved
    ind = np.where((kk[:, 2] > 2*np.pi/box*5) & (kk[:, 2] < 2*np.pi/box*10))[0]
    assert np.size(ind) > 3
    (mu, power) = (np.mean(mu[ind], axis=0), np.mean(power[ind], axis=0))
    assert np.all(np.isfinite(mu)) and np.all(np.isfinite(power))
    expected = (1 + beta*mu**2)**2
    np.testing.assert_allclose(power/np.mean(power), expected/np.mean(expected), rtol=0.15)

def test_mean_flux_unscaled():
    """The mean flux in blocks should be the same as all at once, with and without a mask, up to single precision rounding"""
    tau = np.random.default_rng(2).exponential(0.5, (3, stat._MF_BLOCK+1001)).astype(np.float32)
    mask = np.zeros_like(tau, dtype=bool)
    mask[1, 5:2000] = True
    for pool in (None, ThreadPoolExecutor(2)):
        np.testing.assert_allclose(stat.mean_flux_unscaled(tau, pool=pool), np.mean(np.exp(-tau.astype(np.float64))), rtol=1e-6)
        np.testing.assert_allclose(stat.mean_flux_unscaled(tau, mask=mask, pool=pool), np.mean(np.exp(-tau[~mask].astype(np.float64))), rtol=1e-6)
