"""Some utility functions for the spectra."""
import os
import numpy as np
import scipy.fft
from scipy.ndimage import gaussian_filter1d

def cpu_count():
    """The number of CPUs usable by this process.

    os.process_cpu_count is new in python 3.13 and os.sched_getaffinity is
    Linux-only, so fall back to the total CPU count where we have to."""
    try:
        return os.process_cpu_count() or 1
    except AttributeError:
        pass
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1

#Number of pixels in each chunk of spectra convolved by lorentzian_convolve. Small enough that a
#chunk stays in the cache and the temporary memory is small, large enough that each thread has enough to do.
CONVOLVE_PIXELS = 2**17

def lorentzian_convolve(tau, width, pool=None):
    """Convolve each row of tau with a periodic Lorentzian, in place.

    A Voigt profile is a Gaussian, whose width depends on the temperature, convolved with a Lorentzian whose
    width in velocity, gamma lambda / 4 pi, is a property of the line. So the Lorentzian is the same for every particle, and one
    convolution of the total gives the damping wings of all of them. The Fourier transform of a
    Lorentzian with half width w is exp(-|k| w), and the discrete transform sums over periodic images of the box.

    This needs the absorption to be resolved by the pixels: the wings of a line much narrower than a pixel
    oscillate between neighbouring pixels. Spectra._tau_subpixels chooses pixels small enough.
    Arguments:
        tau - array of shape (nspectra, nbins)
        width - half width at half maximum of the Lorentzian, in pixels.
        pool - ThreadPoolExecutor to convolve the chunks of spectra with. The default of None
               means the chunks are done one at a time, each with a parallel transform."""
    (nspec, nbins) = tau.shape
    lorentz = np.exp(-2*np.pi*width*scipy.fft.rfftfreq(nbins))
    nchunk = max(1, CONVOLVE_PIXELS//nbins)
    chunks = [tau[start:start+nchunk] for start in range(0, nspec, nchunk)]
    if pool is None or len(chunks) == 1:
        #Let the transform have the threads if we are not using them ourselves.
        for chunk in chunks:
            _convolve_chunk(chunk, lorentz, cpu_count())
    else:
        #Use list so that we wait for the chunks to finish, and see any exceptions.
        list(pool.map(lambda chunk: _convolve_chunk(chunk, lorentz, 1), chunks))

def _convolve_chunk(tau, lorentz, workers):
    """Multiply the Fourier transform of each row of tau by lorentz, in place. Everything in
    here releases the GIL, so chunks given to the thread pool really do run at the same time."""
    tauk = scipy.fft.rfft(tau, axis=1, workers=workers)
    tauk *= lorentz
    conv = scipy.fft.irfft(tauk, n=tau.shape[1], axis=1, workers=workers, overwrite_x=True)
    #Roundoff from a strong absorber may make an empty pixel slightly negative
    np.maximum(conv, 0, out=tau)

def res_corr(flux, dvbin, fwhm=8):
    """
        Real spectrographs have finite spectral resolution.
        Correct for this by smoothing the spectrum (the flux) by convolving with a Gaussian.
        The input spectrum is assumed to have infinite resolution, since we have used a spline
        to interpolate it first and/or we are converged.
        Strictly speaking we should rebin the spectrum after to have the same resolution
        as the observed pixel, but as long as the pixels are smaller than the FWHM of the
        spectrograph (which is the case as long as the observer is smart) we will be fine.
        args:
            flux - The input flux spectra
            dvbin - the width in km/s for the input flux
            fwhm - FWHM of the spectrograph in km/s. If this is zero, as it is for a
                   perfect spectrograph, the spectrum is returned unsmoothed.
    """
    # Convert FWHM input to internal units
    res = fwhm/dvbin
    #An infinite resolution spectrograph does no smoothing. Note gaussian_filter1d
    #would divide by zero for sigma = 0 and return a spectrum which is all NaN.
    if res <= 0:
        return np.copy(flux)
    #FWHM of a Gaussian is 2 \sqrt(2 ln 2) sigma
    sigma = res/(2*np.sqrt(2*np.log(2)))
    #Do filter in wrapping mode to avoid edge effects
    oflux = gaussian_filter1d(flux, sigma, axis=-1, mode='wrap')
    return oflux

def get_rolled_spectra(tau):
    """
    Cycle the array tau so that the peak is at the middle.
    Returns (roll - the index the array was rolled by, tau_out - the rolled array)
    """
    (roll, tau_out) = zip(*[_roll_one_spectra(tau_l) for tau_l in tau])
    assert np.all(np.shape(roll) == np.shape(tau[:,0]))
    assert np.all(np.shape(tau_out) == np.shape(tau))
    return (np.array(roll), np.array(tau_out))

def _roll_one_spectra(tau_l):
    """Roll a single spectrum so the peak is in the middle."""
    max_t = np.max(tau_l)
    ind_m = np.where(tau_l == max_t)[0][0]
    tau_out = np.roll(tau_l, int(np.size(tau_l)/2)- ind_m)
    roll = int(np.size(tau_l)/2) - ind_m
    return roll, tau_out
