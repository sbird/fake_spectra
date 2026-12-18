# -*- coding: utf-8 -*-
"""Module to compute flux statistics from spectra:
the power spectrum, the pdf and to normalise to a mean tau.
Useful for lyman alpha forest work."""

import contextlib
import math
import numpy as np
import scipy.fft
from datetime import datetime

# You need `nbodykit` only if you want to compute the 3D power spectrum with `flux_power_3d`
try :
    from nbodykit.lab import FFTPower
    from nbodykit.source.catalog import ArrayCatalog
    from nbodykit.source.mesh import ArrayMesh
    from nbodykit import setup_logging
    from nbodykit import CurrentMPIComm
except ImportError:
    pass

def obs_mean_tau(redshift):
    """The mean flux from 0711.1862: effective optical depth is (0.0023±0.0007) (1+z)^(3.65±0.21)
    Todo: check for updated values."""
    return 0.0023*(1.0+redshift)**3.65

#Optical depths are turned into flux one block of this many pixels at a time,
#so that the scratch space needed does not grow with the size of the input.
#Small enough that a block stays in cache, large enough that the python
#overhead of a block is irrelevant.
_MF_BLOCK = 1 << 19
#An array of optical depths smaller than this is not worth splitting up.
_FP_MINTHREAD = 1 << 20

def _mean_flux_sums(block, scale):
    """Partial sums of exp(-scale*tau) and tau*exp(-scale*tau) over one block of tau.
    Masked pixels are zeroed, so that they contribute to neither sum.
    The numpy ufuncs release the GIL, so blocks are summed in parallel."""
    (tau, mask) = block
    flux = np.multiply(tau, -scale)
    np.exp(flux, out=flux)
    if mask is not None:
        flux[mask] = 0
    mean_flux = np.sum(flux, dtype=np.float64)
    np.multiply(flux, tau, out=flux)
    return mean_flux, np.sum(flux, dtype=np.float64)

def _blocks(tau, mask):
    """Split the optical depths, and the mask if there is one, into blocks of _MF_BLOCK pixels."""
    tau = np.ravel(tau)
    if mask is not None:
        mask = np.ravel(mask)
    bounds = list(range(0, np.size(tau), _MF_BLOCK)) + [np.size(tau)]
    return [(tau[ss:ee], None if mask is None else mask[ss:ee]) for (ss, ee) in zip(bounds[:-1], bounds[1:])]

def _flux_sum(block):
    """Sum of exp(-tau) over the unmasked pixels of one block of tau."""
    (tau, mask) = block
    flux = np.negative(tau)
    np.exp(flux, out=flux)
    if mask is not None:
        flux[mask] = 0
    return np.sum(flux, dtype=np.float64)

def mean_flux_unscaled(tau, mask=None, pool=None):
    """The mean flux, exp(-tau), over the pixels which are not masked.
    This is done in blocks, so that it needs little memory.
    Arguments:
        tau - optical depths
        mask - boolean array shaped like tau. True pixels are left out of the mean.
        pool - ThreadPoolExecutor to sum the blocks with. The default of None means the sums are done in serial."""
    blocks = _blocks(tau, mask)
    if pool is None or len(blocks) == 1:
        sums = [_flux_sum(bb) for bb in blocks]
    else:
        sums = list(pool.map(_flux_sum, blocks))
    nbins = np.size(tau) - (0 if mask is None else np.count_nonzero(mask))
    return math.fsum(sums) / nbins

def mean_flux(tau, mean_flux_desired, tol = 1e-6, pool=None, mask=None):
    """Scale the optical depths by a constant value until we get the observed mean flux.
    ie, we want F_obs = bar{F} = < e^-tau >
    Solves iteratively using Newton-Raphson.
    This is safe because the exponential function is so well-behaved, as long as there is a solution.
    There may not be one if some optical depths are negative, or if so many are zero
    that the mean flux is always larger than desired. If so this raises a ValueError.
    Arguments:
        tau - optical depths to scale
        mean_flux_desired - mean flux desired
        tol - tolerance within which to hit mean flux
        pool - ThreadPoolExecutor to sum the blocks with. The default of None
               means the sums are done in serial.
        mask - boolean array shaped like tau. True pixels are left out of the mean,
               which saves compressing the array before calling this.
    returns:
        scaling factor for tau."""
    nbins = np.size(tau)
    if mask is not None:
        nbins -= np.count_nonzero(mask)
    if nbins == 0:
        return 0
    blocks = _blocks(tau, mask)
    if len(blocks) == 1:
        pool = None
    newscale = 1.
    #Most iterations to allow when finding the mean flux. Optical depths with a
    #very large range can need a few tens, so reaching this means there is no solution.
    for _ in range(1000):
        scale = newscale
        if pool is None:
            sums = [_mean_flux_sums(bb, scale) for bb in blocks]
        else:
            sums = list(pool.map(_mean_flux_sums, blocks, [scale]*len(blocks)))
        flux = math.fsum([ss[0] for ss in sums])
        tau_flux = math.fsum([ss[1] for ss in sums])
        excess = flux - mean_flux_desired * nbins
        if tau_flux != 0:
            #Newton-Raphson
            newscale = scale + excess/tau_flux
        elif excess < 0:
            #Everything is absorbed, so the scale is much too large. Start again from a small one.
            newscale = 0
        else:
            #Changing the scale does nothing
            break
        #We don't want the absorption to change sign and become emission;
        #0 is too far.
        if newscale <= 0:
            newscale = 1e-10
        #Stop once the scale has converged. Written like this so that
        #if there is a NaN in the data, the condition will be true and we will exit.
        if not abs(newscale - scale) > tol * newscale:
            assert not np.isnan(newscale)
            #We may have stopped at the smallest scale allowed, or at infinity,
            #instead of at the solution.
            if abs(excess) > 10 * tol * nbins:
                break
            return newscale
    raise ValueError("No scaling of the optical depths gives a mean flux of %g (smallest optical depth: %g)" % (mean_flux_desired, np.min(tau)))

def _batch_pdf(tau_batch, scale, bins):
    """Histogram counts of the flux for one batch of optical depths. The
    exponential and most of the histogram release the GIL, so batches given to
    the thread pool run at the same time."""
    flux = np.exp(-scale * tau_batch)
    (counts, _) = np.histogram(flux, bins=bins)
    return counts

def flux_pdf(tau, nbins=20, mean_flux_desired=None, pool=None):
    """Compute the flux pdf, a normalised histogram of the flux, exp(-tau)
        Arguments:
            tau - optical depths
            nbins - number of bins of the histogram
            mean_flux_desired - if set, the optical depths are rescaled to it
            pool - ThreadPoolExecutor to count the batches with. The default of
                   None means the histogram is computed in serial.
        Returns:
            cbins - centre of each flux bin
            fpdf - normalised histogram of the flux"""
    scale = 1.
    if mean_flux_desired is not None:
        scale = mean_flux(tau, mean_flux_desired, pool=pool)
    bins = np.arange(nbins+1)/(1.*nbins)
    tau = np.ravel(tau)
    ntau = np.size(tau)
    # count in batches, purely for computational efficiency
    nbatch = 10
    if ntau < _FP_MINTHREAD:
        #Not worth threading, nor splitting up: this is what it used to do.
        pool = None
        nbatch = 1
    bounds = [(i*ntau//nbatch, min((i+1)*ntau//nbatch, ntau)) for i in range(nbatch)]
    if pool is None:
        parts = [_batch_pdf(tau[ss:ee], scale, bins) for (ss, ee) in bounds]
    else:
        parts = list(pool.map(lambda bb: _batch_pdf(tau[bb[0]:bb[1]], scale, bins), bounds))
    counts = np.sum(parts, axis=0)
    #Normalise to a probability density, exactly as np.histogram(density=True)
    #does: by the bin width and the number of samples which landed in a bin.
    fpdf = counts/np.diff(bins)/np.sum(counts)
    cbins = (bins[1:] + bins[:-1])/2.
    return cbins, fpdf

def _window_function(k, *, R, dv):
    """The window function corresponding to the spectra response of the spectrograph.
    R is the spectrograph resolution.
    dv is the pixel width of the spectrograph.
    Default values for BOSS are:
        dv = 69, R = 60 at 5000 A and R = 80 at 4300 A."""
    #FWHM of a Gaussian is 2 \sqrt(2 ln 2) sigma
    sigma = R/(2*np.sqrt(2*np.log(2)))
    return np.exp(-0.5 * (k * sigma)**2) * np.sinc(k * dv/2/math.pi)

def _batch_power(tau_batch, scale, workers):
    """Summed flux power, and the k=0 Fourier mode of each sightline, for one
    batch of sightlines. Everything in here releases the GIL, so batches given
    to the thread pool really do run at the same time."""
    flux = np.exp(-scale*tau_batch)
    # Calculate flux power for each spectrum in turn.
    # scipy's fft threads over the transforms, np.fft does not.
    rfftd = scipy.fft.rfft(flux, axis=1, workers=workers, overwrite_x=True)
    return np.sum(np.abs(rfftd)**2, axis=0), np.array(rfftd[:, 0].real)

def flux_power(tau, vmax, spec_res = 8, mean_flux_desired=None, window=False, pool=None):
    """Get the power spectrum of (variations in) the flux along the line of sight.
        This is: P_F(k_F) = <d_F d_F>
                 d_F = e^-tau / mean(e^-tau) - 1
        If mean_flux_desired is set, the spectral optical depths will be rescaled
        to match the desired mean flux.
        We compute the power spectrum along each sightline and then average the result.
        Arguments:
            tau - optical depths. Shape is (NumLos, npix)
            mean_flux_desired - Mean flux to rescale to.
	    vmax - velocity scale corresponding to maximal length of the sightline.
            pool - ThreadPoolExecutor to transform the batches of sightlines
                   with. The default of None means the power is computed in
                   serial, letting the transform itself use the threads.
        Returns:
            flux_power - flux power spectrum in km/s. Shape is (npix)
            bins - the frequency space bins of the power spectrum, in s/km.
    """
    scale = 1.
    if mean_flux_desired is not None:
        scale = mean_flux(tau, mean_flux_desired, pool=pool)
        #print("rescaled: ",scale,"frac: ",np.sum(tau>1)/np.sum(tau>0))
    (nspec, npix) = np.shape(tau)
    mean_flux_power = np.zeros(npix//2+1, dtype=np.float64)
    #The k=0 mode of each sightline is the flux summed over pixels, which is
    #all we need to get the mean flux: no separate pass over tau required.
    kzero = np.empty(nspec, dtype=np.float64)
    # compute in batches, purely for computational efficiency
    bounds = [(i*nspec//10, min((i+1)*nspec//10, nspec)) for i in range(10)]
    if nspec*npix < _FP_MINTHREAD:
        pool = None
    if pool is None:
        #Let the transform have the threads if we are not using them ourselves.
        parts = [_batch_power(tau[ss:ee], scale, -1) for (ss, ee) in bounds]
    else:
        parts = list(pool.map(lambda bb: _batch_power(tau[bb[0]:bb[1]], scale, 1), bounds))
    for (ss, ee), (power, kzchunk) in zip(bounds, parts):
        mean_flux_power += power
        kzero[ss:ee] = kzchunk
    if mean_flux_desired is None:
        mean_flux_desired = np.sum(kzero)/(nspec*npix)
    #We want the power of d_F = F/mean(F) - 1. The FFT is linear, so dividing
    #by the mean flux just rescales every mode and subtracting one shifts k=0
    #alone: both can be applied to the summed power. The npix**2 normalises
    #the FFT so it is independent of input size, and vmax converts the units.
    mean_flux_power *= vmax/(npix**2 * nspec * mean_flux_desired**2)
    mean_flux_power[0] = vmax*np.sum((kzero/mean_flux_desired - npix)**2)/(npix**2 * nspec)
    mean_flux_power = mean_flux_power.astype(tau.dtype)
    assert np.shape(mean_flux_power) == (npix//2+1,)
    kf = _flux_power_bins(vmax, npix)
    #Divide out the window function
    if window and spec_res > 0:
        mean_flux_power /= _window_function(kf, R=spec_res, dv=vmax/npix)**2
    return kf,mean_flux_power

def _3d_powerspectrum(dflux_mesh, boxsize, los, dk=None, Nmu=10):
    """Compute the 3D power spectrum of the input using nbodykit
    Parameters:
    dfux_mesh - 3D array of flux variations, type is `mesh` in `nbodykit`
    boxsize - size of the box in units of interest (eg, comoving cMpc/h),
                the units of the 3d power spectrum, i.e. P(k,mu), will be in these units
    los - line of sight direction, i.e. [0,0,1] for z-axis
    dk - bin width in k
    Nmu - number of mu bins
    Returns:
    power - a dictionary with the p(k,mu) and the k and mu bins, keys:['power','k','mu']
    """
    power = FFTPower(dflux_mesh, BoxSize=boxsize,
                     mode='2d', los= los, dk=dk,
                     Nmu=Nmu)
    return power.power

def flux_power_3d(comm_nbodykit, tau, boxsize, mean_flux_desired=None, dk=None, Nmu=10, quiet=True):
    """Get the power spectrum of (variations in) the flux in 3D which is binned in (k,mu).
        This is: P_3D(k) = <d_F d_F>
                 d_F = e^-tau / mean(e^-tau) - 1
                 Then we bin P_3D(k) in k and mu.
        If mean_flux_desired is set, the spectral optical depths will be rescaled
        to match the desired mean flux.
        We compute the power spectrum along each sightline and then average the result.
        Arguments:
        comm_nbodykit: MPI communicator for nbodykit, I prefer to have one communicator for each process, i.e.
                        turning off parallel processing in nbodykit cause it is already fast enough.
                        You can set it as None if parallelism is not a concern to you.
            tau - optical depths. Shape is (NumLos, npix)
            mean_flux_desired - Mean flux to rescale to.
        boxsize - size of the box in units of interest (eg, comoving cMpc/h),
                the units of the 3d power spectrum, i.e. P(k,mu), will be in these units
        Returns:
            k, mu - the k and mu bins of the power spectrum
            flux_power - flux power spectrum in `boxsize` units
            Note: The first row corresponds to k=0, so you can remove it later
    """
    #If None, use the default nbodykit communicator.
    with CurrentMPIComm.enter(comm_nbodykit) if comm_nbodykit is not None else contextlib.nullcontext():
        scale = 1.
        if mean_flux_desired is not None:
            scale = mean_flux(tau, mean_flux_desired)
            print(f"rescaled: {scale}, mean_flux_desired = {mean_flux_desired}")
        else:
            mean_flux_desired = np.mean(np.exp(-tau))
        (nspec, npix) = np.shape(tau)
        nt = np.sqrt(nspec/3).astype(int)
        x, y, z = np.meshgrid(np.arange(nt), np.arange(nt), np.arange(npix), indexing='ij')
        x = x*boxsize/nt
        y = y*boxsize/nt
        z = z*boxsize/npix
        print(f'original dimenstions {(nt, nt, npix)}', flush=True)
        coords = np.vstack((x.ravel(), y.ravel(), z.ravel())).T
        for i in range(3):
            end = min((i+1)*nspec//3, nspec)
            # Turn on nbodkit's loging
            setup_logging('debug')
            # No interpolation is needed if the data is already on a uniform cube
            if npix == nt:
                mesh = ArrayMesh((np.exp(-scale * tau[i*nspec//3:end])/mean_flux_desired -1 ).reshape((nt, nt, npix)), BoxSize=boxsize)
                mesh = mesh.compute(Nmesh=(nt,nt,nt))
            # Otherwise, do TSC interpoaltion to match the transverse resolution
            else:
                print(f'Interpolating the spectra along the perp direction | {datetime.now()}', flush=True)
                cat = ArrayCatalog({'Position': coords, 'df': np.exp(-scale * tau[i*nspec//3:end].ravel()) / mean_flux_desired - 1})
                mesh = cat.to_mesh(Nmesh=[nt, nt, nt], value='df', BoxSize=boxsize, resampler='tsc', compensated=True, interlaced=True)

            print(f'Calculating the 3D power spectrum for axis {i} | {datetime.now()}', flush=True)
            #The line of sight is always the last axis of the mesh, whichever
            #direction these sightlines have in the simulation.
            los = [0, 0, 1]
            power = _3d_powerspectrum(mesh, boxsize=boxsize, los=los, dk=dk, Nmu=Nmu)
            #The units of the P(k,mu) is same as the `boxsize` argument
            if i==0:
                mean_flux_power = power['power']
            else:
                mean_flux_power += power['power']
        # Avergaing the 3D power spectrum obtained with the spectra along the 3 axes
        mean_flux_power/= 3
        # nobodykit calculates the power in boxsize unit
        k = power['k']
        mu = power['mu']
        # We do not do any window correction along los or the transverse directions
        # We have seen this effect been marginal for the 1D power spectrum becase
        # the spatial resolution is much larger than the observations
        return k, mu, mean_flux_power

def _flux_power_bins(vmax, npix):
    """
        Generate k bins for the flux power spectrum by converting the natural
        (ie, fractions of the total spectrum) units output by the flux power spectrum
        routine into physical km/s, accounting for Fourier convention.
        Arguments:
            vmax - the length of a spectrum in km/s and the conversion factor from comoving kpc is:
                H(z) * a / h / 1000
                defined in spectra.py:115
            nbins - number of bins of *input spectrum* - not the fourier output!
        Returns: bin center in s/km
    """
    #Get the frequency component, from the same library as the transform
    kf = scipy.fft.rfftfreq(npix)
    #Units:
    #The largest frequency scale is the velocity scale of the box,
    #not 1/nbins as rfftfreq gives.
    #Adjust Fourier convention.
    kf *= 2.0*math.pi * npix/vmax
    return kf
