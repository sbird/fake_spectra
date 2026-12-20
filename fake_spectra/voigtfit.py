"""
A simple Voigt profile fitter. Works by finding peaks and removing them iteratively.
All the peaks are then re-fit to the spectrum at once. Minimisation is done by scipy.
Algorithm suggested by Boris Leistedt, closely based on that in AUTOVP by Ben Oppenheimer & Romeel Dave.
"""

import math
import time
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
import numpy as np
from scipy import optimize
import scipy.special

from . import line_data
from . import spec_utils

class HCDProfiles(object):
    """Class to fit a spectrum input (without noise) with a series of Voigt profiles.
    Inputs: nbins - number of bins in each spectrum
            dvbin - Size of velocity bin in km/s.
            elem, ion, line - Line to fit and ion to use.
    """
    def __init__(self, nbins, dvbin, elem="H", ion=1, line=1215):
        self.dvbin = dvbin
        lines = line_data.LineData()
        line = lines[(elem, ion)][line]
        #The /10^13 converts from Angstrom to km, so this is km/s
        self.voigt_fac = line.gamma_X*line.lambda_X/(4*math.pi)/1e13
        #In km/s (the units of dvbin)
        self.nbins = nbins
        #Factor of 1e5 in bfac converts from cm/s to km/s
        boltzmann = 1.3806504e-16  #ergs K-1 or cm2 g s-2 K-1
        protonmass = 1.67262178e-24 # 1 a.m.u
        bfac = np.sqrt(2.0*boltzmann/protonmass)/1e5
        #For an HCD the width of the Gaussian is not important, set it to 10^4 K.
        self.btherm = bfac*np.sqrt(1e4)
        #Pre-compute the Voigt profile shape
        self.voigt_shape = self.profile(self.btherm, 1)
        #Two copies of the profile back to back, so that a profile centred on an
        #arbitrary pixel is a slice of this array rather than a fresh np.roll.
        self._shape_tiled = np.tile(self.voigt_shape, 2)
        self._shape_tiled.flags.writeable = False
        #Likewise the signed offset of each pixel from a centre, wrapped around the box.
        #Stored as a float so that the centroid below is a BLAS dot product.
        offset = np.array((np.arange(self.nbins) + self.nbins//2) % self.nbins - self.nbins//2, dtype=np.float64)
        self._offset_tiled = np.tile(offset, 2)
        self._offset_tiled.flags.writeable = False

    def do_hcd_fit(self, tau_local, tau_thresh=1e6, masktau=1):
        """Fit out HCDs, especially the damping wings.
        The HCD is found and the wings are removed by subtracting a fitted Voigt profile in tau.
        The central region is masked.
        tau_thresh: minimum peak size to fit out.
        masktau: region with a profile optical depth larger than this value will be masked after fit.

        Returns:
        Optical depth after fitting
        The region that will be masked.
        """
        assert np.size(tau_local) == self.nbins
        #A float64 copy, so that the profile can be subtracted from it in place.
        newtau = np.array(tau_local, dtype=np.float64)
        #Initialize the fitting region using the whole spectrum for fitting the first peak.
        #The central regions of the peak will be masked outright, the wings will be divided out.
        #We track the pixels still to be fitted, as that is what the fitters want.
        unmasked = np.ones_like(newtau, dtype=bool)
        #Do the fit iteratively, stopping when we have removed all the HCDs.
        #An all-masked spectrum has a maximum of -inf and so stops here as well.
        for j in range(0, 10):
            if np.max(newtau, where=unmasked, initial=-np.inf) < tau_thresh:
                break
            #This fits the largest DLA wings and returns a new spectrum.
            (tau_fitted, amplitude) = self.iterate_new_spectrum(newtau, mask=unmasked)
            #We only want to fit to regions that are not already saturated in the fit.
            unmasked &= (tau_fitted <= masktau)
            #Subtract the Voigt profile, normalising away anything that ends up negative.
            np.subtract(newtau, tau_fitted, out=newtau)
            np.maximum(newtau, 0, out=newtau)
        #Fit did not converge
        assert np.max(newtau, where=unmasked, initial=-np.inf) < tau_thresh
        return newtau, ~unmasked

    def shape_at(self, centre):
        """The pre-computed profile shape, centred on a given pixel.
        This is a read-only view of the pre-computed array."""
        shift = (centre - self.nbins//2) % self.nbins
        return self._shape_tiled[self.nbins - shift: 2*self.nbins - shift]

    def offset_from(self, centre):
        """Signed offset in pixels of each pixel from a centre, wrapped around the box.
        This is a read-only view of the pre-computed array."""
        shift = centre % self.nbins
        return self._offset_tiled[self.nbins - shift: 2*self.nbins - shift]

    def total_profile(self, amps, shapes):
        """The sum of a set of profile shapes with the given amplitudes."""
        total = amps[0]*shapes[0]
        for (a, s) in zip(amps[1:], shapes[1:]):
            total += a*s
        return total

    def fit_amplitudes(self, tau, shapes, deepest, mask, window):
        """Amplitudes of a set of profiles, from the integrated optical depth.

        Each profile is integrated over the pixels of the window where it is the deepest,
        which gives one equation per profile, and the resulting linear system is solved.
        For a single profile this is just the sum of the optical depth over the window
        divided by the sum of the profile.

        deepest: index of the deepest profile in each pixel, or None for a single profile.
        mask: pixels to use.

        Returns None if the system cannot be solved, or gives a negative amplitude.
        """
        ncomp = len(shapes)
        #Start with a guess of the amplitude: the total optical depth..
        amps = np.full(ncomp, np.sum(tau, where=mask) / np.sum(shapes[0], where=mask))
        #Region where the total profile is deeper than the window.
        wpix = mask & (self.total_profile(amps, shapes) > window)
        mat = np.empty((ncomp, ncomp))
        vec = np.empty(ncomp)
        for i in range(ncomp):
            region = np.flatnonzero(wpix if deepest is None else wpix & (deepest == i))
            #Too little of this profile is in the spectrum to integrate over.
            if region.size < 3:
                return None
            mat[i] = [s[region].sum() for s in shapes]
            vec[i] = tau[region].sum()
        if ncomp == 1:
            #A one by one system: np.linalg.solve is all overhead here.
            newamps = vec / mat[0]
        else:
            try:
                newamps = np.linalg.solve(mat, vec)
            except np.linalg.LinAlgError:
                return None
        #A negative column density is unphysical: the components are not really distinct.
        if np.any(newamps <= 0):
            return None
        return newamps

    def fit_profiles(self, tau, mask, centres, window, niter=4):
        """Fit a profile to each of a list of centres, refining the centres as we go.

        Each centre is moved to the optical depth weighted centroid of the pixels where its
        own profile is the deepest. An absorber with internal velocity structure is not
        centred on its peak pixel, and a profile that is centred there over-predicts the
        wing on the far side from the bulk of the absorption.

        Returns (centres, amplitudes), with amplitudes None if the fit fails.
        """
        amps = None
        for _ in range(niter):
            shapes = [self.shape_at(cc) for cc in centres]
            #Array storing the profile with the largest absorption for each pixel.
            #Has shape like the number of pixels. A single profile is trivially the
            #deepest everywhere, which we flag with None to save the comparisons,
            #and for a pair it is a single comparison rather than a stacked argmax.
            if len(shapes) == 1:
                deepest = None
            elif len(shapes) == 2:
                deepest = shapes[1] > shapes[0]
            else:
                deepest = np.argmax(shapes, axis=0)
            amps = self.fit_amplitudes(tau, shapes, deepest, mask, window)
            if amps is None:
                return centres, None
            #Find a region where the total optical depth is greater than some window
            wpix = mask & (self.total_profile(amps, shapes) > window)
            newcentres = list(centres)
            for i, cc in enumerate(centres):
                #This masks out the region where this absorber is the main contributor
                region = np.flatnonzero(wpix if deepest is None else wpix & (deepest == i))
                #No point if the region where this is important is small
                if region.size < 3:
                    continue
                #The new centre is the optical depth weighted centroid of the pixels
                offset = self.offset_from(cc)[region]
                taur = tau[region]
                shift = np.dot(offset, taur) / taur.sum()
                newcentres[i] = int(round(cc + shift)) % self.nbins
            #Convergence: in practice niter <= 2 almost always.
            if newcentres == centres:
                break
            centres = newcentres
        return centres, amps

    def iterate_new_spectrum(self, tau, mask=None, window=0.5, minsep=100., secfrac=0.01):
        """Fit the largest peak and return the profile of the peak.

        We estimate the amplitude of the profile using the sum of the optical depth over
        a profile window. The sum is used because it is independent of the internal absorber
        structure: the peak optical depth of a system whose column density is spread over
        several components under-represents it by a factor of a few.

        A least squares fit to the flux is biased high by a factor of a few, as extra absorption
        is one-sided and the only way a fit can account for it is to deepen the profile.

        A second absorber inside the window is fitted with its own profile, as a single
        symmetric profile centred on the stronger of the two over-predicts the far wing.
        If the two are not really distinct we fall back to a single profile.

        mask: pixels to use. Pixels belonging to an already fitted HCD should be
              excluded, as their optical depth has been subtracted away.
        window: integrate over the pixels where the optical depth of the profile
              exceeds this value, thus excluding other absorbers.
        minsep: minimum separation of two absorbers in km/s. Peaks closer than this are
              a single absorber with internal structure, which the integral already handles.
        secfrac: keep the second profile only if it holds at least this fraction of the
              column density of the first.
        """
        if mask is None:
            mask = np.ones_like(tau, dtype=bool)
        #Find largest peak in unmasked region
        peak_index = np.argmax(np.where(mask, tau, -np.inf))
        #The integral over the whole spectrum, used to place the first window.
        amplitude = np.sum(tau, where=mask) / np.sum(self.shape_at(peak_index), where=mask)
        (centres, amps) = self.fit_profiles(tau, mask, [peak_index], window)
        #Not enough of the profile in the spectrum to place a window at all.
        if amps is None:
            (centres, amps) = ([peak_index], np.array([amplitude]))
        #Compute the first profile.
        tau_fitted = amps[0] * self.shape_at(centres[0])

        #Look for a second peak inside the window of the first.
        offset = self.offset_from(centres[0])
        second = mask & (tau_fitted > window) & (np.abs(offset)*self.dvbin > minsep)
        if np.any(second):
            newc = centres + [np.argmax(np.where(second, tau, -np.inf))]
            (newc, newamps) = self.fit_profiles(tau, mask, newc, window)
            #A second profile which is shallower than the window, or which holds a
            #negligible part of the column density, is not worth fitting.
            if newamps is not None and np.min(newamps) > max(window, secfrac*np.max(newamps)):
                tau_fitted = self.total_profile(newamps, [self.shape_at(c) for c in newc])
                (centres, amps) = (newc, newamps)
        #print("Centers:",centres, " Amps:",amps)
        return tau_fitted, np.sum(amps)

    def profile(self, stddev, amplitude):
        """Compute the Voigt profile, which is the real part of the
           Faddeeva (complex probability) function of the variable
           w = u + i a
           So that F(w) = H(a,u) + i J(a,u) = exp(-w^2) erfc(-iw)
           Arguments:
           T0 = delta_v/btherm (velocity difference from the mean)
           aa: voigt_fac/btherm
           voigt_fac = gamma * lambda/(4*pi)/1e5 (a property of the line)
           (note btherm is sqrt(2k T / M))
           stddev = btherm
           Normalise so that at x = mean, return amplitude.
        """
        #Normalise the input - it is easier than putting constraints on the solvers.
        aa = 1j*self.voigt_fac/stddev
        #Wavelength difference from central region
        midpt = self.nbins//2
        lambda_diff = (np.arange(0, self.nbins)- midpt)*self.dvbin
        T0 = lambda_diff / stddev + aa
        #This is the Fadeeva function
        fadeeva = np.real(scipy.special.wofz(T0))
        norm = np.real(scipy.special.wofz(aa))
        #Note this normalisation means that the profile is normalised to unity at its peak,
        #rather than having unity integral.
        profile = fadeeva/norm*amplitude
        return profile

class Profiles(object):
    """Class to fit a spectrum input (without noise) with a series of profiles, Gaussian or Voigt.
    Inputs: tau - spectrum to fit.
            dvbin - Size of velocity bin in km/s.
            profile - either Voigt of Gaussian.
            elem, ion, line - Line to fit and ion to use.
    """
    def __init__(self, tau, dvbin, profile="Voigt", elem="H", ion=1, line=1215):
        self.dvbin = dvbin
        self.amplitudes = []
        self.means = []
        self.stddev = []
        if profile == "Gaussian":
            self.profile = self.gaussian_profile
        else:
            self.profile = self.voigt_profile
        lines = line_data.LineData()
        line = lines[(elem, ion)][line]
        #The /10^13 converts from Angstrom to km, so this is km/s
        self.voigt_fac = line.gamma_X*line.lambda_X/(4*math.pi)/1e13
        sigma_t = 6.652458558e-25 # Thompson cross-section in cm^2
        #lambda_x is in Angstrom, want cm
        self.sigma_a = math.sqrt(3.0*math.pi*sigma_t/8.0) * line.lambda_X/1e8  * line.fosc_X
        #Speed of light in km/s
        self.light = 2.99792458e5
        #Set things up
        self.tau = tau
        #In km/s (the units of dvbin)
        self.wavelengths = np.arange(0, np.size(tau))*self.dvbin
        #Wavelength difference from central region
        midpt = np.size(self.wavelengths)//2
        self.lambda_diff = (self.wavelengths - midpt*self.dvbin)

    def do_fit(self, tol=1e-4, signif=0.95, sattau=4):
        """Do the fit.
        tol - stop peak finding when the largest peak is tol * max(1,max(self.tau))
        As we iteratively remove peaks, small peaks are increasingly likely to just be fitting errors
        from the larger ones. Default value is 10^-4 because we cut off the tails of the Gaussian at 10^-5.
        signif - We will do a global re-fit of all the peaks at the end. If adding the extra peak
        improves the fit by less than this value, the remaining peaks are considered not significant.
        If there is no absorption there are no peaks, and the fit has no components.
        """
        #This would otherwise look like a spectrum with no absorption
        if np.any(np.isnan(self.tau)):
            raise ValueError("Cannot fit a spectrum containing nan")
        fitted_tau = np.array(self.tau)
        #We do not care about very small peaks; this includes both peaks which are small in absolute value
        #and peaks which are small in a relative sense.
        realtol = tol * np.max([1, np.max(self.tau)])
        #Initialize mask using the whole spectrum for fitting the first peak
        mask = np.where(fitted_tau > -1)
        #Do the fit iteratively, stopping when the largest peak is likely unimportant.
        while mask[0].size != 0 and np.max(fitted_tau[mask]) > realtol:
            (fitted_tau, mean, amplitude, stddev) = self.iterate_new_spectrum(fitted_tau, mask=mask)
            #We only want to fit to regions that are not already saturated in the fit.
            self.means.append(mean)
            self.amplitudes.append(amplitude)
            self.stddev.append(stddev)
            mask = np.where(self.profile_multiple(self.stddev, self.means, self.amplitudes) < sattau)
        if len(self.stddev) == 0:
            (self.stddev_new, self.means_new, self.amplitudes_new) = (np.zeros(0), np.zeros(0), np.zeros(0))
            return
        #Do a global re-fit of all peaks
        inputs = np.hstack([self.stddev[:2], self.means[:2], self.amplitudes[:2]])
        # tolerance for global re-fit should be larger than for single profiles -- set to 25% of largest peak
        # or 0.25, whichever is greater
        result = optimize.minimize(self.fun_min_multiple, inputs, tol=realtol/tol*0.25, method='Nelder-Mead')
        total = np.min([2, np.size(self.stddev)])
        prior_result = result.fun*2
        for maxpk in range(3, np.size(self.stddev)+1):
            inputs = np.hstack([self.stddev[:maxpk], self.means[:maxpk], self.amplitudes[:maxpk]])
            new_result = optimize.minimize(self.fun_min_multiple, inputs, tol=realtol/tol*0.25, method='Nelder-Mead')
            #If the addition of the previous two peaks does not substantially improve the fit, stop.
            if new_result.fun/prior_result > signif:
                total = maxpk-1
                break
            #If it did improve the fit, but didn't converge, stop anyway.
            if not new_result.success:
                total = maxpk
                result = new_result
                break
            #Otherwise, add the extra peak and continue
            total = maxpk
            prior_result = result.fun
            result = new_result
        assert np.size(result.x) == total*3
        self.stddev_new = np.abs(result.x[0:total])
        self.means_new = result.x[total:2*total] % np.max(self.wavelengths)
        self.amplitudes_new = result.x[2*total:]
#         refitted=self.profile_multiple(self.stddev_new, self.means, self.amplitudes)
#         assert np.all(np.abs((tol+refitted)/(tol+self.tau) -1.) < 0.5)

    def iterate_new_spectrum(self, f, mask=None):
        """Fit the largest peak and return a new spectrum with that peak removed."""
        #Find largest peak in unmasked region
        if mask is None:
            peak_index = np.argmax(f)
        else:
            peak_index = np.where(f == np.max(f[mask]))[0][0]
        mean = peak_index*self.dvbin
        amplitude = f[peak_index]
        #First roll the spectrum to avoid edge effects
        midpt = np.size(f)//2
        maxx = midpt - peak_index
        f_rolled = np.roll(f, maxx)
        #Do the fit for the width
        optargs = (amplitude, f_rolled)
        result = optimize.minimize_scalar(self.fun_min, bracket=(10., 120.), bounds=(1., 120.), method='bounded', args=optargs)
        fitted = self.profile(result.x, mean, amplitude)
        assert np.argmax(fitted) == peak_index
        newf = f-fitted
        assert np.max(newf) < np.max(f)
        return newf, mean, amplitude, result.x

    def fun_min(self, stddev, amplitude, tau):
        """Helper function to pass to scipy.optimise. Computes the differences
        between the profile and the input spectrum.
        As each spectrum should be localised, down-weight far-off points.
        Function is assumed to be already rotated so that the max value is in the middle."""
        midpt = np.size(tau)//2
        assert tau[midpt] == amplitude
        gauss = self.profile(stddev, midpt*self.dvbin, amplitude)
        assert np.argmax(gauss) == midpt
        #Try to avoid separated peaks messing with the fit.
        #We find a minima between the peak and each edge, and exclude points beyond it from the fit.
        ind = np.arange(np.size(tau)-2)+1
        mins = np.where(np.logical_and(tau[ind] <= tau[ind+1], tau[ind] <= tau[ind-1]))[0]
        #Check whether the edges are a minima.
        #This is more obvious to read than mucking about with %
        if tau[-1] < tau[-2] and tau[-1] < tau[0]:
            mins = np.append(mins, -1)
        if tau[0] < tau[-1] and tau[0] < tau[1]:
            mins = np.append(mins, 0)
        assert np.size(mins) > 0
        # only use minima that are low enough compared to peak (~0.08 different in flux)
        mins = mins[np.where(np.abs(amplitude - tau[mins]) > np.log(1./0.92))]
        minn = np.max(np.append(mins[np.where(mins < midpt)], 0))
        maxx = np.min(np.append(mins[np.where(mins > midpt)], np.size(tau)))
        assert minn < midpt and maxx > midpt
        diff = np.sum(((np.exp(-tau) - np.exp(-gauss)))[minn:maxx]**2)
        return diff

    def profile_multiple(self, stddevs, means, amplitudes):
        """Function to generate a profile consisting of multiple peaks, so we can re-fit one last time."""
        if np.size(stddevs) == 0:
            return np.zeros(np.size(self.wavelengths))
        gauss = np.sum([self.profile(stddev, mean, amplitude) for (stddev, mean, amplitude) in zip(stddevs, means, amplitudes)], axis=0)
        return gauss

    def fun_min_multiple(self, inputs):
        """Helper function for scipy.optimise that trys to fit the whole (original) spectrum at once
        with the detected peaks."""
        third = np.size(inputs)//3
        stddevs = inputs[0:third]
        means = inputs[third:2*third]
        amplitudes = inputs[2*third:]
        gauss = self.profile_multiple(stddevs, means, amplitudes)
        return np.sum((np.exp(-self.tau) - np.exp(-gauss))**2)

    def voigt_profile(self, stddev, mean, amplitude):
        """Compute the Voigt profile, which is the real part of the
           Faddeeva (complex probability) function of the variable
           w = u + i a
           So that F(w) = H(a,u) + i J(a,u) = exp(-w^2) erfc(-iw)
           Arguments:
           T0 = delta_v/btherm (velocity difference from the mean)
           aa: voigt_fac/btherm
           voigt_fac = gamma * lambda/(4*pi)/1e5 (a property of the line)
           (note btherm is sqrt(2k T / M))
           stddev = btherm
           Normalise so that at x = mean, return amplitude.
        """
        #Normalise the input - it is easier than putting constraints on the solvers.
        stddev = np.abs(stddev)
        amplitude = np.abs(amplitude)
        peak_index = mean/self.dvbin
        if peak_index < 0:
            peak_index += np.size(self.wavelengths)-1
        peak_index = int(round(peak_index))
        peak_index = peak_index % np.size(self.wavelengths)
        aa = 1j*self.voigt_fac/stddev
        #This is the Fadeeva function
        T0 = self.lambda_diff / stddev + aa
        fadeeva = np.real(scipy.special.wofz(T0))
        norm = np.real(scipy.special.wofz(aa))
        #Note this normalisation means that the profile is normalised to unity at its peak,
        #rather than having unity integral.
        rolled = fadeeva/norm*amplitude
        profile = np.roll(rolled, peak_index-np.argmax(rolled))
        assert np.argmax(profile) == peak_index
        return profile

    def gaussian_profile(self, stddev, mean, amplitude):
        """A Gaussian profile shape"""
        midpt = np.size(self.wavelengths)//2
        gauss = np.exp(-(self.wavelengths-midpt)**2/stddev**2/2)*amplitude
        profile = np.roll(gauss, int(round(mean/self.dvbin)) - np.argmax(gauss))
        assert np.argmax(profile) == int(round(mean/self.dvbin))
        return profile

    def get_fitted_profile(self):
        """Helper function to return the fitted profile shape"""
        return (self.wavelengths, self.profile_multiple(self.stddev_new, self.means_new, self.amplitudes_new))

    def get_b_params(self):
        """Helper function to return the doppler b (in km/s): for the definition used b = sigma"""
        return np.abs(self.stddev_new)

    def get_positions(self):
        """Helper function to return the wavelength in km/s (offset from a 0 at the start of the box) of each absorber."""
        return np.array(self.means_new)

    def get_column_density(self, btherm, amp):
        """Helper function to return the column density in 1/cm^-2 given an amplitude and a dispersion."""
        #Our profile is normalised to have peak value of self.amplitudes
        #The usual normalisation is integral_R voigt  dv = 1.
        #Correction from this is: amplitudes * b * sqrt(pi) / W(i gamma/b)
        #So we have N sigma_a c = int_R tau dv
        # N = 1/(sigma_a c) amplitudes b sqrt(pi) / W(i gamma/b)
        # vnorm is a cross-section in cm^-2.
        vnorm = btherm/self.light * math.sqrt(math.pi) / self.sigma_a
        #This is the Fadeeva function normalisation.
        fnorm = np.real(scipy.special.wofz(1j*self.voigt_fac/btherm))
        #Find amplitude divided by Voigt profile, which is still dimensionless.
        colden = amp * vnorm / fnorm
        return colden

    def get_column_densities(self):
        """Helper function to return the column densities in 1/cm^-2 of each absorber."""
        return np.array([self.get_column_density(bb, A) for (bb, A) in zip(np.abs(self.stddev_new), self.amplitudes_new)])

    def get_systems(self, close):
        """Get the absorption components merged into systems. This basically runs friends of friends on each spectrum and
        merges the closest systems until the closest systems are more than close km/s apart.
        Only the column density and positions are defined for the merged systems; b parameter doesn't make sense.
        The systems are sorted by position, unlike the components from get_b_params, get_positions and get_column_densities."""
        pos = self.get_positions()
        if np.size(pos) == 0:
            return self.get_column_densities(), pos
        sorter = np.argsort(pos)
        colden = self.get_column_densities()[sorter]
        pos = pos[sorter]
        #Get maximum and minimum extent of absorbers: this starts off as just their peaks.
        maxpos = np.array(pos)
        #Move the end of the largest object back before the beginning of the spectrum.
        maxpos[-1] -= np.max(self.wavelengths)
        minpos = np.roll(np.array(pos), -1)
        #Compute difference in position between adjacent objects
        #this should include distance between the final and initial items
        distances = minpos-maxpos
        assert np.all(distances > 0)
        #As long as some absorbers are close
        while np.min(distances) < close:
            minn = np.argmin(distances)
            #Add the column densities together, average positions
            if minn == np.size(distances)-1:
                minn = -1
                pos[minn+1] = (pos[minn]+pos[minn+1]+np.max(self.wavelengths))/2. % np.max(self.wavelengths)
            else:
                pos[minn+1] = (pos[minn]+pos[minn+1])/2.
            colden[minn+1] += colden[minn]
            colden = np.delete(colden, minn)
            pos = np.delete(pos, minn)
            maxpos = np.delete(maxpos, minn)
            minpos = np.delete(minpos, minn)
            if len(pos) < 2:
                break
            distances = minpos-maxpos
            assert np.all(distances > 0)
        return colden, pos


class _SingleProfileHelper(object):
    """Picklable helper class to Voigt fit a single profile and optionally print how long it took.
    Used because lambdas are not picklable and functools.partial is not picklable on python 2."""
    def __init__(self, dvbin, elem, ion, line, verbose=False, close=0.):
        self.dvbin = dvbin
        self.elem = elem
        self.ion = ion
        self.line = line
        self.verbose = verbose
        self.close = close

    def __call__(self, tau_t):
        """Call the fit"""
        stime = time.time()
        prof = Profiles(tau_t, self.dvbin, elem=self.elem, ion=self.ion, line=self.line)
        prof.do_fit()
        n_this, _ = prof.get_systems(self.close)
        #Same order as the systems, so that if none were merged each b parameter goes with its column density.
        b_this = prof.get_b_params()[np.argsort(prof.get_positions())]
        ftime = time.time()
        if self.verbose:
            print("Fit: systems=", np.size(n_this), np.size(b_this), "N=", np.max(n_this, initial=0))
            print("Fit took: ", ftime-stime, " s")
        return n_this, b_this

def get_voigt_fit_params(taus, dvbin, elem="H", ion=1, line=1215, verbose=False, close=0.):
    """Helper function to get the Voigt parameters, N_HI and b in a single call."""
    return get_voigt_systems(taus, dvbin, elem, ion, line, verbose, close, b_param=True)

def get_voigt_systems(taus, dvbin, elem="H", ion=1, line=1215, verbose=False, close=0., b_param=False):
    """Helper function to get the Voigt parameters, N_HI and (optionally) b in a single call.
    Spectra with no absorption add nothing to the results.
    This uses multiple processes, so scripts which call it need an if __name__ == "__main__" guard: see the README."""
    start = time.time()
    #Set up multiprocessing pool: lambdas are not picklable, so not using them.
    #functools.partial not picklable on python 2.
    helper = _SingleProfileHelper(dvbin, elem, ion, line, verbose, close)
    #Send a few spectra at once to each process
    chunksize = max(1, len(taus)//(4*spec_utils.cpu_count()))
    context = multiprocessing.get_context()
    #The default on linux since python 3.14. If the script has no __main__ guard this runs it once, and then forks.
    #If the script used OpenMP, eg, to make spectra, the new processes hang. With spawn we get an error instead.
    if context.get_start_method() == "forkserver":
        context = multiprocessing.get_context("spawn")
    #If the processes cannot start this raises an error, while multiprocessing.Pool tries again forever.
    try:
        with ProcessPoolExecutor(max_workers=spec_utils.cpu_count(), mp_context=context) as pool:
            results, b_results = zip(*pool.map(helper, taus, chunksize=chunksize))
    except BrokenProcessPool as err:
        raise RuntimeError("The processes used for Voigt fitting stopped. Each of them may run your script again when it starts, "
                           "so anything which does work should be inside an if __name__ == \"__main__\": block.") from err
    n_vals = np.concatenate(results)
    end = time.time()
    print("Total fit took: ", end-start, " s")
    if b_param:
        b_params = np.concatenate(b_results)
        return n_vals, b_params
    return n_vals

def _power_fit(ln, lb0, gamm1):
    """A power law fit given some parameters"""
    return lb0 + gamm1 * (ln - 13.6)

def _opt_power_fit(inputs, lb_params, ln_vals):
    """Fit log b = log b_0  + (Gamma-1) * (log NHI - log NHI,0)
    for log b_0 and Gamma-1. log NHI,0 = 13.6"""
    lb0 = inputs[0]
    gamm1 = inputs[1]
    return np.sum(abs(lb_params - _power_fit(ln_vals, lb0, gamm1)))

def _sigma_reject(ln_vals, lb_params):
    """Find the absorbers to use for the fit of the minimum b parameter: in each bin of 0.25 in log column density,
    remove those with b parameters more than 2 sigma below the mean, iteratively. The mean and sigma are found
    from those with b < 40 km/s, but larger b parameters are kept, as the fit is to the lower edge of the distribution.
    Arguments: log column densities, sorted, between 12.5 and 14.5, and log b parameters.
    Returns: boolean array, True for absorbers to use."""
    final_retained = np.zeros(np.size(ln_vals), dtype=bool)
    for i in range(8):
        in_bin = (ln_vals >= 12.5+i*0.25)*(ln_vals < 12.5+(i+1)*0.25)
        #No absorbers in this bin
        if not np.any(in_bin):
            continue
        # current bin
        bin_range = in_bin*(10**lb_params < 40)
        n_removed = 1
        while n_removed > 0:
            dev = np.std(lb_params[bin_range]) # stddev in the bin, for this iteration
            mean = np.mean(lb_params[bin_range]) # mean in the bin, for this iteration
            keep = (abs(lb_params - mean) < 2*dev)
            n_removed = np.sum(bin_range) - np.sum(bin_range*keep)
            # only points which have true for all test so far will still be true
            bin_range = bin_range*keep
        # switch previously omitted points which are above the mean to true, including points over 40
        bin_range[in_bin*(lb_params > mean)] = True
        final_retained |= bin_range
    return final_retained

def get_b_param_dist(taus, dvbin, elem="H", ion=1, line=1215):
    """Get the power law betweeen the 'minimum' b parameter and column density,
    following Rudie 2012 and Schaye 1999."""
    n_vals, b_params = get_voigt_systems(taus, dvbin, elem=elem, ion=ion, line=line, verbose=False, close=-1., b_param=True)
    used = np.where((b_params > 8)*(b_params < 100)*(n_vals < 10**(14.5))*(n_vals > 10**(12.5)))
    if np.size(used) == 0:
        raise ValueError("No absorbers with column densities and b parameters in the range used for the fit")
    sort = np.argsort(np.log10(n_vals[used]))
    ln_vals = np.log10(n_vals[used])[sort]
    lb_params = np.log10(b_params[used])[sort]

    final_retained = _sigma_reject(ln_vals, lb_params)
    ln_vals = ln_vals[final_retained]
    lb_params = lb_params[final_retained]

    # The fit proceeds iteratively.
    result = np.array([np.log10(18), 0.17])
    # First fit log b = log b_0 + (Gamma -1) * (log NHI - log NHI,0)
    # for Gamma-1 and b_0 with NHI,0 = 13.6.
    newresult = optimize.minimize(_opt_power_fit, result, args=(lb_params, ln_vals), tol=1e-4).x
    n_discarded = n_vals.size - used[0].size
    while n_discarded > 0:
        result = newresult
        # Points with b > 1 sigma above the fit are discarded and the fit is made again
        # until convergence (i.e. no more points are removed in a step).
        residuals = lb_params - _power_fit(ln_vals, result[0], result[1])
        sigma_fit = np.sum(abs(np.mean(residuals) - residuals))/residuals.size
        #remove points more than 1 sigma *above* fit. Note absence of np.abs!
        used = np.where(residuals <= sigma_fit)
        n_discarded = ln_vals.size - used[0].size
        lb_params = lb_params[used]
        ln_vals = ln_vals[used]
        #Make fit
        newresult = optimize.minimize(_opt_power_fit, result, args=(lb_params, ln_vals), tol=1e-4).x
    # Now all points > 1 sigma *below* the fit are removed and the fit is made again.
    residuals = lb_params - _power_fit(ln_vals, result[0], result[1])
    sigma_fit = np.sum(abs(np.mean(residuals) - residuals))/residuals.size
    #remove points more than 1 sigma *below* fit. Note absence of np.abs!
    used = np.where(residuals > -1*sigma_fit)
    lb_params = lb_params[used]
    ln_vals = ln_vals[used]
    #Make fit
    newresult = optimize.minimize(_opt_power_fit, result, args=(lb_params, ln_vals), tol=1e-4).x
    #Return the new b_min and Gamma.
    return (10**newresult[0], newresult[1])
