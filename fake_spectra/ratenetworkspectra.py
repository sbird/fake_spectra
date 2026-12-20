"""Modified versions of gas properties and spectra that use the rate network."""

import numpy as np
from scipy.ndimage import spline_filter, map_coordinates
from . import gas_properties
from . import spec_utils
from . import spectra
from .rate_network import RateNetwork

#Number of grid cells to pad the interpolation table by. map_coordinates takes the
#value of the spline outside the table from a boundary condition, which disagrees
#with a real bicubic spline by ~1e-3 in the outermost cell. Padding the table with
#real values keeps every point we actually evaluate in the interior. The error from
#the boundary decays by a factor of ~3.7 per cell of padding (the cubic B-spline
#pole is -0.268), so 8 cells leaves it at ~3e-7, well below the ~2e-6 error of the
#interpolation itself.
NPAD = 8

#Interpolating fewer particles than this is not worth the thread dispatch overhead.
MINPARALLEL = 100000

class RateNetworkGas(gas_properties.GasProperties):
    """Replace the get_reproc_HI function with something that solves the rate network. Optionally can also do self-shielding."""
    def __init__(self, redshift, absnap, hubble=0.71, fbar=0.17, units=None, sf_neutral=True, temp_factor=1, gamma_factor=1, pool=None, **kwargs):
        super().__init__(redshift, absnap, hubble=hubble, fbar=fbar, units=units, sf_neutral=sf_neutral)
        self.rates = RateNetwork(redshift, f_bar = fbar, **kwargs)
        #Thread pool used to evaluate the interpolation. Set to None to interpolate in serial.
        self.pool = pool
        self.temp_factor = temp_factor
        self.gamma_factor = gamma_factor
        self.maxdens = self.PhysDensThresh/0.76
        dmax = 5
        dsz=1000
        if self.sf_neutral:
            dmax = np.log(self.maxdens)
            dsz = 500
        #Low redshift gas hits lower densities: in practice low redshift
        #spectra are probably at z=0 so no need for anything sophisticated.
        if redshift >= 1:
            dmin = -16
        else:
            dmin = -20
        self.build_interp(dlim=(dmin, dmax), elim=(2, 21),tsz=500, dsz=dsz)

    def build_interp(self, dlim, elim, tsz=500, dsz=1000):
        """Build the interpolator"""
        #Build interpolation
        self.densgrid = np.linspace(dlim[0], dlim[1], dsz)
        self.ienergygrid = np.linspace(elim[0], elim[1], tsz)
        self.ddens = (dlim[1] - dlim[0])/(dsz - 1)
        self.dienergy = (elim[1] - elim[0])/(tsz - 1)
        #Evaluate the rate network on a grid padded by NPAD cells on each side.
        denspad = np.linspace(dlim[0] - NPAD*self.ddens, dlim[1] + NPAD*self.ddens, dsz + 2*NPAD)
        ienergypad = np.linspace(elim[0] - NPAD*self.dienergy, elim[1] + NPAD*self.dienergy, tsz + 2*NPAD)
        dgrid, egrid = np.meshgrid(denspad, ienergypad)
        lh0pad = np.zeros_like(dgrid)
        temppad = np.zeros_like(dgrid)
        #We assume primordial helium
        for i in range(np.size(denspad)):
            lh0pad[:,i] = np.log(self.rates.get_neutral_fraction(np.exp(dgrid[:,i]), np.exp(egrid[:,i])))
            temppad[:,i] = np.log(self.rates.get_temp(np.exp(dgrid[:,i]), np.exp(egrid[:,i])))
        #The grids over (densgrid, ienergygrid) themselves, indexed as [ienergy, density].
        self.lh0grid = lh0pad[NPAD:-NPAD, NPAD:-NPAD]
        self.tempgrid = temppad[NPAD:-NPAD, NPAD:-NPAD]
        #Bicubic spline coefficients over the padded grid. Prefiltering here means
        #the interpolation itself is a single cheap pass over the particles.
        self.lh0coef = spline_filter(lh0pad, order=3, output=np.float64)
        self.tempcoef = spline_filter(temppad, order=3, output=np.float64)

    def _eval_interp(self, coef, ldensity, lienergy):
        """Evaluate the bicubic spline with the given coefficients at the particle
        densities and internal energies. map_coordinates releases the GIL, so this
        is done on the thread pool if we have one and there is enough work to do."""
        def _evaluate(ldens, lien):
            """Interpolate a chunk of particles, in units of padded grid cells."""
            coords = np.array([(lien - self.ienergygrid[0])/self.dienergy + NPAD,
                               (ldens - self.densgrid[0])/self.ddens + NPAD])
            return map_coordinates(coef, coords, order=3, prefilter=False)
        if self.pool is None or np.size(ldensity) < MINPARALLEL:
            return _evaluate(ldensity, lienergy)
        nchunk = spec_utils.cpu_count()
        chunks = zip(np.array_split(ldensity, nchunk), np.array_split(lienergy, nchunk))
        return np.concatenate(list(self.pool.map(lambda cc: _evaluate(*cc), chunks)))

    def get_temp(self,part_type, segment):
        """Compute temperature (in K) from internal energy using the rate network."""
        temp, ii2, density, ienergy = self._get_interp(part_type, segment, nhi=False)
        if np.size(ii2) > 0:
            if self.sf_neutral:
                temp[ii2] = 1e4*np.ones_like(ii2)
            else:
                temp[ii2] = self.rates.get_temp(density[ii2], ienergy[ii2])
        assert np.all(np.logical_not(np.isnan(temp)))
        return temp

    def _get_interp(self, part_type, segment, nhi=True):
        """Get a neutral hydrogen fraction using a rate network which reads temperature and density of the gas."""
        #Total gas density in protons/cm^3
        density = self.get_code_rhoH(part_type, segment)
        #expecting units of 10^-10 ergs/g
        ienergy = self.absnap.get_data(part_type, "InternalEnergy", segment=segment)*self.units.UnitInternalEnergy_in_cgs/1e10
        ienergy = self._get_ienergy_rescaled(density, ienergy)
        ldensity = np.log(density).astype(np.float32, copy=False)
        lienergy = np.log(ienergy).astype(np.float32, copy=False)
        #Clamp the temperatures : hot gas has the same neutral fraction of 0 anyway.
        ie = np.where(lienergy >= np.max(self.ienergygrid))
        lienergy[ie] = np.max(self.ienergygrid)*0.99
        ie = np.where(lienergy <= np.min(self.ienergygrid))

        lienergy[ie] = np.min(self.ienergygrid)*1.01

        out = np.ones_like(density)
        ii = np.where(ldensity < np.max(self.densgrid))
        #Everything may be above the table, for example if it is all star forming. That is handled by our callers.
        if np.size(ii) == 0:
            return out, np.where(ldensity >= np.max(self.densgrid)), density, ienergy
        if (np.max(self.ienergygrid) < np.max(lienergy[ii])) or (np.min(self.ienergygrid) > np.min(lienergy[ii])):
            raise ValueError("Ienergy out of range: interp %g -> %g. Present: %g -> %g" % (np.min(self.ienergygrid), np.max(self.ienergygrid), np.min(lienergy[ii]), np.max(lienergy[ii])))
        #The spline extrapolates silently below the bottom of the density grid, so check explicitly.
        if np.min(self.densgrid) > np.min(ldensity[ii]):
            raise ValueError("Density out of range: interp %g -> %g. Present: %g -> %g" % (np.min(self.densgrid), np.max(self.densgrid), np.min(ldensity[ii]), np.max(ldensity[ii])))
        #Correct internal energy to the internal energy of a cold cloud if we are on the star forming equation of state.
        if nhi:
            coef = self.lh0coef
        else:
            coef = self.tempcoef

        out[ii] = np.exp(self._eval_interp(coef, ldensity[ii], lienergy[ii]))
        ii2 = np.where(ldensity >= np.max(self.densgrid))
        return out,ii2,density,ienergy

    def get_reproc_HI(self, part_type, segment):
        """Get a neutral hydrogen fraction using a rate network which reads temperature and density of the gas."""
        #expecting units of atoms/cm^3
        nH0, ii2, density, ienergy = self._get_interp(part_type, segment, nhi=True)
        if np.size(ii2) > 0:
            if self.sf_neutral:
                if self.redshift_coverage:
                    #density is the total gas density, but the fit needs hydrogen density.
                    ssnH0 = self._neutral_fraction(0.76*density[ii2], 1e4)
                    nH0[ii2] = ssnH0
                else:
                    nH0[ii2] = 1.
            else:
                nH0[ii2] = self.rates.get_neutral_fraction(density[ii2], ienergy[ii2])

        assert np.all(np.logical_not(np.isnan(nH0)))
        return nH0

    def _get_ienergy_rescaled(self, density, ienergy):
        """Get the internal energy, rescaled to give the desired equation of state.
        Technically the e. of s. normally used is:
            T = T_0 (rho / rho_0)^(gamma-1)
        However in photoionisation equilibrium the electron density depends very weakly
        on the temperature, and so T/T_0 = U/U_0
        So we can just rescale the internal energy:
        when T_0 -> T_0' U -> U * T_0'/T_0.
        Ditto for gamma, when gamma -> gamma' we have:
        U -> U (rho/rho_0) ^(gamma'-gamma)
        Note this means that if any particle lies off the original equation of state,
        it lies off the new one by a similar amount; the dispersion is preserved!
        """
        #Adjust temperature by desired factor, to give desired equation of state.
        omegab = 0.0445
        rhoc = self.units.rho_crit(self.hubble) * (1+self.redshift)**3
        overden = self.units.protonmass * density /(omegab * rhoc)
        ienergy *= self.temp_factor
        #Adjust slope by same factor: note use gamma_factor -1 so gamma_factor = 1 means no change.
        if self.gamma_factor != 1.:

            ienergy *= (overden)**(self.gamma_factor-1.)
        assert np.all(np.logical_not(np.isnan(ienergy)))
        assert np.all(ienergy > 0)

        return ienergy

class RateNetworkSpectra(spectra.Spectra):
    """Generate spectra with a neutral fraction from a rate network.
    hubble: Hubble parameter used to find the gas density. The default, None, uses the value from the snapshot.
    recomb: Recombination rates to use: "V96" (the default), "B06" or "C92". See RateNetwork."""
    def __init__(self, *args, photo_factor = 1, sf_neutral=True,
            selfshield=True, temp_factor = 1, gamma_factor = 1,
            hubble = None, fbar = 0.17,
            treecool_file = "data/TREECOOL_ep_2018p", recomb = "V96", **kwargs):
        kwargs["gasprop"]=RateNetworkGas
        kwargs["sf_neutral"] = sf_neutral
        kwargs["gasprop_args"] = {"photo_factor" : photo_factor,
            "selfshield" : selfshield, "temp_factor" : temp_factor,
            "gamma_factor" : gamma_factor,
            "fbar" : fbar, "treecool_file" : treecool_file, "recomb" : recomb}
        #These override the values Spectra reads from the snapshot, so only pass hubble if it was set.
        if hubble is not None:
            kwargs["gasprop_args"]["hubble"] = hubble
        super().__init__(*args, **kwargs)
