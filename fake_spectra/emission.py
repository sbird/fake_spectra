# -*- coding: utf-8 -*-
"""
Python module for generating fake total emission in a magnitude band along a sightline.

This uses the Arepo/Illustris output GFM_Photometrics to get photometric band data,
which may or may not be accurate.
"""

from __future__ import print_function
import math
import h5py
import numpy as np

from . import spectra as ss
from .near_lines import near_lines

def maginJy(mag, band):
    """Convert a magnitude to flux in Jansky, according to wikipedia's table"""
    bandfluxes = {'U':1810, 'B':4260, 'V':3640,'K':670,'g':3730,'r':4490,'i':4760 ,'z':4810}
    return 10**(mag/(-2.5))*bandfluxes[band]

def apparentflux(DL):
    """Convert flux from absolute magnitudes (flux at 10 pc distance) to apparent flux in Jy.
    DL is luminosity distance in Mpc"""
    return (10/(DL*1e6))**2

def distance(arcsec, redshift, hubble, OmegaM):
    """Find the size of something in comoving kpc/h from the size on the sky in arcseconds.
    """
    #First arcsec to radians
    #2 pi radians -> degrees -> arcminute -> arcsecond
    rad = 2*math.pi/360./60./60. * arcsec
    #Then to physical kpc
    atime = 1./(1+redshift)
    (_, DA, _) = calculator(hubble*100, OmegaM, redshift)
    size = DA * rad * 1000
    #Comoving kpc/h
    size = size /( atime/ hubble)
    return size

class EmissionSpectra(ss.Spectra):
    """Class to compute the emission from stars in B band around the DLA spectrum"""
    def __init__(self, *args, **kwargs):
        #Total flux at 10 pc from the stars near each sightline. The key is (band, pixel size in comoving kpc/h).
        #Must be set first, as the parent class may load a savefile.
        self.stellar = {}
        ss.Spectra.__init__(self, *args, **kwargs)

    def _read_stellar_data(self,fn, band, hhmult=10.):
        """Find the total flux at 10pc from the stars near each sightline, for a single segment."""
        bands = {'U':0, 'B':1, 'V':2,'K':3,'g':4,'r':5,'i':6,'z':7}
        nband = bands[band]
        flux = np.zeros(self.NumLos, dtype=np.float32)
        try:
            pos = self.snapshot_set.get_data(4,"Position", segment = fn).astype(np.float32)
        except KeyError:
            #There are no stars in this segment
            return flux
        #Set each stellar radius to the pixel size
        hh = hhmult*np.ones(np.shape(pos)[0], dtype=np.float32)
        #Find particles we care about
        ind = near_lines(self.box, pos, hh, self.axis, self.cofm, pool=self.pool)
        #Do nothing if there aren't any
        if np.size(ind) == 0:
            return flux
        pos = pos[ind,:]
        hh = hh[ind]
        #Find the magnitude of stars in this band
        emflux = maginJy(self.snapshot_set.get_data(4,"GFM_StellarPhotometrics", segment = fn).astype(np.float32)[ind][:,nband],band)
        for (ii, (ax, cofm)) in enumerate(zip(self.axis, self.cofm)):
            near = near_lines(self.box, pos, hh, np.array([ax,]), np.array([cofm,]), pool=self.pool)
            flux[ii] = np.sum(emflux[near])
        return flux

    def get_emflux(self, band, pixelsz=1):
        """
        Get the total apparent flux in Jy from the stars near each sightline.
        band: rest-frame optical band observed in
        pixelsz: Angular size of the pixels in arcseconds
        """
        dist = distance(pixelsz, 1./self.atime-1, self.hubble, self.OmegaM)
        key = _stellar_key(band, dist)
        if key not in self.stellar:
            emflux = np.zeros(self.NumLos,dtype=np.float32)
            for fn in range(self.snapshot_set.get_n_segments(part_type=4)):
                emflux += self._read_stellar_data(fn, band, dist)
            self.stellar[key] = self._sum_over_ranks(emflux)
        (_,_,DL) = calculator(self.hubble*100, self.OmegaM, 1./self.atime-1)
        #Do not change the stored array
        return self.stellar[key] * apparentflux(DL)

    def _save_file(self, f):
        """Save the stellar fluxes to an open file handle as well as the spectra."""
        grp_grid = f.create_group("stellar")
        self._save_multihash(self.stellar, grp_grid)
        #This closes the file
        ss.Spectra._save_file(self, f)

    def load_savefile(self, savefile=None):
        """Load data from a file"""
        ss.Spectra.load_savefile(self, savefile)
        with h5py.File(savefile, 'r') as f:
            #Files with no version may have stored apparent fluxes instead.
            if "stellar" not in f or f["Header"].attrs.get("version", 0) < 1:
                return
            #There is only one number per sightline, so do not bother to lazy-load.
            for (band, grp) in f["stellar"].items():
                for (dist, flux) in grp.items():
                    self.stellar[_stellar_key(band, float(dist))] = self._load_sightlines(flux)

def _stellar_key(band, dist):
    """Get the key to store a stellar flux with. Round the distance, because the
    scale factor can change by floating point roundoff when it is loaded from a savefile."""
    return (band, float("%.6g" % dist))

def calculator(H0, Omega_M, zz):
    """Compute luminosity distance for a given cosmology. Assumes flatness.
        Freely adapted from James Schombert's python version of Ned Wright's cosmology calculator.
    Inputs:
        H0 - Hubble constant in km/s/Mpc
        Omega_M - Omega_matter
        zz - redshift to compute distances to
    Returns:
        (Comoving distance, angular distancem luminosity distance) (all in physical Mpc)"""

    light = 299792.458 # speed of light in km/sec
    h = H0/100.
    WR = 4.165E-5/(h*h)   # includes 3 massless neutrino species, T0 = 2.72528
    #Assume flat
    WV = 1- Omega_M-WR
    #scale factor to compute distance to
    az = 1.0/(1.+zz)
    n=1000         # number of points in integrals

    # do integral over a=1/(1+z) from az to 1 in n steps, midpoint rule
    a = np.logspace(np.log10(az), 0, n)
    a2H = a*a*np.sqrt(Omega_M/a**3+WR/(a**4)+WV)
    #Comoving distance
    DCMR = np.trapezoid(1./a2H, a)
    #In Mpc
    DC_Mpc = (light/H0) * DCMR
    # angular size distance In Mpc
    DA_Mpc = (light/H0)*az*DCMR
    #Luminosity distance in Mpc
    DL_Mpc = DA_Mpc/(az*az)

    #print 'The comoving radial distance is %1.1f' % DC_Mpc + ' Mpc'
    #print 'The angular size distance D_A is ' + '%1.1f' % DA_Mpc + ' Mpc'
    #print 'The luminosity distance D_L is ' + '%1.1f' % DL_Mpc + ' Mpc'
    return (DC_Mpc, DA_Mpc, DL_Mpc)
