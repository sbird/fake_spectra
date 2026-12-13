# -*- coding: utf-8 -*-
"""Class to gather and analyse various metal line statistics"""

import math
import os.path as path
import numpy as np
import h5py

from . import abstractsnapshot as absn
from . import spectra
from . import halocat

class HaloSpectra(spectra.Spectra):
    """Generate spectra from simulation snapshot which are near to galactic halos."""
    def __init__(self,num, base, repeat = 1, min_mass = 1e9, max_mass=1e11, res = None, offset=1., savefile="halo_spectra.hdf5", savedir=None, cdir=None, **kwargs):
        """
        Parameters:
            num - Snapshot number
            base - Simulation directory. Should contain the halo catalogue as well as the snapshot.
            repeat - Number of sightlines for each halo
            min_mass, max_mass - Range of halo masses (M_200 crit) to use, in M_sun/h
            res - Pixel width in km/s. If generating new spectra and neither this nor nbins is set, use 1 km/s.
            offset - Maximum distance between the sightline and the halo center, in virial radii.
            savefile, savedir - Place to save spectra. If this file already exists and contains halos it
                    is loaded, and the halo selection arguments are not used.
            kwargs - Extra arguments for Spectra
        """
        if kwargs.get("sightlines") is not None:
            raise NotImplementedError("HaloSpectra cannot load a subset of the sightlines")
        if savedir is None:
            savedir = path.join(base,"snapdir_"+str(num).rjust(3,'0'))
            #Same default as Spectra
            if not path.exists(savedir):
                savedir = path.join(base, "SPECTRA_"+str(num).rjust(3, '0'))
        try:
            self._load_halos(path.join(savedir, savefile))
            #The sightlines will also be loaded from the savefile
            (cofm, axis) = (None, None)
            reload_file = False
        except (IOError, KeyError):
            reload_file = True
            if res is None and kwargs.get("nbins") is None:
                res = 1.
            #We need the box size to find the sightline positions.
            snap = absn.AbstractSnapshotFactory(num, base)
            self.box = snap.get_header_attr("BoxSize")
            #The halo catalogue is in the same units as the snapshot
            units = kwargs.get("units")
            if units is None:
                units = snap.get_units()
            del snap
            #Load halos to push lines through them
            (_, self.sub_mass, cofm, self.sub_radii) = halocat.find_wanted_halos(num, base, min_mass*units.SolarMass_in_g/units.UnitMass_in_g, units=units, box=self.box)
            ii = np.where(self.sub_mass < max_mass)
            self.sub_mass = self.sub_mass[ii]
            self.sub_radii = self.sub_radii[ii]
            self.sub_cofm = np.array(cofm[ii], dtype=np.float64)
            if np.size(self.sub_mass) == 0:
                raise ValueError("No halos found with masses between %g and %g M_sun/h" % (min_mass, max_mass))
            self.repeat = repeat
            self.NumLos = np.size(self.sub_mass)*repeat
            #All through x axis
            axis = np.ones(self.NumLos)
            #Re-seed for repeatability
            np.random.seed(23)
            cofm = self.get_cofm(offset)
        spectra.Spectra.__init__(self,num, base, cofm, axis, res=res, savefile=savefile, savedir=savedir, reload_file=reload_file, cdir=cdir, **kwargs)

    def get_cofm(self, offset=1, *, num = None):
        """Find a bunch more sightlines"""
        if num != None:
            raise NotImplementedError
        cofm = np.repeat(self.sub_cofm,self.repeat,axis=0)
        #Perturb the sightlines within a sphere of the virial radius.
        maxr = self.sub_radii*offset
        #Generate random sphericals
        theta = 2*math.pi*np.random.random_sample(self.NumLos)-math.pi
        phi = 2*math.pi*np.random.random_sample(self.NumLos)
        rr = np.repeat(maxr,self.repeat)*np.random.random_sample(self.NumLos)
        #Add them to halo centers
        cofm[:,0]+=rr*np.sin(theta)*np.cos(phi)
        cofm[:,1]+=rr*np.sin(theta)*np.sin(phi)
        cofm[:,2]+=rr*np.cos(theta)
        #Sightlines must be inside the periodic box
        return np.mod(cofm, self.box)

    def _save_file(self, f):
        """Save the halo data to an open file handle as well as the spectra."""
        grp = f.create_group("halos")
        grp["radii"] = self.sub_radii
        grp["cofm"] = self.sub_cofm
        grp["mass"] = self.sub_mass
        grp.attrs["repeat"] = self.repeat
        grp.attrs["NumLos"] = self.NumLos
        #This closes the file
        spectra.Spectra._save_file(self, f)

    def _load_halos(self, savefile):
        """Load the halo data only from a savefile"""
        with h5py.File(savefile,'r') as f:
            grp = f["halos"]
            self.sub_radii = np.array(grp["radii"])
            self.sub_cofm = np.array(grp["cofm"])
            self.sub_mass = np.array(grp["mass"])
            self.repeat = grp.attrs["repeat"]
            self.NumLos = grp.attrs["NumLos"]

    def load_savefile(self,savefile=None):
        """Load data from a file"""
        self._load_halos(savefile)
        spectra.Spectra.load_savefile(self, savefile)

    def find_associated_halo(self, num):
        """Find the halo sightline num is associated with"""
        nh = num // self.repeat
        return (nh, self.sub_mass[nh], self.sub_cofm[nh,:], self.sub_radii[nh])

    def line_offsets(self):
        """Find the minimum distance between each line and its parent halo"""
        hcofm = np.array([self.find_associated_halo(ii)[2] for ii in range(self.NumLos)])
        hrad = np.array([self.find_associated_halo(ii)[3] for ii in range(self.NumLos)])
        hpos = self.get_spectra_proj_pos(cofm=hcofm)
        lpos = self.get_spectra_proj_pos()
        dist = np.abs(hpos-lpos)
        #The box is periodic
        dist = np.minimum(dist, self.box-dist)
        return np.sqrt(np.sum(dist**2,axis=1))/hrad

    def load_halo(self):
        """Do nothing - halos already loaded"""
        return

    def replace_not_DLA(self, ndla, thresh=10**20.3, elem="H", ion=1):
        """Do nothing"""
        return
