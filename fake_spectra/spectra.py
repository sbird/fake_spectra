# -*- coding: utf-8 -*-
"""Python module for generating fake spectra from an N-body catalogue.

Note in Arepo we have GFM_Metals and GFM_Metallicity.

GFM_Metallicity is the total mass in species not H or He
per unit gas mass (and is used for cooling).

GFM_Metals is a 9-component array of species:
H, He, C, N, O, Ne, Mg, Si, Fe

Because these are not all the species, GFM_Metals will not sum to 1
and sum(GFM_Metals[2:])  < GFM_Metallicity

However, it should be true that
sum(GFM_Metals[:2]) +  GFM_Metallicity ~ 1

Also note that there is some instability at very low metallicities - the code will often return +-1e-20.
"""

from __future__ import print_function
import os
from os import path
import shutil
import weakref
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import h5py

from . import abstractsnapshot as absn
from . import gas_properties
from . import line_data
from . import unitsystem
from . import voigtfit
from . import spec_utils
from . import fluxstatistics as fstat
from ._spectra_priv import _Particle_Interpolate, _Near_Cells

from .cloudy_tables import convert_cloudy
def _get_cloudy_table(red, cdir=None):
    """Get the cloudy table if we didn't already"""
    #Generate cloudy tables
    if cdir is None:
        return convert_cloudy.CloudyTable(red)
    return convert_cloudy.CloudyTable(red, cdir)

#Version of the savefile format, stored in the file header.
#Version 0: files with no version in the header. Number densities were computed using atomic
#           weights in amu as though they were in units of the proton mass, and so are 0.7% low.
#           Velocities are too low by sqrt(a), because the conversion to peculiar velocity was done twice.
#           Column densities and velocities are corrected when they are loaded.
#Version 1: first version to be stored. Number densities use the correct atomic masses
#           and velocities are physical peculiar velocities. The unit system is in the header.
SAVEFILE_VERSION = 1
#The attributes of UnitSystem which define it, stored in the savefile header.
UNIT_NAMES = ("UnitLength_in_cm", "UnitMass_in_g", "UnitVelocity_in_cm_per_s")

class Spectra:
    """Class to interpolate particle densities along a line of sight and calculate their absorption
        Arguments:
            num - Snapshot number
            base - Name of base directory for snapshot
            cofm - table of los positions, as [n, 3] shape array. Can be None if reloading from a savefile.
                   The box is periodic, so positions outside it are the same as those one box length away.
            axis - axis along which to put the sightline. Can be None if reloading from a savefile.
        Optional arguments:
            nbins - Number of pixels in each spectrum. If set, res is not used when making new spectra.
            res - Pixel width of the spectrum in km/s. If neither this nor nbins is set, new spectra use 1 km/s.
                  If loading from a savefile, the pixel width is that of the file, and if this is set it must match.
            spec_res - Resolution of the simulated spectrograph in km/s. Note this is not the pixel width.
                       Spectra will be convolved with a Gaussian of this rms on loading from disc.
            cdir - Directory containing cloudy tables.
            savefile - name of file to save spectra to.
            savedir - Directory of file to save spectra to.
            reload_file - if true, ignore save spectra and regenerate from the snapshot.
            load_halo - Whether to load the halo catalogue
            units - If not None, UnitSystem instance which overrides the units read from the simulation.
                    If None, use the units in the snapshot header, or kpc/h, 10^10 M_sun/h and km/s if it has none.
                    The units are stored in the savefile, so are not needed when reloading from it.
            sf_neutral - bug fix for certain Gadget versions. See gas_properties.py
            quiet - Whether to output debug messages
            load_snapshot - Does nothing, preserved for backwards compatibility
            gasprop - Name (not instance!) of class to compute neutral fractions and temperatures.
                      It should inherit from gas_properties.GasProperties and provide get_reproc_HI
                      for neutral fractions and get_temp for temperatures.
                      Default is gas_properties.GasProperties which reads both of these from the particle output.
            gasprop_args - Dictionary of extra arguments to be fed to gasprop, if gasprop is not the default.
            kernel - Interpolation method to use. The default is to select the method based on the type of simulation:
                     this will use the Voronoi kernel if we are Arepo and an SPH kernel for Gadget.
                     Other options are "voronoi" which forces the Voronoi kernel, "tophat" which forces a flat tophat
                     kernel (a back up for large Arepo simulations, which takes less memory) "quintic" for a quintic SPH kernel as used in modern SPH
                     and "cubic" or "sph" for an old-school cubic SPH kernel.
                     HDF5 snapshots do not say which SPH kernel they used, and we assume it is cubic:
                     set "quintic" for a Gadget-3 compiled with QUINTIC_KERNEL.
                     Note "tophat" smooths the gas over about four neighbouring cells, which suppresses small-scale
                     structure in the spectra, even after rescaling to the mean flux. "voronoi" does not, but it
                     reads the positions twice and gathers every cell near a sightline in one place, which takes more memory.
                     It works with MPI: the ranks share out the sightlines.
            use_external_Hz - user provided value for H(z) [km/s/Mpc] to be used
                     when converting comoving to velocity units.
                     If not proviced, will assume flat LCDM and compute it.
            sightlines - Restrict the object to a subset of the sightlines in the savefile:
                     either a slice or a sorted array of indices. Only these sightlines are
                     read from disc, so a large file can be used without the memory to hold
                     all of it. Everything per-sightline (cofm, axis, NumLos, and the lazily
                     loaded optical depths and column densities) refers to the subset.
                     To save the subset, first change self.savefile: save_file will not replace the full file.
    """
    def __init__(self, num, base, cofm, axis, MPI=None, nbins=None, res=None, cdir=None, savefile="spectra.hdf5",
                 savedir=None, reload_file=False, spec_res = 0,load_halo=False, units=None, sf_neutral=True, turn_off_selfshield=False,
                 quiet=False, load_snapshot=True, gasprop=None, gasprop_args=None, kernel=None, use_external_Hz=None,
                 sightlines=None):

        #Present for compatibility. Functionality moved to HaloAssignedSpectra
        _= load_halo
        self.num = num
        self.base = base
        # Adpot the MPI communiactor if desired
        self.MPI = MPI
        if MPI is not None:
            self.comm = MPI.COMM_WORLD
            self.rank = self.comm.Get_rank()
            self.size = self.comm.Get_size()
        else :
            self.comm = None
            self.rank = 0
            self.size = 1
        #The unit system. If None, this is set from the snapshot or savefile below.
        self.units = units
        #Empty dictionary to add results to
        self.tau_obs = {}
        self.tau = {}
        #Weak references to the arrays in self.tau which are the same as those in self.loadfile. See _take_tau.
        self._saved_tau = {}
        self.sfr = {}
        self.vel_widths = {}
        self.absorber_width = {}
        self.colden = {}
        self.velocity = {}
        self.temp = {}
        self.dens_weight_dens = {}
        #The sightlines to read from the savefile, None for all of them.
        if sightlines is not None and reload_file:
            raise ValueError("sightlines selects a subset of a savefile, so it cannot be used with reload_file")
        self.sightlines = sightlines

        self.discarded=0
        self.npart=0

        #Worker threads for the flux statistics and the damping wings. The numpy and
        #scipy calls they are given release the GIL, so they do real work in parallel.
        #Set to None to not use them.
        self.pool = ThreadPoolExecutor(max_workers=spec_utils.cpu_count())

        self.turn_off_selfshield = turn_off_selfshield

        self.spec_res = spec_res
        self.cdir = cdir
        #Minimum length of spectra within which to look at metal absorption (in km/s)
        self.minwidth = 500.
        #Stopping criterion for optical depth: if a particle is adding less
        #than this to a pixel, stop the integration.
        #For metal lines a value 10^5 times smaller than this is used: see _do_interpolation_work.
        #The stopping criterion only affects the thermal core of the line, as the damping wings
        #are added to the finished spectrum: see _finish_tau.
        self.tautail = 1e-8
        try:
            self.snapshot_set = absn.AbstractSnapshotFactory(num, base, comm=self.comm)
            #Set up the kernel
            if kernel is None:
                self.kernel_int = self.snapshot_set.get_kernel()
            elif kernel == "voronoi":
                self.kernel_int = 2
            elif kernel == "tophat":
                self.kernel_int = 0
            elif kernel == "quintic":
                self.kernel_int = 3
            elif kernel == "cubic":
                #Cubic SPH kernel
                self.kernel_int = 1
            elif kernel == "sph":
                self.kernel_int = 1
            else:
                raise ValueError("Unrecognised kernel: %s. Supported are voronoi, tophat, quintic, cubic and sph." % kernel)
        except IOError:
            pass
        if savedir is None:
            #Use snapdir if exists, otherwise use SPEC_
            savedir = path.join(base, "snapdir_"+str(num).rjust(3, '0'))
            #Make sure savedir exists.
            if not path.exists(savedir):
                savedir = path.join(base, "SPECTRA_"+str(num).rjust(3, '0'))
        self.savefile = path.join(savedir, savefile)

        #Snapshot data
        if reload_file:
            if not quiet:
                print("Reloading from snapshot (will save to: ", self.savefile, " )", flush=True)
            #Check this before converting, or we just get an AttributeError.
            if cofm is None or axis is None:
                raise RuntimeError("None was passed for cofm or axis. If you are trying to load from a savefile, use reload_file=False.")
            #Make sure the obvious syntax for a single sightline works
            if np.shape(cofm) == (3,):
                cofm = np.array([cofm,])
            self.cofm = cofm.astype(np.float64)
            if np.shape(axis) == ():
                axis = np.array([axis])
            self.axis = axis.astype(np.int32)
            try:
                self.npart = self.snapshot_set.get_npart()
                #If we got here without a snapshot_set, we really have an IOError
            except AttributeError as ae:
                raise IOError("Unable to load snapshot ", num, base) from ae
            self.box = self.snapshot_set.get_header_attr("BoxSize")
            self.atime = self.snapshot_set.get_header_attr("Time")
            self.red = 1/self.atime - 1.
            self.hubble = self.snapshot_set.get_header_attr("HubbleParam")
            self.OmegaM = self.snapshot_set.get_header_attr("Omega0")
            self.OmegaLambda = self.snapshot_set.get_header_attr("OmegaLambda")
            #Calculate omega_baryon (approximately only for HDF5)
            self.omegab = self.snapshot_set.get_omega_baryon()
            #Get the unit system, unless the user chose one.
            if self.units is None:
                self.units = self.snapshot_set.get_units()
            #user defined Hubble parameter at the relevant redshift [km/s/Mpc]
            if use_external_Hz:
                self.Hz=use_external_Hz
                if not quiet:
                    print('Use external value of H(z)=',self.Hz)
            else:
                #if not specified, H(z) will be computed later
                self.Hz=None
        else:
            if not quiet:
                print("Reading pre-computed spectra (from file", self.savefile, " )", flush=True)
            self.load_savefile(self.savefile)

        # Conversion factors from internal units
        self.rscale = (self.units.UnitLength_in_cm*self.atime)/self.hubble
        #Convert comoving internal units to physical km/s.
        if self.Hz is None:
            #Assume flat LCDM cosmology to compute H(z) (in km/s/Mpc)
            self.Hz = 100.0*self.hubble * np.sqrt(self.OmegaM/self.atime**3 + self.OmegaLambda)
        #Numerical constant is 1 Mpc in cm.
        self.velfac = self.rscale * self.Hz / 3.085678e24
        self.vmax = self.box * self.velfac # box size (physical kms^-1)
        self.NumLos = np.size(self.axis)
        # specify pixel width and number of pixels in spectra
        if reload_file:
            if nbins is not None:
                self.nbins = nbins
            else:
                if res is None:
                    res = 1.
                # nbins must be an integer
                self.nbins=int(self.vmax/res)
            # velocity bin size (kms^-1)
            self.dvbin = self.vmax / (1.*self.nbins)
        else:
            # self.nbins already set from file
            self.dvbin = self.vmax / (1.*self.nbins)
            # check if you asked for different pixel width
            if res is not None:
                assert np.isclose(self.dvbin,res,rtol=1e-2),'pixel width error'
            # check if you asked for different H(z) than the one in the file
            if use_external_Hz:
                assert np.isclose(self.Hz,use_external_Hz,rtol=1e-4),'Hz error'
        #Species we can use: Z is total metallicity
        self.species = ['H', 'He', 'C', 'N', 'O', 'Ne', 'Mg', 'Si', 'Fe', 'Z']
        #Solar abundances from Asplund 2009 / Grevasse 2010 (which is used in Cloudy 13, Hazy Table 7.4).
        self.solar = {"H":1, "He":0.0851, "C":2.69e-4, "N":6.76e-5, "O":4.9e-4, "Ne":8.51e-5, "Mg":3.98e-5, "Si":3.24e-5, "Fe":3.16e-5}
        # Total solar metallicity is from Asplund 2009 0909.0948
        # Note the solar metallicity is the mass fraction of metals
        # divided by the mass fraction of hydrogen
        self.solarz = 0.0134/0.7381
        #Line data
        self.lines = line_data.LineData()
        #Load the class for computing gas properties such as temperature from the raw simulation.
        if gasprop is None:
            gasprop = gas_properties.GasProperties
        try:
            gprop_args = {"redshift" : self.red, "absnap" : self.snapshot_set, "hubble": self.hubble, "units": self.units, "sf_neutral": sf_neutral}
            if gasprop_args is not None:
                gprop_args.update(gasprop_args)
            self.gasprop = gasprop(**gprop_args)
            #Share the worker threads with the gas properties class. Set as an attribute
            #rather than a constructor argument so that gasprop classes which do not use
            #a pool (including the default one) need not accept it.
            self.gasprop.pool = self.pool
        except AttributeError:
            #Occurs if we didn't load a snapshot
            pass
        if not quiet:
            print(self.NumLos, " sightlines. resolution: ", self.dvbin, " z=", self.red)

    def save_file(self):
        """
        Saves spectra to a file, because they are slow to generate.
        File is by default to be $snap_dir/snapdir_$snapnum/spectra.hdf5.
        Rank = 0 saves the full spectra.
        If we loaded only some of the sightlines in a file, we cannot save to that file, as the others would be lost.
        Change self.savefile to save them to a new file.
        """
        if self.sightlines is not None and path.realpath(self.savefile) == path.realpath(self.loadfile):
            raise ValueError("Only some of the sightlines were loaded from "+self.savefile+", so saving would lose the others. "
                             "Set savefile to a different path to save only these sightlines.")
        if self.rank == 0:
            #We should make sure we have loaded all lazy-loaded things first.
            self._load_all_saved()
            #Make sure the directory exists
            if not path.exists(path.dirname(self.savefile)):
                os.mkdir(path.dirname(self.savefile))
            #Make a backup.
            if path.exists(self.savefile):
                shutil.move(self.savefile, self.savefile+".backup")
            try:
                f = h5py.File(self.savefile, 'w')
            except IOError as io:
                raise IOError("Could not open ", self.savefile, " for writing") from io
            self._save_file(f)
            #Everything can now be read again from the new file. If it has only some of the sightlines
            #in loadfile, self.sightlines is not right for it, so continue to use loadfile.
            if self.sightlines is None:
                self.loadfile = self.savefile
                self._saved_tau = {key: weakref.ref(tau) for (key, tau) in self.tau.items()}

    def _save_file(self, f):
        """Saves to an open file handle, so it can be called by child classes which may want to save extra data."""
        grp = f.create_group("Header")
        grp.attrs["version"] = SAVEFILE_VERSION
        grp.attrs["redshift"] = self.red
        grp.attrs["nbins"] = self.nbins
        grp.attrs["hubble"] = self.hubble
        grp.attrs["box"] = self.box
        grp.attrs["omegam"] = self.OmegaM
        grp.attrs["omegab"] = self.omegab
        grp.attrs["omegal"] = self.OmegaLambda
        grp.attrs["discarded"] = self.discarded
        grp.attrs["npart"] = self.npart
        grp.attrs["Hz"] = self.Hz
        for name in UNIT_NAMES:
            grp.attrs[name] = getattr(self.units, name)
        grp = f.create_group("spectra")
        grp["cofm"] = self.cofm
        grp["axis"] = self.axis
        #Observer tau is the strongest unsaturated line
        grp_grid = f.create_group("tau_obs")
        self._save_multihash(self.tau_obs, grp_grid)
        #Optical depth in specific lines
        grp_grid = f.create_group("tau")
        self._save_multihash(self.tau, grp_grid)
        #Column density
        grp_grid = f.create_group("colden")
        self._save_multihash(self.colden, grp_grid)
        #Velocity
        grp_grid = f.create_group("velocity")
        self._save_multihash(self.velocity, grp_grid)
        #Temperature
        grp_grid = f.create_group("temperature")
        self._save_multihash(self.temp, grp_grid)
        #This was never filled, but older versions need it to load the file.
        f.create_group("num_important")
        #Density weighted density for each spectrum:
        #see get_dens_weighted_density for a description of what this is.
        grp_grid = f.create_group("density_weight_density")
        self._save_multihash(self.dens_weight_dens, grp_grid)
        f.close()

    def _load_all_saved(self):
        """Load every lazy-loaded array written by _save_file. This must be done before replacing the
        savefile, or the placeholders will be saved instead of the data. Any error is deliberately not
        caught, so that we never replace a savefile we could not read."""
        self._load_all_multihash(self.tau_obs, "tau_obs")
        self._load_all_multihash(self.tau, "tau")
        self._load_all_multihash(self.colden, "colden")
        self._load_all_multihash(self.velocity, "velocity")
        self._load_all_multihash(self.temp, "temperature")
        self._load_all_multihash(self.dens_weight_dens, "density_weight_density")

    def _load_all_multihash(self, array, array_name):
        """Do all allowed lazy-loading for an array.
        """
        for key in list(array.keys()):
            self._really_load_array(key, array, array_name)

    def _save_multihash(self, save_array, grp):
        """Save an array using a tuple key, like save_array[(elem, ion, line)]
        to a hierarchy of hdf groups below grp"""
        for (key, value) in save_array.items():
            #Create directory hierarchy recursively
            gg = grp
            for ii in range(np.size(key)-1):
                try:
                    gg = gg[str(key[ii])]
                except KeyError:
                    gg.create_group(str(key[ii]))
                    gg = gg[str(key[ii])]
            #Delete old dataset if present
            try:
                del gg[str(key[-1])]
            except KeyError:
                pass
            #Save the dataset
            gg.create_dataset(str(key[-1]), data=value)

    def _load_sightlines(self, dataset):
        """Read a dataset with one row per sightline from the savefile, restricted to
        the sightlines this object was asked for. Reading a subset from the file is
        much cheaper than reading everything and throwing most of it away.
        Note getattr: a child class may load a savefile before calling our __init__."""
        sightlines = getattr(self, "sightlines", None)
        if sightlines is None:
            return dataset[:]
        return dataset[sightlines]

    def _really_load_array(self, key, array, array_name):
        """Replace a lazy-loaded array with the real one from disc"""
        #First check it was not already loaded
        if np.size(array[key]) > 1:
            return
        #If not, load it. Note savefile may have been changed, to save to a new file.
        f = h5py.File(self.loadfile, 'r')
        if np.size(key) == 2:
            array[key] = self._load_sightlines(f[array_name][str(key[0])][str(key[1])])
        elif np.size(key) == 3:
            array[key] = self._load_sightlines(f[array_name][str(key[0])][str(key[1])][str(key[2])])
        else:
            raise ValueError("Not supported")
        #Correct arrays from old files, which have no version. See SAVEFILE_VERSION.
        version = f["Header"].attrs.get("version", 0)
        #The total metal column, "Z", does not use an atomic mass and so was always correct.
        if array_name == "colden" and key[0] != "Z" and version < 1:
            array[key] = array[key] * line_data.PROTON_MASS_AMU
        if array_name == "velocity" and version < 1:
            array[key] = array[key] / np.sqrt(self.atime)
        f.close()
        if array_name == "tau":
            self._saved_tau[key] = weakref.ref(array[key])

    def add_noise(self, snr, flux, spec_num=-1):
        """Compute a Gaussian noise vector from the flux variance and the SNR, as computed from optical depth
        Parameters:
        snr : an array of signal to noise ratio (constant along each sightine)
        flux : an array of spectra (flux)  we want to add noise to
        spec_num : the index to spectra we want to add noise to. Leave it as -1 to add the noise to all spectra.
        Returns (flux, noise), where noise has the same shape as the flux passed in.
        """
        lines = 1
        if np.size(np.shape(flux)) > 1:
            lines = np.shape(flux)[0]
        #This is to get around the type rules.
        if lines == 1:
            #This ensures that we always get the same noise for the same spectrum
            np.random.seed(42 if spec_num < 0 else spec_num)
            noise_array = np.random.normal(0, 1./snr[spec_num], self.nbins)
            flux += noise_array
        else:
            noise_array = np.empty([lines, self.nbins])
            for ii in range(lines):
                np.random.seed(ii)
                noise_array[ii] = np.random.normal(0, 1./snr[ii], self.nbins)
                flux[ii] += noise_array[ii]
        return (flux, noise_array)


    def add_cont_error(self, CE, flux, spec_num=-1, u_delta=0.6, l_delta=-0.6):
        """Adding the Continuum error to spectra. If you want to add both random noise and continuum error, first add
        the continuum error and then the random noise. Follow the prescription in eq 2 of arxiv:2112.03930:
        F_obs = F_sim / (1 + delta) and delta = Gaussian(0, CE) where delta_L < delta < delta_u
        Parameters:
        CE : the stdev of the gaussian noise
        flux : an array of spectra (flux)  we want to add noise to
        spec_num : the index to spectra we want to add nose to. Leave it as -1 to add the noise to all spectra.
        u_delta, l_delta : upper and lower limit of the delta parameter
        """
        lines = 1
        if np.size(np.shape(flux)) > 1:
            lines = np.shape(flux)[0]
        #This is to get around the type rules
        if lines == 1:
            #This ensures that we always get the same noise for the same spectrum and is differen from seed for rand noise
            np.random.seed(2*(85 if spec_num < 0 else spec_num+1))
            delta = np.random.normal(0, CE[spec_num])
            # Use lower and upper limit of delta from 2sigma for the highest CE in the survey
            while (delta < l_delta) or (delta > u_delta):
                delta = np.random.normal(0, CE[spec_num])
            flux /= (1.0 + delta)
        else:
            delta = np.empty(lines)
            for ii in range(lines):
                np.random.seed(2*ii+1)
                delta[ii] = np.random.normal(0, CE[ii])
                while (delta[ii] < l_delta) or (delta[ii] > u_delta):
                    delta[ii] = np.random.normal(0, CE[ii])
                flux[ii,:] /= (1.0 + delta[ii])
        return (flux , delta)


    def load_savefile(self, savefile=None):
        """Load data from a file"""
        #Name of savefile
        try:
            f = h5py.File(savefile, 'r')
        except IOError as io:
            raise IOError("Could not read saved data from: "+savefile+". If the file does not exist, try using reload_file=True") from io
        #The file to read lazy-loaded arrays from
        self.loadfile = savefile
        self._saved_tau = {}
        with f:
            grid_file = f["Header"]
            self.red = grid_file.attrs["redshift"]
            self.atime = 1./(1+self.red)
            self.OmegaM = grid_file.attrs["omegam"]
            self.nbins = grid_file.attrs["nbins"]
            self.omegab = grid_file.attrs["omegab"]
            self.OmegaLambda = grid_file.attrs["omegal"]
            self.hubble = grid_file.attrs["hubble"]
            self.npart = np.array(grid_file.attrs["npart"])
            self.box = grid_file.attrs["box"]
            self.discarded = grid_file.attrs["discarded"]
            grp = f["colden"]
            for elem in grp.keys():
                for ion in grp[elem].keys():
                    self.colden[(elem, int(ion))] = np.array([0])
            grp = f["tau_obs"]
            for elem in grp.keys():
                for ion in grp[elem].keys():
                    self.tau_obs[(elem, int(ion))] = np.array([0])
            grp = f["tau"]
            for elem in grp.keys():
                for ion in grp[elem].keys():
                    for line in grp[elem][ion].keys():
                        self.tau[(elem, int(ion), int(float(line)))] = np.array([0])
            try:
                grp = f["velocity"]
                for elem in grp.keys():
                    for ion in grp[elem].keys():
                        self.velocity[(elem, int(ion))] = np.array([0])
            except KeyError:
                pass
            try:
                grp = f["temperature"]
                for elem in grp.keys():
                    for ion in grp[elem].keys():
                        self.temp[(elem, int(ion))] = np.array([0])
            except KeyError:
                pass
            try:
                grp = f["density_weight_density"]
                for elem in grp.keys():
                    for ion in grp[elem].keys():
                        self.dens_weight_dens[(elem, int(ion))] = np.array([0])
            except KeyError:
                pass
            grp = f["spectra"]
            self.cofm = self._load_sightlines(grp["cofm"])
            self.axis = self._load_sightlines(grp["axis"])
            # older files might not have Hz stored
            if "Hz" in grid_file.attrs:
                self.Hz = grid_file.attrs["Hz"]
            else:
                self.Hz = None
            self._load_units(grid_file)

    def _load_units(self, header):
        """Set the unit system from the header of a savefile."""
        #Note getattr: as for _load_sightlines
        units = getattr(self, "units", None)
        if all(name in header.attrs for name in UNIT_NAMES):
            self.units = unitsystem.UnitSystem(**{name : header.attrs[name] for name in UNIT_NAMES})
            #The spectra were computed with the units in the file, so it is too late to change them.
            if units is not None:
                for name in UNIT_NAMES:
                    if not np.isclose(getattr(units, name), getattr(self.units, name), rtol=1e-4, atol=0):
                        raise ValueError("%s is %g, but the savefile used %g. Use reload_file=True to change the units." %
                                         (name, getattr(units, name), getattr(self.units, name)))
        elif units is None:
            #Older files do not have the units stored, but used those of the snapshot.
            try:
                self.units = self.snapshot_set.get_units()
            except AttributeError:
                #There is no snapshot
                self.units = unitsystem.UnitSystem()

    def _need_temp(self, elem, ion, get_tau):
        """Do we need to load the temperature? It is used for the line width when computing tau,
        and by the cloudy table for every ion except the HI special case, which has its own
        neutral fraction. Note H is not special for ions other than HI."""
        return get_tau or (ion != -1 and not (elem == 'H' and ion == 1))

    def _get_n_interp_segments(self):
        """Get the number of segments to interpolate separately and add together.
        The voronoi kernel needs every cell near a sightline at once to build the mesh, so there is only one:
        see _read_interp_data."""
        if self.kernel_int == 2:
            return 1
        return self.snapshot_set.get_n_segments(part_type=0)

    def _mpi_size(self):
        """Number of MPI ranks sharing the work"""
        if self.MPI is None:
            return 1
        return self.comm.Get_size()

    def _allgather(self, array):
        """Join an array from every rank along the first axis, in order of rank. Every rank needs the whole result.
        The arrays must all have the same trailing shape: they are sent as doubles. Collective."""
        array = np.ascontiguousarray(array, dtype=np.float64)
        if self._mpi_size() == 1:
            return array
        counts = self.comm.allgather(array.size)
        rowsize = max(1, int(np.prod(array.shape[1:])))
        result = np.empty((sum(counts)//rowsize,) + array.shape[1:], dtype=np.float64)
        self.comm.Allgatherv(array, [result, counts])
        return result

    def _near_cells(self, pos, hh, voronoi):
        """Sorted indices of the particles near any sightline: within a smoothing length, or,
        with voronoi, those whose Voronoi cells may own part of a sightline."""
        return _Near_Cells(self.box, int(voronoi), np.asarray(pos, dtype=np.float64), np.asarray(hh, dtype=np.float64), self.axis, self.cofm)

    def _read_interp_data(self, fn, elem, ion, get_tau, get_species_den=False):
        """Read the particle data for one of the segments counted by _get_n_interp_segments.
        This is a single snapshot segment, except for the voronoi kernel, where it is every cell, on every rank,
        whose Voronoi cell may own part of a sightline: see _read_voronoi_data.
        Arguments and return values are the same as _read_particle_data."""
        if self.kernel_int != 2:
            return self._read_particle_data(fn, elem, ion, get_tau, get_species_den=get_species_den)
        return self._read_voronoi_data(elem, ion, get_tau, get_species_den)

    def _read_voronoi_data(self, elem, ion, get_tau, get_species_den):
        """Find every cell in the snapshot whose Voronoi cell may own part of a sightline, and gather them on every rank.
        This is what IndexTable::get_near_cells would find from the whole snapshot, without holding it all at once.

        That works in two steps. The cells within a smoothing length of a sightline are found by testing each
        cell on its own, so each rank can find its own. Together these divide each line between them, and
        any other cell which owns part of it must be closer than one of them at an edge of this division.
        So once every rank has all of them, it can find which of its own cells are closer, and the
        result is the same as from every cell at once. Collective: every rank must call it."""
        nsegments = self.snapshot_set.get_n_segments(part_type=0)
        #First the cells within a smoothing length, from every rank.
        near = []
        (near_pos, near_hh) = ([np.empty((0, 3))], [np.empty(0)])
        npart = 0
        for fn in range(nsegments):
            pos = self.snapshot_set.get_data(0, "Position", segment=fn)
            hh = self.snapshot_set.get_smooth_length(0, segment=fn)
            npart += np.size(hh)
            near.append(self._near_cells(pos, hh, False))
            near_pos.append(np.asarray(pos[near[-1]], dtype=np.float64))
            near_hh.append(np.asarray(hh[near[-1]], dtype=np.float64))
            del pos, hh
        if self._mpi_size() > 1:
            npart = sum(self.comm.allgather(npart))
        #There is no gas at all, so this is the empty sentinel on every rank. If there is gas,
        #but nothing within a smoothing length of a sightline, the search below raises an error.
        if npart == 0:
            return self._read_particle_data(nsegments, elem, ion, get_tau, get_species_den=get_species_den)
        near_pos = self._allgather(np.concatenate(near_pos))
        near_hh = self._allgather(np.concatenate(near_hh))
        nnear = len(near_hh)
        #Which arrays to gather. Velocity and temperature are dummies unless we asked for them.
        need_temp = self._need_temp(elem, ion, get_tau)
        names = [0, 2, 4] + ([1] if get_tau else []) + ([3] if need_temp else []) + ([6] if get_species_den else [])
        shapes = {0: (0, 3), 1: (0, 3)}
        kept = {nn: [np.empty(shapes.get(nn, (0,)))] for nn in names}
        amumass = False
        #Every rank must search at least once, so that if a sightline has nothing near it, every rank raises the error.
        for fn in range(max(1, nsegments)):
            data = self._read_particle_data(fn, elem, ion, get_tau, get_species_den=get_species_den)
            if data[5] is False:
                (pos, hh, inside) = (np.empty((0, 3)), np.empty(0), np.empty(0, dtype=np.int64))
            else:
                (pos, hh, inside) = (data[0], data[4], near[fn])
            #The cells further away which are closer than these, found alongside every cell within a smoothing length.
            others = np.setdiff1d(np.arange(len(hh)), inside, assume_unique=True)
            extra = self._near_cells(np.concatenate([near_pos, np.asarray(pos[others], dtype=np.float64)]),
                                     np.concatenate([near_hh, np.asarray(hh[others], dtype=np.float64)]), True)
            if data[5] is False:
                continue
            amumass = data[5]
            keep = np.sort(np.concatenate([inside, others[extra[extra >= nnear] - nnear]]))
            for nn in names:
                kept[nn].append(data[nn][keep])
            del data, pos, hh, others
        #Every rank knows the mass, even if it read nothing.
        if self._mpi_size() > 1:
            amumass = next((mm for mm in self.comm.allgather(amumass) if mm is not False), False)
        gathered = {nn: self._allgather(np.concatenate(kept.pop(nn))) for nn in names}
        result = [gathered.get(nn, np.zeros(1)) for nn in range(5)] + [amumass]
        if get_species_den:
            result.append(gathered[6])
        return tuple(result)

    def _interpolate_single_file(self, nsegment, elem, ion, ll, get_tau):
        """Read arrays and perform interpolation for a single file.
        If get_tau is True this has only thermal broadening, and _tau_subpixels(elem) times
        as many pixels as the final spectrum: see _finish_tau."""
        #With the voronoi kernel and MPI, every rank gets every cell near any sightline, although it only
        #interpolates its own share of the sightlines. The next step, if this takes too much memory,
        #would be to send each rank only the cells its sightlines need.
        #Find the lines first, so that asking for one we do not have is an error before we read anything.
        if not get_tau:
            #If get_tau is false, we don't use the line data
            #(only the density), so we can set this as we like.
            #Setting something makes writing the interfaces easier,
            #because C doesn't have default arguments.
            line = self.lines[("H", 1)][1215]
        elif isinstance(ll, tuple):
            line = [self._find_line(elem, ion, ll1) for ll1 in ll]
        else:
            line = self._find_line(elem, ion, ll)
        nbins = self.nbins
        if get_tau:
            nbins *= self._tau_subpixels(elem)
        (pos, vel, elem_den, temp, hh, amumass) = self._read_interp_data(nsegment, elem, ion, get_tau)
        if amumass is False:
            shape = (np.shape(self.cofm)[0], nbins)
            if isinstance(line, list):
                shape = (len(line),) + shape
            return np.zeros(shape)
        return self._do_interpolation_work(pos, vel, elem_den, temp, hh, amumass, line, get_tau, nbins=nbins)

    def _tau_subpixels(self, elem):
        """Number of pixels to divide each pixel of the spectrum into while computing the optical depth.
        The interpolation integrates the thermal broadening exactly over pixels of any width,
        but the damping wings are only correct if the pixels resolve it.
        The thermal broadening is b = 0.13 sqrt(T/A) km/s for atomic weight A, so at 2500 K about 0.9 for iron
        and 3 for helium, and pixels of about 1 km/s are enough. Hydrogen is broader still, so uses the pixels of the spectrum.

        Note this is not enough for strong lines of heavy elements in metal-bearing gas cooler than 2500 K. The maximum
        error in the flux of FeII 2382 and SiII 1260 is < 0.01 at 2500 K, but 0.08 at 1000 K and 0.2 - 0.6 at 300 K and below.
        The mean flux changes by < 0.5%, and CIV by < 0.001 even at 100 K. If your simulation has such gas, for example from
        molecular or low temperature metal cooling, make the spectra with res = 0.5: these pixels are never wider than those of
        the spectrum. The maximum error is then 0.005 at 1000 K, but still 0.2 at 100 K, so use a smaller res for gas this cold.
        With res = 0.5 computing a metal line takes 2-3 times longer."""
        if elem == "H":
            return 1
        #Width in km/s. Not enough for metal-bearing gas cooler than 2500 K: see above.
        res = 1.
        return max(1, int(np.round(self.box*self.velfac/self.nbins/res)))

    def _finish_tau(self, tau, elem, line):
        """Add the damping wings to the optical depth of a single line and average it over the pixels of the spectrum.
        tau should be the sum over all particles from _interpolate_single_file, and is changed in place."""
        if not self.turn_off_selfshield:
            #Half width of the Lorentzian in km/s. lambda_X is in Angstrom, so 1e-8 for cm and 1e-5 for km/s.
            width = line.gamma_X*line.lambda_X*1e-8/(4*np.pi)/1e5
            spec_utils.lorentzian_convolve(tau, width/(self.box*self.velfac/tau.shape[1]), pool=self.pool)
        nsub = self._tau_subpixels(elem)
        if nsub == 1:
            return tau
        return np.mean(tau.reshape(tau.shape[0], self.nbins, nsub), axis=2)

    def _find_line(self, elem, ion, ll):
        """Get the data for a line. If ion is -1, find the line from any ion of this element:
        this allows us to compute absorption profiles assuming all of the element is in the absorbing state."""
        if ion != -1:
            return self.lines[(elem, ion)][ll]
        #Slight hack: try every ion in turn until we find the one with this line
        for ii in range(8):
            try:
                return self.lines[(elem, ii)][ll]
            except KeyError:
                continue
        raise KeyError("No ion of %s has a line at %s" % (elem, ll))

    def _read_particle_data(self, fn, elem, ion, get_tau, get_species_den=False):
        """Read the particle data for a single interpolation.
        If get_species_den is True, an extra array is returned containing the gas density of
        this element in all ionisation states. It is on the same particles as
        the ionic density, so the two can be multiplied together.
        Note the ionic density is what each particle contributes to the interpolation:
        for SPH this is less than the density of the gas."""
        #Sentinel returned when there is nothing near a sightline.
        empty = (False, False, False, False, False, False) + ((False,) if get_species_den else ())
        #With MPI and more ranks than snapshot files, some ranks have no segments
        if fn >= self.snapshot_set.get_n_segments(part_type=0):
            return empty
        #These two are needed in full to find the particles near a sightline,
        #but the search does not need them in single precision, so convert
        #after indexing like everything else and never hold both copies.
        pos = self.snapshot_set.get_data(0, "Position", segment=fn)
        hh = self.snapshot_set.get_smooth_length(0, segment=fn)

        #Do nothing if there aren't any, and return a suitably shaped zero array
        #Get the rest of the arrays: reducing them each time to have a smaller memory footprint.
        #Note we index first, so that we never touch a whole snapshot block.
        vel = np.zeros(1)
        temp = np.zeros(1)
        if get_tau:
            vel = self.snapshot_set.get_peculiar_velocity(0, segment=fn)
            #From internal units to km/s
            if abs(self.units.UnitVelocity_in_cm_per_s /1e5 - 1) > 0.01:
                vel *= self.units.UnitVelocity_in_cm_per_s/1e5
        #gas density amu / cm^3. This sets the physical state of the gas.
        den = self.gasprop.get_code_rhoH(0, segment=fn)
        #Density each particle contributes to the interpolation. For SPH this is not the gas density, which
        #already includes the neighbouring particles: see get_interp_rhoH. The voronoi kernel finds
        #the extent of each cell from the mesh instead of the smoothing length, so needs the gas density.
        if self.kernel_int == 2:
            interp_den = den
        else:
            interp_den = self.gasprop.get_interp_rhoH(0, segment=fn, smooth=hh)
        # Get mass of atomic species
        if elem != "Z":
            amumass = self.lines.get_mass(elem)
        else:
            amumass = 1
        #Only need temp for ionic density, and tau later
        if self._need_temp(elem, ion, get_tau):
            temp = self.gasprop.get_temp(0, segment=fn)
            #Some codes occasionally output negative temperatures, fix them
            it = np.where(temp <= 0)
            temp[it] = 1
        #Find the mass fraction in this ion
        #Get the mass fraction in this species: elem_den is now density in ionic species in amu/cm^3 kpc/h
        #(these weird units are chosen to be correct when multiplied by the smoothing length)
        mass_frac = self.get_mass_frac(elem, fn, np.size(hh))
        elem_den = (interp_den*self.rscale)*mass_frac
        del interp_den
        #The density in all ionisation states of this element. This is a property
        #of the gas, like the temperature, so it uses the gas density.
        if get_species_den:
            species_den = (den*self.rscale)*mass_frac/amumass
        del mass_frac
        #Special case H1:
        if elem == 'H' and ion == 1:
            # Neutral hydrogen mass frac
            elem_den *= self.gasprop.get_reproc_HI(0, segment=fn)
        elif ion != -1:
            #Cloudy density in physical H atoms / cm^3
            #Note we keep particles which contain none of this element. They add no absorption, but
            #for the voronoi kernel their neighbours would expand to fill the space they left.
            #The ionisation table cannot be used with no particles.
            if np.size(hh) == 0:
                return empty
            elem_den *= self._get_elem_den(elem, ion, den, temp)
        del den
        #Put density into number density of particles, from amu
        elem_den /= amumass
        #Do interpolation.
        if get_species_den:
            return (pos, vel, elem_den, temp, hh, amumass, species_den)
        return (pos, vel, elem_den, temp, hh, amumass)

    def find_all_particles(self):
        """Returns the positions, velocities and smoothing lengths of all particles near sightlines."""
        nsegments = self.snapshot_set.get_n_segments(part_type=0)
        #Join once at the end: appending inside the loop would recopy
        #everything read so far for each new segment.
        pp = []
        hhh = []
        for i in range(nsegments):
            (pos, _, _, _, hh, amumass) = self._read_particle_data(i, "H", -1, False)
            if amumass is not False:
                pp.append(pos)
                hhh.append(hh)
        if len(pp) == 0:
            return (np.empty([0, 3]), np.empty(0))
        return (np.concatenate(pp), np.concatenate(hhh))

    def _get_elem_den(self, elem, ion, den, temp):
        """Get the density in an elemental species. Broken out so it can be over-ridden by child classes."""
        #Load a cloudy table if not done already
        try:
            self.cloudy_table
        except AttributeError:
            self.cloudy_table = _get_cloudy_table(self.red, self.cdir)
        #Make sure temperature doesn't overflow the cloudy table
        #High temperatures are unlikely to be in ionisation equilibrium anyway.
        #Low temperatures can be neglected because we don't follow cooling processes that far anyway.
        tmplimits = self.cloudy_table.get_temp_bounds()
        if np.max(temp) > tmplimits[1] or np.min(temp) < tmplimits[0]:
            temp2 = np.array(temp)
            temp2[np.where(temp2 > tmplimits[1])] = tmplimits[1]
            temp2[np.where(temp2 < tmplimits[0])] = tmplimits[0]
        else:
            temp2 = temp
        #Ditto density: high densities are not followed correctly and low densities contain no stuff.
        denslimits = self.cloudy_table.get_dens_bounds()
        if np.max(den) > denslimits[1] or np.min(den) < denslimits[0]:
            den2 = np.array(den)
            den2[np.where(den2 > denslimits[1])] = denslimits[1]
            den2[np.where(den2 < denslimits[0])] = denslimits[0]
        else:
            den2 = den
        return self.cloudy_table.ion(elem, ion, den2, temp2)

    def _do_interpolation_work(self, pos, vel, elem_den, temp, hh, amumass, line, get_tau, weighted=False, nbins=None):
        """Run the interpolation on some pre-determined arrays, spat out by _read_particle_data.
        If weighted is True, get_tau is ignored and the result has an extra trailing axis of length 5:
        the column density multiplied by (1, vx, vy, vz, temp). The kernel is evaluated once for all of them.
        If line is a list of lines, get_tau must be True and the result has an extra leading axis with
        the optical depth for each line. Again the kernel is evaluated once for all of them.
        The optical depth has only thermal broadening: see _finish_tau for the damping wings.
        nbins is the number of pixels, by default self.nbins."""
        if nbins is None:
            nbins = self.nbins
        #Factor of 10^-8 converts line width (lambda_X) from Angstrom to cm
        multiple = isinstance(line, list)
        if multiple:
            (lambda_X, fosc_X) = np.array([(ll.lambda_X*1e-8, ll.fosc_X) for ll in line]).T
        else:
            (lambda_X, fosc_X) = (line.lambda_X*1e-8, line.fosc_X)
        #The interpolation works in double precision throughout and takes its
        #particle data that way. A double precision snapshot, which is what a
        #modern simulation writes, is already double here and this is free;
        #a single precision one is widened once, at the boundary.
        pos = np.asarray(pos, dtype=np.float64)
        vel = np.asarray(vel, dtype=np.float64)
        elem_den = np.asarray(elem_den, dtype=np.float64)
        temp = np.asarray(temp, dtype=np.float64)
        hh = np.asarray(hh, dtype=np.float64)
        # For metal lines, we prefer a smaller tautail value.
        # Metal lines can be very weak, and a particle whose peak optical depth is below tautail affects only 2 pixels.
        tautail = self.tautail
        if amumass > 4.5:
            tautail /= 1e5
        mode = 2 if weighted else get_tau*1
        args = (mode, nbins, self.kernel_int, self.box, self.velfac, self.atime, lambda_X, fosc_X, amumass, tautail, pos, vel, elem_den, temp, hh)
        #With the voronoi kernel every rank has every cell near a sightline (see _read_voronoi_data), so the ranks
        #share out the sightlines instead. Each does its own and leaves the rest zero for _sum_over_ranks to fill in.
        if self.kernel_int != 2 or self._mpi_size() == 1:
            return _Particle_Interpolate(*args, self.axis, self.cofm)
        result = np.zeros(((len(line),) if multiple else ()) + (np.shape(self.cofm)[0], nbins) + ((5,) if weighted else ()))
        lines = np.arange(self.comm.Get_rank(), np.shape(self.cofm)[0], self._mpi_size())
        if np.size(lines) > 0:
            result[(slice(None), lines) if multiple else lines] = _Particle_Interpolate(*args, np.ascontiguousarray(self.axis[lines]), np.ascontiguousarray(self.cofm[lines]))
        return result

    def get_mass_frac(self, elem, fn, npart):
        """Get the mass fraction of a given species from a snapshot.
        Arguments:
            elem = name of element
            data = pointer to hdf5 array containing baryons
            npart = number of particles
        Returns mass_frac - mass fraction of this ion
        """
        #Note we take the particles (and the species) we want before converting,
        #so that we never convert a whole snapshot block.
        if elem == "Z":
            mass_frac = self.snapshot_set.get_data(0, "Metallicity", segment=fn)
            #Deal with floating point roundoff - mass_frac will sometimes be negative
            mass_frac[mass_frac <= 0] = 0
        else:
            nelem = self.species.index(elem)
            #Get metallicity of this metal species
            try:
                mass_frac = self.snapshot_set.get_data(0, "GFM_Metals", segment=fn)[:, nelem]
                mass_frac[mass_frac <= 0] = 0
            except KeyError:
                #If GFM_Metals is not defined, fall back to primordial abundances
                metal_abund = np.array([0.76, 0.24])
                mass_frac = metal_abund[nelem]*np.ones(npart)
        return mass_frac

    def replace_not_DLA(self, ndla, thresh=10**20.3, elem="H", ion=1):
        """
        Replace those sightlines which do not contain sightlines above a given column density with new sightlines, until all sightlines are above the column density.
        Keep track of the number discarded in self.discarded.
        Must implement get_cofm for this to work
        """
        #We only replace sightlines, we cannot invent new axes for extra ones.
        if ndla > self.NumLos:
            raise ValueError("Cannot find more absorbers (%d) than there are sightlines (%d)" % (ndla, self.NumLos))
        #Declare variables
        found = 0
        wanted = ndla
        cofm_DLA = np.empty([ndla, np.shape(self.cofm)[1]], dtype=self.cofm.dtype)
        #Filter
        #Note: line does nothing
        col_den = self.compute_spectra(elem, ion, 1215, False)
        ind = self.filter_DLA(col_den, thresh)
        #Note this is indexed by absorber, not by sightline, so it has ndla rows.
        H1_DLA = np.empty([ndla, np.shape(col_den)[1]], dtype=col_den.dtype)
        #Update saves
        top = np.min([wanted, found+np.size(ind)])
        cofm_DLA[found:top] = self.cofm[ind][:top-found, :]
        H1_DLA[found:top] = col_den[ind][:top-found, :]
        found += np.size(ind)
        self.discarded = self.NumLos-np.size(ind)
        print("Discarded: ", self.discarded)
        while found < wanted:
            #Get a bunch of new spectra
            self.cofm = self.get_cofm()
            col_den = self.compute_spectra(elem, ion, 1215, False)
            ind = self.filter_DLA(col_den, thresh)
            #Update saves
            top = np.min([wanted, found+np.size(ind)])
            cofm_DLA[found:top] = self.cofm[ind][:top-found, :]
            H1_DLA[found:top] = col_den[ind][:top-found, :]
            found += np.size(ind)
            self.discarded += self.NumLos-np.size(ind)
            print("Discarded: ", self.discarded)
        #Correct proportions in case we find slightly more than we need
        if found > 0:
            self.discarded = int(self.discarded*1.*wanted/1./found)
        #Copy back
        self.cofm = cofm_DLA
        self.axis = self.axis[:ndla]
        self.colden[(elem, ion)] = H1_DLA
        self.NumLos = ndla

    def get_cofm(self, num=None):
        """Find a bunch more sightlines: should be overridden by child classes"""
        raise NotImplementedError

    def filter_DLA(self, col_den, thresh=10**20.3):
        """Find sightlines with a DLA"""
        #DLAs are huge objects in redshift space (several 10s of A wide), so we want to
        #sum the column densities over the entire spectrum.
        cdsum = np.sum(col_den, axis=1)
        if np.size(thresh) > 1:
            ind = np.where(np.logical_and(cdsum > thresh[0], cdsum < thresh[1]))
        else:
            ind = np.where(cdsum > thresh)
        return ind

    def get_metallicity(self, width=0.):
        """Return the metallicity, as M/H.
        If width > 0, computes M/H +- width km/s from the maximum H peak."""
        MM = self.get_density("Z", -1)
        HH = self.get_density("H", -1)
        if width > 0:
            (roll, hhr) = spec_utils.get_rolled_spectra(HH)
            mmr = np.array([np.roll(MMr, rr) for (MMr, rr) in zip(MM, roll)])
            imax = int(np.shape(MM)[1]/2)
            wbins = min(int(width/self.dvbin), imax)
            mms = np.array([np.sum(mmrr[imax-wbins:imax+wbins]) for mmrr in mmr])
            hhs = np.array([np.sum(hhrr[imax-wbins:imax+wbins]) for hhrr in hhr])
        else:
            mms = np.sum(MM, axis=1)
            hhs = np.sum(HH, axis=1)
        return mms/hhs/self.solarz
        #Use only DLA regions: tricky to preserve shape
        #ma_HH = np.ma.masked_where(HH < thresh, MM/HH)
        #data = np.array([np.mean(ma_HH, axis=1)])
        #return data/solar

    def get_ion_metallicity(self, species, ion):
        """Get the metallicity derived from an ionic species"""
        MM = self.get_density(species, ion)
        HH = self.get_density("H", 1)
        mms = np.sum(MM, axis=1)
        hhs = np.sum(HH, axis=1)
        return mms/hhs/self.solar[species]

    def compute_spectra(self, elem, ion, ll, get_tau):
        """
        Computes the absorption spectrum (tau (u) ) from a binned set of interpolated
        densities, velocities and temperatures.

        Optical depth is given by:
        tau (u) = sigma_X c / H(z) int_infty^infty n_x(x) V( u - x - v_pec, b(x) ) dx
        where V is the Voigt profile, b(x)^2 = 2k_B T /m_x c^2 is the velocity dispersion.
        and v_pec is the peculiar velocity.
        sigma_X is the cross-section for this transition.

        If ll is a tuple, compute the optical depth for each of these lines.
        The result then has an extra leading axis, for the line.

        The damping wings are periodic: they include absorption from every periodic image of the box.
        Metal lines may be narrower than a pixel, so if the pixels are wider than about 1 km/s they are computed with
        smaller pixels and then averaged. This is less accurate for metal-bearing gas cooler than 2500 K: see _tau_subpixels.
        """
        #Get array sizes
        nsegments = self._get_n_interp_segments()
        result = self._interpolate_single_file(0, elem, ion, ll, get_tau)
        #Do remaining files
        for nn in range(1, nsegments):
            tresult = self._interpolate_single_file(nn, elem, ion, ll, get_tau)
            print(f"rank = {self.rank} | "+"Interpolation %.1f percent done" % (100*nn/nsegments), flush=True)
            #Add new file
            result += tresult
            del tresult
        result = self._sum_over_ranks(result)
        if not get_tau:
            return result
        if isinstance(ll, tuple):
            taus = [self._finish_tau(tau, elem, self._find_line(elem, ion, ll1)) for (tau, ll1) in zip(result, ll)]
            #Without smaller pixels this was done in place, so do not make a copy.
            return result if self._tau_subpixels(elem) == 1 else np.array(taus)
        return self._finish_tau(result, elem, self._find_line(elem, ion, ll))

    def _sum_over_ranks(self, result):
        """Each rank constructs a portion of the spectrum from its own particles. Add all the portions.
        This is collective, so must be called by every rank."""
        if self.MPI is None:
            return result
        # Make sure the data is contiguous in memory, and has the same type on every rank
        result = np.ascontiguousarray(result, np.float64)
        #MPI counts are usually 32-bit integers, so sum large arrays in chunks of 1 GB.
        chunk = 2**27
        #A view, so this changes result.
        flat = result.reshape(-1)
        for start in range(0, flat.size, chunk):
            self.comm.Allreduce(self.MPI.IN_PLACE, flat[start:start+chunk], op=self.MPI.SUM)
        return result

    def equivalent_width(self, elem, ion, line):
        """Calculate the equivalent width of a line in Angstroms"""
        tau = self.get_tau(elem, ion, line)
        #1 bin in wavelength: δλ =  λ . v / c
        #λ here is the rest wavelength of the line.
        #speed of light in km /s
        light = self.units.light / 1e5
        #lambda in Angstroms, dvbin in km/s,
        #so dl is in Angstrom
        dl = self.dvbin / light * line
        eq_width = np.trapezoid(-np.expm1(-tau), dx=dl, axis=1)
        #Don't need to divide by 1+z as lambda_X is already rest wavelength
        return eq_width

    def eq_width_hist(self, elem, ion, line, dv=0.05):
        """
        Compute a histogram of the equivalent width distribution of our spectra.

        Returns:
            (v, f_table) - v (binned in log) and corresponding f(N)
        """
        print("For ", line, " Angstrom")
        eq_width = self.equivalent_width(elem, ion, line)
        ii = np.where(eq_width > 0)
        (lmin, lmax) = (np.log10(np.min(eq_width[ii])), np.log10(np.max(eq_width[ii])))
        #Enough bins that the last edge is above the widest line.
        v_table = lmin + dv*np.arange(int(np.floor((lmax - lmin)/dv)) + 2)
        vbin = (v_table[1:]+v_table[:-1])/2.
        eqws = np.histogram(np.log10(eq_width[ii]), v_table, density=True)[0]
        return (vbin, eqws)

    def get_col_density(self, elem, ion, force_recompute=False):
        """get the column density in each pixel for a given species.
        In units of [metal] ions cm^-2."""
        try:
            if force_recompute:
                raise KeyError
            self._really_load_array((elem, ion), self.colden, "colden")
            return self.colden[(elem, ion)]
        except KeyError:
            colden = self.compute_spectra(elem, ion, 0, False)
            self.colden[(elem, ion)] = colden
            return colden

    def get_density(self, elem, ion, force_recompute=False):
        """Get the density in each pixel for a given species, in units of [metal] ions cm^-3."""
        colden = self.get_col_density(elem, ion, force_recompute)
        phys = self.dvbin/self.velfac*self.rscale
        return colden/phys

    def get_tau(self, elem, ion, line, number=-1, force_recompute=False):
        """Get the optical depth in each pixel along the sightline for a given line.
        line may also be a sequence of lines of this species, for example (1215, 1025). The result is then a tuple with the
        optical depth for each line, in the same order. Those which are not already stored are computed together, reading
        the particles and evaluating the kernel only once, so this is faster than asking for each line in turn.
        If this was loaded from the savefile, the flux statistics with tau_thresh or mean_flux_desired
        may change the array returned: copy it if you want to keep it. See _take_tau."""
        if np.ndim(line) > 0:
            return self._get_tau_lines(elem, ion, tuple(np.asarray(line).tolist()), number, force_recompute)
        try:
            if force_recompute:
                raise KeyError
            self._really_load_array((elem, ion, line), self.tau, "tau")
            tau = self.tau[(elem, ion, line)]
        except KeyError:
            tau = self.compute_spectra(elem, ion, line, True)
            self.tau[(elem, ion, line)] = tau
        if number >= 0:
            tau = tau[number, :]
        return tau

    def _get_tau_lines(self, elem, ion, lines, number, force_recompute):
        """Get a tuple with the optical depth for each of a tuple of lines. See get_tau."""
        #Each line once, even if it was asked for twice
        missing = tuple(ll for ll in dict.fromkeys(lines) if force_recompute or (elem, ion, ll) not in self.tau)
        #With only one missing there is nothing to share.
        if len(missing) == 1:
            self.get_tau(elem, ion, missing[0], force_recompute=force_recompute)
        elif len(missing) > 1:
            for (ll, tau) in zip(missing, self.compute_spectra(elem, ion, missing, True)):
                self.tau[(elem, ion, ll)] = tau
        return tuple(self.get_tau(elem, ion, ll, number) for ll in lines)

    def _take_tau(self, elem, ion, line):
        """Get an array of optical depths which the caller owns and can change, like a move in C++.
        If the stored array is the same as the one in the savefile, it is returned without a copy, and
        self.tau goes back to the placeholder for an array which is not yet loaded: get_tau will read it
        from the savefile if it is needed again. Otherwise return a copy.
        Note this means that an array from get_tau can be changed by a later call to this function."""
        key = (elem, ion, line)
        tau = self.get_tau(elem, ion, line)
        saved = self._saved_tau.get(key)
        if saved is None or saved() is not tau or not self._is_tau_in_file(key, tau.shape):
            return np.array(tau)
        self.tau[key] = np.array([0])
        return tau

    def _is_tau_in_file(self, key, shape):
        """Check that optical depths of this shape can still be read from the savefile."""
        try:
            with h5py.File(self.loadfile, 'r') as f:
                (nlos, nbins) = f["tau"]["/".join(str(kk) for kk in key)].shape
        except (OSError, KeyError):
            return False
        return nbins == shape[1] and (nlos == shape[0] or self.sightlines is not None)

    def get_observer_tau(self, elem, ion, number=-1, force_recompute=False):
        """Get the optical depth for a particular element out of:
           (He, C, N, O, Ne, Mg, Si, Fe)
           and some ion number, choosing the line which causes the maximum optical depth to be closest to unity.
        """
        try:
            if force_recompute:
                raise KeyError
            self._really_load_array((elem, ion), self.tau_obs, "tau_obs")
            ntau = self.tau_obs[(elem, ion)]
        except KeyError:
            #Compute tau for each line. This is stored in single precision
            #to save memory: it is the largest array we make.
            lines = tuple(self.lines[(elem, ion)].keys())
            nlines = len(lines)
            tau = np.zeros([nlines, self.NumLos, self.nbins], dtype=np.float32)
            #Maximum tau in each spectra with each line,
            #after convolving with a Gaussian for instrumental broadening.
            #Convolve one line at a time, so we never need a second copy of the whole array.
            maxtaus = np.empty([nlines, self.NumLos])
            #Lines computed together share the kernel evaluations, but are in double precision
            #until they are done. Some ions have many lines, so limit the memory by doing a few at a time.
            nbatch = 8
            for start in range(0, nlines, nbatch):
                tau[start:start+nbatch] = self.compute_spectra(elem, ion, lines[start:start+nbatch], True)
            for ll in range(nlines):
                maxtaus[ll, :] = np.max(spec_utils.res_corr(tau[ll], self.dvbin, self.spec_res), axis=-1)
            #Array for line indices
            ntau = np.empty([self.NumLos, self.nbins], dtype=np.float32)
            #Use the maximum unsaturated optical depth
            for ii in range(self.NumLos):
                # we want unsaturated lines, defined as those with tau < 3
                #which is the maximum tau in the sample of Neeleman 2013
                #Also use lines with some absorption: tau > 0.1, roughly twice noise level.
                ind = np.where(np.logical_and(maxtaus[:, ii] < 3, maxtaus[:, ii] > 0.1))
                if np.size(ind) > 0:
                    line = np.where(maxtaus[:, ii] == np.max(maxtaus[ind, ii]))
                else:
                    #We have no lines in the desired region: here use something slightly saturated.
                    #In reality the observers will use a different ion
                    ind2 = np.where(maxtaus[:, ii] > 0.1)
                    if np.size(ind2) > 0:
                        line = np.where(maxtaus[:, ii] == np.min(maxtaus[ind2, ii]))
                    else:
                        #We have no observable lines: this spectra are metal-poor
                        #and will be filtered anyway.
                        line = np.where(maxtaus[:, ii] == np.max(maxtaus[:, ii]))
                if np.size(line) > 1:
                    line = (line[0][0], )
                ntau[ii, :] = tau[line, ii, :]
            self.tau_obs[(elem, ion)] = ntau
        if number >= 0:
            ntau = ntau[number, :]
        return ntau

    def _get_mass_weight_quantity(self, func, elem, ion):
        """
        Helper function to get a mass weighted quantity, which reduces code duplication.
        func should be something like _temp_single_file below (for temperature)
        and have the signature func(file, elem, ion)
        """
        nsegments = self._get_n_interp_segments()
        result = func(0, elem, ion)
        if nsegments > 1:
            #Do remaining files
            for nn in range(1, nsegments):
                tresult = func(nn, elem, ion)
                #Add new file
                result += tresult
                del tresult
        #The density is already summed over all ranks, so this must be too.
        result = self._sum_over_ranks(result)
        den = self.get_density(elem, ion)
        den[np.where(den == 0.)] = 1
        result /= den
        return result

    def get_velocity(self, elem, ion):
        """Get the column density weighted velocity in each pixel for a given species.
        """
        try:
            self._really_load_array((elem, ion), self.velocity, "velocity")
            return self.velocity[(elem, ion)]
        except KeyError:
            #This finds every component, and the column density to weight by, in a single pass.
            (colden, velocity, _) = self._compute_colden_velocity_temp(elem, ion)
            self.colden.setdefault((elem, ion), colden)
            self.velocity[(elem, ion)] = velocity
            return velocity

    def _temp_single_file(self, fn, elem, ion):
        """Get the density weighted interpolated temperature field for a single file"""
        (pos, vel, elem_den, temp, hh, amumass) = self._read_interp_data(fn, elem, ion, True)
        if amumass is False:
            return np.zeros([np.shape(self.cofm)[0], self.nbins])
        line = self.lines[("H", 1)][1215]
        phys = self.dvbin/self.velfac*self.rscale
        temp = self._do_interpolation_work(pos, vel, elem_den*temp/phys, temp, hh, amumass, line, False)
        return temp

    def get_temp(self, elem, ion):
        """Get the density weighted temperature in each pixel for a given species.
        """
        try:
            self._really_load_array((elem, ion), self.temp, "temperature")
            return self.temp[(elem, ion)]
        except KeyError:
            temp = self._get_mass_weight_quantity(self._temp_single_file, elem, ion)
            self.temp[(elem, ion)] = temp
            return temp

    def get_colden_velocity_temp(self, elem, ion):
        """Get the column density, and the column density weighted velocity and temperature, in each pixel for a given species.
        Returns a tuple of the same arrays as (get_col_density(elem, ion), get_velocity(elem, ion), get_temp(elem, ion)).
        They are also stored, so later calls to those functions, and save_file, will use them.
        This is faster than calling those functions in turn: the particles are read, and those
        near each sightline found, only once.
        """
        funcs = (self.get_col_density, self.get_velocity, self.get_temp)
        stores = (self.colden, self.velocity, self.temp)
        missing = [store for store in stores if (elem, ion) not in store]
        #With at most one missing there is nothing to share.
        if len(missing) > 1:
            for (store, result) in zip(stores, self._compute_colden_velocity_temp(elem, ion)):
                #Keep anything we already had
                store.setdefault((elem, ion), result)
        return tuple(func(elem, ion) for func in funcs)

    def _compute_colden_velocity_temp(self, elem, ion):
        """Compute the column density, and the column density weighted velocity and temperature, reading the snapshot once."""
        (colden, velocity, temp) = self._colden_vel_temp_single_file(0, elem, ion)
        for nn in range(1, self._get_n_interp_segments()):
            (tcolden, tvelocity, ttemp) = self._colden_vel_temp_single_file(nn, elem, ion)
            colden += tcolden
            velocity += tvelocity
            temp += ttemp
            del tcolden, tvelocity, ttemp
        (colden, velocity, temp) = [self._sum_over_ranks(arr) for arr in (colden, velocity, temp)]
        #Pixels with no column density have zero velocity and temperature
        norm = np.where(colden == 0, 1, colden)
        velocity /= norm[:, :, np.newaxis]
        temp /= norm
        return (colden, velocity, temp)

    def _colden_vel_temp_single_file(self, fn, elem, ion):
        """Get the column density, and the column density multiplied by the velocity and by the temperature, for a single file"""
        (pos, vel, elem_den, temp, hh, amumass) = self._read_interp_data(fn, elem, ion, True)
        shape = (np.shape(self.cofm)[0], self.nbins)
        if amumass is False:
            return (np.zeros(shape), np.zeros(shape + (3,)), np.zeros(shape))
        #The line is not used for column densities
        line = self.lines[("H", 1)][1215]
        result = self._do_interpolation_work(pos, vel, elem_den, temp, hh, amumass, line, False, weighted=True)
        #Copy, so that we do not keep the whole array.
        return (result[:, :, 0].copy(), result[:, :, 1:4].copy(), result[:, :, 4].copy())

    def _densweightdens(self, fn, elem, ion):
        """Get the density weighted interpolated density field for a single file"""
        #The species density must be on the same particles as the ionic density,
        #so ask for both from a single read.
        (pos, vel, elem_den, temp, hh, amumass, species_den) = self._read_interp_data(fn, elem, ion, True, get_species_den=True)
        if amumass is False:
            return np.zeros([np.shape(self.cofm)[0], self.nbins])
        line = self.lines[("H", 1)][1215]
        phys = self.dvbin/self.velfac*self.rscale
        dens = self._do_interpolation_work(pos, vel, (elem_den/phys)*(species_den/self.rscale), temp, hh, amumass, line, False)
        return dens

    def get_dens_weighted_density(self, elem, ion):
        """This function gets the (ion) density weighted (species) density in each pixel for a given species.
        This may seem an odd thing to compute, but it shows the characteristic density which dominates the
        production of a given ionic species is found in these spectra.

        For example, to see which gas densities produce the Lyman alpha forest, one could do:
            get_dens_weighted_density("H", 1)
        which would be:
            int ( rho_HI rho dv) / int(rho_HI dv)
        where rho is the density of hydrogen and rho_HI is the density of neutral hydrogen.
        """
        try:
            self._really_load_array((elem, ion), self.dens_weight_dens, "density_weight_density")
            return self.dens_weight_dens[(elem, ion)]
        except KeyError:
            dens_weight_dens = self._get_mass_weight_quantity(self._densweightdens, elem, ion)
            self.dens_weight_dens[(elem, ion)] = dens_weight_dens
            return dens_weight_dens

    def get_b_param_dist(self, elem="H", ion=1, line=1215):
        """Get the power law betweeen the 'minimum' b parameter and column density."""
        tau = self.get_tau(elem, ion, line)
        (b_0, gamm1) = voigtfit.get_b_param_dist(tau, self.dvbin, elem=elem, ion=ion, line=line)
        return (b_0, gamm1)

    def column_density_from_voigt(self, elem="H", ion=1, line=1215, dlogN=0.2, minN=13, maxN=23, close=50., dX=True, nspectra=-1):
        """This computes the column density function using column densities from a Voigt profile fit.
        Concatenate objects closer than close km/s."""
        NHI_table = 10**np.arange(minN, maxN, dlogN)
        center = np.array([(NHI_table[i]+NHI_table[i+1])/2. for i in range(0, np.size(NHI_table)-1)])
        width = np.array([NHI_table[i+1]-NHI_table[i] for i in range(0, np.size(NHI_table)-1)])
        #Number of lines
        tot_lines = self.NumLos+self.discarded
        #Absorption distance for each line
        if dX:
            dist = self.units.absorption_distance(self.box, self.red)
        else:
            dist = self.units.redshift_distance(self.box, self.red, self.OmegaM)
        tau = self.get_tau(elem, ion, line)
        if nspectra > 0:
            tau = tau[:nspectra, :]
            tot_lines *= nspectra/self.NumLos
        #Combine all lines closer than the close value into one.
        n_vals = voigtfit.get_voigt_systems(tau, self.dvbin, elem=elem, ion=ion, line=line, verbose=False, close=close)
        (tot_f_N, NHI_table) = np.histogram(n_vals, NHI_table)
        #The normalisation should be the total sightline distance.
        tot_f_N = tot_f_N/(width*dist*tot_lines)
        return (center, tot_f_N)

    def column_density_function(self, elem="H", ion=1, dlogN=0.2, minN=13, maxN=23., line=True, close=50., dX=True):
        """
        This computes the absorber column density distribution function, which is the number
        of absorbers per sight line with column densities in the interval
        [N, N+dN] at the absorption distance X.
        The path can be either a whole sightline across the box, if line=True, or, if line=False,
        it can be a fixed spacing in the hubble flow.

        So we have f(N) = d n_abs/ dN dX
        and n_DLA(N) = number of absorbers per sightline in this column density bin.
                     1 sightline is defined to be one grid cell.
                     So this is (cells in this bins) / (no. of cells)
        ie, f(N) = n_abs / ΔN / ΔX
        Note f(N) has dimensions of cm^2, because N has units of cm^-2 and X is dimensionless.
        Note column density is number of *ions* per cm^2, not amu per cm^2.

        Parameters:
            dlogN - bin spacing
            minN - minimum log N
            maxN - maximum log N
            line - cddf for whole line or for each cell.
            close - amalgamate absorbers closer than X km/s
            dX - If true return dn/dN dX, if false return dn/dN dz
        Returns:
            (NHI, f_N_table) - N_HI (binned in log) and corresponding f(N)
        """
        NHI_table = 10**np.arange(minN, maxN, dlogN)
        center = np.array([(NHI_table[i]+NHI_table[i+1])/2. for i in range(0, np.size(NHI_table)-1)])
        width = np.array([NHI_table[i+1]-NHI_table[i] for i in range(0, np.size(NHI_table)-1)])
        #Number of lines
        tot_lines = self.NumLos+self.discarded
        #Absorption distance for each line
        if dX:
            dist = self.units.absorption_distance(self.box, self.red)
        else:
            dist = self.units.redshift_distance(self.box, self.red, self.OmegaM)
        if line:
            rho = np.sum(self.get_col_density(elem, ion), axis=1)
        else:
            rho = self.get_col_density(elem, ion)
            cbins = np.max((int(np.round((close/self.dvbin))), 1))
            #Sum each group of cbins pixels. If they do not divide the sightline evenly, the last group is shorter.
            rho = np.add.reduceat(rho, np.arange(0, np.shape(rho)[1], cbins), axis=1, dtype=np.float64)
        (tot_f_N, NHI_table) = np.histogram(rho, NHI_table)
        #The normalisation should be the total sightline distance.
        tot_f_N = tot_f_N/(width*dist*tot_lines)
        return (center, tot_f_N)

    def _rho_abs(self, thresh=10**20.3, upthresh=np.inf, elem="H", ion=1):
        """Compute rho_abs, the sum of the mass in an absorber,
           divided by the volume of the spectra in g/cm^3 (comoving).
            Omega_DLA = m_p * avg. column density / (1+z)^2 / length of column
        """
        #None means no upper threshold
        if upthresh is None:
            upthresh = np.inf
        #Column density of ion in atoms cm^-2 (physical)
        col_den = np.sum(self.get_col_density(elem, ion), axis=1)
        if thresh > 0 or np.isfinite(upthresh):
            HIden = np.sum(col_den[np.where((col_den > thresh)*(col_den < upthresh))])/np.size(col_den)
        else:
            HIden = np.mean(col_den)
        HIden *= np.size(col_den)/(np.size(col_den)+1.*self.discarded)
        #Avg. Column density in g cm^-2 (comoving)
        HIden = self.lines.get_mass(elem) * self.units.protonmass * HIden/(1+self.red)**2
        #Length of column (each cell) in comoving cm
        length = self.box*self.units.UnitLength_in_cm/self.hubble
        #Avg density in g/cm^3 (comoving)
        return HIden/length

    def rho_DLA(self, thresh=10**20.3):
        """Compute rho_DLA, the average density in DLAs. This is almost the same as the average density in HI.
           Units are 10^8 M_sun / Mpc^3 (comoving), like 0811.2003
        """
        #Avg density in g/cm^3 (comoving)
        rho_DLA = self._rho_abs(thresh)
        # 1e8 M_sun/Mpc^3 in g/cm^3
        conv = 1e8 * self.units.SolarMass_in_g / 3.085678e24**3
        return rho_DLA / conv

    def omega_abs(self, thresh=10**20.3, upthresh=1e40, elem="H", ion=1):
        """Compute Omega_abs, the sum of the mass in a given absorber,
            divided by the volume of the spectra, divided by the critical density.
            Ω_abs = m_p * avg. column density / (1+z)^2 / length of column / rho_c
            Note: If we want the neutral gas density rather than the neutral hydrogen density, divide by 0.76,
            the hydrogen mass fraction.
        """
        #Avg density in g/cm^3 (comoving) divided by critical density in g/cm^3
        omega_DLA = self._rho_abs(thresh, upthresh, elem=elem, ion=ion)/self.units.rho_crit(self.hubble)
        return omega_DLA

    def omega_abs_cddf(self, thresh=10**20.3, upthresh=1e40, elem="H", ion=1):
        """Compute Omega_abs, the sum of the mass in a given absorber,
            divided by the volume of the spectra, divided by the critical density.
            Omega_abs = m_p * avg. column density / (1+z)^2 / length of column / rho_c
            This is computed by summing the column density function, rather than directly by summing
            columns. Should be the same as omega_abs.
        """
        dlogN = 0.2
        (bins, cddf) = self.column_density_function(elem, ion, dlogN, minN=np.log10(thresh), maxN=np.log10(upthresh))
        #Integrate cddf * N
        moment = cddf*bins
        #H0 in 1/s units
        h100 = self.units.h100*self.hubble
        #The 1+z factor converts lightspeed to comoving
        omega_abs = self.lines.get_mass(elem)*self.units.protonmass/self.units.light*h100/self.units.rho_crit(self.hubble)*np.trapezoid(moment, bins)
        return omega_abs

    def line_density(self, thresh=10**20.3, upthresh=10**40, elem="H", ion=1):
        """Compute the line density, the total no. of DLA sightlines divided by the total number of sightlines, multiplied by d L / dX. This is dN/dX = l_DLA(z)
        """
        col_den = np.sum(self.get_col_density(elem, ion), axis=1)
        #Average fraction of pixels containing a DLA
        frac = 1.*np.size(col_den[np.where((col_den > thresh)*(col_den < upthresh))])/np.size(col_den)
        #Divide by abs. distance per sightline
        frac *= np.size(col_den)/(np.size(col_den)+1.*self.discarded)
        return frac/(self.units.absorption_distance(self.box, self.red))

    def line_density_eq_w(self, thresh=0.4, elem="H", ion=1, line=1215):
        """Compute the line density with an equivalent width threshold.
        This is the total no. of sightlines above the threshold divided by the total number of sightlines,
        multiplied by d L / dX. This is dN/dX = l(z)
        """
        eq_width = self.equivalent_width(elem, ion, line)
        #Average fraction of pixels containing a DLA
        frac = 1.*np.size(eq_width[np.where(eq_width > thresh)])
        frac /= (np.size(eq_width)+1.*self.discarded)
        #Divide by abs. distance per sightline
        return frac/self.units.absorption_distance(self.box, self.red)

    def get_spectra_proj_pos(self, cofm=None):
        """Get the position of the spectra projected to their origin"""
        if np.mean(self.axis) != self.axis[0] or  self.axis[0] != self.axis[-1]:
            raise ValueError("Not all spectra are along the same axis")
        if cofm is None:
            cofm = self.cofm
        axis = self.axis[0]
        if axis == 1:
            spos = cofm[:, 1:]
        elif axis == 2:
            spos = np.vstack([cofm[:, 0], cofm[:, 2]]).T
        else: #axis == 3:
            spos = cofm[:, :2]
        return spos

    def _filter_tau_rescale(self, elem, ion, line, tau_thresh=None, masktau=1, mean_flux_desired=None):
        """Get optical depths, filtered to set pixels around optically thick absorbers to the mean flux,
           so that dF = 0.
        The algorithm is the same as Chabanier 2019.
        We find each DLA, identified using a maximum optical depth cut (tau_thresh).
        We then fit a voigt profile, mask the core, and correct the wings.

        Arguments: elem, ion, line: line to get the optical depth for.
                   tau_thresh: optical depth threshold at which to enable filtering.
                   masktau: The region where the optical depth in the fit
                            Voigt profile is larger than masktau is masked.

        'Specifically, we mask all DLA pixels where the transmitted flux decreases by 20% or more
        and correct the transmitted flux of the remaining DLA pixels using a Voigt profile.' (2503.14741)

        To save memory, if the optical depths are in the savefile we take the stored array instead of copying it,
        and they will be read from the file again when next needed. So any array from get_tau is changed: see _take_tau.

        Returns: masked and rescaled tau array. This is the stored array if there was nothing to do, so do not change it.
        """
        tau = self.get_tau(elem, ion, line)
        scale = 1.
        if mean_flux_desired is not None:
            #Find the desired mean flux before filtering (note this will be off by 10% or so)
            scale = fstat.mean_flux(tau, mean_flux_desired=mean_flux_desired, pool=self.pool)
        if tau_thresh is not None:
            mask = np.zeros_like(tau, dtype=bool)
            tau_thresh /= scale
            masktau /= scale
            voigt = voigtfit.HCDProfiles(self.nbins, self.dvbin, elem=elem, ion=ion, line=line)
            #Only a sightline containing a strong absorber can be masked at all, and
            #strong absorbers are rare, so find those sightlines in one vectorised
            #pass rather than walking every sightline in python.
            strong = np.nonzero(np.max(tau, axis=1) > tau_thresh)[0]
            if np.size(strong) > 0:
                #This is the stored array, so we need our own before changing it.
                tau = self._take_tau(elem, ion, line)
            for i in strong:
                try:
                    tau[i], mask[i] = voigt.do_hcd_fit(tau[i], tau_thresh=tau_thresh, masktau=masktau)
                except AssertionError:
                    print("Masking failed to converge on spectrum %d of %d" % (i,np.shape(tau)[0]))
                    mask[i] = True
                    continue
            assert not mask.all()
            if mean_flux_desired is not None:
                #Pass the mask rather than compressing the array, which is a full copy.
                scale = fstat.mean_flux(tau, mean_flux_desired=mean_flux_desired, mask=mask if mask.any() else None, pool=self.pool)
        if mean_flux_desired is not None:
            if tau_thresh is None or np.size(strong) == 0:
                tau = self._take_tau(elem, ion, line)
            np.multiply(tau, scale, out=tau)
            if tau_thresh is not None:
                tau[mask] = -np.log(mean_flux_desired)
        elif tau_thresh is not None and np.size(strong) > 0:
            tau[mask] = -np.log(fstat.mean_flux_unscaled(tau, mask=mask, pool=self.pool))
        return tau

    def get_mean_flux(self, elem="H", ion=1, line=1215, tau_thresh=None):
        """Get the mean flux along a set of sightlines"""
        tau = self._filter_tau_rescale(elem, ion, line, tau_thresh=tau_thresh)
        return fstat.mean_flux_unscaled(tau, pool=self.pool)

    def get_flux_pdf(self, elem="H", ion=1, line=1215, nbins=20, mean_flux_desired=None, tau_thresh=None):
        """Get the flux PDF, a histogram of the flux values."""
        tau = self._filter_tau_rescale(elem, ion, line, tau_thresh=tau_thresh, mean_flux_desired=mean_flux_desired)
        return fstat.flux_pdf(tau, nbins=nbins, pool=self.pool)

    def get_flux_power_1D(self, elem="H", ion=1, line=1215, mean_flux_desired=None, window=False, tau_thresh=None, masktau=1):
        """Get the power spectrum of (variations in) the flux along the line of sight.
        This is: P_F(k_F) = <d_F d_F>
                 d_F = e^-tau / mean(e^-tau) - 1
        Arguments:
            mean_flux_desired: if not None, the spectral optical depths will be rescaled
                to match the desired mean flux.
            window: if True, the flux power spectrum is divided by the window function for the pixel width.
                    This interacts poorly with mean flux rescaling.
            tau_thresh: threshold optical depth for a strong absorber. Pixels around the strong absorber are set to the mean flux after mean flux rescaling."""
        tau = self._filter_tau_rescale(elem, ion, line, tau_thresh=tau_thresh, masktau=masktau, mean_flux_desired=mean_flux_desired)
        #Mean flux rescaling does not commute with the spectrum resolution correction!
        if mean_flux_desired is not None and window is True and self.spec_res > 0:
            raise ValueError("Cannot sensibly rescale mean flux with gaussian smoothing")
        (kf, avg_flux_power) = fstat.flux_power(tau, self.vmax, spec_res=self.spec_res, mean_flux_desired=None, window=window, pool=self.pool)
        return kf[1:], avg_flux_power[1:]

    def get_flux_power_3D(self, comm_nbodykit=None, elem="H", ion=1, line=1215, mean_flux_desired=None, tau_thresh=None, dk=None, Nmu=10):
        """Get the power spectrum of (variations in) the flux along the line of sight.
        This is: P_F(k_F) = <d_F d_F>
                 d_F = e^-tau / mean(e^-tau) - 1
        Arguments:
            comm_nbodykit: the MPI communicator to use for the nbodykit FFT, usually you don't need to set this.
            elem: element to use for the optical depth
            ion: ion to use for the optical depth, i.e. 1 for HI
            line: line to use for the optical depth, i.e. 1215 for Lyman alpha
            mean_flux_desired: if not None, the spectral optical depths will be rescaled
                to match the desired mean flux.
            tau_thresh: the contiguous regions around pixels with a total optical depth greater than this value are set to the mean flux after mean flux rescaling.
            dk: the k bin width to use for the power spectrum, in h/cMpc units. If None, the default is used which is 2pi/boxsize.
            Nmu: the number of mu bins to use for the power spectrum, the default 10 is what usually used for 3D correlation functions.
            """
        tau = self._filter_tau_rescale(elem, ion, line, tau_thresh=tau_thresh, mean_flux_desired=mean_flux_desired)
        (k, mu, avg_flux_power) = fstat.flux_power_3d(comm_nbodykit, tau, self.box, mean_flux_desired=None, dk=dk, Nmu=Nmu, quiet=False)
        # The fist row is the k=0, which we ommit
        return k[1:,:], mu[1:,:], avg_flux_power[1:,:]

    def spline_fit(self, flux_i, chi_min=3., vel_seg_min=10., ini_break_spacing=50.):
        """
        Fit flux spectra (converge chi^2) using a cubic spline with adaptive breakpoints.

        chi_min = minimum change in chi^2 to accept a new breakpoint
        vel_seg_min = segment size limit (km/sec) i.e. resolution minimum
        ini_break_spacing = initial breakpoint spacing (km/sec)

        Returns: splines for each sightline (tau.shape)
        Note -- splines may return flux outside the 0 < F < 1 range
        """
        from scipy.interpolate import LSQUnivariateSpline
        def chi_squared(expected, observed):
        # observed is the fit, expected is the original spectrum
            return np.sum(((expected - observed)/np.std(expected))**2)

        # array of velocities (km/sec), i.e. x-axis
        vel = np.linspace(0, self.vmax, flux_i.shape[1])
        vel_stepsize = vel[1]-vel[0] # velocity bin size (km/sec)
        if vel_stepsize >= vel_seg_min:
            raise ValueError("Velocity resolution must be less than minimum segment size (vel_stepsize < vel_seg_min)")

        # index spacing to get ~velocity breakpoint spacing
        ind_break_spacing = int(np.round(ini_break_spacing/vel_stepsize))

        all_spline_flux = np.zeros(flux_i.shape)
        for j in range(flux_i.shape[0]):

            flux = flux_i[j] # flux for current sight line

            # initial interior breakpoints
            interior_inds = np.arange(ind_break_spacing, vel.size, ind_break_spacing)
            # ensure the last segment is larger than vel_seg_min
            # 'segments' are the data between pairs of breakpoints
            if (vel[-1] - vel[interior_inds[-1]]) < vel_seg_min:
                interior_inds = interior_inds[:-1]

            # initialize number of unconverged segments (to start while loop)
            n_unconverged = 1
            while n_unconverged > 0: # while there are unconverged segments
                # fit the spline using the current step breakpoints
                current_spline = LSQUnivariateSpline(vel, flux, vel[interior_inds], k=3, ext=3)

                # indices for breakpoints, with start and end (interior + boundary points)
                all_inds = np.concatenate([[0], interior_inds, [vel.size]])
                # indices for breakpoints for maximal next step
                # (i.e. with breakpoints added between current pairs)
                next_inds = np.sort(np.concatenate([all_inds, (all_inds[:-1] + all_inds[1:])//2]))[1:-1]
                # fit the spline using the next step breakpoints, next_inds
                next_spline = LSQUnivariateSpline(vel, flux, vel[next_inds], k=3, ext=3)

                # initialize array to contain new breakpoints to be added
                new_bp = np.empty(0, dtype=int)
                for i in range(all_inds.size-1): # for each segment
                    # current segment velocities
                    seg_vel = vel[all_inds[i]:all_inds[i+1]+1]
                    # current segment flux
                    seg_flux = flux[all_inds[i]:all_inds[i+1]+1]
                    # current segment spline flux
                    seg_spline_flux = current_spline(seg_vel)

                    # chi squared for current spline versus input flux
                    chisq = chi_squared(seg_flux, seg_spline_flux)
                    # chisq for SAME segments, with added breakpoints
                    next_chisq = chi_squared(seg_flux, next_spline(seg_vel))

                    # segments sizes that would result from including proposed breakpoint
                    new_segs = np.array([seg_vel.max()-vel[next_inds[2*i]], vel[next_inds[2*i]]-seg_vel.min()])
                    # if chisq changes more than chi_min AND new segments > vel_seg_min
                    if (chisq-next_chisq) > chi_min and new_segs[0] >= vel_seg_min and new_segs[1] >= vel_seg_min:
                        # add the breakpoint ~halfway in the segment which we just tested. Do not compute it again:
                        # rounding it differently can make a segment smaller than vel_seg_min. At the end of the
                        # spectrum the next breakpoint is then on the last pixel, which the spline does not allow.
                        new_bp = np.append(new_bp, next_inds[2*i])

                # number of segments that were improved with additional breakpoints
                n_unconverged = new_bp.size

                if n_unconverged > 0: # if there is at least 1 breakpoint to add
                    # add that breakpoint to the list of breakpoints and sort
                    interior_inds = np.sort(np.append(interior_inds, new_bp))

            # add current sight line spline to array of splines
            all_spline_flux[j] = current_spline(vel)

        return all_spline_flux


    def renormalize_flux(self, flux, section_size):
        """
        Renormalize flux into sections approximately section_size.

        flux = input flux, np.exp(-tau)
        section_size = desired section size

        Return: array of renormalized flux, arranged by section
        (i.e. the first section for all sight lines, then the 2nd section . . .)
        Sections where the flux is never positive are set to zero.
        """

        # velocity step size (resolution, km/sec)
        vel_stepsize = self.vmax/(flux.shape[1]-1)

        if section_size < vel_stepsize/self.velfac or section_size > self.box:
            raise ValueError("Section size must be greater than spatial resolution and <= box size.\n"+"Spatial resolution is "+str(vel_stepsize/self.velfac)+", box size is "+str(self.box))

        # number of (non-integer) sections that could fit into the box
        n_sections = self.box/section_size
        # number of indices for each section to get ~section_size
        n_inds = int(np.floor(self.vmax/(n_sections*vel_stepsize)))

        # initialize array for storing section flux
        # shape is [num_sight_lines * n_sections_per_sight_line, section length + 1]
        flux_sections = np.zeros([flux.shape[0]*int(np.floor(n_sections)), n_inds+1])

        # running counter for the flux_sections array index (where to store)
        fs_ind = 0
        for i in range(int(np.floor(n_sections))): # for each section

            for j in range(flux.shape[0]): # for each line of sight

                # store the ith section flux into the flux_sections array
                flux_sections[fs_ind] = flux[j, i*n_inds:(i+1)*n_inds+1]
                # and divide by the maximum in the section
                max_flux = flux_sections[fs_ind].max()
                if max_flux > 0:
                    flux_sections[fs_ind] = flux_sections[fs_ind]/max_flux
                else:
                    # Noise can make the flux negative everywhere in a saturated section.
                    # Dividing by a negative maximum would turn the most negative flux into the
                    # brightest, with a negative optical depth. There is no flux to measure, so use zero.
                    flux_sections[fs_ind] = 0
                fs_ind = fs_ind + 1

        return flux_sections


    def compute_curvature(self, flux):
        """
        Compute mean absolute curvatures for a set of flux spectra.

        Returns: the mean absolute curvature for each spectra passed, leaving out
        those where it cannot be measured because too few pixels have 0.1 < flux < 0.9.
        """

        # velocities, needed for more accurate derivatives
        vel = np.linspace(0, self.vmax, self.nbins)[0:flux.shape[1]]
        # initialize an array for the mean absolute curvatures
        curvature = np.zeros(flux.shape[0])

        for i in range(curvature.size): # for each section

            # limit flux to 0.1 < F < 0.9
            flux_range = np.where(np.logical_and(flux[i] > 0.1, flux[i] < 0.9))[0]
            # check that enough values actually fall in this range for a second derivative
            if flux_range.size > 2:
                # get first derivative
                flux_p = np.gradient(flux[i, flux_range], vel[flux_range], edge_order=2)
                # and get second derivative
                flux_pp = np.gradient(flux_p, vel[flux_range], edge_order=2)

                # compute the mean absolute curvature
                curvature[i] = np.mean(np.abs(flux_pp/((1 + flux_p**2)**(3/2))))

        # ensure only sections with non-zero curvature are returned
        curvature = curvature[np.where(curvature > 0)]

        return curvature


    def get_curvature(self, elem, ion, line, section_size=0, snr_input=None, chi=3., seg_res=10., ini_break=50.):
        """
        Calculate the mean absolute curvature for a set of sight lines. Renormalizes each sight line spectra
        into sections of size section_size, then rescales them before computing the curvature.

        section_size = desired (spatial) size of spectra sections (spatial res <= section_size <= box size)
        snr_input = snr for the flux (array of size n_sightlines)
        chi = minimum chi^2 change to accept a new breakpoint in spline fitting
        seg_res = segment size limit (km/sec) i.e. resolution minimum for spline fitting
        ini_break = initial breakpoint spacing (km/sec) for spline fitting

        Returns: mean absolute curvature for each section of each sight line. Sections where it
        cannot be measured, such as saturated ones, are left out.
        """

        # check for noise in spectra, get spline fits accordingly
        # if no noise is requested, just return the flux
        if snr_input is None:
            flux = np.exp(-self.get_tau(elem, ion, line))

        # if a noise input is specified here, add that, then fit spline
        else:
            flux_i = self.add_noise(snr_input, np.exp(-self.get_tau(elem, ion, line)))[0]
            flux = self.spline_fit(flux_i, chi_min=chi, vel_seg_min=seg_res, ini_break_spacing=ini_break)

        if section_size == 0: # if no section size is passed, assume boxsize
            section_size = self.box
        # renormalize in section_size chunks (i.e. divide spectra and normalize)
        flux_sections = self.renormalize_flux(flux, section_size)
        nonzeroflux_sections = flux_sections[flux_sections > 0]
        # rescale the renormalized sections
        # tau should be nearly all the optical depths (minus where flux <= 0)
        tau = -np.log(nonzeroflux_sections)
        # get the scaling factor
        scale = fstat.mean_flux(tau, np.exp(-fstat.obs_mean_tau(1/self.atime - 1)), pool=self.pool)
        # scale the positive flux
        # non-positive flux will be removed in the call to compute_curvature
        flux_sections[flux_sections > 0] = nonzeroflux_sections**scale
        # compute mean absolute curvature for each rescaled, renormalized section
        curvature = self.compute_curvature(flux_sections)

        return curvature
