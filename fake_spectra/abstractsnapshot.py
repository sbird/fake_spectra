"""Class to abstract the reading of multiple file types for the spectral generator.
Currently supports hdf5 and bigfile."""

import os
import glob
import numpy as np
import h5py

from . import unitsystem

try:
    import bigfile
except ImportError:
    bigfile = False

def AbstractSnapshotFactory(num, base, comm=None):
    """Function to get a snapshot in whichever format is present"""
    #First try to open it as an HDF5 snapshot
    try:
        return HDF5Snapshot(num, base, comm)
    except IOError:
        if bigfile is False:
            raise IOError("Not an HDF5 snapshot: ", base)
        try:
            return BigFileSnapshot(num, base, comm)
        except (IOError,bigfile.BigFileError):
            raise IOError("Not a bigfile or HDF5 snapshot: ",base)

class AbstractSnapshot(object):
    """A class to abstract a simulation snapshot, so we can use a uniform interface for both HDF5 and bigfile."""
    def __init__(self):
        #Map of (only changed) block names between HDF5 and bigfile snapshots.
        self.hdf_to_bigfile_map = { "Coordinates" : "Position",
                                    "Velocities": "Velocity", "Masses": "Mass",
                                    "NeutralHydrogenAbundance": "NeutralHydrogenFraction",
                                    "GFM_Metallicity": "Metallicity", "GFM_Metals": "Metals"
                                  }
        #This requires python 2.7
        self.bigfile_to_hdf_map = {v : k for (k,v) in self.hdf_to_bigfile_map.items()}

    def __del__(self):
        try:
            #Note that we will segfault if bigfile is used after close.
            self._f_handle.close()
        except AttributeError:
            pass

    def get_header_attr(self, attr):
        """Return an attribute of the simulation header"""
        attr = self._f_handle["Header"].attrs[attr]
        if isinstance(attr, np.ndarray) and np.size(attr) == 1:
            try:
                return attr[0]
            except IndexError:
                return attr
        return attr

    def get_kernel(self):
        """Get the integer corresponding to a density kernel for each particle.
           The types understood are defined in absorption.h and are currently:
               0 - Top hat kernel
               1 - SPH cubic spline kernel.
            Further additions should match the types defined in allvars.h of MP-Gadget, which are:
                DENSITY_KERNEL_CUBIC_SPLINE = 1,
                DENSITY_KERNEL_QUINTIC_SPLINE = 2,
                DENSITY_KERNEL_QUARTIC_SPLINE = 4,
        """
        return 1

    def get_n_segments(self):
        """Return the number of segments. Number of files on HDF5,
           but may be whatever in convenient for bigfile."""
        raise NotImplementedError

    def get_blocklen(self, part_type, blockname, segment):
        """Get the length of a block"""
        raise NotImplementedError

    def get_data(self, part_type, blockname, segment):
        """Get the data for a particular block, specified
        using either the BigFile names or the HDF5 names.
        Segment: which data segment to load."""
        raise NotImplementedError

    def get_npart(self):
        """Get number of particles in snapshot. Special for HDF5."""
        return self.get_header_attr("TotNumPart")

    def get_omega_baryon(self):
        """Get omega baryon. Special for HDF5."""
        return self.get_header_attr("OmegaBaryon")

    def get_smooth_length(self, part_type, segment):
        """Gets the smoothing length: the radius at which the kernel reaches zero.
        Special for HDF5, as Arepo stores something else in the SmoothingLength array.
        This is what all versions of Gadget store, whatever the shape of the kernel. It is H in
        Price 2011 (arxiv 1012.1885), not h: H = 2h for the cubic spline and 3h for the quintic.
        Our kernels are defined between 0 and 1, so it needs no conversion.
        """
        return self.get_data(part_type, "SmoothingLength",segment=segment)

    def get_mass(self, part_type, segment):
        """Get the particle masses in code units. Gadget does not write the masses
        if they are all the same: they are then in the header, and this returns a scalar."""
        try:
            return self.get_data(part_type, "Masses", segment=segment)
        except KeyError:
            mass = self.get_header_attr("MassTable")[part_type]
            if mass <= 0:
                raise
            return mass

    def get_units(self):
        """Get the base scales for the unit system. Any which are not in the header use the default."""
        scales = {}
        missing = []
        for name in ("UnitLength_in_cm", "UnitMass_in_g", "UnitVelocity_in_cm_per_s"):
            try:
                scales[name] = self.get_header_attr(name)
            except KeyError:
                missing.append(name)
        if missing:
            print("Warning: %s not in snapshot header. Using default (from kpc/h, 10^10 Msun/h, km/s)." % ", ".join(missing))
        return unitsystem.UnitSystem(**scales)

    def get_peculiar_velocity(self, part_type, segment):
        """Get the peculiar velocity in internal units: multiply by UnitVelocity_in_cm_per_s for cm/s.
        Converts out the various Gadget comoving a factors."""
        vel = self.get_data(part_type, "Velocities", segment = segment)
        atime = self.get_header_attr("Time")
        vel *= np.sqrt(atime)
        return vel

    def get_temp(self,part_type, segment,hy_mass=0.76, units=None):
        """Compute temperature (in K) from internal energy.
           Uses: internal energy
                 electron abundance
                 hydrogen mass fraction (0.76)
           Factor to convert U (J/kg) to T (K) : U = N k T / (γ - 1)
           T = U (γ-1) μ m_P / k_B
           where k_B is the Boltzmann constant
           γ is 5/3, the perfect gas constant
           m_P is the proton mass

           μ = 1 / (mean no. molecules per unit atomic weight)
             = 1 / (X + Y /4 + E)
             where E = Ne * X, and Y = (1-X).
             Can neglect metals as they are heavy.
             Leading contribution is from electrons, which is already included
             [+ Z / (12->16)] from metal species
             [+ Z/16*4 ] for OIV from electrons."""
        #convert U (J/kg) to T (K) : U = N k T / (γ - 1)
        #T = U (γ-1) μ m_P / k_B
        #where k_B is the Boltzmann constant
        #γ is 5/3, the perfect gas constant
        #m_P is the proton mass
        #μ is 1 / (mean no. molecules per unit atomic weight) calculated in loop.
        #Internal energy units are 10^-10 erg/g
        if units is None:
            units = self.get_units()
        ienergy = self.get_data(part_type, "InternalEnergy", segment=segment)*units.UnitInternalEnergy_in_cgs
        #Calculate temperature from internal energy and electron abundance
        nelec = self.get_data(part_type, "ElectronAbundance", segment=segment)
        muienergy = 4 / (hy_mass * (3 + 4*nelec) + 1)*ienergy
        #So for T in K, boltzmann in erg/K, internal energy has units of erg/g
        temp = (units.gamma-1) * units.protonmass / units.boltzmann * muienergy
        return temp

class HDF5Snapshot(AbstractSnapshot):
    """Specialised class for loading HDF5 snapshots"""
    def __init__(self, num, base, comm):
        #MPI communicator
        self.comm = comm
        all_files = self._get_all_files(num, base)
        self._files = self._get_rank_files(all_files)
        self._files.reverse()
        #If there are more ranks than files, this rank has no particles.
        #It still needs to read the header, which is the same in every file.
        if len(self._files) > 0:
            self._f_handle = h5py.File(self._files[0], 'r')
            self._handle_num = 0
        else:
            self._f_handle = h5py.File(all_files[0], 'r')
            self._handle_num = None
        AbstractSnapshot.__init__(self)

    def _get_all_files(self, num, base):
        """Get a sorted list of all the files in a snapshot.
        Input:
            num - snapshot number
            base - simulation directory, or the directory containing the snapshot files."""
        fname = base
        snap=str(num).rjust(3,'0')
        new_fname = os.path.join(base, "snapdir_"+snap)
        #Check for snapshot directory
        if os.path.exists(new_fname):
            fname = new_fname
        #Find a file
        fnames = glob.glob(os.path.join(fname, "snap_"+snap+"*hdf5"))
        if len(fnames) == 0:
            fnames = glob.glob(os.path.join(fname, "snapshot_"+snap+"*hdf5"))
        fnames = [fff for fff in sorted(fnames) if h5py.is_hdf5(fff)]
        if len(fnames) == 0:
            raise IOError("No files found")
        return fnames

    def _get_rank_files(self, fnames):
        """Get the files which this rank should read. Each file is read by one rank,
        and the number for each rank differs by at most one. It is zero for some if there are more ranks than files."""
        if self.comm is None:
            return list(fnames)
        return fnames[self.comm.Get_rank()::self.comm.Get_size()]

    def get_data(self, part_type, blockname, segment):
        """Get the data for a particular particle type.
           Segment: which file to load from."""
        if blockname in self.bigfile_to_hdf_map.keys():
            blockname = self.bigfile_to_hdf_map[blockname]
        if segment < 0:
            def _getone(ff):
                """Get data from one file"""
                fhandle = h5py.File(ff,'r')
                return np.array(fhandle["PartType"+str(part_type)][blockname])
            return np.concatenate([_getone(ff) for ff in self._files])
        if self._handle_num != segment:
            self._f_handle.close()
            self._f_handle = h5py.File(self._files[segment],'r')
            self._handle_num = segment
        return np.array(self._f_handle["PartType"+str(part_type)][blockname])

    def get_npart(self):
        """Get the total number of particles in the snapshot."""
        #Cast to int64 first: numpy 2 no longer promotes uint32 * 2**32 to a wider type.
        npart = np.asarray(self.get_header_attr("NumPart_Total"), dtype=np.int64)
        highword = np.asarray(self.get_header_attr("NumPart_Total_HighWord"), dtype=np.int64)
        return npart + 2**32 * highword

    def get_omega_baryon(self):
        """Get omega_baryon from a single file (neglecting stars)."""
        mass_dm = self.get_header_attr("MassTable")[1]*self.get_header_attr("NumPart_ThisFile")[1]
        mass_bar = np.sum(self._f_handle["PartType0"]["Masses"])
        return mass_bar/(mass_bar+mass_dm)*self.get_header_attr("Omega0")

    def get_n_segments(self, part_type=None):
        """Return the number of segments. Number of files on HDF5,
           but may be whatever in convenient for bigfile. part_type
           is not used here, it is gotten just for compatibility.
           With MPI this is the number for this rank, which may be zero.
        """
        return len(self._files)

    def get_blocklen(self, part_type, blockname, segment):
        """Get the length of a block"""
        if blockname in self.bigfile_to_hdf_map.keys():
            blockname = self.bigfile_to_hdf_map[blockname]
        if self._handle_num != segment:
            self._f_handle.close()
            self._f_handle = h5py.File(self._files[segment],'r')
            self._handle_num = segment
        return self._f_handle["PartType"+str(part_type)][blockname].len()

    def get_smooth_length(self, part_type, segment):
        """Figures out if the particles are from AREPO or GADGET
        and computes the smoothing length.
        Note the Volume array in HDF5 is comoving and this returns a comoving smoothing length
        Our kernels are normalised so that a particle with smoothing length h
        and density m / h^3 has mass m: see GasProperties.get_interp_rhoH.
        So the smoothing length for Arepo is Volume^{1/3}

        Note that for the top hat kernel this is a sphere with 4 pi / 3 ~ 4.2 times the volume of the cell,
        with the density reduced by the same factor to conserve mass. So about four cells overlap at each point,
        and the density is smoothed over them. Do not shrink the radius to (3 Volume / 4 pi)^{1/3} to match
        the cell volume: equal volume spheres do not tile space, so some of the sightline would be in no
        cell at all, and the spectra are further from those of the real mesh. Use the voronoi kernel to avoid
        the smoothing. That uses this length only as a first guess for which cells may intersect a sightline.

        For gadget this is the radius at which the kernel reaches zero, as stored in the snapshot.
        Arguments:
            Baryon particles from a simulation
        Returns:
            Array of smoothing lengths in code units.
        """
        #Are we arepo? If we are a modern version we should have this array.
        try:
            radius = np.power(self.get_data(part_type, "Volume",segment=segment), 1./3)
        except KeyError:
            #If we don't have a Volume array we are gadget, and
            #the SmoothingLength array is actually the smoothing length.
            try:
                radius = super().get_smooth_length(part_type, segment)
            except KeyError:
                #Very new Arepo has Density and Masses but no volume.
                density = self.get_data(part_type, "Density",segment=segment)
                mass = self.get_data(part_type, "Masses",segment=segment)
                volume = mass/density
                radius = np.power(volume, 1./3)
        return radius

    def get_kernel(self):
        """Get the integer corresponding to a density kernel for each particle.
           The types understood are defined in absorption.h and are currently:
               0 - Top hat kernel (for Arepo)
               1 - SPH cubic spline kernel (for Gadget).
               2 - A partial reconstruction of the Voronoi mesh, for Arepo.
               3 - SPH quintic spline kernel (for modern SPH Gadget)
        """
        #We are an older Arepo version if there is a Volume key
        if "Volume" in self._f_handle["PartType0"].keys():
            return 0
        #We are Gadget
        if "SmoothingLength" in self._f_handle["PartType0"].keys():
            return 1
        #We are Arepo if there is no smoothing length.
        #return 0 for the tophat kernel. 2 is also an option,
        #but has too many edge cases to be the default.
        return 0

class BigFileSnapshot(AbstractSnapshot):
    """Specialised class for loading HDF5 snapshots"""
    def __init__(self, num, base, comm=None):
        self.comm = comm
        if self.comm is not None :
            self.rank = comm.Get_rank()
            self.size = comm.Get_size()
        else :
            self.size = 1
            self.rank = 0
        self.parts_rank = None
        fname = base
        snap=str(num).rjust(3,'0')
        new_fname = os.path.join(base, "PART_"+snap)
        #Check for snapshot directory
        if os.path.exists(new_fname):
            fname = new_fname
        self._f_handle = bigfile.BigFile(fname, 'r')
        if "Header" not in self._f_handle.blocks:
            raise IOError("No BigFile snapshot at",new_fname)
        AbstractSnapshot.__init__(self)

    def get_data(self, part_type, blockname, segment):
        """Get the data for a particular block, specified
        using either the BigFile names or the HDF5 names.
        Segment: which data segment to load."""
        if blockname in self.hdf_to_bigfile_map.keys():
            blockname = self.hdf_to_bigfile_map[blockname]
        try:
            (start, end) = self._segment_to_partlist(part_type = part_type, segment=segment)
            return self._f_handle[str(part_type)+"/"+blockname][start:end]
        except bigfile.BigFileError:
            raise KeyError("Not found:"+str(part_type)+"/"+blockname)

    def get_n_segments(self, part_type, chunk_size = 256.**3):
        """Distribute particles among ranks. Also, break the load on each rank into segments containing
        chunk_size particles and return number of these segments for each rank"""
        #Store number of particles on each rank in an array
        self.parts_rank = ((self.get_npart()[part_type]//self.size)*np.ones(shape=(self.size,))).astype(int)
        remainder = int(self.get_npart()[part_type]%self.size)
        # Some ranks would get one more particle
        if remainder !=0 :
            self.parts_rank[0:remainder] += 1
        return int(np.max([1,self.parts_rank[self.rank]/chunk_size]))

    def get_blocklen(self, part_type, blockname, segment):
        """Get the length of a block"""
        if blockname in self.hdf_to_bigfile_map.keys():
            blockname = self.hdf_to_bigfile_map[blockname]
        try:
            (start, end) = self._segment_to_partlist(part_type=part_type, segment=segment)
            if end is not None:
                return end - start
            #Last segment has no end
            return self._f_handle[str(part_type)+"/"+blockname].size - start

        except bigfile.BigFileError:
            raise KeyError("Not found:"+str(part_type)+"/"+blockname)

    def _segment_to_partlist(self, part_type, segment):
        """Get the first and last particle in a segment."""
        if segment < 0:
            return (0, None)
        # Get number of segments on this rank which we break particles into
        n_segments = self.get_n_segments(part_type)
        # Length of one segment
        one_segment = int(self.parts_rank[self.rank]/n_segments)
        if self.rank ==0 :
            first_part_rank = 0
        else:
            # First particle for this rank depends on particles be taken by previous ranks
            first_part_rank = np.sum(self.parts_rank[0:self.rank])
        return (first_part_rank+one_segment*segment, first_part_rank+one_segment*(segment+1))

    def get_kernel(self):
        """Get the integer corresponding to a density kernel for each particle.
           SPH cubic and quintic splines are implemented. Values are:
               0 - Top hat kernel (for Arepo)
               1 - SPH cubic spline kernel (for Gadget).
               2 - A partial reconstruction of the Voronoi mesh, for Arepo.
               3 - SPH quintic spline kernel (for modern SPH Gadget)
            The types defined in allvars.h of MP-Gadget are:
                DENSITY_KERNEL_CUBIC_SPLINE = 1,
                DENSITY_KERNEL_QUINTIC_SPLINE = 2,
                DENSITY_KERNEL_QUARTIC_SPLINE = 4,
        """
        try:
            kernel = self.get_header_attr("DensityKernel")
            if kernel == 2:
                return 3
        except KeyError:
            kernel = 1
        #Other types are not yet supported.
        if kernel not in (1, 3):
            raise ValueError("The snapshot used DensityKernel = %s (4 is quartic), which is not supported. "
                             "Choose the closest with the kernel argument, eg, kernel='quintic'." % kernel)
        return kernel

    def get_peculiar_velocity(self, part_type, segment):
        """Get the peculiar velocity in internal units. Converts out the various Gadget comoving a factors."""
        vel = self.get_data(part_type, "Velocity", segment = segment)
        pecvel = self.get_header_attr("UsePeculiarVelocity")
        if not pecvel:
            atime = self.get_header_attr("Time")
            vel /= atime
        return vel
