"""Small class for reading in subfind tables in HDF5 format"""
import glob
import re
import os.path as path
import h5py
import numpy as np

def _file_number(fname):
    """Get the number of a file, for sorting: file 10 should be after file 9, not after file 1.
    This is the order of the halos. If there is only one file it has no number."""
    match = re.search(r"\.([0-9]+)\.hdf5$", fname)
    return int(match.group(1)) if match else 0

class SubFindHDF5:
    """
    Class to read the subfind tables from a directory.
    Reads all arrays from all tables and concatenates them together.
    """
    def __init__(self, base, num):
        snap=str(num).rjust(3,'0')
        fofdir = path.join(base,"groups_"+snap)
        fofpatt = fofdir+"/fof_subhalo_tab_"+snap+"*.hdf5"
        #Get a list of the files
        self.foffiles = sorted(glob.glob(fofpatt), key=_file_number)
        if len(self.foffiles) == 0:
            raise IOError("No halo catalogue found at "+fofpatt)
        f = h5py.File(self.foffiles[0],'r')
        #Find out how many of each type of thing we have by reading the header
        self._sizes = {}
        self._sizes["Group"] = f["Header"].attrs["Ngroups_Total"]
        self._sizes["Subhalo"] = f["Header"].attrs["Nsubgroups_Total"]
        #This is not actually used yet
        self._sizes["IDs"] = f["Header"].attrs["Nids_Total"]
        f.close()
        #Find the group and subhalo array names
        self.Grpnames = self._get_names("Group")
        self.Subnames = self._get_names("Subhalo")
        self._cache = {}
        self._cache["Group"] = {}
        self._cache["Subhalo"] = {}

    def _get_names(self, dset):
        """Get the names of the arrays in dset, from the first file with any: those with no halos have no arrays."""
        for fname in self.foffiles:
            with h5py.File(fname, 'r') as f:
                if dset in f and len(f[dset]) > 0:
                    return list(f[dset].keys())
        return []

    def get_grp_names(self):
        """Get the names of all arrays attached to groups"""
        return self.Grpnames

    def get_sub_names(self):
        """Get the names of all arrays attached to subhalos"""
        return self.Subnames

    def _get_single_file_array(self, fname, dset, name):
        """Get the desired dataset from a single file, or None if it is not there."""
        with h5py.File(fname,'r') as f:
            try:
                return np.array(f[dset][name])
            except KeyError:
                return None

    def _get_array(self, dset, name):
        """Get the array called 'name' from the array 'dset'"""
        try:
            return self._cache[dset][name]
        except KeyError:
            #Files which contain no halos do not have the array. Leave them out, rather than
            #using an empty array, which may have the wrong shape or type.
            data = [self._get_single_file_array(ff, dset, name) for ff in self.foffiles]
            data = [dd for dd in data if dd is not None]
            if len(data) > 0:
                data = np.concatenate(data)
            elif self._sizes[dset] == 0:
                data = np.array([])
            else:
                raise KeyError("No array called "+name+" in "+dset) from None
        #Check we found everything
        assert np.shape(data)[0] == self._sizes[dset]
        self._cache[dset][name] = data
        return data

    def get_sub(self, name):
        """Get the array called 'name' from the Subhalo arrays"""
        return self._get_array("Subhalo", name)

    def get_grp(self, name):
        """Get the array called 'name' from the Group arrays"""
        return self._get_array("Group", name)
