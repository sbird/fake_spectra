# -*- coding: utf-8 -*-
"""Test reading HDF5 snapshots with MPI. Each rank is a thread, so this does not need MPI."""

from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np
import pytest

from fake_spectra import abstractsnapshot as absn
from test_kernel import make_particles, write_hdf5, make_spectra, cubic
from test_spectra import FakeMPI

class FakeComm:
    """One rank of a communicator"""
    IN_PLACE = None
    SUM = None
    def __init__(self, shared, rank, size):
        (self.shared, self.rank, self.size) = (shared, rank, size)
        #So that this can also be used as the MPI module
        self.COMM_WORLD = self
    def Get_rank(self):
        """Number of this rank"""
        return self.rank
    def Get_size(self):
        """Number of ranks"""
        return self.size
    def Allreduce(self, *args, **kwargs):
        """Sum over ranks"""
        self.shared.Allreduce(*args, **kwargs)

def run_ranks(func, size):
    """Call func(MPI) on each rank, and return a list of the results."""
    shared = FakeMPI(size)
    def run(rank):
        try:
            return func(FakeComm(shared, rank, size))
        except BaseException:
            #Do not leave the other ranks waiting
            shared.barrier.abort()
            raise
    with ThreadPoolExecutor(size) as pool:
        return list(pool.map(run, range(size)))

@pytest.fixture(name="base", scope="module")
def fixture_base(tmp_path_factory):
    """A snapshot with two files"""
    base = tmp_path_factory.mktemp("snap")
    write_hdf5(base, make_particles(cubic, 33))
    return base

@pytest.mark.parametrize("size", [1, 2, 3, 5])
def test_files_per_rank(tmp_path, size):
    """Every file should be read by exactly one rank, and shared evenly."""
    (tmp_path / "snapdir_003").mkdir()
    for nn in range(4):
        with h5py.File(tmp_path / "snapdir_003" / ("snap_003.%d.hdf5" % nn), 'w') as ff:
            ff.create_group("Header").attrs["Time"] = 0.25
            ff["PartType0/Density"] = np.array([nn])
    def read(comm):
        snap = absn.HDF5Snapshot(3, str(tmp_path), comm)
        #Every rank can read the header
        assert snap.get_header_attr("Time") == 0.25
        return [snap.get_data(0, "Density", nn)[0] for nn in range(snap.get_n_segments())]
    files = run_ranks(read, size)
    assert sorted(sum(files, [])) == [0, 1, 2, 3]
    nfiles = [len(ff) for ff in files]
    assert max(nfiles) - min(nfiles) <= 1
    with pytest.raises(IOError):
        absn.HDF5Snapshot(4, str(tmp_path), FakeComm(None, 0, size))

#There are two files, so the larger sizes have ranks with nothing to read.
@pytest.mark.parametrize("size", [1, 2, 3, 5])
def test_spectra_mpi(base, size):
    """The spectra should not depend on the number of ranks, and should be the same on all of them."""
    def get_results(mpi):
        #The simulation directory, as without MPI, and the directory with the snapshot files should both work.
        directory = base if size != 2 else base / "snapdir_003"
        spec = make_spectra(directory, MPI=mpi)
        return [spec.get_col_density("H", 1), spec.get_tau("H", 1, 1215), spec.get_velocity("H", 1),
                spec.get_temp("H", 1), spec.get_dens_weighted_density("H", 1)]
    single = make_spectra(base)
    expected = [single.get_col_density("H", 1), single.get_tau("H", 1, 1215), single.get_velocity("H", 1),
                single.get_temp("H", 1), single.get_dens_weighted_density("H", 1)]
    for results in run_ranks(get_results, size):
        for (res, exp) in zip(results, expected):
            assert np.max(np.abs(exp)) > 0
            np.testing.assert_allclose(res, exp, rtol=1e-4, atol=1e-5*np.max(np.abs(exp)))
