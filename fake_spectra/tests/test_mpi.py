# -*- coding: utf-8 -*-
"""Test reading HDF5 snapshots with MPI. Each rank is a thread, so this does not need MPI."""

from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np
import pytest

from fake_spectra import abstractsnapshot as absn
from test_kernel import make_particles, write_hdf5, make_spectra, cubic, BOX, NSIDE
from test_spectra import FakeMPI, fake_spectra_object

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
    def allgather(self, obj):
        """List of obj from every rank"""
        return self.shared.allgather(obj, self.rank)
    def Allgatherv(self, send, recv):
        """Join arrays from every rank"""
        self.shared.Allgatherv(send, recv, self.rank)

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

def all_quantities(spec, metals=False):
    """Everything which is interpolated from the particles"""
    result = [spec.compute_spectra("H", 1, 1215, False), spec.compute_spectra("H", 1, 1215, True), spec.get_velocity("H", 1),
              spec.get_temp("H", 1), spec.get_dens_weighted_density("H", 1)]
    if metals:
        result.append(spec.compute_spectra("C", 4, 1548, False))
    return result

@pytest.mark.parametrize("kernel", ["cubic", "voronoi"])
@pytest.mark.parametrize("size", [1, 2, 3])
def test_colden_velocity_temp_mpi(base, size, kernel):
    """Finding the column density, velocity and temperature together should be the same as separately, for any number of ranks."""
    single = make_spectra(base, kernel=kernel)
    expected = (single.get_col_density("H", 1), single.get_velocity("H", 1), single.get_temp("H", 1))
    for results in run_ranks(lambda mpi: make_spectra(base, MPI=mpi, kernel=kernel).get_colden_velocity_temp("H", 1), size):
        for (res, exp) in zip(results, expected):
            assert np.max(np.abs(exp)) > 0
            np.testing.assert_allclose(res, exp, rtol=1e-4, atol=1e-5*np.max(np.abs(exp)))

def test_sum_over_ranks_chunks():
    """MPI counts are 32-bit integers, so large arrays should be summed in chunks, which cover the array exactly once."""
    #Memory for zeros is only used once it is written to, so this 2 GB array needs very little.
    data = np.zeros((2, 2**27 + 5))
    chunks = []
    class ChunkComm(FakeComm):
        """Record which part of the array is summed, and change only the ends of it."""
        def Allreduce(self, _, array, op):
            start = (array.ctypes.data - data.ctypes.data)//data.itemsize
            chunks.append((start, start + array.size))
            array[0] += 1
            array[-1] += 2
    spec = fake_spectra_object([0, 10], 0)
    spec.MPI = spec.comm = ChunkComm(None, 0, 1)
    result = spec._sum_over_ranks(data)
    assert result.shape == data.shape
    assert len(chunks) > 1
    #Each chunk starts where the last one ended
    assert [0] + [end for (_, end) in chunks] == [start for (start, _) in chunks] + [data.size]
    for (start, end) in chunks:
        assert end - start <= 2**27
        #The sums should end up in the result
        assert result.flat[start] == 1 and result.flat[end-1] == 2

@pytest.mark.parametrize("kernel", ["cubic", "voronoi"])
@pytest.mark.parametrize("size", [1, 2, 3])
def test_tau_lines_mpi(base, size, kernel):
    """Finding several lines together should be the same as separately, for any number of ranks."""
    lines = (1215, 1025, 972)
    single = make_spectra(base, kernel=kernel)
    expected = [single.get_tau("H", 1, line) for line in lines]
    for results in run_ranks(lambda mpi: make_spectra(base, MPI=mpi, kernel=kernel).get_tau("H", 1, lines), size):
        assert len(results) == len(lines)
        for (res, exp) in zip(results, expected):
            assert np.max(np.abs(exp)) > 0
            np.testing.assert_allclose(res, exp, rtol=1e-4, atol=1e-5*np.max(np.abs(exp)))

#There are two files, so the larger sizes have ranks with nothing to read.
@pytest.mark.parametrize("size", [1, 2, 3, 5])
def test_voronoi_mpi(tmp_path, size):
    """The voronoi kernel should give the same spectra for any number of ranks, as without MPI.
    Most cells have smoothing lengths much smaller than their Voronoi cells, so their cells own parts
    of sightlines they are not within a smoothing length of, often next to cells on another rank.
    The mesh does not depend on the smoothing lengths, so this should be the same as with the usual ones."""
    data = make_particles(cubic, 33)
    for name in ("usual", "tiny"):
        (tmp_path / name).mkdir()
    write_hdf5(tmp_path / "usual", data)
    tiny = np.full(len(data["Density"]), 1.)
    tiny[::40] = 3*BOX/NSIDE
    data["SmoothingLength"] = tiny
    write_hdf5(tmp_path / "tiny", data)
    expected = all_quantities(make_spectra(tmp_path / "usual", kernel="voronoi"))
    for results in run_ranks(lambda mpi: all_quantities(make_spectra(tmp_path / "tiny", MPI=mpi, kernel="voronoi")), size):
        for (res, exp) in zip(results, expected):
            assert np.max(np.abs(exp)) > 0
            np.testing.assert_allclose(res, exp, rtol=1e-4, atol=1e-5*np.max(np.abs(exp)))

@pytest.mark.parametrize("size", [2, 3])
def test_voronoi_mpi_empty_sightline(tmp_path, size):
    """A sightline with nothing within a smoothing length should be an error on every rank, not a hang."""
    data = make_particles(cubic, 33)
    data["SmoothingLength"] = np.full(len(data["Density"]), 1.)
    write_hdf5(tmp_path, data)
    def run(mpi):
        with pytest.raises(ValueError, match="sightlines have no gas cells"):
            make_spectra(tmp_path, MPI=mpi, kernel="voronoi").compute_spectra("H", 1, 1215, False)
    run_ranks(run, size)

@pytest.mark.parametrize("kernel", [0, 2])
def test_double_precision(kernel):
    """Everything should be in double precision, however the particles are split between ranks and segments.
    The first segment is empty, so has nothing to interpolate."""
    def get_results(spec):
        return [spec.compute_spectra("C", 4, 1548, True), spec.compute_spectra("C", 4, (1548, 1550), True),
                *spec.get_colden_velocity_temp("C", 4), spec.get_dens_weighted_density("C", 4),
                spec._get_mass_weight_quantity(spec._temp_single_file, "C", 4)]
    expected = get_results(fake_spectra_object([0, 10], kernel))
    bounds = [[0, 0, 4], [4, 4, 10]]
    def run(mpi):
        spec = fake_spectra_object([0, 10], kernel)
        spec.snapshot_set.splits = bounds[mpi.Get_rank()]
        (spec.MPI, spec.comm, spec.rank) = (mpi, mpi, mpi.Get_rank())
        return get_results(spec)
    serial = get_results(fake_spectra_object([0, 0, 4, 10], kernel))
    for results in [serial] + run_ranks(run, len(bounds)):
        for (res, exp) in zip(results, expected):
            assert np.max(np.abs(exp)) > 0
            assert res.dtype == np.float64 and exp.dtype == np.float64
            np.testing.assert_allclose(res, exp, rtol=1e-12, atol=1e-13*np.max(np.abs(exp)))

def test_voronoi_mpi_segments():
    """Each pixel of the fake snapshot is one cell, so with the voronoi kernel the weighted quantities
    should be exactly those of the cell, however the cells are split between ranks."""
    #The last rank has no particles
    bounds = [[0, 3], [3, 3, 7], [7, 10], [10, 10]]
    expected = all_quantities(fake_spectra_object([0, 10], 2), metals=True)
    def run(mpi):
        spec = fake_spectra_object([0, 10], 2)
        spec.snapshot_set.splits = bounds[mpi.Get_rank()]
        (spec.MPI, spec.comm, spec.rank) = (mpi, mpi, mpi.Get_rank())
        return all_quantities(spec, metals=True)
    for results in run_ranks(run, len(bounds)):
        for (res, exp) in zip(results, expected):
            np.testing.assert_allclose(res, exp, rtol=1e-5, atol=1e-6*np.max(np.abs(exp)))
