# -*- coding: utf-8 -*-
"""
    Tests for the spectrum module.

Methods in spectra.py:

def __init__(self,num, base,cofm, axis, res=1., cdir=None, savefile="spectra.hdf5", savedir=None, reload_file = False, spec_res = 8):

#IO.
#Not tested.
def save_file(self):
def _save_file(self, f):
def _load_all_multihash(self,array, array_name):
def _save_multihash(self,save_array, grp):
def _really_load_array(self, key, array, array_name):
def load_savefile(self,savefile=None):

#Spectrum and array generation: these mostly either load from the snapshot or are done in C.
#Not tested here.
def _interpolate_single_file(self,fn, elem, ion, ll, get_tau):
def _read_particle_data(self,fn, elem, ion, get_tau):
def _do_interpolation_work(self,pos, vel, elem_den, temp, hh, amumass, line, get_tau):
def _colden_vel_temp_single_file(self,fn, elem, ion):
def _temp_single_file(self,fn, elem, ion):
def compute_spectra(self,elem, ion, ll, get_tau):
def get_mass_frac(self,elem, data, ind):
def replace_not_DLA(self, thresh=10**20.3):
def get_cofm(self, num = None):
def filter_DLA(self, col_den, thresh=10**20.3):
#This is unused and may not work.
def get_particle_number(self, elem, ion, res=8):

#Accessor methods.
#Not tested. Simple.
def get_tau(self, elem, ion,line, number = -1, force_recompute=False, noise=True):
def get_velocity(self, elem, ion):
def get_temp(self, elem, ion):
def get_col_density(self, elem, ion, force_recompute=False):
def get_metallicity(self):
def get_ion_metallicity(self, species,ion):
#Does non-trivial unit manipulation, should be tested eventually.
def get_density(self, elem, ion, force_recompute=False):
def equivalent_width(self, elem, ion, line):

#Connected to halo finding routines
#Not yet tested
def get_spectra_proj_pos(self, cofm=None):
def min_halo_mass(self, minpart = 400):
def load_halo(self):
def assign_to_halo(self, zpos, halo_radii, halo_cofm):
def find_nearest_halo(self):
def find_nearby_halos(self):
def get_contiguous_regions(self, elem="H", ion = 1, thresh = 2e20, relthresh = 1e-3):
def combine_regions(condition, mindist=0):
def contiguous_regions(condition):
def mass_hist(self, dm=0.1):
def virial_vel(self, halos=None, subhalo=False):

#Does nothing: just there to be overridden
def get_filt(self, elem, ion, thresh = 1):

#Transform the spectra for analysis.
#To test.
def add_noise(self, snr, tau, seed):

#Statistics.
#To test.
def _rho_abs(self, thresh=10**20.3, upthresh=10**40, elem = "H", ion = 1):
def rho_DLA(self, thresh=10**20.3):
def omega_abs(self, thresh=10**20.3, upthresh=10**40, elem = "H", ion = 1):
def omega_abs_cddf(self, thresh=10**20.3, upthresh=10**40, elem = "H", ion = 1):
def line_density(self, thresh=10**20.3, upthresh=10**40, elem = "H", ion = 1):
def line_density_eq_w(self, thresh=0.4, elem = "H", ion = 1, line=1216):
def column_density_function(self,elem = "H", ion = 1, dlogN=0.2, minN=13, maxN=23.):
def eq_width_hist(self, elem, ion, line, dv=0.05, eq_cut = 0.02):

"""

import multiprocessing
import os
import signal
import subprocess
import sys
import threading
import h5py
import numpy as np
from scipy.special import wofz
import pytest
from concurrent.futures import ThreadPoolExecutor

from fake_spectra import emission
from fake_spectra import line_data
from fake_spectra import spectra
from fake_spectra import unitsystem
from fake_spectra import spec_utils
from fake_spectra import voigtfit
from fake_spectra import near_lines as near_lines_mod
from fake_spectra.near_lines import near_lines

#def setup():
    #"""Load the fake data section and module to be used by these tests"""

def testRhoCrit():
    """Critical density at z=0"""
    units = unitsystem.UnitSystem()
    assert units.rho_crit(0.7) == 9.204285430050004e-30
    assert units.rho_crit(1.0) == 1.8784255979693885e-29

def testAbsDist():
    """Check absorption distance computation"""
    units = unitsystem.UnitSystem()
    assert units.absorption_distance(25000, 3) == 0.13342564014194377
    assert units.absorption_distance(25000, 2) == 0.07505192257984337
    assert units.absorption_distance(25000, 3) / units.absorption_distance(12500, 3) == 2.

def testRolledSpectra():
    """Check that we can correctly rotate a spectrum so the maximum is in the middle"""
    tau = np.zeros((2,50))
    tau[0,0] = 1
    tau[1,0] = 1
    tau[1,-1] = 2
    (roll, tau_new) = spec_utils.get_rolled_spectra(tau)
    assert np.all(roll == np.array([25,-24]))
    assert tau_new[0,25] == 1
    assert tau_new[1,25] == 2
    assert tau_new[1,26] == 1
    assert np.sum(np.abs(tau_new)) == 4

def testrescorr():
    """Check that convolving a spectrum with a Gaussian works"""
    tau = np.zeros((2,50))
    tau[0,25] = 2
    tau[1,23] = 3
    tau2 = spec_utils.res_corr(tau, 2, 8)
    #Check flux conserved
    assert np.abs(np.sum(tau2[0,:])/ np.sum(tau[0,:]) -1) < 1e-6
    assert np.abs(np.sum(tau2[1,:])/ np.sum(tau[1,:]) -1) < 1e-6
    #Check expanded by expected amount
    for i in (0,1):
        assert np.size(np.where(tau2[i,:]> 0)) == 15

# def testNan():
#     """Test nan"""
#     spec = ss.Spectra(3,'/home/spb/data/Cosmo/Cosmo0_V6/L25n512/output', cofm=np.array([[ 10724.84151495,   4444.02494373,  10534.57817268]]), axis=np.array([1,]), savefile="testfile.hdf5", reload_file=True)
#     tau = spec.get_tau("H", 1, 1215)
#     assert not np.any(np.isnan(tau))

def test_voigtfit():
    """Simple tests that the Voigt fitter is working, using 10 test CIV spectra."""
    import os.path

    fn = os.path.join(os.path.dirname(__file__), "example_civ_tau.npz")
    taus = np.load(fn)["arr_0"]
    for tau in taus:
        assert np.shape(tau) == (473,)
        prof = voigtfit.Profiles(tau,5.0103430332365999,elem="C",ion=4,line=1548)
        prof.do_fit()
        (ll, tfit) = prof.get_fitted_profile()
        #Check the fit is reasonable
        assert np.sum((tfit - tau)**2/(tau+0.5)**2)/np.size(tfit) < 0.05

def test_voigtfit_systems():
    """Check that merging components into systems does not change the components,
    and that b parameters are returned with the right column density."""
    fn = os.path.join(os.path.dirname(__file__), "example_civ_tau.npz")
    dvbin = 5.0103430332365999
    unsorted = 0
    for tau in np.load(fn)["arr_0"]:
        prof = voigtfit.Profiles(tau, dvbin, elem="C", ion=4, line=1548)
        prof.do_fit()
        before = [np.array(func()) for func in (prof.get_b_params, prof.get_positions, prof.get_column_densities)]
        for close in (0., 50.):
            (colden, _) = prof.get_systems(close)
            np.testing.assert_allclose(np.sum(colden), np.sum(before[2]))
            after = (prof.get_b_params(), prof.get_positions(), prof.get_column_densities())
            for (aa, bb) in zip(after, before):
                np.testing.assert_array_equal(aa, bb)
        #Each pair of column density and b should be one of the components
        (n_fit, b_fit) = voigtfit._SingleProfileHelper(dvbin, "C", 4, 1548)(tau)
        assert sorted(zip(n_fit, b_fit)) == sorted(zip(before[2], before[0]))
        unsorted += np.any(np.diff(before[1]) < 0)
    #Otherwise this checks nothing
    assert unsorted > 0

def test_voigtfit_empty():
    """Check that spectra with no absorption have no components, and do not affect the fits to the others."""
    fn = os.path.join(os.path.dirname(__file__), "example_civ_tau.npz")
    taus = np.load(fn)["arr_0"][:3]
    (dvbin, nbins) = (5.0103430332365999, np.shape(taus)[1])
    #No absorption at all, or too little to fit
    for tau in (np.zeros(nbins), np.full(nbins, 1e-6)):
        prof = voigtfit.Profiles(tau, dvbin, elem="C", ion=4, line=1548)
        prof.do_fit()
        np.testing.assert_array_equal(prof.get_fitted_profile()[1], np.zeros(nbins))
        for params in (prof.get_b_params(), prof.get_positions(), prof.get_column_densities(), *prof.get_systems(50.)):
            assert np.shape(params) == (0,)
    with pytest.raises(ValueError, match="nan"):
        voigtfit.Profiles(np.full(nbins, np.nan), dvbin, elem="C", ion=4, line=1548).do_fit()
    with_empty = np.array([np.zeros(nbins), taus[0], np.zeros(nbins), taus[1], taus[2], np.zeros(nbins)])
    for verbose in (True, False):
        expected = voigtfit.get_voigt_fit_params(taus, dvbin, elem="C", ion=4, line=1548)
        result = voigtfit.get_voigt_fit_params(with_empty, dvbin, elem="C", ion=4, line=1548, verbose=verbose)
        assert np.size(expected[0]) > 0
        np.testing.assert_array_equal(result[0], expected[0])
        np.testing.assert_array_equal(result[1], expected[1])
    #Nothing in any of them
    (colden, bpar) = voigtfit.get_voigt_fit_params(np.zeros((4, nbins)), dvbin, elem="C", ion=4, line=1548)
    assert np.size(colden) == 0 and np.size(bpar) == 0

@pytest.mark.parametrize("guard", [True, False])
@pytest.mark.parametrize("method", ["spawn", "forkserver"])
def test_voigtfit_script(tmp_path, guard, method):
    """Check that fits work from a script with an if __name__ == "__main__" guard,
    and that one without it gets a helpful error instead of running forever."""
    if method not in multiprocessing.get_all_start_methods():
        pytest.skip("No " + method + " on this platform")
    script = tmp_path / "script.py"
    #Set the method used to start processes, as the default depends on the platform and python version.
    script.write_text("""import sys
sys.path.insert(0, %r)
import multiprocessing
import numpy as np
from fake_spectra import voigtfit
from fake_spectra._spectra_priv import _Particle_Interpolate
if %s:
    #Use OpenMP first, as when making spectra.
    (pos, ones) = (np.random.random((1000, 3)), np.ones(1000))
    _Particle_Interpolate(0, 10, 0, 1., 1., 1., 1e-5, 0.4, 1., 1e-7, pos, pos, ones, ones, 0.1*ones, np.ones(100, dtype=np.int32), np.random.random((100, 3)))
    multiprocessing.set_start_method("%s", force=True)
    taus = np.load(%r)["arr_0"][:2]
    print("found", np.size(voigtfit.get_voigt_systems(taus, 5.01, elem="C", ion=4, line=1548)))
""" % (os.path.dirname(os.path.dirname(os.path.abspath(voigtfit.__file__))), "__name__ == '__main__'" if guard else "True", method,
       os.path.abspath(os.path.join(os.path.dirname(__file__), "example_civ_tau.npz"))))
    #In a new session so that if it hangs we can stop the worker processes too.
    with subprocess.Popen([sys.executable, str(script)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True) as proc:
        try:
            (out, err) = proc.communicate(timeout=60)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            raise
    if guard:
        assert proc.returncode == 0, err
        assert out.count("found") == 1
    else:
        assert proc.returncode != 0
        assert "should be inside an if __name__" in err

def test_hcd_isolated():
    """Check that a single isolated HCD is fitted out and its core masked."""
    nbins = 2048
    dvbin = 5.
    prof = voigtfit.HCDProfiles(nbins, dvbin)
    amplitude = 5e6
    tau = np.roll(prof.profile(prof.btherm, amplitude), 300)
    (newtau, mask) = prof.do_hcd_fit(tau)
    #The wings should be subtracted to nothing: the residual is 5e-3
    assert np.max(newtau) < 1.
    #The core, where the profile is saturated, should be masked
    assert np.all(mask == (tau > 1))
    #The peak of the profile is masked, the edges of the spectrum are not
    assert mask[(nbins//2 + 300) % nbins]
    assert not mask.all()

def test_hcd_amplitude():
    """Check that the fitted amplitude of an isolated HCD is recovered."""
    prof = voigtfit.HCDProfiles(2048, 5.)
    for amplitude in (1e6, 5e6, 1e7, 1e8):
        tau = prof.profile(prof.btherm, amplitude)
        (_, fitted) = prof.iterate_new_spectrum(tau)
        assert np.abs(fitted / amplitude - 1) < 0.01

def _forest(nbins, seed=7):
    """A smooth, noiseless forest-like optical depth field with mean tau ~0.4."""
    rng = np.random.default_rng(seed)
    kk = np.fft.rfftfreq(nbins)
    gauss = np.fft.irfft(np.fft.rfft(rng.normal(size=nbins))*np.exp(-0.5*(kk/0.01)**2), nbins)
    return np.exp(gauss/np.std(gauss) - 1.)

def test_hcd_forest():
    """Check that absorption blended with the HCD does not bias the fitted amplitude.
    The integral of the forest over a spectrum is negligible next to that of an HCD.
    A least squares fit is instead biased high here by a factor of a few: extra
    absorption is one-sided, so the only way a fit can account for it is to deepen
    the profile."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    amplitude = 8e6
    hcd = prof.profile(prof.btherm, amplitude)
    #A uniform absorbing floor, and a smoothly varying forest
    for extra in (0.1, 0.3, 1.0, _forest(nbins)):
        (fitted, amp) = prof.iterate_new_spectrum(hcd + extra)
        assert np.abs(amp / amplitude - 1) < 0.01
    #End to end: the forest outside the mask must survive the subtraction intact
    forest = _forest(nbins)
    (newtau, mask) = prof.do_hcd_fit(hcd + forest)
    #The mask should cover the core and not much more
    assert (hcd > 1).sum() <= mask.sum() < 1.1 * (hcd > 1).sum()
    #Nothing outside the mask should be over-subtracted down to zero optical depth
    assert not np.any((newtau[~mask] == 0) & (forest[~mask] > 0.1))
    assert np.abs(np.mean(np.exp(-newtau[~mask])) / np.mean(np.exp(-forest[~mask])) - 1) < 0.01

def test_hcd_saturated():
    """Check an absorber saturated over the whole spectrum, so that the window
    cannot be placed inside it."""
    prof = voigtfit.HCDProfiles(64, 5.)
    amplitude = 1e8
    tau = prof.profile(prof.btherm, amplitude)
    #Even the least absorbed pixel in the spectrum is saturated
    assert np.min(tau) > 100
    (fitted, amp) = prof.iterate_new_spectrum(tau)
    assert np.abs(amp / amplitude - 1) < 0.05

def test_hcd_components():
    """Check that a system whose column density is spread over several components is
    recovered in full. The peak optical depth badly under-represents such a system,
    but the integrated optical depth is unchanged by velocity structure."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    total = 8e6
    for (ncomp, sep) in ((3, 40), (5, 30), (3, 100)):
        tau = np.sum([np.roll(prof.profile(prof.btherm, total/ncomp), (i - ncomp//2)*sep)
                      for i in range(ncomp)], axis=0)
        #The peak is only a fraction of the total column
        assert np.max(tau) < 0.4 * total
        (fitted, amp) = prof.iterate_new_spectrum(tau)
        assert np.abs(amp / total - 1) < 0.01

def test_hcd_pair():
    """Check that two absorbers blended inside the same window are resolved into
    separate profiles. A single symmetric profile lumps their column densities
    together at the position of the stronger one, and so over-predicts the far wing."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    mask = np.ones(nbins, dtype=bool)
    for (sep, second) in ((30, 3e6), (60, 3e6), (150, 8e5), (200, 3e6)):
        shapes = [prof.shape_at(nbins//2), prof.shape_at(nbins//2 + sep)]
        tau = 8e6*shapes[0] + second*shapes[1]
        (centres, amps) = prof.fit_profiles(tau, mask, [nbins//2, nbins//2 + sep], 0.5)
        assert np.abs(amps[0]/8e6 - 1) < 0.01
        assert np.abs(amps[1]/second - 1) < 0.01
        #The total column density is recovered whether or not the pair is resolved
        (fitted, amp) = prof.iterate_new_spectrum(tau)
        assert np.abs(amp/(8e6 + second) - 1) < 0.01

def test_hcd_neighbour():
    """Check that an absorber outside the window is left for a later iteration:
    its column density must not be counted as part of this one."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    amplitude = 8e6
    hcd = amplitude*prof.shape_at(nbins//2)
    for sep in (400, 800):
        tau = hcd + 3e6*prof.shape_at(nbins//2 + sep)
        (fitted, amp) = prof.iterate_new_spectrum(tau)
        assert np.abs(amp/amplitude - 1) < 0.01
        #and the fitted profile is a single one, centred on this absorber
        assert np.max(np.abs(fitted - amplitude*prof.shape_at(nbins//2))) < 0.01 * amplitude

def test_hcd_notsplit():
    """Check that a single absorber in the forest is not spuriously split in two."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    for amplitude in (1e6, 8e6, 5e7):
        tau = amplitude*prof.shape_at(nbins//2) + _forest(nbins)
        (fitted, amp) = prof.iterate_new_spectrum(tau)
        assert np.abs(amp/amplitude - 1) < 0.01
        assert np.max(np.abs(fitted - amp*prof.shape_at(nbins//2))) < 0.01 * amplitude

def test_hcd_recentre():
    """Check that a profile is centred on the bulk of the absorption rather than on the
    peak pixel. An absorber with internal velocity structure has its peak away from its
    centroid, and a profile centred on the peak over-predicts the wing on the far side."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    mask = np.ones(nbins, dtype=bool)
    #A lopsided absorber: a strong narrow peak with a weaker shoulder to one side.
    tau = 6e6*prof.shape_at(nbins//2) + 2e6*prof.shape_at(nbins//2 - 20) + 2e6*prof.shape_at(nbins//2 - 40)
    assert np.argmax(tau) == nbins//2
    (centres, amps) = prof.fit_profiles(tau, mask, [nbins//2], 0.5)
    #The centre moves blueward, towards the bulk of the column density
    assert centres[0] < nbins//2
    #and the profile must not over-predict the optical depth in either damping wing
    fitted = amps[0]*prof.shape_at(centres[0])
    dvel = np.abs(np.arange(nbins) - nbins//2)*5.
    wings = (dvel > 500) & (dvel < 3000)
    assert not np.any(fitted[wings] > tau[wings])
    #A symmetric absorber is not moved at all
    tau = 6e6*prof.shape_at(nbins//2) + 2e6*prof.shape_at(nbins//2 - 20) + 2e6*prof.shape_at(nbins//2 + 20)
    assert prof.fit_profiles(tau, mask, [nbins//2], 0.5)[0] == [nbins//2]

def test_hcd_blended():
    """Check that two blended HCDs are both found, and that a spectrum
    without an HCD is left alone."""
    nbins = 2048
    prof = voigtfit.HCDProfiles(nbins, 5.)
    rng = np.random.default_rng(23)
    noise = rng.exponential(0.3, nbins)
    tau = noise + np.roll(prof.profile(prof.btherm, 3e6), -600) + prof.profile(prof.btherm, 8e6)
    (newtau, mask) = prof.do_hcd_fit(tau)
    #Both cores are masked
    assert mask[nbins//2]
    assert mask[(nbins//2 - 600) % nbins]
    #Both damping wings are gone: what is left is the noise
    assert np.max(newtau) < 10 * np.max(noise)
    #A spectrum with no HCD in it should be untouched
    (newtau, mask) = prof.do_hcd_fit(noise)
    assert not np.any(mask)
    assert np.all(newtau == noise)

def _brute_force_near_lines(box, pos, hh, axis, cofm):
    """Reference sightline neighbour search: compare every particle to every
    sightline. Far too slow to use in anger, but hard to get wrong."""
    #The two coordinates perpendicular to each 1-indexed sightline axis
    perp = {1: (1, 2), 2: (0, 2), 3: (0, 1)}
    pos = pos.astype(np.float64)
    near = np.zeros(np.shape(pos)[0], dtype=bool)
    for (ax, line) in zip(axis, cofm):
        (aa, bb) = perp[int(ax)]
        dx = np.abs(pos[:, aa] - line[aa])
        dy = np.abs(pos[:, bb] - line[bb])
        #Periodic wrapping: take the shorter way round the box
        dx = np.minimum(dx, box - dx)
        dy = np.minimum(dy, box - dy)
        near |= (dx**2 + dy**2 <= hh.astype(np.float64)**2)
    return np.nonzero(near)[0].astype(np.int32)

def test_near_lines():
    """Check the sightline neighbour search against a brute force search."""
    rng = np.random.default_rng(11)
    for _ in range(20):
        box = float(rng.choice([10., 100., 25000.]))
        npart = int(rng.integers(1, 5000))
        nlos = int(rng.integers(1, 50))
        pos = (rng.random((npart, 3))*box).astype(np.float32)
        #Smoothing lengths spanning several decades, with the occasional
        #very large low-density particle.
        hh = (10**rng.uniform(-3, np.log10(0.3*box), npart)).astype(np.float32)
        hh[rng.integers(0, npart, 3)] = box*0.4
        axis = rng.choice([1, 2, 3], nlos).astype(np.int32)
        cofm = rng.random((nlos, 3))*box
        assert np.array_equal(near_lines(box, pos, hh, axis, cofm),
                              _brute_force_near_lines(box, pos, hh, axis, cofm))
    #All the sightlines along a single axis
    axis = np.ones(nlos, dtype=np.int32)
    assert np.array_equal(near_lines(box, pos, hh, axis, cofm),
                          _brute_force_near_lines(box, pos, hh, axis, cofm))
    #Splitting the mesh lookup into blocks, and giving the blocks to a thread
    #pool, changes neither the particles found nor their order.
    #An odd size, so that the last block is a short one.
    npart = 2*near_lines_mod._MESH_BLOCK + 1
    pos = (rng.random((npart, 3))*box).astype(np.float32)
    hh = (10**rng.uniform(-3, np.log10(0.3*box), npart)).astype(np.float32)
    serial = near_lines(box, pos, hh, axis, cofm)
    assert np.size(serial) > 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        assert np.array_equal(near_lines(box, pos, hh, axis, cofm, pool=pool), serial)
    #Nothing near a sightline: an empty index list, not a failure
    hh = np.zeros(npart, dtype=np.float32)
    assert np.size(near_lines(box, pos, hh, axis, cofm)) == 0

def testCpuCount(monkeypatch):
    """Check the CPU count falls back sensibly on platforms and python versions
    which do not have the more specific interfaces. Neither fallback can run on
    linux with a recent python, so fake their absence."""
    assert spec_utils.cpu_count() >= 1
    #No os.process_cpu_count: python < 3.13, so use the affinity mask.
    monkeypatch.delattr(os, "process_cpu_count", raising=False)
    assert spec_utils.cpu_count() == len(os.sched_getaffinity(0))
    #No os.sched_getaffinity either: not linux, so all we have is the CPU count.
    monkeypatch.delattr(os, "sched_getaffinity", raising=False)
    assert spec_utils.cpu_count() == os.cpu_count()
    #Both missing and the CPU count unknowable: still safe to divide work by.
    monkeypatch.setattr(os, "cpu_count", lambda: None)
    assert spec_utils.cpu_count() == 1

def savable_spectra(cls, tmp_path):
    """Make a bare object of type cls with just enough in it to save, and no spectra."""
    spec = cls.__new__(cls)
    spec.savefile = str(tmp_path / "spec.hdf5")
    (spec.rank, spec.sightlines, spec._saved_tau) = (0, None, {})
    #At z = 3, sqrt(a) = 1/2.
    (spec.red, spec.nbins, spec.hubble, spec.box) = (3., 10, 0.7, 10000.)
    (spec.OmegaM, spec.omegab, spec.OmegaLambda, spec.Hz) = (0.3, 0.05, 0.7, 300.)
    (spec.discarded, spec.npart, spec.units) = (0, np.zeros(6), unitsystem.UnitSystem())
    (spec.cofm, spec.axis) = (np.zeros((2, 3)), np.ones(2, dtype=np.int32))
    (spec.tau_obs, spec.tau, spec.colden, spec.velocity) = ({}, {}, {}, {})
    (spec.temp, spec.dens_weight_dens) = ({}, {})
    return spec

def test_savefile_version(tmp_path):
    """Check that the savefile stores a version, and that column densities and velocities (only)
    are corrected, exactly once, when loaded from older files."""
    colden = np.linspace(1e13, 1e20, 20).reshape(2, 10)
    velocity = np.linspace(-300, 300, 60).reshape(2, 10, 3)

    def load():
        return spectra.Spectra(0, str(tmp_path), None, None, res=None, savedir=str(tmp_path), savefile="spec.hdf5", quiet=True)

    def check(spec, colfac, velfac):
        np.testing.assert_allclose(spec.get_col_density("H", 1), colfac*colden, rtol=1e-12)
        #The total metal column density does not use an atomic mass
        np.testing.assert_allclose(spec.get_col_density("Z", -1), colden, rtol=1e-12)
        np.testing.assert_allclose(spec.get_tau("H", 1, 1215), colden/1e20, rtol=1e-12)
        np.testing.assert_allclose(spec.get_velocity("H", 1), velfac*velocity, rtol=1e-12)

    spec = savable_spectra(spectra.Spectra, tmp_path)
    spec.colden = {("H", 1): colden, ("Z", -1): colden}
    spec.tau = {("H", 1, 1215): colden/1e20}
    spec.velocity = {("H", 1): velocity}
    #Version 0 has no version in the header
    for (version, colfac, velfac) in ((1, 1, 1), (0, 1.007276, 2)):
        spec.save_file()
        with h5py.File(spec.savefile, 'a') as ff:
            assert ff["Header"].attrs["version"] == 1
            #Make it look like an old file
            if version == 0:
                del ff["Header"].attrs["version"]
        check(load(), colfac, velfac)
        #Saving an old file corrects it and updates the version, so it is not corrected again.
        old = load()
        old.save_file()
        check(old, colfac, velfac)
        with h5py.File(spec.savefile, 'r') as ff:
            assert ff["Header"].attrs["version"] == 1
        check(load(), colfac, velfac)

@pytest.mark.parametrize("cls", [spectra.Spectra, emission.EmissionSpectra])
def test_resave_keeps_data(tmp_path, cls):
    """Check that loading a savefile and saving it again keeps every array, even if it was not used."""
    spec = savable_spectra(cls, tmp_path)
    spec.stellar = {}
    names = ("tau_obs", "tau", "colden", "velocity", "temp", "dens_weight_dens")
    for (ii, name) in enumerate(names):
        key = ("H", 1, 1215) if name == "tau" else ("H", 1)
        shape = (2, 10, 3) if name == "velocity" else (2, 10)
        setattr(spec, name, {key: np.full(shape, ii + 1.)})
    spec.save_file()
    def contents():
        """Get every dataset in the file"""
        data = {}
        with h5py.File(spec.savefile, 'r') as ff:
            ff.visititems(lambda name, obj: data.update({name: obj[()]}) if isinstance(obj, h5py.Dataset) else None)
        return data
    before = contents()
    again = cls.__new__(cls)
    again.stellar = {}
    spectra.Spectra.__init__(again, 0, str(tmp_path), None, None, res=None, savedir=str(tmp_path), savefile="spec.hdf5", quiet=True)
    again.save_file()
    after = contents()
    assert before.keys() == after.keys()
    for (name, value) in before.items():
        np.testing.assert_array_equal(value, after[name], err_msg=name)

@pytest.mark.parametrize("sightlines", [slice(1, 3), np.array([0, 3])])
def test_save_subset(tmp_path, sightlines):
    """Check that saving a subset of the sightlines cannot replace the full file, but can make a new one."""
    spec = savable_spectra(spectra.Spectra, tmp_path)
    spec.cofm = np.arange(12.).reshape(4, 3)
    spec.axis = np.array([1, 2, 3, 1])
    tau = np.arange(40.).reshape(4, 10)
    spec.tau = {("H", 1, 1215): tau}
    spec.colden = {("H", 1): 2*tau}
    spec.save_file()
    def load(savefile, **kwargs):
        return spectra.Spectra(0, str(tmp_path), None, None, res=None, savedir=str(tmp_path), savefile=savefile, quiet=True, **kwargs)
    subset = load("spec.hdf5", sightlines=sightlines)
    with open(spec.savefile, 'rb') as ff:
        before = ff.read()
    with pytest.raises(ValueError, match="sightlines"):
        subset.save_file()
    #Nothing was changed
    with open(spec.savefile, 'rb') as ff:
        assert ff.read() == before
    #tau is loaded before changing the name, and colden is not.
    np.testing.assert_array_equal(subset.get_tau("H", 1, 1215), tau[sightlines])
    subset.savefile = str(tmp_path / "subset.hdf5")
    #The second time it replaces its own file, which is allowed.
    for _ in range(2):
        subset.save_file()
        again = load("subset.hdf5")
        assert again.NumLos == 2
        np.testing.assert_array_equal(again.cofm, spec.cofm[sightlines])
        np.testing.assert_array_equal(again.get_tau("H", 1, 1215), tau[sightlines])
        np.testing.assert_array_equal(again.get_col_density("H", 1), 2*tau[sightlines])
    full = load("spec.hdf5")
    np.testing.assert_array_equal(full.get_tau("H", 1, 1215), tau)
    #With all the sightlines we can still save to the same file
    full.save_file()

@pytest.mark.parametrize("sightlines", [None, slice(0, 3)])
@pytest.mark.parametrize("kwargs", [{"tau_thresh": 1e6}, {"mean_flux_desired": 0.6}, {"tau_thresh": 1e6, "mean_flux_desired": 0.6}])
def test_take_tau(tmp_path, kwargs, sightlines):
    """Check that filtering optical depths uses the stored array if it can be read again from the file,
    but never changes an array which is not saved."""
    (nbins, dvbin, key) = (1000, 5., ("H", 1, 1215))
    vel = np.arange(nbins)*dvbin
    tau = np.array([0.3*(1 + np.sin(2*np.pi*vel/(200.+10*ii))) for ii in range(4)])
    hcd = voigtfit.HCDProfiles(nbins, dvbin)
    tau[1] += np.roll(1e7*hcd.voigt_shape/np.max(hcd.voigt_shape), 70)
    tau = tau.astype(np.float32)
    spec = savable_spectra(spectra.Spectra, tmp_path)
    (spec.cofm, spec.axis, spec.nbins, spec.box) = (np.zeros((4, 3)), np.ones(4, dtype=np.int32), nbins, 1e4)
    spec.tau = {key: np.array(tau)}
    spec.save_file()
    def load():
        return spectra.Spectra(0, str(tmp_path), None, None, res=None, savedir=str(tmp_path), savefile="spec.hdf5", quiet=True, sightlines=sightlines)
    tau = tau[slice(None) if sightlines is None else sightlines]
    again = load()
    again.dvbin = dvbin
    address = again.get_tau(*key).ctypes.data
    result = again._filter_tau_rescale(*key, **kwargs)
    expected = np.array(result)
    assert not np.allclose(expected, tau)
    #The array was moved, not copied, and is read again when needed.
    assert result.ctypes.data == address
    assert np.size(again.tau[key]) == 1
    np.testing.assert_array_equal(again.get_tau(*key), tau)
    #Not the same as in the file
    again.tau[key] = np.array(tau)
    np.testing.assert_array_equal(again._filter_tau_rescale(*key, **kwargs), expected)
    np.testing.assert_array_equal(again.tau[key], tau)
    #The file has gone
    again = load()
    again.dvbin = dvbin
    again.get_tau(*key)
    os.remove(again.savefile)
    np.testing.assert_array_equal(again._filter_tau_rescale(*key, **kwargs), expected)
    np.testing.assert_array_equal(again.get_tau(*key), tau)
    #After saving it can be moved again
    if sightlines is None:
        again.save_file()
        again._filter_tau_rescale(*key, **kwargs)
        assert np.size(again.tau[key]) == 1
        np.testing.assert_array_equal(again.get_tau(*key), tau)

class FakeSnap:
    """Snapshot of cells equally spaced along a sightline, every other one with no carbon.
    splits is a list of the first cell in each segment, plus the total number."""
    def __init__(self, splits):
        npart = splits[-1]
        self.splits = splits
        metals = np.zeros((npart, 9))
        metals[::2, 2] = 0.1
        metals[:, 0] = 0.76
        pos = np.full((npart, 3), 50.)
        pos[:, 0] = 100./npart*(np.arange(npart)+0.5)
        self.data = {"GFM_Metals": metals, "Position": pos, "Velocity": 10.*pos,
                     "Temperature": 1e4*(1.+np.arange(npart)), "Density": 1.+np.arange(npart)}
    def get_data(self, _, name, segment):
        """Get a data array for one segment"""
        return np.array(self.data[name][self.splits[segment]:self.splits[segment+1]])
    def get_peculiar_velocity(self, part_type, segment):
        """Velocity"""
        return self.get_data(part_type, "Velocity", segment)
    def get_smooth_length(self, _, segment):
        """Large enough that every cell is near the sightline"""
        return np.full(self.splits[segment+1] - self.splits[segment], 20.)
    def get_n_segments(self, part_type):
        """Number of segments"""
        _ = part_type
        return len(self.splits)-1
    #Functions from GasProperties
    def get_code_rhoH(self, part_type, segment):
        """Density"""
        return self.get_data(part_type, "Density", segment)
    def get_interp_rhoH(self, part_type, segment, smooth):
        """Density each cell contributes to the interpolation: not used by the voronoi kernel"""
        return 10*self.get_data(part_type, "Density", segment)/smooth**3
    def get_temp(self, part_type, segment):
        """Temperature"""
        return self.get_data(part_type, "Temperature", segment)
    def get_reproc_HI(self, part_type, segment):
        """All neutral"""
        return np.ones_like(self.get_data(part_type, "Density", segment))

class FakeCloudy:
    """Ionisation table where everything is in this ion"""
    def get_temp_bounds(self):
        """Temperature limits"""
        return (1e3, 1e8)
    def get_dens_bounds(self):
        """Density limits"""
        return (1e-8, 1e2)
    def ion(self, _elem, _ion, den, _temp):
        """Ion fraction"""
        return np.ones_like(den)

def fake_spectra_object(splits, kernel):
    """Make a Spectra object which reads from the fake snapshot,
    with one sightline passing through the center of every cell and one pixel per cell."""
    spec = spectra.Spectra.__new__(spectra.Spectra)
    spec.snapshot_set = FakeSnap(splits)
    (spec.gasprop, spec.cloudy_table) = (spec.snapshot_set, FakeCloudy())
    (spec.lines, spec.species) = (line_data.LineData(), ['H', 'He', 'C', 'N', 'O', 'Ne', 'Mg', 'Si', 'Fe'])
    #The snapshot returns physical units, so the results should not depend on atime.
    (spec.rscale, spec.velfac, spec.atime, spec.box, spec.nbins) = (1., 1., 0.25, 100., splits[-1])
    spec.dvbin = spec.box/spec.nbins
    (spec.kernel_int, spec.tautail, spec.turn_off_selfshield) = (kernel, 1e-8, False)
    (spec.cofm, spec.axis) = (np.array([[50., 50., 50.]]), np.array([1], dtype=np.int32))
    (spec.MPI, spec.rank, spec.units, spec.pool) = (None, 0, unitsystem.UnitSystem(), None)
    (spec.colden, spec.velocity, spec.temp, spec.dens_weight_dens) = ({}, {}, {}, {})
    return spec

def test_metal_free_cells():
    """Check that cells containing none of an element still take up space in the voronoi mesh,
    so that their neighbours do not expand to replace them."""
    #The second segment, with no particles, adds nothing.
    spec = fake_spectra_object([0, 10, 10], 2)
    colden = spec.compute_spectra("C", 4, 1548, False)
    expected = 0.1*(1.+np.arange(10))*spec.dvbin/spec.lines.get_mass("C")
    expected[1::2] = 0
    np.testing.assert_allclose(colden[0], expected, rtol=1e-6, atol=1e-10)

def test_voronoi_segments():
    """Check that the voronoi mesh is built from all segments of the snapshot at once. Each pixel
    is one cell, so the weighted quantities should be exactly those of the cell."""
    for splits in ([0, 10], [0, 3, 3, 7, 10]):
        spec = fake_spectra_object(splits, 2)
        data = spec.snapshot_set.data
        species_den = 0.76*data["Density"]/spec.lines.get_mass("H")
        np.testing.assert_allclose(spec.get_density("H", 1)[0], species_den, rtol=1e-6)
        np.testing.assert_allclose(spec.get_temp("H", 1)[0], data["Temperature"], rtol=1e-6)
        np.testing.assert_allclose(spec.get_velocity("H", 1)[0], data["Velocity"], rtol=1e-6)
        np.testing.assert_allclose(spec.get_dens_weighted_density("H", 1)[0], species_den, rtol=1e-6)
        #Carbon is only in every other cell
        np.testing.assert_allclose(spec.get_temp("C", 4)[0, ::2], data["Temperature"][::2], rtol=1e-6)
        np.testing.assert_allclose(spec.get_temp("C", 4)[0, 1::2], 0, atol=1e-3)
    #Other kernels add the segments together, so also should not depend on them.
    (one, many) = [fake_spectra_object(splits, 0) for splits in ([0, 10], [0, 3, 3, 7, 10])]
    for func in ("get_density", "get_temp", "get_velocity", "get_dens_weighted_density"):
        np.testing.assert_allclose(getattr(one, func)("H", 1), getattr(many, func)("H", 1), rtol=1e-5)

@pytest.mark.parametrize("kernel", [0, 1, 2, 3])
@pytest.mark.parametrize("species", [("H", 1), ("H", -1), ("C", 4)])
def test_colden_velocity_temp(kernel, species):
    """Check that finding the column density, velocity and temperature together
    is the same as finding them separately, and that all three are stored."""
    for splits in ([0, 10], [0, 3, 3, 7, 10]):
        separate = fake_spectra_object(splits, kernel)
        expected = (separate.get_col_density(*species), separate.get_velocity(*species), separate.get_temp(*species))
        spec = fake_spectra_object(splits, kernel)
        result = spec.get_colden_velocity_temp(*species)
        assert len(result) == 3
        for (res, exp) in zip(result, expected):
            assert np.max(np.abs(exp)) > 0
            assert (res.shape, res.dtype) == (exp.shape, exp.dtype)
            np.testing.assert_allclose(res, exp, rtol=1e-5)
        #They should be stored, so that there is no need to read the snapshot again.
        spec.snapshot_set = None
        again = (spec.get_col_density(*species), spec.get_velocity(*species), spec.get_temp(*species))
        for (res, sep, both) in zip(result, again, spec.get_colden_velocity_temp(*species)):
            assert res is sep and res is both

@pytest.mark.parametrize("func", ["get_colden_velocity_temp", "get_velocity"])
@pytest.mark.parametrize("kernel", [0, 2])
def test_colden_velocity_temp_one_read(kernel, func):
    """Check that finding all three quantities, or just the velocity, reads the velocity of each segment, and interpolates it, only once."""
    splits = [0, 3, 7, 10]
    spec = fake_spectra_object(splits, kernel)
    (reads, interps) = ([], [])
    (read, interp) = (spec.snapshot_set.get_peculiar_velocity, spec._do_interpolation_work)
    def count_read(part_type, segment):
        reads.append(segment)
        return read(part_type, segment)
    def count_interp(*args, **kwargs):
        interps.append(1)
        return interp(*args, **kwargs)
    spec.snapshot_set.get_peculiar_velocity = count_read
    spec._do_interpolation_work = count_interp
    getattr(spec, func)("H", 1)
    #The column density is stored, so this should not interpolate again.
    spec.get_col_density("H", 1)
    assert reads == [0, 1, 2]
    #The voronoi kernel uses every segment at once
    assert len(interps) == (1 if kernel == 2 else 3)

@pytest.mark.parametrize("stored", ["get_col_density", "get_velocity", "get_temp"])
def test_colden_velocity_temp_stored(stored):
    """Check that quantities which were already computed are kept."""
    spec = fake_spectra_object([0, 3, 10], 0)
    before = getattr(spec, stored)("H", 1)
    result = spec.get_colden_velocity_temp("H", 1)
    assert any(before is res for res in result)
    expected = fake_spectra_object([0, 3, 10], 0).get_colden_velocity_temp("H", 1)
    for (res, exp) in zip(result, expected):
        np.testing.assert_allclose(res, exp, rtol=1e-5)

#At the lowest temperature the lines are narrower than the pixels.
@pytest.mark.parametrize("temp", [1e4, 1.5e3, 1.])
@pytest.mark.parametrize("kernel", [0, 1, 2, 3])
@pytest.mark.parametrize("species,lines", [(("H", 1), (1025, 1215, 972)), (("H", -1), (1215, 1025)), (("C", 4), (1548, 1550))])
def test_tau_lines(species, lines, kernel, temp):
    """Check that finding several lines together is the same as finding them separately."""
    for splits in ([0, 10], [0, 3, 3, 7, 10]):
        def make():
            spec = fake_spectra_object(splits, kernel)
            spec.tau = {}
            spec.nbins = 200
            spec.dvbin = spec.box/spec.nbins
            spec.snapshot_set.data["Temperature"][:] = temp
            #Strong enough to have damping wings
            spec.snapshot_set.data["Density"] *= 1e15
            return spec
        separate = make()
        expected = [separate.get_tau(*species, line) for line in lines]
        spec = make()
        result = spec.get_tau(*species, lines)
        assert isinstance(result, tuple) and len(result) == len(lines)
        for (line, res, exp) in zip(lines, result, expected):
            assert np.max(exp) > 0
            assert (res.shape, res.dtype) == (exp.shape, exp.dtype)
            np.testing.assert_allclose(res, exp, rtol=1e-10)
            np.testing.assert_array_equal(spec.get_tau(*species, line), res)

def test_tau_lines_stored():
    """Check that only lines we do not have are computed, and all of them only once."""
    spec = fake_spectra_object([0, 3, 7, 10], 0)
    spec.tau = {}
    interps = []
    interp = spec._do_interpolation_work
    def count_interp(*args, **kwargs):
        interps.append(args[6])
        return interp(*args, **kwargs)
    spec._do_interpolation_work = count_interp
    lya = spec.get_tau("H", 1, 1215)
    interps.clear()
    #Once for each segment. Any sequence will do, and lines may be repeated.
    result = spec.get_tau("H", 1, [1025, 1215, 972, 1025])
    assert [len(line) for line in interps] == [2, 2, 2]
    assert result[1] is lya
    np.testing.assert_array_equal(result[0], result[3])
    interps.clear()
    #Everything is stored
    for (res, exp) in zip(spec.get_tau("H", 1, np.array([1215, 972]), number=0), (result[1], result[2])):
        np.testing.assert_array_equal(res, exp[0])
    #A sequence of one line is still a tuple
    assert len(spec.get_tau("H", 1, (1215,))) == 1
    assert spec.get_tau("H", 1, ()) == ()
    assert len(interps) == 0
    again = spec.get_tau("H", 1, (1215, 1025), force_recompute=True)
    assert len(interps) == 3
    assert again[0] is not lya
    np.testing.assert_allclose(again[0], lya)
    #Not a line of this species
    for ion in (1, -1):
        with pytest.raises(KeyError):
            spec.get_tau("H", ion, (1215, 1548))

#CIV has two lines, and FeII more than are computed together.
@pytest.mark.parametrize("species", [("C", 4), ("Fe", 2)])
@pytest.mark.parametrize("kernel", [0, 2])
def test_observer_tau(species, kernel):
    """Check that the observer tau is the strongest line which is not saturated, comparing to each line computed alone."""
    spec = fake_spectra_object([0, 3, 10], kernel)
    #A sightline through the cells, and for the tophat kernel another near their edge
    spec.cofm = np.array([[50., 50., 50.], [50., 50., 50. if kernel == 2 else 69.]])
    spec.axis = np.array([1, 1], dtype=np.int32)
    (spec.NumLos, spec.spec_res, spec.tau_obs) = (2, 0, {})
    metals = spec.snapshot_set.data["GFM_Metals"]
    metals[:, spec.species.index("Fe")] = 0.1
    interps = []
    interp = spec._do_interpolation_work
    def count_interp(*args, **kwargs):
        interps.append(args[6])
        return interp(*args, **kwargs)
    spec._do_interpolation_work = count_interp
    lines = tuple(spec.lines[species])
    #Scale so that the strongest line has a maximum optical depth of 10
    strongest = max(np.max(spec.compute_spectra(*species, ll, True)) for ll in lines)
    spec.snapshot_set.data["Density"] *= 10/strongest
    taus = np.array([spec.compute_spectra(*species, ll, True) for ll in lines])
    interps.clear()
    result = spec.get_observer_tau(*species)
    #Every line once for each segment, sharing the interpolation
    nseg = 1 if kernel == 2 else 2
    assert sum(len(line) for line in interps) == nseg*len(lines)
    assert len(interps) == nseg*np.ceil(len(lines)/8)
    for ii in range(2):
        maxtau = np.max(taus[:, ii], axis=-1)
        good = np.where((maxtau > 0.1)*(maxtau < 3))[0]
        if len(good) > 0:
            best = good[np.argmax(maxtau[good])]
        else:
            visible = np.where(maxtau > 0.1)[0]
            best = visible[np.argmin(maxtau[visible])]
        np.testing.assert_allclose(result[ii], taus[best, ii], rtol=1e-5)
    np.testing.assert_array_equal(spec.get_observer_tau(*species, number=1), result[1])

def test_voronoi_tau_box_edge():
    """Check that a cell which starts exactly at the edge of the box absorbs like any other.
    With uniform gas on a regular grid every pixel should have the same optical depth, wherever the grid starts."""
    taus = []
    for shift in (0, 3.):
        spec = fake_spectra_object([0, 10], 2)
        data = spec.snapshot_set.data
        data["Position"][:, 0] = (data["Position"][:, 0] + shift) % spec.box
        data["Velocity"][:] = 0
        #Large enough that tautail is negligible
        data["Density"][:] = 1e11
        data["Temperature"][:] = 1e4
        taus.append(spec.compute_spectra("H", 1, 1215, True)[0])
    assert np.min(taus[0]) > 0
    np.testing.assert_allclose(taus[0], np.mean(taus[0]), rtol=1e-3)
    np.testing.assert_allclose(taus[1], np.mean(taus[0]), rtol=1e-3)

@pytest.mark.parametrize("kernel", [0, 1, 2, 3])
@pytest.mark.parametrize("nbins", [1000, 1001])
def test_hydrogen_wings(kernel, nbins):
    """Check the damping wings of a strong hydrogen absorber against the Voigt profile summed over periodic images."""
    spec = fake_spectra_object([0, 1], kernel)
    #Much wider than the thermal core
    spec.box = 1000.
    (spec.nbins, spec.dvbin) = (nbins, spec.box/nbins)
    data = spec.snapshot_set.data
    data["Velocity"][:] = 0
    data["Temperature"][:] = 1e4
    #One cell, which for the voronoi kernel is the whole box.
    #Make the others much narrower than the thermal broadening.
    if kernel != 2:
        spec.snapshot_set.get_smooth_length = lambda _, segment: np.full(1, 0.5)
    data["Density"][:] = 1e18
    for ll in (1215, 1025):
        line = spec.lines[("H", 1)][ll]
        tau = spec.compute_spectra("H", 1, ll, True)[0]
        #Same total absorption
        spec.turn_off_selfshield = True
        gauss = spec.compute_spectra("H", 1, ll, True)[0]
        spec.turn_off_selfshield = False
        np.testing.assert_allclose(np.sum(tau), np.sum(gauss), rtol=1e-10)
        if kernel == 2:
            continue
        btherm = np.sqrt(2*1.3806504e-16*1e4/(spec.lines.get_mass("H")*1.67262178e-24))/1e5
        aa = line.gamma_X*line.lambda_X*1e-13/(4*np.pi)/btherm
        #Average over points in each pixel
        nsub = 10
        vel = (np.arange(nbins*nsub)+0.5)*spec.dvbin/nsub - data["Position"][0, 0]
        nimage = 200
        images = np.arange(-nimage, nimage+1)*spec.box
        voigt = np.sum(wofz((vel[:, np.newaxis] - images)/btherm + 1j*aa).real, axis=1)
        #Images further away than this, where the profile is a/(sqrt(pi) u^2)
        voigt += 2*aa/np.sqrt(np.pi)*(btherm/spec.box)**2/(nimage+0.5)
        voigt = np.mean(voigt.reshape(nbins, nsub), axis=1)
        vel = np.mean(vel.reshape(nbins, nsub), axis=1)
        expected = voigt*np.sum(tau)/np.sum(voigt)
        assert np.min(expected) > 1e-3
        #Mostly the finite width of the kernel in the core
        np.testing.assert_allclose(tau, expected, rtol=1e-2)
        far = np.min(np.abs(vel[:, np.newaxis] - spec.box*np.array([0, 1])), axis=1) > 8*btherm
        assert np.any(far)
        #Without the wings there is nothing here
        assert np.max(gauss[far]) < 1e-3*np.min(expected)

def test_hydrogen_wings_segments():
    """Check the wings do not depend on how the snapshot is divided."""
    (one, many) = [fake_spectra_object(splits, 0) for splits in ([0, 10], [0, 3, 3, 7, 10])]
    for spec in (one, many):
        (spec.nbins, spec.dvbin) = (200, spec.box/200)
        spec.snapshot_set.data["Density"] *= 1e15
    for species in (("H", 1, 1215), ("C", 4, 1548)):
        np.testing.assert_allclose(one.compute_spectra(*species, True), many.compute_spectra(*species, True), rtol=1e-10)

@pytest.mark.parametrize("kernel", [0, 1, 2, 3])
@pytest.mark.parametrize("species", [("H", 1, 1215), ("Fe", 2, 2382)])
def test_exact_pixel_average(kernel, species):
    """Check that the optical depth in a wide pixel is exactly the mean of narrow pixels, with no damping wings."""
    spec = fake_spectra_object([0, 10], kernel)
    spec.turn_off_selfshield = True
    #Much wider than the line, as each particle only absorbs within half a box
    spec.box = 1000.
    data = spec.snapshot_set.data
    data["GFM_Metals"][:, spec.species.index("Fe")] = 0.1
    data["Temperature"][:] = 1e4
    #Strong enough that tautail is negligible
    data["Density"][:] *= 1e17
    #Metals are computed with pixels of about 1 km/s, so avoid this.
    spec._tau_subpixels = lambda _: 1
    spec.nbins = 2000
    narrow = spec.compute_spectra(*species, True)[0]
    for nbins in (500, 100, 40):
        spec.nbins = nbins
        wide = spec.compute_spectra(*species, True)[0]
        np.testing.assert_allclose(wide, np.mean(narrow.reshape(nbins, -1), axis=1), rtol=1e-5, atol=1e-7*np.max(narrow))

@pytest.mark.parametrize("species", [("He", 2, 303), ("C", 4, 1548), ("Si", 2, 1260), ("Fe", 2, 2382)])
@pytest.mark.parametrize("nbins", [500, 101, 50])
def test_metal_wings(species, nbins):
    """Check a strong helium or metal absorber against the periodic Voigt profile averaged over each pixel,
    including when the line is much narrower than a pixel."""
    (elem, ion, ll) = species
    spec = fake_spectra_object([0, 1], 1)
    spec.box = 500.
    (spec.nbins, spec.dvbin) = (nbins, spec.box/nbins)
    data = spec.snapshot_set.data
    data["Velocity"][:] = 0
    data["Temperature"][:] = 1e4
    data["GFM_Metals"][:, spec.species.index(elem)] = 0.1
    #Off center in the pixel, and much narrower than the thermal broadening.
    data["Position"][:, 0] = 203.3
    spec.snapshot_set.get_smooth_length = lambda _, segment: np.full(1, 0.1)
    data["Density"][:] = 1e18
    tau = spec.compute_spectra(elem, ion, ll, True)[0]
    assert tau.shape == (nbins,)
    np.testing.assert_allclose(spec.compute_spectra(elem, ion, (ll,), True), [[tau]], rtol=1e-12)
    line = spec.lines[(elem, ion)][ll]
    btherm = np.sqrt(2*1.3806504e-16*1e4/(spec.lines.get_mass(elem)*1.67262178e-24))/1e5
    aa = line.gamma_X*line.lambda_X*1e-13/(4*np.pi)/btherm
    #Average over points in each pixel
    nsub = int(np.ceil(40*spec.dvbin))
    vel = (np.arange(nbins*nsub)+0.5)*spec.dvbin/nsub - 203.3
    nimage = 100
    images = np.arange(-nimage, nimage+1)*spec.box
    voigt = np.sum(wofz((vel[:, np.newaxis] - images)/btherm + 1j*aa).real, axis=1)
    #Images further away than this, where the profile is a/(sqrt(pi) u^2)
    voigt += 2*aa/np.sqrt(np.pi)*(btherm/spec.box)**2/(nimage+0.5)
    voigt = np.mean(voigt.reshape(nbins, nsub), axis=1)
    np.testing.assert_allclose(tau, voigt*np.sum(tau)/np.sum(voigt), rtol=4e-3)
    #Averaging and adding the wings should not change the total absorption
    spec.turn_off_selfshield = True
    np.testing.assert_allclose(np.sum(tau), np.sum(spec.compute_spectra(elem, ion, ll, True)), rtol=1e-10)

@pytest.mark.parametrize("shape", [(1, 50), (700, 401), (5, 2**17+1)])
def test_lorentzian_convolve_pool(shape):
    """Check that convolving chunks of spectra on the thread pool gives the same answer as without it,
    including with one chunk, an incomplete last chunk, and spectra longer than a chunk."""
    tau = np.random.default_rng(2).uniform(size=shape)**20
    (serial, parallel) = (np.array(tau), np.array(tau))
    spec_utils.lorentzian_convolve(serial, 0.3)
    with ThreadPoolExecutor(max_workers=4) as pool:
        spec_utils.lorentzian_convolve(parallel, 0.3, pool=pool)
    np.testing.assert_array_equal(serial, parallel)
    #Every row was convolved once, with a kernel which conserves the total
    kernel = np.exp(-2*np.pi*0.3*np.fft.rfftfreq(shape[1]))
    np.testing.assert_allclose(parallel, np.fft.irfft(np.fft.rfft(tau)*kernel, n=shape[1]), atol=1e-13)

def test_tau_subpixels():
    """Check that metals and helium are computed with small enough pixels, and hydrogen with those of the spectrum."""
    spec = fake_spectra_object([0, 10], 1)
    for (nbins, expected) in ((1000, (1, 1, 1)), (100, (1, 1, 1)), (20, (1, 5, 5)), (10, (1, 10, 10))):
        spec.nbins = nbins
        assert tuple(spec._tau_subpixels(elem) for elem in ("H", "He", "Fe")) == expected

def test_find_all_particles():
    """Check we find the particles in every segment"""
    spec = fake_spectra_object([0, 3, 3, 10], 0)
    (pos, hh) = spec.find_all_particles()
    np.testing.assert_allclose(pos, spec.snapshot_set.data["Position"])
    assert np.shape(hh) == (10,)

class FakeMPI:
    """Enough of MPI to sum an array over ranks, where each rank is a thread."""
    IN_PLACE = None
    SUM = None
    def __init__(self, size):
        self.barrier = threading.Barrier(size, timeout=60)
        self.arrays = []
    def Allreduce(self, _, array, op):
        """Sum an array in place over all threads"""
        _ = op
        self.arrays.append(array)
        self.barrier.wait()
        total = sum(self.arrays)
        self.barrier.wait()
        array[...] = total
        if self.barrier.wait() == 0:
            self.arrays.clear()
        self.barrier.wait()
    def allgather(self, obj, rank):
        """A list of obj from every thread, in order of rank"""
        self.arrays.append((rank, obj))
        self.barrier.wait()
        result = [oo for (_, oo) in sorted(self.arrays, key=lambda ro: ro[0])]
        if self.barrier.wait() == 0:
            self.arrays.clear()
        self.barrier.wait()
        return result
    def Allgatherv(self, send, recv, rank):
        """Join the arrays from every thread into recv, in order of rank"""
        (array, counts) = recv
        joined = np.concatenate([np.ravel(aa) for aa in self.allgather(np.array(send), rank)])
        assert np.size(joined) == sum(counts)
        array.reshape(-1)[...] = joined

def test_weighted_quantities_mpi():
    """Check that when each rank has some of the particles, every rank gets the same
    weighted quantities as a single rank with all of them."""
    funcs = ("get_density", "get_temp", "get_velocity", "get_dens_weighted_density")
    single = fake_spectra_object([0, 10], 0)
    expected = [getattr(single, func)("H", 1) for func in funcs]
    #The last rank has no particles
    bounds = [(0, 3), (3, 10), (10, 10)]
    mpi = FakeMPI(len(bounds))
    results = [None]*len(bounds)
    def run(rank):
        spec = fake_spectra_object([0, 10], 0)
        spec.snapshot_set.splits = bounds[rank]
        (spec.MPI, spec.comm, spec.rank) = (mpi, mpi, rank)
        results[rank] = [getattr(spec, func)("H", 1) for func in funcs]
    threads = [threading.Thread(target=run, args=(rank,)) for rank in range(len(bounds))]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    for result in results:
        assert result is not None
        for (res, exp) in zip(result, expected):
            np.testing.assert_allclose(res, exp, rtol=1e-5)

def test_b_param_sigma_reject():
    """Absorbers with b parameters more than 2 sigma below the mean of their bin should be removed,
    but those above the mean kept, even if more than 2 sigma above, or over 40 km/s."""
    rng = np.random.default_rng(4)
    #Two bins of log column density
    ln_vals = np.sort(np.concatenate([rng.uniform(12.5, 12.75, 200), rng.uniform(13.5, 13.75, 200)]))
    lb_params = np.log10(rng.normal(25, 2, 400))
    (low, high, broad) = (10, 210, 390)
    lb_params[[low, 300]] = np.log10(8.5)
    lb_params[high] = np.log10(39.)
    lb_params[broad] = np.log10(80.)
    retained = voigtfit._sigma_reject(ln_vals, lb_params)
    assert not retained[low] and not retained[300]
    assert retained[high] and retained[broad]
    #Everything above the mean is kept
    for in_bin in (ln_vals < 13, ln_vals > 13):
        mean = np.mean(lb_params[in_bin*(10**lb_params < 40)])
        assert np.all(retained[in_bin*(lb_params > mean)])
    assert np.sum(~retained) < 40
