# -*- coding: utf-8 -*-
"""Test that the interpolation gives the density field of the simulation. For SPH this is a sum
over particles, so evaluate it directly and compare it to the column density in each pixel."""

import h5py
import numpy as np
import pytest
from scipy.spatial import cKDTree

from fake_spectra import abstractsnapshot as absn
from fake_spectra import spectra
from fake_spectra.near_lines import near_lines
from fake_spectra._spectra_priv import _Particle_Interpolate

BOX = 1000.
NSIDE = 12
NBINS = 40
HEADER = {"Time": 0.25, "Redshift": 3., "HubbleParam": 0.7, "BoxSize": BOX, "Omega0": 0.3, "OmegaLambda": 0.7}
PMASS = 0.002

def cubic(uu):
    """The cubic kernel in gadget units, where it reaches zero at u = 1. See density.c in Gadget-2."""
    return np.where(uu < 0.5, 2.546479089470 + 15.278874536822*(uu-1)*uu**2, 5.092958178941*np.clip(1-uu, 0, None)**3)

def quintic(uu):
    """The quintic kernel in gadget units. See kernel.h in Gadget-3."""
    poly = [np.clip(edge-uu, 0, None)**5 for edge in (1, 2./3, 1./3)]
    return 2187./(40*np.pi)*(poly[0] - 6*poly[1] + 15*poly[2])

def distance(pos1, pos2):
    """Periodic distances between two sets of points"""
    dist = np.abs(pos1[:, np.newaxis, :] - pos2[np.newaxis, :, :])
    return np.sqrt(np.sum(np.minimum(dist, BOX-dist)**2, axis=-1))

def make_particles(kernel, nngb, minsmooth=0):
    """Make some clustered particles, with the smoothing length and density that Gadget would find."""
    rng = np.random.default_rng(3)
    grid = (np.arange(NSIDE)+0.5)*BOX/NSIDE
    pos = np.stack(np.meshgrid(grid, grid, grid, indexing='ij'), axis=-1).reshape(-1, 3)
    pos += 60*np.sin(2*np.pi*pos[:, [1, 2, 0]]/BOX) + 60*np.sin(2*np.pi*pos/BOX) + rng.uniform(-10, 10, pos.shape)
    pos %= BOX
    mass = PMASS*rng.uniform(0.5, 1.5, len(pos))
    dist = distance(pos, pos)
    smooth = np.full(len(pos), (3*nngb/(4*np.pi))**(1./3)*BOX/NSIDE)
    for _ in range(60):
        number = np.sum(kernel(dist/smooth[:, np.newaxis]), axis=1)
        smooth = np.maximum(smooth*(3*nngb/(4*np.pi*number))**0.2, minsmooth)
    density = np.sum(kernel(dist/smooth[:, np.newaxis])*mass, axis=1)/smooth**3
    return {"Coordinates": pos, "Masses": mass, "Density": density, "SmoothingLength": smooth,
            "Velocities": rng.normal(size=pos.shape), "InternalEnergy": rng.uniform(100, 300, len(pos)),
            "ElectronAbundance": np.full(len(pos), 1.16), "NeutralHydrogenAbundance": np.full(len(pos), 1e-5)}

def write_hdf5(base, data, masstable=0.):
    """Write an HDF5 snapshot in two files"""
    (base / "snapdir_003").mkdir()
    npart = len(data["Density"])
    for (nn, ind) in enumerate((slice(0, npart//3), slice(npart//3, npart))):
        with h5py.File(base / "snapdir_003" / ("snap_003.%d.hdf5" % nn), 'w') as ff:
            head = ff.create_group("Header")
            head.attrs.update(HEADER)
            head.attrs["MassTable"] = np.array([masstable, 0.01, 0, 0, 0, 0])
            head.attrs["NumPart_ThisFile"] = np.array([len(data["Density"][ind]), 10, 0, 0, 0, 0])
            head.attrs["NumPart_Total"] = np.array([npart, 20, 0, 0, 0, 0], dtype=np.uint32)
            head.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.uint32)
            for (name, value) in data.items():
                ff["PartType0/"+name] = value[ind]
            if masstable > 0:
                del ff["PartType0/Masses"]

def write_bigfile(base, data, kernel):
    """Write a BigFile snapshot, with the kernel type in the header"""
    bigfile = pytest.importorskip("bigfile")
    names = {"Coordinates": "Position", "Masses": "Mass", "Velocities": "Velocity", "NeutralHydrogenAbundance": "NeutralHydrogenFraction",
             "GFM_Metals": "Metals"}
    npart = len(data["Density"])
    with bigfile.BigFile(str(base / "PART_003"), create=True) as ff:
        with ff.create("Header") as head:
            for (name, value) in HEADER.items():
                head.attrs[name] = value
            head.attrs["MassTable"] = np.zeros(6)
            head.attrs["TotNumPart"] = np.array([npart, 0, 0, 0, 0, 0], dtype=np.uint64)
            head.attrs["OmegaBaryon"] = 0.045
            head.attrs["DensityKernel"] = np.int32(kernel)
        for (name, value) in data.items():
            ff.create_from_array("0/"+names.get(name, name), value)

def make_spectra(base, **kwargs):
    """Make some sightlines along each axis"""
    cofm = np.random.default_rng(5).uniform(0, BOX, (15, 3))
    axis = np.arange(15) % 3 + 1
    return spectra.Spectra(3, str(base), cofm, axis, res=None, nbins=NBINS, reload_file=True, quiet=True, **kwargs)

def sph_column(spec, data, kernel, weight=1.):
    """Find the mean over each pixel of the SPH density (in code units), multiplied by weight, directly from the particles."""
    nsub = 10
    along = (np.arange(NBINS*nsub)+0.5)*BOX/(NBINS*nsub)
    result = np.empty((spec.NumLos, NBINS))
    for ii in range(spec.NumLos):
        points = np.repeat(spec.cofm[ii][np.newaxis, :], NBINS*nsub, axis=0)
        points[:, spec.axis[ii]-1] = along
        dens = kernel(distance(points, data["Coordinates"])/data["SmoothingLength"])
        dens = np.sum(dens*data["Masses"]*weight/data["SmoothingLength"]**3, axis=1)
        result[ii] = np.mean(dens.reshape(NBINS, nsub), axis=1)
    return result

def hydrogen_column(spec, dens):
    """Convert a total gas density in code units to a hydrogen column density in each pixel, in atoms/cm^2"""
    atoms = dens*spec.units.UnitDensity_in_cgs*spec.hubble**2/spec.atime**3*0.76/spec.units.protonmass/spec.lines.get_mass("H")
    return atoms*BOX/NBINS*spec.units.UnitLength_in_cm*spec.atime/spec.hubble

def check_column(spec, data, kernel):
    """Check the column density is that of the SPH density field"""
    expected = hydrogen_column(spec, sph_column(spec, data, kernel))
    colden = spec.get_col_density("H", -1)
    #Accuracy is limited by the integral over each pixel.
    np.testing.assert_allclose(colden, expected, atol=5e-3*np.mean(expected), rtol=5e-3)
    np.testing.assert_allclose(np.mean(colden), np.mean(expected), rtol=1e-3)

#The results should not depend on the number of neighbours. The last has a minimum smoothing length.
@pytest.mark.parametrize("nngb,minsmooth", [(33, 0), (64, 0), (33, 170)])
def test_cubic_gadget(tmp_path, nngb, minsmooth):
    """Check the density field for an HDF5 Gadget snapshot"""
    data = make_particles(cubic, nngb, minsmooth)
    if minsmooth > 0:
        assert 0.1 < np.mean(data["SmoothingLength"] == minsmooth) < 0.9
    write_hdf5(tmp_path, data)
    spec = make_spectra(tmp_path)
    assert spec.kernel_int == 1
    check_column(spec, data, cubic)

def test_quintic_gadget(tmp_path):
    """Check the density field for an HDF5 Gadget-3 snapshot with a quintic kernel."""
    data = make_particles(quintic, 113)
    write_hdf5(tmp_path, data)
    check_column(make_spectra(tmp_path, kernel="quintic"), data, quintic)

@pytest.mark.parametrize("number,kernel,nngb", [(1, cubic, 33), (2, quintic, 113)])
def test_mpgadget(tmp_path, number, kernel, nngb):
    """Check the density field for an MP-Gadget snapshot, which has the kernel in the header."""
    data = make_particles(kernel, nngb)
    write_bigfile(tmp_path, data, number)
    check_column(make_spectra(tmp_path), data, kernel)

@pytest.mark.parametrize("mpgadget", [True, False])
def test_metal_abundances(tmp_path, mpgadget):
    """The mass fraction of each element should be read from the snapshot. MP-Gadget calls this block
    Metals and Arepo GFM_Metals, but the elements are in the same order."""
    data = make_particles(cubic, 33)
    rng = np.random.default_rng(7)
    #H, He, C, N, O, Ne, Mg, Si, Fe. Different for each element, and not the primordial values.
    metals = np.array([0.7, 0.25, 9e-3, 8e-3, 7e-3, 6e-3, 5e-3, 4e-3, 3e-3])*rng.uniform(0.5, 1, (len(data["Density"]), 9))
    data["GFM_Metals"] = metals
    if mpgadget:
        write_bigfile(tmp_path, data, 1)
    else:
        write_hdf5(tmp_path, data)
    spec = make_spectra(tmp_path)
    nseg = spec.snapshot_set.get_n_segments(part_type=0)
    for (nn, elem) in enumerate(("H", "He", "C", "N", "O", "Ne", "Mg", "Si", "Fe")):
        frac = np.concatenate([spec.get_mass_frac(elem, seg, spec.snapshot_set.get_blocklen(0, "Density", seg)) for seg in range(nseg)])
        #Sort because the files are not read in order
        np.testing.assert_allclose(np.sort(frac), np.sort(metals[:, nn]))
    #hydrogen_column is for hydrogen with a mass fraction of 0.76
    expected = hydrogen_column(spec, sph_column(spec, data, cubic, weight=metals[:, 2]))/0.76
    expected *= spec.lines.get_mass("H")/spec.lines.get_mass("C")
    np.testing.assert_allclose(spec.get_col_density("C", -1), expected, atol=5e-3*np.mean(expected), rtol=5e-3)

def test_weighted_quantities(tmp_path):
    """The column density weighted quantities should be weighted by the contribution from each
    particle, but the density which is averaged is that of the gas, from the snapshot."""
    data = make_particles(cubic, 33)
    write_hdf5(tmp_path, data)
    spec = make_spectra(tmp_path)
    norm = sph_column(spec, data, cubic)
    conv = hydrogen_column(spec, 1.)/(BOX/NBINS*spec.units.UnitLength_in_cm*spec.atime/spec.hubble)
    expected = sph_column(spec, data, cubic, data["Density"])/norm*conv
    for ion in (-1, 1):
        np.testing.assert_allclose(spec.get_dens_weighted_density("H", ion), expected, rtol=2e-2)
    #The files may be read in any order
    temp = np.empty(len(data["Density"]))
    vel = np.empty_like(data["Velocities"])
    for nn in range(2):
        pos = spec.snapshot_set.get_data(0, "Position", nn)
        ind = np.argmin(distance(pos, data["Coordinates"]), axis=1)
        temp[ind] = spec.gasprop.get_temp(0, nn)
        vel[ind] = spec.snapshot_set.get_peculiar_velocity(0, segment=nn)
    np.testing.assert_allclose(spec.get_temp("H", -1), sph_column(spec, data, cubic, temp)/norm, rtol=2e-2)
    #Velocities have either sign, so compare to their typical size
    for ax in range(3):
        np.testing.assert_allclose(spec.get_velocity("H", -1)[:, :, ax], sph_column(spec, data, cubic, vel[:, ax])/norm, atol=2e-2*np.std(vel))

def test_mass_table(tmp_path):
    """Gadget puts the mass in the header if it is the same for all particles"""
    data = make_particles(cubic, 33)
    data["Masses"] = np.full_like(data["Masses"], PMASS)
    write_hdf5(tmp_path, data, masstable=PMASS)
    snap = absn.AbstractSnapshotFactory(3, str(tmp_path))
    assert snap.get_mass(0, 0) == PMASS
    #There is neither a mass nor an entry in the header
    with pytest.raises(KeyError):
        snap.get_mass(4, 0)

@pytest.mark.parametrize("volume", [True, False])
def test_arepo(tmp_path, volume):
    """For Arepo the density contributed by each cell is that of the gas."""
    data = make_particles(cubic, 33)
    del data["SmoothingLength"]
    if volume:
        data["Volume"] = data["Masses"]/data["Density"]
    write_hdf5(tmp_path, data)
    #The default kernel for Arepo is the voronoi kernel
    assert make_spectra(tmp_path).kernel_int == 2
    spec = make_spectra(tmp_path, kernel="tophat")
    assert spec.kernel_int == 0
    for nn in range(2):
        smooth = spec.snapshot_set.get_smooth_length(0, nn)
        np.testing.assert_allclose(spec.gasprop.get_interp_rhoH(0, nn, smooth), spec.gasprop.get_code_rhoH(0, nn), rtol=1e-6)

def tophat_column(pos, smooth, cofm, axis):
    """Total column density along sightlines from spheres with unit density, comparing every particle to every line."""
    result = np.empty(len(cofm))
    for ii, (line, ax) in enumerate(zip(cofm, axis)):
        offset = np.delete(pos - line, ax-1, axis=1)
        offset -= BOX*np.round(offset/BOX)
        chord2 = smooth**2 - np.sum(offset**2, axis=1)
        result[ii] = np.sum(3./(2*np.pi)*np.sqrt(chord2[chord2 > 0]))
    return result

def interp_column(pos, smooth, cofm, axis):
    """Total column density along sightlines from the code"""
    ind = near_lines(BOX, pos, smooth, axis, cofm)
    (pos, smooth) = (pos[ind], smooth[ind])
    ones = np.ones(len(ind))
    colden = _Particle_Interpolate(0, 10, 0, BOX, 1., 1., 1e-5, 0.4, 1., 1e-7, pos, np.zeros_like(pos), ones, ones, smooth, axis, cofm)
    return np.sum(colden, axis=1)

#The number of other sightlines sets the number of cells in the mesh: if there is only one it finds every line.
@pytest.mark.parametrize("nother", [0, 2000])
@pytest.mark.parametrize("maxsmooth", [0.1*BOX, 0.49*BOX])
def test_periodic_sightlines(nother, maxsmooth):
    """Check that we find every particle near sightlines on the boundary of the box, or outside it."""
    rng = np.random.default_rng(8)
    pos = rng.uniform(0, BOX, (3000, 3))
    #Some particles on the faces and edges of the box
    below = np.nextafter(BOX, 0)
    for (nn, edge) in enumerate((0, BOX, below)):
        pos[100*nn:100*nn+60, nn] = edge
        pos[100*nn+40:100*nn+100, (nn+1) % 3] = edge
    smooth = rng.uniform(0.3, 1, 3000)*maxsmooth
    #Positions on the boundary, within rounding of it, inside the box, and outside by more than a smoothing length or a box.
    #The last is so small that adding BOX to it gives BOX.
    places = np.array([0, BOX, below, np.nextafter(BOX, 2*BOX), 1e-9, -1e-9, 0.3*BOX, 1.3*BOX, -0.7*BOX, 2*BOX, -BOX, 3.6*BOX, -2.4*BOX, -1e-17])
    lines = np.array([[0.2*BOX, yy, zz] for yy in places for zz in places])
    for axis in (1, 2, 3):
        cofm = np.concatenate([np.roll(lines, axis-1, axis=1), rng.uniform(0, BOX, (nother, 3))])
        axes = np.full(len(cofm), axis, dtype=np.int32)
        original = np.array(cofm)
        colden = interp_column(pos, smooth, cofm, axes)
        np.testing.assert_allclose(colden[:len(lines)], tophat_column(pos, smooth, cofm[:len(lines)], axes), rtol=1e-9)
        np.testing.assert_array_equal(cofm, original)

def test_sightlines_outside_box(tmp_path):
    """Moving sightlines by the size of the box should not change the spectra, for any kernel"""
    data = make_particles(cubic, 33)
    write_hdf5(tmp_path, data)
    cofm = np.random.default_rng(5).uniform(0, BOX, (400, 3))
    axis = np.arange(400) % 3 + 1
    shift = BOX*np.random.default_rng(6).integers(-2, 3, (400, 3))
    for kernel in ("sph", "voronoi"):
        specs = [spectra.Spectra(3, str(tmp_path), cc, axis, res=None, nbins=NBINS, reload_file=True, quiet=True, kernel=kernel)
                 for cc in (cofm, cofm+shift)]
        for func in (lambda ss: ss.get_col_density("H", 1), lambda ss: ss.get_tau("H", 1, 1215)):
            (inside, outside) = [func(ss) for ss in specs]
            assert np.min(np.sum(inside, axis=1)) > 0
            np.testing.assert_allclose(outside, inside, rtol=1e-5, atol=1e-5*np.mean(inside))

def mesh_spectra(pos, dens, smooth, cofm, axis, nbins, get_tau=0):
    """Column density (or optical depth) along sightlines from the code, with the voronoi kernel"""
    return _Particle_Interpolate(get_tau, nbins, 2, BOX, 1., 1., 1e-5, 0.4, 1., 1e-7, pos, np.zeros_like(pos), dens,
                                 np.full(len(pos), 1e4), smooth, axis, cofm)

def mesh_column(pos, dens, cofm, axis, nbins, nsub):
    """Column density in each pixel from a direct search for the closest cell to nsub points in each."""
    tree = cKDTree(pos, boxsize=BOX)
    result = np.empty((len(cofm), nbins))
    for ii, (line, ax) in enumerate(zip(cofm, axis)):
        points = np.repeat(line[np.newaxis, :], nbins*nsub, axis=0)
        points[:, ax-1] = (np.arange(nbins*nsub)+0.5)*BOX/(nbins*nsub)
        (_, cell) = tree.query(points)
        result[ii] = np.mean(dens[cell].reshape(nbins, nsub), axis=1)*BOX/nbins
    return result

def test_voronoi_small_smoothing():
    """A sightline belongs to the closest cell, even if it is further from it than the smoothing length.
    This happens for a cell at the edge of a dense clump, which extends into the diffuse gas around it."""
    #The first cell is always closer to the line, but only the second is within a smoothing length of it.
    pos = np.array([[300., 515, 500], [300., 500, 525]])
    dens = np.array([100., 1.])
    cofm = np.array([[0., 500, 500]])
    axis = np.array([1], dtype=np.int32)
    for smooth in ([10., 80.], [80., 80.]):
        colden = mesh_spectra(pos, dens, np.array(smooth), cofm, axis, 10)
        np.testing.assert_allclose(colden, 100*BOX/10, rtol=1e-10)

@pytest.mark.parametrize("get_tau", [0, 1])
def test_voronoi_empty_sightline(get_tau):
    """A sightline with nothing within a smoothing length is an error, as the snapshot is probably broken."""
    pos = np.array([[300., 515, 500], [300., 500, 525]])
    #Only the second sightline is empty
    cofm = np.array([[0., 515, 500], [0., 500, 500]])
    axis = np.array([1, 1], dtype=np.int32)
    with pytest.raises(ValueError, match="1 of 2 sightlines have no gas cells .* sightline 1, along axis 1"):
        mesh_spectra(pos, np.ones(2), np.array([10., 10.]), cofm, axis, 10, get_tau)
    #No gas at all
    with pytest.raises(ValueError, match="2 of 2 sightlines"):
        mesh_spectra(np.empty((0, 3)), np.empty(0), np.empty(0), cofm, axis, 10, get_tau)

@pytest.mark.parametrize("nlines", [3, 600])
def test_voronoi_clump(nlines):
    """Compare the voronoi kernel to a direct search for the closest cell, with dense clumps in diffuse gas
    and smoothing lengths which reflect the local density."""
    rng = np.random.default_rng(11)
    clumps = [rng.normal(rng.uniform(0, BOX, 3), width, (400, 3)) for width in (5, 10, 20, 40)]
    pos = np.concatenate(clumps + [rng.uniform(0, BOX, (300, 3))]) % BOX
    #Distance to the 8th neighbour
    smooth = cKDTree(pos, boxsize=BOX).query(pos, k=9)[0][:, -1]
    dens = 1/smooth
    #Put most of the sightlines near the clumps
    cofm = pos[rng.choice(len(pos), nlines)] + rng.normal(0, 20, (nlines, 3))
    cofm %= BOX
    axis = np.arange(nlines, dtype=np.int32) % 3 + 1
    expected = mesh_column(pos, dens, cofm, axis, 20, 500)
    colden = mesh_spectra(pos, dens, smooth, cofm, axis, 20)
    #Accuracy is limited by the number of points in the direct search
    np.testing.assert_allclose(colden, expected, rtol=0.01, atol=0.01*np.mean(expected))
    #Smoothing lengths should make no difference at all, as the mesh does not depend on them.
    #They change the order in which the cells are added together.
    #A few have to be large so that there is something within a smoothing length of each sightline.
    tiny = np.full(len(pos), 1e-3*BOX)
    tiny[::100] = BOX
    for other in (np.full(len(pos), BOX), tiny):
        for get_tau in (0, 1):
            np.testing.assert_allclose(mesh_spectra(pos, dens, other, cofm, axis, 20, get_tau),
                                       mesh_spectra(pos, dens, smooth, cofm, axis, 20, get_tau), rtol=1e-8)

@pytest.mark.parametrize("mode", [0, 1, 2])
@pytest.mark.parametrize("kernel", [0, 1, 2, 3])
def test_zero_density_particles(kernel, mode):
    """Particles which contain none of a species are skipped. For SPH this is the same as removing them.
    For the voronoi kernel they must still own their part of the sightline, so the neighbours do not expand:
    the spectra from two halves of the particles must add up to that from all of them."""
    rng = np.random.default_rng(8)
    (npart, nlos) = (3000, 20)
    pos = rng.uniform(0, BOX, (npart, 3))
    vel = rng.normal(0, 50, (npart, 3))
    dens = 1e12*rng.uniform(0.5, 1.5, npart)
    temp = rng.uniform(1e4, 3e4, npart)
    smooth = np.full(npart, 120.)
    axis = rng.integers(1, 4, nlos).astype(np.int32)
    cofm = rng.uniform(0, BOX, (nlos, 3))
    def interp(dens, ind=slice(None)):
        return _Particle_Interpolate(mode, NBINS, kernel, BOX, 0.1, 0.25, 1215.67e-8, 0.4164, 1., 0.,
                                     pos[ind], vel[ind], dens[ind], temp[ind], smooth[ind], axis, cofm)
    has = rng.uniform(size=npart) < 0.2
    some = interp(np.where(has, dens, 0))
    assert np.max(np.abs(some)) > 0
    np.testing.assert_allclose(some + interp(np.where(has, 0, dens)), interp(dens), rtol=1e-10, atol=1e-10*np.max(np.abs(some)))
    if kernel != 2:
        np.testing.assert_array_equal(some, interp(dens, has))
