# Flux extractor

This is a small code for generating and analyzing simulated spectra from
Arepo/Gadget HDF5 or MP-Gadget BigFile simulation output.
It is fast, parallel (OpenMP and MPI) and written in C++ and Python 3.

## Installation

Required Python libraries:
- numpy (core functionality, version 2.0 or later)
- scipy (core functionality)
- h5py (for saving)

Optional libraries:
- matplotlib (if you want to plot)
- bigfile (to install, do 'pip3 install --user bigfile') for reading BigFile snapshot outputs from MP-Gadget.
- mpi4py (Only if you want to use MPI feature in this package, it is very helpful for high resolution spectra in big simulations)
- `nbodykit`: only if you want to compute 3d flux powerspectrum from a set of spectra already generated with `griddedspectra.py`. The function for computing the 3d power is: `spectra.Spectra.get_flux_power_3D()`

All these libraries can be installed with pip.

The easiest way to install the code is with pip:
```
pip3 install --user fake_spectra
```

If you need to use a pre-release version for any reason, you need this git repo.

First you need to check out the submodules:
```
git submodule update --init
```
Then compile and install it using:
```
pip3 install --user .
```
This needs a C++ compiler, preferably one which supports OpenMP.

To make computing the optical depth 15-25% faster, compile for the processor of your computer with:
```
rm -rf build
CXXFLAGS="-O3 -march=native" pip3 install --user .
```
or build a wheel with:
```
rm -rf build
CXXFLAGS="-O3 -march=native" python3 -m build --wheel
```
The `build` directory must be removed because otherwise files which were already compiled are used again, without the new flags.
Do not leave out `-O3`: `CXXFLAGS` replaces the default compiler flags, and without optimisation the code is much slower.
The result may crash on a different type of processor, so on a cluster compile it on the
type of node you will use, and do not share the wheel.

The test suite for the C++ module (only required during development)
requires Boost::Test and can be used with "make test".
The python tests need pytest. To run them, compile the C++ module in this directory first:
```
python3 setup.py build_ext --inplace
python3 -m pytest
```

## Usage
The main class, which generates spectra along any set of sightlines, can be used with:
```
import numpy as np
from fake_spectra.spectra import Spectra

cofm = np.array([[1,2,3], [4,5,6]])
axis = np.array([1,1])
spec = Spectra(5, "MySim", cofm=cofm, axis=axis, reload_file=True)
```
The first two arguments are the snapshot number and the simulation directory.
With `reload_file=True` the spectra are generated from the snapshot.
By default it is False, which loads spectra from a savefile, and then cofm and axis should be None.

If N is the number of sightlines, axis has N entries.
axis specifies in which direction the sightline goes through the box.
Each entry of axis may be 1,2,3, with 1 being the x-axis, 2 being
the y-axis and 3 being the z-axis. In other words, axis is a
*1-indexed* array due to the original FORTRAN heritage of the code.

cofm is an Nx3 array, in the length units of the snapshot (usually comoving kpc/h).
The column of cofm corresponding to axis is ignored:
it is left specified only so that you can easily generate sightlines
going through different axes in one call. Hence the example above
generates sightlines along the x-axis at y,z = 2,3 and y,z = 5,6.
It produces identical output to

`cofm = np.array([[4,2,3], [1,5,6]])`

The width of each pixel is 1 km/s by default, and can be changed with the `res` argument.

I have created a number of convenient wrappers for common configurations.
Some of these are:

- `randspectra.py` - Generate spectra at random locations along the x axis.
Can optionally discard spectra that do not meet an HI column density threshold.
- `halospectra.py` - Generate spectra through the center of halos.
- `griddedspectra.py` - Generate spectra on a regular grid.

Spectral generation routines take two arguments, num and base, which
specify where they should look for snapshot output. They will search for HDF5 snapshots in:
`$(base)/snapdir_$(num)/snap_$(num)*.hdf5`
and for BigFile snapshots in:
`$(base)/PART_$(num)`
Note that num is padded with zeros to three characters, so passing '40' will result in '040'.

Column densities can be generated for arbitrary ions with the method get_col_density(elem, ion)
For neutral gas, pass ion 1. For the sum of all ionic species, pass ion -1.

The column density weighted velocity and temperature in each pixel are found with get_velocity(elem, ion) and get_temp(elem, ion).
If you want all three, get_colden_velocity_temp(elem, ion) returns a tuple of the column density, velocity and temperature.

Optical depths can be generated for arbitrary lines with the method get_tau(elem, ion, line)
Line data is loaded from a copy of atom.dat taken from VPFIT.
If you want several lines of the same species, ask for them together: this is faster, because the particles
are only read and interpolated once. The result is a tuple with the optical depth for each line:
```
(lya, lyb) = rr.get_tau("H", 1, (1215, 1025))
```

If you are generating metal lines from gas cooler than 1000 K, set `res=0.5` for best accuracy:
```
spec = Spectra(5, "MySim", cofm=cofm, axis=axis, res=0.5, reload_file=True)
```
Lines of heavy elements such as iron and silicon are very narrow in this gas, and are not resolved by the default 1 km/s pixels.
For even colder gas use a smaller `res`: at 100 K the flux in strong lines can still be wrong by up to 0.2 in some pixels with `res=0.5`.

Thus, to generate randomly positioned Lyman-series spectra and associated HI column densities,
one would use this script:

```
from fake_spectra.randspectra import RandSpectra
# Only if you want the MPI feature; otherwise, MPI is None by default
from mpi4py import MPI

rr = RandSpectra(5, "MySim", MPI=MPI, thresh=0.)
rr.get_tau("H",1,1215)
#Lyman-beta
rr.get_tau("H",1,1025)
rr.get_col_density("H",1)
#Save spectra to MySim/snapdir_005/rand_spectra_DLA.hdf5 (or MySim/SPECTRA_005/ for BigFile snapshots)
rr.save_file()
```
If you want a set of spectra on a regular grid (`60*60` in this example), instead of `RandSpectra()` call :

```
from fake_spectra.griddedspectra import GriddedSpectra
# Only if you want the MPI feature; otherwise, MPI is None by default
from mpi4py import MPI

gs = GriddedSpectra(5, "MySim", nspec=60, MPI=MPI)
gs.get_tau("H",1,1025)
```

Note that the wavelength of the transition always rounds down,
so lyman alpha at 1215.67 A is 1215, not 1216!

In order to use the `MPI feature`, you need to run the code with `mpirun` or `mpiexec` or ... :

```
mpirun -n 10 python3 script_above.py
```

For HDF5 snapshots each file is read by a single rank, so there is no benefit to using more ranks than there are files.

The default kernel for Arepo is the Voronoi kernel (`kernel="voronoi"`), which reconstructs the part of the
Voronoi mesh along each sightline. It works with MPI: each rank finds its own cells near the sightlines,
these are gathered on every rank, and the ranks share out the sightlines. Every rank then holds every cell
near any sightline, so if this takes too much memory, use `kernel="tophat"`, which smooths the gas over a few
neighbouring cells instead. See the documentation of `Spectra` for more about kernels.

Generated spectra will be saved into HDF5 files, for ease of later analysis.
Each spectral generation routine saves spectra to a differently named file.

To load them again, use the PlottingSpectra routines with the name of the file:
```
from fake_spectra.plot_spectra import PlottingSpectra

ps = PlottingSpectra(num=5,base="MySim", label="My label",savefile="mysavefile.hdf5")
ps.plot_cddf("H",1)
```

Voigt profile fits (`column_density_from_voigt` and `get_b_param_dist`) use several processes.
Depending on the platform and python version, each of these may run your script again when it starts.
Scripts which use them must put everything which does work inside an `if __name__ == "__main__":` block:
```
from fake_spectra.plot_spectra import PlottingSpectra

def main():
    ps = PlottingSpectra(num=5,base="MySim", savefile="mysavefile.hdf5")
    ps.column_density_from_voigt("H",1)

if __name__ == "__main__":
    main()
```

You can also compute the temperature-density relation and mean IGM temperature with the tempdens module:

```
from fake_spectra.tempdens import fit_td_rel_plot

(T0, gamma) = fit_td_rel_plot(5, "MySim", plot=False)
```
With `plot=True` it also makes a plot. This is not shown on the screen, so save it afterwards with `matplotlib.pyplot.savefig`.
