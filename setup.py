import os
import subprocess
import sysconfig
import tempfile
import numpy
from setuptools import setup
from setuptools.extension import Extension

def has_openmp():
    """Check whether the C++ compiler can build and link an OpenMP program. Apple's clang cannot."""
    compiler = (os.environ.get("CXX") or sysconfig.get_config_var("CXX") or "c++").split()
    code = "#include <omp.h>\nint main() { return omp_get_max_threads() < 1; }\n"
    with tempfile.TemporaryDirectory() as tmp:
        try:
            subprocess.run([*compiler, "-fopenmp", "-x", "c++", "-", "-o", os.path.join(tmp, "test")],
                           input=code, text=True, check=True, capture_output=True)
        except (OSError, subprocess.CalledProcessError):
            return False
    return True

#-O3 is usually a default, but setting CXXFLAGS replaces the defaults.
compiler_args = ["-O3", "-ffast-math"]
if has_openmp():
    compiler_args += ["-fopenmp"]
else:
    print("""WARNING
           OpenMP support is not available in your default C++ compiler.
           fake_spectra will only run on one core and will be slow.
           This is especially common with Apple's Clang, which does not support OpenMP.
           Instead you can use the conda toolchain as described here:
           https://scikit-learn.org/dev/developers/advanced_installation.html#macos-compilers-from-conda-forge
           """)

cmodule = [
        Extension("fake_spectra._spectra_priv",
            ["fake_spectra/py_module.cpp",
             "fake_spectra/absorption.cpp",
             "fake_spectra/index_table.cpp",
             "fake_spectra/part_int.cpp",
            ],
            depends = [
                "fake_spectra/absorption.h",
                "fake_spectra/fasterfc.h",
                "fake_spectra/index_table.h",
                "fake_spectra/part_int.h",
                "fake_spectra/singleabs.h",]
            ,
            extra_compile_args=compiler_args,
            extra_link_args=compiler_args,
            include_dirs = ["fake_spectra/", numpy.get_include()])]

#Everything except the extension itself is static metadata, and lives in pyproject.toml.
setup(ext_modules = cmodule)
