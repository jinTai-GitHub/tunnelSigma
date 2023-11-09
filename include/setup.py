#编译得到.so
from distutils.core import setup, Extension

from matplotlib.pyplot import annotate
from Cython.Build import cythonize
import numpy
import eigency

extensions =[
    Extension('cyLinear',#.so文件放在哪儿：当前文件夹Primes.so
    sources=['cyLinear.pyx'],
    language='c++',
    include_dirs=[numpy.get_include(),
                  "/usr/include/eigen3/",
                  "/opt/Libs_jintai/libSolverMUMPS/",
                  ".",] + eigency.get_includes(),
    library_dirs=["/opt/fftw/lib", 
                    "/opt/Libs_jintai/libSolverMUMPS",],
    libraries=["fftw3","m",
                "solverMUMPS"],
    extra_compile_args=["-O3", "-DEIGEN_NO_DEBUG"],
    extra_link_args=[])
    ]

setup(
    name="cyLinear",
    version="0.0.0",
    ext_modules = cythonize(extensions,
                annotate = False),
    packages=["cyLinear"],
    )
#run in terminal
# && rm -rf *.c *.cpp
#  clear && python setup.py build_ext --inplace && rm -rf build && rm -rf cyLinear.cpp