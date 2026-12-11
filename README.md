CLASSIER v2
===========

Authors: Nanoom Lee, Marc Kamionkowski

CLASSIER v2 is CLASS v3.4.5 in which the Boltzmann hierarchies of photons,
massless neutrinos and massive neutrinos are replaced by integral equations
(IEs). Each IE is advanced in time together with the differential equations
for the rest of the system (cold dark matter, baryons, metric perturbations).
The kernels are approximated by sums of separable functions, so the cost of
N time steps grows as N rather than N^2. At late times, small-scale
approximations (SSAs) replace the IEs. For photons at large k, a
quasi-steady-state approximation (QSA) is used. The method and its tests are
described in the CLASSIER v2 paper [1].

The interface of CLASS is unchanged. The code is compiled and run as CLASS
(see below), and the Python wrapper classy is built and called as in CLASS.
Build classy from this directory with `pip install .`. The command
`pip install classy` fetches CLASS from PyPI, which does not contain the IEs.

Like CLASS, CLASSIER v2 is distributed under the GNU LGPL v3 (see `COPYING`
and `COPYING.LESSER`).
The files `tools/photon_ie.c`, `tools/ncdm_ie.c`, `include/photon_ie.h`,
`include/ncdm_ie.h` and `classier_v2.ini` are new. The CLASS files modified for
CLASSIER v2 are `source/perturbations.c`, `source/input.c`,
`tools/evolver_ndf15.c`, `include/perturbations.h`, `include/input.h`,
`include/precisions.h`, `include/evolver_ndf15.h`, `Makefile` and the
auto-generated classy wrapper (`python/classy/cclassy_auto.pxd`,
`python/classy/classy_auto.pyx`).

The previous version of CLASSIER [2, 3] remains available in this repository
(see the tag `CLASSIER-v1`).
The extension to decaying dark matter, CLASSIER-DDM [4], is on the branch
`CLASSIER-DDM`. It is based on the previous version of CLASSIER.

### Running CLASSIER v2

    make class
    ./class classier_v2.ini

The IEs are on by default, so any CLASS input file runs CLASSIER v2 with its
default settings. `classier_v2.ini` contains the model and outputs of the
paper and lists every CLASSIER v2 setting with its default value.

- `photon_ie`, `ur_ie`, `ncdm_ie` (yes/no) switch the three IEs on and off
  independently. With all three set to `no`, the code is CLASS v3.4.5 with
  its own defaults.
- When an IE is on, the following CLASS parameters take new defaults, unless
  they are set in the input file:
  `radiation_streaming_approximation = 3` (photon or massless-neutrino IE),
  `ur_fluid_approximation = 3` (massless-neutrino IE),
  `ncdm_fluid_approximation = 3` and `tol_ncdm_synchronous = 1.e-4`
  (massive-neutrino IE), and `tol_perturbations_integration = 1.e-7` (any IE).
  The late-time approximations of CLASS must stay off, because the SSAs replace
  them. If an input or precision file switches one of them on, the code stops
  with a message.
- The IE parameters (SSA switch times, node spacing, QSA, ...) are listed in
  `classier_v2.ini` and described in `include/precisions.h` and in the
  appendix of the paper.

### Scope

- Scalar modes, in the synchronous and Newtonian gauges. The IEs replace the
  scalar hierarchies only.
- Flat space only. With Omega_k != 0 the code stops unless the three IEs are
  switched off.
- With the photon IE: `hierarchy = optimal` (the CLASS default), no
  photon-dark matter interactions.
- With the massless-neutrino IE: standard free-streaming ur
  (`ceff2_ur = cvis2_ur = 1/3`), no interacting dark radiation.
- For these unsupported cases the code stops with a message that names the
  setting to change.

### Citing CLASSIER v2

Please cite the CLASSIER papers [1-3] together with the CLASS paper(s) named
under "Using the code" below.
If you use CLASSIER-DDM, please also cite [4].

### References

[1] CLASSIER v2: N. Lee and M. Kamionkowski, "Cosmological perturbations
    with integral equations: an efficient method for photons, massless
    neutrinos and massive neutrinos", arXiv:XXXX.XXXXX.

[2] CLASSIER: N. Lee, J. L. Bernal, S. Günther, L. Ji and M. Kamionkowski,
    Phys. Rev. D 112, 043529 (2025), arXiv:2506.01956.

[3] Small-scale approximation: N. Lee, Y. Ali-Haïmoud and M. Kamionkowski,
    Phys. Rev. D 113, 043525 (2026), arXiv:2510.20821.

[4] CLASSIER-DDM: N. Lee, A. Bencke, M. Kamionkowski and J. L. Bernal,
    Phys. Rev. D 114, 103519 (2026), arXiv:2607.24910.


# CLASS: Cosmic Linear Anisotropy Solving System

Authors: Julien Lesgourgues, Thomas Tram, Nils Schoeneberg

with several major inputs from other people, especially Benjamin
Audren, Simon Prunet, Jesus Torrado, Miguel Zumalacarregui, Francesco
Montanari, Deanna Hooper, Samuel Brieden, Daniel Meinert, Matteo Lucca,
Nicolas Becker, Cyril Pitrou, Christian Radermacher, Fynn Janssen, etc.

License: LGPLv3

For download and information, see <http://class-code.net>

## Getting started

(the information below can also be found on the webpage, just below
the download button)

- Download the code from the webpage and unpack the archive
  (`tar -zxvf class_vx.y.z.tar.gz`), or clone it from
  <https://github.com/lesgourg/class_public>.
- Go to the class directory: `cd class/` or `cd class_public/` or `cd class_vx.y.z/`
- Follow the instructions below for the C code and/or the Python module.

## C code

If you are interested in using the C code, compile with

```sh
make clean; make class
```

You can usually speed up compilation with the option `-j`:

```sh
make -j class
```

If the first compilation attempt fails, you may need to
manually set the options in the Makefile (such as the C compiler `CC`,
the C++ compiler `CXX`, or its options `CXXSTD`). One quick way to do it
is on the command line, e.g.

```sh
CC=/path/to/a/specific/compiler PYTHON=python3 make -j
```

Usually the compiler should be auto-detected. You can also use it for
the pip installation, such as for example

```sh
CC=gcc-14 CXX=g++-14 pip install .
```

Many more details on the CLASS compilation are given on the wiki page
<https://github.com/lesgourg/class_public/wiki/Installation>.

To check that the code runs, type:

```sh
./class explanatory.ini
```

The C code writes results in files which can be quickly plotted with
the Class Plotting Utility `CPU.py`. Type

```sh
python CPU.py --help
```

for usage and options.

The `explanatory.ini` file is THE reference input file, containing and
explaining the use of all possible input parameters. We recommend to
read it, to keep it unchanged (for future reference), and to create
for your own purposes some shorter input files, containing only the
input lines which are useful for you. Input files must have a `.ini`
extension. We provide an example of an input file containing a
selection of the most used parameters, `default.ini`, that you may use as a
starting point.

If you want to play with the precision/speed of the code, you can use
one of the provided precision files (e.g. `cl_permille.pre`) or modify
one of them, and run with two input files, for instance:

```sh
./class test.ini cl_permille.pre
```

The `.pre` files are supposed to specify the precision parameters for
which you don't want to keep default values. If you find it more
convenient, you can pass these precision parameter values in your `.ini`
file instead of an additional `.pre` file.

The automatically-generated documentation is located in
`doc/manual/CLASS_MANUAL.pdf`. Its HTML version is on the CLASS webpage, or in
`doc/manual/html/index.html` after you run `cd doc/input; ./make1.sh` (this
needs doxygen).

On top of that, if you wish to modify the code, you will find lots of
comments directly in the files.

## Python module classy

To use CLASS from Python, or Jupyter notebooks, or from the Monte
Python parameter extraction code, you need to compile its Python
module `classy`:

```sh
pip install .
```

or `pip3 install .`, or equivalently `make -j` or `make -j all`.
Note that this builds your own version of the module locally, unlike

```sh
pip install classy
```

which only fetches the latest master branch version from PyPI.

The documentation of classy is in <https://class-code.readthedocs.io>.

If you wish to use the old version of the classy module,
maintained until v3.4.3, you need to edit the file `setup.py` and
comment/uncomment some lines following the instructions there.

## Using the code

You can use CLASS freely, provided that in your publications, you cite
at least the paper [CLASS II: Approximation schemes](https://arxiv.org/abs/1104.2933).
Feel free to cite more CLASS papers!

## Support

To get support, please open a new issue on
<https://github.com/lesgourg/class_public/issues>.
