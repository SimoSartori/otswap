# otswap

<!-- docs:about-start -->
otswap reconstructs the Lagrangian displacement field of a catalogue of
large-scale structure tracers, such as galaxies, quasars or dark matter
halos, by discrete optimal transport. Each tracer is paired one to one
with a point drawn from a random catalogue that samples the same volume
uniformly, standing for the homogeneous initial conditions, the pairing
being chosen to make the sum of squared distances between paired points
small. The pairing is found by local search, swapping the partners of
neighbouring tracers: an approximate solution of the assignment problem,
not the exact optimum (see the
[method](https://simosartori.github.io/otswap/method.html) page).

The reconstruction is repeated on independent sets of N points extracted
from the random catalogue. A tracer's displacement is the mean, over
these realizations, of the vector from the tracer to its partner; the
mean Lagrangian position approximates the centroid of the Lagrangian
volume from which the observed object has evolved, as the method page
explains.

It handles boxes, periodic or not, as in simulations, and lightcones given
on the sky or in comoving Cartesian coordinates, as in surveys; in a
lightcone the footprint enters through a HEALPix mask and through a random
catalogue reproducing the selection function, with an optional cut in
redshift or distance, and displacements crossing unobserved regions are
rejected. From the
reconstructed displacements it corrects the catalogue for redshift-space
distortions, given a fiducial cosmology and a bias b(z), and it writes
its results as ASCII or FITS tables. For a given seed, results are
identical bit for bit on every supported platform and compiler, whatever
the number of threads. C++17, with a Python package on the same code.
<!-- docs:about-end -->

It is the middle of three packages: it depends on
[meshsearch](https://github.com/SimoSartori/meshsearch) for its neighbour
searches, and the Back-in-time Void Finder (BitVF), in preparation, is
built on it. A version of it is included in CosmoBolognaLib, on which it
does not depend.

Documentation, for both APIs: **<https://simosartori.github.io/otswap/>**

## Install

<!-- docs:install-start -->
```
pip install otswap
```

Wheels are built for CPython 3.10 to 3.14, on Linux (x86_64, aarch64) and macOS
(x86_64, arm64). From a clone, `pip install .` builds the package from source,
with the requirements below.

## Build from source

Needs CMake 3.16 or later, GCC or Clang (C, and C++17) and cfitsio; OpenMP
when found. meshsearch 1.0 or a later 1.x is used when installed, and
1.0.0 is fetched from GitHub otherwise. A pip build takes meshsearch from its
build requirements (its wheel, from PyPI or a local wheelhouse) and fetches
nothing from GitHub.
The meshsearch CMake package of meshsearch's Python wheel cannot be installed
with otswap: configuring with it and the install rules fails with a message;
point `meshsearch_DIR` to a CMake installation of meshsearch, remove the
wheel's package from the search path so that otswap fetches v1.0.0, or set
`OTSWAP_INSTALL=OFF`.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cmake --install build --prefix /path/to/prefix
```

This installs the library, its headers and CMake package, and the `otswap`
executable, `bin/otswap` (see "The executable" in the documentation).

Set `CFITSIO_ROOT` (and `ZLIB_ROOT` for a static cfitsio) where cfitsio is not
in a system path. The options:

- `OTSWAP_BUILD_TESTS`: the C++ test suite, on when otswap is the top-level
  project;
- `OTSWAP_BUILD_PYTHON`: the Python extension, off (`pip install .` sets it);
- `OTSWAP_INSTALL`: the install rules;
- `OTSWAP_BUILD_EXECUTABLE`: the `otswap` executable, installed into `bin/`,
  on when otswap is the top-level project;
- `OTSWAP_MESHSEARCH_REPOSITORY`, `OTSWAP_MESHSEARCH_TAG`: where meshsearch is
  fetched from, when it is not installed; the repository may be a local path.

### Using it from CMake

```cmake
find_package(otswap 0.5 CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE otswap::otswap)
```

Configure your project with `-DCMAKE_PREFIX_PATH=/path/to/prefix`. otswap can
also be built as part of your project, with `add_subdirectory` or
FetchContent, and the same target. The dependencies the package looks for, and
the OpenMP runtime the program must share with it, are in
[Using otswap from another package](https://simosartori.github.io/otswap/packages.html).
<!-- docs:install-end -->

## Reproducibility

<!-- docs:reproducibility-start -->
With a fixed seed, a reconstruction gives the same result whatever the number
of threads, bit for bit. The seed 0 draws one, and the seed used is recorded in
the result, so any run can be repeated. Every translation unit is compiled with
`-ffp-contract=off`, and the math functions the results depend on come from a
vendored copy of the FreeBSD msun library rather than from the platform
library, so the same inputs give the same bits on every supported platform and
compiler.
<!-- docs:reproducibility-end -->

## Example

```python
import otswap

tracers = otswap.io.read("tracers.dat", [0, 1, 2]).values   # (N, 3)

result = otswap.reconstruct_box(tracers, config=otswap.Config(n_realizations=8, seed=12345))
print(result.mean_displacement[:3])

otswap.io.write_displacement_mean("displacements.dat", result)
```

Eight realizations keep it fast; the default, 30, is the starting point for
an analysis.

`examples/` holds six examples, each in C++ and in Python, with the data to
run them: reconstructions in a box, a periodic box, a lightcone on the sky and
a lightcone in Cartesian coordinates, and the redshift-space correction in a
box and in a lightcone; the periodic box and Cartesian lightcone examples
correct too. The documentation walks through them.
`examples/executable/` holds four commented parameter files (box, periodic box,
lightcone, Cartesian lightcone) for the `otswap` executable, which runs a
reconstruction and the correction with no code to write; it is built from
source, and is not in the wheel:

```
otswap examples/executable/box.ini
```

## Python

Coordinates are NumPy arrays of shape (N, 3), sky coordinates ordered right
ascension, declination, redshift, with the angular unit given explicitly by
`angle_unit`; lengths are in coordinate units, as the guide's "Coordinates and
units" describes. Tables are read and written by `otswap.io`, in the
[file formats](https://simosartori.github.io/otswap/formats.html) of the
documentation.

## Tests

For development, from a build of the sources:

```
ctest --test-dir build
OTSWAP_CPP_REFERENCE=build/cpp_reference pytest tests/
```

The Python tests run against the installed package; those comparing it with
the C++ library need the `cpp_reference` program of the C++ build, and are
skipped without it.

## Citing

Please cite Sartori et al. 2026,
[arXiv:2601.15378](https://arxiv.org/abs/2601.15378). `CITATION.cff` has the
details.

## Licence

GPL-2.0-or-later; see `LICENSE`. Vendored code keeps its own terms:

- `extern/fdlibm`: FreeBSD msun, under the Sun Microsystems notice in each file,
  a permissive licence (see its README);
- `extern/healpix`: HEALPix 3.82, GPL-2.0-or-later, built only with the tests;
- the macOS wheels: LLVM's libomp, under its own licence,
  `otswap/openmp/LICENSE.TXT`.

The example data in `examples/data` are not covered by this licence: they may
be redistributed unchanged with the examples and used only to run them (see
`examples/data/README.md`).
