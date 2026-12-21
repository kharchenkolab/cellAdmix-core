# Installation

cellAdmix-core is built from a shared C++ core plus language bindings. The C++
dependencies are required for both the R package and the Python package.

## System Dependencies

The core build uses CMake and a C++20 compiler. Install:

- CMake 3.16 or newer for direct CMake builds; CMake 3.20 or newer to use
  `CMakePresets.json`.
- A C++20 compiler toolchain.
- `pkg-config`.
- Apache Arrow C++ and Parquet C++.
- Eigen3.
- nlohmann JSON.
- zlib.
- libTIFF.
- OpenJPEG.

On Ubuntu-like systems the package names are typically:

```bash
sudo apt-get install build-essential cmake pkg-config \
  libarrow-dev libparquet-dev libeigen3-dev nlohmann-json3-dev zlib1g-dev \
  libtiff-dev libopenjp2-7-dev
```

Arrow package names and availability vary by distribution. On GitHub Actions
and newer Ubuntu systems, the CI installs Arrow from the Apache Arrow apt
repository before installing `libarrow-dev` and `libparquet-dev`.

The CMake build first looks for imported CMake targets, then falls back to
`pkg-config` where needed. If dependencies are installed in a custom prefix,
set `CMAKE_PREFIX_PATH` for CMake builds or `PKG_CONFIG_PATH` for R builds.

Clone the repository:

```bash
git clone https://github.com/kharchenkolab/cellAdmix-core.git
cd cellAdmix-core
```

## R Bindings

Install the R package from the repository checkout:

```bash
MAKEFLAGS=-j8 R CMD INSTALL r
```

The `MAKEFLAGS` setting is optional, but it speeds up local compilation.

Optional R packages used by examples and plotting include:

```r
install.packages(c("ggplot2", "cowplot", "ggrepel", "rmarkdown", "knitr"))
```

Seurat integration additionally requires `Seurat` and `SeuratObject`.

Verify the R installation:

```bash
Rscript -e 'library(cellAdmixCore); packageVersion("cellAdmixCore")'
```

Because the R package compiles C++ sources from the repository root, the
supported R install route is cloning the repository and running
`R CMD INSTALL r` from the checkout.

## Python Bindings

The Python bindings are built with `scikit-build-core` and `pybind11`. The core
package currently supports Python 3.8 or newer. SpatialData integration should
use Python 3.11 or newer because current SpatialData packages require it.

Create and activate an environment:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -U pip
```

Install the core Python package:

```bash
python -m pip install -e python
```

The default (isolated) build fetches the Python build requirements
(`scikit-build-core`, `pybind11`, and CMake/Ninja wheels) automatically; only
the C++ system dependencies above need to be present. For repeated
development rebuilds, `--no-build-isolation` is faster but skips that
automatic step, so install the build tools into the environment first:

```bash
python -m pip install scikit-build-core pybind11 cmake ninja
python -m pip install -e python --no-build-isolation
```

Install plotting and SpatialData extras when needed:

```bash
python -m pip install -e "python[plot,spatialdata]"
```

Reading 10x Atera bundles requires the `atera` extra (the `zarr` package,
version 3 or later); see [inputs.md](inputs.md#atera). The R package reads
Atera bundles through the same Python installation:

```bash
python -m pip install -e "python[atera]"
```

If C++ dependencies are installed in a non-standard location, pass the prefix to
CMake through the build environment:

```bash
CMAKE_ARGS="-DCMAKE_PREFIX_PATH=/path/to/prefix" \
  python -m pip install -e python --no-build-isolation
```

Verify the Python installation:

```bash
python -c "import celladmix as ca; print(ca.__version__)"
```

Direct GitHub installation for Python is expected to work because the Python
subdirectory build can still access the repository root during the
`scikit-build-core` build:

```bash
python -m pip install \
  "git+https://github.com/kharchenkolab/cellAdmix-core.git#subdirectory=python"
```

With optional plotting and SpatialData dependencies:

```bash
python -m pip install \
  "celladmix[plot,spatialdata] @ git+https://github.com/kharchenkolab/cellAdmix-core.git#subdirectory=python"
```

## Build Notes

The repository-level CMake build can be used for C++ tests and development:

```bash
cmake --preset tests
cmake --build --preset tests -j8
ctest --preset tests
```

For a no-tests optimized library build:

```bash
cmake --preset user
cmake --build --preset user -j8
```

The version of the package is written once, as `CELLADMIX_VERSION` in
`include/celladmix/version.hpp`. The CMake project version, the
`kCelladmixVersion` constant of the core, and the version of the Python
package (read from that line at build time, and reported as
`celladmix.__version__`) all come from it. `r/DESCRIPTION` and `vcpkg.json`
repeat it, because their formats require a literal version; CMake stops with
an error when either of them disagrees with the header, and the R tests
compare the installed R package's version with the compiled core's.

## Using the C++ Core from Another Project

The CMake build installs the core library, its headers and a CMake package,
so that another CMake project can link the installed core instead of adding
the source tree:

```bash
cmake --preset user
cmake --build --preset user -j8
cmake --install build/user --prefix /path/to/prefix
```

The prefix then holds `lib/libcelladmix_core.a`, the headers under
`include/celladmix` (the header-only libraries the core uses under
`include/celladmix/vendor`), and `lib/cmake/celladmix` with the package
configuration and version files. A consuming project finds it with

```cmake
find_package(celladmix 0.1 CONFIG REQUIRED)
target_link_libraries(my_tool PRIVATE celladmix::core)
```

and is configured with the prefix on `CMAKE_PREFIX_PATH`
(`-DCMAKE_PREFIX_PATH=/path/to/prefix`, plus the prefixes of Arrow and the
other dependencies if they are not in a standard location). The package
configuration finds the library's own dependencies the same way the core
build does; when one is missing, `celladmix_FOUND` is false and the message
names it. The version file accepts a request for the same minor version (a
request for 0.1 accepts 0.1.x). The library is compiled as
position-independent code, so it can be linked into shared modules such as
a Python extension. The headers another tool may rely on are those of
`<celladmix/interface.hpp>`, described in [interface.md](interface.md).

The install rules are on for a top-level build and off for the Python build
(whose install step fills the wheel) and when the core is added to another
project with `add_subdirectory`; `-DCELLADMIX_INSTALL=ON` or `OFF` sets them
explicitly.

If you prefer user-space dependency installation through vcpkg, install vcpkg,
set `VCPKG_ROOT`, then use:

```bash
cmake --preset user-vcpkg
cmake --build --preset user-vcpkg -j8
```

The GitHub Actions workflow builds the C++ core on Ubuntu, macOS, and
Windows, and runs Ubuntu smoke jobs for C++ tests, R install/load, and Python
install/import.

## Running the Tests

The C++ tests run through `ctest` as shown above. `ctest --preset tests`
runs two tests: the unit tests (`celladmix_core_tests`) and
`celladmix_install_consumer`, which installs the core from the build tree
into `build/tests/install_consumer_test/prefix`, then configures, builds and
runs the small project in `tests/install_consumer` against that prefix with
`find_package(celladmix CONFIG)`. The consumer calls the version functions of
the declared interface and checks that the linked library and the installed
headers carry the same version. It can also be run by hand against any
prefix:

```bash
cmake -S tests/install_consumer -B build/consumer -DCMAKE_PREFIX_PATH=/path/to/prefix
cmake --build build/consumer
build/consumer/celladmix_install_consumer
```

The Python tests run from the repository root against the installed package:

```bash
python -m pytest python/tests
```

The R tests run against the installed package:

```bash
Rscript -e 'testthat::test_dir("r/tests/testthat", package = "cellAdmixCore")'
```

The Atera reader's tests build small Atera bundles in a temporary directory.
In Python they are skipped when `zarr` is not installed. The R round trip,
which converts such a bundle through `python -m celladmix.atera` and reads
it back with `cellAdmix()`, runs only when `CELLADMIX_PYTHON` names an
interpreter that has `celladmix` and `zarr`:

```bash
CELLADMIX_PYTHON=$(which python) \
  Rscript -e 'testthat::test_dir("r/tests/testthat", package = "cellAdmixCore", filter = "atera")'
```
