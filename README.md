# JDSurfG

[![build](https://github.com/nqdu/JDSurfG/actions/workflows/build.yml/badge.svg)](https://github.com/nqdu/JDSurfG/actions/workflows/build.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](licence.md)

**Joint inversion of direct surface-wave tomography and Bouguer gravity** for the
3-D shear-wave velocity structure of the crust and upper mantle.

JDSurfG inverts surface-wave dispersion data (Rayleigh/Love, phase/group velocity,
fundamental and higher modes) directly for 3-D Vs. The direct surface-wave
tomography follows [Fang et al. (2015)](https://academic.oup.com/gji/article/201/3/1251/759155).
Bouguer gravity anomalies can also be included. They are coupled to Vs through the empirical
velocity–density relations of [Brocher (2005)](https://pubs.geoscienceworld.org/ssa/bssa/article/95/6/2081/146858).
For details of the method, see [Du et al. (2021)](https://academic.oup.com/gji/article/227/3/1961/6333361).

## Features

- **Direct 3-D inversion** of dispersion travel times without a separate 2-D phase-velocity step.
- **Fast-marching surface-wave ray tracing** on a sphere, with accurate group-velocity rays.
  It runs on geocentric latitudes, and the input stays in geographic coordinates.
- **Analytical 1-D depth kernels** for phase and group velocity (Rayleigh and Love, any mode).
- **Gravity forward matrix** in spherical coordinates using adaptive Gauss–Legendre integration
  ([Li et al., 2011](https://www.sciencedirect.com/science/article/pii/S0926985111000206)).
- **Solvers:** LSMR, nonlinear conjugate gradient, and L-BFGS with Wolfe line search.
- **Regularisation:** smoothing on irregular depth grids, either in grid units or in km.
- **Topographic correction** for surface waves. Gravity is Bouguer, so topography has no effect on it.
- **OpenMP parallel.** The surface-wave solvers are thread safe (no global state), and their
  results do not depend on the number of threads.
- **Pure C++14.** The surface-wave codes from Computer Programs in Seismology / DSurfTomo
  (`surfdisp96`, `slegn96`, `sregn96`, FMST, LSMR) have been ported to C++. The original
  Fortran is kept in [`legacy/`](legacy) for reference.

## Requirements

| Dependency | Version |
|---|---|
| C++ compiler with OpenMP | C++14 (GCC ≥ 5, Clang, Intel) |
| [CMake](https://cmake.org/) | ≥ 3.10 |
| [Eigen](https://libeigen.gitlab.io/) | 5.0.0 recommended (headers only; use ≤ 3.4.0 with GCC ≤ 4.8) |

## Installation

```bash
git clone https://github.com/nqdu/JDSurfG.git
cd JDSurfG
mkdir build && cd build
cmake .. -DCXX=g++ -DEIGEN_INC=/path/to/eigen
make -j4
```

By default the code is optimised for the build machine (`-march=native`, or `-xHost`
with Intel compilers). Add `-DNATIVE=FALSE` to build portable binaries, for example on
a login node whose CPU differs from the compute nodes.

The executables are written to `bin/`:

| Program | Purpose |
|---|---|
| `DSurfTomo` | Direct surface-wave tomography |
| `JointTomo` | Joint inversion of surface waves and gravity |
| `mkmat` | Gravity sensitivity matrix (`gravmat.bin`) |
| `syngrav` | Synthetic gravity anomalies from a model |

### Tests

```bash
cmake .. -DCXX=g++ -DEIGEN_INC=/path/to/eigen -DBUILD_TEST=TRUE
make -j4
OMP_NUM_THREADS=2 ctest --output-on-failure
```

The unit tests in [`test/unit`](test/unit) check the following:
- dispersion curves against analytic solutions;
- group velocities and depth kernels against finite differences;
- ray-tracing travel times against great-circle times;
- LSMR against a dense least-squares solve;
- smoothing and topography interpolation;
- that results agree for different numbers of threads.

They run on every push via [GitHub Actions](.github/workflows/build.yml).

## Quick start

The [`example/`](example) directory contains a complete input set: a model, a
checkerboard model, dispersion data and gravity data.

```bash
cd example
export OMP_NUM_THREADS=8

# 1. surface-wave tomography only
../bin/DSurfTomo DSurfTomo.in surfdataSC.dat MOD MOD.true

# 2. gravity matrix, then joint inversion
../bin/mkmat MOD obsgrav.dat
../bin/JointTomo JSurfG.in surfdataSC.dat obsgrav.dat gravmat.bin MOD None MOD.true
```

The trailing model arguments are optional:
- The **true model** (`MOD.true`) switches on a synthetic test. Leave it out for real data.
- The **gravity reference model** is `None` here. `None` means use the depth average of
  the initial model. To use your own, pass a file instead. Run any program without arguments to print its usage.
Results are written to `results/` (DSurfTomo) or `resultsJ/` (JointTomo). They include
the model and the data residuals at each iteration.

## Documentation

The full [User Manual](doc/UserManual.md) covers:
- input file formats (parameter files, model, dispersion data, gravity data, topography);
- output formats;
- advanced options: empirical relations, random seed, checkpoint restart;
- tips: warnings and L-curve analysis.

Helper scripts are in [`utils/`](utils): checkerboard model generation, L-curve
analysis, converting output to an initial model, and plotting.

## Coordinate conventions

- All inputs are in **geographic** coordinates: latitude/longitude in degrees, depth in km.
- The model grid is regular in latitude and longitude. The depth spacing may vary.
- Make the model slightly larger than the target region for B-spline smoothing:
  one extra node laterally, and one extra node below the deepest target depth.
- Each solver converts to geocentric latitude internally.
- The Earth radius is `EARTH_RADIUS = 6371 km` ([`include/constants.hpp`](include/constants.hpp)).

## Citation

If you use JDSurfG, please cite:

- Du et al. (2021), *Geophysical Journal International*, 227(3), 1961–
  ([link](https://academic.oup.com/gji/article/227/3/1961/6333361))
- Fang et al. (2015), *Geophysical Journal International*, 201(3), 1251–
  ([link](https://academic.oup.com/gji/article/201/3/1251/759155)), for the direct
  surface-wave tomography method

## License

MIT, see [licence.md](licence.md). The legacy Fortran codes in `legacy/` keep the
terms of their original authors (Computer Programs in Seismology, FMST, LSMR).
