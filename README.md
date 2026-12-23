# Ariadne Set
[![Format](https://github.com/ariadne-cps/set/actions/workflows/format.yml/badge.svg)](https://github.com/ariadne-cps/set/actions/workflows/format.yml)
[![macOS Status](https://github.com/ariadne-cps/set/actions/workflows/macos.yml/badge.svg)](https://github.com/ariadne-cps/set/actions/workflows/macos.yml)
[![Ubuntu Status](https://github.com/ariadne-cps/set/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/ariadne-cps/set/actions/workflows/ubuntu.yml)
[![Windows Status](https://github.com/ariadne-cps/set/actions/workflows/win.yml/badge.svg)](https://github.com/ariadne-cps/set/actions/workflows/win.yml)
[![Sanitizers Status](https://github.com/ariadne-cps/set/actions/workflows/sanitizers.yml/badge.svg)](https://github.com/ariadne-cps/set/actions/workflows/sanitizers.yml)
[![Coverage Status](https://github.com/ariadne-cps/set/actions/workflows/coverage.yml/badge.svg)](https://github.com/ariadne-cps/set/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/ariadne-cps/set/branch/main/graph/badge.svg)](https://codecov.io/gh/ariadne-cps/set)

Ariadne Set is the standalone C++20 set-representation layer of Ariadne. It implements constrained and validated image sets, affine constrained image sets, curves and interpolated curves, and list sets.
Although independently maintained and usable, this repository is also part of the [Ariadne repository structure](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md).

## Layout

- Public headers: `include/set/`, with umbrella header `include/ariadne-set.hpp`.
- C++ implementations: `src/`.
- C++ tests: `tests/`.
- Python binding, tests and tutorial: `python/bindings/`, `python/tests/` and `tutorial/`.
- Standalone installed C++ example: `tutorial/`.

## Dependencies

Set uses three Git submodules:

- [ariadne-cps/build](https://github.com/ariadne-cps/build) (`ss/cfg`): shared CMake build infrastructure.
- [ariadne-cps/linear-programming](https://github.com/ariadne-cps/linear-programming) (`ss/lin`): linear simplex and interior-point solvers.
- [ariadne-cps/constraint-solving](https://github.com/ariadne-cps/constraint-solving) (`ss/csl`): validated constraint solving and nonlinear feasibility.

Linear Programming and Constraint Solving also provide Algebra, Function, Geometry, and other lower dependencies transitively. Both are built and linked by CMake.

## Build

```bash
git clone --recurse-submodules https://github.com/ariadne-cps/set.git
cd set
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build --parallel --target tests
ctest --test-dir build --output-on-failure
```

For installation and Python bindings:

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release --parallel --target ariadne-set bindings
cmake --install build-release --prefix /path/to/install
```

## Python bindings

With Python 3.11 or newer and a matching development environment, the build contributes the Set bindings to the `pyariadne` extension via the lower Constraint Solving, Nonlinear Programming, Function and Geometry modules. The extension installs under the chosen prefix.

## Convex geometry benchmarks

See [native convex geometry benchmarks](doc/convex_geometry_benchmarks.md) for the standalone CSV benchmark of zonotopes, lazy support sets and H/V representations.

## Contribution guidelines

Please contact the developer: Luca Geretti <luca.geretti@univr.it>.

