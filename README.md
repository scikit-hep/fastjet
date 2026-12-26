<img src="https://raw.githubusercontent.com/scikit-hep/fastjet/main/docs/logo.svg">

[![Actions Status][actions-badge]][actions-link]
[![Documentation Status][rtd-badge]][rtd-link]
[![PyPI version][pypi-version]][pypi-link]
[![Conda-Forge][conda-badge]][conda-link]

[![PyPI platforms][pypi-platforms]][pypi-link]
[![GitHub Discussion][github-discussions-badge]][github-discussions-link]
[![Scikit-HEP][sk-badge]](https://scikit-hep.org/)
[![DOI][zenodo-badge]][zenodo-link]



[actions-badge]:            https://github.com/scikit-hep/fastjet/actions/workflows/ci.yml/badge.svg?branch=main
[actions-link]:             https://github.com/scikit-hep/fastjet/actions/workflows/ci.yml
[conda-badge]:              https://img.shields.io/conda/vn/conda-forge/fastjet
[conda-link]:               https://github.com/conda-forge/fastjet-feedstock
[github-discussions-badge]: https://img.shields.io/static/v1?label=Discussions&message=Ask&color=blue&logo=github
[github-discussions-link]:  https://github.com/scikit-hep/fastjet/discussions
[pypi-link]:                https://pypi.org/project/fastjet/
[pypi-platforms]:           https://img.shields.io/pypi/pyversions/fastjet
[pypi-version]:             https://badge.fury.io/py/fastjet.svg
[rtd-badge]:                https://readthedocs.org/projects/fastjet/badge/?version=latest
[rtd-link]:                 https://fastjet.readthedocs.io/en/latest/?badge=latest
[sk-badge]:                 https://scikit-hep.org/assets/images/Scikit--HEP-Project-blue.svg
[zenodo-badge]:             https://zenodo.org/badge/DOI/10.5281/zenodo.7254447.svg
[zenodo-link]:              https://doi.org/10.5281/zenodo.7254447

Official FastJet bindings to Python and Awkward Array.

Main features of Fastjet:
  * Contains Vectorized, Out-of-core Vectorized (dask), as well as Non-Vectorized interface for Fastjet.
  * Compiled against the complete Fastjet library in C++.
  * Has Awkward Array, Vector, and optionally Dask as dependencies.
  * Provides the functionality to cluster multiple events at a time.
  * Input data can be in any coordinate system.
  * Computes jet substructure from fastjet-contrib (N-subjettiness, energy correlation functions and SoftDrop grooming) on Awkward Arrays of jets, with `fastjet.contrib`.

# Installation
The package can be installed from PyPI using the following command:
``` bash
python -m pip install fastjet
```
# Tutorial

For a tutorial please look at the tutorial section of readthedocs page of this package.

<br>
<p align = "center">
<a href = "https://fastjet.readthedocs.io">
<img src = "https://img.shields.io/badge/read-documentation-blue" width="300" height="50">
</a>
</p>
<br>

# Installation For Developers
Clone this repository recursively to get the dependencies.

```
git clone --recursive https://github.com/scikit-hep/fastjet.git
```

## Build dependencies

There are still external build-time dependencies for the C++ components of `fastjet` that need to be installed on the build machine.
To install the build-time dependencies run the following installation commands for your respective operating system:

### Debian/Ubuntu

``` bash
sudo apt-get update && sudo apt-get install -y libboost-dev libmpfr-dev libgmp-dev swig autoconf libtool
```

## Build and install

Then you can build it using the following command:
``` bash
python -m pip install '.[test]'
```

On non-free-threaded CPython >= 3.12 this builds a limited-API (abi3) module, which needs SWIG >= 4.3; Ubuntu 24.04's apt ships SWIG 4.2.
With an older SWIG, build a version-specific module instead:
``` bash
python -m pip install '.[test]' -Cwheel.py-api=
```
