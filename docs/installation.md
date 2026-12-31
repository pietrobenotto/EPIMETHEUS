---
description: How to install EPIMETHEUS, the Python package for building effective PSFs, and its only external requirement, SExtractor, on Linux and macOS.
---

# Installation

EPIMETHEUS needs Python 3.10 or later and [SExtractor](https://github.com/astromatic/sextractor), which it uses to detect the sources.

## 1. Install SExtractor

=== "Conda"

    ```bash
    conda install -c conda-forge astromatic-source-extractor
    ```

=== "Ubuntu / Debian"

    ```bash
    sudo apt-get install sextractor
    ```

=== "macOS (Homebrew)"

    ```bash
    brew install sextractor
    ```

## 2. Install EPIMETHEUS

```bash
pip install epimetheus-psf
```

The package is called `epimetheus-psf` on PyPI, but it is imported as `epimetheus`.

To get the latest version from GitHub instead:

```bash
git clone https://github.com/pietrobenotto/EPIMETHEUS.git
cd EPIMETHEUS
pip install .
```

## 3. Test

```python
import epimetheus as epi
```

On import, EPIMETHEUS looks for `sex`, `sextractor` or `source-extractor` and prints what it finds:

```text
SExtractor found: /usr/bin/source-extractor (Source Extractor version 2.25.0 (2018-02-08))
```

If SExtractor is installed somewhere unusual, give its path to the star selector with `epi.StarSelector(..., sexpath="/path/to/sex")`.

The package works in notebooks and scripts. The [star viewer](tutorials/mosaics.md#7-check-the-stars-by-eye) uses buttons in Jupyter and a Matplotlib window in scripts.
