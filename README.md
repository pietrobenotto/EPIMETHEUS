# EPIMETHEUS

[![Python Version](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-GPL--3.0-green)](LICENSE)
[![PyPI](https://img.shields.io/pypi/v/epimetheus-psf)](https://pypi.org/project/epimetheus-psf/)
[![Documentation](https://img.shields.io/badge/docs-online-purple)](https://pietrobenotto.github.io/EPIMETHEUS/)
[![Paper](https://img.shields.io/badge/A%26A-714%2C%20A511-orange)](https://doi.org/10.1051/0004-6361/202660382)

*Effective PSF Inferred from Mosaics using an Estimation Technique for Heterogeneous Exposures to get a Unique PSF across the Sensor field*

EPIMETHEUS is a Python package that builds effective point spread functions (ePSFs) from the stars in astronomical images. It is designed for JWST and HST mosaics that combine exposures with different position angles, and it also works on single images and with other telescopes.

**Documentation: https://pietrobenotto.github.io/EPIMETHEUS/**

![HST and JWST ePSFs measured with EPIMETHEUS](https://raw.githubusercontent.com/pietrobenotto/EPIMETHEUS/main/docs/assets/images/hst-jwst-epsf-gallery.png)

For any information or help in using the software, please contact pietro.benotto@inaf.it

## Features

- Extraction: Source extraction and star selection in one or multiple images
- Rotation: Possibility to automatically retrieve the most common orientation of the exposures composing a mosaic
- Selection: Both automatic star selection based on their rotation and a graphical tool for manual selection.
- Stacking: ePSF generation using iterative alignment, MAD rejection algorithm, and providing ePSFs with different orientations

Each star is manipulated only once from the initial cutout to the final ePSF to minimise the blurring effect of multiple image transformations.

## Installation

### Prerequisites

This package requires [SExtractor](https://github.com/astromatic/sextractor) to be installed on your system. The easiest way to install it is via Conda:

```bash
conda install -c conda-forge astromatic-source-extractor
```

### Installing the Package

Install using pip:

```bash
pip install epimetheus-psf
```

Or by cloning the github repo [github-epimetheus](https://github.com/pietrobenotto/EPIMETHEUS) and then installing using

```bash
pip install .
```

## Quick Start

```python
import epimetheus as epi
```

- [Quick start](https://pietrobenotto.github.io/EPIMETHEUS/quickstart/): from an image to its ePSF, step by step
- [Mosaic tutorial](https://pietrobenotto.github.io/EPIMETHEUS/tutorials/mosaics/): several mosaics with different position angles
- [Single-image tutorial](https://pietrobenotto.github.io/EPIMETHEUS/tutorials/single-image/): one JWST exposure of a crowded field

The complete notebooks of the two tutorials are in the [examples folder](https://github.com/pietrobenotto/EPIMETHEUS/tree/release/examples).

## HST and JWST ePSFs release

In the [ePSFs folder](https://github.com/pietrobenotto/EPIMETHEUS/tree/release/ePSFs), we release ePSFs for 16 HST filters and 22 JWST/NIRCam filters (all the wide and medium ones, plus F164N and F187N). We computed the ePSF using the data from the COSMOS, UDS, GOODS-S and Abell 2744 fields simultaneously on 40 mas pixel mosaics produced with grizli, as the ones available on the [DJA](https://dawn-cph.github.io/dja/imaging/v7/). We also included MACS0416 and A370 40 mas/px ePSFs from [CANUCS](https://niriss.github.io/data_release1.html). See the [list of filters and fields](https://pietrobenotto.github.io/EPIMETHEUS/released-epsfs/).

## PSF-matching kernels for HST and JWST

Convolution kernels that match HST and JWST/NIRCam images to the PSF of F480M (and F090W and F115W also to F200W), computed from these ePSFs. Download all the kernels of a field:
[COSMOS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_COSMOS.zip) · [UDS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_UDS.zip) · [GOODS-S](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_GS.zip) · [Abell 2744](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_A2744.zip) · [MACS0416](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_MACS0416.zip) · [Abell 370](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_A370.zip) · [Sensor frame](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_angle_0.zip)

See [how to use them and the single files](https://pietrobenotto.github.io/EPIMETHEUS/psf-matching-kernels/).

## License

This project is licensed under the [GNU General Public License v3.0](LICENSE). It includes a copy of [sewpy](https://github.com/megalut/sewpy), a Python wrapper for SExtractor, also distributed under the GPL v3.0.

## Citation

If you use this package or the released ePSFs in your research, please cite:

```bibtex
@ARTICLE{2026A&A...714A.511B,
       author = {{Benotto}, Pietro and {Vulcani}, Benedetta and {Altomonte}, Vittoria},
        title = "{EPIMETHEUS: Effective point spread function inferred from mosaics}",
      journal = {\aap},
     keywords = {techniques: image processing, techniques: photometric},
         year = 2026,
        month = oct,
       volume = {714},
          eid = {A511},
        pages = {A511},
          doi = {10.1051/0004-6361/202660382},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2026A&A...714A.511B},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```
