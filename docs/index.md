---
title: EPIMETHEUS - build PSFs from JWST and HST mosaics in Python
description: EPIMETHEUS is an open-source Python package that builds effective PSFs (ePSFs) from the stars in JWST, HST and other astronomical images and mosaics, accounting for exposures at different position angles. HST and NIRCam ePSFs and PSF-matching kernels are available for download.
---

# EPIMETHEUS: effective PSFs from JWST and HST mosaics

EPIMETHEUS is a Python package that builds the effective point spread function (ePSF) of an astronomical image from the stars it contains. It is written for mosaics, where exposures with different position angles overlap and the diffraction spikes of the stars do not all point in the same direction. It also works on single exposures, and with telescopes other than JWST and HST.

```bash
pip install epimetheus-psf
```

![Effective PSFs of HST and JWST NIRCam filters measured with EPIMETHEUS](assets/images/hst-jwst-epsf-gallery.png)
*Some of the released HST and JWST/NIRCam ePSFs, in the detector frame. Pixels of 0.04″, asinh scale.*

## PSFs and kernels to download

- [ePSFs](released-epsfs.md) of 22 JWST/NIRCam and 16 HST filters, in COSMOS, UDS, GOODS-S, Abell 2744, MACS0416 and Abell 370.
- [PSF-matching kernels](psf-matching-kernels.md) from the same filters to F480M, and from F090W and F115W to F200W.

They are FITS files and do not require the package.

## The package

The position angles of the exposures are retrieved from the grizli database of HST and JWST observations, and the rotation of each star is measured from its diffraction spikes. Stars with a different orientation are discarded or re-aligned. If a field has few bright, unsaturated stars, those of several fields can be combined, still with one ePSF per field at its own position angle.

Shift, rotation and resampling are applied in one interpolation, from the original cutout to the final stack. Stars are selected in the flux ratio–magnitude diagram and checked by eye in a viewer. All of them are then fitted with the ePSF, to measure the quality of the fit and the sharpness.

Start from the [quick start](quickstart.md), or from the tutorials on [JWST mosaics](tutorials/mosaics.md) and on a [single exposure](tutorials/single-image.md). The [method](guide/how-it-works.md) page summarises the algorithm.

## Citation

If you use the package, the ePSFs or the kernels, please cite [Benotto, Vulcani & Altomonte 2026, A&A, 714, A511](https://doi.org/10.1051/0004-6361/202660382) ([arXiv:2609.26879](https://arxiv.org/abs/2609.26879), [BibTeX](citation.md)).

## Contact

Bugs and questions: [GitHub issues](https://github.com/pietrobenotto/EPIMETHEUS/issues) or pietro.benotto@inaf.it. The code is distributed under the [GPL v3.0](https://github.com/pietrobenotto/EPIMETHEUS/blob/main/LICENSE).
