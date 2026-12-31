---
title: EPIMETHEUS - build PSFs from JWST and HST mosaics in Python
description: EPIMETHEUS is an open-source Python package that builds effective PSFs (ePSFs) from JWST, HST and other astronomical images and mosaics, accounting for exposures taken at different position angles. Ready-to-use HST and NIRCam ePSFs and PSF-matching kernels are included.
---

# EPIMETHEUS

**EPIMETHEUS is a Python package that measures the effective point spread function (ePSF) of astronomical images directly from their stars.** It covers the whole job, from finding stars to writing the final PSF to a FITS file. It is designed for mosaics, where exposures taken at different position angles are combined and the PSF is hard to measure, and it works equally well on single images.

It was developed for JWST and HST, and can be used with other telescopes.

![Effective PSFs of HST and JWST NIRCam filters measured with EPIMETHEUS](assets/images/hst-jwst-epsf-gallery.png)
*Some of the HST and JWST/NIRCam ePSFs released with the package, in the orientation they have on the detector.*

```bash
pip install epimetheus-psf
```

[Get started](quickstart.md){ .md-button .md-button--primary }
[Download HST and JWST ePSFs](released-epsfs.md){ .md-button }
[Download PSF-matching kernels](psf-matching-kernels.md){ .md-button }

## What do you need?

| I want to… | Go to |
|---|---|
| use a ready-made PSF for a JWST/NIRCam or HST filter | [HST and JWST ePSFs](released-epsfs.md) |
| match the PSF of JWST and HST images | [PSF-matching kernels](psf-matching-kernels.md) |
| build a PSF from a JWST or HST mosaic | [Mosaic tutorial](tutorials/mosaics.md) |
| build a PSF from one image, without rotations | [Single-image tutorial](tutorials/single-image.md) |
| understand the method | [How it works](guide/how-it-works.md) |
| decide between EPIMETHEUS and another PSF tool | [Comparison](guide/comparison.md) |

## Why EPIMETHEUS?

- **It handles position angles.** The package finds the most common orientation of the exposures in a mosaic, measures the rotation of each star from its diffraction spikes, and discards or re-aligns the stars that do not match.
- **It combines several images.** When one field has too few bright, unsaturated stars, you can use the stars of many fields together and still get one ePSF per field, each with the right orientation.
- **It interpolates once.** Shift, rotation and resampling are applied in a single step from the original cutout to the final stack, which limits the blurring caused by repeated transformations.
- **You control the star sample.** Stars are selected on a flux ratio–magnitude diagram, filtered by rotation, and then checked by eye in an interactive viewer.
- **It tells you how good the result is.** Every star is fitted with the final ePSF to give the quality-of-fit and sharpness statistics.

## Reference

EPIMETHEUS is described in [Benotto, Vulcani & Altomonte (2026), A&A, 714, A511](https://doi.org/10.1051/0004-6361/202660382) ([arXiv:2609.26879](https://arxiv.org/abs/2609.26879)). If the package or the released ePSFs are useful for your work, please [cite the paper](citation.md).

EPIMETHEUS is free software, released under the [GPL v3.0 licence](https://github.com/pietrobenotto/EPIMETHEUS/blob/main/LICENSE).

Questions and bug reports are welcome on [GitHub](https://github.com/pietrobenotto/EPIMETHEUS/issues) or by email at pietro.benotto@inaf.it.
