---
title: EPIMETHEUS compared with photutils, PSFEx and STPSF
description: Which PSF tool should you use for JWST and HST images? A comparison of EPIMETHEUS, photutils EPSFBuilder, PSFEx and STPSF (WebbPSF), with their strengths and limits.
---

# Comparison with other PSF tools

Several good tools can give you a PSF. The right one depends on your data.

| | EPIMETHEUS | photutils `EPSFBuilder` | PSFEx | STPSF (formerly WebbPSF) |
|---|---|---|---|---|
| PSF comes from | stars in your images | stars in your images | stars in your images | optical model |
| Language | Python | Python | C, command line | Python |
| Finds the exposure position angles | yes (HST, JWST) | no | no | – |
| Measures the rotation of each star | yes | no | no | – |
| One ePSF per field from the stars of many fields | yes | no | no | – |
| Tool for checking stars by eye | yes | no | no | – |
| PSF variation across the field | [by region, manually](faq.md#can-i-get-a-psf-that-varies-across-the-field) | no | yes | yes, across the detector |

## Which one should I use?

**Use EPIMETHEUS** if you need the average PSF of a mosaic, especially if it combines several position angles or has few bright stars; or if you want to control which stars are used.

**Use photutils** if you already have a clean list of stars with the same orientation and want a PSF inside an existing photutils workflow. An ePSF made with EPIMETHEUS can also be [used in photutils](outputs.md#psf-photometry-with-photutils).

**Use PSFEx** if you have many stars and need a PSF that varies smoothly across the field, for example in large ground-based surveys.

**Use STPSF** if there are no suitable stars, or if you need the PSF of a single JWST exposure at a given detector position. A simulated PSF does not include the effects of combining exposures into a mosaic unless you reproduce them.

## A direct test

The [EPIMETHEUS paper](https://doi.org/10.1051/0004-6361/202660382) (Appendix B) compares EPIMETHEUS with `EPSFBuilder` on the same stars, from F200W mosaics of COSMOS, UDS, Abell 2744 and GOODS-S. In that test the `EPSFBuilder` ePSF had wings that were too faint between 10 and 20 pixels from the centre, and larger residuals in the core. Building the ePSF at the position angle of each mosaic also gave better wings than stacking all stars without considering their rotation.

This is one test on one type of data, and results depend on the star sample and settings. For your own images, compare the residuals of the fitted stars.
