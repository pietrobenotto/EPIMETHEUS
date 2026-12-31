---
title: EPIMETHEUS compared with photutils, PSFEx and STPSF
description: PSF tools for JWST and HST images compared: EPIMETHEUS, photutils EPSFBuilder, PSFEx and STPSF (WebbPSF), with their differences and typical uses.
---

# Comparison with photutils, PSFEx and STPSF

| | EPIMETHEUS | photutils `EPSFBuilder` | PSFEx | STPSF (formerly WebbPSF) |
|---|---|---|---|---|
| PSF comes from | stars in your images | stars in your images | stars in your images | optical model |
| Language | Python | Python | C, command line | Python |
| Finds the exposure position angles | yes (HST, JWST) | no | no | – |
| Measures the rotation of each star | yes | no | no | – |
| One ePSF per field from the stars of many fields | yes | no | no | – |
| Viewer to check the stars | yes | no | no | – |
| PSF variation across the field | [by region, manually](faq.md#can-i-get-a-psf-that-varies-across-the-field) | no | yes | yes, across the detector |

## Typical uses

EPIMETHEUS gives the average PSF of a mosaic, and is meant for mosaics with several position angles or few bright stars.

photutils is the simplest choice for a clean list of stars with the same orientation, in an existing photutils workflow. An ePSF made with EPIMETHEUS can also be [used in photutils](outputs.md#psf-photometry-with-photutils).

PSFEx models a PSF that varies smoothly across the field when there are many stars, as in large ground-based surveys.

STPSF does not need stars, and gives the PSF of a single JWST exposure at a given detector position. A simulated PSF does not include the effects of combining exposures into a mosaic unless you reproduce them.

## Test against EPSFBuilder

The [EPIMETHEUS paper](https://doi.org/10.1051/0004-6361/202660382) (Appendix B) compares EPIMETHEUS with `EPSFBuilder` on the same stars, from F200W mosaics of COSMOS, UDS, Abell 2744 and GOODS-S. In that test the `EPSFBuilder` ePSF had wings that were too faint between 10 and 20 pixels from the centre, and larger residuals in the core. Building the ePSF at the position angle of each mosaic also gave better wings than stacking all stars without considering their rotation.

The result depends on the star sample and on the settings.
