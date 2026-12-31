---
title: PSF questions and troubleshooting
description: Answers to common questions about measuring PSFs from JWST and HST images with EPIMETHEUS, such as how many stars are needed, saturated stars, field-dependent PSFs, and common errors.
---

# FAQ and troubleshooting

## About the PSF

### How many stars do I need?

A few tens of good stars are generally enough. The exact number depends on how bright and isolated they are. If your field has fewer, combine several fields observed with the same filter, as in the [mosaic tutorial](../tutorials/mosaics.md).

### Can I use saturated stars?

No. Exclude them with `mag_bright_limit` in `select_stars`. On the diagnostic plot, saturated stars leave the horizontal sequence at the bright end. Exclude also the stars just below saturation: see how to choose [`mag_bright_limit`](parameters.md#star-selection).

### Which file should I use, the native or the finely sampled one?

Use the native one when your software works at the pixel scale of the image and does not accept oversampled PSFs. Use the finely sampled one when it does, because it describes sub-pixel positions much better.

### Can I use it with telescopes other than JWST and HST?

Yes. The automatic search of the position angles works only for HST and JWST data in MAST, so set the angle by hand, or skip the rotation if all stars have the same orientation. The default apertures and SExtractor settings are chosen for space telescopes. For ground-based images, increase `apertures`, and set `SEEING_FWHM` in `config_overrides`.

### Can I get a PSF that varies across the field?

Not automatically yet. You can build one ePSF per region, using only the stars inside it. Do this after the visual check:

```python
x_min, x_max, y_min, y_max = 0, 4000, 0, 4000  # image pixels

for star in cutouts.stars:
    if not (x_min < star.x < x_max and y_min < star.y < y_max):
        star.mask = True

builder = epi.EPIBuilder(cutouts, norm_radius=1.0)
```

Do not call `cutouts.save_catalogue()` afterwards, or the stars outside the region will stay excluded in the next run.

### Can I use only an error map in inverse-variance units?

Yes, with `variance_type="weight"`. The error map can also be a variance (`"var"`) or a standard deviation (`"rms"`), and must be aligned with the science image. Without it, EPIMETHEUS estimates the noise from the background of each cutout, which is less accurate.

### Can I get the native ePSF by binning the finely sampled one?

No. The ePSF already includes the response of the pixel, so summing blocks of pixels would apply it twice and give a PSF that is too broad. *Sample* it at the pixel centres instead. EPIMETHEUS already saves this version; for other cases use `epimetheus.builder.epsf_to_native_grid`.

### I see a ghost or an excess of light in the wings

It is usually a neighbouring source that was not completely masked. Use `rejection_mode="mad"` (the default) with a lower `k_sigma`, such as 2.5. If it remains, one of the stars is probably a galaxy with a bright nucleus: check the stars again.

## Running the code

### Can I skip the visual check?

You can approve all the remaining stars from the code:

```python
for i in cutouts.unknown_stars():
    cutouts.stars[i].is_valid = 1
```

We recommend looking at the stars whenever possible. A few blended stars can affect the wings of the ePSF.

### `No valid stars for refinement`

No star has been approved. Run the [viewer](../quickstart.md#4-check-the-stars-by-eye) and finish the review before calling `refine_shifts`. If you did that, `cutouts.get_invalid_stars()` tells you why each star was rejected. When most of them have a bad rotation, check the [spike settings](parameters.md#spike-settings-for-jwst-and-hst) and the position angle.

### `No stars to review`

All stars already have a decision, read from a previous run in `./epi/epsf_cat/<name>.cat`. This is normal when you repeat a run. To start again, use another `name` in `StarCutouts` or delete that file. To see again only the stars left out with **Finish**, use `check_again_faintest_and_masked_stars=True`.

### I changed the settings but the catalogue is the same

SExtractor results are saved and reused. Run `run_sextractor(force_rerun=True)`. For the position angles, use `query_pa(..., force_recomputation=True)`.

### `unexpected keyword argument 'smoothing'`

This option was replaced by `frequency_limit`, which adapts to the FWHM and is on by default. Remove `smoothing` from your code.

### `UnboundLocalError` in `query_pa`

This happens in version 0.9.0 and earlier when `is_niriss` is not given. Update with `pip install --upgrade epimetheus-psf`.

### `Header keyword 'BUNIT' not found`

EPIMETHEUS needs the units of the image to compute magnitudes. If the header has no `BUNIT`, provide an Astropy unit:

```python
from astropy import units as u

image = epi.Image("science.fits", bunit=u.MJy / u.sr)
```

For images in erg/s/cm²/Å the wavelength is also needed. It is read from `PHOTPLAM` if present; otherwise set `wavelength`, in ångström.

### `final_resolution must be an integer multiple of each image resolution`

The pixel scales of the images must be multiples of each other, such as 0.02″ and 0.04″. Resample one of the images, or process them separately.

### `SExtractor is required but not found`

See [Installation](../installation.md#1-install-sextractor).

### How do I match the PSF of HST and JWST images?

Convolve each image with a kernel that takes its PSF to that of the reddest filter. The [PSF-matching kernels](../psf-matching-kernels.md) for HST and NIRCam filters are ready to download for six fields. For other images, see [PSF matching](outputs.md#psf-matching).

## Something else?

Open an [issue on GitHub](https://github.com/pietrobenotto/EPIMETHEUS/issues) or write to pietro.benotto@inaf.it.
