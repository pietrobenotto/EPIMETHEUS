---
description: Recommended EPIMETHEUS settings for JWST NIRCam and HST filters, including the number, angle and radius of the diffraction spikes, star selection, cutout size and oversampling.
---

# Choosing parameters

The defaults are a good starting point. These are the parameters most worth checking.

## Star selection

| Parameter | How to choose it |
|---|---|
| `apertures` | Diameters in arcsec. `[0.16, 0.32]` works well for HST and JWST. Use larger ones for a broader PSF. |
| `expected_ratio` | The height of the horizontal sequence of stars in the diagnostic plot. |
| `ratio_tolerance` | Just wide enough to contain the sequence, typically 0.03–0.05. |
| `mag_bright_limit` | Fainter than the magnitude where saturation starts and the sequence bends. |
| `mag_limit` | Brighter than the magnitude where stars and galaxies start to mix. |

SExtractor settings can be changed with `config_overrides`, for example `config_overrides={"DETECT_THRESH": 5}`. Then use `run_sextractor(force_rerun=True)`.

## Spike settings for JWST and HST

These values for `compute_rotation` are a good starting point for NIRCam and HST. Always [test them on a bright star](../tutorials/mosaics.md#5-test-the-rotation-on-one-star) first.

**JWST/NIRCam** – `order_fft=6`, `angle_tolerance=2`

| Filters | `angle_of_one_spike` | `r_min`–`r_max` (arcsec) |
|---|---|---|
| F070W | 90 | 0.4–1.2 |
| F090W | 90 | 0.6–2.0 |
| F115W | 0 | 0.15–0.5 |
| F140M, F150W, F162M, F182M, F200W, F210M | 0 | 0.2–0.8 |
| F250M, F277W, F300M, F335M, F356W, F360M, F410M, F430M | 0 | 0.3–1.0 |
| F444W, F460M, F480M | 0 | 0.4–1.2 |

**HST** – `order_fft=4`, `angle_tolerance=4`

| Camera and filters | `angle_of_one_spike` | `r_min`–`r_max` (arcsec) |
|---|---|---|
| ACS: F435W, F475W, F606W, F625W, F775W, F814W, F850LP | −2.74 | 0.6–2.0 |
| WFC3/UVIS: F225W, F275W, F336W, F350LP | 41.1 | 0.6–2.0 |
| WFC3/IR: F105W, F110W, F125W | 41.1 | 0.6–2.0 |
| WFC3/IR: F140W, F160W | 41.1 | 1.0–2.5 |

For **another telescope**, `order_fft` is the number of evenly spaced spikes and `angle_of_one_spike` is the angle of one of them on the detector.

A smaller `angle_tolerance` gives sharper spikes but leaves fewer stars. Values below 1° are not recommended, because they are comparable to the measurement error.

## Cutouts and sampling

| Parameter | How to choose it |
|---|---|
| `cutout_shape` | In image pixels. It must include empty sky, and be at least √2 times `output_shape` if stars are rotated. |
| `output_shape` | In image pixels. Both shapes should be odd, so that the star is centred on a pixel. |
| `upsample_factor` | How many times smaller the ePSF pixels are. 3 is a good choice. Higher values need more stars with different sub-pixel positions. |

## Building the ePSF

| Parameter | How to choose it |
|---|---|
| `norm_radius` | Radius in arcsec for the first flux normalisation. Use about 1″ in sparse fields and less (0.1″) in crowded ones. |
| `pixfrac` | Size of the drizzle drop, in image pixels. Smaller is sharper but needs more stars. |
| `rejection_mode` | `"mad"` is robust and works for small samples. `"weighted"` uses the noise; `"none"` turns rejection off. |
| `k_sigma` | Lower values reject more pixels. Typical values are 3–5. |
| `convergence_threshold` | In pixels. 1–2 × 10⁻³ is enough in most cases. |
| `smoothing` | `"full"` smooths everything, `"wings"` leaves the core unchanged, `"none"` turns it off. If the FWHM is below about 3.5 ePSF pixels, prefer `"wings"`. |
| `fine_rotation` | `True` aligns every star using its own measured rotation. Useful when few stars share the same orientation, but it can introduce a bias when the angles are uncertain. |
