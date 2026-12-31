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
| `mag_bright_limit` | Fainter than the magnitude where saturation starts and the sequence bends. Stars close to saturation, where the detector is no longer linear, must be excluded too: they change the core of the ePSF. To find the limit, plot the sharpness `C` of the stars [against magnitude](outputs.md#is-my-epsf-good) and keep the range where it is constant. |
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
| F140M, F150W, F162M, F164N, F182M, F187N, F200W, F210M | 0 | 0.2–0.8 |
| F250M, F277W, F300M, F335M, F356W, F360M, F410M, F430M | 0 | 0.3–1.0 |
| F444W, F460M, F480M | 0 | 0.4–1.2 |

**HST** – `order_fft=4`, `angle_tolerance=4`

| Camera and filters | `angle_of_one_spike` | `r_min`–`r_max` (arcsec) |
|---|---|---|
| ACS: F435W, F475W, F606W, F625W, F775W, F814W, F850LP | −2.74 | 0.6–2.0 |
| WFC3/UVIS: F225W, F275W, F336W, F350LP | 41.1 | 0.6–2.0 |
| WFC3/IR: F105W, F110W, F125W | 45.3 | 0.6–2.0 |
| WFC3/IR: F140W, F160W | 45.3 | 1.0–2.5 |

For **another telescope**, `order_fft` is the number of evenly spaced spikes and `angle_of_one_spike` is the angle of one of them on the detector.

A smaller `angle_tolerance` gives sharper spikes but leaves fewer stars. Values below 1° are not recommended, because they are comparable to the measurement error. If most stars are rejected, [check the position angle](../tutorials/mosaics.md#6-process-all-the-stars) before raising the tolerance.

## Cutouts and sampling

| Parameter | How to choose it |
|---|---|
| `cutout_shape` | In image pixels. It must include empty sky, and be at least √2 times `output_shape` if stars are rotated. |
| `output_shape` | In image pixels. Both shapes should be odd, so that the star is centred on a pixel. |
| `upsample_factor` | How many times smaller the ePSF pixels are. 3 is a good choice. Higher values need more stars with different sub-pixel positions. If you combine mosaics with different pixel scales, it must fit all of them: for example 4 for 0.02″ and 0.04″. |

## Building the ePSF

The default values work well for most HST and JWST filters.

| Parameter | How to choose it |
|---|---|
| `norm_radius` | Radius in arcsec for the first flux normalisation. Use about 1″ in sparse fields and less (0.1″) in crowded ones. |
| `kernel` | Shape of the drizzle drop. The default is `"square"`; `"gaussian"` can leave gaps when there are few stars. |
| `pixfrac` | Size of the drizzle drop, in image pixels. The default is 0.75. Use 1 with fewer than about 10 stars. |
| `rejection_mode` | `"mad"` (default) is robust and works for small samples. With `"weighted"` (standard deviation) a bright neighbour raises the threshold, and its halo is not rejected. `"none"` turns rejection off. |
| `k_sigma` | Threshold of the rejection, 3 by default. Lower values reject more pixels. Use 2.5 if light of neighbouring sources is still visible in the wings. |
| `maxiters_rejection` | Maximum number of rejection passes, 10 by default. It stops earlier when nothing more is rejected. |
| `convergence_threshold` | In pixels. 1–2 × 10⁻³ is enough in most cases. |
| `frequency_limit` | Smoothing of the ePSF: frequencies above this value divided by the FWHM are removed, because the PSF cannot have them. It adapts to any filter and pixel scale. The default, 1, removes noise and artifacts without broadening the core; 0.8 already broadens it. `None` turns it off. |
| `psf_scatter` | How much the PSFs of single stars differ, as a fraction (default 0.05). With 0 the few brightest stars decide the core alone. |
| `model_error_fraction` | Difference between a star and the ePSF, as a fraction of the ePSF, that is not rejected as an outlier. The default is 0.5; small values reject good core pixels. |
| `fine_rotation` | `True` aligns every star using its own measured rotation. Useful when few stars share the same orientation, but it can introduce a bias when the angles are uncertain. |
