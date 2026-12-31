---
description: Build an effective PSF from a FITS image in Python with EPIMETHEUS. A complete, commented example from star selection to the final ePSF file.
---

# Quick start

This example builds an ePSF from one image in which all stars have the same orientation. Mosaics of exposures with different position angles need a few more steps, described in the [mosaic tutorial](tutorials/mosaics.md). The input is a FITS image and, preferably, its error map.

## 1. Load the image

```python
import numpy as np
import epimetheus as epi

image = epi.Image(
    image_path="science.fits",
    variance_path="rms.fits",
    variance_type="rms",      # "rms", "var" or "weight" (inverse variance)
)
images = epi.ImagesCollection([image], ["my_field"])
print(images)
```

The AB zero point and pixel scale are read from the header. If your file has several extensions, choose them with `image_ext="SCI"` and `variance_ext="ERR"`.

## 2. Select the stars

```python
selector = epi.StarSelector(
    image=images["my_field"],
    apertures=np.array([0.16, 0.32]),   # diameters in arcsec
    star_cat_filename="F200W_my_field",
)
selector.run_sextractor()
selector.plot_diagnostic(mag_lim=28)
```

The plot shows the ratio of the fluxes in the two apertures against magnitude. Stars have a constant ratio and form a horizontal sequence. Select the sources around it:

```python
selector.select_stars(
    expected_ratio=0.80,      # height of the sequence in the plot
    ratio_tolerance=0.03,
    mag_limit=25.0,           # faint limit
    mag_bright_limit=20.0,    # bright limit, to avoid saturated stars
)
selector.plot_diagnostic(mag_lim=28)

catalogue = epi.MergedCatalogue({"my_field": selector.save_star_catalogue()})
```

![Selecting stars from the aperture flux ratio versus magnitude diagram](assets/images/star-selection-flux-ratio-magnitude.png#only-light){ width="430" }
![Selecting stars from the aperture flux ratio versus magnitude diagram](assets/images/star-selection-flux-ratio-magnitude-dark.png#only-dark){ width="430" }

## 3. Cut out and align the stars

```python
cutouts = epi.StarCutouts(
    catalogue,
    images,
    name="F200W",
    cutout_shape=(205, 205),  # image pixels
    upsample_factor=3,        # the ePSF will have pixels 3 times smaller
)
cutouts.extract_all_cutouts()
cutouts.subtract_background_all()

for i in range(len(cutouts.stars)):
    cutouts.compute_shift_gaussian(i)
    cutouts.align_and_rotate_star(i)
    cutouts.normalize_star(i, norm_radius=1.0)   # arcsec
```

## 4. Check the stars by eye

```python
reviewer = epi.StarReviewer(cutouts)
reviewer.run()
```

Mark each star as Good or Bad. They are shown from the brightest to the faintest; **Finish** leaves out the remaining ones. A few tens of good stars are generally enough.

Only the stars marked as Good are used, so in a notebook finish the review before running the next cell. The review can also be [skipped](guide/faq.md#can-i-skip-the-visual-check).

## 5. Build the ePSF

```python
builder = epi.EPIBuilder(cutouts, norm_radius=1.0)
builder.refine_shifts(n_iterations=12, convergence_threshold=2e-3)
builder.plot_convergence_results()

epsfs = builder.build_multi_angle_epsf(output_shape=(101, 101))
epsf = epsfs["angle_0"]
```

`epsf` is a NumPy array that sums to 1. Two FITS files are also written in `./epi/output_psf/`:

- `F200W_angle_0.fits`, with the pixel scale of your image;
- `F200W_angle_0_x3sampled.fits`, with pixels 3 times smaller.

See [Outputs and quality checks](guide/outputs.md) to verify the ePSF and use it for photometry or PSF matching, and [Parameters](guide/parameters.md) for the settings of each filter.
