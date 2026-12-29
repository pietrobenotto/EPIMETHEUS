---
description: Build an effective PSF from a FITS image in Python with EPIMETHEUS. A complete, commented example from star selection to the final ePSF file.
---

# Quick start

This page builds an ePSF from one image in which all stars have the same orientation. For mosaics made of exposures with different position angles, read this page first and then the [mosaic tutorial](tutorials/mosaics.md).

You need a science image in FITS format and, preferably, its error map.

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

The plot shows the ratio of the fluxes in the two apertures against magnitude. Stars all have the same ratio, so they form a horizontal line. Read its value and select the stars around it:

```python
selector.select_stars(
    expected_ratio=0.80,      # where the line is in your plot
    ratio_tolerance=0.03,
    mag_limit=25.0,           # faint limit
    mag_bright_limit=20.0,    # bright limit, to avoid saturated stars
)
selector.plot_diagnostic(mag_lim=28)

catalogue = epi.MergedCatalogue({"my_field": selector.save_star_catalogue()})
```

![Selecting stars from the aperture flux ratio versus magnitude diagram](assets/images/star-selection-flux-ratio-magnitude.png){ width="430" }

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

Mark each star as **Good** or **Bad**. They are shown from the brightest to the faintest; when you have enough, press **Finish** and the remaining ones are left out. A few tens of good stars are generally enough.

!!! warning "Only stars marked as Good are used"
    If no star has been approved, the next step stops with `No valid stars for refinement`. In a notebook, finish the review before running the next cell. To skip the review, see the [FAQ](guide/faq.md#can-i-skip-the-visual-check).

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

## Next steps

- [Check the quality of the ePSF](guide/outputs.md#is-my-epsf-good)
- [Use the ePSF for PSF photometry or PSF matching](guide/outputs.md#using-the-epsf)
- [Tune the parameters for your instrument](guide/parameters.md)
