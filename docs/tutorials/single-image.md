---
title: How to build a PSF from a single JWST image
description: Measure the effective PSF of a single calibrated JWST exposure (cal.fits) in a crowded star field, using a NIRISS image of Omega Centauri and the EPIMETHEUS Python package.
---

# PSF of a single JWST exposure

In a single exposure all stars have the same orientation, so position angles and rotations are not needed. The data are a calibrated JWST/NIRISS F140M exposure (`_cal.fits`) of the globular cluster Omega Centauri. The [complete notebook](https://github.com/pietrobenotto/EPIMETHEUS/blob/main/examples/test_epi_single_image.ipynb) is in the `examples` folder.

## 1. Download and load the image

```python
import numpy as np
from astroquery.mast import Observations
import epimetheus as epi

Observations.download_file(
    "mast:JWST/product/jw05110001001_02201_00012_nis_cal.fits", local_path="img.fits"
)

image = epi.Image(
    image_path="img.fits", image_ext="SCI",
    variance_path="img.fits", variance_ext="ERR", variance_type="rms",
)
images = epi.ImagesCollection([image], ["omega_cen"])
```

The science image and its errors are two extensions of the same file.

## 2. Select the stars

```python
selector = epi.StarSelector(
    images["omega_cen"],
    apertures=np.array([0.13, 0.26]),  # arcsec
    star_cat_filename="F140M_omega_cen",
)
selector.run_sextractor()
selector.select_stars(
    expected_ratio=0.63, ratio_tolerance=0.04, mag_limit=21.0, mag_bright_limit=20.5
)
selector.plot_diagnostic(mag_lim=28)

catalogue = epi.MergedCatalogue({"omega_cen": selector.save_star_catalogue()})
```

![Star sequence of Omega Centauri in the flux ratio versus magnitude diagram](../assets/images/star-selection-omega-centauri.png#only-light){ width="430" }
![Star sequence of Omega Centauri in the flux ratio versus magnitude diagram](../assets/images/star-selection-omega-centauri-dark.png#only-dark){ width="430" }

The field has enough stars to keep a narrow magnitude range.

## 3. Prepare the cutouts

```python
cutouts = epi.StarCutouts(
    catalogue, images, name="F140M", cutout_shape=(65, 65), upsample_factor=3
)
cutouts.extract_all_cutouts()
cutouts.subtract_background_all()

for i in range(len(cutouts.stars)):
    cutouts.compute_shift_gaussian(i)
    cutouts.align_and_rotate_star(i)
    cutouts.normalize_star(i, norm_radius=0.1)  # arcsec

reviewer = epi.StarReviewer(cutouts)
reviewer.run()
```

In crowded fields use small cutouts and a small `norm_radius`, so that fewer neighbours are included. Choose isolated stars in the viewer.

## 4. Build the ePSF

```python
builder = epi.EPIBuilder(cutouts, norm_radius=0.1)
builder.refine_shifts(n_iterations=12, convergence_threshold=2e-3)
epsfs = builder.build_multi_angle_epsf(output_shape=(41, 41))
```

![JWST NIRISS F140M ePSF measured in Omega Centauri](../assets/images/jwst-niriss-f140m-epsf.png#only-light){ width="380" }
![JWST NIRISS F140M ePSF measured in Omega Centauri](../assets/images/jwst-niriss-f140m-epsf-dark.png#only-dark){ width="380" }

The figure was made with only 39 stars. The notebook uses 128.

## 5. Measure all the stars

```python
stats = builder.get_fit_statistics()
```

`stats` is a table with the fitted position (`x`, `y`), magnitude (`mag`), quality of fit (`q`) and sharpness (`C`) of every star on the stellar sequence, not only those used for the ePSF. It is also saved in `./epi/output_catalogue/`.
