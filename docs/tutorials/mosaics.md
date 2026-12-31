---
title: How to build a PSF from JWST and HST mosaics
description: Step-by-step tutorial to measure the effective PSF of JWST NIRCam or HST mosaics made of exposures at different position angles, combining stars from several fields with EPIMETHEUS.
---

# PSF of JWST and HST mosaics

Mosaics often combine exposures with different position angles (PAs), so the diffraction spikes of their stars can point in different directions. This tutorial finds the most common PA of two mosaics, keeps the stars with that orientation, and combines them to build one ePSF per mosaic, each at its own PA.

The data are two public JWST/NIRCam F200W mosaics of the galaxy cluster MACS0416 from the CANUCS survey. The [complete notebook](https://github.com/pietrobenotto/EPIMETHEUS/blob/main/examples/test_epi_extragalactic_mosaics.ipynb), which also downloads the data, is in the `examples` folder.

## 1. Load the mosaics

```python
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
import epimetheus as epi

filter_name = "F200W"

fields = {
    "M0416": {
        "center": SkyCoord("04:16:13", "-24:05:21", unit=(u.hourangle, u.deg)),
        "radius": 3,  # arcmin
        "sci": "f200w_subfield0_sci.fits",
        "rms": "f200w_subfield0_rms.fits",
    },
    "M0416_parall": {
        "center": SkyCoord("04:16:34", "-24:05:39", unit=(u.hourangle, u.deg)),
        "radius": 3,
        "sci": "f200w_subfield1_sci.fits",
        "rms": "f200w_subfield1_rms.fits",
    },
}

images = epi.ImagesCollection()
for name, field in fields.items():
    images.add_image(
        epi.Image(field["sci"], variance_path=field["rms"], variance_type="rms"), name
    )
print(images)
```

The mosaics can have different pixel scales, as long as these are integer multiples of each other (for example 0.02″ and 0.04″).

## 2. Find the most common position angle

```python
for name, field in fields.items():
    angles = epi.GrizliAssociationQuery.query_pa(
        field_name=name,
        ra=field["center"].ra.value,
        dec=field["center"].dec.value,
        sep=field["radius"],
        filter_name=filter_name,
        is_niriss=False,   # False excludes NIRISS, True keeps only NIRISS
    )
    best_PA = angles.most_common_angle(tolerance=2.0)
    images[name].update_best_PA(best_PA)
    print(f"{name}: {best_PA:.1f} deg")
```

```text
M0416: 310.6 deg
M0416_parall: 310.7 deg
```

The exposures around the given position are found with the [grizli](https://grizli.readthedocs.io) web service, without downloading the images. This works for HST and JWST data in MAST; for anything else, set the angle yourself with `images[name].update_best_PA(angle)`.

## 3. Select the stars

First tune the selection on one mosaic:

```python
APERTURES = np.array([0.16, 0.32])  # diameters in arcsec

selector = epi.StarSelector(
    images["M0416"], apertures=APERTURES, star_cat_filename=f"{filter_name}_M0416"
)
selector.run_sextractor()
selector.plot_diagnostic(mag_lim=28)
```

Stars lie on a horizontal line, here at a flux ratio of about 0.80. Then apply the same selection to all mosaics:

```python
star_catalogues = {}
for name in fields:
    selector = epi.StarSelector(
        images[name], apertures=APERTURES, star_cat_filename=f"{filter_name}_{name}"
    )
    selector.run_sextractor()
    selector.select_stars(
        expected_ratio=0.80, ratio_tolerance=0.03, mag_limit=25.0, mag_bright_limit=20.2
    )
    selector.plot_diagnostic(mag_lim=28)
    star_catalogues[name] = selector.save_star_catalogue()
```

![Stars selected in a JWST F200W mosaic from the aperture flux ratio](../assets/images/star-selection-flux-ratio-magnitude.png#only-light){ width="430" }
![Stars selected in a JWST F200W mosaic from the aperture flux ratio](../assets/images/star-selection-flux-ratio-magnitude-dark.png#only-dark){ width="430" }

Finally, merge the catalogues. Stars closer than `duplicate_radius` are counted once, which matters when the mosaics overlap:

```python
catalogue = epi.MergedCatalogue(star_catalogues, duplicate_radius=0.1)  # arcsec
```

## 4. Extract the cutouts

```python
cutouts = epi.StarCutouts(
    catalogue, images, name=filter_name, cutout_shape=(205, 205), upsample_factor=3
)
cutouts.extract_all_cutouts()
cutouts.subtract_background_all()
```

Use cutouts large enough to contain some empty sky. They should also be at least √2 times larger than the final ePSF, so that rotated cutouts still cover it.

## 5. Test the rotation on one star

EPIMETHEUS measures the orientation of a star from the periodic pattern of its diffraction spikes. Try it on a bright star first:

```python
rotation_settings = dict(
    order_fft=6,             # number of spikes: 6 for JWST, 4 for HST
    r_min=0.2, r_max=0.8,    # arcsec, ring where the spikes are measured
    angle_of_one_spike=0.0,  # degrees, on the detector
)

star_index = 0  # the brightest star
cutouts.compute_shift_gaussian(star_index)
rotation = cutouts.compute_rotation(star_index, show=True, **rotation_settings)
```

![A JWST star and its polar transform used to measure the diffraction spikes](../assets/images/jwst-star-polar-transform.png#only-light)
![A JWST star and its polar transform used to measure the diffraction spikes](../assets/images/jwst-star-polar-transform-dark.png#only-dark)

![Angle of the six JWST diffraction spikes measured with a Fourier filter](../assets/images/diffraction-spike-angle-measurement.png#only-light){ width="380" }
![Angle of the six JWST diffraction spikes measured with a Fourier filter](../assets/images/diffraction-spike-angle-measurement-dark.png#only-dark){ width="380" }

The rotation is measured *after* removing the PA of the mosaic, so it should be close to 0° if the star was observed at that PA. If it is not, try another star before changing the settings: the brightest one may come from an exposure with another orientation. Values for the other filters are in [Parameters](../guide/parameters.md#spike-settings-for-jwst-and-hst).

## 6. Process all the stars

```python
for i in range(len(cutouts.stars)):
    cutouts.compute_shift_gaussian(i)
    cutouts.compute_rotation(i, force_recomputation=True, **rotation_settings)

for name in fields:
    rotations = [star.rotation for star in cutouts.stars
                 if star.image_name == name and star.rotation is not None]
    print(name, np.round(np.sort(rotations), 1))
```

Most stars should be close to 0°. A second, smaller group at another angle is normal: these stars were observed at another PA and are left out. If instead most stars gather around another value, the most common PA of the exposures is not the one of the stars. Correct it and repeat from step 4:

```python
images["M0416"].update_best_PA(images["M0416"].best_PA - rotation)  # PA in use minus the common rotation
```

If all the mosaics have the same offset, check `angle_of_one_spike` instead. Now discard the stars with another orientation and prepare the others:

```python
for i in range(len(cutouts.stars)):
    cutouts.mask_star_bad_rotation(i, angle_tolerance=2.0)  # degrees
    cutouts.align_and_rotate_star(i)
    cutouts.normalize_star(i, norm_radius=1.0)              # arcsec

cutouts.save_catalogue()
```

`mask_star_bad_rotation` discards the stars rotated by more than the tolerance. To keep every star regardless of its orientation, leave that line out.

## 7. Check the stars by eye

```python
reviewer = epi.StarReviewer(cutouts)
reviewer.run()
```

Reject stars with close neighbours, artefacts or an uneven background. Reject also galaxies with a bright nucleus, which look like a star with a faint halo and weak spikes. Do not reject a star only because it is faint. Press **Finish** when you have enough stars. Your choices are saved in `./epi/epsf_cat/`, and reused in the next run.

## 8. Build one ePSF per mosaic

```python
builder = epi.EPIBuilder(cutouts, norm_radius=1.0)
builder.refine_shifts(n_iterations=12, convergence_threshold=2e-3)
builder.plot_convergence_results()
```

![Convergence of the star positions while building the ePSF](../assets/images/epsf-shift-convergence.png#only-light)
![Convergence of the star positions while building the ePSF](../assets/images/epsf-shift-convergence-dark.png#only-dark)

The other parameters have defaults that work for most filters: outliers are rejected at 3 sigma with the MAD, and the ePSF is smoothed according to its FWHM. See [Parameters](../guide/parameters.md#building-the-epsf) to change them. The corrections to the star positions should decrease and scatter around zero. Now build the ePSFs:

```python
epsfs = builder.build_multi_angle_epsf(
    angles={name: images[name].best_PA for name in fields},
    output_shape=(101, 101),
)
```

![JWST NIRCam F200W ePSFs at the position angle of each mosaic and in the detector frame](../assets/images/jwst-nircam-f200w-epsf-position-angles.png#only-light)
![JWST NIRCam F200W ePSFs at the position angle of each mosaic and in the detector frame](../assets/images/jwst-nircam-f200w-epsf-position-angles-dark.png#only-dark)

You get one ePSF per mosaic plus `angle_0`, the ePSF in the orientation of the detector. All of them use the stars of both mosaics. The top row is sampled 3 times more finely than the images; the bottom row has the original pixel scale.

## 9. Check the result

```python
stats = builder.get_fit_statistics()
print(np.nanmedian(stats["q"]), np.nanmedian(stats["C"]))
```

In this example the median quality of fit is 0.038 and the median sharpness is 0.002, so the ePSF describes the stars well. See [Outputs and quality checks](../guide/outputs.md#quality-checks) for what these numbers mean.
