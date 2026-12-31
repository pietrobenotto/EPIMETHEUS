---
description: Files written by EPIMETHEUS, how to judge the quality of an effective PSF, and how to use the ePSF for PSF photometry with photutils, PSF matching and galaxy fitting.
---

# Outputs and quality checks

## Files

Everything is saved in the folder `./epi/`:

| Path | Content |
|---|---|
| `output_psf/<name>_<angle>.fits` | ePSF with the pixel scale of the images |
| `output_psf/<name>_<angle>_x3sampled.fits` | finely sampled ePSF (the number is your `upsample_factor`) |
| `output_catalogue/<name>.cat` | position, magnitude and fit statistics of the stars |
| `epsf_cat/<name>.cat` | your star selection, reused in the next run |
| `stars/` | SExtractor catalogues and diagnostic plots |
| `PA/` | position angles of the exposures |

`<name>` is the name you gave to `StarCutouts`. Each ePSF is centred on its array and sums to 1.

If several images with different pixel scales are combined, the ePSF has the coarsest of their scales.

## Quality checks

```python
import numpy as np

stats = builder.get_fit_statistics()
print("quality of fit:", np.nanmedian(stats["q"]))
print("sharpness:     ", np.nanmedian(stats["C"]))
```

This fits all the stars with the final ePSF. It returns an Astropy table with two statistics:

- Quality of fit, `q`: the sum of the absolute residuals in a 5×5 pixel box, divided by the flux of the star. Lower is better. Values above about 0.2 usually indicate artefacts, blended or resolved sources, or very faint stars. It naturally increases for faint stars.
- Sharpness, `C`: the residual in the central pixel divided by the flux. It should scatter around 0. If it is positive for most stars, the ePSF is too broad; if it is negative, the ePSF is too narrow. If it changes only for the brightest stars, they are close to saturation: exclude them with a fainter `mag_bright_limit`.

![Quality of fit and sharpness of stars fitted with the JWST NIRCam F200W ePSF, as a function of magnitude](../assets/images/epsf-fit-quality-sharpness.png#only-light)
![Quality of fit and sharpness of stars fitted with the JWST NIRCam F200W ePSF, as a function of magnitude](../assets/images/epsf-fit-quality-sharpness-dark.png#only-dark)
*F200W stars fitted with the released ePSF. Faint, blended and resolved sources leave the sequence.*

Also check that:

- `builder.plot_convergence_results()` shows corrections that decrease with each iteration;
- the spikes are sharp and no ghost of a neighbouring source is visible in the wings.

To measure the size of the ePSF:

```python
epsf = epsfs["angle_0"]
fwhm = builder.compute_fwhm(epsf) * cutouts.final_resolution             # arcsec
energy = builder.compute_encircled_energy(epsf, fractions=[0.5, 0.8])    # radii in ePSF pixels
```

## Using the ePSF

### PSF photometry with photutils

`ImagePSF` expects an oversampled ePSF that sums to the square of the oversampling factor:

```python
from astropy.io import fits
from photutils.psf import ImagePSF

oversampling = 3
epsf = fits.getdata("epi/output_psf/F200W_angle_0_x3sampled.fits")
psf_model = ImagePSF(epsf * oversampling**2, oversampling=oversampling)
```

`psf_model` can be given to `PSFPhotometry` or `IterativePSFPhotometry`. The ePSF must have the orientation of the image: `angle_0` is right for a single exposure; for a mosaic, use the ePSF built at its position angle.

### PSF matching

For HST and JWST/NIRCam mosaics of COSMOS, UDS, GOODS-S, Abell 2744, MACS0416 and Abell 370, the [PSF-matching kernels](../psf-matching-kernels.md) are ready to download.

For other images, to measure colours in matched apertures, build the ePSF of each filter with the same pixel scale and position angle. Then compute the matching kernels, for example with [pypher](https://github.com/aboucaud/pypher). Use the finely sampled ePSFs, and then *sample* the kernel at the pixel scale of the images, centred on its peak, instead of summing blocks of pixels: with a sum the matched images are slightly too broad. In the [paper](https://doi.org/10.1051/0004-6361/202660382), the ePSFs of the HST and NIRCam filters matched in this way to F480M have growth curves that agree within 0.5% at 0.16″ and about 0.1% beyond 0.7″. The curves of the released ePSFs are [here](../released-epsfs.md#growth-curves).

### Galaxy fitting

Codes such as GALFIT can read the FITS files directly. Use `<name>_<angle>.fits` when the code works at the pixel scale of the image. If you give a finely sampled PSF, set the corresponding oversampling factor in the code.
