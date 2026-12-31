---
title: Download HST and JWST NIRCam PSFs
description: Free empirical effective PSFs in FITS format for JWST NIRCam (F070W to F480M) and HST ACS and WFC3 filters, measured in COSMOS, UDS, GOODS-S, Abell 2744, MACS0416 and Abell 370 mosaics.
hide:
  - navigation
dataset:
  name: Empirical PSFs of HST and JWST/NIRCam filters
  keywords: [PSF, ePSF, point spread function, JWST, NIRCam, HST, ACS, WFC3, COSMOS, UDS, GOODS-S, Abell 2744, MACS0416, Abell 370]
---

# HST and JWST ePSFs

We provide empirical ePSFs for 22 JWST/NIRCam filters (all the wide and medium ones, plus F164N and F187N) and 16 HST filters. They are measured from stars in real mosaics, and can be used without installing EPIMETHEUS.

![Effective PSFs of HST and JWST NIRCam filters in the sensor frame](assets/images/hst-jwst-epsf-mosaic-light.png#only-light)
![Effective PSFs of HST and JWST NIRCam filters in the sensor frame](assets/images/hst-jwst-epsf-mosaic-dark.png#only-dark)
*ePSFs in the sensor frame, 4″ wide, in logarithmic-like scale. F225W, F625W, F164N and F187N are not shown.*

## The files

- FITS images of 101 × 101 pixels, centred, with a sum of 1.
- Pixel scale: **0.04″ (40 mas)**. The scale is not written in the header.
- They already include the pixel response, so do not convolve them with the pixel again.
- COSMOS, UDS, GOODS-S and Abell 2744: from mosaics reduced with grizli, as those in the [DAWN JWST Archive](https://dawn-cph.github.io/dja/imaging/v7/), using the stars of these fields together.
- MACS0416 and Abell 370: from the [CANUCS](https://niriss.github.io/data_release1.html) mosaics.
- They were built with version 0.11.0. The files of the previous version are in the [history of the repository](https://github.com/pietrobenotto/EPIMETHEUS/commits/main/ePSFs).

!!! warning "F225W"
    The F225W ePSF comes from a single star, so it is noisy. Use it with care.

!!! tip "Do you need to match the PSF of different filters?"
    The [PSF-matching kernels](psf-matching-kernels.md) computed from these ePSFs are ready to download, one ZIP for each field.

## Which one should I use?

- **Your mosaic is one of these fields**: use the file of that field. It has the most common orientation of its exposures.
- **Another image or mosaic**: start from the *sensor frame* file, which has the orientation of the detector, and rotate it to the position angle of your data. Check it against a few stars before using it.
- **You need high accuracy, or your data were reduced differently**: [build an ePSF from your own images](quickstart.md). The PSF depends on the reduction, the pixel scale and the date of the observations.

## Open a file in Python

```python
from astropy.io import fits

url = "https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_COSMOS.fits"
psf = fits.getdata(url)
print(psf.shape, psf.sum())
```

To download all the files, clone the [repository](https://github.com/pietrobenotto/EPIMETHEUS) and look in the `ePSFs` folder.

## Download

### JWST/NIRCam wide

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F070W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f070w_angle_0.fits) | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f070w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f070w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f070w_A370.fits) |
| F090W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f090w_A370.fits) |
| F115W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f115w_A370.fits) |
| F150W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f150w_A370.fits) |
| F200W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_A370.fits) |
| F277W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f277w_A370.fits) |
| F356W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f356w_A370.fits) |
| F444W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f444w_A370.fits) |

### JWST/NIRCam medium

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F140M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140m_angle_0.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140m_UDS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140m_A370.fits) |
| F162M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f162m_angle_0.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f162m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f162m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f162m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f162m_A370.fits) |
| F182M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f182m_angle_0.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f182m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f182m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f182m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f182m_A370.fits) |
| F210M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f210m_angle_0.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f210m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f210m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f210m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f210m_A370.fits) |
| F250M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f250m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f250m_COSMOS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f250m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f250m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f250m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f250m_A370.fits) |
| F300M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f300m_A370.fits) |
| F335M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f335m_A370.fits) |
| F360M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f360m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f360m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f360m_UDS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f360m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f360m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f360m_A370.fits) |
| F410M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f410m_A370.fits) |
| F430M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f430m_A370.fits) |
| F460M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f460m_A370.fits) |
| F480M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f480m_A370.fits) |

### JWST/NIRCam narrow

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F164N | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f164n_angle_0.fits) | – | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f164n_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f164n_A370.fits) |
| F187N | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f187n_angle_0.fits) | – | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f187n_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f187n_A370.fits) |

### HST/ACS WFC

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F435W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f435w_A370.fits) |
| F475W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f475w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f475w_COSMOS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f475w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f475w_A2744.fits) | – | – |
| F606W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f606w_A370.fits) |
| F625W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f625w_angle_0.fits) | – | – | – | – | – | – |
| F775W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f775w_angle_0.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f775w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f775w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f775w_A2744.fits) | – | – |
| F814W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f814w_A370.fits) |
| F850LP | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f850lp_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f850lp_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f850lp_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f850lp_GS.fits) | – | – | – |

### HST/WFC3 UVIS

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F225W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f225w_angle_0.fits) | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f225w_A2744.fits) | – | – |
| F275W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f275w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f275w_COSMOS.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f275w_A2744.fits) | – | – |
| F336W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f336w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f336w_COSMOS.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f336w_A2744.fits) | – | – |
| F350LP | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f350lp_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f350lp_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f350lp_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f350lp_GS.fits) | – | – | – |

### HST/WFC3 IR

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F105W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f105w_A370.fits) |
| F110W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f110w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f110w_COSMOS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f110w_GS.fits) | – | – | – |
| F125W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f125w_A370.fits) |
| F140W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f140w_A370.fits) |
| F160W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f160w_A370.fits) |

## Growth curves

The upper panels show the flux of each ePSF within a radius, divided by that of F480M. In the lower panels each ePSF was first convolved with the [kernel](psf-matching-kernels.md) that matches it to F480M. F225W, F625W, F164N and F187N are not shown.

![Growth curves of HST and JWST NIRCam ePSFs relative to F480M, before and after PSF matching](assets/images/hst-jwst-epsf-growth-curves.png)

F070W is undersampled with pixels of 0.04″. The figure is for a source centred on a pixel; the flux of a real source also depends on its position within the pixel, by about 1% at 0.16″.

## Citation

If you use these ePSFs, please cite [Benotto, Vulcani & Altomonte (2026)](citation.md).
