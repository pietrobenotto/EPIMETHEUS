---
title: Download HST and JWST NIRCam PSFs
description: Free empirical effective PSFs in FITS format for JWST NIRCam (F070W to F480M) and HST ACS and WFC3 filters, measured in COSMOS, UDS, GOODS-S, Abell 2744, MACS0416 and Abell 370 mosaics.
hide:
  - toc
dataset:
  name: Empirical PSFs of HST and JWST/NIRCam filters
  keywords: [PSF, ePSF, point spread function, JWST, NIRCam, HST, ACS, WFC3, COSMOS, UDS, GOODS-S, Abell 2744, MACS0416, Abell 370]
---

# HST and JWST ePSFs

Empirical ePSFs of 22 JWST/NIRCam filters (all the wide and medium ones, F164N and F187N) and 16 HST filters, measured from stars in the mosaics of six fields. [Download](#download) · [Growth curves](#growth-curves) · [Citation](#citation)

![Effective PSFs of HST and JWST NIRCam filters in the sensor frame](assets/images/hst-jwst-epsf-mosaic-light.png#only-light)
![Effective PSFs of HST and JWST NIRCam filters in the sensor frame](assets/images/hst-jwst-epsf-mosaic-dark.png#only-dark)
*ePSFs in the sensor frame, 4″ wide, asinh scale. F225W, F625W, F164N and F187N are not shown.*

## Format

Each file is a FITS image of 101 × 101 pixels, centred and normalised to a sum of 1. The pixel scale is **0.04″ (40 mas)** and is not written in the header. The ePSFs include the pixel response, so they must not be convolved with the pixel again.

The ePSFs of COSMOS, UDS, GOODS-S and Abell 2744 are built from the stars of these four fields together, on mosaics reduced with grizli like those of the [DAWN JWST Archive](https://dawn-cph.github.io/dja/imaging/v7/). Those of MACS0416 and Abell 370 come from the [CANUCS](https://niriss.github.io/data_release1.html) mosaics. F225W is measured from one star and is noisy.

The current files were made with version 0.11.0; the previous ones are in the [repository history](https://github.com/pietrobenotto/EPIMETHEUS/commits/main/ePSFs).

## Orientation

The file of a field has the most common position angle of its exposures. The *sensor frame* file has the orientation of the detector: for any other image, rotate it to the position angle of the data and compare it with a few stars.

The PSF also depends on the reduction, the pixel scale and the epoch of the observations. When this matters, [build the ePSF from your own images](quickstart.md).

## Download

```python
from astropy.io import fits

url = "https://github.com/pietrobenotto/EPIMETHEUS/raw/main/ePSFs/f200w_COSMOS.fits"
psf = fits.getdata(url)
```

All the files are in the [`ePSFs` folder](https://github.com/pietrobenotto/EPIMETHEUS/tree/main/ePSFs) of the repository. To bring images in different filters to the same PSF, see the [PSF-matching kernels](psf-matching-kernels.md).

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

![Growth curves of HST and JWST NIRCam ePSFs relative to F480M, before and after PSF matching](assets/images/hst-jwst-epsf-growth-curves.png#only-light)
![Growth curves of HST and JWST NIRCam ePSFs relative to F480M, before and after PSF matching](assets/images/hst-jwst-epsf-growth-curves-dark.png#only-dark)
*Flux within a radius, divided by that of F480M, for the ePSFs (top) and for the ePSFs convolved with the [kernels](psf-matching-kernels.md) to F480M (bottom). F225W, F625W, F164N and F187N are not shown.*

F070W is undersampled with 0.04″ pixels. The curves are for a source centred on a pixel; the flux of a real source also depends on its position within the pixel, by about 1% at 0.16″.

## Citation

If you use these ePSFs, please cite [Benotto, Vulcani & Altomonte 2026, A&A, 714, A511](https://doi.org/10.1051/0004-6361/202660382) ([BibTeX](citation.md)).
