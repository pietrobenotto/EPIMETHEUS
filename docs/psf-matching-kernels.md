---
title: "PSF-matching kernels for JWST and HST: download"
description: Free PSF-matching convolution kernels in FITS format, to homogenise JWST NIRCam and HST images to the PSF of F480M or F200W. One download for each field - COSMOS, UDS, GOODS-S, Abell 2744, MACS0416, Abell 370.
hide:
  - navigation
dataset:
  name: PSF-matching kernels for JWST/NIRCam and HST images
  keywords: [PSF matching, PSF homogenisation, convolution kernel, JWST, NIRCam, HST, ACS, WFC3, aperture photometry, COSMOS, UDS, GOODS-S, Abell 2744, MACS0416, Abell 370]
  files:
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_angle_0.zip
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_COSMOS.zip
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_UDS.zip
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_GS.zip
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_A2744.zip
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_MACS0416.zip
    - https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_A370.zip
---

# PSF-matching kernels for JWST and HST

These convolution kernels give images in different filters the same PSF, so that colours, SEDs and spatially resolved maps compare the same region of a galaxy in every band. They match 21 JWST/NIRCam and 16 HST filters to **F480M**, the reddest NIRCam filter we release, and F090W and F115W also to **F200W**.

They are computed from the [EPIMETHEUS ePSFs](released-epsfs.md), measured from stars in real mosaics, and can be used without installing EPIMETHEUS.

## Download all the kernels of a field

| Field | Kernels to F480M | Kernels to F200W | All the kernels |
|---|---|---|---|
| **COSMOS** | 27 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_COSMOS.zip) (1.1 MB) |
| **UDS** | 24 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_UDS.zip) (1.0 MB) |
| **GOODS-S** | 28 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_GS.zip) (1.2 MB) |
| **Abell 2744** | 31 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_A2744.zip) (1.3 MB) |
| **MACS0416** | 28 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_MACS0416.zip) (1.2 MB) |
| **Abell 370** | 28 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_A370.zip) (1.2 MB) |
| **Sensor frame** | 37 | 2 | [Download ZIP](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/epimetheus_kernels_angle_0.zip) (1.5 MB) |

[Single files](#single-files) are listed below. They are also in the [`kernels` folder](https://github.com/pietrobenotto/EPIMETHEUS/tree/main/kernels) of the repository.

## Which kernels should I use?

- **Your mosaic is one of these fields**: use the kernels of that field. They follow the most common orientation of the exposures in each filter, which is usually different between HST and JWST.
- **Another field**: a kernel is correct only if both PSFs have the orientation of your data. The *sensor frame* kernels are for images in which both filters have the orientation of the detector. Otherwise, [build the ePSFs of your images](quickstart.md) and [compute the kernels](guide/outputs.md#psf-matching) from them.
- **Your data were reduced differently**: check the result on a few stars, because the PSF depends on the reduction.

## How to use them

The files are named `<filter>_to_<reference>_<field>.fits`. Each kernel has 101 × 101 pixels and a sum of 1, so it conserves the flux. The pixel scale is **0.04″ (40 mas)**, and the image must have the same one.

For example, to match an F115W image of Abell 2744 to F480M:

```python
from astropy.convolution import convolve_fft
from astropy.io import fits

url = "https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f115w_to_f480m_A2744.fits"
kernel = fits.getdata(url)

image, header = fits.getdata("a2744_f115w.fits", header=True)
matched = convolve_fft(image, kernel, allow_huge=True)
fits.writeto("a2744_f115w_matched_f480m.fits", matched, header)
```

Do not convolve the reference image: it already has the final PSF. After the convolution the noise of neighbouring pixels is correlated, so measure the errors on the matched image, for example with empty apertures.

## How accurate are they?

After the convolution, the flux of the ePSF within 0.16″ agrees with that of the reference within 0.2% for all the filters except F070W, and within 0.1% beyond 0.7″. This is the accuracy of the kernels: with real sources the differences between the PSF and the ePSF are added.

![Growth curves of HST and JWST NIRCam PSFs relative to F480M, before and after PSF matching](assets/images/hst-jwst-epsf-growth-curves.png)
*Flux within a radius, divided by that of F480M, before (top) and after (bottom) the convolution with the kernels.*

- **F070W** is undersampled with pixels of 0.04″: the difference is about 1% at 0.16″.
- **F225W**: its ePSF comes from a single star, so the kernel is uncertain too.

The kernels are computed with [pypher](https://github.com/aboucaud/pypher) (regularisation 0.003) from ePSFs sampled four times more finely than the image, and then sampled at the pixels of the image.

## Single files

### To F480M

#### JWST/NIRCam wide

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F070W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f070w_to_f480m_angle_0.fits) | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f070w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f070w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f070w_to_f480m_A370.fits) |
| F090W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f090w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f090w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f090w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f090w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f090w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f090w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f090w_to_f480m_A370.fits) |
| F115W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f115w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f115w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f115w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f115w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f115w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f115w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f115w_to_f480m_A370.fits) |
| F150W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f150w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f150w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f150w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f150w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f150w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f150w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f150w_to_f480m_A370.fits) |
| F200W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f200w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f200w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f200w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f200w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f200w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f200w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f200w_to_f480m_A370.fits) |
| F277W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f277w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f277w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f277w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f277w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f277w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f277w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f277w_to_f480m_A370.fits) |
| F356W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f356w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f356w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f356w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f356w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f356w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f356w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f356w_to_f480m_A370.fits) |
| F444W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f444w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f444w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f444w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f444w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f444w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f444w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f444w_to_f480m_A370.fits) |

#### JWST/NIRCam medium

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F140M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f140m_to_f480m_angle_0.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f140m_to_f480m_UDS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f140m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f140m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f140m_to_f480m_A370.fits) |
| F162M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f162m_to_f480m_angle_0.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f162m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f162m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f162m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f162m_to_f480m_A370.fits) |
| F182M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f182m_to_f480m_angle_0.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f182m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f182m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f182m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f182m_to_f480m_A370.fits) |
| F210M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f210m_to_f480m_angle_0.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f210m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f210m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f210m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f210m_to_f480m_A370.fits) |
| F250M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f250m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f250m_to_f480m_COSMOS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f250m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f250m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f250m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f250m_to_f480m_A370.fits) |
| F300M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f300m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f300m_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f300m_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f300m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f300m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f300m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f300m_to_f480m_A370.fits) |
| F335M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f335m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f335m_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f335m_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f335m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f335m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f335m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f335m_to_f480m_A370.fits) |
| F360M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f360m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f360m_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f360m_to_f480m_UDS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f360m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f360m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f360m_to_f480m_A370.fits) |
| F410M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f410m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f410m_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f410m_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f410m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f410m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f410m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f410m_to_f480m_A370.fits) |
| F430M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f430m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f430m_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f430m_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f430m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f430m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f430m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f430m_to_f480m_A370.fits) |
| F460M | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f460m_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f460m_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f460m_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f460m_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f460m_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f460m_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f460m_to_f480m_A370.fits) |

#### JWST/NIRCam narrow

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F164N | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f164n_to_f480m_angle_0.fits) | – | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f164n_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f164n_to_f480m_A370.fits) |
| F187N | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f187n_to_f480m_angle_0.fits) | – | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f187n_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f187n_to_f480m_A370.fits) |

#### HST/ACS WFC

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F435W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f435w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f435w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f435w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f435w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f435w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f435w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f435w_to_f480m_A370.fits) |
| F475W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f475w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f475w_to_f480m_COSMOS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f475w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f475w_to_f480m_A2744.fits) | – | – |
| F606W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f606w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f606w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f606w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f606w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f606w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f606w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f606w_to_f480m_A370.fits) |
| F625W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f625w_to_f480m_angle_0.fits) | – | – | – | – | – | – |
| F775W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f775w_to_f480m_angle_0.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f775w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f775w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f775w_to_f480m_A2744.fits) | – | – |
| F814W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f814w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f814w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f814w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f814w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f814w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f814w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f814w_to_f480m_A370.fits) |
| F850LP | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f850lp_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f850lp_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f850lp_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f850lp_to_f480m_GS.fits) | – | – | – |

#### HST/WFC3 UVIS

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F225W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f225w_to_f480m_angle_0.fits) | – | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f225w_to_f480m_A2744.fits) | – | – |
| F275W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f275w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f275w_to_f480m_COSMOS.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f275w_to_f480m_A2744.fits) | – | – |
| F336W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f336w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f336w_to_f480m_COSMOS.fits) | – | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f336w_to_f480m_A2744.fits) | – | – |
| F350LP | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f350lp_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f350lp_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f350lp_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f350lp_to_f480m_GS.fits) | – | – | – |

#### HST/WFC3 IR

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F105W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f105w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f105w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f105w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f105w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f105w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f105w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f105w_to_f480m_A370.fits) |
| F110W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f110w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f110w_to_f480m_COSMOS.fits) | – | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f110w_to_f480m_GS.fits) | – | – | – |
| F125W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f125w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f125w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f125w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f125w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f125w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f125w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f125w_to_f480m_A370.fits) |
| F140W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f140w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f140w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f140w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f140w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f140w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f140w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f140w_to_f480m_A370.fits) |
| F160W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f160w_to_f480m_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f160w_to_f480m_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f160w_to_f480m_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f160w_to_f480m_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f160w_to_f480m_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f160w_to_f480m_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f160w_to_f480m_A370.fits) |

### To F200W

| Filter | Sensor frame | COSMOS | UDS | GOODS-S | Abell 2744 | MACS0416 | Abell 370 |
|---|---|---|---|---|---|---|---|
| F090W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f090w_to_f200w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f090w_to_f200w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f090w_to_f200w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f090w_to_f200w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f090w_to_f200w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f090w_to_f200w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f090w_to_f200w_A370.fits) |
| F115W | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/angle_0/f115w_to_f200w_angle_0.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/COSMOS/f115w_to_f200w_COSMOS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/UDS/f115w_to_f200w_UDS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/GS/f115w_to_f200w_GS.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A2744/f115w_to_f200w_A2744.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/MACS0416/f115w_to_f200w_MACS0416.fits) | [FITS](https://github.com/pietrobenotto/EPIMETHEUS/raw/main/kernels/A370/f115w_to_f200w_A370.fits) |

## Citation

If you use these kernels, please cite [Benotto, Vulcani & Altomonte (2026)](citation.md).
