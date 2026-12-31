---
description: The method behind EPIMETHEUS. How it selects stars, measures their rotation from diffraction spikes and iteratively builds an effective PSF from mosaics with drizzle and residual stacking.
---

# How it works

## What is an effective PSF?

The PSF is the image of a point source produced by the telescope. The **effective PSF (ePSF)** also includes the response of the detector pixels: it gives directly the fraction of a star's light that falls in a pixel at a given distance from its centre ([Anderson & King 2000](https://ui.adsabs.harvard.edu/abs/2000PASP..112.1360A)). It is therefore what you need to fit or model sources in real, pixelated images.

## Why are mosaics difficult?

A mosaic combines exposures taken at different times and often with different telescope orientations. In the detector frame the diffraction spikes are always in the same place, but on the sky they rotate with the telescope. If stars with different orientations are simply stacked, spikes in different directions are mixed, and outlier rejection can remove part of the PSF wings. This biases the normalisation of the whole PSF.

## The steps

**1. Orientation of the mosaic.** EPIMETHEUS retrieves the position angles of the exposures that cover the field and takes the most common one. You can compare it with the orientation measured on the stars, and correct it.

**2. Star selection.** SExtractor measures every source in two apertures. Point sources have a constant ratio between the two fluxes, so they are easy to separate from galaxies. The sample is refined with sigma clipping.

**3. Cutouts.** Each star is cut out, the local background is subtracted, and a first centre is found with a Gaussian fit.

**4. Rotation of each star.** The cutout is converted to polar coordinates and summed along the radius. The result is a profile that repeats every 60° for JWST and every 90° for HST. A Fourier filter isolates this pattern and gives the angle of the spikes. Stars that differ from the mosaic orientation can be discarded.

**5. Visual check.** You approve or reject the remaining stars.

**6. Iterative ePSF.** The stars are combined with [drizzle](https://github.com/spacetelescope/drizzle), which uses their different sub-pixel positions to sample the ePSF more finely than the original pixels. Then, at each iteration:

- the position and flux of every star are fitted again with the current ePSF;
- the difference between the stars and the model is stacked and added to the ePSF;
- outlier pixels, such as neighbouring sources, are rejected with the median absolute deviation (MAD), in repeated passes;
- stars are weighted by their noise plus a small difference expected between the PSFs of single stars, so that a few very bright stars do not decide the core alone;
- the ePSF is smoothed by removing only the spatial frequencies above 1/FWHM, which the PSF cannot have. The smoothing therefore adapts to every filter and pixel scale.

Because only the residuals are stacked, the drizzle kernel does not broaden the final ePSF. The procedure stops when the star positions no longer change.

**7. Final ePSFs.** One ePSF is built for each orientation you ask for. Shift, rotation and resampling are applied together, starting each time from the original cutouts. The version at the pixel scale of the images is sampled from the fine one at the pixel centres.

## Limitations

- EPIMETHEUS gives an **average** ePSF. It does not model how the PSF changes across the field, although you can [build separate ePSFs for different regions](faq.md#can-i-get-a-psf-that-varies-across-the-field).
- In mosaics that combine many epochs, the result is also an average over time.
- Geometric distortion is not corrected: the ePSF refers to the image as you provide it.

More details and tests are in the [paper](https://doi.org/10.1051/0004-6361/202660382).
