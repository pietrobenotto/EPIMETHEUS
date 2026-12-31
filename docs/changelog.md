---
description: Changes in each version of EPIMETHEUS, the Python package that builds effective PSFs from JWST and HST mosaics.
---

# Changelog

## 0.11.0

**ePSF construction**

- The ePSF is smoothed by removing the spatial frequencies above 1/FWHM, so the smoothing adapts to every filter and pixel scale. The new parameter is `frequency_limit` (default 1).
- New parameter `psf_scatter` (default 0.05): the weights include the differences expected between the PSFs of single stars, so a few very bright stars no longer decide the core alone.
- New defaults: `kernel="square"`, `pixfrac=0.75`, `model_error_fraction=0.5` and up to 10 rejection passes (`maxiters_rejection`). Rejection is still `"mad"` at 3 sigma.
- `refine_shifts` also accepts `model_error_fraction`.

**Released ePSFs**

- All the [HST and JWST ePSFs](released-epsfs.md) were built again with this version, with a new selection of stars and position angles checked on the stars.

- New [PSF-matching kernels](psf-matching-kernels.md) from HST and JWST/NIRCam filters to F480M and F200W, with one ZIP for each field.

**Documentation**

- The tutorials and the example notebooks use the new parameters, and show how to check the position angle and the selected stars.
- The spikes of WFC3/IR are at 45.3°, not 41.1°.

**Incompatible changes**

- The `smoothing` option was removed and must be deleted from existing code. The new smoothing is on by default.
