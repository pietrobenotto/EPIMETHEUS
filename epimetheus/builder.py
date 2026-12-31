"""
Effective-PSF (ePSF) builder: iterative position refinement and drizzle
stacking of star cutouts.

Overview
--------
The effective PSF (Anderson & King 2000) is the instrumental PSF convolved
with the pixel response. Each native pixel value of a star is therefore a
*point sample* of the ePSF, taken at the offset between that pixel's centre
and the star's centre. `EPIBuilder` rebuilds the ePSF on a grid oversampled
by ``u = cutouts.upsample_factor`` from many stars that sit at different
sub-pixel phases.

1. **Initial ePSF.** Each star's native cutout is drizzled onto the
   oversampled grid at its initial shift (``stack(base_epsf=None)``).
2. **Iteration** (``refine_shifts``):

   a. Fit every star's sub-pixel offset and flux with the current ePSF,
      point-sampled at the native pixel centres (``_fit_shift_to_original``).
   b. Update the ePSF from the residuals::

          ePSF_new = ePSF + drizzle(data / flux - model)

      (``stack(base_epsf=ePSF)``). The drizzle kernel then smooths only the
      correction, which goes to zero at convergence, so the kernel does not
      broaden the final ePSF.
   c. Smooth the ePSF, as Anderson & King do, because the residuals barely
      constrain patterns finer than a native pixel. The smoothing removes
      the structure finer than the PSF can have, on a scale set by its FWHM
      (``limit_frequencies``).

3. **Final products** (``build_multi_angle_epsf``). One last fit, then one
   residual update per output angle, with outlier rejection done on each
   star's residuals in native pixels, and the same smoothing.

Conventions
-----------
- Shifts (``EPIBuilder._shifts``) are in native pixels, ordered (y, x). They
  equal minus the star's offset from the cutout centre.
- The ePSF sums to 1 on the oversampled grid. A model of a native pixel is
  the ePSF sampled at that pixel's centre, times ``u**2``.
- Pixel centres are at integer indices. The centre of an axis of length
  ``n`` is ``center_index(n) = (n - 1) / 2``.
"""

from dataclasses import dataclass, field
from typing import Optional, List, Literal, Tuple, Dict, Set
import os
import warnings

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm
from scipy.optimize import minimize
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.convolution import interpolate_replace_nans, Gaussian2DKernel
from astropy.table import Table
from photutils.centroids import centroid_2dg
from drizzle.resample import Drizzle
from tqdm import tqdm

from .common import block_reduce
from .core import (
    StarCutouts,
    process_cutout,
    normalize_cutout,
    build_pixmap,
    center_index,
    harmonic_mean_weight,
)


# =============================================================================
# MODULE-LEVEL HELPERS
# =============================================================================

def extract_centered_symmetric(arr: np.ndarray,
                               center_rc: Tuple[float, float],
                               shape: Tuple[int, int]) -> np.ndarray:
    """
    Crop ``arr`` symmetrically around ``center_rc``, padding with zeros.

    The crop must be symmetric about the centre, so its parity is fixed:

    - a pixel-centred centre (integer coordinates) needs an odd crop;
    - an inter-pixel centre (half-integer coordinates) needs an even crop.

    Parameters
    ----------
    arr : 2D array
        Image to crop.
    center_rc : (float, float)
        Centre as (row, column). Both must be integer-like, or both
        half-integer-like.
    shape : (int, int)
        Output shape, with the parity required by ``center_rc``.

    Returns
    -------
    2D array of ``shape``. Pixels outside ``arr`` are zero.
    """
    cy, cx = map(float, center_rc)
    sy, sx = map(int, shape)

    fy, fx = cy - np.floor(cy), cx - np.floor(cx)
    if np.isclose(fy, 0.0) and np.isclose(fx, 0.0):
        want_odd = True
    elif np.isclose(fy, 0.5) and np.isclose(fx, 0.5):
        want_odd = False
    else:
        raise ValueError(
            f"center_rc={center_rc} must be either integer-like or half-integer-like in both axes."
        )

    if ((sy % 2 == 1) != want_odd) or ((sx % 2 == 1) != want_odd):
        parity = "odd" if want_odd else "even"
        raise ValueError(
            f"center_rc={center_rc} requires a {parity} cutout shape, but shape is {shape}"
        )

    out = np.zeros((sy, sx), dtype=arr.dtype)

    y0 = int(np.floor(cy - (sy - 1) / 2.0))
    x0 = int(np.floor(cx - (sx - 1) / 2.0))
    y1, x1 = y0 + sy, x0 + sx

    ay0, ax0 = max(0, y0), max(0, x0)
    ay1, ax1 = min(arr.shape[0], y1), min(arr.shape[1], x1)

    if ay1 > ay0 and ax1 > ax0:
        oy0, ox0 = ay0 - y0, ax0 - x0
        out[oy0:oy0 + (ay1 - ay0), ox0:ox0 + (ax1 - ax0)] = arr[ay0:ay1, ax0:ax1]

    return out


def epsf_to_native_grid(epsf: np.ndarray, upsample_factor: int) -> np.ndarray:
    """
    Native-resolution image of a star centred on a native pixel, made from
    an oversampled ePSF.

    The ePSF already includes the pixel response, so this image is the ePSF
    *sampled* at the native pixel centres. Summing each ``u x u`` block
    instead would convolve with the pixel a second time and give a PSF that
    is too broad. Works for odd and even ``upsample_factor``.

    Parameters
    ----------
    epsf : 2D array, shape (N*u, M*u)
        Oversampled ePSF centred at ``center_index`` of its shape.
    upsample_factor : int
        ``u``, the number of oversampled pixels per native pixel.

    Returns
    -------
    2D array, shape (N, M), normalised to sum 1.
    """
    epsf = np.asarray(epsf, dtype=np.float64)
    if upsample_factor <= 1:
        native = epsf.copy()
    else:
        n_rows = epsf.shape[0] // upsample_factor
        n_cols = epsf.shape[1] // upsample_factor
        sample_rows = center_index(epsf.shape[0]) + (np.arange(n_rows) - center_index(n_rows)) * upsample_factor
        sample_cols = center_index(epsf.shape[1]) + (np.arange(n_cols) - center_index(n_cols)) * upsample_factor
        sample_coords = np.array(np.meshgrid(sample_rows, sample_cols, indexing="ij"))
        native = map_coordinates(epsf, sample_coords, order=3, mode="constant", cval=0.0)

    total = native.sum()
    return native / total if total != 0 else native


def limit_frequencies(epsf: np.ndarray, fwhm: float, cutoff: float = 1.0) -> np.ndarray:
    """
    Remove from an ePSF the structure too fine to be real, on a scale set by
    its FWHM.

    A telescope passes no spatial frequency above ``D / lambda``, and the FWHM
    of its PSF is about ``lambda / D``. Frequencies above about ``1 / fwhm``
    are therefore noise or the imprint of the native pixels, for any filter
    and pixel scale. Frequencies up to ``cutoff / fwhm`` are kept unchanged,
    those above ``1.5 * cutoff / fwhm`` are removed, with a cosine taper in
    between. The total flux is conserved.

    Parameters
    ----------
    epsf : 2D array
        ePSF that goes to zero at the edges (the filter is periodic).
    fwhm : float
        FWHM in pixels of ``epsf``.
    cutoff : float
        Start of the taper, in units of ``1 / fwhm``. Lower is smoother.
        Below 1 it removes real structure and broadens the ePSF; at 2 or more
        most artifacts of the core are left.
    """
    if cutoff <= 0:
        raise ValueError(f"cutoff must be positive, not {cutoff}")
    freq_y, freq_x = np.meshgrid(*[np.fft.fftfreq(n) for n in epsf.shape], indexing="ij")
    start = cutoff / fwhm
    taper = np.clip((np.hypot(freq_y, freq_x) - start) / (0.5 * start), 0.0, 1.0)
    return np.fft.ifft2(np.fft.fft2(epsf) * 0.5 * (1.0 + np.cos(np.pi * taper))).real


# =============================================================================
# RESULTS CONTAINER
# =============================================================================

@dataclass
class RefinementResult:
    """
    History of an iterative ePSF refinement (`EPIBuilder.refine_shifts`).

    Attributes
    ----------
    n_iterations : int
        Number of iterations run.
    shift_corrections : list of (n_stars, 2) arrays
        Change in each star's shift (y, x) at each iteration, in native px.
    total_shifts : list of (n_stars, 2) arrays
        Each star's total shift (y, x) after each iteration, in native px.
    rms_correction_per_iteration : array
        RMS of the shift corrections at each iteration, in native px.
    epsf_fwhm_per_iteration : array
        FWHM of the ePSF, in oversampled pixels. Entry 0 is the initial ePSF.
    epsf_history : list of 2D arrays
        The ePSF after each iteration. Entry 0 is the initial ePSF.
    final_epsf : 2D array
        The last ePSF (equal to `EPIBuilder.current_epsf`).
    converged : bool
        True if the RMS correction fell below the convergence threshold.
    valid_indices : list of int
        Indices of the stars used, in the same order as the per-star arrays.
    residual_rms_per_iteration : array
        RMS of the drizzled residual (the update added to the ePSF) in the
        central region, at each iteration. Once it stops decreasing, the
        data no longer constrain the ePSF any further.
    """
    n_iterations: int
    shift_corrections: List[np.ndarray]
    total_shifts: List[np.ndarray]
    rms_correction_per_iteration: np.ndarray
    epsf_fwhm_per_iteration: np.ndarray
    epsf_history: List[np.ndarray]
    final_epsf: np.ndarray
    converged: bool
    valid_indices: List[int]
    residual_rms_per_iteration: np.ndarray = field(default_factory=lambda: np.array([]))


# =============================================================================
# ePSF BUILDER
# =============================================================================

class EPIBuilder:
    """
    Build an oversampled effective PSF (ePSF) from star cutouts.

    The algorithm is described in the module docstring. In short:
    `refine_shifts` alternates between fitting each star's position and
    flux, and updating the ePSF from the residuals.
    `build_multi_angle_epsf` produces the final ePSF(s), with outlier
    rejection, and saves them.

    Resampling uses the `drizzle` package. Each star's *native* cutout is
    added to one shared `Drizzle` object through its own native -> ePSF
    pixel map, which holds the rescaling, the fitted shift and the
    rotation. Every star's sub-pixel phase therefore contributes directly
    to the oversampled grid.

    This class never modifies the original cutouts. Shifts, weights, fit
    results and pixel maps are kept internally.

    Parameters
    ----------
    cutouts : StarCutouts
        Extracted star cutouts. ``cutouts.upsample_factor`` sets the ePSF
        oversampling.
    norm_radius : float
        Aperture radius (arcsec) used to normalise stars before their flux
        has been fitted. Default 1.0.
    pixfrac : float
        Drizzle drop size, as a fraction of a native pixel, for the per-star
        statistics images. The final stacks default to
        ``min(pixfrac, 1/upsample_factor)``.
    kernel : str
        Drizzle kernel. Default ``"square"``, which leaves no gaps in the
        coverage of each star.

    Typical use
    -----------
    >>> builder = EPIBuilder(cutouts, norm_radius=0.1)
    >>> result = builder.refine_shifts(n_iterations=30, convergence_threshold=1e-3)
    >>> epsfs = builder.build_multi_angle_epsf(output_shape=(15, 15))
    >>> stats = builder.get_fit_statistics()
    >>> mags, q_fit, concentration = stats["mag"], stats["q"], stats["C"]
    """

    DEFAULT_MAX_SHIFT = 5.0  # native px
    DEFAULT_MAX_STEP = 1.0  # native px, largest move of a star in one fit
    DEFAULT_MIN_FIT_SIZE = 5  # data px, smallest side of the fitting patch
    DEFAULT_FIT_ORDER = 3
    DEFAULT_K_SIGMA = 3.0
    DEFAULT_MAXITERS_REJECTION = 10  # it stops earlier when nothing more is rejected
    DEFAULT_MAXITERS = 10
    DEFAULT_NORM_RADIUS = 0.2  # arcsec
    DEFAULT_PIXFRAC = 0.75
    DEFAULT_KERNEL = "square"
    DEFAULT_MODEL_ERROR_FRACTION = 0.5  # allowed fractional ePSF error in outlier rejection
    DEFAULT_PSF_SCATTER = 0.05  # fractional star-to-star PSF differences, in the weights
    DEFAULT_FREQUENCY_LIMIT = 1.0  # units of 1/FWHM, smoothing of the ePSF

    def __init__(self, cutouts: StarCutouts, norm_radius: float = DEFAULT_NORM_RADIUS,
                 pixfrac: float = DEFAULT_PIXFRAC, kernel: str = DEFAULT_KERNEL):
        self.cutouts = cutouts
        self.norm_radius = norm_radius
        self.pixfrac = pixfrac
        self.kernel = kernel
        warnings.filterwarnings("ignore", message="Kernel 'gaussian' is not a flux-conserving kernel")

        self.current_epsf: Optional[np.ndarray] = None
        self._last_refinement: Optional[RefinementResult] = None

        # Final ePSF in the angle-0 frame, set by build_multi_angle_epsf.
        self.epsf_angle0: Optional[np.ndarray] = None

        # Fitting-patch size in units of the FWHM, set by refine_shifts.
        self.fwhm_fraction: Optional[float] = None

        # Whether per-star fine rotations are applied (set by refine_shifts
        # and build_multi_angle_epsf). Used both for the pixel maps and for
        # the models, so the two always agree.
        self._use_fine_rotation: bool = False

        # RMS of the last drizzled residual (residual mode only).
        self._last_residual_rms: Optional[float] = None

        # Internal state. The original cutouts are never modified.
        self._shifts: Dict[int, Tuple[float, float]] = {}
        self._fit_amplitudes: Dict[int, float] = {}
        self._fit_model_offsets: Dict[int, Tuple[float, float]] = {}
        self._failed_fits: Set[int] = set()
        self._initialize_from_cutouts()

    def _initialize_from_cutouts(self) -> None:
        """Reset the internal state and copy the initial shifts from the cutouts."""
        self._shifts.clear()
        self._fit_amplitudes.clear()
        self._fit_model_offsets.clear()
        self._failed_fits.clear()

        self._pixmaps: Dict[int, np.ndarray] = {}
        self._native_weight_working: Dict[int, np.ndarray] = {}
        self._native_flux_scale: Dict[int, float] = {}

        for i, star in enumerate(self.cutouts.stars):
            if star is not None and star.is_valid == 1 and not star.mask:
                if star.shift is not None:
                    self._shifts[i] = star.shift  # native px, (y, x)

    def reset(self) -> None:
        """Reset the internal state to the original cutout values."""
        self._initialize_from_cutouts()
        self.current_epsf = None
        self._last_refinement = None

    # =========================================================================
    # VALID STAR UTILITIES
    # =========================================================================

    def get_valid_indices(self) -> List[int]:
        """Indices of the stars that can be used (valid, unmasked, extracted)."""
        return [
            i for i, star in enumerate(self.cutouts.stars)
            if star is not None
            and star.is_valid == 1
            and not star.mask
            and star.cutout is not None
        ]

    def get_n_valid(self) -> int:
        """Number of usable stars."""
        return len(self.get_valid_indices())

    def _get_shift(self, star_index: int) -> Tuple[float, float]:
        """Current shift (native px, (y, x)) of a star: the internal value, else the cutout's, else (0, 0)."""
        if star_index in self._shifts:
            return self._shifts[star_index]
        star = self.cutouts.stars[star_index]
        if star is not None and star.shift is not None:
            return star.shift
        return (0.0, 0.0)

    # =========================================================================
    # GEOMETRY: ROTATION, PIXEL MAPS, MODELS
    # =========================================================================

    def _native_rotation_angle(self, star_index: int) -> float:
        """
        Rotation (degrees) that the pixel map applies to take this star's
        native frame to the angle-0 ePSF frame: ``best_pa``, minus the
        star's fine rotation when fine rotation is on.

        Both the pixel maps (`_align_star_internal`) and the models
        (`_epsf_in_native_frame`) use this angle, so they always agree.
        """
        star = self.cutouts.stars[star_index]
        angle = star.best_pa if star.best_pa is not None else 0.0
        if self._use_fine_rotation and star.rotation is not None:
            angle -= star.rotation
        return float(angle)

    def _align_star_internal(self,
                             star_index: int,
                             shift: Tuple[float, float],
                             final_angle: float = 0.0,
                             normalize: bool = True,
                             norm_radius: Optional[float] = None) -> None:
        """
        Prepare one star for stacking.

        Sets:

        - ``self._pixmaps[star_index]``: the native -> output-grid pixel map
          (upscale, then shift, then rotate by
          ``_native_rotation_angle - final_angle``);
        - ``self._native_weight_working[star_index]``: a fresh working copy
          of the native weight map (``cutout_wht`` with ``cutout_mask``
          applied). Outlier rejection only ever zeroes entries of this copy;
          it is rebuilt from the originals on every call;
        - ``self._native_flux_scale[star_index]``: ``1 / fitted amplitude``
          once the star has been fitted. Before that, an aperture
          normalisation within ``norm_radius``;
        - ``star.cutout_elaborated_builder`` / ``cutout_wht_elaborated_builder``:
          a single-star drizzle used only by the cross-star rejection of a
          direct stack (see `stack`), and for inspection.

        Parameters
        ----------
        star_index : int
            Index into ``cutouts.stars``.
        shift : (float, float)
            Total shift (y, x) in native pixels.
        final_angle : float
            Orientation of the output frame, in degrees.
        normalize : bool
            Normalise the star's flux (see above).
        norm_radius : float or None
            Aperture radius for the pre-fit normalisation. Default
            ``self.norm_radius``.
        """
        star = self.cutouts.stars[star_index]
        norm_radius = self.norm_radius if norm_radius is None else norm_radius

        epsf_pixels_per_native_pixel = 1.0 / float(star.scale_factor)
        rotation_to_output = self._native_rotation_angle(star_index) - final_angle

        shift_native = np.asarray(shift, dtype=float)
        shift_output = tuple(shift_native * epsf_pixels_per_native_pixel)

        final_size = tuple(int(s) * self.cutouts.upsample_factor for s in self.cutouts.cutout_shape)

        pixmap = build_pixmap(
            shape_in=star.cutout.shape,
            shape_out=final_size,
            shift=shift_output,
            angle_deg=rotation_to_output,
            scale_factor=epsf_pixels_per_native_pixel,
        )

        if star.cutout_wht is not None:
            working_weight = np.asarray(star.cutout_wht, dtype=np.float32).copy()
            working_weight[~np.isfinite(working_weight)] = 0.0
            working_weight[working_weight < 0] = 0.0
        else:
            working_weight = np.ones_like(star.cutout, dtype=np.float32)

        if star.cutout_mask is not None:
            working_weight[star.cutout_mask] = 0.0

        self._pixmaps[star_index] = pixmap
        self._native_weight_working[star_index] = working_weight

        # Single-star drizzle: statistics image for cross-star rejection only.
        driz = Drizzle(kernel=self.kernel, out_shape=final_size, fillval="0.0")
        driz.add_image(
            data=np.asarray(star.cutout, dtype=np.float32),
            exptime=1.0,
            pixmap=pixmap,
            weight_map=working_weight,
            pixfrac=self.pixfrac,
            in_units="cps",
        )
        statistics_image = np.nan_to_num(driz.out_img, nan=0.0).astype(np.float64) / epsf_pixels_per_native_pixel**2
        statistics_weight = np.nan_to_num(driz.out_wht, nan=0.0).astype(np.float64) * epsf_pixels_per_native_pixel**4

        flux_scale = 1.0
        if normalize and star_index in self._fit_amplitudes:
            fitted_amplitude = max(self._fit_amplitudes[star_index], 1e-12)
            flux_scale = 1.0 / fitted_amplitude
            statistics_image = statistics_image * flux_scale
            statistics_weight = statistics_weight / flux_scale**2

        elif normalize:
            covered = statistics_weight > 0
            flux_before = statistics_image[covered].sum() if np.any(covered) else 0.0

            statistics_image, statistics_weight = normalize_cutout(
                cutout=statistics_image,
                cutout_wht=statistics_weight,
                norm_radius=norm_radius,
                final_resolution=self.cutouts.final_resolution,
            )

            flux_after = statistics_image[covered].sum() if np.any(covered) else 1.0
            flux_scale = flux_after / flux_before if flux_before != 0 else 1.0

        self._native_flux_scale[star_index] = flux_scale
        star.cutout_elaborated_builder = statistics_image
        star.cutout_wht_elaborated_builder = statistics_weight

    def _epsf_in_native_frame(self, epsf: np.ndarray, star_index: int, order: int = 3) -> np.ndarray:
        """
        Rotate an angle-0 ePSF (or a centred crop of it) into a star's
        native orientation, about the array centre.

        This undoes the forward rotation of the star's pixel map, so models
        made from the result line up with the native data.
        """
        rotation_angle = self._native_rotation_angle(star_index)
        if rotation_angle == 0.0:
            return np.asarray(epsf, dtype=np.float64)
        return process_cutout(data=epsf, shift=(0.0, 0.0), angle=rotation_angle,
                              scale_factor=1.0, output_shape=epsf.shape, order=order)

    def _scaled_native_data(self, star_index: int) -> Tuple[np.ndarray, float]:
        """
        A star's native cutout in the units it is stacked in.

        Returns
        -------
        scaled_data : 2D array
            ``cutout * data_scale``.
        data_scale : float
            ``flux_scale * scale_factor**2``. ``flux_scale`` removes the
            star's flux; ``scale_factor**2`` converts from per-native-pixel
            to per-oversampled-pixel values.
        """
        star = self.cutouts.stars[star_index]
        data_scale = self._native_flux_scale.get(star_index, 1.0) * float(star.scale_factor) ** 2
        return np.asarray(star.cutout, dtype=np.float64) * data_scale, data_scale

    def _model_on_native_cutout(self, star_index: int, epsf: np.ndarray) -> np.ndarray:
        """
        Model of a star's full native cutout, in the same units as
        `_scaled_native_data`.

        The ePSF is rotated into the star's frame and sampled at every
        native pixel centre, at the offset found by the last fit. The fitted
        amplitude and the flux scale are then applied::

            model = amplitude * flux_scale * ePSF(sampled)

        With ``normalize=True`` (``flux_scale = 1/amplitude``) this reduces
        to the ePSF samples.

        Requires a fit of this star (`_fit_shift_to_original`) against the
        same ``epsf``. Supports ``scale_factor <= 1`` only.
        """
        star = self.cutouts.stars[star_index]
        if star.scale_factor > 1:
            raise NotImplementedError("Residual stacking requires star.scale_factor <= 1.")
        if star_index not in self._fit_model_offsets:
            raise KeyError(f"Star {star_index} has not been fitted yet (call _fit_shift_to_original first).")

        epsf_pixels_per_native_pixel = 1.0 / float(star.scale_factor)
        fitted_offset_x, fitted_offset_y = self._fit_model_offsets[star_index]

        epsf_native_frame = self._epsf_in_native_frame(epsf, star_index)
        epsf_center_row = center_index(epsf_native_frame.shape[0])
        epsf_center_col = center_index(epsf_native_frame.shape[1])

        n_rows, n_cols = star.cutout.shape
        row_offsets_from_star = np.arange(n_rows) - center_index(n_rows) - fitted_offset_y
        col_offsets_from_star = np.arange(n_cols) - center_index(n_cols) - fitted_offset_x
        sample_rows = epsf_center_row + row_offsets_from_star * epsf_pixels_per_native_pixel
        sample_cols = epsf_center_col + col_offsets_from_star * epsf_pixels_per_native_pixel

        sample_coords = np.array(np.meshgrid(sample_rows, sample_cols, indexing="ij"))
        epsf_samples = map_coordinates(epsf_native_frame, sample_coords, order=3,
                                       mode="constant", cval=0.0)

        fitted_amplitude = self._fit_amplitudes.get(star_index, 1.0)
        flux_scale = self._native_flux_scale.get(star_index, 1.0)
        return epsf_samples * fitted_amplitude * flux_scale

    def _refresh_fits(self,
                      epsf: np.ndarray,
                      valid_indices: List[int],
                      fwhm: Optional[float] = None,
                      max_shift: float = DEFAULT_MAX_SHIFT,
                      fit_order: int = DEFAULT_FIT_ORDER,
                      max_step: Optional[float] = DEFAULT_MAX_STEP) -> None:
        """
        Refit every star against ``epsf`` and store the resulting shifts.

        Run this before a residual stack against an ePSF the stars were not
        last fitted to. For example, after `refine_shifts`, whose final
        recentering moves the shifts but not the stored fit offsets.
        """
        if self.fwhm_fraction is None:
            raise ValueError("Call refine_shifts() before building the final ePSF.")

        fwhm = fwhm if fwhm is not None else self.compute_fwhm(epsf)
        for star_index in valid_indices:
            shift_y, shift_x, _ = self._fit_shift_to_original(
                star_index, epsf, fwhm=fwhm, fwhm_fraction=self.fwhm_fraction,
                max_shift=max_shift, fit_order=fit_order, max_step=max_step,
            )
            self._shifts[star_index] = (shift_y, shift_x)

    # =========================================================================
    # ePSF METRICS
    # =========================================================================

    def compute_fwhm(self, epsf: np.ndarray, method: str = 'half_max',
                     n_radial_samples: int = 500, n_angular_samples: int = 360) -> float:
        """
        FWHM of an ePSF from its azimuthally averaged radial profile.

        Parameters
        ----------
        epsf : 2D array
            ePSF centred at ``center_index`` of its shape.
        method : {'half_max', 'gaussian'}
            ``'half_max'`` finds where the spline-interpolated profile crosses
            half its peak. ``'gaussian'`` fits a 1D Gaussian plus offset.
        n_radial_samples, n_angular_samples : int
            Sampling of the radial profile.

        Returns
        -------
        float
            FWHM in pixels of ``epsf``.
        """
        from scipy.interpolate import UnivariateSpline
        from scipy.optimize import brentq

        center = (np.array(epsf.shape) - 1) / 2.0
        r_max = min(center) * 0.95

        r_fine = np.linspace(0, r_max, n_radial_samples)
        theta = np.linspace(0, 2 * np.pi, n_angular_samples, endpoint=False)

        radial_profile = np.zeros(n_radial_samples)
        for i, r in enumerate(r_fine):
            if r == 0:
                radial_profile[i] = map_coordinates(epsf, [[center[0]], [center[1]]],
                                                    order=3, mode='constant')[0]
            else:
                y_coords = center[0] + r * np.sin(theta)
                x_coords = center[1] + r * np.cos(theta)
                values = map_coordinates(epsf, [y_coords, x_coords], order=3, mode='constant')
                radial_profile[i] = np.mean(values)

        if method == 'half_max':
            peak = np.max(radial_profile)
            half_max = peak / 2

            if np.all(radial_profile > half_max):
                return r_max * 2

            spline = UnivariateSpline(r_fine, radial_profile, s=0, k=3)

            above_half = radial_profile > half_max
            first_below_idx = np.argmax(~above_half)
            if first_below_idx == 0:
                return r_fine[0] * 2

            r_low = r_fine[first_below_idx - 1]
            r_high = r_fine[first_below_idx]

            while spline(r_low) < half_max and first_below_idx > 1:
                first_below_idx -= 1
                r_low = r_fine[first_below_idx - 1]

            while spline(r_high) > half_max and first_below_idx < len(r_fine) - 1:
                first_below_idx += 1
                r_high = r_fine[first_below_idx]

            try:
                r_half = brentq(lambda r: spline(r) - half_max, r_low, r_high)
            except ValueError:
                p1, p2 = radial_profile[first_below_idx - 1], radial_profile[first_below_idx]
                r1, r2 = r_fine[first_below_idx - 1], r_fine[first_below_idx]
                r_half = r1 + (half_max - p1) * (r2 - r1) / (p2 - p1) if p1 != p2 else (r1 + r2) / 2

            return 2 * r_half

        from scipy.optimize import curve_fit

        def gaussian(r, amp, sigma, offset):
            return amp * np.exp(-r ** 2 / (2 * sigma ** 2)) + offset

        try:
            p0 = [np.max(radial_profile) - np.min(radial_profile), 2.0, np.min(radial_profile)]
            popt, _ = curve_fit(gaussian, r_fine, radial_profile, p0=p0, maxfev=2000)
            return 2.355 * abs(popt[1])
        except Exception:
            return self.compute_fwhm(epsf, method='half_max')

    def compute_encircled_energy(self,
                                 epsf: np.ndarray,
                                 fractions: List[float] = [0.5, 0.8, 0.9]) -> dict:
        """Radii (in pixels of ``epsf``) that enclose the given fractions of the total flux."""
        center = (np.array(epsf.shape) - 1) / 2.0
        y, x = np.ogrid[:epsf.shape[0], :epsf.shape[1]]
        r = np.sqrt((x - center[1]) ** 2 + (y - center[0]) ** 2)

        sort_idx = np.argsort(r.ravel())
        r_sorted = r.ravel()[sort_idx]
        cumsum = np.cumsum(epsf.ravel()[sort_idx])
        total = cumsum[-1]

        return {frac: r_sorted[min(np.searchsorted(cumsum, frac * total), len(r_sorted) - 1)]
                for frac in fractions}

    # =========================================================================
    # OUTLIER REJECTION
    # =========================================================================

    def _reject_native_outliers(self,
                                star_index: int,
                                model: np.ndarray,
                                rejection_mode: Literal['weighted', 'mad'],
                                k_sigma: float,
                                maxiters_rejection: int,
                                model_error_fraction: float) -> int:
        """
        Sigma-clip one star's native pixels against the current model.

        Normalised residuals are computed as::

            chi = (data - model) / sqrt(var_noise + (model_error_fraction * model)**2)

        Pixels with ``|chi - median| > k_sigma * spread`` are then clipped
        iteratively. ``spread`` is ``1.4826 * MAD`` for ``'mad'`` and the
        standard deviation for ``'weighted'``. The model-error term keeps
        bright cores from being rejected only because the ePSF is slightly
        imperfect. The robust spread also absorbs a badly scaled weight map.

        Rejected pixels get zero weight in ``self._native_weight_working``.
        The original cutouts are not touched.

        Returns
        -------
        int
            Number of native pixels rejected.
        """
        scaled_data, data_scale = self._scaled_native_data(star_index)
        native_weight = self._native_weight_working[star_index]

        keep = native_weight > 0
        variance = np.full(native_weight.shape, np.inf)
        variance[keep] = data_scale**2 / native_weight[keep] + (model_error_fraction * model[keep]) ** 2
        normalized_residual = (scaled_data - model) / np.sqrt(variance)

        for _ in range(max(1, maxiters_rejection)):
            usable = keep & np.isfinite(normalized_residual)
            if usable.sum() < 10:
                break
            values = normalized_residual[usable]
            center = np.median(values)
            if rejection_mode == 'mad':
                spread = 1.4826 * np.median(np.abs(values - center))
            else:
                spread = np.std(values)
            if not np.isfinite(spread) or spread <= 0:
                break
            outliers = usable & (np.abs(normalized_residual - center) > k_sigma * spread)
            if not outliers.any():
                break
            keep &= ~outliers

        n_rejected = int(np.sum((native_weight > 0) & ~keep))
        native_weight[~keep] = 0.0
        return n_rejected

    def _reject_cross_star_outliers(self,
                                    valid_indices: List[int],
                                    rejection_mode: Literal['weighted', 'mad'],
                                    k_sigma: float,
                                    maxiters_rejection: int,
                                    verbose: bool) -> np.ndarray:
        """
        Cross-star rejection on the output grid. Used only by a *direct*
        stack (no ``base_epsf``).

        For each output pixel, every star's single-star drizzle is compared
        with the median (``'mad'``) or the weighted mean (``'weighted'``)
        across stars. Outliers are mapped back to the native pixel whose
        centre lands on that output pixel and get zero weight.

        Warning
        -------
        In the core, the stars' single-star images differ because of their
        sub-pixel phase as well as from real outliers. This rejection
        therefore removes real core samples, and which ones depends on
        phase. Use it only for a rough first stack. Residual mode
        (`_reject_native_outliers`) does not have this problem.

        Returns
        -------
        (n_stars, ny, nx) array
            Pruned statistics weights, for inspection.
        """
        final_size = tuple(int(s) * self.cutouts.upsample_factor for s in self.cutouts.cutout_shape)

        stat_images = np.nan_to_num(
            np.stack([self.cutouts.stars[i].cutout_elaborated_builder for i in valid_indices], axis=0),
            nan=0.0,
        ).astype(np.float64)
        stat_weights = np.stack(
            [np.nan_to_num(self.cutouts.stars[i].cutout_wht_elaborated_builder, nan=0.0) for i in valid_indices],
            axis=0,
        ).astype(np.float64)
        stat_weights[stat_weights < 0] = 0.0

        for iteration in range(max(1, maxiters_rejection)):
            active = stat_weights > 0
            n_active_before = int(np.sum(active))
            if n_active_before == 0:
                break

            if rejection_mode == 'mad':
                masked = np.where(active, stat_images, np.nan)
                with warnings.catch_warnings():
                    warnings.filterwarnings('ignore', message='All-NaN slice encountered',
                                            category=RuntimeWarning)
                    with np.errstate(invalid='ignore'):
                        center = np.nanmedian(masked, axis=0)
                        sigma = 1.4826 * np.nanmedian(np.abs(masked - center[None, ...]), axis=0)
            else:
                with np.errstate(invalid='ignore', divide='ignore'):
                    wsum = np.sum(stat_weights, axis=0)
                    center = np.divide(np.sum(stat_weights * stat_images, axis=0), wsum,
                                       out=np.zeros(final_size), where=wsum > 0)
                    resid = np.where(active, stat_images - center[None, ...], np.nan)
                    with warnings.catch_warnings():
                        warnings.filterwarnings('ignore', category=RuntimeWarning)
                        sigma = np.nanstd(resid, axis=0)

            n_contrib = np.sum(active, axis=0)
            sigma = np.where((sigma > 0) & np.isfinite(sigma) & (n_contrib >= 2), sigma, np.inf)

            deviation = np.abs(stat_images - center[None, ...])
            outliers = active & (deviation > k_sigma * sigma[None, ...])

            if not np.any(outliers):
                if verbose:
                    print(f"  Rejection converged after {iteration + 1} iteration(s)")
                break

            for pos, star_index in enumerate(valid_indices):
                star_outliers = outliers[pos]
                if not np.any(star_outliers):
                    continue

                stat_weights[pos][star_outliers] = 0.0
                stat_images[pos][star_outliers] = 0.0

                pixmap = self._pixmaps[star_index]
                out_x = np.round(pixmap[..., 0]).astype(int)
                out_y = np.round(pixmap[..., 1]).astype(int)
                in_bounds = (
                    (out_x >= 0) & (out_x < final_size[1]) &
                    (out_y >= 0) & (out_y < final_size[0])
                )
                native_reject = np.zeros(out_x.shape, dtype=bool)
                native_reject[in_bounds] = star_outliers[out_y[in_bounds], out_x[in_bounds]]
                self._native_weight_working[star_index][native_reject] = 0.0

            n_active_after = int(np.sum(stat_weights > 0))
            if verbose:
                print(f"  Iter {iteration + 1}: rejected {n_active_before - n_active_after} pixel-contribution(s)")
            if n_active_after == n_active_before:
                break

        return stat_weights

    # =========================================================================
    # STACKING
    # =========================================================================

    def stack(self,
              rejection_mode: Literal['none', 'weighted', 'mad'] = 'mad',
              k_sigma: float = DEFAULT_K_SIGMA,
              stack_kernel: Optional[str] = None,
              stack_pixfrac: Optional[float] = None,
              maxiters_rejection: int = DEFAULT_MAXITERS_REJECTION,
              remove_background: bool = True,
              base_epsf: Optional[np.ndarray] = None,
              model_epsf: Optional[np.ndarray] = None,
              weight_mode: Literal['pixel', 'star'] = 'pixel',
              model_error_fraction: float = DEFAULT_MODEL_ERROR_FRACTION,
              frequency_limit: Optional[float] = DEFAULT_FREQUENCY_LIMIT,
              psf_scatter: float = DEFAULT_PSF_SCATTER,
              verbose: bool = True) -> np.ndarray:
        """
        Combine all stars prepared by `_align_star_internal` into one ePSF.

        Every star's native data go through their own pixel map into one
        shared `Drizzle` object, in a single pass, so the stars' different
        sub-pixel phases fill the oversampled grid.

        Two modes:

        - **Direct** (``base_epsf=None``): drizzle the flux-normalised data.
          The result is the ePSF convolved with the drizzle kernel. Use it
          only for the initial ePSF. Rejection here is the cross-star
          version (`_reject_cross_star_outliers`), which has a phase bias.
        - **Residual** (``base_epsf`` given): drizzle ``data - model`` and
          return ``base_epsf + drizzled residual``, the Anderson & King
          update. The kernel only smooths the correction, so it does not
          broaden the result. Rejection is a sigma clip of each star's
          native residuals (`_reject_native_outliers`). Every star must have
          been fitted against ``base_epsf``.

        Parameters
        ----------
        rejection_mode : {'none', 'weighted', 'mad'}
            Outlier rejection (see the two modes above).
        k_sigma : float
            Clipping threshold.
        stack_kernel : str or None
            Drizzle kernel for the combination. Default ``self.kernel``.
        stack_pixfrac : float or None
            Drop size for the combination, as a fraction of a native pixel.
            Default ``self.pixfrac``.
        maxiters_rejection : int
            Maximum number of clipping iterations.
        remove_background : bool
            Subtract a sigma-clipped background from the result.
        base_epsf : 2D array or None
            Current ePSF, the same shape as the output grid. Turns on
            residual mode.
        model_epsf : 2D array or None
            The same ePSF as ``base_epsf`` in the **angle-0** frame, which is
            the frame the star models are built from. Needed when
            ``base_epsf`` is rotated to another output angle. Default:
            ``base_epsf``.
        weight_mode : {'pixel', 'star'}
            ``'pixel'`` uses the native weight map pixel by pixel.
            ``'star'`` gives each star one weight (the median of its weight
            map) and uses the weight map only as a mask. Use this when the
            weights include the star's own Poisson noise, which would
            otherwise make the weighting depend on phase in the core.
        model_error_fraction : float
            Fractional model error allowed in residual-mode rejection. If it
            is too small (e.g. 0.05), good core pixels are rejected because
            the PSF of the star is slightly different from the ePSF.
        frequency_limit : float or None
            Residual mode only: smooth the updated ePSF by removing the
            frequencies above ``frequency_limit / FWHM`` (`limit_frequencies`).
            The drizzle kernel hardly sees patterns finer than a native
            pixel, so without this they are barely corrected and noise builds
            up in the core. None turns it off.
        psf_scatter : float
            Residual mode only: fractional difference between the PSFs of
            single stars, added to the noise of each pixel in the weights::

                variance = var_noise + (psf_scatter * model)**2

            With 0 the weights are the noise only, and grow as the flux
            squared: the few brightest stars decide the core alone, together
            with their non-linearity and their local PSF. With this term all
            the well-exposed stars count about the same in the core, while the
            wings are still weighted by the noise.
        verbose : bool
            Print progress.

        Returns
        -------
        2D array
            The ePSF on the oversampled grid, normalised to sum 1.
        """
        stack_pixfrac = stack_pixfrac if stack_pixfrac is not None else self.pixfrac
        stack_kernel = stack_kernel if stack_kernel is not None else self.kernel
        
        residual_mode = base_epsf is not None

        if verbose:
            mode_name = "residual" if residual_mode else "direct"
            print(f"  Stack ({mode_name}): kernel={stack_kernel}, pixfrac={stack_pixfrac:.3f}, "
                  f"rejection={rejection_mode}")

        valid_indices = [
            i for i in self.get_valid_indices()
            if i in self._pixmaps and i not in self._failed_fits
        ]
        if len(valid_indices) == 0:
            raise ValueError("No aligned stars available for stacking (call _align_star_internal first)")

        final_size = tuple(int(s) * self.cutouts.upsample_factor for s in self.cutouts.cutout_shape)
        if residual_mode and tuple(base_epsf.shape) != final_size:
            raise ValueError(f"base_epsf has shape {base_epsf.shape}, expected {final_size}")

        # --- Models and outlier rejection -----------------------------------
        models: Dict[int, np.ndarray] = {}
        pruned_stat_weights = None

        if residual_mode:
            if model_epsf is None:
                model_epsf = base_epsf
            n_rejected_total = 0
            for star_index in valid_indices:
                models[star_index] = self._model_on_native_cutout(star_index, model_epsf)
                if rejection_mode != 'none':
                    n_rejected_total += self._reject_native_outliers(
                        star_index, models[star_index], rejection_mode,
                        k_sigma, maxiters_rejection, model_error_fraction,
                    )
            if verbose and rejection_mode != 'none':
                n_total = sum(int(np.sum(np.asarray(self.cutouts.stars[i].cutout_wht) > 0))
                              if self.cutouts.stars[i].cutout_wht is not None
                              else self.cutouts.stars[i].cutout.size
                              for i in valid_indices)
                print(f"  Rejected {n_rejected_total} native px "
                      f"({100.0 * n_rejected_total / max(n_total, 1):.2f}%)")

        elif rejection_mode != 'none' and len(valid_indices) >= 3:
            pruned_stat_weights = self._reject_cross_star_outliers(
                valid_indices, rejection_mode, k_sigma, maxiters_rejection, verbose,
            )

        # --- Weights: relative to the largest per-star weight scale ---------
        data_scales = {i: self._scaled_native_data(i)[1] for i in valid_indices}
        max_inverse_scale_squared = max(1.0 / data_scales[i] ** 2 for i in valid_indices)

        # --- Shared drizzle combination -------------------------------------
        driz = Drizzle(kernel=stack_kernel, out_shape=final_size, fillval="0.0")
        for star_index in valid_indices:
            scaled_data, data_scale = self._scaled_native_data(star_index)
            if residual_mode:
                scaled_data = scaled_data - models[star_index]

            native_weight = np.asarray(self._native_weight_working[star_index], dtype=np.float64)
            if weight_mode == 'star':
                good = native_weight > 0
                star_weight = float(np.median(native_weight[good])) if np.any(good) else 0.0
                native_weight = np.where(good, star_weight, 0.0)

            # Inverse variance of the scaled data, rescaled so the largest factor is ~1.
            weight_map = native_weight * (1.0 / data_scale**2)
            if residual_mode and psf_scatter > 0:
                weight_map = weight_map / (1.0 + weight_map * (psf_scatter * models[star_index]) ** 2)
            weight_map = weight_map / max_inverse_scale_squared

            driz.add_image(
                data=scaled_data.astype(np.float32),
                exptime=1.0,
                pixmap=self._pixmaps[star_index],
                weight_map=weight_map.astype(np.float32),
                pixfrac=stack_pixfrac,
                in_units="cps",
            )

        drizzled = np.nan_to_num(driz.out_img, nan=0.0).astype(np.float64)
        n_border = final_size[0] // 4
        central_region = (slice(n_border, -n_border), slice(n_border, -n_border))

        if residual_mode:
            # Empty output pixels received a zero correction, so the base value is kept.
            stacked = base_epsf + drizzled
            if frequency_limit is not None:
                stacked = limit_frequencies(stacked, self.compute_fwhm(base_epsf), frequency_limit)
            self._last_residual_rms = float(np.std(drizzled[central_region]))
            if verbose:
                print(f"  Residual RMS (central region): {self._last_residual_rms:.3e}")
        else:
            stacked = drizzled
            self._last_residual_rms = None
            holes = ~(driz.out_wht > 0)
            if verbose:
                print(f"  Empty output pixels in central region: {holes[central_region].mean():.2%}")
            if np.any(holes):
                with_nans = stacked.copy()
                with_nans[holes] = np.nan
                stacked = np.nan_to_num(interpolate_replace_nans(with_nans, Gaussian2DKernel(1.0)))

        if remove_background:
            __, background, __ = sigma_clipped_stats(stacked)
            stacked = stacked - background

        stacked = stacked / np.sum(stacked)

        # Keep the pruned weights for inspection.
        for pos, star_index in enumerate(valid_indices):
            star = self.cutouts.stars[star_index]
            if pruned_stat_weights is not None:
                star.cutout_wht_elaborated_builder = pruned_stat_weights[pos]
            star.cutout_weights_rej_builder = np.asarray(self._native_weight_working[star_index],
                                                         dtype=np.float32)

        return stacked

    # =========================================================================
    # SHIFT FITTING
    # =========================================================================

    def _record_failed_fit(self, star_index: int, data_patch: np.ndarray):
        """Mark a fit as failed so the star is left out of the stacks. Returns the fit's fallback outputs."""
        self._fit_amplitudes[star_index] = 1e-12
        self._fit_model_offsets[star_index] = (0.0, 0.0)
        self._failed_fits.add(star_index)
        return 0.0, 0.0, (data_patch, np.zeros_like(data_patch))

    def _fit_shift_to_original(self,
                               star_index: int,
                               epsf: np.ndarray,
                               fwhm: float,
                               fwhm_fraction: float = 3.0,
                               max_shift: float = DEFAULT_MAX_SHIFT,
                               fit_order: int = DEFAULT_FIT_ORDER,
                               max_step: Optional[float] = None
                               ) -> Tuple[float, float, Tuple[np.ndarray, np.ndarray]]:
        """
        Fit one star's sub-pixel position and flux with the ePSF.

        The ePSF already includes the pixel response, so the model of a
        native pixel is the ePSF **sampled** at that pixel's centre, not
        integrated over the pixel::

            model[r, c] = amplitude * u**2 * ePSF(center + ((r, c) - patch_center - offset) * u)

        Here ``u`` is the number of ePSF pixels per data pixel.

        Steps
        -----
        1. Cut a square fitting patch, about ``fwhm_fraction * fwhm`` wide,
           around the cutout centre. When the star's pixels are finer than
           the ePSF grid (``scale_factor > 1``), sum them into ePSF-sized
           pixels first.
        2. Rotate a centred crop of the ePSF into the star's native
           orientation (`_epsf_in_native_frame`).
        3. Minimise the weighted squared residual over (offset_x, offset_y)
           with Powell. At each trial offset the amplitude is solved
           linearly. The background is fixed at 0, so the cutouts should be
           background-subtracted. If Powell fails, the offset comes from a
           2D Gaussian centroid.

        Side effects
        ------------
        Stores the amplitude in ``self._fit_amplitudes`` and the offset in
        ``self._fit_model_offsets`` (data pixels, model frame). Adds the
        star to ``self._failed_fits`` if it cannot be fitted, or removes it
        if the fit succeeds.

        Parameters
        ----------
        star_index : int
            Index into ``cutouts.stars``.
        epsf : 2D array
            ePSF in the angle-0 frame, normalised to sum 1.
        fwhm : float
            ePSF FWHM in ePSF pixels. Sets the patch size.
        fwhm_fraction : float
            Patch size in units of the FWHM.
        max_shift : float
            Bound on the fitted offset, in native pixels.
        fit_order : int
            Spline order for the rotation and for sampling the ePSF.
        max_step : float or None
            If given, the search starts at the star's current shift and may
            move at most this far from it (native pixels, per axis), still
            within ``max_shift``. This keeps a crowded star from jumping to a
            neighbour. None searches the whole ``max_shift`` box from 0.

        Returns
        -------
        shift_y, shift_x : float
            Total alignment shift in native pixels (minus the fitted offset).
        (data_patch, model_patch) : tuple of 2D arrays
            The fitted data and the best-fit model, for diagnostics.
        """
        star = self.cutouts.stars[star_index]
        if star is None or star.cutout is None:
            raise ValueError("Star is not extracted, cannot fit.")

        scale_factor = float(star.scale_factor)
        epsf_pixels_per_native_pixel = 1.0 / scale_factor
        upsample_factor = self.cutouts.upsample_factor

        # ------------------------------------------------------------------
        # 1. Data patch
        # ------------------------------------------------------------------
        if scale_factor > 1:
            if not np.isclose(scale_factor, round(scale_factor)):
                raise NotImplementedError(f"star.scale_factor is {scale_factor}, which is not an integer")
            data_block_size = int(round(scale_factor))
            image = block_reduce(star.cutout, data_block_size, func=np.sum)
            image_weight = (block_reduce(star.cutout_wht, data_block_size, func=harmonic_mean_weight)
                            if star.cutout_wht is not None else None)
            image_mask = (block_reduce(star.cutout_mask, data_block_size, func=np.min)
                          if star.cutout_mask is not None else None)
        else:
            data_block_size = 1
            image = star.cutout
            image_weight = star.cutout_wht
            image_mask = star.cutout_mask

        epsf_pixels_per_data_pixel = epsf_pixels_per_native_pixel * data_block_size

        # The FWHM is measured on the ePSF grid; scale_factor converts it to native px.
        interpolation_margin = int(np.ceil(fit_order / 2.0)) + 2
        max_offset_data_px = max_shift / data_block_size
        shift_margin = int(np.ceil(max_shift * epsf_pixels_per_native_pixel)) + interpolation_margin
        patch_half_width = max(int(round((fwhm * fwhm_fraction * scale_factor / data_block_size - 1) / 2)),
                               self.DEFAULT_MIN_FIT_SIZE // 2)
        patch_size = 2 * patch_half_width + (2 if image.shape[0] % 2 == 0 else 1)

        if image.shape[0] != image.shape[1]:
            return self._record_failed_fit(star_index, np.zeros((patch_size, patch_size)))

        image_center = (center_index(image.shape[0]), center_index(image.shape[1]))
        patch_shape = (patch_size, patch_size)

        data_patch = extract_centered_symmetric(image, center_rc=image_center, shape=patch_shape).astype(np.float64)

        if image_mask is not None:
            mask_patch = extract_centered_symmetric(image_mask, center_rc=image_center, shape=patch_shape).astype(bool)
        else:
            mask_patch = np.zeros_like(data_patch, dtype=bool)

        if image_weight is not None:
            weight_patch = extract_centered_symmetric(image_weight, center_rc=image_center,
                                                      shape=patch_shape).astype(np.float64)
            weight_patch[~np.isfinite(weight_patch)] = 0.0
            weight_patch[weight_patch < 0] = 0.0
        else:
            weight_patch = np.ones_like(data_patch, dtype=np.float64)

        weight_patch[mask_patch] = 0.0
        usable_pixels = weight_patch > 0

        if not np.any(usable_pixels):
            return self._record_failed_fit(star_index, data_patch)

        normalized_weight = weight_patch / np.sum(weight_patch)

        # ------------------------------------------------------------------
        # 2. ePSF crop, big enough for the patch plus the largest shift
        # ------------------------------------------------------------------
        epsf_center = (center_index(epsf.shape[0]), center_index(epsf.shape[1]))
        epsf_center_is_integer = np.isclose(epsf_center[0] % 1.0, 0.0)

        integer_upsampling = max(1, int(round(epsf_pixels_per_native_pixel)))

        crop_size_from_fwhm = int(np.ceil((fwhm * fwhm_fraction - 1) / 2 + max_shift * upsample_factor)) \
            + interpolation_margin
        crop_size = max(
            int(np.ceil(crop_size_from_fwhm / upsample_factor)) * upsample_factor,
            max(patch_size, 3) * integer_upsampling,
            patch_size * int(np.ceil(epsf_pixels_per_data_pixel)) + 2 * shift_margin,
        )
        if (crop_size % 2 == 1) != epsf_center_is_integer:
            crop_size += 1

        epsf_crop = extract_centered_symmetric(epsf, center_rc=epsf_center, shape=(crop_size, crop_size))
        epsf_crop_native_frame = self._epsf_in_native_frame(epsf_crop, star_index, order=fit_order)

        crop_center_row = center_index(epsf_crop_native_frame.shape[0])
        crop_center_col = center_index(epsf_crop_native_frame.shape[1])
        pixel_offsets_from_patch_center = np.arange(patch_size) - center_index(patch_size)

        def build_model(offset_x: float, offset_y: float) -> np.ndarray:
            """Unit-amplitude model of the patch for a star offset (data px) from the patch centre."""
            sample_rows = crop_center_row + (pixel_offsets_from_patch_center - offset_y) * epsf_pixels_per_data_pixel
            sample_cols = crop_center_col + (pixel_offsets_from_patch_center - offset_x) * epsf_pixels_per_data_pixel
            sample_coords = np.array(np.meshgrid(sample_rows, sample_cols, indexing="ij"))
            epsf_samples = map_coordinates(epsf_crop_native_frame, sample_coords, order=fit_order,
                                           mode="constant", cval=0.0)
            # Point samples of an ePSF normalised on its own grid: times u**2 so the model sums to ~1.
            return epsf_samples * epsf_pixels_per_data_pixel ** 2

        # ------------------------------------------------------------------
        # 3. Fit: linear amplitude, non-linear offset, background fixed at 0
        # ------------------------------------------------------------------
        def solve_amplitude(model: np.ndarray) -> float:
            """Weighted least-squares amplitude: sum(w m d) / sum(w m^2), clipped at 0."""
            model_values = model[usable_pixels]
            data_values = data_patch[usable_pixels]
            weight_values = weight_patch[usable_pixels]
            denominator = np.sum(weight_values * model_values ** 2)
            if model_values.size == 0 or denominator <= 0:
                return 1.0
            amplitude = float(np.sum(weight_values * model_values * data_values) / denominator)
            return amplitude if np.isfinite(amplitude) and amplitude >= 0 else 0.0

        def objective(offsets: np.ndarray) -> float:
            model = build_model(offsets[0], offsets[1])
            residual = data_patch - solve_amplitude(model) * model
            return float(np.sum(normalized_weight * residual ** 2))

        start = np.zeros(2)  # (x, y), data px
        lower, upper = np.full(2, -max_offset_data_px), np.full(2, max_offset_data_px)
        if max_step is not None:
            shift_y0, shift_x0 = self._get_shift(star_index)
            start = np.clip(-np.array([shift_x0, shift_y0], dtype=float) / data_block_size, lower, upper)
            step = max_step / data_block_size
            lower, upper = np.maximum(lower, start - step), np.minimum(upper, start + step)

        result = minimize(objective, x0=start, method='Powell', bounds=list(zip(lower, upper)))

        if result.success:
            offset_x, offset_y = float(result.x[0]), float(result.x[1])
        else:
            # Fallback: 2D Gaussian centroid of the patch.
            centroid_error = None
            if image_weight is not None:
                with np.errstate(divide='ignore', invalid='ignore'):
                    centroid_error = np.sqrt(1.0 / (weight_patch + 1e-50))
                    finite = np.isfinite(centroid_error)
                    if np.any(finite):
                        centroid_error[~finite] = np.nanmax(centroid_error[finite])
                    else:
                        centroid_error = None
            centroid_x, centroid_y = centroid_2dg(data_patch, error=centroid_error, mask=mask_patch)
            offset_x = float(centroid_x - center_index(patch_size))
            offset_y = float(centroid_y - center_index(patch_size))

        best_model = build_model(offset_x, offset_y)
        best_amplitude = solve_amplitude(best_model)

        self._fit_amplitudes[star_index] = max(float(best_amplitude), 1e-12)
        self._fit_model_offsets[star_index] = (offset_x, offset_y)
        self._failed_fits.discard(star_index)

        # Star offset in the model frame (data px) -> total alignment shift (native px).
        return (-offset_y * data_block_size,
                -offset_x * data_block_size,
                (np.where(usable_pixels, data_patch, np.nan), best_model * best_amplitude))

    # =========================================================================
    # ePSF RECENTERING
    # =========================================================================

    def _recenter_epsf(self,
                       epsf: np.ndarray,
                       fwhm: float,
                       fwhm_fraction: float = 1.0,
                       order: int = 3,
                       max_iter: int = 10,
                       shift_tol: float = 1e-4) -> Tuple[np.ndarray, Tuple[float, float]]:
        """
        Shift the ePSF so its 2D-Gaussian centroid sits at the array centre.

        The target is fixed by the array shape: an odd size means a
        pixel-centred target, an even size an inter-pixel one. The centroid
        is measured in a window of matching parity, about
        ``2 * fwhm_fraction * fwhm`` wide. The step is repeated until it is
        below ``shift_tol``. Each step reapplies the *cumulative* offset to
        the original array, so the result is interpolated only once.

        Returns
        -------
        recentered_epsf : 2D array
        offset : (float, float)
            The (y, x) centroid offset that was removed, in ePSF pixels.
        """
        epsf = np.asarray(epsf, dtype=np.float64)
        epsf_copy = epsf.copy()
        epsf_copy[~np.isfinite(epsf_copy)] = 0.0

        ny, nx = epsf_copy.shape
        cy, cx = (np.array(epsf_copy.shape, dtype=float) - 1.0) / 2.0

        want_odd_y, want_odd_x = (ny % 2 == 1), (nx % 2 == 1)
        if want_odd_y != want_odd_x:
            raise ValueError(f"epsf shape {epsf_copy.shape} has mixed odd/even axes.")
        want_odd = want_odd_y

        if np.maximum(epsf_copy, 0.0).sum() <= 0:
            return epsf_copy.copy(), (0.0, 0.0)

        half_width = max(fwhm_fraction * fwhm, 2.0)
        box_size = int(np.ceil(2 * half_width)) + 1
        if want_odd != (box_size % 2 == 1):
            box_size += 1

        y0 = int(np.floor(cy - (box_size - 1) / 2.0))
        x0 = int(np.floor(cx - (box_size - 1) / 2.0))

        def measure_offset(image: np.ndarray) -> Optional[Tuple[float, float]]:
            core = extract_centered_symmetric(image, (cy, cx), (box_size, box_size))
            if core.sum() <= 0:
                return None
            try:
                x_local, y_local = centroid_2dg(core)
            except Exception:
                return None
            if not (np.isfinite(x_local) and np.isfinite(y_local)):
                return None
            return (y_local + y0 - cy, x_local + x0 - cx)

        current = epsf_copy
        total_offset_y, total_offset_x = 0.0, 0.0

        for _ in range(max_iter):
            measured = measure_offset(current)
            if measured is None:
                if total_offset_y == 0.0 and total_offset_x == 0.0:
                    return epsf.copy(), (0.0, 0.0)
                break

            offset_y, offset_x = measured
            if np.hypot(offset_y, offset_x) < shift_tol:
                break

            total_offset_y += offset_y
            total_offset_x += offset_x
            current = process_cutout(
                data=epsf_copy,
                shift=(-total_offset_y, -total_offset_x),
                angle=0.0,
                scale_factor=1.0,
                output_shape=epsf_copy.shape,
                order=order,
            )

        if total_offset_y == 0.0 and total_offset_x == 0.0:
            return epsf_copy.copy(), (0.0, 0.0)
        return current, (total_offset_y, total_offset_x)

    def _propagate_epsf_recentering_to_shifts(self,
                                              offset_epsf: Tuple[float, float],
                                              star_indices: Optional[List[int]] = None) -> None:
        """
        Apply an ePSF recentering to the stored native-pixel shifts, so that
        the shifts stay consistent with the recentered ePSF.

        Parameters
        ----------
        offset_epsf : (float, float)
            (y, x) offset returned by `_recenter_epsf`, in ePSF pixels.
        star_indices : list of int or None
            Stars to update. Default: all valid stars.
        """
        if star_indices is None:
            star_indices = self.get_valid_indices()

        offset_epsf = np.asarray(offset_epsf, dtype=float)
        for star_index in star_indices:
            star = self.cutouts.stars[star_index]
            old_shift = np.asarray(self._get_shift(star_index), dtype=float)
            new_shift = old_shift - offset_epsf * float(star.scale_factor)
            self._shifts[star_index] = (float(new_shift[0]), float(new_shift[1]))

    def _native_background(self, star_index: int, fwhm_native: float, r_in_fwhm: float = 4.0) -> float:
        """
        Sigma-clipped median of a star's native cutout outside
        ``r_in_fwhm * fwhm_native`` (masked and zero-weight pixels
        excluded). A diagnostic helper; the pipeline does not use it.
        """
        star = self.cutouts.stars[star_index]
        img = np.asarray(star.cutout, dtype=np.float64)
        yy, xx = np.indices(img.shape)
        r = np.hypot(yy - center_index(img.shape[0]), xx - center_index(img.shape[1]))
        sel = r > r_in_fwhm * fwhm_native
        if star.cutout_mask is not None:
            sel &= ~star.cutout_mask.astype(bool)
        if star.cutout_wht is not None:
            sel &= star.cutout_wht > 0
        if sel.sum() < 10:
            return 0.0
        __, med, __ = sigma_clipped_stats(img[sel], sigma=3.0)
        return float(med)

    # =========================================================================
    # ITERATIVE REFINEMENT
    # =========================================================================

    def refine_shifts(self,
                      n_iterations: int = DEFAULT_MAXITERS,
                      rejection_mode: Literal['none', 'weighted', 'mad'] = 'mad',
                      k_sigma: float = DEFAULT_K_SIGMA,
                      max_shift: float = DEFAULT_MAX_SHIFT,
                      fit_order: int = DEFAULT_FIT_ORDER,
                      max_step: Optional[float] = DEFAULT_MAX_STEP,
                      maxiters_rejection: int = DEFAULT_MAXITERS_REJECTION,
                      convergence_threshold: float = 1e-3,
                      fwhm_fraction: float = 3,
                      recenter_epsf: bool = True,
                      remove_background: bool = True,
                      normalize: bool = True,
                      initial_rejection_mode: Optional[Literal['none', 'weighted', 'mad']] = None,
                      weight_mode: Literal['pixel', 'star'] = 'pixel',
                      model_error_fraction: float = DEFAULT_MODEL_ERROR_FRACTION,
                      frequency_limit: Optional[float] = DEFAULT_FREQUENCY_LIMIT,
                      psf_scatter: float = DEFAULT_PSF_SCATTER,
                      verbose: bool = True) -> RefinementResult:
        """
        Refine the star positions and the ePSF together (Anderson & King
        style).

        1. Initial ePSF: a direct stack at the initial shifts, rejecting
           with ``initial_rejection_mode`` (default "mad"), optionally recentered.
        2. Each iteration:

           a. fit every star's offset and flux against the current ePSF
              (`_fit_shift_to_original`);
           b. rebuild the pixel maps at the new shifts and set each star's
              flux scale to ``1 / amplitude``;
           c. update the ePSF from the residuals (`stack` with
              ``base_epsf``), sigma-clipping each star's native residuals
              (``rejection_mode``);
           d. optionally recenter the ePSF.

        3. Stop when the RMS shift correction is below
           ``convergence_threshold``. In practice, stop once the residual RMS
           (``result.residual_rms_per_iteration``) stops falling. Beyond that
           point the data no longer constrain the solution. Positions and
           ePSF shape then trade against each other (a phase-dependent
           position shift plus a matching change of shape fits equally
           well), and the solution only drifts slowly.

        At the end, the last recentering offset is applied to the shifts so
        they match ``self.current_epsf``. Fit offsets are not refreshed;
        `build_multi_angle_epsf` refits before stacking.

        Parameters
        ----------
        n_iterations : int
            Maximum number of iterations.
        rejection_mode : {'none', 'weighted', 'mad'}
            Native residual rejection in the iterations.
        k_sigma : float
            Clipping threshold.
        max_shift : float
            Bound on the fitted offsets, in native px.
        fit_order : int
            Spline order used in the fit.
        max_step : float or None
            Largest move of a star in one iteration, in native px (see
            `_fit_shift_to_original`). None turns the limit off.
        maxiters_rejection : int
            Maximum number of clipping iterations per stack.
        convergence_threshold : float
            Stop when the RMS shift correction (native px) is below this.
        fwhm_fraction : float
            Fitting-patch size in units of the ePSF FWHM.
        recenter_epsf : bool
            Recenter the ePSF after each update.
        remove_background : bool
            Subtract a sigma-clipped background from each stack.
        normalize : bool
            Normalise each star's flux (aperture before the first fit,
            fitted amplitude afterwards).
        initial_rejection_mode : {'none', 'weighted', 'mad'}
            Rejection for the initial direct stack.
        weight_mode : {'pixel', 'star'}
            See `stack`.
        model_error_fraction : float
            Fractional model error allowed in the rejection (see `stack`).
        frequency_limit : float or None
            Smoothing of the ePSF at each update (see `stack`).
        psf_scatter : float
            Star-to-star PSF differences, in the weights (see `stack`).
        verbose : bool
            Print progress.

        Returns
        -------
        RefinementResult
        """
        self._initialize_from_cutouts()
        self._use_fine_rotation = False
        self.fwhm_fraction = fwhm_fraction

        if initial_rejection_mode is None:
            initial_rejection_mode = rejection_mode

        valid_indices = self.get_valid_indices()
        n_valid = len(valid_indices)
        if n_valid == 0:
            raise ValueError("No valid stars for refinement")

        if verbose:
            print(f"{'=' * 60}")
            print("Starting iterative shift refinement")
            print(f"  Valid stars: {n_valid}")
            print(f"  Max iterations: {n_iterations}")
            print(f"  Rejection: {rejection_mode}, k_sigma={k_sigma}")
            print(f"  Recenter ePSF: {recenter_epsf}")
            print(f"  Convergence threshold: {convergence_threshold} px")
            print(f"{'=' * 60}")

        # --- Initial ePSF (direct stack) -------------------------------------
        for star_index in valid_indices:
            self._align_star_internal(star_index, self._get_shift(star_index),
                                      final_angle=0.0, normalize=normalize)

        epsf_initial = self.stack(rejection_mode=initial_rejection_mode, k_sigma=k_sigma,
                                  maxiters_rejection=maxiters_rejection,
                                  remove_background=remove_background,
                                  weight_mode=weight_mode, verbose=verbose)
        fwhm_initial = self.compute_fwhm(epsf_initial)

        if recenter_epsf:
            epsf_initial, initial_offset = self._recenter_epsf(epsf_initial, fwhm=fwhm_initial)
            if verbose:
                print(f"  Initial ePSF recentered by: ({initial_offset[0]:.4f}, {initial_offset[1]:.4f}) px")

        self.current_epsf = epsf_initial
        if verbose:
            print(f"  Initial FWHM: {fwhm_initial:.3f} px")

        shift_corrections, total_shifts = [], []
        rms_history, residual_rms_history = [], []
        fwhm_history = [fwhm_initial]
        epsf_history = [epsf_initial.copy()]
        epsf_offsets = []
        converged = False

        # --- Iterations --------------------------------------------------------
        for iteration in range(n_iterations):
            if verbose:
                print(f"\n--- Iteration {iteration + 1}/{n_iterations} ---")

            # The ePSF the shifts are fitted to; the residual update must use the same one.
            epsf_used_for_fit = np.copy(self.current_epsf)

            corrections = np.zeros((n_valid, 2))
            new_shifts = np.zeros((n_valid, 2))

            iterator = tqdm(enumerate(valid_indices), total=n_valid,
                            desc="Fitting shifts", disable=not verbose)
            for i, star_index in iterator:
                old_shift = np.array(self._get_shift(star_index))
                shift_y, shift_x, __ = self._fit_shift_to_original(
                    star_index, epsf_used_for_fit,
                    fwhm=fwhm_initial,  # fixed, so a bad ePSF cannot shrink the patch
                    fwhm_fraction=fwhm_fraction,
                    max_shift=max_shift,
                    fit_order=fit_order,
                    max_step=max_step,
                )
                new_shift = np.array([shift_y, shift_x])
                corrections[i] = new_shift - old_shift
                new_shifts[i] = new_shift
                self._shifts[star_index] = (shift_y, shift_x)

            shift_corrections.append(corrections.copy())
            total_shifts.append(new_shifts.copy())

            # New pixel maps and flux scales (1 / fitted amplitude when normalize=True).
            for star_index in valid_indices:
                self._align_star_internal(star_index, self._shifts[star_index],
                                          final_angle=0.0, normalize=normalize)

            epsf = self.stack(
                rejection_mode=rejection_mode,
                k_sigma=k_sigma,
                maxiters_rejection=maxiters_rejection,
                remove_background=remove_background,
                base_epsf=epsf_used_for_fit,
                weight_mode=weight_mode,
                model_error_fraction=model_error_fraction,
                frequency_limit=frequency_limit,
                psf_scatter=psf_scatter,
                verbose=verbose,
            )
            residual_rms_history.append(self._last_residual_rms)

            fwhm = self.compute_fwhm(epsf)
            if not 0.5 * fwhm_initial < fwhm < 2.0 * fwhm_initial:
                raise RuntimeError(
                    f"ePSF diverged at iteration {iteration + 1}: FWHM went from "
                    f"{fwhm_initial:.2f} to {fwhm:.2f} ePSF px. Check the star list for "
                    "neighbours, or lower max_step / raise fwhm_fraction.")

            if recenter_epsf:
                epsf, offset = self._recenter_epsf(epsf, fwhm=fwhm)
                epsf_offsets.append(offset)
                if verbose:
                    print(f"  ePSF recentered by: ({offset[0]:.4f}, {offset[1]:.4f}) px")

            self.current_epsf = epsf
            epsf_history.append(epsf.copy())
            fwhm_history.append(fwhm)

            good = np.array([i not in self._failed_fits for i in valid_indices])
            rms_correction = float(np.sqrt(np.mean(corrections[good] ** 2))) if good.any() else np.inf
            rms_history.append(rms_correction)

            if verbose:
                mean_shift = np.mean(new_shifts, axis=0)
                print(f"  ePSF FWHM: {fwhm:.3f} px")
                print(f"  RMS correction: {rms_correction:.4f} px")
                print(f"  Max correction: {np.max(np.abs(corrections)):.4f} px")
                print(f"  Mean shift: ({mean_shift[0]:.4f}, {mean_shift[1]:.4f}) px")
                if self._failed_fits:
                    print(f"  Failed fits (excluded): {len(self._failed_fits)}")

            if rms_correction < convergence_threshold:
                if verbose:
                    print(f"\n✓ Converged after {iteration + 1} iterations")
                converged = True
                break

        if recenter_epsf and len(epsf_offsets) > 0:
            self._propagate_epsf_recentering_to_shifts(np.array(epsf_offsets[-1]), valid_indices)

        result = RefinementResult(
            n_iterations=len(shift_corrections),
            shift_corrections=shift_corrections,
            total_shifts=total_shifts,
            rms_correction_per_iteration=np.array(rms_history),
            epsf_fwhm_per_iteration=np.array(fwhm_history),
            epsf_history=epsf_history,
            final_epsf=self.current_epsf,
            converged=converged,
            valid_indices=valid_indices,
            residual_rms_per_iteration=np.array(residual_rms_history, dtype=float),
        )
        self._last_refinement = result

        if verbose:
            print(f"\n{'=' * 60}")
            print(f"Refinement complete: {result.n_iterations} iterations")
            print(f"Converged: {result.converged}")
            print(f"{'=' * 60}")

        return result

    # =========================================================================
    # FINAL ePSF(s)
    # =========================================================================

    def build_multi_angle_epsf(self,
                               angles: Optional[Dict[str, float] | List[float]] = None,
                               output_shape: Optional[Tuple[int, int] | np.ndarray] = None,
                               rejection_mode: Literal['none', 'weighted', 'mad'] = 'mad',
                               k_sigma: float = DEFAULT_K_SIGMA,
                               maxiters_rejection: int = DEFAULT_MAXITERS_REJECTION,
                               fine_rotation: bool = False,
                               remove_background: bool = True,
                               normalize: bool = True,
                               weight_mode: Literal['pixel', 'star'] = 'pixel',
                               model_error_fraction: float = DEFAULT_MODEL_ERROR_FRACTION,
                               frequency_limit: Optional[float] = DEFAULT_FREQUENCY_LIMIT,
                               psf_scatter: float = DEFAULT_PSF_SCATTER,
                               verbose: bool = True,
                               show_plots: bool = True,
                               save_fits: bool = True) -> Dict[str, np.ndarray]:
        """
        Build the final ePSF at one or more output orientations.

        Must be called after `refine_shifts`. Procedure:

        1. Refit every star against ``self.current_epsf`` (`_refresh_fits`),
           so that the shifts, fit offsets and amplitudes all refer to it.
        2. For each angle:

           a. rebuild the pixel maps with ``final_angle = angle``;
           b. take as base ``self.current_epsf`` rotated into that frame
              (``process_cutout(angle=angle)``, which undoes a forward
              rotation by ``angle``, the same convention as the models);
              The star models still come from ``self.current_epsf`` itself,
              because they are built in the angle-0 frame;
           c. do one residual update, ``base + drizzle(data - model)``,
              sigma-clipping each star's native residuals against the model
              (``rejection_mode``). Unlike a direct stack, this adds no
              kernel blur, and the rejection has no phase bias. Then smooth
              (``frequency_limit``);
           d. crop to ``output_shape`` and normalise to sum 1.

        Saved products (if ``save_fits``) in ``<cache_dir>/output_psf/``:

        - ``<name>_<angle>_x<u>sampled.fits``: the oversampled ePSF;
        - ``<name>_<angle>.fits``: native-resolution PSF of a star centred on
          a pixel, i.e. the ePSF sampled at the native pixel centres
          (`epsf_to_native_grid`), not block-summed.

        Parameters
        ----------
        angles : dict, list or None
            Output orientations in degrees. A dict maps names to angles; a
            list makes names ``"angle_<a>"``. Default ``[0]``. Angle 0 is
            always included.
        output_shape : (int, int) or None
            Final crop in native pixels, centred. Its parity must match
            ``cutouts.cutout_shape``, so that the ePSF centre stays on the
            centre of the cropped array.
        rejection_mode : {'none', 'weighted', 'mad'}
            Native residual rejection.
        k_sigma : float
            Clipping threshold.
        maxiters_rejection : int
            Maximum number of clipping iterations.
        fine_rotation : bool
            Include each star's measured fine rotation. It is used for the
            refit, the pixel maps and the models alike.
        remove_background : bool
            Subtract a sigma-clipped background from the result.
        normalize : bool
            Normalise stars by their fitted flux.
        weight_mode : {'pixel', 'star'}
            See `stack`.
        model_error_fraction : float
            Fractional model error allowed in the rejection.
        frequency_limit : float or None
            Smoothing of the final ePSF (see `stack`).
        psf_scatter : float
            Star-to-star PSF differences, in the weights (see `stack`).
        verbose, show_plots, save_fits : bool
            Output control.

        Returns
        -------
        dict
            Maps each angle name to its oversampled ePSF (sum 1).
        """
        if self.current_epsf is None:
            raise ValueError("No ePSF available: call refine_shifts() first.")

        if angles is None:
            angles = [0]

        if isinstance(angles, list):
            angles_dict = {f"angle_{int(a)}": float(a) for a in angles}
        else:
            angles_dict = dict(angles)
        if 0 not in angles_dict.values():
            angles_dict["angle_0"] = 0.0

        valid_indices = self.get_valid_indices()
        if len(valid_indices) == 0:
            raise ValueError("No valid stars for ePSF building")

        factor = int(getattr(self.cutouts, 'upsample_factor', 1))

        # --- Crop window (oversampled pixels) ---------------------------------
        crop_slice = None
        if output_shape is not None:
            output_shape = np.asarray(output_shape, dtype=int).copy()
            original_shape = np.asarray(self.cutouts.cutout_shape, dtype=int).copy()

            if np.any(output_shape > original_shape):
                raise ValueError(f"output_shape {tuple(output_shape)} cannot be larger than "
                                 f"original shape {tuple(original_shape)}")

            original_shape *= factor
            output_shape *= factor
            if np.any((output_shape % 2) != (original_shape % 2)):
                raise ValueError("output_shape * upsample_factor must have the same parity as "
                                 "cutout_shape * upsample_factor, otherwise the crop is off-centre "
                                 "by half an ePSF pixel.")

            start = np.array([
                int(np.floor(center_index(original_shape[0]) - (output_shape[0] - 1) / 2.0)),
                int(np.floor(center_index(original_shape[1]) - (output_shape[1] - 1) / 2.0)),
            ])
            end = start + output_shape
            crop_slice = (slice(start[0], end[0]), slice(start[1], end[1]))

        if verbose:
            print(f"{'=' * 60}")
            print("Building multi-angle ePSF")
            print(f"  Angles: {list(angles_dict.keys())}")
            print(f"  Valid stars: {len(valid_indices)}")
            if output_shape is not None:
                print(f"  Output shape: {tuple(output_shape)}")
            print(f"{'=' * 60}")

        # --- 1. Refit against the final ePSF ---------------------------------
        self._use_fine_rotation = fine_rotation
        self._refresh_fits(self.current_epsf, valid_indices)

        results = {}
        output_dir = os.path.join(getattr(self.cutouts, 'cache_dir'), "output_psf/")
        if save_fits:
            os.makedirs(output_dir, exist_ok=True)

        # --- 2. One residual update per angle --------------------------------
        for name, target_angle in angles_dict.items():
            if verbose:
                print(f"\n--- {name} (PA = {target_angle}°) ---")

            for star_index in valid_indices:
                self._align_star_internal(star_index, tuple(self._get_shift(star_index)),
                                          final_angle=target_angle, normalize=normalize)

            if target_angle == 0:
                base_epsf = np.copy(self.current_epsf)
            else:
                base_epsf = process_cutout(data=self.current_epsf, shift=(0.0, 0.0), angle=target_angle,
                                           scale_factor=1.0, output_shape=self.current_epsf.shape, order=3)
                base_epsf = base_epsf / np.sum(base_epsf)

            epsf = self.stack(
                rejection_mode=rejection_mode,
                k_sigma=k_sigma,
                maxiters_rejection=maxiters_rejection,
                remove_background=remove_background,
                base_epsf=base_epsf,
                model_epsf=self.current_epsf,
                weight_mode=weight_mode,
                model_error_fraction=model_error_fraction,
                frequency_limit=frequency_limit,
                psf_scatter=psf_scatter,
                verbose=verbose,
            )

            if crop_slice is not None:
                epsf = epsf[crop_slice]
            total = np.sum(epsf)
            if total > 0:
                epsf = epsf / total

            results[name] = epsf.copy()
            if target_angle == 0:
                self.epsf_angle0 = epsf

            if verbose:
                print(f"  FWHM: {self.compute_fwhm(epsf):.3f} px")
                print(f"  Shape: {epsf.shape}")

            if save_fits:
                base_name = self.cutouts.name
                if factor > 1:
                    path_oversampled = os.path.join(output_dir, f"{base_name}_{name}_x{factor}sampled.fits")
                    fits.PrimaryHDU(data=epsf).writeto(path_oversampled, overwrite=True)
                    path_native = os.path.join(output_dir, f"{base_name}_{name}.fits")
                    fits.PrimaryHDU(data=epsf_to_native_grid(epsf, factor)).writeto(path_native, overwrite=True)
                else:
                    path_native = os.path.join(output_dir, f"{base_name}_{name}.fits")
                    fits.PrimaryHDU(data=epsf).writeto(path_native, overwrite=True)

        if verbose and save_fits:
            print(f"\nSaved {len(results)} ePSF sets to {output_dir}")

        # --- Plots -------------------------------------------------------------
        if show_plots and len(results) > 0:
            rows = 2 if factor > 1 else 1
            fig, axes = plt.subplots(rows, len(results), figsize=(5 * len(results), 5 * rows), squeeze=False)

            for col_idx, (name, epsf) in enumerate(results.items()):
                ax_top = axes[0, col_idx]
                im_top = ax_top.imshow(epsf, origin="lower", norm=AsinhNorm(1e-6, 0), cmap="magma")
                plt.colorbar(im_top, ax=ax_top, shrink=0.8)
                ax_top.set_title(f"{name}" + (f" (x{factor} sampled)" if factor > 1 else ""))

                if factor > 1:
                    ax_bot = axes[1, col_idx]
                    im_bot = ax_bot.imshow(epsf_to_native_grid(epsf, factor), origin="lower",
                                           norm=AsinhNorm(1e-5, 0), cmap="magma")
                    plt.colorbar(im_bot, ax=ax_bot, shrink=0.8)
                    ax_bot.set_title(f"{name} (native, pixel-centred)")

            plt.tight_layout()
            plt.show()

        if verbose:
            print(f"\n{'=' * 60}")
            print(f"Generated {len(results)} ePSFs")
            print(f"{'=' * 60}")

        return results

    # =========================================================================
    # FIT QUALITY
    # =========================================================================

    def get_fit_statistics(self,
                           magnitude_field: str = "MAG_APER_1",
                           qFit_region_size: int = 5,
                           save_cat = True):
        """
        Fit every star (valid or not) with the final angle-0 ePSF and return
        quality-of-fit statistics, following Anderson & King.

        - ``q_fit``: sum of |residual| in a ``qFit_region_size`` square
          around the star, divided by the fitted flux.
        - ``C`` (concentration): residual of the central pixel divided by the
          fitted flux. It is positive when stars are sharper than the model,
          negative when broader.

        Warning
        -------
        This re-extracts all cutouts (``extract_invalid_stars=True``),
        subtracts their backgrounds, and overwrites the stored fit results.
        Call it after `build_multi_angle_epsf`.

        Returns
        -------
        astropy.table.Table
            One row per star, with columns ``x``, ``y`` (fitted position),
            ``mag`` (instrumental if there is no zero point), ``C``
            (concentration) and ``q`` (q_fit). Stars whose fit failed get NaN
            in ``mag``, ``C`` and ``q``.
        """
        if self.epsf_angle0 is None:
            raise ValueError("No ePSF generated (call build_multi_angle_epsf first)")
        if qFit_region_size % 2 == 0:
            raise ValueError("qFit_region_size must be an odd number")


        min_patch = qFit_region_size + 2 * int(np.ceil(self.DEFAULT_MAX_SHIFT))
        fwhm = self.compute_fwhm(self.epsf_angle0)

        # larger than the fit patch, so the background is measured away from the star
        edge = max(min_patch, int(np.ceil(8 * fwhm / self.cutouts.upsample_factor)))
        edge += (edge % 2 == 0)

        cutouts_all = StarCutouts(self.cutouts.catalogue,
                                image_collection=self.cutouts.image_collection,
                                name="temp",
                                final_resolution=self.cutouts.final_resolution,
                                cutout_shape=(edge, edge),
                                upsample_factor=self.cutouts.upsample_factor,
                                save_and_load=False,
                                use_all_stars_catalogue=True)
        
        cutouts_all.extract_all_cutouts(magnitude_field, extract_invalid_stars=True)
        cutouts_all.subtract_background_all()

        builder_all = EPIBuilder(cutouts_all, norm_radius=self.norm_radius)
        print("ePSF FWHM", fwhm)

        # Same fraction of the ePSF for every image, and always
        # large enough for the q_fit box plus the largest shift.
        min_scale = min(1, min(cutouts_all.scale_factors.values()))
        fit_fwhm_fraction = max(3, min_patch / (fwhm * min_scale))

        print("Fitting...")
        results = Table(names=["x", "y", "mag", "C", "q"])

        valid_stars = [True] * len(cutouts_all.stars)

        for star_index in tqdm(range(len(cutouts_all.stars))):
            star = cutouts_all.stars[star_index]
            if star.cutout is None or star.mask:
                results.add_row([star.x, star.y, np.nan, np.nan, np.nan])
                valid_stars[star_index] = False
                continue

            shift_y, shift_x, (data, model) = builder_all._fit_shift_to_original(
                star_index, self.epsf_angle0, fwhm, fwhm_fraction=fit_fwhm_fraction,
            )
            if star_index in builder_all._failed_fits:
                results.add_row([star.x, star.y, np.nan, np.nan, np.nan])
                valid_stars[star_index] = False
                continue

            # Zero point of the image this star comes from
            zero_point_mag = cutouts_all.image_collection.data[star.image_name].mag_zeropoint
            if zero_point_mag is None:
                zero_point_mag = 0  # instrumental magnitudes

            amplitude = builder_all._fit_amplitudes[star_index]
            residual = data - model

            # Star centre in the patch (offsets are in data-patch pixels)
            offset_x, offset_y = builder_all._fit_model_offsets[star_index]
            center_row = int(round(center_index(data.shape[0]) + offset_y))
            center_col = int(round(center_index(data.shape[1]) + offset_x))

            center_row_clamped = max(0, min(center_row, data.shape[0] - 1))
            center_col_clamped = max(0, min(center_col, data.shape[1] - 1))
            C_fit = residual[center_row_clamped, center_col_clamped] / amplitude

            half_box = qFit_region_size // 2
            row_start = max(0, min(center_row - half_box, data.shape[0] - qFit_region_size))
            col_start = max(0, min(center_col - half_box, data.shape[1] - qFit_region_size))
            residual_box = residual[row_start:row_start + qFit_region_size,
                                    col_start:col_start + qFit_region_size]

            q_fit = np.nansum(np.abs(residual_box)) / amplitude
            mag = -2.5 * np.log10(amplitude) + zero_point_mag

            # True cutout centre: Cutout2D cuts on whole pixels (1-indexed)
            ny, nx = star.cutout.shape
            x_centre = np.ceil(star.x - 1 - nx / 2) + (nx - 1) / 2 + 1
            y_centre = np.ceil(star.y - 1 - ny / 2) + (ny - 1) / 2 + 1

            results.add_row([x_centre - shift_x, y_centre - shift_y, mag, C_fit, q_fit])

        del cutouts_all
        del builder_all

        if save_cat:
            output_dir = os.path.join(getattr(self.cutouts, 'cache_dir'), "output_catalogue/")
            os.makedirs(output_dir, exist_ok=True)
            base_name = self.cutouts.name
            path_native = os.path.join(output_dir, f"{base_name}.cat")
            results[np.array(valid_stars)].write(path_native, format="ascii", overwrite=True)

        return results

    # =========================================================================
    # PLOTTING
    # =========================================================================

    def plot_convergence_results(self, figsize: Tuple[int, int] = (12, 8)) -> None:
        """Plot the RMS correction, the cutout centres, the corrections and their distribution."""
        if self._last_refinement is None:
            print("No refinement history. Run refine_shifts() first.")
            return

        result = self._last_refinement
        n_iter = result.n_iterations

        fig, axes = plt.subplots(2, 2, figsize=figsize)

        # RMS correction per iteration
        ax = axes[0, 0]
        ax.plot(range(1, n_iter + 1), result.rms_correction_per_iteration, 'o-',
                lw=2, markersize=8, color='C0')
        ax.set_xlabel('Iteration')
        ax.set_ylabel('RMS Shift Correction (pixels)')
        ax.set_title('Corrections convergence')
        ax.grid(True, alpha=0.3)
        ax.set_xticks(range(1, n_iter + 1))
        ax.set_yscale('log')

        # Cutout centres after the last iteration
        self.plot_cutout_centers(axes[0, 1])

        # Shift corrections scatter
        ax = axes[1, 0]
        max_value = np.max(np.abs(result.shift_corrections)) * 1.1
        colors = plt.cm.viridis(np.linspace(0, 1, n_iter))
        for i, corrections in enumerate(result.shift_corrections):
            ax.scatter(corrections[:, 1], corrections[:, 0], c=[colors[i]],
                       alpha=0.5, label=f'Iter {i + 1}', s=20)
        ax.axhline(0, color='k', linestyle='--', alpha=0.3)
        ax.axvline(0, color='k', linestyle='--', alpha=0.3)
        ax.set_xlabel('Correction X (pixels)')
        ax.set_ylabel('Correction Y (pixels)')
        ax.set_title('Shift Corrections')
        ax.legend(fontsize=8)
        ax.set_xlim(-max_value, max_value)
        ax.set_ylim(-max_value, max_value)
        ax.set_aspect('equal')
        ax.grid(True, alpha=0.3)

        # Correction magnitude histogram
        ax = axes[1, 1]
        for i, corrections in enumerate(result.shift_corrections):
            magnitudes = np.sqrt(corrections[:, 0] ** 2 + corrections[:, 1] ** 2)
            ax.hist(magnitudes, bins=20, alpha=0.5, label=f'Iter {i + 1}',
                    edgecolor='black', linewidth=0.5)
        ax.set_xscale("log")
        ax.set_xlabel('Correction Magnitude (pixels)')
        ax.set_ylabel('Count')
        ax.set_title('Correction Distribution')
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.show()

    def plot_cutout_centers(self, ax, iteration: int = -1, show_arrows: bool = True) -> None:
        """Plot each star's total shift at a given iteration (default: the last)."""
        if self._last_refinement is None:
            print("No refinement history. Run refine_shifts() first.")
            return

        result = self._last_refinement
        if iteration == -1:
            iteration = result.n_iterations - 1
        if iteration >= len(result.total_shifts):
            print(f"Invalid iteration {iteration}. Max is {len(result.total_shifts) - 1}")
            return

        shifts = result.total_shifts[iteration]
        ax.scatter(shifts[:, 1], shifts[:, 0], c='C0', s=30, alpha=0.6, label=f'Iteration {iteration + 1}')

        if show_arrows:
            for i in range(len(shifts)):
                ax.annotate('', xy=(shifts[i, 1], shifts[i, 0]), xytext=(0, 0),
                            arrowprops=dict(arrowstyle='->', color='C0', alpha=0.3, lw=0.5))

        ax.scatter([0], [0], c='red', s=100, marker='+', linewidths=2, label='Image center', zorder=10)
        ax.set_xlabel('Shift X (pixels)')
        ax.set_ylabel('Shift Y (pixels)')
        ax.set_title(f'Cutout Centers - Iteration {iteration + 1}')
        ax.set_aspect('equal')
        ax.legend()
        ax.grid(True, alpha=0.3)

    def plot_epsf_evolution(self, asinh_scale: float = 1e-4, figsize: Tuple[int, int] = None) -> None:
        """Show the ePSF at each iteration side by side."""
        if self._last_refinement is None:
            print("No refinement history. Run refine_shifts() first.")
            return

        result = self._last_refinement
        n_epsf = len(result.epsf_history)
        if figsize is None:
            figsize = (4 * n_epsf, 4)

        fig, axes = plt.subplots(1, n_epsf, figsize=figsize)
        if n_epsf == 1:
            axes = [axes]

        for i, (epsf, ax) in enumerate(zip(result.epsf_history, axes)):
            ax.imshow(epsf, origin='lower', cmap='magma', norm=AsinhNorm(asinh_scale))
            ax.set_title(f'Iter {i}\nFWHM={result.epsf_fwhm_per_iteration[i]:.2f}')
            ax.set_xlabel('X')
            if i == 0:
                ax.set_ylabel('Y')

        plt.tight_layout()
        plt.show()

    def plot_epsf(self,
                  log_scale: bool = True,
                  asinh_scale: float = 1e-4,
                  vmin: Optional[float] = None,
                  vmax: Optional[float] = None,
                  figsize: Tuple[int, int] = (8, 7)) -> None:
        """Show the current ePSF with its FWHM and 50% encircled-energy radius."""
        if self.current_epsf is None:
            print("No ePSF available. Run stack() or refine_shifts() first.")
            return

        fig, ax = plt.subplots(figsize=figsize)
        norm = AsinhNorm(asinh_scale, vmin=vmin, vmax=vmax) if log_scale else None
        im = ax.imshow(self.current_epsf, origin='lower', cmap='magma', norm=norm,
                       vmin=None if log_scale else vmin, vmax=None if log_scale else vmax)
        plt.colorbar(im, ax=ax, label='Normalized flux')

        fwhm = self.compute_fwhm(self.current_epsf)
        ee = self.compute_encircled_energy(self.current_epsf)
        ax.set_title(f'ePSF ({self.get_n_valid()} stars)\nFWHM={fwhm:.2f} px, EE50={ee[0.5]:.2f} px')
        ax.set_xlabel('X (pixels)')
        ax.set_ylabel('Y (pixels)')

        plt.tight_layout()
        plt.show()