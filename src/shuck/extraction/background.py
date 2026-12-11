"""Illuminated slit geometry and background selection for iSHELL point sources."""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import map_coordinates, median_filter

from shuck.calibration.rectify import RectificationGeometry, RectifiedOrder
from shuck.statistics import robust_weighted_mean

EXTRACTION_FAILURE_BIT = np.uint16(8)


def _gradient_edges(p, zeros, radius, step, wing=0, inner_radius=0):
    entry = []
    for side, zero in zip((1, -1), zeros, strict=True):
        jj = np.arange(zero - radius + 2, zero + radius - 1)
        # Local derivative with the surrounding smooth slope removed.
        d = side * (
            (p[jj + 1] - p[jj - 1]) - 0.5 * ((p[jj + 2] - p[jj + 1]) + (p[jj - 1] - p[jj - 2]))
        )
        allowed = np.isfinite(d)
        if wing:
            allowed &= wing * (jj - zero) >= inner_radius
        if not np.any(allowed):
            entry.extend((np.nan, 0))
            continue
        baseline = np.nanmedian(d)
        scatter = 1.4826 * np.nanmedian(abs(d - baseline))
        k = np.argmax(np.where(allowed, d, -np.inf))
        fraction = 0.0
        if 0 < k < len(d) - 1 and np.all(np.isfinite(d[k - 1 : k + 2])):
            curvature = 2 * d[k] - d[k - 1] - d[k + 1]
            if curvature > 0:
                fraction = (d[k + 1] - d[k - 1]) / (2 * curvature)
        entry.extend(((jj[k] + fraction - zero) * step, (d[k] - baseline) / max(1e-12, scatter)))
    return entry


def edge_samples(
    image: np.ndarray, mask: np.ndarray, geometry: RectificationGeometry
) -> np.ndarray:
    """Measure both slit-edge gradients on the dark-subtracted detector exposure.

    Shuck extension to the flat geometry of SpeXTool ``mc_mkrectindcs2d.pro``.
    Return independent estimates in eight dispersion intervals, in arcseconds
    relative to the nominal first/last slit row. Each tile stores lower offset,
    lower gradient significance, upper offset and upper significance for the
    continuum, emission lines and the negative/positive wide-search vetoes.
    """
    s = geometry.spatial_arcsec
    step = np.median(np.diff(s))
    radius = int(np.floor(0.28 * np.ptp(s) / step))
    margin = int(np.floor(0.45 * np.ptp(s) / step))
    rows = np.arange(-margin, len(s) + margin)
    # At fixed rectified wavelength SpeXTool's slit sampling is linear in
    # detector position. Use both coordinates to follow tilted slit images.
    coordinates = [
        p[0] + rows[:, None] * (p[-1] - p[0]) / (len(s) - 1)
        for p in (geometry.y_index, geometry.x_index)
    ]
    strip = map_coordinates(image, coordinates, order=1, cval=np.nan)
    invalid = map_coordinates(mask, coordinates, order=1, output=float, cval=1)
    strip[invalid > 0] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        # A smooth stellar continuum can dominate spatial profiles. Identify
        # emission lines using the two interior shoulders, independently of
        # the edge pixels used to locate the slit.
        shoulders = []
        for frac in (0.28, 0.72):
            center = margin + int(frac * (len(s) - 1))
            shoulder = np.nanmedian(strip[center - 2 : center + 3], axis=0)
            shoulder = np.where(np.isfinite(shoulder), shoulder, np.nanmedian(shoulder))
            excess = shoulder - median_filter(shoulder, size=25, mode="nearest")
            noise = 1.4826 * np.nanmedian(abs(excess - np.nanmedian(excess)))
            shoulders.append(excess / max(noise, 1e-12))
        strength = np.minimum(*shoulders)
        results = []
        for ix in np.array_split(np.arange(strip.shape[1]), 8):
            peaks = ix[strength[ix] > 3.5]
            profiles = [np.nanmedian(strip[:, ix], axis=1)]
            # Difference against local flanking continuum on the same rows.
            left = np.maximum(peaks - 8, 0)
            right = np.minimum(peaks + 8, strip.shape[1] - 1)
            lines = strip[:, peaks] - (strip[:, left] + strip[:, right]) / 2
            profiles.append(
                np.nanmedian(lines, axis=1) if peaks.size >= 3 else np.full(len(rows), np.nan)
            )
            entry = []
            for profile in profiles:
                entry.extend(_gradient_edges(profile, (margin, margin + len(s) - 1), radius, step))
            # Survey a wider strip for a veto only. A coherent bright slit
            # beyond the validated range must never trigger reference fallback.
            for wing in (-1, 1):
                entry.extend(
                    _gradient_edges(
                        profiles[0],
                        (margin, margin + len(s) - 1),
                        margin,
                        step,
                        wing=wing,
                        inner_radius=radius - 2,
                    )
                )
            results.append(entry)
    return np.array(results)


@dataclass(frozen=True)
class SlitBounds:
    """Exposure plane evaluated on one order's rectified wavelength grid (arcseconds)."""

    low: np.ndarray
    high: np.ndarray
    scatter: float
    evidence: str
    support: int


def _fit_edges(samples, order_axis, step, height, search_fraction=0.28):
    # A coincident positive/negative gradient of the correct separation
    # discriminates a shifted slit from a single strong stellar wing.
    index, phase = np.indices(samples.shape[:2])
    phase = (phase + 0.5) * 2 / samples.shape[1] - 1
    x = np.broadcast_to(order_axis[:, None], phase.shape)
    low, strength_low, high, strength_high = np.moveaxis(samples, -1, 0)
    significant = (strength_low >= 2.5) & (strength_high >= 2.5)
    if search_fraction > 0.28:
        # For vetoes alone, a strong edge plus a weaker counterpart can
        # identify a displaced slit behind a bright stellar wing.
        significant |= (np.maximum(strength_low, strength_high) >= 5) & (
            np.minimum(strength_low, strength_high) >= 1.5
        )
    candidate = (
        significant
        & (abs(low - high) <= 3 * step)
        & (np.maximum(abs(low), abs(high)) < search_fraction * height - 2.5 * step)
    )
    if not candidate.any():
        return None
    edges = np.stack([low, high], axis=-1)
    center = np.median(edges[candidate], axis=0)
    good = candidate & (np.max(abs(edges - center), axis=-1) <= 2.5 * step)
    count = int(good.sum())
    if (
        count < max(5, np.ceil(0.05 * candidate.size), 0.65 * candidate.sum())
        or len(np.unique(index[good])) < min(4, len(order_axis))
        or np.ptp(phase[good]) < 0.7
    ):
        return None
    design = np.stack((np.ones_like(x), x, phase), axis=-1)
    # Sparse sky lines may only illuminate a small subset of the detector.
    # Fit a plane only when both axes are sampled over most of their range.
    if count >= 16 and np.ptp(x[good]) >= 1.0 and np.ptp(phase[good]) >= 1.0:
        coefficients = np.linalg.lstsq(design[good], edges[good], rcond=None)[0]
    else:
        coefficients = np.vstack((np.median(edges[good], axis=0), np.zeros((2, 2))))
    residual = edges[good] - design[good] @ coefficients
    scatter = max(step / 2, float(np.quantile(abs(residual), 0.84)))
    corners = np.array([[1, i, j] for i in [-1, 1] for j in [-1, 1]]) @ coefficients
    if scatter > 1.5 * step or abs(corners).max() >= search_fraction * height - 2 * step:
        return None
    return coefficients, scatter, count


def fit_slit_bounds(
    samples: np.ndarray, geometries: tuple[RectificationGeometry, ...]
) -> dict[int, SlitBounds]:
    """Fit exposure-wide slit surfaces to edge detections (Shuck extension).

    A weak sky or incompatible continuum and line solutions yields an explicit
    reference-selection fallback. No assumed zero shift is recorded as measured.
    """
    numbers = np.array([g.order for g in geometries])
    axis = 2 * (numbers - numbers.mean()) / max(1, np.ptp(numbers))
    spatial = geometries[0].spatial_arcsec
    step = float(np.median(np.diff(spatial)))
    fits = []
    for k, label in [(0, "continuum"), (4, "sky_lines")]:
        fit = _fit_edges(samples[:, :, k : k + 4], axis, step, np.ptp(spatial))
        if fit is not None:
            fits.append((*fit, label))
    if len(fits) == 2 and np.max(abs(fits[0][0][0] - fits[1][0][0])) > 2 * step:
        fits = []
    best = max(fits, key=lambda item: item[2]) if fits else None
    for start in (8, 12):
        wide = _fit_edges(
            samples[:, :, start : start + 4], axis, step, np.ptp(spatial), search_fraction=0.45
        )
        if wide is not None:
            coefficients, scatter, count = wide
            shifts = coefficients[0]
            if (
                count >= max(5, samples.shape[0] * samples.shape[1] / 3)
                and scatter <= step
                and np.min(np.abs(shifts)) >= 0.28 * np.ptp(spatial) - 2.5 * step
            ):
                best = (*wide, "unsafe_displacement")
                break
    result = {}
    for x, g in zip(axis, geometries, strict=True):
        n = len(g.wavelength_micron)
        if best is None:
            result[g.order] = SlitBounds(
                np.full(n, np.nan), np.full(n, np.nan), np.nan, "reference_fallback", 0
            )
            continue
        coefficients, scatter, count, label = best
        offsets = (
            coefficients[0] + x * coefficients[1] + np.linspace(-1, 1, n)[:, None] * coefficients[2]
        )
        result[g.order] = SlitBounds(
            g.spatial_arcsec[0] + offsets[:, 0],
            g.spatial_arcsec[-1] + offsets[:, 1],
            scatter,
            label,
            count,
        )
    return result


@dataclass(frozen=True)
class BackgroundEstimate:
    """Per-column sky diagnostics, with post-clipping samples indexed by slit row."""

    bounds: SlitBounds
    selected: np.ndarray
    eligible: np.ndarray
    uncertainty: np.ndarray
    nominal: np.ndarray
    spatial: np.ndarray


def _profile_inliers(model, data, variance, valid):
    """Fit an intercept and scaled profile per column with reference 7-sigma clipping."""
    good = valid & np.isfinite(data) & np.isfinite(model)
    for _ in range(5):
        weights = np.where(good, 1 / variance, 0)
        total = weights.sum(axis=0)
        mx = np.nansum(weights * model, axis=0) / total
        my = np.nansum(weights * data, axis=0) / total
        dx = model - mx
        slope = np.nansum(weights * dx * (data - my), axis=0) / np.nansum(weights * dx**2, axis=0)
        residual = np.where(good, data - my - slope * dx, np.nan)
        deviation = abs(residual - np.nanmedian(residual, axis=0))
        scale = np.maximum(
            1.482 * np.nanmedian(deviation, axis=0),
            np.nanmedian(np.where(good, np.sqrt(variance), np.nan), axis=0),
        )
        updated = good & (deviation <= 7 * scale)
        if np.array_equal(updated, good):
            break
        good = updated
    return good


def extract_on_slit(
    order: RectifiedOrder,
    model: np.ndarray,
    positions: np.ndarray,
    sign: int,
    fwhm: float,
    bounds: SlitBounds,
    aperture_radius: float,
    psf_radius: float,
    background_start: float,
    background_width: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, BackgroundEstimate]:
    """Extract with illuminated backgrounds and a shared sky error per column.

    Extends SpeXTool ``mc_extpsspec.pro``. Measured backgrounds interpolate
    between robust left and right sideband means. A failed measurement falls
    back explicitly to the reference sidebands and their constant sky model.
    """
    if bounds.evidence == "unsafe_displacement":
        raise ValueError("illuminated slit displacement exceeds the supported search range")
    s = order.spatial_arcsec[:, None]
    delta = s - positions
    valid = (
        (order.mask == 0)
        & np.isfinite(order.image)
        & np.isfinite(order.variance)
        & (order.variance > 0)
    )
    footprint = abs(delta) <= aperture_radius
    nominal = (
        (abs(delta) >= background_start)
        & (abs(delta) <= background_start + background_width)
        & ~footprint
    )
    original = robust_weighted_mean(order.image, order.variance, mask=valid & nominal, sigma=4)
    with warnings.catch_warnings(), np.errstate(divide="ignore", invalid="ignore"):
        warnings.simplefilter("ignore", RuntimeWarning)
        if bounds.evidence == "reference_fallback":
            selected = original.good
            eligible = nominal
            coeff = [np.ones_like(order.image)]
            fits = [original]
            supported = selected.sum(axis=0) >= 2
        else:
            step = np.median(np.diff(order.spatial_arcsec))
            guard = 2 * step + 2 * bounds.scatter
            eligible = (
                nominal
                & (s >= bounds.low + guard)
                & (s <= bounds.high - guard)
                & (abs(delta) >= 1.25 * fwhm)
            )
            fits = [
                robust_weighted_mean(
                    order.image, order.variance, mask=valid & eligible & side, sigma=4
                )
                for side in (delta < 0, delta > 0)
            ]
            centers = [
                np.sum(np.where(f.good, s / order.variance, 0), axis=0) * f.variance for f in fits
            ]
            right = (s - centers[0]) / (centers[1] - centers[0])
            coeff = [1 - right, right]
            selected = fits[0].good | fits[1].good
            supported = (fits[0].good.sum(axis=0) >= 2) & (fits[1].good.sum(axis=0) >= 2)
        sky = sum(c * f.mean for c, f in zip(coeff, fits, strict=True))
        data = order.image - sky
        variance = order.variance
        good = _profile_inliers(model, data, variance, valid & supported)
        profile = np.maximum(sign * model, 0)
        profile = sign * profile / np.nansum(profile, axis=0)
        fit = robust_weighted_mean(
            data / profile,
            variance / profile**2,
            sigma=8,
            mask=good & (abs(delta) <= min(psf_radius, aperture_radius)) & (profile != 0),
        )
        # Linear response of the final flux estimator to each fitted sideband.
        a = np.where(fit.good, profile / variance, 0) * fit.variance
        sky_var = sum(
            np.sum(np.where(fit.good, a * c, 0), axis=0) ** 2 * f.variance
            for c, f in zip(coeff, fits, strict=True)
        )
        flux = fit.mean.copy()
        err = np.sqrt(fit.variance + sky_var)
        if len(fits) == 2:
            t = (positions - centers[0]) / (centers[1] - centers[0])
            anchor = (1 - t) * fits[0].mean + t * fits[1].mean
            anchor_var = (1 - t) ** 2 * fits[0].variance + t**2 * fits[1].variance
        else:
            anchor, anchor_var = original.mean.copy(), original.variance
    bad = ~supported | ~np.isfinite(flux) | ~np.isfinite(err)
    mask = np.bitwise_or.reduce(np.where(footprint, order.mask, 0), axis=0)
    mask[bad] |= EXTRACTION_FAILURE_BIT
    flux[bad] = np.nan
    err[bad] = np.nan
    anchor[~supported] = np.nan
    diagnostic = BackgroundEstimate(
        bounds,
        selected,
        eligible.sum(axis=0),
        np.where(supported, np.sqrt(anchor_var), np.nan),
        original.mean,
        order.spatial_arcsec,
    )
    return flux, err, mask, anchor, diagnostic
