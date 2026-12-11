"""Read-only continuum and overlap measurements on xtellcor corrected orders.

The estimators extend the issue #11 investigation. Spextool does not define a
quality threshold or continuum model for these products.
"""

from __future__ import annotations

import numpy as np

from shuck.qa_metadata import number, order_median
from shuck.resources import spextool_root

WINDOWS = "data/qa_transmission_windows.dat"
BINS = 20
MIN_BIN = 4
MIN_OVERLAP = 8
MIN_SNR = 3
PHASE = (np.arange(BINS) + 0.5) / BINS


def transmission_windows():
    """Read the QA wavelength selection derived from Spextool's R=60,000 ATRAN atlas."""
    return np.loadtxt(spextool_root() / WINDOWS).ravel()


def clear_pixels(wavelength, boundaries):
    """Select vacuum wavelengths (µm) inside the high-transmission intervals."""
    return (np.searchsorted(boundaries, wavelength, side="left") % 2 == 1) & (
        np.searchsorted(boundaries, wavelength, side="right") % 2 == 1
    )


def valid(order):
    """Usable pixels in a saved Spextool-equivalent spectrum, including negative flux."""
    return (
        np.isfinite(order.wavelength_micron)
        & np.isfinite(order.flux)
        & np.isfinite(order.uncertainty)
        & (order.uncertainty > 0)
        & (order.mask == 0)
    )


def _median(a):
    a = a[np.isfinite(a)]
    return np.median(a) if a.size else np.nan


def _contrast(profile):
    regions = [s[np.isfinite(s)] for s in (profile[8:12], profile[:4], profile[-4:])]
    if min(map(len, regions)) < 2:
        return None
    center, blue, red = (s.mean() for s in regions)
    return number(100 * (center / ((blue + red) / 2) - 1))


def continuum(orders, boundaries):
    """Remove the neighboring-order log slope and fold xtellcor spectra in pixel phase."""
    levels = np.full((len(orders), BINS), np.nan)
    wave = np.full_like(levels, np.nan)
    centers = np.array([_median(o.wavelength_micron) for o in orders])
    for i, order in enumerate(orders):
        good = valid(order) & clear_pixels(order.wavelength_micron, boundaries)
        for j, indices in enumerate(np.array_split(np.arange(order.flux.size), BINS)):
            wave[i, j] = _median(order.wavelength_micron[indices])
            selected = indices[good[indices]]
            f = order.flux[selected]
            if len(f) >= MIN_BIN and np.median(f / order.uncertainty[selected]) >= MIN_SNR:
                levels[i, j] = np.median(f)
    anchors = np.array([_median(row) for row in levels])
    use = np.flatnonzero(np.isfinite(anchors) & (np.sum(np.isfinite(levels), axis=1) >= BINS // 2))
    use = use[np.argsort(centers[use])]
    model = np.full_like(levels, np.nan)
    if len(use) >= 2 and np.all(np.diff(centers[use]) > 0):
        slope = np.gradient(np.log(anchors[use]), centers[use])
        trend = np.exp(slope[:, None] * (wave[use] - centers[use, None]))
        # Estimate a new intercept after detrending so each order contributes equally.
        model[use] = trend * np.array([_median(row) for row in levels[use] / trend])[:, None]
    profiles = levels / model
    contrasts = [_contrast(row) for row in profiles]
    covered = np.sum(np.isfinite(profiles), axis=0)
    stack = np.full(BINS, np.nan)
    q16, q84 = stack.copy(), stack.copy()
    for j in np.flatnonzero(covered >= max(3, np.ceil(len(use) / 2))):
        column = profiles[:, j]
        q16[j], stack[j], q84[j] = np.percentile(column[np.isfinite(column)], [16, 50, 84])
    contrast = _contrast(stack)
    measured = np.array([c for c in contrasts if c is not None])
    agreement = (
        np.mean(np.sign(measured) == np.sign(contrast))
        if measured.size and contrast is not None
        else None
    )
    return dict(
        orders=[o.order for o in orders],
        phase=PHASE,
        bin_wavelength_um=wave,
        continuum=model,
        profiles=profiles,
        stack=stack,
        q16=q16,
        q84=q84,
        orders_per_bin=covered,
        per_order_contrast_pct=contrasts,
        contrast_pct=contrast,
        span_pct=100 * np.ptp(stack) if np.isfinite(stack).all() else None,
        same_sign_fraction=agreement,
        measured_orders=len(measured),
    )


def _pair(a, b, boundaries):
    """Compare b on a's native grid without extrapolation or bridging missing pixels."""
    x, y = a.wavelength_micron, b.wavelength_micron
    pair = dict(
        orders=[a.order, b.order], range_um=None, samples=0, mismatch_pct=None, pixel_error_pct=None
    )
    ix, iy = np.flatnonzero(np.isfinite(x)), np.flatnonzero(np.isfinite(y))
    if min(len(ix), len(iy)) < 2:
        return pair
    if np.any(np.diff(x[ix]) <= 0) or np.any(np.diff(y[iy]) <= 0):
        return pair
    lo, hi = max(x[ix[0]], y[iy[0]]), min(x[ix[-1]], y[iy[-1]])
    if hi < lo:
        return pair
    pair["range_um"] = [lo, hi]
    left_good = valid(a) & clear_pixels(x, boundaries)
    right_good = valid(b) & clear_pixels(y, boundaries)
    i = np.flatnonzero(left_good & (x >= lo) & (x <= hi))
    k = np.searchsorted(y[iy], x[i])
    high = iy[k]
    low = np.where(y[high] == x[i], high, iy[np.maximum(0, k - 1)])
    step = y[high] - y[low]
    ok = (
        right_good[low]
        & right_good[high]
        & (high - low <= 1)
        & (step <= 2 * np.median(np.diff(y[iy])))
    )
    i, low, high, step = (arr[ok] for arr in (i, low, high, step))
    t = np.divide(x[i] - y[low], step, out=np.zeros_like(step), where=step > 0)
    f = b.flux[low] * (1 - t) + b.flux[high] * t
    sigma = np.hypot(b.uncertainty[low] * (1 - t), b.uncertainty[high] * t)
    pair["samples"] = len(f)
    if (
        len(f) < MIN_OVERLAP
        or min(np.median(a.flux[i] / a.uncertainty[i]), np.median(f / sigma)) < MIN_SNR
    ):
        return pair
    nonzero = f > 0
    if nonzero.sum() < MIN_OVERLAP:
        return pair
    i, f, sigma = i[nonzero], f[nonzero], sigma[nonzero]
    ratio = a.flux[i] / f
    pair.update(
        samples=len(f),
        mismatch_pct=100 * np.median(ratio - 1),
        pixel_error_pct=100 * np.median(np.hypot(a.uncertainty[i], ratio * sigma) / f),
    )
    return pair


def overlap_agreement(orders, boundaries):
    """Median absolute same-wavelength flux mismatch between consecutive xtellcor orders."""
    ordered = sorted(orders, key=lambda o: o.order)
    pairs = [
        _pair(a, b, boundaries)
        for a, b in zip(ordered, ordered[1:], strict=False)
        if b.order == a.order + 1
    ]
    measured = [abs(p["mismatch_pct"]) for p in pairs if p["mismatch_pct"] is not None]
    return dict(pairs=pairs, measured_pairs=len(measured), disagreement_pct=order_median(measured))
