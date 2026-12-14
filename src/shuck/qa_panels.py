"""Display-only axes and normalization for xcombspec and xtellcor order panels."""

import json

import numpy as np

from shuck.qa_metadata import number
from shuck.qa_orders import clear_pixels, valid
from shuck.qa_spectral import POLICY, display_range, display_windows, gap_indices, plot_line

MULTIPLIER_UNIT = "erg cm-2 Angstrom-1 DN-1"
NORMALIZED_DEPTH = (-0.02, 1.02)
MULTIPLIER_LABEL = "erg cm⁻² Å⁻¹ DN⁻¹"


def normalization(order, *, positive=False):
    """Use the original per-order QA median, including signed science samples."""
    good = (order.mask == 0) & np.isfinite(order.flux)
    good &= order.flux > 0 if positive else np.isfinite(order.uncertainty)
    return (number(np.median(order.flux[good])) or None) if good.any() else None


def _values(order, key):
    f = order.flux
    if key in ("standard", "model", "response"):
        good = (order.mask == 0) & np.isfinite(f) & np.isfinite(order.wavelength_micron)
        if key == "response":
            return np.where(good, f, np.nan)
        good &= f > 0
    else:
        good = valid(order)
    scale = (
        order.uncertainty
        if key == "snr"
        else normalization(order, positive=key in ("standard", "model"))
    )
    return (
        np.divide(f, scale, where=good, out=np.full(f.shape, np.nan))
        if scale is not None
        else np.full(f.shape, np.nan)
    )


def _limits(wave, values, *, clear=False, normalized=False, snr=False):
    good = np.isfinite(values)
    all_values = values[good]
    selected = all_values
    if clear:
        inside = clear_pixels(wave[good], display_windows())
        if inside.sum() >= max(POLICY.min_clear, POLICY.min_fraction * good.sum()):
            selected = all_values[inside]
    full = display_range(all_values)
    lo, hi = full if snr else display_range(selected, robust=True)
    if normalized and len(all_values):
        # Keep the complete depth of absorption down to zero, even for flat orders.
        lo, hi = min(lo, NORMALIZED_DEPTH[0]), max(hi, NORMALIZED_DEPTH[1])
    return dict(
        limits=(lo, hi),
        full=full,
        total=len(all_values),
        outside=int(np.sum((all_values < lo) | (all_values > hi))),
    )


def order_panels(orders, *, standards=(), models=(), multipliers=(), uncorrected=()):
    """Prepare common wavelength coverage and independent y limits for both renderers."""
    telluric = bool(len(multipliers))
    panels = {}
    waves = []

    def panel(name, series, **options):
        wave = np.concatenate([o.wavelength_micron for o, _ in series])
        waves.append(wave[np.isfinite(wave)])
        panels[name] = _limits(wave, np.concatenate([_values(o, k) for o, k in series]), **options)

    if telluric:
        panel(
            "standard",
            [(o, "standard") for o in standards] + [(o, "model") for o in models],
            normalized=True,
            clear=True,
        )
        panel("response", [(o, "response") for o in multipliers], clear=True)
    panel("flux", [(o, "flux") for o in orders], normalized=True, clear=True)
    panel("snr", [(o, "snr") for o in orders], snr=True)
    if uncorrected:
        # An optional comparison must not set the initial corrected-science limits.
        wave = np.concatenate([o.wavelength_micron for o in uncorrected])
        waves.append(wave[np.isfinite(wave)])
        samples = np.concatenate([_values(o, "flux") for o in uncorrected])
        if np.isfinite(samples).any():
            a, b = panels["flux"]["full"]
            c, d = display_range(samples)
            panels["flux"]["full"] = (min(a, c), max(b, d))
    x = np.concatenate(waves)
    wavelength = (float(x.min()), float(x.max())) if len(x) and np.ptp(x) > 0 else display_range(x)
    return dict(wavelength=wavelength, panels=panels)


def draw_order(axis, order, key, **style):
    """Preserve mask and wavelength gaps in a static order trace."""
    wave = order.wavelength_micron
    gaps = gap_indices(wave)
    plot_line(
        axis, np.insert(wave, gaps, np.nan), np.insert(_values(order, key), gaps, np.nan), **style
    )


def save_panels(figure, axes, view, path, full_path, metadata):
    """Use the same per-panel limits in the canonical PNG and the offline viewer."""
    panels = view["panels"]
    info = {**(metadata or {}), "Shuck-View": json.dumps(view, sort_keys=True)}
    for axis, panel in zip(axes, panels.values(), strict=True):
        axis.set(xlim=view["wavelength"], ylim=panel["limits"])
        label = "" if panel["total"] else "No valid samples"
        if panel["outside"]:
            label = f"{panel['outside']:,} outside"
        axis.set_title(label, loc="right", fontsize=9, color="#864417")
    figure.savefig(path, dpi=180, metadata=info)
    if full_path and any(panel["outside"] for panel in panels.values()):
        for axis, panel in zip(axes, panels.values(), strict=True):
            axis.set_ylim(*panel["full"])
            if panel["total"]:
                axis.set_title("Full range", loc="right", fontsize=9)
        figure.savefig(full_path, dpi=180, metadata={**info, "Shuck-Range": "full"})
