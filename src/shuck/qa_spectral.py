"""Display geometry for saved xtellcor and mc_mergespec spectra, independent of QA metrics."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass

import numpy as np

from shuck.qa_orders import WINDOWS, clear_pixels, transmission_windows, valid
from shuck.resources import spextool_root

FLUX_UNIT = "erg s-1 cm-2 Angstrom-1"
FLUX_LABEL = "erg s⁻¹ cm⁻² Å⁻¹"


@dataclass(frozen=True)
class AxisPolicy:
    version: int = 1
    percentiles: tuple[float, float] = (0.1, 99.5)
    padding: float = 0.12
    min_clear: int = 100
    min_fraction: float = 0.10
    min_sample: int = 20
    gap_steps: float = 2.0


POLICY = AxisPolicy()


def display_settings():
    """Fingerprint the display policy separately from the measurement definitions."""
    try:
        digest = hashlib.sha256((spextool_root() / WINDOWS).read_bytes()).hexdigest()
    except OSError:
        digest = None
    return dict(policy=asdict(POLICY), windows_sha256=digest)


def display_windows():
    """Unknown atmospheric coverage cannot qualify a sample as clear."""
    try:
        return transmission_windows()
    except (OSError, ValueError):
        return np.array([])


@dataclass(frozen=True)
class SpectralView:
    wavelength: tuple[float, float]
    flux: tuple[float, float]
    full: tuple[float, float]
    below: int
    above: int
    selected: int
    total: int
    clear: bool

    @property
    def note(self):
        if not self.total:
            return "No valid samples"
        if self.below or self.above:
            return f"Outside default flux limits: {self.below:,} below · {self.above:,} above"
        return ""


def _padded(lo, hi, fraction):
    lo, hi = float(lo), float(hi)
    scale = max(abs(lo), abs(hi))
    if hi - lo <= 1e-12 * scale:
        width = (scale or 1) * fraction
    else:
        width = hi * fraction - lo * fraction
    bound = float(np.finfo(float).max)
    return max(-bound, lo - width), min(bound, hi + width)


def display_range(values, *, robust=False):
    """Bound finite display values, using at least one rank of trimming in each tail."""
    values = values[np.isfinite(values)]
    if not len(values):
        return (-1.0, 1.0)
    if robust and len(values) >= POLICY.min_sample:
        rank = 100 / (len(values) - 1)
        low, high = POLICY.percentiles
        lo, hi = np.percentile(values, [max(low, rank), min(high, 100 - rank)])
    else:
        lo, hi = values.min(), values.max()
    return _padded(lo, hi, POLICY.padding if robust else 0.04)


def spectral_view(spectra, *, windows=None):
    """Pool native xtellcor/mc_mergespec samples on one physical scale, without an S/N cut.

    The transmission windows inform only the initial view. Sparse coverage falls back
    to all valid samples. The wavelength range includes masked ends of the spectrum.
    """
    if windows is None:
        windows = display_windows()
    if not spectra:
        raise ValueError("no spectra for display")
    wave = np.concatenate([s.wavelength_micron for s in spectra])
    flux = np.concatenate([s.flux for s in spectra])
    good = np.concatenate([valid(s) for s in spectra])
    clear = good & clear_pixels(wave, windows)
    use_clear = bool(clear.sum() >= max(POLICY.min_clear, POLICY.min_fraction * good.sum()))
    selected = flux[clear if use_clear else good]
    bounds = display_range(selected, robust=True)
    available = flux[good]
    finite = wave[np.isfinite(wave)]
    x = display_range(finite)
    if finite.size and np.ptp(finite) > 0:
        x = float(finite.min()), float(finite.max())
    return SpectralView(
        x,
        bounds,
        display_range(available),
        int(np.sum(available < bounds[0])),
        int(np.sum(available > bounds[1])),
        len(selected),
        len(available),
        use_clear,
    )


def gap_indices(wave):
    """Break lines before large jumps in the native wavelength sampling."""
    step = np.abs(np.diff(wave))
    finite = step[np.isfinite(step) & (step > 0)]
    if not finite.size:
        return np.array([], dtype=int)
    return np.flatnonzero(step > POLICY.gap_steps * np.median(finite)) + 1


def plot_vectors(spectrum):
    """Insert separators only into drawing vectors, retaining both sides of a gap."""
    w = spectrum.wavelength_micron
    ok = valid(spectrum)
    gaps = gap_indices(w)
    return tuple(
        np.insert(np.asarray(v, dtype=float), gaps, np.nan)
        for v in (
            w,
            np.where(ok, spectrum.flux, np.nan),
            np.where(ok, spectrum.uncertainty, np.nan),
        )
    )


def plot_line(axis, wave, values, **style):
    """Draw isolated valid samples between gaps as dots instead of invisible vertices."""
    good = np.isfinite(values)
    neighbors = np.pad(good, 1)
    single = np.flatnonzero(good & ~neighbors[:-2] & ~neighbors[2:])
    axis.plot(wave, values, marker=".", markersize=2, markevery=single, **style)


def save_spectrum(figure, view, path, full_path, metadata, dpi):
    """Label the default viewport and record its limits in the PNG for verification."""
    axis = figure.axes[0]
    axis.set(xlim=view.wavelength, ylim=view.flux)
    if view.note:
        axis.set_title(view.note, loc="right", fontsize=9, color="#864417")
    info = {**(metadata or {}), "Shuck-View": json.dumps(asdict(view), sort_keys=True)}
    figure.savefig(path, dpi=dpi, metadata=info)
    if full_path and (view.below or view.above):
        axis.set_ylim(*view.full)
        axis.set_title("Full valid flux range", loc="right", fontsize=9)
        figure.savefig(full_path, dpi=dpi, metadata={**info, "Shuck-Range": "full"})
