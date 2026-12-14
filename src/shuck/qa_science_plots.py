"""Scientific QA figures on saved exposures and spectra."""

from datetime import datetime

import matplotlib.dates as mdates
import numpy as np

from shuck.qa import _heading, _robust_y_limits, plt
from shuck.qa_metadata import fmt
from shuck.qa_orders import PHASE
from shuck.qa_spectral import plot_line, plot_vectors, save_spectrum, spectral_view

FLUX = "Flux density (erg s⁻¹ cm⁻² Å⁻¹)"
COLORS = ("#295f87", "#c46727", "#537940", "#a45482")


def _finish(
    fig, group, title, subtitle, output, signature, *, view=None, full_path=None, display=None
):
    try:
        _heading(fig, group.obs.target, group.obs.mode, title, subtitle)
        info = {"Shuck-QA": signature}
        if display is not None:
            info["Shuck-Display"] = display
        if view is None:
            fig.savefig(output, dpi=155, metadata=info)
        else:
            save_spectrum(fig, view, output, full_path, info, dpi=155)
    finally:
        plt.close(fig)


def _limits(ax, sequences):
    samples = [s for s in sequences if len(s)]
    if samples and (
        limits := _robust_y_limits(
            np.concatenate(samples), lower_percentile=0.5, upper_percentile=99.5
        )
    ):
        ax.set_ylim(*limits)


EXPOSURE_FIELDS = (
    ("snr", "Extracted S/N"),
    ("scale", "Combination scale"),
    ("airmass", "Airmass"),
    ("fwhm", "Spatial FWHM (″)"),
    ("aperture", "Aperture position (″)"),
    ("trace", "Trace RMS (″)"),
    ("background", "Background (DN/s)"),
    ("displacement", "Slit displacement (″)"),
    ("invalid_pct", "Invalid samples (%)"),
)


def exposure_plot(rows, flags, group, output, signature, *, display=None):
    """Plot exposure measurements from the mc_extpsspec and xcombspec stages."""
    fig, axes = plt.subplots(3, 3, figsize=(13, 8.5), sharex=True, layout="constrained")
    fields = EXPOSURE_FIELDS
    styles = {
        "Measured": ("o", COLORS[2]),
        "Fallback": ("^", COLORS[1]),
        "Fixed windows": ("s", COLORS[0]),
        "Unavailable": ("x", "#657079"),
    }
    marked = {f["subject"] for f in flags}
    timed = [(datetime.fromisoformat(row["utc"]), row) for row in rows if row["utc"]]
    for ax, (key, label) in zip(axes.flat, fields, strict=True):
        available = 0
        for t, row in timed:
            marker, color = styles[row["geometry"]]
            if row[key] is None:
                continue
            ax.scatter(t, row[key], marker=marker, color=color, s=30)
            available += 1
            if row["name"] in marked and key in ("snr", "scale"):
                ax.annotate(
                    row["identifier"],
                    (t, row[key]),
                    xytext=(0, 6),
                    ha="center",
                    textcoords="offset points",
                    fontsize=8,
                )
        if not available:
            ax.set_yticks([])
            ax.text(
                0.5,
                0.5,
                "Measurement unavailable",
                transform=ax.transAxes,
                ha="center",
                color="#657079",
                fontsize=10,
            )
        elif available < len(rows):
            ax.set_title(f"{available} of {len(rows)} exposures shown", fontsize=9, loc="right")
        ax.set_ylabel(label)
        ax.grid(alpha=0.2)
        ax.margins(x=0.12, y=0.25)
    for ax in axes[-1]:
        ax.set_xlabel("Exposure start (UTC)")
        ax.xaxis.set_major_locator(
            mdates.AutoDateLocator(minticks=2, maxticks=6, interval_multiples=False)
        )
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    if timed:
        times = mdates.date2num([t for t, _ in timed])
        duration = times.max() - times.min()
        margin = max(0.08 * duration, 30 / 86400)
        axes.flat[0].set_xlim(times.min() - margin, times.max() + margin)
        if duration < 5 / 1440:
            axes.flat[0].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M:%S"))
    else:
        axes.flat[0].set_xticks([])
    used = {r["geometry"] for r in rows}
    for label, (marker, color) in styles.items():
        if label in used:
            axes[0, 0].scatter([], [], marker=marker, color=color, label=label)
    if used:
        axes[0, 0].legend(fontsize=8, loc="best")
    subtitle = group.obs.subtitle(None)
    if not group.membership_known:
        subtitle += " · Planned members"
    if len(timed) != len(rows):
        subtitle += f" · UTC unavailable for {len(rows) - len(timed)}"
    _finish(fig, group, "Exposure quality", subtitle, output, signature, display=display)


def absolute_plot(orders, merged, metrics, group, output, signature, *, display, full_path=None):
    """Compare absolute xtellcor orders and the mc_mergespec result at native resolution."""
    fig, axes = plt.subplots(
        3, 1, figsize=(12, 9.5), layout="constrained", gridspec_kw={"height_ratios": [1.5, 1, 1]}
    )
    top, zoom, delta = axes
    by_number = {o.order: o for o in orders}
    colors = {o.order: COLORS[i % len(COLORS)] for i, o in enumerate(orders)}
    spectra = list(orders)
    if merged is not None:
        spectra.append(merged)
        w, f, _ = plot_vectors(merged)
        plot_line(top, w, f, color="black", lw=1.35, alpha=0.7, label="Merged spectrum")
        top.legend(fontsize=9, loc="lower left")
    for o in orders:
        w, f, _ = plot_vectors(o)
        plot_line(top, w, f, color=colors[o.order], lw=0.55, alpha=0.85)
    view = spectral_view(spectra)
    pairs = metrics["pairs"]
    for p in pairs:
        if p["range_um"]:
            top.axvspan(*p["range_um"], color="#597c94", alpha=0.09)
    measured = [p for p in pairs if p["mismatch_pct"] is not None]
    if measured:
        worst = max(measured, key=lambda p: abs(p["mismatch_pct"]))
        lo, hi = worst["range_um"]
        usable = []
        for n in worst["orders"]:
            o = by_number[n]
            w, f, err = plot_vectors(o)
            f = np.where((w >= lo) & (w <= hi), f, np.nan)
            plot_line(zoom, w, f, color=colors[n], label=f"Order {n}", lw=1)
            zoom.fill_between(w, f - err, f + err, color=colors[n], alpha=0.16)
            usable.extend([f - err, f + err])
        if merged is not None:
            w, f, _ = plot_vectors(merged)
            plot_line(zoom, w, f, color="black", lw=0.8, ls="--", label="Merged")
        zoom.set_xlim(lo, hi)
        _limits(zoom, usable)
        zoom.legend(fontsize=9, ncols=3)
    else:
        zoom.text(
            0.5,
            0.5,
            "No overlap with sufficient clean coverage",
            ha="center",
            transform=zoom.transAxes,
        )
    for p in pairs:
        n = p["orders"][0]
        if p["mismatch_pct"] is not None:
            delta.scatter(n, p["mismatch_pct"], s=24, color=colors[n])
        else:
            delta.plot(n, 0.04, "x", color="gray", transform=delta.get_xaxis_transform())
    delta.axhline(0, color="#657079", lw=0.8)
    delta.set(
        xlabel="Lower order number in pair",
        ylabel="Median mismatch (%)",
        title="Signed flux difference at matched wavelengths   ·   × insufficient coverage",
    )
    top.set_title(
        "Native orders and final merge   ·   shaded intervals overlap", loc="left", fontsize=10
    )
    zoom.set(title="Overlap with largest absolute median mismatch   ·   bands show ±1σ per sample")
    for ax in (top, zoom):
        ax.set(xlabel="Vacuum wavelength (µm)", ylabel=FLUX)
    for ax in axes:
        ax.grid(alpha=0.16)
    _finish(
        fig,
        group,
        "Absolute-flux order comparison",
        group.obs.subtitle(None) + f" · {len(measured)}/{len(pairs)} measured overlaps",
        output,
        signature,
        view=view,
        full_path=full_path,
        display=display,
    )


def continuum_plot(
    orders, metrics, group, output, signature, *, display=None, full_path=None, view=None
):
    """Plot the issue 11 continuum estimates and phase profiles of xtellcor orders."""
    fig, axes = plt.subplots(3, 1, figsize=(12, 9.5), layout="constrained")
    top, folded, contrast = axes
    for i, o in enumerate(orders):
        color = COLORS[i % len(COLORS)]
        wave, flux, _ = plot_vectors(o)
        plot_line(top, wave, flux, lw=0.45, color=color, alpha=0.65)
        top.plot(metrics["bin_wavelength_um"][i], metrics["continuum"][i], color="black", lw=1.3)
        folded.plot(
            PHASE,
            100 * (np.asarray(metrics["profiles"][i], float) - 1),
            lw=0.7,
            color="#477592",
            alpha=0.28,
        )
    top.set(
        xlabel="Vacuum wavelength (µm)",
        ylabel=FLUX,
        title="Corrected orders and broad continuum estimate (black)",
    )
    folded.fill_between(
        PHASE,
        100 * (np.asarray(metrics["q16"], float) - 1),
        100 * (np.asarray(metrics["q84"], float) - 1),
        color="#578599",
        alpha=0.23,
        label="16th–84th percentiles across orders",
    )
    folded.plot(
        PHASE,
        100 * (np.asarray(metrics["stack"], float) - 1),
        "o-",
        color="#183d54",
        ms=4,
        label="Median",
    )
    folded.legend(fontsize=9)
    folded.set(xlabel="Fractional position along order", ylabel="Continuum residual (%)")
    contrast.axhline(0, color="gray", lw=0.8)
    contrast.scatter(
        metrics["orders"],
        [np.nan if v is None else v for v in metrics["per_order_contrast_pct"]],
        s=25,
        color=COLORS[0],
    )
    contrast.set(
        xlabel="Echelle order",
        ylabel="Center / edge − 1 (%)",
        title="Center-to-edge contrast by order",
    )
    for ax in axes:
        ax.grid(alpha=0.2)
    _finish(
        fig,
        group,
        "Order-scale continuum modulation",
        group.obs.subtitle(None)
        + f" · Stack contrast {fmt(metrics['contrast_pct'], 2)}%"
        + f" · Span {fmt(metrics['span_pct'], 2)}%",
        output,
        signature,
        display=display,
        view=view or spectral_view(orders),
        full_path=full_path,
    )
