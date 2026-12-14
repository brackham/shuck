"""Offline spectral displays, derived only from saved spectra and current QA sidecars."""

from __future__ import annotations

import base64
import hashlib
import json
from dataclasses import asdict
from importlib.metadata import distribution
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

from shuck.qa import draw_merge
from shuck.qa_orders import clear_pixels, valid
from shuck.qa_paths import write_report_file
from shuck.qa_science_plots import absolute_plot
from shuck.qa_spectral import (
    FLUX_LABEL,
    FLUX_UNIT,
    display_range,
    display_settings,
    display_windows,
    gap_indices,
    spectral_view,
)
from shuck.report_data import Viewer
from shuck.report_plots import (
    png_info,
    read_merged,
    read_orders,
    retire_png,
    select_png,
    write_plot,
)

VIEWER_VERSION = 1
ASSETS = Path(__file__).with_name("report_assets")


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _signature(record):
    return _digest(json.dumps(record, sort_keys=True).encode())


def _assets(paths, refresh):
    """One unmodified Plotly bundle and license per night, from the pinned wheel."""
    package = distribution("plotly")
    license_text = package.read_text("licenses/LICENSE.txt")
    if not license_text:
        raise ValueError("Plotly license unavailable")
    files = {
        "plotly.min.js": package.locate_file("plotly/package_data/plotly.min.js").read_bytes(),
        "plotly-LICENSE.txt": license_text.encode(),
        "viewer.js": (ASSETS / "viewer.js").read_bytes(),
        "report.css": (ASSETS / "report.css").read_bytes(),
    }
    for name, data in files.items():
        path = paths.asset(name)
        if not path.is_file() or path.read_bytes() != data:
            if not refresh:
                raise ValueError(f"missing or outdated {name}")
            write_report_file(path, data)
    return {"plotly": package.version, **{k: _digest(v) for k, v in files.items()}}


def _encode(values, dtype="<f8"):
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode("ascii")


def _native(s):
    # Preserve even invalid samples. Only the drawing vectors acquire gaps.
    return dict(
        order=getattr(s, "order", None),
        wave=_encode(s.wavelength_micron),
        flux=_encode(s.flux),
        error=_encode(s.uncertainty),
        mask=_encode(s.mask, "<u2"),
        gaps=gap_indices(s.wavelength_micron).tolist(),
    )


def _payload(group, kind, merged, orders, diagnostic, signature):
    absolute = kind == "absolute"
    spectra = [*orders, merged] if merged is not None else orders
    windows = display_windows()
    view = spectral_view(spectra, windows=windows)
    data = dict(
        signature=signature,
        kind=kind,
        unit=FLUX_LABEL,
        view=asdict(view),
        note=view.note,
        title=f"{group.obs.target} · {group.obs.mode} — "
        + ("Absolute-flux order comparison" if absolute else "Merged spectrum"),
        subtitle=group.obs.subtitle(None if absolute else group.merged_snr),
        spectra=[_native(s) for s in (orders if absolute else [merged])],
    )
    if absolute:
        data["pairs"] = diagnostic.metrics["pairs"]
    else:
        good = valid(merged)
        err = merged.uncertainty[good]
        selected = err[clear_pixels(merged.wavelength_micron[good], windows)] if view.clear else err
        data.update(
            overlaps=merged.overlap_ranges,
            error_range=[0, display_range(selected, robust=True)[1]],
            error_full=[0, display_range(err)[1]],
            snr_range=display_range(merged.flux[good] / err),
        )
    # Classic scripts work under file:// without local fetch, XHR or module imports.
    body = (
        b"document.currentScript.shuck="
        + json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
        + b";\n"
    )
    return f"// {signature} {_digest(body)}\n".encode() + body


def _current(path, signature):
    header, _, body = path.read_bytes().partition(b"\n")
    return header == f"// {signature} {_digest(body)}".encode()


def _source(path):
    stat = path.stat()
    return path.name, stat.st_size, stat.st_mtime_ns, _digest(path.read_bytes())


def _static(night, group, kind, diagnostic, signature, build, merged, orders):
    full = night.paths.spectral(kind, group.id, "full", "png")
    if build:
        with TemporaryDirectory() as tmp:
            default = Path(tmp) / diagnostic.png.name
            expanded = Path(tmp) / "full.png"
            if kind == "merge":
                draw_merge(
                    merged,
                    default,
                    group.obs,
                    png_metadata={"Shuck-Display": signature},
                    full_path=expanded,
                )
            else:
                absolute_plot(
                    orders,
                    merged,
                    diagnostic.metrics,
                    group,
                    default,
                    diagnostic.metrics["signature"],
                    display=signature,
                    full_path=expanded,
                )
            write_plot(diagnostic.png, default)
            if expanded.exists():
                write_plot(full, expanded)
            else:
                old = png_info(full)
                if old.get("Shuck-Range") == "full" and (
                    old.get("Shuck-Display") or old.get("Shuck-QA")
                ):
                    retire_png(night, full)
    select_png(night, group, kind, diagnostic, signature, refreshed=build)
    info = png_info(full)
    if (
        info.get("Shuck-Range") == "full"
        and info.get("Shuck-Display", info.get("Shuck-QA")) == signature
    ):
        diagnostic.full_png = full


def select_viewers(night, *, refresh, new_reduction):
    """Select current displays without measuring the spectra on ordinary report builds."""
    paths = night.paths
    build = refresh or new_reduction
    assets = None
    settings = display_settings()
    for group in night.groups.values():
        if "merge" not in group.diagnostics:
            continue
        merged_file = night.proc / f"{group.id}.merged.fits"
        merged = None
        merged_stamp = None
        for kind in ("merge", "absolute"):
            absolute = kind == "absolute"
            diag = group.scientific.get(kind) if absolute else group.diagnostics[kind]
            if not diag or (not absolute and not merged_file.is_file()):
                continue
            script = paths.spectral(kind, group.id, "interactive", "js")
            try:
                sources = []
                orders = []
                if merged_file.is_file():
                    if merged_stamp is None:
                        merged_stamp = _source(merged_file)
                    sources.append(merged_stamp)
                    if build and merged is None:
                        merged = read_merged(merged_file, group)
                if absolute:
                    corrected = night.proc / f"{group.id}.corrected.fits"
                    sources.append(_source(corrected))
                    if build:
                        with fits.open(corrected, memmap=False) as hdus:
                            if hdus[0].header.get("SCIGRP", group.id) != group.id:
                                raise ValueError("corrected FITS identifies another science group")
                            orders = read_orders(hdus, flux_unit=FLUX_UNIT)
                static = _signature([kind, sources, asdict(group.obs), diag.metrics, settings])
                _static(night, group, kind, diag, static, build, merged, orders)
                if not build and not script.is_file():
                    continue
                if assets is None:
                    assets = _assets(paths, build)
                shared = group.diagnostics["merge"].viewer if absolute else None
                if absolute and merged_file.is_file() and not shared:
                    raise ValueError("merged display unavailable")
                signature = _signature(
                    [static, VIEWER_VERSION, assets, shared.signature if shared else None]
                )
                if build:
                    write_report_file(
                        script, _payload(group, kind, merged, orders, diag, signature)
                    )
                if _current(script, signature):
                    diag.viewer = Viewer(script.with_suffix(".html"), script, signature, shared)
                else:
                    raise ValueError("outdated spectral data")
            except (ImportError, KeyError, ValueError, TypeError, OSError) as exc:
                group.issues.append(f"Could not load {kind} display: {exc}. Try --refresh-plots.")
