"""Optional display-only rendering of spectra stored in Shuck FITS tables."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy import units as u
from astropy.io import fits
from PIL import Image

from shuck.merge import MergedSpectrum
from shuck.provenance import combined_inputs
from shuck.qa import draw_combination, draw_telluric
from shuck.qa_paths import write_report_file
from shuck.qa_spectral import FLUX_UNIT


@dataclass
class SavedOrder:
    order: int
    wavelength_micron: np.ndarray
    flux: np.ndarray
    uncertainty: np.ndarray
    mask: np.ndarray


def spectral_vectors(hdu, *, flux_unit=None):
    """Read native Shuck table vectors, converting declared units when requested."""
    w, f, error, mask = (hdu.data[key] for key in ("WAVELENGTH", "FLUX", "UNCERTAINTY", "MASK"))
    if flux_unit is not None:

        def convert(values, name, expected):
            unit = hdu.columns[name].unit
            if unit and unit != expected:
                return values * u.Unit(unit).to(u.Unit(expected))
            return values

        w = convert(w, "WAVELENGTH", "um")
        f = convert(f, "FLUX", flux_unit)
        error = convert(error, "UNCERTAINTY", flux_unit)
    return w, f, error, mask


def read_orders(hdus, prefix="ORDER", *, flux_unit=None):
    """Read the saved Shuck order extensions in FITS order."""
    return [
        SavedOrder(int(h.name[len(prefix) :]), *spectral_vectors(h, flux_unit=flux_unit))
        for h in hdus[1:]
        if h.name.startswith(prefix)
    ]


def read_merged(path, group):
    """Read mc_mergespec output on the same physical scale as the corrected orders."""
    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header
        if header.get("SCIGRP", group.id) != group.id:
            raise ValueError("merged FITS identifies another science group")
        orders = tuple(int(v) for v in header.get("ORDERS", "").split(",") if v)
        overlaps = group.diagnostics["merge"].metrics.get("overlap_ranges_micron") or ()
        return MergedSpectrum(
            *spectral_vectors(hdus["SPECTRUM"], flux_unit=FLUX_UNIT), orders, tuple(overlaps)
        )


def _redraw(sources, stage, group, output, signature, standard):
    metadata = {"Shuck-Display": signature}
    with fits.open(sources[0], memmap=False) as hdus:
        if stage == "telluric":
            with (
                fits.open(sources[1], memmap=False) as corr,
                fits.open(sources[2], memmap=False) as std,
            ):
                metrics = group.diagnostics[stage].metrics
                if (
                    metrics.get("science_group", group.id) != group.id
                    or metrics.get("standard_group", standard.id) != standard.id
                ):
                    raise ValueError("telluric sidecar identifies different groups")
                if hdus[0].header.get("SCIGRP", group.id) != group.id:
                    raise ValueError("corrected FITS identifies a different science group")
                if hdus[0].header.get("STDGRP", standard.id) != standard.id:
                    raise ValueError("corrected FITS records a different standard group")
                histories = [
                    {
                        line.removeprefix("STANDARD ")
                        for line in h[0].header.get("HISTORY", [])
                        if line.startswith("STANDARD ")
                    }
                    for h in (hdus, corr)
                ]
                standard_inputs = {exp.name for exp in standard.exposures}
                if any(names and names != standard_inputs for names in histories):
                    raise ValueError("standard input lists differ across saved products")
                draw_telluric(
                    read_orders(hdus),
                    read_orders(corr),
                    read_orders(std),
                    read_orders(corr, "VEGA"),
                    output,
                    target=group.obs.target,
                    mode=group.obs.mode,
                    standard=standard.obs.target,
                    difference=hdus[0].header.get("AMDIFF"),
                    velocity=corr[0].header.get("VEGASHFT"),
                    png_metadata=metadata,
                )
        elif stage == "combination":
            header = hdus[0].header
            inputs = [name for name, _ in combined_inputs(header)]
            recorded = group.diagnostics[stage].metrics.get("input_files")
            if header.get("COMBID", group.id) != group.id or (
                inputs and recorded and inputs != recorded
            ):
                raise ValueError("combined FITS and QA identify different inputs")
            orders = read_orders(hdus)
            if not orders:
                raise ValueError("no combined order tables")
            draw_combination(
                orders,
                hdus[0].header.get("SCALEORD", "—"),
                output,
                group.combined_obs,
                png_metadata=metadata,
            )


def _table_signature(group, stage, sources, standard):
    """Also recognizes merge companions written before the interactive viewers."""
    inputs = [
        asdict(group.combined_obs if stage == "combination" else group.obs),
        [(p.name, p.stat().st_size, p.stat().st_mtime_ns) for p in sources],
        standard.obs.target if standard else None,
        group.diagnostics[stage].metrics.get("overlap_ranges_micron"),
    ]
    return hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()


def png_info(path):
    if not path.is_file() or path.resolve() != path:
        return {}
    with Image.open(path) as image:
        return image.info


def write_plot(path, staged):
    """Replace only a Shuck display or a Matplotlib original with its sidecar."""
    if path.is_file():
        info = png_info(path)
        original = path.with_suffix(".json").is_file() and info.get("Software", "").startswith(
            "Matplotlib"
        )
        if not (original or info.get("Shuck-Display") or info.get("Shuck-QA")):
            raise ValueError(f"Retained unrecognized PNG at {path}")
    write_report_file(path, staged.read_bytes())


def retire_png(night, path):
    """Never change run records or remove files explicitly listed in a legacy manifest."""
    relative = path.relative_to(night.qa)
    entries = night.summary.get("qa_files", [])
    if not isinstance(entries, list) or any(
        Path(entry).parts[-len(relative.parts) :] == relative.parts
        for entry in entries
        if isinstance(entry, str)
    ):
        night.issues.append(f"Retained manifest entry {relative}.")
        return
    if path.resolve() != path:
        raise ValueError(f"Retained symlink at {relative}")
    path.unlink()
    if not any(path.parent.iterdir()):
        path.parent.rmdir()


def select_png(night, group, kind, diag, signature, *, refreshed):
    """Prefer the signed current PNG, then a verified old copy, then an original."""
    info = png_info(diag.png)
    stamp = info.get("Shuck-Display")
    mismatched = kind == "absolute" and info.get("Shuck-QA") != diag.metrics["signature"]
    if (stamp and stamp != signature) or (info and mismatched):
        diag.display_png = None
        group.issues.append(f"Outdated {kind} figure. Try --refresh-plots.")
        stamp = None
    elif stamp == signature:
        diag.display_png = diag.png
        if not refreshed:
            return
    for old in night.paths.legacy_figures(kind, group.id):
        if not old.is_file():
            continue
        try:
            legacy = png_info(old)
            matches = legacy.get("Shuck-QA") == signature
            if not matches and kind == "merge":
                matches = legacy.get("Shuck-QA") == _table_signature(
                    group,
                    kind,
                    [night.proc / f"{group.id}.merged.fits"],
                    night.groups.get(group.standard),
                )
            if not matches or "Shuck-Range" in legacy:
                if refreshed:
                    group.issues.append(f"Retained unverified plot {old.relative_to(night.qa)}.")
            elif refreshed and stamp == signature:
                retire_png(night, old)
            elif stamp != signature:
                diag.display_png = old
                return
        except (OSError, ValueError) as exc:
            group.issues.append(f"Retained legacy plot {old.name}: {exc}")


def select_spectral_plots(night, *, refresh):
    """Update the canonical combination and telluric plots from the saved spectra."""
    for group in night.groups.values():
        for stage, suffix in (
            ("combination", "combined"),
            ("telluric", "corrected"),
        ):
            if stage not in group.diagnostics:
                continue
            diag = group.diagnostics[stage]
            source = night.proc / f"{group.id}.{suffix}.fits"
            if not source.is_file():
                continue
            sources = [source]
            standard = night.groups.get(group.standard)
            if stage == "telluric":
                if standard is None:
                    continue
                sources.extend(
                    night.proc / f"{standard.id}.{ext}.fits" for ext in ("telluric", "combined")
                )
                if not all(p.is_file() for p in sources):
                    continue
            signature = _table_signature(group, stage, sources, standard)
            try:
                if refresh:
                    with TemporaryDirectory() as tmp:
                        image = Path(tmp) / diag.png.name
                        _redraw(sources, stage, group, image, signature, standard)
                        write_plot(diag.png, image)
                select_png(night, group, stage, diag, signature, refreshed=refresh)
            except (ValueError, OSError, KeyError, TypeError) as exc:
                group.issues.append(f"Could not load {stage} plot: {exc}")
