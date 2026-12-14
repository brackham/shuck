"""Optional display-only rendering of spectra stored in Shuck FITS tables."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from PIL import Image

from shuck.merge import MergedSpectrum
from shuck.provenance import combined_inputs
from shuck.qa_panels import MULTIPLIER_UNIT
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


def read_product(path, kind, group):
    """Read each xcombspec or xtellcor table on its own native wavelength grid."""
    with fits.open(path, memmap=False) as h:
        header = h[0].header
        key, unit = {
            "combined": ("COMBID", "DN/s"),
            "corrected": ("SCIGRP", FLUX_UNIT),
            "response": ("STDGRP", MULTIPLIER_UNIT),
        }[kind]
        if header.get(key, group.id) != group.id:
            raise ValueError(f"{kind} FITS identifies a different group")
        if kind == "combined":
            inputs = [name for name, _ in combined_inputs(header)]
            recorded = group.diagnostics["combination"].metrics.get("input_files")
            if inputs and recorded and inputs != recorded:
                raise ValueError("combined FITS and QA identify different inputs")
        orders = read_orders(h, flux_unit=unit)
        if not orders or len({o.order for o in orders}) != len(orders):
            raise ValueError(f"missing or duplicate {kind} orders")
        models = read_orders(h, "VEGA", flux_unit=FLUX_UNIT) if kind == "response" else []
        return orders, models, header


def check_telluric(group, standard, corrected, response):
    """Require consistent associations before linking atmospheric and science panels."""
    metrics = group.diagnostics["telluric"].metrics
    if (
        metrics.get("science_group", group.id) != group.id
        or metrics.get("standard_group", standard.id) != standard.id
        or corrected.get("STDGRP", standard.id) != standard.id
    ):
        raise ValueError("telluric products identify different groups")
    for header, role, owner in (
        (corrected, "STANDARD", standard),
        (response, "STANDARD", standard),
        (corrected, "SCIENCE", group),
    ):
        names = {
            line.removeprefix(role + " ")
            for line in header.get("HISTORY", [])
            if line.startswith(role + " ")
        }
        if names and names != {exp.name for exp in owner.exposures}:
            raise ValueError(f"{role} input lists differ across saved products")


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
    mismatched = (
        kind in ("absolute", "continuum", "exposures")
        and info.get("Shuck-QA") != diag.metrics["signature"]
    )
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
