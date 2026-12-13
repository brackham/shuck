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
from shuck.qa import draw_combination, draw_telluric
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
    metadata = {"Shuck-QA": signature}
    with fits.open(sources[0], memmap=False) as hdus:
        if stage == "telluric":
            with (
                fits.open(sources[1], memmap=False) as corr,
                fits.open(sources[2], memmap=False) as std,
            ):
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


def select_spectral_plots(night, *, refresh):
    """Select companion figures only while their inputs and heading metadata match."""
    for group in night.groups.values():
        for stage, suffix in (
            ("combination", "combined"),
            ("telluric", "corrected"),
        ):
            if stage not in group.diagnostics:
                continue
            diag = group.diagnostics[stage]
            source = night.proc / f"{group.id}.{suffix}.fits"
            output = night.paths.refreshed(stage, group.id)
            if not refresh and not output.exists():
                output = night.paths.legacy_plots / output.name
            directory = output.parent
            if not source.is_file() or (not refresh and not output.is_file()):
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
            inputs = [
                asdict(group.combined_obs if stage == "combination" else group.obs),
                [(p.name, p.stat().st_size, p.stat().st_mtime_ns) for p in sources],
                standard.obs.target if standard else None,
                diag.metrics.get("overlap_ranges_micron"),
            ]
            signature = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
            try:
                if refresh:
                    directory.mkdir(parents=True, exist_ok=True)
                    with TemporaryDirectory(dir=directory) as tmp:
                        image = Path(tmp) / output.name
                        _redraw(sources, stage, group, image, signature, standard)
                        image.replace(output)
                with Image.open(output) as image:
                    if image.info.get("Shuck-QA") == signature:
                        diag.refreshed_png = output
            except (ValueError, OSError, KeyError, TypeError) as exc:
                group.issues.append(f"Could not load {stage} companion plot: {exc}")
