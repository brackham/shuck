"""Generate or select the scientific diagnostic companions to the static report."""

import hashlib
import json
import os
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits
from PIL import Image

from shuck.control import FrameType
from shuck.qa_metadata import number
from shuck.qa_observing import (
    EXTREME_SCALE,
    LOW_SNR_RATIO,
    STANDARD_SNR,
    combined_snr,
    exposure_flags,
    exposure_rows,
    flag,
    standard_noise_flags,
    telluric_context,
)
from shuck.qa_orders import (
    BINS,
    MIN_BIN,
    MIN_OVERLAP,
    MIN_SNR,
    WINDOWS,
    continuum,
    overlap_agreement,
    transmission_windows,
)
from shuck.qa_paths import diagnostic_pair
from shuck.qa_science_plots import absolute_plot, continuum_plot, exposure_plot
from shuck.qa_spectral import FLUX_UNIT
from shuck.report_data import Diagnostic
from shuck.report_plots import read_merged, read_orders
from shuck.resources import spextool_root

STAGE = {
    "exposures": "combination",
    "absolute": "merge",
    "continuum": "telluric",
    "assessment": "telluric",
}
VERSION = 1
CONTRAST_LIMIT_PCT = 5
MIN_COHERENT_ORDERS = 8
MIN_SIGN_FRACTION = 0.8
SPECTRAL_SETTINGS = dict(
    transmission_gt=0.90,
    phase_bins=BINS,
    minimum_bin_samples=MIN_BIN,
    minimum_overlap_samples=MIN_OVERLAP,
    minimum_median_snr=MIN_SNR,
)
DEFINITIONS = {
    "exposures": "Equal-order median of native unmasked per-order median flux/error. Invalid "
    "fraction counts masked samples, nonfinite wavelength, flux or error, and nonpositive errors. "
    "Background is the median of per-order sky medians in DN/s. Shapes and shifts in arcsec.",
    "absolute": "Linear interpolation of the higher order onto the lower order's vacuum µm grid. "
    "Both native brackets and the comparison sample must be unmasked and in transmission windows. "
    "Median signed 100 × (lower / higher − 1) per pair, then median absolute value across pairs. "
    "pixel_error_pct is typical propagated 1σ ratio noise per pixel, assuming independent errors.",
    "continuum": "High-transmission median flux in 20 native pixel bins. Remove the log slope "
    "between neighboring order medians and normalize each detrended order by its median. "
    "Contrast compares mean central 20% to equally weighted blue and red outer 20% regions. "
    "Span is max minus min of all 20 stack bins. The band is inter-order dispersion.",
    "assessment": "S/N is the equal-order median of native unmasked median flux/error. "
    "Time is the absolute difference of recorded mean exposure starts. Pointings use the first "
    "member of each group with complete coordinates and all members within one arcminute.",
}


def _clean(value):
    if isinstance(value, dict):
        return {k: _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [_clean(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return number(value)
    if isinstance(value, np.integer):
        return int(value)
    return value


def _membership(group):
    return [
        (x.name, asdict(x.obs), x.method, x.geometry, x.displacement, x.scale, x.ra, x.dec)
        for x in group.exposures
    ]


def _provenance(night, group, standard, kind):
    proc = night.proc
    files = [night.source]
    context = {
        "group": group.id,
        "observation": asdict(group.obs),
        "membership_known": group.membership_known,
    }
    settings = {}
    if kind == "exposures":
        settings = dict(min_peers=3, min_relative_snr=LOW_SNR_RATIO, extreme_scale=EXTREME_SCALE)
        if group.role == FrameType.STANDARD:
            settings["standard_snr_limit"] = STANDARD_SNR
        context["members"] = _membership(group)
        files.extend((proc / f"{group.id}.combined.fits", group.diagnostics["combination"].json))
        for x in group.exposures:
            files.extend([proc / f"{Path(x.name).stem}.extracted.fits", x.diagnostic.json])
    else:
        files.append(proc / f"{group.id}.corrected.fits")
        if kind == "absolute":
            files.append(proc / f"{group.id}.merged.fits")
        if kind == "assessment":
            settings = dict(standard_snr_limit=STANDARD_SNR, absolute_airmass_limit=0.1)
            files.extend(
                [
                    proc / f"{group.id}.combined.fits",
                    group.diagnostics["combination"].json,
                    group.diagnostics["telluric"].json,
                ]
            )
            context.update(
                standard=group.standard, members=_membership(group), delta=group.difference
            )
            if standard:
                context["standard_members"] = _membership(standard)
                files.extend(
                    [
                        proc / f"{standard.id}.combined.fits",
                        proc / f"{standard.id}.telluric.fits",
                        standard.diagnostics["combination"].json,
                    ]
                )
        else:
            settings = dict(SPECTRAL_SETTINGS)
            if kind == "continuum":
                settings.update(
                    contrast_limit_pct=CONTRAST_LIMIT_PCT,
                    min_orders=MIN_COHERENT_ORDERS,
                    min_same_sign_fraction=MIN_SIGN_FRACTION,
                )

    def stamp(path):
        if path.is_file():
            stat = path.stat()
            return dict(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
        return None

    inputs = {os.path.relpath(p, night.qa): stamp(p) for p in files}
    record = dict(
        version=VERSION,
        kind=kind,
        inputs=inputs,
        context=context,
        settings=settings,
        definition=DEFINITIONS[kind],
    )
    if kind in ("absolute", "continuum"):
        record["transmission_windows_sha256"] = hashlib.sha256(
            (spextool_root() / WINDOWS).read_bytes()
        ).hexdigest()
    signature = hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()
    return record, signature


def modulation_flags(metrics, group_id):
    """Experimental review rule for a coherent deviation in the xtellcor order stack."""
    c = metrics["contrast_pct"]
    if (
        c is not None
        and abs(c) >= CONTRAST_LIMIT_PCT
        and metrics["measured_orders"] >= MIN_COHERENT_ORDERS
        and metrics["same_sign_fraction"] is not None
        and metrics["same_sign_fraction"] >= MIN_SIGN_FRACTION
    ):
        return [
            flag(
                "Experimental",
                group_id,
                "Coherent order modulation",
                c,
                "%",
                "|contrast| ≥ 5%, ≥8 orders, ≥80% with stack sign",
                "A recurring center-to-edge pattern can bias continuum or line depths.",
            )
        ]
    return []


def _calculate(night, group, standard, kind, image, signature):
    proc = night.proc
    if kind == "exposures":
        rows = exposure_rows(group, proc)
        flags = exposure_flags(rows) if group.membership_known else []
        exposure_plot(rows, flags, group, image, signature)
        result = dict(exposures=rows, flags=flags)
        if group.role == FrameType.STANDARD:
            result["standard_snr"] = combined_snr(proc, group)
            flags.extend(standard_noise_flags(result["standard_snr"], group.id))
        return result
    corrected = proc / f"{group.id}.corrected.fits"
    orders = []
    header = {}
    if corrected.is_file():
        with fits.open(corrected, memmap=False) as h:
            header = h[0].header
            if header.get("SCIGRP", group.id) != group.id:
                raise ValueError("corrected FITS identifies another science group")
            orders = read_orders(h, flux_unit=FLUX_UNIT)
    if kind == "assessment":
        if header.get("STDGRP", group.standard) != group.standard:
            raise ValueError("corrected FITS identifies a different standard")
        for g, role in ((group, "SCIENCE"), (standard, "STANDARD")):
            names = {
                line[len(role) + 1 :]
                for line in header.get("HISTORY", [])
                if line.startswith(role + " ")
            }
            if g and names and names != {x.name for x in g.exposures}:
                raise ValueError(f"corrected {role.lower()} membership differs from report")
        return telluric_context(group, standard, proc, orders, header)
    if not orders:
        raise ValueError("corrected order tables unavailable")
    bounds = transmission_windows()
    if kind == "continuum":
        m = continuum(orders, bounds)
        m["flags"] = modulation_flags(m, group.id)
        continuum_plot(orders, m, group, image, signature)
        return m
    m = overlap_agreement(orders, bounds)
    merged = None
    merged_path = proc / f"{group.id}.merged.fits"
    if merged_path.is_file():
        merged = read_merged(merged_path, group)
    absolute_plot(orders, merged, m, group, image, signature)
    return m


def _saved_diagnostic(sidecar, png, signature):
    data = json.loads(sidecar.read_text(encoding="utf-8"))
    if data["signature"] != signature:
        raise ValueError("inputs or metric version changed")
    if png is not None:
        with Image.open(png) as im:
            if im.info.get("Shuck-QA") != signature:
                raise ValueError("figure and measurements differ")
    return data


def select_scientific_diagnostics(night, *, refresh):
    """Report-only reads current sidecars. Explicit generation writes exclusively to QA."""
    for group in night.groups.values():
        kinds = ["exposures"]
        if group.role == FrameType.SCIENCE:
            kinds.extend(["absolute", "continuum", "assessment"])
        for kind in kinds:
            prefix = night.paths.stage_directory(STAGE[kind]) / f"{kind}_{group.id}"
            png, sidecar = diagnostic_pair(prefix)
            if (
                kind in ("absolute", "continuum")
                and not (night.proc / f"{group.id}.corrected.fits").is_file()
            ):
                continue
            if not refresh and not sidecar.exists():
                continue
            try:
                standard = night.groups.get(group.standard)
                provenance, signature = _provenance(night, group, standard, kind)
                # Preserve the original absolute comparison. A separate display companion
                # uses these exact measurements when only the plotting policy changes.
                data = None
                if not refresh or kind == "absolute":
                    try:
                        data = _saved_diagnostic(
                            sidecar, None if kind == "assessment" else png, signature
                        )
                    except (KeyError, ValueError, OSError, TypeError):
                        if not refresh:
                            raise
                if data is None:
                    if prefix.parent.resolve() != prefix.parent:
                        raise ValueError("diagnostic directory follows a symlink")
                    prefix.parent.mkdir(parents=True, exist_ok=True)
                    with TemporaryDirectory(dir=prefix.parent) as tmp:
                        image = Path(tmp) / png.name
                        metrics = _calculate(night, group, standard, kind, image, signature)
                        data = dict(provenance=provenance, signature=signature, **_clean(metrics))
                        staged = Path(tmp) / sidecar.name
                        staged.write_text(
                            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
                        )
                        if kind != "assessment":
                            image.replace(png)
                        if not sidecar.is_file() or staged.read_bytes() != sidecar.read_bytes():
                            staged.replace(sidecar)
                group.scientific[kind] = Diagnostic(png, sidecar, data)
            except (KeyError, ValueError, OSError, TypeError) as exc:
                group.issues.append(f"Scientific QA ({kind}) unavailable: {exc}.")
