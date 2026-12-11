"""Observational context for the Spextool-equivalent extraction and telluric stages."""

from datetime import datetime
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits

from shuck.qa_metadata import number, order_median
from shuck.qa_orders import valid
from shuck.report_data import model_assets
from shuck.report_plots import read_orders

LOW_SNR_RATIO = 1 / 3
EXTREME_SCALE = 3
STANDARD_SNR = 20


def _finite_median(a):
    finite = a[np.isfinite(a)]
    return float(np.median(finite)) if len(finite) else None


def _snr(order):
    good = valid(order)
    return _finite_median(order.flux[good] / order.uncertainty[good])


def _utc(obs):
    try:
        return datetime.fromisoformat(f"{obs.date}T{obs.utc}").isoformat()
    except ValueError:
        return None


def _measure_extraction(h, row, path):
    tables = [ext for ext in h[1:] if ext.name.startswith("ORDER")]
    orders = read_orders(h)
    total = sum(o.flux.size for o in orders)
    if not total:
        return
    row.update(
        source=path.name,
        snr=order_median(_snr(o) for o in orders),
        invalid_pct=100 * sum(np.count_nonzero(~valid(o)) for o in orders) / total,
    )
    for key, card in (
        ("fwhm", "APFWHM"),
        ("aperture", "APPOS"),
        ("trace", "TRCRMS"),
    ):
        value = order_median(ext.header.get(card) for ext in tables)
        if value is not None:
            row[key] = value
    sky = [
        _finite_median(ext.data["BACKGROUND"])
        for ext in tables
        if "BACKGROUND" in ext.columns.names
    ]
    row["background"] = order_median(sky)
    if row["geometry"] == "Measured":
        shifts = []
        for ext in tables:
            if {"SLITLOW", "SLITHIGH", "BGUSED"} <= set(ext.columns.names):
                nrows = ext.columns["BGUSED"].format.repeat
                start, step = ext.header.get("BGROW0"), ext.header.get("BGSTEP")
                if start is not None and step is not None:
                    centers = (ext.data["SLITLOW"] + ext.data["SLITHIGH"]) / 2
                    shifts.append(_finite_median(centers - start - step * (nrows - 1) / 2))
        if (shift := order_median(shifts)) is not None:
            row["displacement"] = shift


def exposure_rows(group, proc):
    """Measure mc_extpsspec-like saved extractions and mc_getspecscale group factors."""
    rows = []
    for exp in group.exposures:
        path = proc / f"{Path(exp.name).stem}.extracted.fits"
        parts = exp.name.split(".")
        row = dict(
            name=exp.name,
            identifier=next((s for s in reversed(parts) if s.isdigit()), Path(exp.name).stem),
            utc=_utc(exp.obs),
            seconds=exp.obs.seconds,
            airmass=exp.obs.airmass,
            geometry=exp.geometry,
            scale=exp.scale,
            displacement=exp.displacement,
            invalid_pct=None,
            background=None,
            snr=exp.metric("median_signal_to_noise"),
            fwhm=exp.metric("aperture_fwhm_arcsec"),
            aperture=exp.metric("aperture_position_arcsec"),
            trace=exp.metric("trace_rms_arcsec"),
            source="Extraction QA",
        )
        if path.is_file():
            try:
                with fits.open(path, memmap=False) as h:
                    _measure_extraction(h, row, path)
            except (OSError, ValueError, KeyError, TypeError) as exc:
                row["read_error"] = str(exc)
        if row["background"] is None:
            row["background"] = order_median(
                v.get("median_sky_dn_per_s")
                for v in (exp.diagnostic.metrics.get("background_by_order") or {}).values()
            )
        rows.append(row)
    return rows


def flag(level, subject, metric, value, unit, rule, meaning):
    return dict(
        level=level,
        subject=subject,
        metric=metric,
        value=value,
        unit=unit,
        rule=rule,
        interpretation=meaning,
    )


def exposure_flags(rows):
    """Find severe within-visit losses in saved extraction S/N and combination scale."""
    flags = []
    for r in rows:
        peers = [
            p["snr"]
            for p in rows
            if p is not r
            and r["seconds"] is not None
            and p["seconds"] == r["seconds"]
            and p["snr"] is not None
        ]
        reference = order_median(peers)
        if len(peers) >= 3 and reference and reference > 0 and r["snr"] is not None:
            if r["snr"] < reference * LOW_SNR_RATIO:
                flags.append(
                    flag(
                        "Advisory",
                        r["name"],
                        "Low extracted S/N",
                        r["snr"],
                        "S/N",
                        f"< ⅓ of same-integration peer median {reference:.2f} (≥3 peers)",
                        "Inspect the trace and aperture for the loss of signal.",
                    )
                )
        if r["scale"] is not None and not 1 / EXTREME_SCALE <= r["scale"] <= EXTREME_SCALE:
            flags.append(
                flag(
                    "Advisory",
                    r["name"],
                    "Extreme combination scale",
                    r["scale"],
                    "×",
                    "Scale outside [⅓, 3]",
                    "The selected order requires a large throughput adjustment.",
                )
            )
    return flags


def _pointing(group):
    if not group or not group.membership_known or not group.exposures:
        return None
    try:
        ra = [e.ra for e in group.exposures]
        dec = [e.dec for e in group.exposures]
        if not all(isinstance(v, str) and ":" in v for v in ra + dec):
            return None
        positions = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
        if np.all(positions.separation(positions[0]).arcmin <= 1):
            return positions[0]
    except (ValueError, TypeError):
        pass
    return None


def combined_snr(proc, group):
    """Read an xcombspec product and summarize its usable per-order S/N."""
    if group is None:
        return None
    path = proc / f"{group.id}.combined.fits"
    if path.is_file():
        with fits.open(path, memmap=False) as h:
            orders = read_orders(h)
            if orders:
                return order_median(_snr(o) for o in orders)
    return group.combined_snr


def standard_noise_flags(snr, subject):
    """Identify a material formal noise contribution from an xtellcor standard."""
    flags = []
    if snr is not None and snr < STANDARD_SNR:
        flags.append(
            flag(
                "Advisory",
                subject,
                "Low standard S/N",
                snr,
                "S/N",
                "Standard S/N < 20",
                "Standard noise alone contributes roughly 5% or more per sample.",
            )
        )
    return flags


def telluric_context(group, standard, proc, corrected, header):
    """Summarize xtellcor inputs, formal precision and the two observed sight lines."""
    a, b = _pointing(group), _pointing(standard)
    mjd = number(header.get("AVE_MJD", group.combined.get("AVE_MJD")))
    std_mjd = number(standard.combined.get("AVE_MJD")) if standard else None
    diff = number(header.get("AMDIFF", group.difference))
    snr = combined_snr(proc, standard)
    flags = standard_noise_flags(snr, group.id)
    if diff is not None and abs(diff) > 0.1:
        flags.append(
            flag(
                "Advisory",
                group.id,
                "Airmass difference",
                diff,
                "airmass",
                "|standard − science| > 0.1",
                "The two sight lines sample different atmospheric columns.",
            )
        )
    stellar = standard.stellar if standard else {}
    return dict(
        stellar_fits={
            key: stellar[key]
            for key in (
                "SPTYPE",
                "SPECTYPE",
                "BMAG",
                "VMAG",
                "CATRV",
                "VEGASHFT",
                "EARTHLSR",
                "SLTW_ARC",
                "IPCOEF0",
                "IPCOEF1",
                "IPCOEF2",
            )
            if key in stellar
        },
        model_files=model_assets(stellar),
        standard=group.standard,
        standard_snr=snr,
        science_snr=combined_snr(proc, group),
        corrected_snr=order_median(_snr(o) for o in corrected),
        delta_airmass=diff,
        separation_min=abs(mjd - std_mjd) * 1440 if None not in (mjd, std_mjd) else None,
        separation_deg=a.separation(b).deg if a is not None and b is not None else None,
        flags=flags,
    )
