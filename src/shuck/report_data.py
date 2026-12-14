"""Read-only inventory of one control plan and its saved reduction products."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path

from astropy.io import fits
from astropy.time import Time

from shuck.control import SMALL_DARK_GROUP_SIZE, ControlFile, FrameType
from shuck.provenance import combined_inputs, plan_digest
from shuck.qa_metadata import GroupObservation, Observation, integration, number, order_median
from shuck.qa_paths import QAPaths, basename


def model_assets(header):
    """Recover the correction's recorded resource names across wrapped FITS HISTORY cards."""
    assets = {}
    active = None
    for line in header.get("HISTORY", []):
        if line.startswith(("VEGA_MODEL ", "IP_COEFFICIENTS ")):
            active, value = line.split(" ", 1)
            assets[active] = value
        elif active and not line.startswith("STANDARD "):
            assets[active] += line
        else:
            active = None
    return {k: Path(v).name for k, v in assets.items()}


def _json(path, issues):
    if path.is_file():
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                raise ValueError("expected a JSON object")
            return data
        except (OSError, ValueError) as exc:
            issues.append(f"Cannot read {path.name}: {exc}")
    return {}


def _header(path, issues):
    if path.is_file():
        try:
            return fits.getheader(path, 0)
        except (OSError, ValueError) as exc:
            issues.append(f"Cannot read {path.name}: {exc}")
    return fits.Header()


@dataclass(frozen=True)
class Viewer:
    page: Path
    payload: Path
    signature: str
    sources: dict[str, tuple[Path, str]] = field(default_factory=dict)
    gallery: Path | None = None


@dataclass
class Diagnostic:
    png: Path
    json: Path
    metrics: dict
    display_png: Path | None = field(init=False)
    full_png: Path | None = None
    viewer: Viewer | None = None

    def __post_init__(self):
        self.display_png = self.png if self.png.is_file() else None

    @classmethod
    def read(cls, paths, stage, key, issues, group=None):
        png, metrics = paths.discover(stage, key, group)
        return cls(png, metrics, _json(metrics, issues))


@dataclass
class Exposure:
    name: str
    obs: Observation
    diagnostic: Diagnostic
    method: str
    geometry: str
    displacement: float | None
    failed: float | None
    scale: float | None
    ra: str | None
    dec: str | None

    def metric(self, key):
        return order_median(self.diagnostic.metrics.get(key) or {})


@dataclass
class Group:
    id: str
    role: FrameType
    obs: GroupObservation
    exposures: list[Exposure]
    planned_only: list[str]
    calibrations: list[str]
    standard: str | None
    diagnostics: dict[str, Diagnostic]
    membership_known: bool
    combined_obs: GroupObservation
    combined: fits.Header
    merged: fits.Header
    stellar: fits.Header
    issues: list[str]
    difference: float | None
    scientific: dict[str, Diagnostic] = field(default_factory=dict)

    @property
    def combined_snr(self):
        return order_median(
            self.diagnostics["combination"].metrics.get("median_signal_to_noise") or {}
        )

    @property
    def merged_snr(self):
        return number(self.diagnostics["merge"].metrics.get("median_signal_to_noise"))


@dataclass
class Night:
    control: ControlFile
    paths: QAPaths
    proc: Path
    cal: Path
    summary: dict
    groups: dict[str, Group] = field(default_factory=dict)
    calibrations: dict[str, dict[str, Diagnostic]] = field(default_factory=dict)
    stages: dict[str, list[Path]] = field(default_factory=dict)
    issues: list[str] = field(default_factory=list)
    currency: str = ""
    instruments: set[str] = field(default_factory=set)

    @property
    def qa(self):
        return self.paths.root

    @property
    def source(self):
        return self.control.source_path.resolve()


def _exposure(night, raw_dir, log, name, scale, group):
    stem = Path(name).stem
    diag = Diagnostic.read(night.paths, "extraction", stem, night.issues, group)
    if diag.metrics.get("input_file", name) != name:
        night.issues.append(f"Extraction QA identifies a different file for {name}")
        diag = Diagnostic(
            night.paths.root / f"unavailable_{stem}.png",
            night.paths.root / f"unavailable_{stem}.json",
            {},
        )
    extracted = _header(night.proc / f"{stem}.extracted.fits", night.issues)
    raw = log.get(name) or _header(raw_dir / name, night.issues)
    saved = diag.metrics.get("observation") or {}
    if raw.get("INSTRUME"):
        night.instruments.add(raw["INSTRUME"])
    date, utc = (
        raw.get("DATE_OBS") or saved.get("date", ""),
        raw.get("TIME_OBS") or saved.get("utc", ""),
    )
    mjd = number(extracted.get("MJD_OBS", raw.get("MJD_OBS")))
    if mjd is not None and (not date or not utc):
        iso = Time(mjd, format="mjd", scale="utc").isot.split("T")
        date, utc = date or iso[0], utc or iso[1]
    obs = Observation(
        date,
        utc,
        integration(raw.get("ITIME"), raw.get("CO_ADDS") or raw.get("IA_COADD"))
        or number(saved.get("seconds")),
        number(extracted.get("AIRMASS", raw.get("TCS_AM") or saved.get("airmass"))),
    )
    method = extracted.get("BGMETHOD") or diag.metrics.get("background_method")
    if not method and extracted.get("STAGE") == "EXTRACTED":
        method = "spextool (legacy)"
    bg = diag.metrics.get("background_by_order") or {}
    evidence = {v.get("evidence") for v in bg.values()}
    geometry = "Unavailable"
    if extracted.get("BGFALL") or "reference_fallback" in evidence:
        geometry = "Fallback"
    elif method == "on_slit" and (
        extracted.get("BGFALL") is False or evidence - {None, "invalid_trace_or_aperture"}
    ):
        geometry = "Measured"
    elif method and method.startswith("spextool"):
        geometry = "Fixed windows"
    shifts = []
    for order in bg.values():
        measured, nominal = order.get("median_edges_arcsec"), order.get("nominal_edges_arcsec")
        if measured and nominal and len(measured) == len(nominal) == 2:
            if all(number(x) is not None for x in (*measured, *nominal)):
                shifts.append((sum(measured) - sum(nominal)) / 2)
    failed = order_median(v.get("failed_fraction") for v in bg.values())
    if failed is None:
        fraction = order_median(diag.metrics.get("finite_flux_fraction"))
        failed = 1 - fraction if fraction is not None else None
    return Exposure(
        name,
        obs,
        diag,
        method or "Unavailable",
        geometry,
        order_median(shifts) if geometry == "Measured" else None,
        failed,
        number(scale),
        extracted.get("RA") or raw.get("TCS_RA"),
        extracted.get("DEC") or raw.get("TCS_DEC"),
    )


def check_spectral_products(night, group):
    """Report availability after the final figures have been selected or refreshed."""
    suffixes = {"merge": "merged", "combination": "combined", "telluric": "corrected"}
    for stage, diag in group.diagnostics.items():
        product = night.proc / f"{group.id}.{suffixes[stage]}.fits"
        if not product.is_file():
            group.issues.append(f"{stage.capitalize()} FITS unavailable.")
        elif any(
            p and p.is_file() and p.stat().st_mtime < product.stat().st_mtime
            for p in (diag.display_png, diag.json)
        ):
            group.issues.append(f"{stage.capitalize()} QA predates the FITS product.")
        if not diag.display_png:
            group.issues.append(f"{stage.capitalize()} QA figure unavailable.")


def _group(night, frames, raw_dir, log):
    first = frames[0]
    key, role = first.comb_id, first.frametype
    stages = ["combination"] + (["merge", "telluric"] if role == FrameType.SCIENCE else [])
    issues = []
    diagnostics = {stage: Diagnostic.read(night.paths, stage, key, issues) for stage in stages}
    combined = _header(night.proc / f"{key}.combined.fits", issues)
    merged = _header(night.proc / f"{key}.merged.fits", issues) if role == FrameType.SCIENCE else {}
    stellar = (
        _header(night.proc / f"{key}.telluric.fits", issues) if role == FrameType.STANDARD else {}
    )
    combo = diagnostics["combination"].metrics
    scales = dict(
        zip(combo.get("input_files") or [], combo.get("scale_factors") or [], strict=False)
    )
    inputs = []
    for name, scale in combined_inputs(combined):
        inputs.append(name)
        scales[name] = scale
    merged_inputs = [line[8:] for line in merged.get("HISTORY", []) if line.startswith("SCIENCE ")]
    if merged_inputs and inputs and set(merged_inputs) != set(inputs):
        issues.append("Merged and combined inputs differ. Totals describe the merged spectrum.")
    members = merged_inputs or inputs or combo.get("input_files") or []
    known = bool(members)
    planned = {r.filename for r in frames if basename(r.filename)}
    if len({(f.target, f.mode, f.frametype) for f in frames}) != 1:
        issues.append("Combination group contains conflicting target, mode or role assignments.")
    if any(f.dark not in {d.dark_id for d in night.control.darks} for f in frames):
        issues.append("Dark association unresolved.")
    if known and set(members) != planned:
        issues.append("Product membership differs from the control plan.")
    if inputs and combo.get("input_files") and inputs != combo["input_files"]:
        issues.append("Combination QA membership differs from the FITS product.")
    if key in (night.summary.get("reused_extraction_groups") or []):
        issues.append(
            "Run reused cached extractions. Their full calibration provenance is unverified."
        )
    if not known:
        issues.append("Combined membership unavailable. Gallery shows planned exposures.")
    exposures = [
        _exposure(night, raw_dir, log, n, scales.get(n), key)
        for n in (members or sorted(planned))
        if basename(n)
    ]
    exposures.sort(key=lambda e: (not e.obs.date, e.obs.date, e.obs.utc, e.name))
    meta = GroupObservation.from_members(
        first.target or "Unresolved target",
        first.mode or "—",
        (e.obs for e in exposures),
        known=known,
    )
    meta = replace(
        meta,
        count=meta.count if known else combined.get("NINPUTS"),
        seconds=meta.seconds if known else None,
        airmass=number(
            merged.get("AIRMASS", combined.get("AIRMASS", meta.airmass if known else None))
        ),
    )
    # Combined and merged products can come from different historical visits.
    combo_members = inputs or combo.get("input_files") or []
    if combo_members and set(combo_members) != set(members):
        by_name = {exp.name: exp for exp in exposures}
        combo_rows = [
            (by_name.get(n) or _exposure(night, raw_dir, log, n, scales.get(n), key)).obs
            for n in combo_members
            if basename(n)
        ]
        combined_obs = GroupObservation.from_members(meta.target, meta.mode, combo_rows)
    else:
        combined_obs = meta
    combined_obs = replace(
        combined_obs, airmass=number(combined.get("AIRMASS", combined_obs.airmass))
    )
    method = night.control.extraction.background_method
    if any(e.method != "Unavailable" and e.method.split()[0] != method for e in exposures):
        issues.append("Saved extraction background method differs from the control plan.")
    n_fallback = merged.get(
        "NBGFALL", combined.get("NBGFALL", sum(e.geometry == "Fallback" for e in exposures))
    )
    if n_fallback:
        denominator = f"/{meta.count}" if meta.count is not None else ""
        issues.append(f"Reference sky fallback in {n_fallback}{denominator} exposures.")
    absent_figures = sum(not x.diagnostic.png.is_file() for x in exposures)
    if absent_figures:
        issues.append(f"Extraction QA figures unavailable for {absent_figures} exposures.")
    tell = diagnostics["telluric"].metrics if role == FrameType.SCIENCE else {}
    standard = merged.get("STDGRP") or tell.get("standard_group") or first.telluric_group
    if role == FrameType.SCIENCE and {f.telluric_group for f in frames} != {standard}:
        issues.append("Telluric association differs across the plan and products.")
    delta = number(merged.get("AMDIFF", tell.get("airmass_difference")))
    if delta is not None and abs(delta) > 0.1:
        issues.append(f"Δairmass (standard − science) {delta:+.3f}.")
    if merged.get("STDBGF"):
        issues.append(f"{merged['STDBGF']} standard exposures used reference sky fallback.")
    calibs = sorted({r.calib for r in frames if r.calib and (not known or r.filename in members)})
    return Group(
        id=key,
        role=role,
        obs=meta,
        exposures=exposures,
        planned_only=sorted(planned - set(members)) if known else [],
        calibrations=calibs,
        standard=standard,
        diagnostics=diagnostics,
        membership_known=known,
        combined_obs=combined_obs,
        combined=combined,
        merged=merged,
        stellar=stellar,
        issues=issues,
        difference=delta,
    )


def collect(control):
    source = control.source_path
    if source is None:
        raise ValueError("A saved control file is required")
    base = source.resolve().parent
    night = Night(
        control,
        QAPaths.from_control(control),
        base / control.shuck.proc_dir,
        base / control.shuck.calib_dir,
        {},
    )
    summary_path = night.proc / "shuck_pipeline_summary.json"
    night.summary = _json(summary_path, night.issues)
    digest = night.summary.get("control_sha256")
    if digest and digest != plan_digest(control):
        night.currency = "Control plan changed since the recorded run. Products may be stale."
    elif not digest:
        night.currency = "Legacy or missing run fingerprint · Product currency unverified"
        if summary_path.exists() and source.stat().st_mtime > summary_path.stat().st_mtime:
            night.currency += " · Control file newer than summary"
    recorded_method = night.summary.get("background_method")
    if recorded_method and recorded_method != control.extraction.background_method:
        night.currency = (
            "Recorded background method differs from the control plan. Products may be stale."
        )
    log = {}
    obslog = source.with_suffix(".obslog.csv")
    if obslog.is_file():
        try:
            with obslog.open(encoding="utf-8", newline="") as stream:
                log = {r["filename"]: r for r in csv.DictReader(stream)}
        except (csv.Error, KeyError, OSError, ValueError) as exc:
            night.issues.append(f"Cannot read observation log: {exc}")
    groups = defaultdict(list)
    for row in control.data:
        if row.frametype in (FrameType.SCIENCE, FrameType.STANDARD) and row.beam == "A":
            if basename(row.comb_id) and basename(row.filename):
                groups[row.comb_id].append(row)
            else:
                night.issues.append(f"Unresolved group or filename for {row.filename}.")
    for key, rows in groups.items():
        group = _group(night, rows, base / control.shuck.raw_path, log)
        night.groups[key] = group
    science = [g for g in night.groups.values() if g.role == FrameType.SCIENCE]
    standards = [g for g in night.groups.values() if g.role == FrameType.STANDARD]
    for g in science:
        if g.standard not in {s.id for s in standards}:
            g.issues.append("Associated standard group unavailable.")
    for g in night.groups.values():
        if not g.calibrations or set(g.calibrations) - {c.calib_id for c in control.calibrations}:
            g.issues.append("Calibration association unresolved.")
    for cal in control.calibrations:
        if basename(cal.calib_id):
            night.calibrations[cal.calib_id] = {
                stage: Diagnostic.read(night.paths, stage, cal.calib_id, night.issues)
                for stage in ("flat", "wavecal", "rectification")
            }
    active = [r for rows in groups.values() for r in rows]
    all_calibrations = night.summary.get("through") == "calibrate"
    used_darks = {r.dark for r in active}
    used_calibrations = {r.calib for r in active}
    small_darks = [
        f"{g.dark_id} ({len(g.files)})"
        for g in control.darks
        if g.dark_id in used_darks and len(g.files) < SMALL_DARK_GROUP_SIZE
    ]
    if small_darks:
        night.issues.append("Small associated dark groups (frame count): " + ", ".join(small_darks))

    night.stages = {
        "Calibration": [
            night.cal / f"{p}_{c}.fits"
            for c in night.calibrations
            if all_calibrations or c in used_calibrations
            for p in ("normalized_flat", "wavecal", "distortion")
        ],
        "Dark": [
            night.cal / f"master_dark_{d.dark_id}.fits"
            for d in control.darks
            if basename(d.dark_id) and (all_calibrations or d.dark_id in used_darks)
        ],
        "Extraction": [
            night.proc / f"{Path(r.filename).stem}.extracted.fits"
            for rows in groups.values()
            for r in rows
        ],
        "Combination": [night.proc / f"{key}.combined.fits" for key in groups],
        "Telluric": [
            night.proc / f"{s}.telluric.fits"
            for s in sorted({g.standard for g in science if basename(g.standard)})
        ]
        + [night.proc / f"{g.id}.corrected.fits" for g in science],
        "Merge": [night.proc / f"{g.id}.merged.fits" for g in science],
    }
    keys = (
        "calibration_files",
        "dark_files",
        "extracted_files",
        "combined_files",
        "telluric_files",
        "merged_files",
    )
    for (stage, paths), key in zip(night.stages.items(), keys, strict=True):
        saved = [p for p in paths if p.is_file()]
        if isinstance(night.summary.get(key), list):
            recorded = {Path(v).name for v in night.summary[key] if isinstance(v, str)}
            other = [p for p in saved if p.name not in recorded]
            for g in night.groups.values():
                if any(
                    p.name
                    in (
                        f"{g.id}.merged.fits",
                        f"{g.id}.combined.fits",
                        f"{g.id}.corrected.fits",
                        f"{g.id}.telluric.fits",
                    )
                    for p in other
                ):
                    g.issues.append(f"{stage} product absent from the latest run manifest.")
            if other:
                night.issues.append(
                    f"{stage}: {len(other)} files on disk outside the latest run manifest."
                )
            if any(p.stat().st_mtime > summary_path.stat().st_mtime for p in saved):
                night.issues.append(f"{stage}: files newer than the latest completed run summary.")
    if night.currency:
        night.issues.append(night.currency)
    return night


def background_counts(exposures):
    return Counter(f"{e.method} · {e.geometry}" for e in exposures)
