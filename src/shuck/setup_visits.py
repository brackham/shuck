"""Chronology shared by setup proposals and the observer report."""

from __future__ import annotations

import re
from datetime import UTC, datetime

from astropy.time import Time

from shuck.io import RawFrameHeader
from shuck.qa_metadata import integration, number

# Visits inform matching but never change combination membership.
VISIT_GAP_SECONDS = 300
CAL_ROLES = ("flat", "arc_on", "arc_off")


def identity_key(value: str) -> str:
    return re.sub(r"[\s_-]", "", value.casefold())


def _utc(header: RawFrameHeader) -> str | None:
    if header.date_obs and header.time_obs:
        try:
            stamp = datetime.fromisoformat(f"{header.date_obs}T{header.time_obs}")
            if stamp.tzinfo:
                stamp = stamp.astimezone(UTC).replace(tzinfo=None)
            return stamp.isoformat()
        except ValueError:
            pass
    if (mjd := number(header.mjd_obs)) is not None:
        try:
            return Time(mjd, format="mjd", scale="utc").to_datetime().isoformat()
        except (ValueError, OverflowError):
            pass
    return None


def elapsed(first, last):
    if first and last:
        seconds = (datetime.fromisoformat(last) - datetime.fromisoformat(first)).total_seconds()
        if seconds >= 0:
            return seconds
    return None


def _boundary(previous, current):
    for key in ("shuck_object", "observing_role", "mode", "slit"):
        if current[key] != previous[key]:
            return key
    gap = elapsed(previous["utc"], current["utc"])
    if gap is not None and previous["seconds"] is not None:
        if gap - previous["seconds"] > VISIT_GAP_SECONDS:
            return "gap"
    return None


def observing_stream(rows, frames) -> tuple[str, dict]:
    """Annotate the full stream before associations, retaining nods and interruptions."""
    exposures = {}
    for row, frame in zip(rows, frames, strict=True):
        h = frame.header
        role = frame.excluded_role or frame.frametype_override
        exposures[row.filename] = dict(
            filename=row.filename,
            utc=_utc(h),
            mjd_obs=number(h.mjd_obs),
            mode=row.mode,
            beam=row.beam,
            instrument=h.instrument,
            slit=h.slit,
            itime_s=number(h.itime),
            ndr=h.ndr,
            coadds=h.coadds,
            seconds=integration(h.itime, h.coadds),
            airmass=number(h.tcs_am),
            ra=h.tcs_ra,
            dec=h.tcs_dec,
            object=h.object_name,
            tcs_object=h.tcs_object_name,
            shuck_object=frame.object_name or "",
            observing_role=role.value if role else frame.kind.value.replace("-", "_"),
            shuck_frametype=row.frametype.value,
            active=row.frametype in ("science", "standard"),
            comb_id=row.comb_id,
            block=None,
            boundary=None,
        )
    order = "MJD_OBS"
    if any(r["mjd_obs"] is None for r in exposures.values()):
        order = "filename"
        if all(r["utc"] for r in exposures.values()):
            order = "UTC"
            exposures = dict(sorted(exposures.items(), key=lambda pair: pair[1]["utc"]))
    previous = None
    count = 0
    for i, r in enumerate(exposures.values()):
        if r["shuck_frametype"] in (*CAL_ROLES, "dark"):
            previous = None
            continue
        reason = _boundary(previous, r) if previous else "start" if i == 0 else "interruption"
        if reason:
            count += 1
        r.update(block=f"B{count:02d}", boundary=reason)
        previous = r
    return order, exposures
