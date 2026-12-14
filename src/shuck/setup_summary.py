"""Observing activity and decisions in a setup draft. No reduction or additional FITS I/O."""

from __future__ import annotations

import json
import os
from collections import Counter, defaultdict
from datetime import UTC, datetime
from itertools import groupby
from math import fsum

from astropy.time import Time

from shuck.control import (
    ASSOCIATION_FIELDS,
    SMALL_DARK_GROUP_SIZE,
    SUPPORTED_MODES,
    Placeholder,
    SetupResult,
)
from shuck.io import RawFrameHeader
from shuck.qa_metadata import integration, number

# A display convention only. Do not use this threshold for reduction membership.
VISIT_GAP_SECONDS = 300
TARGET_ROLES = ("science", "standard")
CAL_ROLES = ("flat", "arc_on", "arc_off")
PARAMETERS = ("bmag", "vmag", "rv_kms")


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


def _elapsed(first, last):
    if first and last:
        seconds = (datetime.fromisoformat(last) - datetime.fromisoformat(first)).total_seconds()
        if seconds >= 0:
            return seconds
    return None


def _unique(values):
    return list(dict.fromkeys(values))


def _inventory(result):
    annotations = result.log_annotations()
    rules = defaultdict(dict)
    for note in result.notes:
        if note.category in {"override", "exclusion"}:
            for name in note.files:
                rules[name][note.field] = note.rule

    exposures = {}
    for row, frame, original in zip(
        result.control.data, result.classifications, result.header_classifications, strict=True
    ):
        h = frame.header
        name = h.path.name
        evidence = annotations[name]
        role = evidence["shuck_role"]
        exclusion = None
        if row.frametype == "ignore":
            if role == "ignore":
                exclusion = "exclusion"
            elif role == "ambiguous":
                exclusion = "classification"
            else:
                exclusion = "b_beam" if row.beam == "B" else "invalid_beam"
        active = row.frametype in TARGET_ROLES
        sources = {}
        if active:
            for key in ("comb_id", *ASSOCIATION_FIELDS):
                if key == "telluric_group" and role != "science":
                    continue
                sources[key] = rules[name].get(key) or (
                    "automatic" if getattr(row, key) else "unresolved"
                )
        exposures[name] = dict(
            **evidence,
            filename=name,
            utc=_utc(h),
            mode=row.mode,
            beam=row.beam,
            slit=h.slit,
            itime_s=number(h.itime),
            ndr=h.ndr,
            coadds=h.coadds,
            seconds=integration(h.itime, h.coadds),
            airmass=number(h.tcs_am),
            ra=h.tcs_ra,
            dec=h.tcs_dec,
            datatype=h.datatype,
            object=h.object_name,
            tcs_object=h.tcs_object_name,
            header_role=original.kind.value.replace("-", "_"),
            header_evidence=original.frametype_source,
            reasons=list(original.reasons),
            observing_role=frame.excluded_role.value if frame.excluded_role else role,
            active=active,
            exclusion=exclusion,
            comb_id=row.comb_id,
            calib=row.calib,
            dark=row.dark,
            telluric_group=row.telluric_group,
            sources=sources,
            rules=rules[name],
            block=None,
        )
    return exposures


def _boundary(previous, current):
    for key in ("shuck_object", "observing_role", "mode", "slit"):
        if current[key] != previous[key]:
            return key
    elapsed = _elapsed(previous["utc"], current["utc"])
    if elapsed is not None and previous["seconds"] is not None:
        if elapsed - previous["seconds"] > VISIT_GAP_SECONDS:
            return "gap"
    return None


def _span(rows):
    start, end = rows[0]["utc"], rows[-1]["utc"]
    return dict(
        first_utc=start,
        last_utc=end,
        elapsed_s=_elapsed(start, end),
        files=[r["filename"] for r in rows],
    )


def _integration_seconds(rows):
    if all(r["seconds"] is not None for r in rows):
        return fsum(r["seconds"] for r in rows)
    return None


def _airmass(rows):
    values = [r["airmass"] for r in rows]
    if None in values:
        return dict(mean_airmass=None, min_airmass=None, max_airmass=None)
    return dict(
        mean_airmass=fsum(values) / len(values), min_airmass=min(values), max_airmass=max(values)
    )


def _assignments(active):
    result = {}
    for key in ("comb_id", *ASSOCIATION_FIELDS):
        counts = Counter((r[key], r["sources"][key]) for r in active if key in r["sources"])
        if counts:
            result[key] = [dict(value=v, source=s, count=n) for (v, s), n in counts.items()]
    return result


def _block(block_id, reason, rows):
    first = rows[0]
    active = [r for r in rows if r["active"]]
    configs = defaultdict(list)
    for r in rows:
        r["block"] = block_id
        configs[r["itime_s"], r["ndr"], r["coadds"]].append(r)
    pointing = next((r for r in rows if r["ra"] and r["dec"]), first)
    return dict(
        id=block_id,
        boundary=reason,
        target=first["shuck_object"] or None,
        role=first["observing_role"],
        mode=first["mode"],
        slit=first["slit"],
        **_span(rows),
        observed=len(rows),
        a=sum(r["beam"] == "A" for r in rows),
        b=sum(r["beam"] == "B" for r in rows),
        active=len(active),
        excluded=sum(r["exclusion"] == "exclusion" for r in rows),
        recorded_s=_integration_seconds(rows),
        planned_s=_integration_seconds(active),
        **_airmass(rows),
        ra=pointing["ra"],
        dec=pointing["dec"],
        configurations=[
            dict(
                itime_s=t,
                ndr=n,
                coadds=c,
                observed=len(items),
                active=sum(r["active"] for r in items),
            )
            for (t, n, c), items in configs.items()
        ],
        datatypes=_unique(r["datatype"] for r in rows),
        role_sources=_unique(r["shuck_role_source"] for r in rows),
        object_sources=_unique(r["shuck_object_source"] for r in rows),
        assignments=_assignments(active),
    )


def _sequence(exposures, calibration_ids, dark_ids):
    """Walk the full stream once, retaining interruptions by non-target frames."""
    blocks, sequence = [], []

    def kind(r):
        name = r["filename"]
        if name in calibration_ids or r["shuck_frametype"] in CAL_ROLES:
            return "calibration", calibration_ids.get(name)
        if name in dark_ids or r["shuck_frametype"] == "dark":
            return "dark", None
        return "visit", None

    for (activity, identifier), members in groupby(exposures.values(), key=kind):
        rows = list(members)
        if activity != "visit":
            ids = (
                _unique(dark_ids.get(r["filename"]) for r in rows)
                if activity == "dark"
                else [identifier]
            )
            sequence.append(dict(kind=activity, ids=ids, **_span(rows)))
            continue
        start = 0
        reason = "start" if not sequence else "interruption"
        for i in range(1, len(rows) + 1):
            split = "end" if i == len(rows) else _boundary(rows[i - 1], rows[i])
            if split:
                block_id = f"B{len(blocks) + 1:02d}"
                blocks.append(_block(block_id, reason, rows[start:i]))
                sequence.append(dict(kind="block", id=block_id))
                start, reason = i, split
    return blocks, sequence


def _products(result, exposures):
    groups = defaultdict(list)
    for r in exposures.values():
        if r["active"] and r["comb_id"]:
            groups[r["comb_id"]].append(r)
    products, standards = [], []
    stars = {s.target: s for s in result.control.standards}
    for group, rows in groups.items():
        first = rows[0]
        target, mode = first["shuck_object"], first["mode"]
        item = dict(
            comb_id=group,
            target=target,
            mode=mode,
            blocks=_unique(r["block"] for r in rows),
            active=len(rows),
            planned_s=_integration_seconds(rows),
            **_airmass(rows),
            **_span(rows),
            assignments=_assignments(rows),
        )
        if first["shuck_role"] == "science":
            item["candidates"] = list(result.standard_candidates.get(mode, ()))
            products.append(item)
        else:
            star = stars[target]
            params = {
                k: None if isinstance(v := getattr(star, k), Placeholder) else v for k in PARAMETERS
            }
            item.update(
                standard_id=star.standard_id,
                parameters=params,
                missing=[k for k, v in params.items() if v is None],
                parameter_rule=(
                    f"[objects.{json.dumps(target)}]"
                    if any(v is not None for v in params.values())
                    else None
                ),
                science_groups=_users(exposures, "telluric_group", group),
            )
            standards.append(item)
    return products, standards


def _users(exposures, field, value):
    return _unique(r["comb_id"] for r in exposures.values() if r[field] == value and r["comb_id"])


def _calibrations(result, exposures):
    groups = []

    def add(identifier, mode, names):
        rows = [r for name, r in exposures.items() if name in names]
        roles = {
            key: [r["filename"] for r in rows if r["observing_role"] == key] for key in CAL_ROLES
        }
        users = _users(exposures, "calib", identifier) if identifier else []
        groups.append(
            dict(
                id=identifier,
                mode=mode,
                **_span(rows),
                **roles,
                complete=bool(identifier),
                groups=users,
                used=bool(users),
            )
        )

    for c in result.control.calibrations:
        add(c.calib_id, c.mode, set(c.flat_files + c.arc_on_files + c.arc_off_files))
    for note in result.notes:
        if note.category == "incomplete_calibration":
            add(None, exposures[note.files[0]]["mode"], set(note.files))
    positions = {name: i for i, name in enumerate(exposures)}
    return sorted(groups, key=lambda c: positions[c["files"][0]])


def _darks(result, exposures):
    groups = []
    for d in result.control.darks:
        users = _users(exposures, "dark", d.dark_id)
        groups.append(
            dict(
                id=d.dark_id,
                itime_s=number(d.itime),
                ndr=d.ndr,
                coadds=d.coadds,
                files=list(d.files),
                groups=users,
                used=bool(users),
                small=len(d.files) < SMALL_DARK_GROUP_SIZE,
            )
        )
    return groups


def _concerns(result, exposures, products, standards, darks, calibration_ids, dark_ids):
    """Group by the decision the observer can make, retaining original evidence indices."""
    grouped = {}

    def add(category, status, scope, message, files, *, index=None, rule=None, candidates=()):
        key = category, scope, message, status, rule
        item = grouped.setdefault(
            key,
            dict(
                category=category,
                status=status,
                scope=scope,
                message=message,
                rule=rule,
                candidates=list(candidates),
                files=[],
                note_indices=[],
            ),
        )
        item["files"].extend(files)
        if index is not None:
            item["note_indices"].append(index)

    _collect_notes(result, exposures, calibration_ids, dark_ids, add)
    _check_plan(exposures, products, standards, darks, calibration_ids, dark_ids, add)
    concerns = sorted(grouped.values(), key=_priority)
    for i, item in enumerate(concerns, 1):
        item["id"] = f"R{i:02}"
        item["files"] = _unique(item["files"])
        item["count"] = len(item["files"])
    return concerns


def _priority(item):
    if item["category"] in {"classification", "invalid_beam", "mixed_roles", "identity"}:
        return 0
    return {"blocking": 1, "review": 2, "info": 3}[item["status"]]


def _collect_notes(result, exposures, calibration_ids, dark_ids, add):
    active_blocks = {r["block"] for r in exposures.values() if r["active"]}
    for i, note in enumerate(result.notes):
        category = note.category
        rows = [exposures[n] for n in note.files]
        r = rows[0] if rows else {}
        scope = note.rule or ", ".join(
            _unique(
                row["block"]
                or calibration_ids.get(row["filename"])
                or dark_ids.get(row["filename"])
                or row["filename"]
                for row in rows
            )
        )
        message = note.summary or note.text
        status = "info"
        if category == "metadata":
            for evidence in _unique(
                f"{row['observing_role']} from {row['shuck_role_source']}"
                for row in rows
                if row["observing_role"] in CAL_ROLES
            ):
                message += f". {evidence}"
        if category in {"classification", "invalid_beam", "mixed_roles", "unused_override"}:
            status = "review"
        elif category in {"identity", "combination", "calibration", "dark", "telluric"}:
            status = "blocking"
            if category == "identity" and scope not in active_blocks:
                status = "review"
            if category in {"calibration", "dark", "telluric"}:
                scope = r["comb_id"] or scope
            if category == "dark":
                config = "/".join(
                    str(r[k]) if r[k] is not None else "—" for k in ("itime_s", "ndr", "coadds")
                )
                message = f"No dark matches ITIME/NDR/coadds {config}."
            if category == "telluric":
                message = "Set telluric_group. Setup " + message
            if category == "combination" and not r["shuck_object"]:
                # One file identity correction also restores its automatic group.
                category = "identity"
                message = f"{r['shuck_role']} lacks a target name, set a file object override"
        add(
            category,
            status,
            scope,
            message,
            note.files,
            index=i,
            rule=note.rule,
            candidates=note.candidates,
        )


def _check_plan(exposures, products, standards, darks, calibration_ids, dark_ids, add):
    """Surface conditions absent from the legacy notes, without running reduction."""
    for r in exposures.values():
        name = r["filename"]
        if r["active"] and r["mode"] not in SUPPORTED_MODES:
            add("mode", "blocking", r["block"], "Check unsupported or missing mode.", [name])
        group = calibration_ids.get(name) or dark_ids.get(name)
        if group and r["header_role"] != r["observing_role"]:
            add(
                "incompatible_input",
                "blocking",
                group,
                "Header classification conflicts with the assigned calibration or dark role.",
                [name],
            )
    for p in products:
        # A sole same-label standard is deliberately withheld by setup. In the
        # original notes this case is covered only by the mixed-role warning.
        if len(p["candidates"]) == 1:
            missing = [n for n in p["files"] if not exposures[n]["telluric_group"]]
            if missing:
                add(
                    "telluric",
                    "blocking",
                    p["comb_id"],
                    f"Check roles before pairing with same-label {p['candidates'][0]}. "
                    "An explicit telluric_group is required.",
                    missing,
                    candidates=p["candidates"],
                )
    unresolved_candidates = {
        candidate
        for p in products
        if any(a["value"] is None for a in p["assignments"]["telluric_group"])
        for candidate in p["candidates"]
    }
    for target in _unique(s["target"] for s in standards if s["missing"]):
        groups = [s for s in standards if s["target"] == target]
        used = any(s["science_groups"] for s in groups)
        candidate = any(s["comb_id"] in unresolved_candidates for s in groups)
        status = "blocking" if used else "review" if candidate else "info"
        condition = "Supply" if used else "If selected, supply"
        add(
            "stellar_parameters",
            status,
            target,
            f"{condition} {', '.join(groups[0]['missing'])} in the standard object rule.",
            [f for s in groups for f in s["files"]],
        )
    for d in darks:
        if d["small"]:
            add(
                "small_dark",
                "info",
                d["id"],
                f"Fewer than {SMALL_DARK_GROUP_SIZE} dark frames.",
                d["files"],
            )


def build_setup_summary(result: SetupResult) -> dict:
    """Build version 1 of the JSON-ready night summary from a single setup pass."""
    exposures = _inventory(result)
    order = "MJD_OBS"
    if any(f.header.mjd_obs is None for f in result.classifications):
        order = "filename"
        if all(r["utc"] for r in exposures.values()):
            order = "UTC"
            exposures = dict(sorted(exposures.items(), key=lambda pair: pair[1]["utc"]))
    calibrations = _calibrations(result, exposures)
    darks = _darks(result, exposures)
    calibration_ids = {f: c["id"] for c in calibrations for f in c["files"]}
    dark_ids = {f: d["id"] for d in darks for f in d["files"]}
    blocks, sequence = _sequence(exposures, calibration_ids, dark_ids)
    products, standards = _products(result, exposures)
    concerns = _concerns(result, exposures, products, standards, darks, calibration_ids, dark_ids)
    for item in (*blocks, *products, *standards, *calibrations, *darks):
        names = set(item["files"])
        item["concerns"] = [c["id"] for c in concerns if not names.isdisjoint(c["files"])]
    # A science product also depends on the adopted standard's open decisions.
    pending = {c["id"] for c in concerns if c["status"] != "info"}
    for product in products:
        for star in standards:
            if product["comb_id"] in star["science_groups"]:
                product["concerns"] = _unique(
                    product["concerns"] + [key for key in star["concerns"] if key in pending]
                )
    ignored = Counter(r["exclusion"] for r in exposures.values() if r["exclusion"])
    info = sum(c["status"] == "info" for c in concerns)
    counts = dict(
        exposures=len(exposures),
        blocks=len(blocks),
        products=len(products),
        standards=len(standards),
        active=sum(r["active"] for r in exposures.values()),
        ignored=ignored.total(),
        excluded=ignored["exclusion"],
        b_beam=ignored["b_beam"],
        unresolved_roles=ignored["classification"],
        invalid_beam=ignored["invalid_beam"],
        calibrations=len(result.control.calibrations),
        darks=len(darks),
        concerns=len(concerns),
        decisions=len(concerns) - info,
        informational=info,
        blocking=sum(c["status"] == "blocking" for c in concerns),
    )
    directory = result.night_directory
    night = directory.name
    files = dict(
        control=os.path.relpath(result.output_path, directory),
        overrides=os.path.relpath(result.overrides_path, directory),
        obslog=f"{night}.obslog.csv",
        markdown=f"{night}.setup.md",
        json=f"{night}.setup.json",
    )
    return dict(
        schema_version=1,
        night=night,
        files=files,
        counts=counts,
        order=order,
        sequence=sequence,
        blocks=blocks,
        products=products,
        standards=standards,
        calibrations=calibrations,
        darks=darks,
        concerns=concerns,
        exposures=exposures,
        review_notes=list(result.review_notes),
    )
