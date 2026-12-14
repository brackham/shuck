"""Text views of the setup summary. All counts and decisions come from setup_summary."""

from __future__ import annotations

import re
import shlex

from shuck.qa_metadata import fmt
from shuck.setup_summary import VISIT_GAP_SECONDS

DASH = "—"


def _show(value):
    return str(value) if value is not None and value != "" else DASH


def _join(items):
    return ", ".join(dict.fromkeys(map(_show, items))) or DASH


def _count(n, noun, plural=None):
    return f"{n} {noun if n == 1 else plural or noun + 's'}"


def _overview(s):
    n = s["counts"]
    targets = _join(b["target"] for b in s["blocks"] if b["role"] == "science")
    stars = _join(b["target"] for b in s["blocks"] if b["role"] == "standard")
    return [
        f"{_count(n['blocks'], 'block')} · {_count(n['products'], 'science product')} ({targets})",
        f"{_count(n['standards'], 'standard group')} ({stars}) · "
        f"{_count(n['calibrations'], 'complete calibration set')} · "
        f"{_count(n['darks'], 'dark group')}",
        f"{_count(n['exposures'], 'file')} · {n['active']} active target/standard A · "
        f"{n['ignored']} ignored ({n['b_beam']} routine B, {n['excluded']} explicit, "
        f"{_count(n['unresolved_roles'], 'unresolved role')}, "
        f"{_count(n['invalid_beam'], 'invalid beam')})",
        f"{_count(n['decisions'], 'decision')} to review ({n['blocking']} blocking) · "
        + _count(n["informational"], "informational summary", "informational summaries"),
    ]


def _decision(c):
    return f"{c['scope']} ({_count(c['count'], 'file')}) — {c['message']}"


def render_terminal(s: dict) -> str:
    """Brief setup handoff, with safety-critical omissions first."""
    lines = [f"Setup {s['night']}", *_overview(s)]
    decisions = [c for c in s["concerns"] if c["status"] != "info"]
    for c in decisions[:5]:
        if c["category"] == "telluric" and len(c["candidates"]) > 1:
            detail = (
                f"{c['scope']} ({_count(c['count'], 'file')}) — choose telluric_group "
                f"from {_join(c['candidates'])}"
            )
        else:
            detail = _decision(c)
        lines.append(f"  {c['status'].upper()}  {detail}")
    if len(decisions) > 5:
        lines.append(f"  + {len(decisions) - 5} more in {s['files']['markdown']}")
    return "\n".join(lines)


def control_notes(s: dict) -> list[str]:
    """Retain a compact index of the decisions alongside the control tables."""
    files = s["files"]
    notes = [
        f"Check {files['markdown']} for the observing sequence and {files['json']} for evidence."
    ]
    for c in s["concerns"]:
        if c["category"] == "b_beam":
            continue
        notes.append(f"[{c['status']}] {c['id']} {_decision(c)}")
    if count := s["counts"]["b_beam"]:
        notes.append(f"[info] {_count(count, 'B-beam target/standard exposure')} ignored.")
    return [line.replace("\n", " ").replace("\r", " ") for line in notes]


def _table(lines, headings, rows):
    def line(cells):
        return (
            "| "
            + " | ".join(
                _show(x)
                .replace("\n", " ")
                .replace("\r", " ")
                .replace("|", r"\|")
                .replace("<", "&lt;")
                for x in cells
            )
            + " |"
        )

    rows = list(rows)
    if rows:
        lines.extend([line(headings), line(["---"] * len(headings)), *map(line, rows), ""])
    else:
        lines.extend(["None.", ""])


def _range(item, date):
    def stamp(value):
        if not value:
            return DASH
        return value[11:19] if date else value[:19].replace("T", " ")

    return f"{stamp(item['first_utc'])}–{stamp(item['last_utc'])}"


def _identifier(name):
    match = re.fullmatch(r".+\.(\d+\.[ab])\.(?:fit|fits|fts)", name, re.I)
    return match[1] if match else name


def _assignment(item, key):
    def label(row):
        value, source = row["value"], row["source"]
        if not value:
            return "unresolved"
        if source == "automatic":
            return value
        return value + (" (file)" if source.startswith("[files.") else " (group)")

    return _join(label(a) for a in item["assignments"].get(key, []))


def _sequence(s, date):
    blocks = {b["id"]: b for b in s["blocks"]}
    for event in s["sequence"]:
        if event["kind"] == "block":
            b = blocks[event["id"]]
            block = b["id"] + (" (gap)" if b["boundary"] == "gap" else "")
            yield (
                block,
                _range(b, date),
                fmt(b["elapsed_s"], 0),
                b["target"],
                b["role"],
                b["mode"],
                "–".join(_identifier(b["files"][i]) for i in (0, -1)),
                f"{b['observed']} ({b['a']}/{b['b']})",
                f"{b['active']}/{b['excluded']}",
                f"{fmt(b['recorded_s'])}/{fmt(b['planned_s'])}",
            )
        else:
            ids = _join(i or "incomplete" for i in event["ids"])
            yield (
                ids if event["kind"] == "calibration" else "Darks",
                _range(event, date),
                fmt(event["elapsed_s"], 0),
                DASH,
                event["kind"],
                s["exposures"][event["files"][0]]["mode"]
                if event["kind"] == "calibration"
                else DASH,
                "–".join(_identifier(event["files"][i]) for i in (0, -1)),
                len(event["files"]),
                DASH,
                DASH,
            )


def _details(b, references):
    configs = _join(
        f"{c['observed']}× {_show(c['itime_s'])}/{_show(c['ndr'])}/{_show(c['coadds'])}"
        for c in b["configurations"]
    )
    air = (
        DASH
        if b["mean_airmass"] is None
        else (f"{b['mean_airmass']:.3f} ({b['min_airmass']:.3f}–{b['max_airmass']:.3f})")
    )
    role = _join(b["role_sources"])
    if any("override" in source for source in b["role_sources"]):
        role = f"{_join(b['datatypes'])} → {role}"
    return (
        b["id"],
        role,
        _join(b["object_sources"]),
        configs,
        air,
        f"{_show(b['ra'])} {_show(b['dec'])}",
        _assignment(b, "comb_id"),
        _assignment(b, "calib"),
        _assignment(b, "dark"),
        _assignment(b, "telluric_group"),
        _join(ref for ref in b["concerns"] if ref in references),
    )


def _file_key(s):
    """Losslessly shorten common iSHELL names. Keep unusual names literal."""
    for b in s["blocks"]:
        patterns = {}
        for name in b["files"]:
            match = re.fullmatch(r"(.+)\.(\d+\.[ab])\.(fit|fits|fts)", name, re.I)
            if match:
                patterns.setdefault(f"{match[1]}.{{id}}.{match[3]}", []).append(match[2])
            else:
                patterns[name] = []
        for pattern, labels in patterns.items():
            yield b["id"], f"`{pattern}`", _join(labels)


def render_markdown(s: dict) -> str:
    """Render a portable observer handoff, with exact TOML keys and no absolute paths."""
    n = s["counts"]
    decisions = [c for c in s["concerns"] if c["status"] != "info"]
    lines = [
        f"# {s['night']} · iSHELL setup",
        "",
        *("- " + line for line in _overview(s)),
        "",
        "## Decisions requiring review",
        "",
    ]
    if n["unresolved_roles"] or n["invalid_beam"]:
        lines.extend(
            [
                "**Check ignored files first. Unresolved roles and invalid beams can "
                "drop observations without stopping preflight.**",
                "",
            ]
        )
    if decisions:
        _table(
            lines,
            ["ID", "Effect", "Group, object or block", "Files", "Decision"],
            ((c["id"], c["status"], c["scope"], c["count"], c["message"]) for c in decisions),
        )
        lines.extend(
            [
                "Blocking conditions stop `shuckit`. Review items are advisory. Candidate "
                "standards are unranked. Check roles before setting associations.",
                "",
            ]
        )
    else:
        lines.extend(["No open setup decisions. Reduction still runs preflight.", ""])
    dates = {r["utc"][:10] for r in s["exposures"].values() if r["utc"]}
    date = next(iter(dates)) if len(dates) == 1 else ""
    _visits(lines, s, date)
    _groups(lines, s, decisions)
    _inputs(lines, s, date)
    _diagnostics(lines, s, decisions)
    _next_steps(lines, s)
    return "\n".join(lines)


def _visits(lines, s, date):
    references = {c["id"] for c in s["concerns"] if c["category"] != "b_beam"}
    lines.extend(["## Observing sequence", ""])
    if s["order"] == "UTC":
        lines.extend(
            [
                "Visits use available UTC timestamps. Setup used filename order for "
                "associations because MJD_OBS was incomplete.",
                "",
            ]
        )
    if s["order"] == "filename":
        lines.extend(
            [
                "**Natural filename order.** Missing MJD_OBS makes chronology uncertain.",
                "",
            ]
        )
    lines.extend(
        [
            f"UTC {date} · first to last exposure start. Span excludes the last exposure. "
            "Seconds sum ITIME × coadds. Recorded includes all beams and cuts. "
            "Planned includes only active A frames. A dash marks unavailable or inapplicable data.",
            "",
        ]
    )
    _table(
        lines,
        [
            "Visit/set",
            "UTC",
            "Span s",
            "Target",
            "Role",
            "Mode",
            "First–last",
            "Files (A/B)",
            "Active/cut",
            "Recorded/planned s",
        ],
        _sequence(s, date),
    )
    lines.extend(
        [
            "### Block evidence and assignments",
            "",
            "Visits split on target, role, mode or slit changes, calibration or dark frames "
            f"and gaps over {VISIT_GAP_SECONDS / 60:g} min after integration. "
            "Visits can share a combination group. "
            "Unmarked assignments are automatic. File and group labels mark persistent overrides.",
            "",
        ]
    )
    _table(
        lines,
        [
            "Visit",
            "Role evidence",
            "Name source",
            "Count × s/NDR/coadds",
            "Airmass (range)",
            "First RA Dec",
            "Combination",
            "Cal",
            "Dark",
            "Telluric",
            "Notes",
        ],
        (_details(b, references) for b in s["blocks"]),
    )


def _groups(lines, s, decisions):
    lines.extend(
        [
            "## Proposed science products",
            "",
            "Products and standards use active A frames. Means use all listed members equally.",
            "",
        ]
    )
    _table(
        lines,
        [
            "Combination",
            "Target",
            "Mode",
            "Visits",
            "A",
            "Planned s",
            "Airmass",
            "Cal",
            "Dark",
            "Telluric",
            "Review",
        ],
        (
            (
                p["comb_id"],
                p["target"],
                p["mode"],
                _join(p["blocks"]),
                p["active"],
                fmt(p["planned_s"]),
                fmt(p["mean_airmass"], 3),
                _assignment(p, "calib"),
                _assignment(p, "dark"),
                _assignment(p, "telluric_group"),
                _join(c["id"] for c in decisions if c["id"] in p["concerns"]),
            )
            for p in s["products"]
        ),
    )
    lines.extend(
        [
            "## Telluric standards",
            "",
            "B and V (mag) and RV (km/s) come from object rules. A dash in these columns means "
            "a missing value. Verify adopted values, including zero velocities, before use.",
            "",
        ]
    )
    _table(
        lines,
        [
            "Combination",
            "Object",
            "Mode",
            "Visits",
            "A",
            "Planned s",
            "Airmass",
            "B",
            "V",
            "RV",
            "Science groups",
        ],
        (
            (
                p["comb_id"],
                p["target"],
                p["mode"],
                _join(p["blocks"]),
                p["active"],
                fmt(p["planned_s"]),
                fmt(p["mean_airmass"], 3),
                p["parameters"]["bmag"],
                p["parameters"]["vmag"],
                p["parameters"]["rv_kms"],
                _join(p["science_groups"]),
            )
            for p in s["standards"]
        ),
    )


def _inputs(lines, s, date):
    lines.extend(["## Calibration sets", ""])
    _table(
        lines,
        ["Set", "Mode", "UTC", "Flats", "Arc on", "Arc off", "Status", "Groups"],
        (
            (
                c["id"],
                c["mode"],
                _range(c, date),
                len(c["flat"]),
                _join(c["arc_on"]),
                _join(c["arc_off"]),
                "complete" if c["complete"] else "incomplete",
                _join(c["groups"]) if c["used"] else "unused",
            )
            for c in s["calibrations"]
        ),
    )
    lines.extend(["## Dark groups", ""])
    _table(
        lines,
        ["Dark", "ITIME s", "NDR", "Coadds", "Frames", "Groups"],
        (
            (
                d["id"],
                d["itime_s"],
                d["ndr"],
                d["coadds"],
                len(d["files"]),
                _join(d["groups"]) if d["used"] else "unused",
            )
            for d in s["darks"]
        ),
    )


def _diagnostics(lines, s, decisions):
    n = s["counts"]
    lines.extend(
        [
            "## Overrides and exclusions",
            "",
            f"{n['b_beam']} routine target/standard B exclusions. B calibrations retain "
            "their calibration roles. Explicit cuts are listed separately below.",
            "",
        ]
    )
    _table(
        lines,
        ["ID", "TOML rule", "Files", "Result"],
        (
            (c["id"], f"`{c['rule']}`", c["count"], c["message"].removesuffix(" " + c["rule"]))
            for c in s["concerns"]
            if c["rule"] and c["status"] == "info"
        ),
    )
    lines.extend(["## Diagnostics and file identifiers", ""])
    _table(
        lines,
        ["ID", "Scope", "Files", "Affected IDs", "Evidence"],
        (
            (
                c["id"],
                c["scope"],
                c["count"],
                _join(_identifier(f) for f in c["files"]),
                c["message"],
            )
            for c in s["concerns"]
            if not c["rule"] and c["status"] == "info" and c["category"] != "b_beam"
        ),
    )
    for c in decisions:
        if c["category"] in {"classification", "identity", "invalid_beam"}:
            lines.extend([f"**{c['id']}** " + _join(f"`{f}`" for f in c["files"]), ""])
    lines.extend(
        [
            "Substitute each listed ID for `{id}` to get an exact FITS basename. "
            "Suffixes are from filenames. Header BEAM controls selection.",
            "",
        ]
    )
    _table(lines, ["Visit", "Filename", "IDs in order"], _file_key(s))


def _next_steps(lines, s):
    files = s["files"]
    setup = ["shuck", "setup", "."]
    if files["overrides"] != s["night"] + ".overrides.toml":
        setup.extend(["--overrides", files["overrides"]])
    if files["control"] != s["night"] + ".shuck":
        setup.extend(["-o", files["control"], "--overwrite"])
    lines.extend(
        [
            "## Next steps",
            "",
            f'1. Edit `{files["overrides"]}`. Use `[files."basename"]` for `object`, `frametype`, '
            '`comb_id` or association exceptions. Use `[objects."name"]` for a common `frametype` '
            "(`science`, `standard`, `ignore`) and numeric standard parameters.",
            '2. Use `[associations."comb_id"]` for `calib`, `dark` or `telluric_group`. '
            "File rules win. Each science combination needs one standard group in the same mode.",
            f"3. From the night directory run `{shlex.join(setup)} --write-log`. "
            f"Check `{files['control']}` before reduction. Setup regenerates this plan, "
            f"`{files['markdown']}` and `{files['json']}` (full notes and affected files). "
            f"Only `--write-log` refreshes `{files['obslog']}` (all headers).",
            "",
        ]
    )
