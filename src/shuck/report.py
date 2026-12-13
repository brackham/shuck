"""Portable static HTML views of a Shuck observing night."""

from __future__ import annotations

import os
import tomllib
from collections import Counter
from html import escape
from pathlib import Path
from urllib.parse import quote

from shuck.control import FrameType
from shuck.qa_metadata import fmt, order_median
from shuck.qa_paths import CATEGORIES, write_report_file
from shuck.report_data import background_counts, collect, model_assets
from shuck.report_plots import select_spectral_plots
from shuck.report_science import select_scientific_diagnostics
from shuck.report_viewers import select_viewers


def e(value):
    return escape(str(value)) if value is not None and value != "" else "—"


def url(page, dest):
    return quote(os.path.relpath(dest, page.parent), safe="/")


def link(page, dest, text):
    return f'<a href="{url(page, dest)}">{e(text)}</a>'


def table(headers, rows):
    head = "".join(f'<th scope="col">{e(h)}</th>' for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{v}</td>" for v in row) + "</tr>" for row in rows)
    if not body:
        return '<p class="muted">None recorded.</p>'
    return (
        f'<div class="wrap"><table class="sortable"><thead><tr>{head}</tr></thead>'
        f"<tbody>{body}</tbody></table></div>"
    )


def meta(items):
    return (
        '<dl class="meta">'
        + "".join(f"<div><dt>{e(k)}</dt><dd>{e(v)}</dd></div>" for k, v in items)
        + "</dl>"
    )


def notes(messages):
    return (
        ('<ul class="warn">' + "".join(f"<li>{e(m)}</li>" for m in messages) + "</ul>")
        if messages
        else ""
    )


def details(title, content):
    return f"<details><summary>{e(title)}</summary>{content}</details>"


def section(title, body, anchor):
    return f'<section id="{anchor}"><h2>{e(title)}</h2>{body}</section>'


def page(night, path, title, subtitle, sections, parent=None):
    index = night.paths.report()
    nav = link(path, index, "Night overview") if path != index else "Night overview"
    if path != index:
        category = path.relative_to(night.paths.root).parts[0]
        category_index = night.paths.report(category)
        if path != category_index:
            nav += " / " + link(path, category_index, CATEGORIES[category])
    else:
        nav += " " + " ".join(
            link(path, night.paths.report(c), title) for c, title in CATEGORIES.items()
        )
    if parent:
        nav += " / " + link(path, parent[0], parent[1])
    jumps = " ".join(f'<a href="#{anchor}">{e(name)}</a>' for name, _, anchor in sections)
    body = "".join(section(*s) for s in sections)
    css, js = [url(path, night.paths.asset(n)) for n in ("report.css", "sort.js")]
    viewer = _viewer_script(night, path) if "data-spectrum=" in body else ""
    status = ""
    if night.currency:
        status = f'<p class="status">{e(night.currency)}</p>'
    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{e(title)} | Shuck QA</title><link rel="stylesheet" href="{css}">
<script defer src="{js}"></script>{viewer}</head>
<body><header><nav aria-label="Breadcrumb"><strong>Shuck QA</strong>{nav}</nav></header>
<main><h1>{e(title)}</h1><p class="subtitle">{e(subtitle)}</p>
<nav class="jump" aria-label="On this page">{jumps}</nav>{status}{body}</main></body></html>
"""
    write_report_file(path, html.encode())


def group_path(night, group):
    return night.paths.report(group.role.value, group.id)


def gallery_path(night, group):
    return night.paths.report("extractions", group.id)


def cal_path(night, key):
    return night.paths.report("calibrations", key)


def group_link(night, page, key):
    group = night.groups.get(key)
    return link(page, group_path(night, group), key) if group else e(key)


def _viewer_script(night, path):
    src = url(path, night.paths.asset("viewer.js"))
    bundle = url(path, night.paths.asset("plotly.min.js"))
    return f'<script defer src="{src}" data-plotly="{bundle}"></script>'


def figure(page, diagnostic, title):
    d = diagnostic
    caption = []
    if d.display_png.is_file():
        href = url(page, d.display_png)
        picture = f'<a href="{href}"><img loading="lazy" src="{href}" alt="{e(title)}"></a>'
        caption.append(
            link(page, d.display_png, "Refreshed PNG" if d.refreshed_png else "Full-resolution PNG")
        )
        if d.refreshed_png and d.png.is_file():
            caption.append(link(page, d.png, "Original PNG"))
    else:
        picture = "<p>Figure unavailable.</p>"
    attrs = ""
    if d.full_png:
        caption.append(link(page, d.full_png, "Full-range PNG"))
    if v := d.viewer:
        if page != v.page:
            caption.insert(0, link(page, v.page, "Open larger interactive view"))
        attrs = f' data-spectrum="{url(page, v.payload)}" data-signature="{v.signature}"'
        if v.merged:
            attrs += (
                f' data-merged="{url(page, v.merged.payload)}"'
                f' data-merged-signature="{v.merged.signature}"'
            )
    if d.json.is_file():
        caption.append(link(page, d.json, "QA measurements (JSON)"))
    links = " · ".join(caption) or e(title)
    return f"<figure{attrs}>{picture}<figcaption>{links}</figcaption></figure>"


def _counts(counts):
    return (
        " · ".join(f"{name} ({count})" for name, count in sorted(counts.items())) or "Unavailable"
    )


def _gallery(night, group):
    path = gallery_path(night, group)
    rows, panels = [], []
    for i, exp in enumerate(group.exposures, 1):
        label = Path(exp.name).stem
        obs, d = exp.obs, exp.diagnostic
        identifier = f'<a href="#exp-{i}">{e(label)}</a>'
        if d.png.is_file():
            identifier += "<small>" + link(path, d.png, "Full PNG") + "</small>"
        rows.append(
            (
                identifier,
                e(
                    obs.utc
                    if obs.date == group.obs.date
                    else " ".join(filter(None, (obs.date, obs.utc)))
                ),
                fmt(obs.seconds),
                fmt(obs.airmass, 3),
                fmt(exp.metric("median_signal_to_noise")),
                fmt(exp.scale, 3),
                fmt(exp.metric("aperture_fwhm_arcsec"), 3),
                fmt(exp.metric("aperture_position_arcsec"), 3),
                fmt(exp.metric("trace_rms_arcsec"), 4),
                e(exp.geometry),
                fmt(exp.displacement, 3),
                fmt(None if exp.failed is None else exp.failed * 100, 2),
            )
        )
        navigation = ['<a href="#exposures">Exposure table</a>']
        if i > 1:
            navigation.insert(0, f'<a href="#exp-{i - 1}">Previous exposure</a>')
        if i < len(group.exposures):
            navigation.append(f'<a href="#exp-{i + 1}">Next exposure</a>')
        panels.append(
            f'<article class="gallery" id="exp-{i}"><h3>{e(exp.name)}</h3>'
            + figure(path, d, f"{group.obs.target} · {exp.name} extraction diagnostics")
            + "<nav>"
            + " · ".join(navigation)
            + "</nav></article>"
        )
    intro = group.obs.subtitle(None)
    if not group.membership_known:
        intro += " · Planned exposures (combined membership unavailable)"
    body = table(
        [
            "Raw exposure",
            "UTC",
            "Time (s)",
            "Airmass",
            "S/N",
            "Scale",
            "FWHM (″)",
            "Aperture (″)",
            "Trace RMS (″)",
            "Geometry",
            "Slit shift (″)",
            "Failed (%)",
        ],
        rows,
    )
    body += (
        '<p class="muted">Order metrics are medians. Slit shift measures the slit center '
        "relative to the nominal edges. Failed (%) gives the median per-order fraction "
        "of nonfinite extracted flux columns.</p>"
    )
    page(
        night,
        path,
        f"{group.obs.target} · {group.obs.mode} extractions",
        f"{group.id} · {intro}",
        [("Exposures", body, "exposures"), ("Extraction figures", "".join(panels), "figures")],
        (group_path(night, group), group.id),
    )


def _observer_notes(path, target):
    """Preserve observer wording around the matching TOML object table."""
    lines = path.read_text(encoding="utf-8").splitlines()
    general = []
    for line in lines:
        if line.startswith("["):
            break
        if line.startswith("#"):
            general.append(line[1:].strip())
    for i, line in enumerate(lines):
        if not line.strip().startswith("[objects."):
            continue
        try:
            matches = target in tomllib.loads(line).get("objects", {})
        except tomllib.TOMLDecodeError:
            continue
        if matches:
            start = i
            while start > 0 and lines[start - 1].startswith("#"):
                start -= 1
            end = i + 1
            while end < len(lines) and lines[end].strip() and not lines[end].startswith("["):
                end += 1
            return general, [s[1:].strip() for s in lines[start:end] if s.startswith("#")]
    return general, []


def _flags(group):
    for kind, diag in group.scientific.items():
        for item in diag.metrics.get("flags", []):
            yield kind, item


def _concerns(night, group, path):
    rows = []
    members = {x.name: i for i, x in enumerate(group.exposures, 1)}
    for kind, item in _flags(group):
        anchor = {"exposures": "extractions", "assessment": "telluric"}.get(kind, kind)
        if kind == "exposures" and item["subject"] == group.id:
            anchor = "combination"
        subject = item["subject"]
        target = e(subject)
        if subject in members:
            href = url(path, gallery_path(night, group))
            target = f'<a href="{href}#exp-{members[subject]}">{e(subject)}</a>'
        rows.append(
            (
                e(item["level"]),
                target,
                f'<a href="#{anchor}">{e(item["metric"])}</a>',
                fmt(item["value"], 3) + " " + e(item["unit"]),
                e(item["rule"]),
                e(item["interpretation"]),
            )
        )
    return (
        table(
            ["Status", "Affected product", "Measurement", "Value", "Review rule", "Interpretation"],
            rows,
        )
        if rows
        else ""
    )


def _review_notes(group):
    return [
        m
        for m in group.issues
        if not ("assessment" in group.scientific and m.startswith("Δairmass"))
    ]


def _group_page(night, group):
    path = group_path(night, group)
    g, obs = group, group.obs
    science = g.role == FrameType.SCIENCE
    info = meta(
        [
            ("Combination group", g.id),
            ("Date (UTC)", obs.date),
            ("Included exposures", obs.count),
            ("Integration (s)", fmt(obs.seconds)),
            ("Mean airmass", fmt(obs.airmass, 3)),
            (
                "Merged S/N" if science else "Combined S/N",
                fmt(g.merged_snr if science else g.combined_snr),
            ),
        ]
    )
    info += link(path, gallery_path(night, g), "Individual extraction gallery")
    sections = [("Observation", info, "observation")]
    warnings = _review_notes(g)
    concerns = _concerns(night, g, path)
    if concerns:
        sections.append(("Scientific concerns", concerns, "concerns"))
    if g.planned_only:
        warnings.append(f"{len(g.planned_only)} planned exposures are absent from the product.")
    if warnings:
        sections.append(("Review notes", notes(warnings), "review"))
    if science:
        sections.append(
            (
                "Final merged spectrum",
                figure(path, g.diagnostics["merge"], "Final merged spectrum"),
                "merged",
            )
        )
        for kind, title in (
            ("absolute", "Absolute-flux order comparison"),
            ("continuum", "Order-scale continuum modulation"),
        ):
            if kind not in g.scientific:
                continue
            diag = g.scientific[kind]
            m = diag.metrics
            if kind == "absolute":
                items = [
                    ("Median absolute overlap difference (%)", fmt(m["disagreement_pct"], 2)),
                    ("Measured adjacent pairs", f"{m['measured_pairs']} / {len(m['pairs'])}"),
                ]
            else:
                items = [
                    ("Signed center-to-edge contrast (%)", fmt(m["contrast_pct"], 2)),
                    ("Peak-to-trough span (%)", fmt(m["span_pct"], 2)),
                    ("Orders with measurable contrast", m["measured_orders"]),
                    ("Fraction with stack sign", fmt(m["same_sign_fraction"], 2)),
                ]
            note = (
                "Informational measurement. A dash indicates insufficient coverage."
                if kind == "absolute"
                else "Experimental measurement. The band shows dispersion across orders."
            )
            sections.append(
                (
                    title,
                    meta(items) + f'<p class="muted">{note}</p>' + figure(path, diag, title),
                    kind,
                )
            )
        tell = g.diagnostics["telluric"]
        standard = night.groups.get(g.standard)
        body = "<p>Standard " + group_link(night, path, g.standard) + "</p>"
        diag = g.scientific.get("assessment")
        m = diag.metrics if diag else {}
        star = standard.stellar if standard else {}
        body += meta(
            [
                ("Science combined S/N", fmt(m.get("science_snr", g.combined_snr))),
                (
                    "Standard combined S/N",
                    fmt(m.get("standard_snr", standard.combined_snr if standard else None)),
                ),
                ("Corrected S/N", fmt(m.get("corrected_snr"))),
                ("Δairmass (standard − science)", fmt(m.get("delta_airmass", g.difference), 3)),
                ("Mean start separation (min)", fmt(m.get("separation_min"))),
                ("Pointing separation (deg)", fmt(m.get("separation_deg"), 2)),
                ("Standard spectral type (FITS)", star.get("SPTYPE") or star.get("SPECTYPE")),
                (
                    "Applied Vega shift (km/s)",
                    fmt(star.get("VEGASHFT", tell.metrics.get("applied_velocity_shift_kms")), 3),
                ),
            ]
        )
        if standard:
            href = url(path, group_path(night, standard))
            body += f'<p><a href="{href}#star">Stellar parameters and observer notes</a></p>'
        if diag:
            body += link(path, diag.json, "Telluric quality measurements (JSON)")
        sections.append(
            (
                "Telluric correction",
                body + figure(path, tell, "Telluric correction and stellar model"),
                "telluric",
            )
        )
    else:
        entry = next((s for s in night.control.standards if s.target == obs.target), None)
        labels = [
            ("B (mag)", "BMAG", "standard_b_magnitude", "bmag"),
            ("V (mag)", "VMAG", "standard_v_magnitude", "vmag"),
            ("Adopted RV (km/s)", "CATRV", "standard_catalog_rv_kms", "rv_kms"),
        ]
        corrections = [
            v.diagnostics["telluric"].metrics
            for v in night.groups.values()
            if v.role == FrameType.SCIENCE and v.standard == g.id
        ]
        adopted = []
        for label, key, metric, attr in labels:
            recorded = {v[metric] for v in corrections if v.get(metric) is not None}
            if key in g.stellar:
                value, source = g.stellar[key], "Correction FITS"
            elif len(recorded) == 1:
                value, source = recorded.pop(), "Correction QA"
            elif recorded:
                value, source = None, "Inconsistent correction QA records"
            else:
                value, source = getattr(entry, attr, None), "Control plan"
            adopted.append((label, e(value), source))
        body = table(["Stellar parameter", "Value", "Source"], adopted)
        body += meta(
            [
                ("Model", "Vega (A0V/IP)"),
                ("Vega resource (FITS history)", model_assets(g.stellar).get("VEGA_MODEL")),
                ("IP resource (FITS history)", model_assets(g.stellar).get("IP_COEFFICIENTS")),
                ("Slit width (″, correction FITS)", g.stellar.get("SLTW_ARC")),
                (
                    "IP coefficients (correction FITS)",
                    ", ".join(fmt(g.stellar.get(f"IPCOEF{i}"), 4) for i in range(3)),
                ),
                ("Applied Vega shift (km/s, correction FITS)", fmt(g.stellar.get("VEGASHFT"), 3)),
                ("Spectral type (FITS)", g.stellar.get("SPTYPE") or g.stellar.get("SPECTYPE")),
            ]
        )
        overrides = night.source.with_suffix(".overrides.toml")
        if overrides.is_file():
            # Human-authored comments can identify assumed RVs, aliases and spectral types.
            general, comments = _observer_notes(overrides, obs.target)
            if comments:
                body += "<h3>Observer’s parameter notes</h3>" + notes(comments)
            if general:
                body += details(
                    "Night metadata sources and observer notes",
                    "<pre>" + e("\n".join(general)) + "</pre>",
                )
            body += link(path, overrides, "Night override file")
        sections.append(("Stellar parameters", body, "star"))
    sections.append(
        (
            "Spectral combination",
            figure(path, g.diagnostics["combination"], "Combined spectrum and signal-to-noise"),
            "combination",
        )
    )
    body = "<p>" + link(path, gallery_path(night, g), "Open individual extraction gallery") + "</p>"
    exposures_diag = g.scientific.get("exposures")
    if exposures_diag:
        measured = exposures_diag.metrics["exposures"]
        median_snr = order_median(row["snr"] for row in measured)
        median_fwhm = order_median(row["fwhm"] for row in measured)
    else:
        median_snr = order_median(x.metric("median_signal_to_noise") for x in g.exposures)
        median_fwhm = order_median(x.metric("aperture_fwhm_arcsec") for x in g.exposures)
    body += meta(
        [
            ("Background / geometry", _counts(background_counts(g.exposures))),
            (
                "Median exposure S/N",
                fmt(median_snr),
            ),
            (
                "Median FWHM (″)",
                fmt(median_fwhm, 3),
            ),
        ]
    )
    if g.planned_only:
        body += details(
            "Planned exposures absent from the product",
            "<pre>" + e("\n".join(g.planned_only)) + "</pre>",
        )
    if "exposures" in g.scientific:
        body += figure(path, g.scientific["exposures"], "Exposure quality versus UTC")
        body += (
            '<p class="muted">FWHM, aperture and trace RMS can repeat when exposures '
            "share a fitted group profile and trace. Blank measurements are unavailable.</p>"
        )
    else:
        body += (
            '<p class="muted">Generate scientific diagnostics with '
            "<code>shuck qa FILE.shuck --refresh-plots</code>.</p>"
        )
    sections.append(("Extraction quality", body, "extractions"))
    body = (
        "<p>Calibration sets: "
        + (
            ", ".join(
                link(path, cal_path(night, c), c) if c in night.calibrations else e(c)
                for c in g.calibrations
            )
            or "Unavailable"
        )
        + "</p>"
    )
    if science:
        body += "<p>Telluric standard: " + group_link(night, path, g.standard) + "</p>"
    else:
        for sci in night.groups.values():
            if sci.standard == g.id and sci.role == FrameType.SCIENCE:
                body += "<p>" + group_link(night, path, sci.id)
                if sci.diagnostics["telluric"].display_png.is_file():
                    body += " · " + link(
                        path,
                        sci.diagnostics["telluric"].display_png,
                        "Observed standard and modified Vega",
                    )
                assessment = sci.scientific.get("assessment")
                if assessment:
                    m = assessment.metrics
                    href = url(path, group_path(night, sci))
                    body += f' · <a href="{href}#telluric">Telluric assessment</a>'
                    body += (
                        f" · Standard S/N {fmt(m.get('standard_snr'))}"
                        f" · Δairmass {fmt(m.get('delta_airmass'), 3)}"
                        f" · Separation {fmt(m.get('separation_min'))} min"
                    )
                body += "</p>"
    sections.append(("Associated products", body, "associations"))
    page(
        night,
        path,
        f"{obs.target} · {obs.mode}",
        f"{g.role.value.capitalize()} overview · {g.id}",
        sections,
    )
    _gallery(night, g)


def _calibration(night, cal):
    key = cal.calib_id
    path = cal_path(night, key)
    diags = night.calibrations[key]
    inputs = [
        ("Flats", cal.flat_files),
        ("ThAr on", cal.arc_on_files),
        ("ThAr off", cal.arc_off_files),
    ]
    body = meta([(label, len(files)) for label, files in inputs])
    body += details(
        "Control-plan input filenames",
        "".join(
            f"<h3>{label}</h3><pre>{e(chr(10).join(map(str, files)))}</pre>"
            for label, files in inputs
        ),
    )
    for stage, files in (
        ("flat", cal.flat_files),
        ("wavecal", (*cal.arc_on_files, *cal.arc_off_files)),
    ):
        recorded = diags[stage].metrics.get("input_files")
        if recorded and set(recorded) != set(files):
            body += notes([f"{stage.capitalize()} QA inputs differ from the control plan."])
            body += details("Recorded input files", "<pre>" + e("\n".join(recorded)) + "</pre>")
    groups = [group_link(night, path, g.id) for g in night.groups.values() if key in g.calibrations]
    body += "<p>Used by " + (", ".join(groups) or "no recorded groups") + "</p>"
    sections = [("Calibration set", body, "inputs")]
    flat, wave, rect = (diags[k].metrics for k in ("flat", "wavecal", "rectification"))
    for title, stage, items in [
        (
            "Normalized flat",
            "flat",
            [
                ("Vertical offset (px)", flat.get("vertical_offset_pixels")),
                ("Flagged fraction", fmt(flat.get("flagged_fraction"), 4)),
            ],
        ),
        (
            "Wavelength calibration",
            "wavecal",
            [
                ("Fitted lines", wave.get("used_count")),
                ("Found", wave.get("found_count")),
                ("RMS (Å)", fmt(wave.get("rms_angstrom"), 4)),
                ("Offset (px)", fmt(wave.get("cross_correlation_offset_pixels"), 3)),
            ],
        ),
        (
            "Rectification",
            "rectification",
            [
                ("Traces", rect.get("trace_count")),
                ("Used", rect.get("slope_fit_used_count")),
                (
                    "Median trace RMS (px)",
                    fmt((rect.get("trace_rms_pixel_percentiles") or {}).get("50"), 3),
                ),
            ],
        ),
    ]:
        sections.append((title, meta(items) + figure(path, diags[stage], title), stage))
    page(night, path, f"{key} · {cal.mode}", "Shared calibration diagnostics", sections)


def _observing_times(night, path):
    """List recorded group members by UTC without inferring observing blocks."""
    rows = []
    for group in night.groups.values():
        if not group.membership_known:
            continue
        timestamps = sorted(
            f"{x.obs.date} {x.obs.utc}" for x in group.exposures if x.obs.date and x.obs.utc
        )
        if timestamps:
            rows.append((timestamps[0], timestamps[-1], group.id, len(timestamps)))
    if not rows:
        return ""
    return details(
        "First and last exposure start by group (UTC)",
        table(
            ["Group", "First start", "Last start", "Timed members"],
            [
                (group_link(night, path, key), e(first), e(last), count)
                for first, last, key, count in sorted(rows)
            ],
        ),
    )


def _overview(night):
    path = night.paths.report()
    science = [g for g in night.groups.values() if g.role == FrameType.SCIENCE]
    standards = [g for g in night.groups.values() if g.role == FrameType.STANDARD]
    dates = sorted({g.obs.date for g in night.groups.values() if g.obs.date})
    dates = ", ".join(dates) or night.source.stem
    modes = ", ".join(sorted({g.obs.mode for g in night.groups.values()}))
    instrument = ", ".join(sorted(night.instruments)) or "Instrument unavailable"
    rows = []
    for g in science:
        obs = g.obs
        rows.append(
            (
                link(path, group_path(night, g), obs.target),
                e(obs.mode),
                e(g.id),
                e(obs.count),
                fmt(obs.seconds),
                fmt(obs.airmass, 3),
                fmt(g.merged_snr),
                group_link(night, path, g.standard),
                "<br>".join(e(m) for m in _review_notes(g)) or "—",
            )
        )
    science_table = table(
        [
            "Target",
            "Mode",
            "Group",
            "Included",
            "Time (s)",
            "Airmass",
            "Merged S/N",
            "Standard",
            "Review notes",
        ],
        rows,
    )
    sections = [("Science products", science_table + _observing_times(night, path), "science")]
    concerns = []
    for g in night.groups.values():
        # The affected science entries already identify noise from their adopted standard.
        used_standard = any(s.standard == g.id and "assessment" in s.scientific for s in science)
        counts = Counter(
            f["metric"]
            for _, f in _flags(g)
            if not (used_standard and f["metric"] == "Low standard S/N")
        )
        if counts:
            href = url(path, group_path(night, g))
            concerns.append(
                (
                    f'<a href="{href}#concerns">{e(g.id)}</a>',
                    " · ".join(e(k) + (f" ({n})" if n > 1 else "") for k, n in counts.items()),
                )
            )
    if concerns:
        sections.insert(
            0,
            (
                "Scientific concerns",
                table(["Group", "Measurements for review"], concerns),
                "concerns",
            ),
        )
    standard_table = table(
        [
            "Standard group",
            "Mode",
            "Included",
            "Time (s)",
            "Airmass",
            "Combined S/N",
            "Science groups",
            "Review notes",
        ],
        [
            (
                group_link(night, path, g.id),
                e(g.obs.mode),
                e(g.obs.count),
                fmt(g.obs.seconds),
                fmt(g.obs.airmass, 3),
                fmt(g.combined_snr),
                ", ".join(group_link(night, path, s.id) for s in science if s.standard == g.id)
                or "—",
                "<br>".join(e(m) for m in _review_notes(g)) or "—",
            )
            for g in standards
        ],
    )
    sections.append(("Telluric standards", standard_table, "standards"))
    body = table(
        ["Set", "Mode", "Flats", "ThAr on / off", "Fit RMS (Å)", "Groups"],
        [
            (
                link(path, cal_path(night, c.calib_id), c.calib_id),
                e(c.mode),
                len(c.flat_files),
                f"{len(c.arc_on_files)} / {len(c.arc_off_files)}",
                fmt(night.calibrations[c.calib_id]["wavecal"].metrics.get("rms_angstrom"), 4),
                ", ".join(
                    group_link(night, path, g.id)
                    for g in night.groups.values()
                    if c.calib_id in g.calibrations
                )
                or "—",
            )
            for c in night.control.calibrations
            if c.calib_id in night.calibrations
        ],
    )
    sections.append(("Calibration sets", body, "calibrations"))
    exclusions = [
        r
        for r in night.control.data
        if r.frametype == FrameType.IGNORE
        or (r.frametype in (FrameType.SCIENCE, FrameType.STANDARD) and r.beam != "A")
    ]
    geometry = background_counts(x for g in night.groups.values() for x in g.exposures)
    review = meta(
        [
            ("Exposure background / geometry", _counts(geometry)),
            ("Ignored in plan", len(exclusions)),
        ]
    )
    if exclusions:
        review += details(
            "Excluded files by beam · " + _counts(Counter(r.beam or "Unknown" for r in exclusions)),
            "<pre>" + e("\n".join(str(r.filename) for r in exclusions)) + "</pre>",
        )
    setup_notes = [
        line[4:]
        for line in night.source.read_text(encoding="utf-8").splitlines()
        if line.startswith("# - ")
        and not line.endswith(
            ("B-beam science defaults to ignore", "B-beam standard defaults to ignore")
        )
    ]
    if setup_notes:
        review += details(
            f"Setup review notes ({len(setup_notes)})",
            "<ul>" + "".join(f"<li>{e(m)}</li>" for m in setup_notes) + "</ul>",
        )
    review += notes([m for m in night.issues if m != night.currency])
    sections.append(("Provenance and exclusions", review, "review"))
    summary = night.summary
    version = sorted(
        {g.combined.get("SHUCKVER") for g in night.groups.values() if g.combined.get("SHUCKVER")}
    )
    info = meta(
        [
            ("Recorded endpoint", summary.get("through")),
            ("Reduction version", summary.get("shuck_version") or ", ".join(version)),
            ("Run time (s)", fmt(summary.get("runtime_seconds"))),
            ("Requested background", night.control.extraction.background_method),
            ("Extraction", night.control.extraction.reduction_mode),
            ("Combination", night.control.combine.statistic),
            ("Telluric", night.control.telluric.method),
        ]
    )
    stage_rows = []
    for name, paths in night.stages.items():
        count = sum(p.is_file() for p in paths)
        state = "All present" if count == len(paths) else "Incomplete" if count else "Unavailable"
        stage_rows.append(
            (name, str(count), str(len(paths)), state if paths else "No planned products")
        )
    info += table(["Stage", "FITS present", "Planned", "Inventory"], stage_rows)
    info += (
        "<p>Counts describe files on disk. Inspect the spectra and diagnostics "
        "to assess scientific quality.</p>"
    )
    for source, label in [
        (night.source, "Control plan and setup notes"),
        (night.source.with_suffix(".obslog.csv"), "Observation log"),
        (night.proc / "shuck_pipeline_summary.json", "Run summary"),
    ]:
        if source.is_file():
            info += link(path, source, label) + " &nbsp; "
    sections.append(("Reduction record", info, "run"))
    page(
        night,
        path,
        f"Night of {dates}",
        f"{instrument} · {modes} · {len(science)} science groups · "
        f"{len(standards)} standard groups · "
        f"Recorded endpoint: {summary.get('through') or 'unknown'}",
        sections,
    )
    return path


def _category_indexes(night):
    for category, title in CATEGORIES.items():
        path = night.paths.report(category)
        if category == "calibrations":
            headers = ["Calibration set", "Mode", "Associated groups"]
            rows = [
                (
                    link(path, cal_path(night, c.calib_id), c.calib_id),
                    e(c.mode),
                    ", ".join(
                        group_link(night, path, g.id)
                        for g in night.groups.values()
                        if c.calib_id in g.calibrations
                    )
                    or "—",
                )
                for c in night.control.calibrations
                if c.calib_id in night.calibrations
            ]
        else:
            headers = ["Combination group", "Target", "Mode", "Role", "Included exposures"]
            rows = [
                (
                    link(path, night.paths.report(category, g.id), g.id),
                    e(g.obs.target),
                    e(g.obs.mode),
                    e(g.role.value),
                    e(g.obs.count),
                )
                for g in night.groups.values()
                if category == "extractions" or category == g.role.value
            ]
        sections = [("Available reports", table(headers, rows), "reports")]
        if category == "extractions":
            shown = {
                p
                for g in night.groups.values()
                for x in g.exposures
                for p in (x.diagnostic.png, x.diagnostic.json)
            }
            extra = sorted(
                p
                for p in night.paths.diagnostics.rglob("extraction_*")
                if p.is_file() and p.suffix in (".png", ".json") and p not in shown
            )
            if extra:
                sections.append(
                    (
                        "Additional extraction diagnostics",
                        "<ul>"
                        + "".join(
                            "<li>" + link(path, p, p.relative_to(night.paths.diagnostics)) + "</li>"
                            for p in extra
                        )
                        + "</ul>",
                        "additional",
                    )
                )
        page(night, path, title, night.source.stem, sections)


def _standalone(night, group, *, build):
    for diag in (group.diagnostics.get("merge"), group.scientific.get("absolute")):
        if not diag or not diag.viewer:
            continue
        path = diag.viewer.page
        title = f"{group.obs.target} · {group.obs.mode} — " + (
            "Merged spectrum" if diag is group.diagnostics["merge"] else "Absolute-flux orders"
        )
        html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{e(title)} | Shuck QA</title>
<link rel="stylesheet" href="{url(path, night.paths.asset("report.css"))}">
{_viewer_script(night, path)}</head>
<body class="standalone"><header><nav><strong>Shuck QA</strong>
{link(path, group_path(night, group), "Science overview")}</nav></header>
<main>{figure(path, diag, title)}</main></body></html>
""".encode()
        try:
            if build:
                write_report_file(path, html)
            elif not path.is_file() or path.read_bytes() != html:
                diag.viewer = None
        except (OSError, ValueError) as exc:
            diag.viewer = None
            group.issues.append(f"Interactive page unavailable: {exc}")


def generate_report(control, *, refresh_plots=False, new_reduction=False) -> Path:
    """Write local HTML from an existing plan, FITS headers and QA sidecars."""
    night = collect(control)

    select_spectral_plots(night, refresh=refresh_plots)
    select_scientific_diagnostics(night, refresh=refresh_plots or new_reduction)
    for filename in ("report.css", "sort.js"):
        source = Path(__file__).with_name("report_assets") / filename
        write_report_file(night.paths.asset(filename), source.read_bytes())
    select_viewers(night, refresh=refresh_plots, new_reduction=new_reduction)
    for group in night.groups.values():
        _standalone(night, group, build=refresh_plots or new_reduction)
        _group_page(night, group)
    for cal in control.calibrations:
        if cal.calib_id in night.calibrations:
            _calibration(night, cal)
    _category_indexes(night)
    return _overview(night)
