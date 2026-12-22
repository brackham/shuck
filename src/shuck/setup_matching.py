"""Offline setup comparisons for the xtellcor IP workflow.

The scoring and review policy are Shuck decisions. No spectrum, catalog or QA
product enters the comparison. See docs/CONTROL_FILE_SPEC.md.
"""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import asdict, dataclass
from datetime import datetime, timedelta
from math import fsum, isclose

import astropy.units as u
from astropy.coordinates import SkyCoord, angular_separation
from astropy.time import Time

from shuck.qa_metadata import number
from shuck.resources import spextool_root
from shuck.setup_visits import identity_key
from shuck.telluric import load_ip_coefficients


@dataclass(frozen=True)
class MatchingPolicy:
    """Review limits for visit pairs, also used to make distances dimensionless."""

    airmass: float = 0.10
    minutes: float = 60
    degrees: float = 30
    airmass_weight: float = 1
    time_weight: float = 1
    angle_weight: float = 0.25
    min_lead: float = 0.25
    tradeoff_fraction: float = 0.5
    pointing_arcmin: float = 1
    weight_factor: float = 2
    clock_tolerance_s: float = 1

    def terms(self, x, t, a):
        return (
            self.airmass_weight * x / self.airmass,
            self.time_weight * t / self.minutes,
            self.angle_weight * a / self.degrees,
        )

    def describe(self):
        return dict(
            version=1,
            **asdict(self),
            direction="standard minus science",
            statistic="exposure-count weighted mean of absolute visit-pair distances",
            order="lowest weighted sum of normalized distances first",
            automatic="complete evidence, within limits for every pair, clear consistent lead",
        )


@dataclass(frozen=True)
class Matching:
    policy: MatchingPolicy
    groups: dict[str, dict]
    rankings: dict[str, dict]


def parse_pointings(ra, dec):
    """Parse sexagesimal iSHELL labels as angles, before any frame interpretation."""
    if not all(ra + dec):
        return None, "missing coordinates"
    # Reject ambiguous bare numbers, out-of-range RA and sexagesimal carry.
    pattern = r"\d{1,2}[: ]+[0-5]?\d[: ]+[0-5]?\d(?:\.\d*)?"
    if not all(
        re.fullmatch(pattern, v) and int(re.split("[: ]", v)[0]) < 24 for v in ra
    ) or not all(re.fullmatch("[+-]?" + pattern, v) for v in dec):
        return None, "invalid sexagesimal coordinates"
    try:
        return SkyCoord(ra, dec, unit=(u.hourangle, u.deg)), None
    except (ValueError, TypeError):
        return None, "invalid sexagesimal coordinates"


def _pointing(rows, policy):
    """Use the QA convention of the first consistent TCS pointing in each set."""
    ra = [r["ra"] for r in rows]
    dec = [r["dec"] for r in rows]
    pos, issue = parse_pointings(ra, dec)
    if issue:
        return None, issue
    if max(pos.separation(pos[0]).arcmin) > policy.pointing_arcmin:
        return None, "inconsistent pointings"
    return [float(pos[0].ra.deg), float(pos[0].dec.deg)], None


def _measure(rows, policy):
    issues = []
    air = [r["airmass"] for r in rows]
    if any(x is None or x < 1 for x in air):
        issues.append("missing or invalid airmass")
        air = []
    times = [datetime.fromisoformat(r["utc"]) for r in rows if r["utc"]]
    mean = None
    if len(times) != len(rows):
        issues.append("missing UTC starts")
    elif times != sorted(times) or any(
        r["mjd_obs"] is not None and abs(r["mjd_obs"] - mjd) * 86400 > policy.clock_tolerance_s
        for r, mjd in zip(rows, Time(times, scale="utc").mjd, strict=True)
    ):
        issues.append("inconsistent UTC starts")
    else:
        mean = times[0] + sum((t - times[0] for t in times), timedelta()) / len(times)
    seconds = [r["seconds"] for r in rows]
    total = fsum(seconds) if all(seconds) else None
    pointing, problem = _pointing(rows, policy)
    if problem:
        issues.append(problem)
    if any(
        r["tcs_object"]
        and r["tcs_object"].casefold() != "no_name"
        and identity_key(r["tcs_object"]) != identity_key(r["shuck_object"])
        for r in rows
    ):
        issues.append("TCS_OBJ disagrees with adopted label")
    return dict(
        count=len(rows),
        integration_s=total,
        first_utc=rows[0]["utc"],
        last_utc=rows[-1]["utc"],
        mean_utc=mean.isoformat() if mean else None,
        mean_airmass=fsum(air) / len(air) if air else None,
        min_airmass=min(air, default=None),
        max_airmass=max(air, default=None),
        integration_weighted_airmass=(
            fsum(x * t for x, t in zip(air, seconds, strict=True)) / total
            if air and total
            else None
        ),
        pointing_deg=pointing,
        issues=issues,
    )


def _instrument(rows):
    if any((r["instrument"] or "").casefold() != "ishell spectrograph" for r in rows):
        return None, "unsupported or missing instrument"
    widths = [number(r["slit"]) for r in rows]
    if any(w is None or w <= 0 for w in widths):
        return None, "missing or invalid slit"
    if any(abs(w - widths[0]) > 1e-6 for w in widths):
        return None, "mixed slit widths"
    try:
        load_ip_coefficients(spextool_root(), widths[0])
    except ValueError:
        return None, "unsupported IP slit"
    return widths[0], None


def _group(rows, policy):
    visits = defaultdict(list)
    for row in rows:
        visits[row["block"]].append(row)
    width, problem = _instrument(rows)
    metrics = _measure(rows, policy)
    return dict(
        target=rows[0]["shuck_object"],
        mode=rows[0]["mode"],
        role=rows[0]["shuck_frametype"],
        slit_arcsec=width,
        instrument_problem=problem,
        **metrics,
        visits={
            key: metrics if len(visits) == 1 else _measure(members, policy)
            for key, members in visits.items()
        },
    )


def _incompatible(science, star, modes):
    if science["mode"] not in modes or star["mode"] != science["mode"]:
        return "different or unsupported mode"
    for label, group in (("science", science), ("standard", star)):
        if group["instrument_problem"]:
            return f"{label} {group['instrument_problem']}"
    if abs(science["slit_arcsec"] - star["slit_arcsec"]) > 1e-6:
        return "different slit widths"
    return None


def _compare(science, star):
    dx = dt = angle = order = None
    if None not in (science["mean_airmass"], star["mean_airmass"]):
        dx = star["mean_airmass"] - science["mean_airmass"]
    if science["mean_utc"] and star["mean_utc"]:
        dt = (
            datetime.fromisoformat(star["mean_utc"]) - datetime.fromisoformat(science["mean_utc"])
        ).total_seconds() / 60
        if star["last_utc"] < science["first_utc"]:
            order = "before"
        elif science["last_utc"] < star["first_utc"]:
            order = "after"
        else:
            order = "overlapping spans"
    if science["pointing_deg"] and star["pointing_deg"]:
        angle = float(
            angular_separation(
                *(v * u.deg for v in science["pointing_deg"] + star["pointing_deg"])
            ).to_value(u.deg)
        )
    return dict(
        delta_airmass=dx,
        abs_airmass=abs(dx) if dx is not None else None,
        delta_min=dt,
        abs_min=abs(dt) if dt is not None else None,
        separation_deg=angle,
        standard_order=order,
    )


def _distances(pairs, policy):
    """Average absolute differences before summing so opposite visits cannot cancel."""
    weights = [p["exposure_pairs"] for p in pairs]

    def average(field):
        values = [p[field] for p in pairs]
        if None not in values:
            return fsum(x * w for x, w in zip(values, weights, strict=True)) / sum(weights)
        return None

    x, t, a = map(average, ("abs_airmass", "abs_min", "separation_deg"))
    terms = list(policy.terms(x, t, a)) if None not in (x, t, a) else None
    return dict(airmass=x, minutes=t, degrees=a, terms=terms, score=fsum(terms) if terms else None)


def _candidate(key, science, star, policy):
    metrics = _compare(science, star)
    pairs = [
        dict(
            science_block=i,
            standard_block=j,
            exposure_pairs=s["count"] * t["count"],
            **_compare(s, t),
        )
        for i, s in science["visits"].items()
        for j, t in star["visits"].items()
    ]
    issues = [
        f"{side} {issue}"
        for side, group in (("science", science), ("standard", star))
        for issue in group["issues"]
    ]
    if identity_key(science["target"]) == identity_key(star["target"]):
        issues.append("same-label pairing")
    elif (
        metrics["separation_deg"] is not None
        and metrics["separation_deg"] * 60 <= policy.pointing_arcmin
    ):
        issues.append("possible same object")
    distance = _distances(pairs, policy)
    per_visit = {
        i: _distances([p for p in pairs if p["science_block"] == i], policy)
        for i in science["visits"]
    }
    if issues:
        # Even individually plausible visits cannot establish which identity was combined.
        distance["score"] = None
        for d in per_visit.values():
            d["score"] = None
    warnings = []
    for field, limit, label in (
        ("abs_airmass", policy.airmass, "airmass"),
        ("abs_min", policy.minutes, "min"),
        ("separation_deg", policy.degrees, "deg"),
    ):
        if any(p[field] is not None and p[field] > limit + 1e-12 for p in [metrics, *pairs]):
            scope = (
                "visit " if metrics[field] is not None and metrics[field] <= limit + 1e-12 else ""
            )
            description = (
                f"absolute Δ {label} > {limit:g}"
                if label == "airmass"
                else f"separation > {limit:g} {label}"
            )
            warnings.append(scope + description)
    return dict(
        comb_id=key,
        **metrics,
        visit_pairs=pairs,
        distance=distance,
        per_visit=per_visit,
        issues=issues,
        warnings=warnings,
        rank=None,
    )


def _unstable(best, rival, factor):
    # Change one weight at a time. Compare the adjusted score gap to zero.
    gap = rival["score"] - best["score"]
    return any(
        gap + (scale - 1) * (b - a) <= 1e-12
        for a, b in zip(best["terms"], rival["terms"], strict=True)
        for scale in (factor, 1 / factor)
    )


def _preference(distances, policy):
    """Use IDs only for display ordering. Do not decide a numerical tie by name."""
    ordered = sorted((d["score"], key) for key, d in distances.items() if d["score"] is not None)
    lead = best = None
    reasons = []
    if len(ordered) != len(distances):
        reasons.append("check identity or incomplete matching data")
    if ordered:
        score, best = ordered[0]
        if len(ordered) > 1:
            lead = ordered[1][0] - score
            if isclose(lead, 0, abs_tol=1e-12):
                best = None
                reasons.append("equal scores")
            elif lead < policy.min_lead - 1e-12:
                reasons.append("small score lead")
            if best:
                if any(
                    _unstable(distances[best], distances[key], policy.weight_factor)
                    for _, key in ordered[1:]
                ):
                    reasons.append("lead depends on weights")
                for field, limit in (("airmass", policy.airmass), ("minutes", policy.minutes)):
                    advantage = distances[best][field] - min(
                        distances[key][field] for _, key in ordered
                    )
                    if advantage > policy.tradeoff_fraction * limit + 1e-12:
                        reasons.append(f"another standard is materially closer in {field}")
    return dict(preferred=best, lead=lead, reasons=reasons)


def _rank(science, standards, modes, policy):
    rejected = {}
    candidates = []
    for key, star in sorted(standards.items()):
        if problem := _incompatible(science, star, modes):
            rejected[key] = problem
        else:
            candidates.append(_candidate(key, science, star, policy))
    candidates.sort(
        key=lambda c: (c["distance"]["score"] is None, c["distance"]["score"], c["comb_id"])
    )
    previous = None
    for rank, c in enumerate(candidates, 1):
        if (score := c["distance"]["score"]) is None:
            continue
        if previous is None or not isclose(
            score, previous["distance"]["score"], rel_tol=0, abs_tol=1e-12
        ):
            c["rank"] = rank
            previous = c
        else:
            c["rank"] = previous["rank"]
    group = _preference({c["comb_id"]: c["distance"] for c in candidates}, policy)
    visits = {
        i: _preference({c["comb_id"]: c["per_visit"][i] for c in candidates}, policy)
        for i in science["visits"]
    }
    preferred = group["preferred"]
    reasons = group["reasons"]
    if not candidates:
        reasons.append("no compatible standard")
    if len(candidates) == 1 and candidates[0]["issues"]:
        reasons = list(candidates[0]["issues"])
    if preferred:
        reasons.extend(candidates[0]["warnings"])
    winners = {v["preferred"] for v in visits.values() if v["preferred"]}
    conflict = len(winners) > 1
    if conflict:
        reasons.append("visits favor different standards, consider separate combination groups")
    elif (
        preferred
        and len(visits) > 1
        and any(v["preferred"] != preferred or v["reasons"] for v in visits.values())
    ):
        reasons.append("visit preferences unclear or differ from group")
    return dict(
        candidates=candidates,
        ineligible=rejected,
        recommendation=preferred,
        lead=group["lead"],
        review_reasons=reasons,
        automatic=preferred if not reasons else None,
        visit_preferences=visits,
        visit_conflict=conflict,
    )


def rank_standards(
    observations: dict, modes: frozenset[str], policy: MatchingPolicy | None = None
) -> Matching:
    """Compare active groups for xtellcor.pro independently of stellar parameters and choices."""
    policy = policy or MatchingPolicy()
    members = defaultdict(list)
    for r in observations.values():
        if r["active"] and r["comb_id"]:
            members[r["comb_id"]].append(r)
    groups = {key: _group(rows, policy) for key, rows in members.items()}
    standards = {k: g for k, g in groups.items() if g["role"] == "standard"}
    rankings = {
        k: _rank(g, standards, modes, policy) for k, g in groups.items() if g["role"] == "science"
    }
    return Matching(policy, groups, rankings)
