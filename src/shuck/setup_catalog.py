"""Advisory identification of active A standards for the xtellcor Vega/IP workflow.

This is a Shuck setup check. No Spextool counterpart, ranking inputs or plan edits.
"""

from __future__ import annotations

import json
import math
import re
from collections import defaultdict
from dataclasses import dataclass

import astropy.units as u
from astropy.coordinates import FK5, SkyCoord
from astropy.time import Time

from shuck.control import ObjectOverride, SetupResult
from shuck.qa_metadata import number
from shuck.setup_matching import parse_pointings
from shuck.standard_catalog import ASCC, CONE_ARCSEC, ELS, GAIA, ROW_ID, XHIP, Catalog, identifier

SLEW_ARCSEC = 2
POINTING_ARCSEC = 15
CROSSMATCH_ARCSEC = 1
ASCC_EPOCH = 1991.25
GAIA_EPOCH = 2016.0
SOURCES = {
    ASCC: "2001KFNT...17e.409K",
    XHIP: "2012AstL...38..331A",
    GAIA: "2022yCat.1355....0G",
    ELS: "2022yCat.1355....0G",
}


@dataclass(frozen=True)
class Position:
    kind: str
    coord: SkyCoord
    epoch: float | None
    filename: str

    def record(self):
        return dict(
            kind=self.kind,
            icrs_deg=[float(self.coord.ra.deg), float(self.coord.dec.deg)],
            epoch_jyear=self.epoch,
            filename=self.filename,
        )


def _fk5(ra, dec, equinox):
    angles, issue = parse_pointings([ra], [dec])
    if issue:
        return None
    return SkyCoord(
        angles[0].ra, angles[0].dec, frame=FK5(equinox=Time(equinox, format="jyear"))
    ).icrs


def _positions(frames, observations):
    positions, issues, labels = [], [], []
    for h in frames:
        name = h.path.name
        labels.extend([h.object_name, h.tcs_object_name])
        if h.tcs_ok is not None and number(h.tcs_ok) != 1:
            issues.append("TCS communication invalid")
            continue
        if any(v is not None and number(v) != 0 for v in (h.tcs_nsra, h.tcs_nsde)):
            issues.append("Non-sidereal or invalid tracking rate")
            continue
        if number(h.ls_valid) == 1:
            labels.append(h.ls_name)
            eq, ep = number(h.ls_eq), number(h.ls_ep)
            if (
                (h.ls_cs or "").lower() == "fk5"
                and eq
                and ep
                and 1800 <= eq <= 2200
                and 1800 <= ep <= 2200
            ):
                slew = _fk5(h.ls_ra, h.ls_dec, eq)
                if slew is not None:
                    positions.append(Position("slew", slew, ep, name))
                else:
                    issues.append("Invalid last-slew coordinates")
            else:
                issues.append("Unsupported or incomplete last-slew frame or epoch")
        tcs = _fk5(h.tcs_ra, h.tcs_dec, 2000)
        if tcs is None:
            issues.append("Missing or invalid TCS pointing")
            continue
        utc = observations[name]["utc"]
        epoch = float(Time(utc).jyear) if utc else None
        if epoch is None:
            issues.append("Unknown pointing epoch")
        elif h.mjd_obs is not None and abs(Time(utc).mjd - h.mjd_obs) * 86400 > 1:
            issues.append("Conflicting exposure clocks")
        positions.append(Position("pointing", tcs, epoch, name))
    labels = [n for n in labels if n and n.lower() != "no_name"]
    return positions, list(dict.fromkeys(issues)), list(dict.fromkeys(labels))


def _aliases(row):
    ids = [f"{key} {row[key]}" for key in ("HD", "HIP", "ASCC") if row.get(key)]
    if all(row.get(k) for k in ("TYC1", "TYC2", "TYC3")):
        ids.append(f"TYC {row['TYC1']}-{row['TYC2']}-{row['TYC3']}")
    return ids


def _matches(label, row):
    key = identifier(label)
    return bool(key) and all(str(row.get(k)) == v for k, v in key.items())


def _coord(row, table=ASCC):
    ra, dec = (
        row.get(k) for k in (("RA_ICRS", "DE_ICRS") if table == GAIA else ("RAJ2000", "DEJ2000"))
    )
    if ra is None or dec is None or not 0 <= ra < 360 or not -90 <= dec <= 90:
        return None
    if table != ASCC:
        return SkyCoord(ra, dec, unit=u.deg)
    return SkyCoord(ra, dec, unit=u.deg, frame="fk5", equinox="J2000").icrs


def _project(coord, row, epoch):
    """Linear tangent motion, with catalog mu_alpha* already including cos(delta)."""
    east, north = row.get("pmRA"), row.get("pmDE")
    if coord is None or None in (epoch, east, north):
        return coord
    distance = math.hypot(east, north) * (epoch - ASCC_EPOCH) * u.mas
    return coord.directional_offset_by(math.atan2(east, north) * u.rad, distance)


def _separation(first, second):
    if first is not None and second is not None:
        return float(first.separation(second).arcsec)
    return None


def _supplements(row, tables):
    """A nearby source alone cannot supply another star's RV."""
    coord = _coord(row)
    notes = []
    xhips = [x for x in tables.get(XHIP, []) if row.get("HIP") and x.get("HIP") == row["HIP"]]
    xhip = {}
    if xhips:
        x = xhips[0]
        sep = _separation(coord, _coord(x, XHIP))
        if (
            len(xhips) == 1
            and sep is not None
            and sep <= CROSSMATCH_ARCSEC
            and (not x.get("HD") or not row.get("HD") or x["HD"] == row["HD"])
        ):
            xhip = x
        else:
            notes.append("Conflicting XHIP counterpart")
    predicted = _project(coord, row, GAIA_EPOCH)
    matches = []
    for g in tables.get(GAIA, []):
        sep = _separation(predicted, _coord(g, GAIA))
        if sep is not None and sep <= CROSSMATCH_ARCSEC:
            matches.append((g, sep))
    gaia, els = {}, {}
    separation = None
    if len(matches) > 1:
        notes.append("Multiple Gaia counterparts within 1 arcsec")
    elif matches:
        g, separation = matches[0]
        if g.get("HIP") and row.get("HIP") and g["HIP"] != row["HIP"]:
            notes.append("Gaia HIP cross-reference disagrees")
        elif not g.get("Source") or None in (row.get("pmRA"), row.get("pmDE")):
            notes.append("Incomplete evidence for Gaia cross-match")
        else:
            gaia = g
            els = next((e for e in tables.get(ELS, []) if e.get("Source") == g["Source"]), {})
    return xhip, gaia, els, separation, notes


def _warnings(row, xhip, gaia, els):
    types = {s.replace(" ", "") for s in (row.get("SpType"), xhip.get("SpType")) if s}
    classes = set((xhip.get("Classes") or "").split(","))
    flags = []
    if not types:
        flags.append("Unknown spectral type")
    elif types != {"A0V"}:
        flags.append("Spectral classification differs from A0 V")
    if (
        els.get("ClassELS")
        or classes & {"Be*", "Em*", "Ae*", "Be?", "Em?"}
        or any(re.search(r"[0-9IVABabnp]e(?:$|[np:+?])", s) for s in types)
    ):
        flags.append("Possible emission lines. Inspect hydrogen profiles")
    if any(re.search(r"p|Am|Ap|Hg|Mn|Si|Sr|Cr|Eu|shell", s) for s in types) or classes & {
        "Pe*",
        "Ap*",
    }:
        flags.append("Possible peculiar spectrum")
    if (
        gaia.get("NSS")
        or classes & {"**", "**?", "SB*", "SB?", "EB*", "EB?"}
        or any("+" in s or "SB" in s for s in types)
        or any(row.get(k) for k in ("d12", "d3", "d5", "d6"))
        or row.get("d4") in {"D", "R", "S"}
    ):
        flags.append("Possible multiplicity or blended spectrum")
    if (
        gaia.get("VarFlag") == "VARIABLE"
        or classes & {"V*", "V*?", "PulsV*"}
        or row.get("v1")
        or row.get("v2")
        or row.get("v3") in {"D", "M", "P", "R", "U"}
        or row.get("v4") == "V"
    ):
        flags.append("Possible variability")
    if xhip.get("q_RV") in {"C", "D"}:
        flags.append("Lower-quality XHIP velocity. Check the original reference")
    if not xhip.get("Classes"):
        flags.append("No XHIP object classification")
    return flags


def _candidate(row, tables, positions, label, adopted):
    xhip, gaia, els, offset, issues = _supplements(row, tables)
    aliases = _aliases(row)
    if gaia:
        aliases.append(f"Gaia DR3 {gaia['Source']}")
    coord = _coord(row)
    if coord is None:
        issues.append("Missing catalog position")
    if None in (row.get("pmRA"), row.get("pmDE")):
        issues.append("Incomplete proper motion. Separations are unpropagated")
    offsets = [_separation(p.coord, _project(coord, row, p.epoch)) for p in positions]
    maximum = {
        k: max(
            (d for p, d in zip(positions, offsets, strict=True) if p.kind == k and d is not None),
            default=None,
        )
        for k in ("slew", "pointing")
    }
    consistent = (
        bool(positions)
        and coord is not None
        and all(
            maximum[k] is None or maximum[k] <= limit
            for k, limit in (("slew", SLEW_ARCSEC), ("pointing", POINTING_ARCSEC))
        )
    )
    params = dict(bmag=row.get("Bmag"), vmag=row.get("Vmag"), rv_kms=gaia.get("RV"))
    warnings = _warnings(row, xhip, gaia, els)
    if row.get("v4") in {"Y", "I", "X", "R"}:
        warnings.append("Approximate or placeholder magnitude flag. Photometry withheld")
        params.update(bmag=None, vmag=None)
    errors = dict(bmag=row.get("e_Bmag"), vmag=row.get("e_Vmag"), rv_kms=gaia.get("e_RV"))
    delta = {
        k: round(v - adopted[k], 8) if v is not None and adopted[k] is not None else None
        for k, v in params.items()
    }
    rv_discrepancy = None
    if None not in (xhip.get("RV"), gaia.get("RV"), xhip.get("e_RV"), gaia.get("e_RV")):
        combined_error = math.hypot(xhip["e_RV"], gaia["e_RV"])
        rv_discrepancy = abs(xhip["RV"] - gaia["RV"]) > 3 * combined_error
    if rv_discrepancy:
        warnings.append(
            "Gaia and XHIP velocities differ by over 3 combined errors. RV suggestion withheld."
        )
    return dict(
        identifier=aliases[0],
        aliases=aliases,
        name_match=_matches(label, row),
        consistent=consistent,
        issues=issues,
        offsets_arcsec=offsets,
        max_arcsec=maximum,
        gaia_match_arcsec=offset,
        parameters=params,
        uncertainties=errors,
        delta=delta,
        missing=[k for k, v in params.items() if v is None],
        rv_discrepancy=rv_discrepancy,
        suitability=warnings,
        records={ASCC: row, XHIP: xhip, GAIA: gaia, ELS: els},
    )


def _lookup(client, positions, label):
    queries = []
    tables = defaultdict(dict)

    def fetch(constraints):
        result, info = client.query(constraints)
        queries.append(info)
        for name, rows in result.items():
            for r in rows:
                tables[name][r[ROW_ID[name]]] = r

    # A slew is usually repeatable across nights. Without one, use a nearby
    # catalog center for repeatability, still testing every actual pointing.
    key = identifier(label)
    has_slew = any(p.kind == "slew" for p in positions)
    centers = []
    if key and not has_slew:
        fetch(key)
        if len(tables[ASCC]) == 1 and positions:
            center = _coord(next(iter(tables[ASCC].values())))
            if center is not None and _separation(positions[0].coord, center) <= POINTING_ARCSEC:
                centers.append(center)
    for p in sorted(positions, key=lambda p: p.kind != "slew"):
        if not any(_separation(p.coord, c) <= POINTING_ARCSEC for c in centers):
            centers.append(p.coord)
    for center in centers:
        fetch({"-c": f"{center.ra.deg:.8f}{center.dec.deg:+.8f}", "-c.rs": str(CONE_ARCSEC)})
    # A contradictory ID may refer to an entirely different field.
    if has_slew and key and not any(_matches(label, r) for r in tables[ASCC].values()):
        fetch(key)
    return {k: list(v.values()) for k, v in tables.items()}, queries


def _identity(candidates, issues, queries):
    named = [c for c in candidates if c["name_match"]]
    nearby = [c for c in candidates if c["consistent"]]
    if any(q["status"] == "failed" for q in queries):
        return "lookup failed", None
    if len(named) > 1 or len(nearby) > 1:
        return "ambiguous", None
    if not nearby:
        if named and any(d is not None for d in named[0]["offsets_arcsec"]):
            return "coordinate mismatch", None
        return ("unverified" if candidates else "unresolved"), None
    candidate = nearby[0]
    if named and not candidate["name_match"]:
        return "name conflict", None
    if issues or candidate["issues"]:
        return "unverified", None
    return ("consistent" if named else "position only"), candidate


def _suggestion(
    target: str, rule: ObjectOverride | None, candidate: dict, queries: list
) -> str | None:
    """Fill gaps only. A snippet for an existing table belongs inside that table."""
    key = f"[objects.{json.dumps(target, ensure_ascii=False)}]"
    fields = {}
    if not rule or not rule.catalog_id:
        fields["catalog_id"] = candidate["identifier"]
    for name, value in candidate["parameters"].items():
        if name == "rv_kms" and candidate["rv_discrepancy"]:
            continue
        if value is not None and (not rule or getattr(rule, name) is None):
            fields[name] = value
    if not fields:
        return None
    date = ", ".join(dict.fromkeys(q["retrieved_utc"] for q in queries))
    measurements = []
    if "bmag" in fields or "vmag" in fields:
        measurements.append(f"{ASCC} Johnson B/V (mag)")
    if "rv_kms" in fields:
        measurements.append(f"{GAIA} RV (km/s)")
    return "\n".join(
        [
            f"# Insert inside {key}" if rule else key,
            *([] if rule else ['frametype = "standard"']),
            f"# VizieR {date} · {', '.join(candidate['aliases'])}",
            *(["# " + ", ".join(measurements)] if measurements else []),
            *(f"{name} = {json.dumps(value)}" for name, value in fields.items()),
        ]
    )


def resolve_standards(result: SetupResult, summary: dict, *, refresh: bool = False) -> dict:
    """Review existing xtellcor inputs after setup. No scientific values are adopted."""
    client = Catalog(refresh=refresh)
    by_name = {f.header.path.name: f.header for f in result.classifications}
    rules = {rule.object_name: rule for rule in result.object_rules}
    files = defaultdict(list)
    for group in summary["standards"]:
        files[group["target"]].extend(group["files"])
    reviews = []
    for target, names in files.items():
        rule = rules.get(target)
        approved = rule.catalog_id if rule else None
        label = approved or target
        adopted = next(g["parameters"] for g in summary["standards"] if g["target"] == target)
        positions, issues, labels = _positions([by_name[n] for n in names], result.observations)
        tables, queries = _lookup(client, positions, label)
        candidates = [
            _candidate(row, tables, positions, label, adopted) for row in tables.get(ASCC, [])
        ]
        candidates.sort(key=lambda c: (not c["consistent"], not c["name_match"], c["identifier"]))
        notes = [note for q in queries for note in q["notes"]]
        if not identifier(label):
            notes.append(f"Unsupported catalog key {label!r}. Check positional candidates.")
        if not positions:
            issues.append("No usable coordinates")
        if positions and not any(p.kind == "slew" for p in positions):
            notes.append("No usable slew. Verification relies on telescope pointing alone.")
        for raw in labels:
            if raw != target and not any(
                c["consistent"] and _matches(raw, c["records"][ASCC]) for c in candidates
            ):
                issues.append(f"Conflicting header label {raw!r}")
        status, choice = _identity(candidates, issues, queries)
        if approved and status == "position only":
            status, choice = "approved ID not confirmed", None
        if approved and choice and not _matches(target, choice["records"][ASCC]):
            notes.append(
                "The approved catalog ID differs from the target label. Group IDs are unchanged."
            )
        if status == "position only":
            notes.append("Confirm this positional candidate independently before recording its ID.")
        suggestion = None
        if choice:
            if (rule and rule.frametype != "standard") or any(
                p["target"] == target for p in summary["products"]
            ):
                notes.append("Resolve mixed roles before adding an object rule.")
            else:
                suggestion = _suggestion(target, rule, choice, queries)
        if adopted["rv_kms"] == 0:
            notes.append("Adopted RV is zero. Check its measurement or assumption.")
        reviews.append(
            dict(
                target=target,
                approved_id=approved,
                header_labels=labels,
                identity=status,
                adopted=adopted,
                notes=issues + notes,
                queries=queries,
                positions=[p.record() for p in positions],
                candidates=candidates,
                suggestion=suggestion,
            )
        )
    return dict(
        source="VizieR",
        references=SOURCES,
        astrometry={
            ASCC: "FK5 J2000, epoch J1991.25",
            GAIA: "ICRS, epoch J2016.0",
            XHIP: "ICRS, epoch J1991.25",
        },
        units=dict(
            coordinates="deg",
            coordinate_errors="mas",
            proper_motion="mas/yr (RA cos Dec, Dec)",
            bmag="mag",
            vmag="mag",
            rv_kms="km/s",
        ),
        limits_arcsec=dict(
            slew=SLEW_ARCSEC,
            pointing=POINTING_ARCSEC,
            search=CONE_ARCSEC,
            crossmatch=CROSSMATCH_ARCSEC,
        ),
        reviews=reviews,
    )
