"""Small VizieR client for opt-in standard review. No reduction dependencies."""

from __future__ import annotations

import hashlib
import io
import json
import os
import re
import tempfile
from datetime import UTC, datetime, timedelta
from http.client import HTTPException
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from astropy import units as u
from astropy.io.votable import parse

ENDPOINT = "https://vizier.cfa.harvard.edu/viz-bin/votable"
ASCC = "I/280B/ascc"
GAIA = "I/355/gaiadr3"
ELS = "I/355/paramp"
XHIP = "V/137D/XHIP"
COLUMNS = {
    ASCC: "ASCC HD HIP TYC1 TYC2 TYC3 RAJ2000 DEJ2000 e_RAJ2000 e_DEJ2000 pmRA pmDE "
    "e_pmRA e_pmDE SpType Bmag Vmag e_Bmag e_Vmag v1 v2 v3 v4 d12 d3 d4 d5 d6",
    GAIA: "Source HIP RA_ICRS DE_ICRS e_RA_ICRS e_DE_ICRS pmRA pmDE e_pmRA e_pmDE "
    "RV e_RV VarFlag NSS RUWE",
    ELS: "Source ClassELS f_ClassELS",
    XHIP: "HIP HD RAJ2000 DEJ2000 Classes SpType rSpType RV e_RV r_RV q_RV",
}
UNITS = {
    "deg": "RAJ2000 DEJ2000 RA_ICRS DE_ICRS",
    "mas": "e_RAJ2000 e_DEJ2000 e_RA_ICRS e_DE_ICRS",
    "mas/yr": "pmRA pmDE e_pmRA e_pmDE",
    "mag": "Bmag Vmag e_Bmag e_Vmag",
    "km/s": "RV e_RV",
}
ROW_ID = {ASCC: "ASCC", GAIA: "Source", ELS: "Source", XHIP: "HIP"}
CONE_ARCSEC = 30
MAX_ROWS = 100
MAX_AGE = timedelta(days=180)


def identifier(label: str) -> dict[str, str]:
    """Translate only unambiguous catalog keys to VizieR constraints."""
    label = re.sub(r"[ _]+", "", label.upper())
    if m := re.fullmatch(r"(HD|HIP|ASCC)-?(\d{1,8})", label):
        return {m[1]: str(int(m[2]))}
    if m := re.fullmatch(r"TYC(\d{1,4})-(\d{1,5})-(\d)", label):
        return {f"TYC{i}": str(int(v)) for i, v in enumerate(m.groups(), 1)}
    return {}


def _value(value):
    if np.ma.is_masked(value):
        return None
    if isinstance(value, str):
        return value.strip() or None
    if isinstance(value, np.floating):
        return float(str(value)) if np.isfinite(value) else None
    return int(value)


def _decode(xml: str, tables: list[str]) -> dict:
    """Retain masked cells as null, including absent velocities. Fail closed on truncation."""
    try:
        votable = parse(io.BytesIO(xml.encode("utf-8")))
    except Exception as exc:
        # Astropy can raise different parser exceptions for HTML, XML and bad field types.
        raise ValueError("invalid VizieR VOTable") from exc
    for parent in (votable, *votable.resources):
        for info in parent.infos:
            if info.name == "Error" or (info.name == "QUERY_STATUS" and info.value != "OK"):
                raise ValueError(f"VizieR reported {info.value}")
    rows = {}
    for table in votable.iter_tables():
        name = table.name
        if name not in tables:
            continue
        if len(table.array) >= MAX_ROWS:
            raise ValueError(f"{name} reached the row limit. Check crowded field manually.")
        data = table.to_table(use_names_over_ids=True)
        keys = COLUMNS[name].split()
        if set(keys) - set(data.colnames):
            raise ValueError(f"unexpected VizieR columns for {name}")
        for unit, fields in UNITS.items():
            for key in set(fields.split()).intersection(keys):
                if data[key].unit != u.Unit(unit):
                    raise ValueError(f"unexpected {name} units for {key}")
        rows[name] = [{k: _value(row[k]) for k in keys} for row in data]
        ids = [row[ROW_ID[name]] for row in rows[name]]
        if not all(ids) or len(set(ids)) != len(ids):
            raise ValueError(f"missing or duplicate {name} identifiers")
    if set(rows) != set(tables):
        raise ValueError("incomplete VizieR response")
    return rows


def _fetch(url: str) -> str:
    with urlopen(url, timeout=25) as response:
        return response.read().decode("utf-8")


def _write_cache(path: Path, entry: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as directory:
        temp = Path(directory) / path.name
        temp.write_text(json.dumps(entry), encoding="utf-8")
        temp.chmod(0o600)
        temp.replace(path)


class Catalog:
    """One setup run. Cache query responses only, never a cross-match or a decision."""

    def __init__(self, *, refresh: bool = False):
        base = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
        self.directory = base / "shuck" / "standards-v1"
        self.refresh = refresh
        self.responses = {}

    def query(self, constraints: dict[str, str]) -> tuple[dict, dict]:
        tables = list(COLUMNS) if "-c" in constraints else [ASCC]
        columns = dict.fromkeys(k for t in tables for k in COLUMNS[t].split())
        params = {
            "-source": ",".join(tables),
            "-out": ",".join(columns),
            "-out.max": MAX_ROWS,
            **constraints,
        }
        url = ENDPOINT + "?" + urlencode(params)
        if url not in self.responses:
            self.responses[url] = self._lookup(url, tables)
        return self.responses[url]

    def _lookup(self, url, tables):
        path = self.directory / (hashlib.sha256(url.encode()).hexdigest() + ".json")
        info = dict(url=url, status="failed", retrieved_utc=None, notes=[])
        if not self.refresh:
            try:
                entry = json.loads(path.read_text(encoding="utf-8"))
                if entry["url"] != url:
                    raise ValueError("wrong query")
                age = datetime.now(UTC) - datetime.fromisoformat(entry["retrieved_utc"])
                rows = _decode(entry["xml"], tables)
                lifetime = MAX_AGE if rows[ASCC] else timedelta(days=1)
                if timedelta(0) <= age < lifetime:
                    info.update(status="cached", retrieved_utc=entry["retrieved_utc"])
                    return rows, info
                info["notes"].append("Stale cache entry ignored.")
            except FileNotFoundError:
                pass
            except (OSError, ValueError, KeyError, TypeError, AttributeError, OverflowError):
                info["notes"].append("Unreadable cache entry ignored.")
        try:
            xml = _fetch(url)
            rows = _decode(xml, tables)
        except (OSError, HTTPException, ValueError, TypeError, OverflowError) as exc:
            info["notes"].append(f"Lookup failed ({exc}). Retry with --refresh-standards.")
            return {}, info
        info.update(status="live", retrieved_utc=datetime.now(UTC).isoformat(timespec="seconds"))
        try:
            identifiers = [
                {k: r[k] for k in ("ASCC", "HD", "HIP", "TYC1", "TYC2", "TYC3")} for r in rows[ASCC]
            ]
            _write_cache(
                path,
                dict(
                    url=url, retrieved_utc=info["retrieved_utc"], identifiers=identifiers, xml=xml
                ),
            )
        except OSError:
            info["notes"].append("Could not save the local cache.")
        return rows, info
