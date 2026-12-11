"""Display quantities shared by the static reports and diagnostic figures."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from statistics import median


def number(value) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def fmt(value, digits=1) -> str:
    value = number(value)
    return "—" if value is None else f"{value:.{digits}f}"


def order_median(values):
    """Median of the finite per-order QA values, weighting each order equally."""
    if isinstance(values, Mapping):
        values = values.values()
    if isinstance(values, (str, bytes)) or not isinstance(values, Iterable):
        return number(values)
    finite = [n for v in values if (n := number(v)) is not None]
    return median(finite) if finite else None


def integration(itime, coadds):
    seconds, count = number(itime), number(coadds)
    if (
        seconds is not None
        and count is not None
        and seconds > 0
        and count.is_integer()
        and count > 0
    ):
        return seconds * count
    return None


@dataclass(frozen=True)
class Observation:
    date: str = ""
    utc: str = ""
    seconds: float | None = None
    airmass: float | None = None

    @classmethod
    def from_raw(cls, raw):
        if raw is None:
            return cls()
        return cls(
            raw.date_obs.isoformat(),
            raw.time_obs.isoformat(),
            integration(raw.itime, raw.coadds),
            raw.airmass,
        )


@dataclass(frozen=True)
class GroupObservation:
    target: str
    mode: str
    date: str
    count: int | None
    seconds: float | None
    airmass: float | None

    @classmethod
    def from_members(cls, target, mode, members: Iterable[Observation], *, known=True):
        rows = tuple(members)
        dates = sorted({r.date for r in rows if r.date})
        date = " – ".join(dict.fromkeys([dates[0], dates[-1]])) if dates else ""
        seconds = [r.seconds for r in rows if r.seconds is not None]
        air = [r.airmass for r in rows if r.airmass is not None]
        return cls(
            target,
            mode,
            date,
            len(rows) if known else None,
            sum(seconds) if rows and len(seconds) == len(rows) else None,
            sum(air) / len(air) if rows and len(air) == len(rows) else None,
        )

    def subtitle(self, snr, *, utc=""):
        fields = [" ".join(filter(None, (self.date, utc + " UTC" if utc else "")))]
        if self.count is not None and not utc:
            fields.append(f"{self.count} exposure" + ("s" if self.count != 1 else ""))
        if self.seconds is not None:
            fields.append(f"{self.seconds:.1f} s")
        if self.airmass is not None:
            fields.append(f"Airmass {self.airmass:.3f}")
        if number(snr) is not None:
            fields.append(f"S/N {snr:.1f}")
        return " · ".join(filter(None, fields))
