"""Raw iSHELL role evidence shared by setup and detector I/O."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from shuck.io import RawFrameHeader


def casefold(value: str | None) -> str:
    return value.strip().casefold() if value else ""


def role_conflicts(header: RawFrameHeader) -> list[str]:
    """Identify conflicting evidence before interpreting any raw role."""

    reasons = list(header.issues)
    if casefold(header.instrument) != "ishell spectrograph":
        reasons.append(f"unsupported or missing INSTRUME={header.instrument!r}")
    datatype = casefold(header.datatype)
    if any(casefold(value) != datatype for value in header.additional_datatypes):
        values = (header.datatype, *header.additional_datatypes)
        reasons.append(f"conflicting DATATYPE cards {values!r}")
    return reasons


def has_trusted_dark_signature(header: RawFrameHeader) -> bool:
    """Recognize the Mirror macro even with a stale object label."""

    return (
        casefold(header.datatype) == "calibration"
        and "dark" in header.path.name.casefold()
        and casefold(header.slit) == "mirror"
    )


def dark_evidence(header: RawFrameHeader) -> str | None:
    """Return the setup evidence for a confirmed dark, independent of pointing."""

    if casefold(header.datatype) != "calibration" or role_conflicts(header):
        return None
    if has_trusted_dark_signature(header):
        return "dark filename and SLIT=Mirror"
    if casefold(header.mode) == "darks":
        return "XDTILT=Darks"
    if casefold(header.object_name) == "dark":
        return f"OBJECT={header.object_name}"
    return None
