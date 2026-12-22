"""Parsing, setup generation, and preflight validation for ``.shuck`` files."""

from __future__ import annotations

import configparser
import json
import math
import os
import re
import tomllib
from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, replace
from enum import StrEnum
from pathlib import Path

from shuck.io import (
    RawFrameHeader,
    read_fits_header,
    resolve_night_layout,
    scan_fits_headers,
)
from shuck.setup_matching import Matching, rank_standards
from shuck.setup_visits import identity_key, observing_stream

SUPPORTED_MODES = frozenset({"J3", "Kgas"})
DEFAULT_BACKGROUND_METHOD = "spextool"
SUPPORTED_BACKGROUND_METHODS = (DEFAULT_BACKGROUND_METHOD, "on_slit")
ASSOCIATION_FIELDS = ("calib", "dark", "telluric_group")
TABLE_COLUMNS = {
    "calibrations": (
        "calib_id",
        "mode",
        "flat_files",
        "arc_on_files",
        "arc_off_files",
    ),
    "darks": ("dark_id", "itime", "ndr", "coadds", "files"),
    "standards": ("standard_id", "target", "bmag", "vmag", "rv_kms"),
    "data": (
        "filename",
        "frametype",
        "target",
        "mode",
        "beam",
        "calib",
        "dark",
        "comb_id",
        "telluric_group",
    ),
}
# v0.1 policy: fewer than five dark frames is advisory only and does not alter
# any numerical reduction behavior.
SMALL_DARK_GROUP_SIZE = 5


class ControlFileError(ValueError):
    """Invalid control-file content or setup overrides."""


@dataclass(frozen=True)
class Placeholder:
    """An explicitly unresolved, human-editable control-file value."""

    text: str

    def __str__(self) -> str:
        return f"<{self.text}>"


FileReference = str | Placeholder
NumericValue = float | Placeholder


@dataclass(frozen=True)
class ShuckSettings:
    format_version: int
    raw_path: Path
    calib_dir: Path
    proc_dir: Path
    qa_dir: Path


@dataclass(frozen=True)
class ExtractionSettings:
    reduction_mode: str
    n_apertures: int
    optimal: bool
    psf_radius: float
    aperture_radius: float
    background_start: float
    background_width: float
    background_degree: int
    trace_degree: int
    background_method: str = DEFAULT_BACKGROUND_METHOD


@dataclass(frozen=True)
class CombineSettings:
    statistic: str
    sigma_clip: float
    j3_scale_order: int
    kgas_scale_order: int
    shift_spectra: bool
    prune: bool
    shape_correction: bool


@dataclass(frozen=True)
class TelluricSettings:
    method: str
    find_shifts: bool


@dataclass(frozen=True)
class CalibrationGroup:
    calib_id: str
    mode: str
    flat_files: tuple[FileReference, ...]
    arc_on_files: tuple[FileReference, ...]
    arc_off_files: tuple[FileReference, ...]


@dataclass(frozen=True)
class DarkGroup:
    dark_id: str
    itime: float
    ndr: int
    coadds: int
    files: tuple[FileReference, ...]


@dataclass(frozen=True)
class Standard:
    standard_id: str
    target: str
    bmag: NumericValue
    vmag: NumericValue
    rv_kms: NumericValue


class FrameType(StrEnum):
    FLAT = "flat"
    ARC_ON = "arc_on"
    ARC_OFF = "arc_off"
    DARK = "dark"
    SCIENCE = "science"
    STANDARD = "standard"
    IGNORE = "ignore"


@dataclass(frozen=True)
class DataFrame:
    filename: FileReference
    frametype: FrameType
    target: str | None
    mode: str | None
    beam: str | None
    calib: str | None
    dark: str | None
    comb_id: str | None
    telluric_group: str | None


@dataclass(frozen=True)
class ControlFile:
    shuck: ShuckSettings
    extraction: ExtractionSettings
    combine: CombineSettings
    telluric: TelluricSettings
    calibrations: tuple[CalibrationGroup, ...]
    darks: tuple[DarkGroup, ...]
    standards: tuple[Standard, ...]
    data: tuple[DataFrame, ...]
    source_path: Path | None = None


class Severity(StrEnum):
    ERROR = "error"
    WARNING = "warning"


@dataclass(frozen=True)
class Diagnostic:
    severity: Severity
    code: str
    message: str


@dataclass(frozen=True)
class ValidationReport:
    diagnostics: tuple[Diagnostic, ...]

    @property
    def errors(self) -> tuple[Diagnostic, ...]:
        return tuple(item for item in self.diagnostics if item.severity is Severity.ERROR)

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        return tuple(item for item in self.diagnostics if item.severity is Severity.WARNING)

    @property
    def ok(self) -> bool:
        return not self.errors


@dataclass(frozen=True)
class SetupNote:
    """Evidence recorded at a setup decision, before any display consolidation."""

    category: str
    text: str
    files: tuple[str, ...] = ()
    summary: str = ""
    rule: str | None = None
    field: str | None = None
    candidates: tuple[str, ...] = ()


def _file_note(category: str, filename: str, detail: str, **context) -> SetupNote:
    return SetupNote(category, f"{filename}: {detail}", (filename,), detail, **context)


@dataclass(frozen=True)
class SetupResult:
    control: ControlFile
    notes: tuple[SetupNote, ...]
    night_directory: Path
    raw_directory: Path
    output_path: Path
    overrides_path: Path
    proposed_overrides: str | None
    classifications: tuple[ClassifiedFrame, ...]
    header_classifications: tuple[ClassifiedFrame, ...]
    observing_order: str
    observations: dict[str, dict]
    matching: Matching
    object_rules: tuple[ObjectOverride, ...] = ()
    background_method_overridden: bool = False

    @property
    def standard_candidates(self) -> dict[str, tuple[str, ...]]:
        """Legacy mode inventory. See matching.rankings for per-science eligibility."""
        by_mode = defaultdict(list)
        for key, group in self.matching.groups.items():
            if group["role"] == "standard" and group["mode"] in SUPPORTED_MODES:
                by_mode[group["mode"]].append(key)
        return {mode: tuple(sorted(keys)) for mode, keys in by_mode.items()}

    @property
    def review_notes(self) -> tuple[str, ...]:
        """Original, unabridged setup diagnostics in decision order."""
        return tuple(note.text for note in self.notes)

    def log_annotations(self) -> dict[str, dict[str, str]]:
        """Expose observing intent separately from the final beam-filtered role."""
        return {
            frame.header.path.name: {
                "shuck_role": role.value if (role := _effective_frametype(frame)) else "ambiguous",
                "shuck_role_source": frame.frametype_source,
                "shuck_object": frame.object_name or "",
                "shuck_object_source": frame.object_source,
                "shuck_frametype": row.frametype.value,
            }
            for frame, row in zip(self.classifications, self.control.data, strict=True)
        }


class RawFrameKind(StrEnum):
    FLAT = "flat"
    ARC_ON = "arc-on"
    ARC_OFF = "arc-off"
    DARK = "dark"
    SCIENCE = "science"
    STANDARD = "standard"
    AMBIGUOUS = "ambiguous"


@dataclass(frozen=True)
class ClassifiedFrame:
    """Per-exposure evidence before the A-beam selection, retaining the raw header."""

    header: RawFrameHeader
    kind: RawFrameKind
    reasons: tuple[str, ...] = ()
    object_override: str | None = None
    frametype_override: FrameType | None = None
    frametype_source: str = "unresolved"
    # Preserve the visit context of an explicitly excluded file for display only.
    excluded_role: FrameType | None = None

    @property
    def object_name(self) -> str | None:
        if self.object_override:
            return self.object_override
        if _casefold(self.header.datatype) == "calibration":
            return self.header.object_name
        for label in (self.header.object_name, self.header.tcs_object_name):
            if label and _casefold(label) != "no_name":
                return label
        return None

    @property
    def object_source(self) -> str:
        if self.object_override:
            return "file override"
        if not self.object_name:
            return "unresolved"
        return "OBJECT" if self.object_name == self.header.object_name else "TCS_OBJ"


@dataclass(frozen=True)
class ObjectOverride:
    """One exact object-name override from a setup override file."""

    object_name: str
    frametype: FrameType
    bmag: float | None = None
    vmag: float | None = None
    rv_kms: float | None = None
    catalog_id: str | None = None


@dataclass(frozen=True)
class AssociationOverride:
    """Explicit defaults for a combination group or exceptions for an exposure."""

    calib: str | None = None
    dark: str | None = None
    telluric_group: str | None = None


@dataclass(frozen=True)
class FileOverride:
    """One exact filename override from a setup override file."""

    filename: str
    object_name: str | None
    frametype: FrameType | None
    comb_id: str | None = None
    association: AssociationOverride = AssociationOverride()


@dataclass(frozen=True)
class SetupOverrides:
    """Parsed v0.1 setup overrides."""

    objects: tuple[ObjectOverride, ...] = ()
    files: tuple[FileOverride, ...] = ()
    associations: tuple[tuple[str, AssociationOverride], ...] = ()
    background_method: str | None = None


def parse_control_file(path: str | Path) -> ControlFile:
    """Parse a format-version-1 ``.shuck`` file into a typed model."""

    source_path = Path(path)
    try:
        text = source_path.read_text(encoding="utf-8")
    except OSError as error:
        raise ControlFileError(f"Could not read control file {source_path}: {error}") from error
    return parse_control_text(text, source_path=source_path)


def parse_control_text(text: str, *, source_path: str | Path | None = None) -> ControlFile:
    """Parse format-version-1 control-file text into a typed model."""

    config_lines, tables = _split_config_and_tables(text)
    parser = configparser.ConfigParser(interpolation=None)
    try:
        parser.read_string("\n".join(config_lines))
    except configparser.Error as error:
        raise ControlFileError(f"Invalid configuration syntax: {error}") from error

    _require_sections(parser, ("shuck", "extraction", "combine"))
    shuck = ShuckSettings(
        format_version=_config_int(parser, "shuck", "format_version"),
        raw_path=Path(_config_string(parser, "shuck", "raw_path")),
        calib_dir=Path(_config_string(parser, "shuck", "calib_dir")),
        proc_dir=Path(_config_string(parser, "shuck", "proc_dir")),
        qa_dir=Path(_config_string(parser, "shuck", "qa_dir")),
    )
    if shuck.format_version != 1:
        raise ControlFileError(
            f"Unsupported [shuck] format_version={shuck.format_version}; expected 1"
        )
    extraction = ExtractionSettings(
        reduction_mode=_config_string(parser, "extraction", "reduction_mode"),
        n_apertures=_config_int(parser, "extraction", "n_apertures"),
        optimal=_config_bool(parser, "extraction", "optimal"),
        psf_radius=_config_float(parser, "extraction", "psf_radius"),
        aperture_radius=_config_float(parser, "extraction", "aperture_radius"),
        background_start=_config_float(parser, "extraction", "background_start"),
        background_width=_config_float(parser, "extraction", "background_width"),
        background_degree=_config_int(parser, "extraction", "background_degree"),
        background_method=parser.get(
            "extraction", "background_method", fallback=DEFAULT_BACKGROUND_METHOD
        ).strip(),
        trace_degree=_config_int(parser, "extraction", "trace_degree"),
    )
    combine = CombineSettings(
        statistic=_config_string(parser, "combine", "statistic"),
        sigma_clip=_config_float(parser, "combine", "sigma_clip"),
        j3_scale_order=_config_int(parser, "combine", "J3_scale_order"),
        kgas_scale_order=_config_int(parser, "combine", "Kgas_scale_order"),
        shift_spectra=_config_bool(parser, "combine", "shift_spectra"),
        prune=_config_bool(parser, "combine", "prune"),
        shape_correction=_config_bool(parser, "combine", "shape_correction"),
    )
    telluric = (
        TelluricSettings(
            method=_config_string(parser, "telluric", "method"),
            find_shifts=_config_bool(parser, "telluric", "find_shifts"),
        )
        if parser.has_section("telluric")
        else TelluricSettings(method="IP", find_shifts=False)
    )
    parsed = {name: _parse_table(name, tables[name]) for name in TABLE_COLUMNS}
    return ControlFile(
        shuck=shuck,
        extraction=extraction,
        combine=combine,
        telluric=telluric,
        calibrations=tuple(_parse_calibration(row) for row in parsed["calibrations"]),
        darks=tuple(_parse_dark(row) for row in parsed["darks"]),
        standards=tuple(_parse_standard(row) for row in parsed["standards"]),
        data=tuple(_parse_data_frame(row) for row in parsed["data"]),
        source_path=Path(source_path) if source_path is not None else None,
    )


def parse_setup_overrides(path: str | Path) -> SetupOverrides:
    """Parse the small, exact-match v0.1 setup override schema."""

    override_path = Path(path)
    try:
        with override_path.open("rb") as stream:
            document = tomllib.load(stream)
    except (OSError, tomllib.TOMLDecodeError) as error:
        raise ControlFileError(f"Could not parse override file {override_path}: {error}") from error

    unknown_sections = set(document).difference({"objects", "files", "associations", "extraction"})
    if unknown_sections:
        names = ", ".join(sorted(unknown_sections))
        raise ControlFileError(f"Unknown top-level override section(s): {names}")

    extraction = document.get("extraction", {})
    if not isinstance(extraction, dict):
        raise ControlFileError("Override [extraction] must be a table")
    _reject_override_fields(extraction, {"background_method"}, "[extraction]")
    background_method = extraction.get("background_method")
    if background_method is not None and (
        not isinstance(background_method, str)
        or background_method not in SUPPORTED_BACKGROUND_METHODS
    ):
        choices = " or ".join(json.dumps(method) for method in SUPPORTED_BACKGROUND_METHODS)
        raise ControlFileError(
            f"Override [extraction] background_method must be the string {choices}, "
            f"got {background_method!r}"
        )

    object_entries = _override_table(document, "objects")
    file_entries = _override_table(document, "files")
    objects: list[ObjectOverride] = []
    for object_name, values in object_entries.items():
        _reject_override_fields(
            values,
            {"frametype", "bmag", "vmag", "rv_kms", "catalog_id"},
            f"object {object_name!r}",
        )
        frametype = _override_frametype(values, f"object {object_name!r}")
        if frametype not in {FrameType.SCIENCE, FrameType.STANDARD, FrameType.IGNORE}:
            raise ControlFileError(
                f"Override object {object_name!r} has frametype {frametype.value!r}; "
                "object rules may only classify target exposures"
            )
        bmag = _optional_override_float(values, "bmag", f"object {object_name!r}")
        vmag = _optional_override_float(values, "vmag", f"object {object_name!r}")
        rv_kms = _optional_override_float(values, "rv_kms", f"object {object_name!r}")
        if frametype is not FrameType.STANDARD and any(
            value is not None for value in (bmag, vmag, rv_kms)
        ):
            raise ControlFileError(
                f"Override object {object_name!r} may define bmag, vmag, or rv_kms only "
                "when frametype='standard'"
            )
        catalog_id = values.get("catalog_id")
        if catalog_id is not None and (
            frametype is not FrameType.STANDARD
            or not isinstance(catalog_id, str)
            or not catalog_id.strip()
            or not catalog_id.isprintable()
        ):
            raise ControlFileError(
                f"catalog_id must be a nonblank identifier on a standard rule for {object_name!r}"
            )
        objects.append(
            ObjectOverride(
                catalog_id=catalog_id,
                object_name=object_name,
                frametype=frametype,
                bmag=bmag,
                vmag=vmag,
                rv_kms=rv_kms,
            )
        )

    files: list[FileOverride] = []
    for filename, values in file_entries.items():
        owner = f"[files.{json.dumps(filename, ensure_ascii=False)}]"
        _reject_override_fields(
            values, {"object", "frametype", "comb_id", *ASSOCIATION_FIELDS}, owner
        )
        object_name = values.get("object")
        if object_name is not None and (
            not isinstance(object_name, str) or not object_name.strip()
        ):
            raise ControlFileError(f"Override file {filename!r} object must be a nonblank string")
        frametype = (
            _override_frametype(values, f"file {filename!r}") if "frametype" in values else None
        )
        comb_id = _optional_override_id(values, "comb_id", owner)
        association = _parse_association_override(values, owner)
        if not values:
            raise ControlFileError(f"Override {owner} must define at least one field")
        files.append(
            FileOverride(
                filename,
                object_name.strip() if object_name else None,
                frametype,
                comb_id,
                association,
            )
        )

    associations: list[tuple[str, AssociationOverride]] = []
    for group_id, values in _override_table(document, "associations").items():
        owner = f"[associations.{json.dumps(group_id)}]"
        _require_override_id(group_id, "group key", owner)
        _reject_override_fields(values, set(ASSOCIATION_FIELDS), owner)
        if not values:
            raise ControlFileError(f"Override {owner} must define at least one association")
        associations.append((group_id, _parse_association_override(values, owner)))

    return SetupOverrides(
        objects=tuple(sorted(objects, key=lambda item: item.object_name.casefold())),
        files=tuple(sorted(files, key=lambda item: item.filename.casefold())),
        associations=tuple(sorted(associations)),
        background_method=background_method,
    )


def classify_raw_frame(header: RawFrameHeader) -> ClassifiedFrame:
    """Interpret per-exposure iSHELL setup metadata, independent of target identity."""

    reasons = list(header.issues)
    if _casefold(header.instrument) != "ishell spectrograph":
        reasons.append(f"unsupported or missing INSTRUME={header.instrument!r}")
    datatype = _casefold(header.datatype)
    if any(_casefold(value) != datatype for value in header.additional_datatypes):
        values = (header.datatype, *header.additional_datatypes)
        reasons.append(f"conflicting DATATYPE cards {values!r}")
    if reasons:
        return ClassifiedFrame(header, RawFrameKind.AMBIGUOUS, tuple(reasons))

    if datatype == "calibration":
        return _classify_calibration(header)
    if datatype not in {"target", "standard"}:
        reasons.append(f"unrecognized or missing DATATYPE={header.datatype!r}")
    elif _has_calibration_evidence(header):
        reasons.append(f"DATATYPE={header.datatype!r} conflicts with calibration metadata")
    if reasons:
        return ClassifiedFrame(header, RawFrameKind.AMBIGUOUS, tuple(reasons))
    kind = RawFrameKind.SCIENCE if datatype == "target" else RawFrameKind.STANDARD
    return ClassifiedFrame(header, kind, frametype_source=f"DATATYPE={datatype}")


def _has_calibration_evidence(header: RawFrameHeader) -> bool:
    return (
        _casefold(header.mode) == "darks"
        or _casefold(header.slit) == "mirror"
        or _state_is(header.calibration_mirror, "in")
        or _casefold(header.object_name) in {"dark", "flat", "arc", "qth", "thar on", "thar off"}
        or any(_state_is(lamp, "on") for lamp in (header.qth_lamp, header.ir_lamp, header.arg_lamp))
    )


def _classify_calibration(header: RawFrameHeader) -> ClassifiedFrame:
    """Apply the iSHELL lamp/dark signatures before considering any target rules."""

    def identified(kind: RawFrameKind, evidence: str) -> ClassifiedFrame:
        return ClassifiedFrame(header, kind, frametype_source=f"DATATYPE=calibration, {evidence}")

    name = _casefold(header.object_name)
    if _has_trusted_dark_signature(header):
        return identified(RawFrameKind.DARK, "dark filename and SLIT=Mirror")
    if _casefold(header.mode) == "darks":
        return identified(RawFrameKind.DARK, "XDTILT=Darks")
    by_object = {
        "dark": RawFrameKind.DARK,
        "qth": RawFrameKind.FLAT,
        "thar on": RawFrameKind.ARC_ON,
        "thar off": RawFrameKind.ARC_OFF,
    }
    if name in by_object:
        return identified(by_object[name], f"OBJECT={header.object_name}")

    # OBJECT can still hold the pointing name during the calibration macro.
    if _state_is(header.arg_lamp, "on"):
        if _state_is(header.qth_lamp, "on") or _state_is(header.ir_lamp, "on"):
            return ClassifiedFrame(
                header, RawFrameKind.AMBIGUOUS, ("ThAr and flat lamps are both reported on",)
            )
        return identified(RawFrameKind.ARC_ON, "ARG_LAMP=On")
    if _state_is(header.qth_lamp, "on"):
        return identified(RawFrameKind.FLAT, "QTH_LAMP=On")
    if _state_is(header.ir_lamp, "on"):
        return identified(RawFrameKind.FLAT, "IR_LAMP=On")
    arc_label = any(
        _contains_word(value, token)
        for value in (name, header.path.name.casefold())
        for token in ("arc", "thar")
    )
    if arc_label and _state_is(header.arg_lamp, "off"):
        return identified(RawFrameKind.ARC_OFF, "arc label and ARG_LAMP=Off")
    return ClassifiedFrame(
        header,
        RawFrameKind.AMBIGUOUS,
        ("calibration exposure has no unambiguous lamp/dark classification",),
    )


def build_setup_control(
    raw_directory: str | Path,
    *,
    output_path: str | Path | None = None,
    overrides_path: str | Path | None = None,
) -> SetupResult:
    """Inspect a standard night layout and propose an editable format-version-1 model."""

    layout = resolve_night_layout(raw_directory)
    night_directory = layout.night_directory
    raw_path = layout.raw_directory
    source_path = (
        night_directory / f"{night_directory.name}.shuck"
        if output_path is None
        else Path(output_path).resolve()
    )
    default_overrides = night_directory / f"{night_directory.name}.overrides.toml"
    resolved_overrides_path = (
        default_overrides if overrides_path is None else Path(overrides_path).resolve()
    )
    resolved_output = source_path.resolve()
    if resolved_output == resolved_overrides_path.resolve() or resolved_output.is_relative_to(
        raw_path.resolve()
    ):
        raise ControlFileError(
            "Setup output must be outside raw/ and distinct from the override file"
        )
    # Protect both the selected rules and the night TOML, including hard links.
    if source_path.exists() and any(
        path.exists() and source_path.samefile(path)
        for path in {resolved_overrides_path, default_overrides}
    ):
        raise ControlFileError("Setup output and override file must be distinct")

    has_overrides = resolved_overrides_path.exists()
    overrides = (
        parse_setup_overrides(resolved_overrides_path) if has_overrides else SetupOverrides()
    )
    calibration_directory = night_directory / "cal"
    processing_directory = night_directory / "proc"
    qa_directory = night_directory / "qa"
    for directory in (calibration_directory, processing_directory, qa_directory):
        directory.mkdir(exist_ok=True)

    base_classified = tuple(classify_raw_frame(header) for header in scan_fits_headers(raw_path))
    review_notes = list(_identity_notes(base_classified))
    proposed_overrides: str | None = None
    if has_overrides:
        classified = _apply_setup_overrides(base_classified, overrides, review_notes)
    else:
        classified = base_classified
        proposed_overrides = _render_override_suggestions(classified)

    review_notes.extend(_classification_notes(classified))
    calibrations, calibration_positions = _build_calibration_groups(classified, review_notes)
    darks = _build_dark_groups(classified, review_notes)
    standards = _build_standards(classified, overrides)
    target_ids = _build_target_ids(base_classified, classified)
    file_rules = {rule.filename: rule for rule in overrides.files}
    rows = _apply_combination_overrides(
        _build_data_rows(classified, target_ids, review_notes), file_rules, review_notes
    )
    order, observations = observing_stream(rows, classified)
    matching = rank_standards(observations, SUPPORTED_MODES)
    data = _apply_associations(
        rows,
        matching,
        file_rules,
        base_classified,
        calibrations,
        calibration_positions,
        darks,
        overrides,
        review_notes,
    )

    def relative_to_control(directory: Path) -> Path:
        return Path(os.path.relpath(directory, start=source_path.parent))

    control = ControlFile(
        shuck=ShuckSettings(
            1,
            relative_to_control(raw_path),
            relative_to_control(calibration_directory),
            relative_to_control(processing_directory),
            relative_to_control(qa_directory),
        ),
        extraction=ExtractionSettings(
            reduction_mode="A-Sky/Dark",
            n_apertures=1,
            optimal=True,
            psf_radius=1.0,
            aperture_radius=1.0,
            background_start=1.1,
            background_width=2.0,
            background_degree=0,
            trace_degree=2,
            background_method=overrides.background_method or DEFAULT_BACKGROUND_METHOD,
        ),
        combine=CombineSettings("robust_weighted_mean", 8.0, 402, 224, False, False, False),
        telluric=TelluricSettings("IP", False),
        calibrations=calibrations,
        darks=darks,
        standards=standards,
        data=data,
        source_path=source_path,
    )
    return SetupResult(
        control=control,
        notes=tuple(review_notes),
        header_classifications=base_classified,
        observing_order=order,
        observations=observations,
        matching=matching,
        object_rules=overrides.objects,
        background_method_overridden=overrides.background_method is not None,
        night_directory=night_directory,
        raw_directory=raw_path,
        output_path=source_path,
        overrides_path=resolved_overrides_path,
        proposed_overrides=proposed_overrides,
        classifications=classified,
    )


def _apply_setup_overrides(
    frames: tuple[ClassifiedFrame, ...],
    overrides: SetupOverrides,
    review_notes: list[SetupNote],
) -> tuple[ClassifiedFrame, ...]:
    object_rules = {item.object_name: item for item in overrides.objects}
    file_rules = {item.filename: item for item in overrides.files}
    matched_objects: set[str] = set()
    matched_files: set[str] = set()
    object_applications: dict[tuple[str, FrameType], list[str]] = defaultdict(list)
    resolved: list[ClassifiedFrame] = []

    for frame in frames:
        filename = frame.header.path.name
        file_rule = file_rules.get(filename)
        if file_rule is not None:
            matched_files.add(filename)
        owner = f"[files.{json.dumps(filename)}]"
        file_type = file_rule.frametype if file_rule else None
        target = _allows_object_rule(frame.header)
        if file_rule and file_rule.object_name:
            if target or file_type in {FrameType.SCIENCE, FrameType.STANDARD}:
                review_notes.append(
                    _file_note(
                        "override",
                        filename,
                        f"object={file_rule.object_name!r} applied from file override "
                        f"(header OBJECT={frame.header.object_name!r})",
                        rule=owner,
                        field="object",
                    )
                )
                frame = replace(frame, object_override=file_rule.object_name)
            else:
                review_notes.append(
                    _file_note(
                        "unused_override",
                        filename,
                        "file override was not applied because this is not a target "
                        "or standard exposure",
                        rule=owner,
                        field="object",
                    )
                )

        object_rule = object_rules.get(frame.object_name or "") if target else None
        if object_rule is not None:
            matched_objects.add(object_rule.object_name)
        if file_type is not None:
            frametype = file_type
            source = "file override"
            review_notes.append(
                _file_note(
                    "exclusion" if frametype is FrameType.IGNORE else "override",
                    filename,
                    f"frametype={frametype.value} applied from {source}",
                    rule=owner,
                    field="frametype",
                )
            )
        elif object_rule is not None:
            frametype = object_rule.frametype
            source = "object override"
            object_applications[(object_rule.object_name, frametype)].append(filename)
        else:
            resolved.append(frame)
            continue

        excluded_role = None
        if frametype is FrameType.IGNORE:
            excluded_role = _effective_frametype(frame)
            if object_rule and object_rule.frametype in {FrameType.SCIENCE, FrameType.STANDARD}:
                excluded_role = object_rule.frametype
        resolved.append(
            replace(
                frame,
                kind=_raw_kind_from_frametype(frametype, frame.kind),
                frametype_override=frametype,
                frametype_source=source,
                excluded_role=excluded_role,
            )
        )

    for (object_name, frametype), names in sorted(
        object_applications.items(), key=lambda item: (item[0][0].casefold(), item[0][1].value)
    ):
        review_notes.append(
            SetupNote(
                "exclusion" if frametype is FrameType.IGNORE else "override",
                f"{object_name}: frametype={frametype.value} applied from object override "
                f"to {len(names)} exposure(s)",
                tuple(names),
                f"frametype={frametype.value} applied from object override",
                rule=f"[objects.{json.dumps(object_name)}]",
                field="frametype",
            )
        )
    for object_name in sorted(
        set(object_rules).difference(matched_objects), key=lambda v: (v.casefold(), v)
    ):
        review_notes.append(
            SetupNote(
                "unused_override",
                f"{object_name}: object override matched no target exposures",
                rule=f"[objects.{json.dumps(object_name)}]",
            )
        )
    for filename in sorted(
        set(file_rules).difference(matched_files), key=lambda v: (v.casefold(), v)
    ):
        rule = file_rules[filename]
        if rule.comb_id is None and rule.association == AssociationOverride():
            review_notes.append(
                SetupNote(
                    "unused_override",
                    f"{filename}: file override matched no FITS file",
                    rule=f"[files.{json.dumps(filename)}]",
                )
            )
    return tuple(resolved)


def _classification_notes(frames: tuple[ClassifiedFrame, ...]) -> Iterable[SetupNote]:
    roles: dict[str, set[FrameType]] = defaultdict(set)
    labels: dict[str, set[str]] = defaultdict(set)
    files: dict[str, list[str]] = defaultdict(list)
    for frame in frames:
        role = _effective_frametype(frame)
        filename = frame.header.path.name
        if role is None:
            detail = "; ".join(frame.reasons) or "insufficient header evidence"
            yield _file_note(
                "classification",
                filename,
                f"unresolved classification ({detail}), defaults to ignore",
            )
        elif role in {FrameType.SCIENCE, FrameType.STANDARD}:
            if frame.object_name:
                key = identity_key(frame.object_name)
                roles[key].add(role)
                labels[key].add(frame.object_name)
                files[key].append(filename)
            else:
                yield _file_note(
                    "identity",
                    filename,
                    f"{role.value} lacks a target name, set a file object override",
                )

    for key, types in sorted(roles.items()):
        if len(types) > 1:
            label = ", ".join(sorted(labels[key]))
            yield SetupNote(
                "mixed_roles",
                f"{label}: both science and standard roles recorded. Verify individual exposures. "
                "Same-label telluric assignments require explicit review.",
                tuple(files[key]),
            )


def _effective_frametype(frame: ClassifiedFrame) -> FrameType | None:
    if frame.frametype_override is not None:
        return frame.frametype_override
    if frame.kind is RawFrameKind.SCIENCE:
        return FrameType.SCIENCE
    if frame.kind is RawFrameKind.STANDARD:
        return FrameType.STANDARD
    if frame.kind is RawFrameKind.FLAT:
        return FrameType.FLAT
    if frame.kind is RawFrameKind.ARC_ON:
        return FrameType.ARC_ON
    if frame.kind is RawFrameKind.ARC_OFF:
        return FrameType.ARC_OFF
    if frame.kind is RawFrameKind.DARK:
        return FrameType.DARK
    return None


def _raw_kind_from_frametype(frametype: FrameType, fallback: RawFrameKind) -> RawFrameKind:
    """Translate an explicit file-role override into its setup classification."""

    return {
        FrameType.FLAT: RawFrameKind.FLAT,
        FrameType.ARC_ON: RawFrameKind.ARC_ON,
        FrameType.ARC_OFF: RawFrameKind.ARC_OFF,
        FrameType.DARK: RawFrameKind.DARK,
        FrameType.SCIENCE: RawFrameKind.SCIENCE,
        FrameType.STANDARD: RawFrameKind.STANDARD,
    }.get(frametype, fallback)


def _allows_object_rule(header: RawFrameHeader) -> bool:
    """Keep target-wide rules away from calibration exposures and unsupported files."""
    return (
        _casefold(header.instrument) == "ishell spectrograph"
        and _casefold(header.datatype) in {"target", "standard"}
        and all(_casefold(value) in {"target", "standard"} for value in header.additional_datatypes)
        and not _has_calibration_evidence(header)
    )


def _identity_notes(frames: tuple[ClassifiedFrame, ...]) -> Iterable[SetupNote]:
    disagreements: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    for frame in frames:
        header = frame.header
        filename = _filename_fields(header.path.name)
        if filename and header.beam and _casefold(header.beam) != filename["beam"].casefold():
            yield _file_note(
                "metadata",
                header.path.name,
                f"filename beam disagrees with FITS BEAM={header.beam!r}",
            )
        name = frame.object_name
        if not name or _has_expected_calibration_filename_object(frame):
            continue
        if _casefold(header.datatype) != "calibration":
            if frame.object_source == "TCS_OBJ":
                yield _file_note(
                    "metadata", header.path.name, f"missing OBJECT, using TCS_OBJ={name!r}"
                )
            elif (
                header.tcs_object_name
                and _casefold(header.tcs_object_name) != "no_name"
                and identity_key(name) != identity_key(header.tcs_object_name)
            ):
                yield _file_note(
                    "metadata",
                    header.path.name,
                    f"OBJECT={name!r} and TCS_OBJ={header.tcs_object_name!r} "
                    "disagree. Retained OBJECT for review.",
                )
        filename_object = filename["object"] if filename else None
        if filename_object and identity_key(name) != identity_key(filename_object):
            disagreements[(name, frame.object_source, filename_object)].append(header.path.name)

    for (name, source, filename_object), filenames in sorted(disagreements.items()):
        detail = f"filename suggests {filename_object!r}, retained FITS {source}={name!r}"
        yield SetupNote(
            "metadata",
            f"{name}: filename/header object disagreement for {', '.join(filenames)}; {detail}",
            tuple(filenames),
            detail,
        )


def _filename_fields(filename: str) -> re.Match[str] | None:
    return re.fullmatch(
        r"[^.]+\.[^.]+\.\d{6}\.(?P<object>.+)\.\d+\.(?P<beam>[ab])\.(?:fit|fits|fts)",
        filename,
        flags=re.IGNORECASE,
    )


def _has_trusted_dark_signature(header: RawFrameHeader) -> bool:
    """Return whether an iSHELL header has the unambiguous v0.1 dark signature."""

    return (
        _casefold(header.datatype) == "calibration"
        and "dark" in header.path.name.casefold()
        and _casefold(header.slit) == "mirror"
    )


def _has_expected_calibration_filename_object(frame: ClassifiedFrame) -> bool:
    """Return whether a filename/OBJECT difference is normal iSHELL calibration metadata."""

    header = frame.header
    if _has_trusted_dark_signature(header):
        return True
    expected = {
        RawFrameKind.FLAT: ("flat", "qth"),
        RawFrameKind.ARC_ON: ("arc", "thar on"),
        RawFrameKind.ARC_OFF: ("arc", "thar off"),
    }.get(frame.kind)
    if expected is None:
        return False
    filename_marker, expected_object = expected
    return (
        _casefold(header.datatype) == "calibration"
        and filename_marker in header.path.name.casefold()
        and _casefold(header.object_name) == expected_object
    )


def _render_override_suggestions(frames: tuple[ClassifiedFrame, ...]) -> str:
    """Offer editable examples without activating any unreviewed role on rerun."""
    lines = [
        "# Shuck setup overrides. Review the .shuck notes before adding rules.",
        "# Raw FITS headers are never modified.",
        '# Use [objects."name"] only when the same role applies to every target exposure.',
        '# Use [associations."comb_id"] for group assignments and [files."name.fits"]',
        "# for combination membership or per-exposure exceptions. Use IDs from the .shuck tables.",
        "",
        '# Background for all science and standards. The default "spextool" uses fixed windows.',
        '# Uncomment both lines to request detector-measured windows with "on_slit".',
        "# [extraction]",
        '# background_method = "on_slit"',
    ]
    for frame in frames:
        if frame.kind is RawFrameKind.AMBIGUOUS:
            lines.extend(
                (
                    "",
                    f"# [files.{json.dumps(frame.header.path.name, ensure_ascii=False)}]",
                    '# frametype = "<choose a reviewed role>"',
                )
            )
    return "\n".join(lines) + "\n"


def write_control_file(
    control: ControlFile,
    path: str | Path,
    *,
    review_notes: Iterable[str] = (),
    review_required: bool = True,
) -> None:
    """Serialize a control model as a human-editable format-version-1 file."""

    text = render_control_file(control, review_notes=review_notes, review_required=review_required)
    Path(path).write_text(text, encoding="utf-8")


def render_control_file(
    control: ControlFile, *, review_notes: Iterable[str] = (), review_required: bool = True
) -> str:
    """Render a control model using the version-1 INI/table grammar."""

    lines = ["# Generated by shuck setup. Inspect every proposed association before reduction."]
    notes = tuple(review_notes)
    if notes:
        lines.extend(["#", "# REVIEW REQUIRED:" if review_required else "# Setup information"])
        lines.extend(f"# - {note}" for note in notes)
    lines.extend(
        [
            "",
            "[shuck]",
            f"format_version = {control.shuck.format_version}",
            f"raw_path = {control.shuck.raw_path}",
            f"calib_dir = {control.shuck.calib_dir}",
            f"proc_dir = {control.shuck.proc_dir}",
            f"qa_dir = {control.shuck.qa_dir}",
            "",
            "[extraction]",
            f"reduction_mode = {control.extraction.reduction_mode}",
            f"n_apertures = {control.extraction.n_apertures}",
            f"optimal = {_render_bool(control.extraction.optimal)}",
            f"psf_radius = {control.extraction.psf_radius}",
            f"aperture_radius = {control.extraction.aperture_radius}",
            f"background_method = {control.extraction.background_method}",
            f"background_start = {control.extraction.background_start}",
            f"background_width = {control.extraction.background_width}",
            f"background_degree = {control.extraction.background_degree}",
            f"trace_degree = {control.extraction.trace_degree}",
            "",
            "[combine]",
            f"statistic = {control.combine.statistic}",
            f"sigma_clip = {control.combine.sigma_clip}",
            f"J3_scale_order = {control.combine.j3_scale_order}",
            f"Kgas_scale_order = {control.combine.kgas_scale_order}",
            f"shift_spectra = {_render_bool(control.combine.shift_spectra)}",
            f"prune = {_render_bool(control.combine.prune)}",
            f"shape_correction = {_render_bool(control.combine.shape_correction)}",
            "",
            "[telluric]",
            f"method = {control.telluric.method}",
            f"find_shifts = {_render_bool(control.telluric.find_shifts)}",
            "",
        ]
    )
    _render_table(
        lines,
        "calibrations",
        (
            (
                g.calib_id,
                g.mode,
                _render_file_list(g.flat_files),
                _render_file_list(g.arc_on_files),
                _render_file_list(g.arc_off_files),
            )
            for g in control.calibrations
        ),
    )
    _render_table(
        lines,
        "darks",
        ((g.dark_id, g.itime, g.ndr, g.coadds, _render_file_list(g.files)) for g in control.darks),
    )
    _render_table(
        lines,
        "standards",
        ((s.standard_id, s.target, s.bmag, s.vmag, s.rv_kms) for s in control.standards),
    )
    _render_table(
        lines,
        "data",
        (
            (
                f.filename,
                f.frametype.value,
                f.target or "",
                f.mode or "",
                f.beam or "",
                f.calib or "",
                f.dark or "",
                f.comb_id or "",
                f.telluric_group or "",
            )
            for f in control.data
        ),
    )
    return "\n".join(lines).rstrip() + "\n"


def validate_control_file(control: ControlFile) -> ValidationReport:
    """Run fatal and advisory preflight checks without performing reduction."""

    diagnostics: list[Diagnostic] = []
    error = _diagnostic_adder(diagnostics, Severity.ERROR)
    warning = _diagnostic_adder(diagnostics, Severity.WARNING)
    _validate_v01_settings(control, error)
    calibration_ids = _index_unique(
        ((group.calib_id, group) for group in control.calibrations),
        "calibration ID",
        error,
    )
    dark_ids = _index_unique(((group.dark_id, group) for group in control.darks), "dark ID", error)
    _index_unique(
        ((standard.standard_id, standard) for standard in control.standards),
        "standard ID",
        error,
    )
    raw_directory = _resolve_raw_directory(control)
    header_cache: dict[str, RawFrameHeader | None] = {}

    def checked_header(reference: FileReference, owner: str) -> RawFrameHeader | None:
        if isinstance(reference, Placeholder):
            error("placeholder", f"{owner} contains unresolved placeholder {reference}")
            return None
        if reference in header_cache:
            return header_cache[reference]
        path = raw_directory / reference
        if not path.is_file():
            error("missing-file", f"{owner} references missing file {path}")
            header_cache[reference] = None
            return None
        try:
            header = read_fits_header(path)
        except (OSError, ValueError) as exception:
            error("invalid-fits", f"Could not read {owner} file {path}: {exception}")
            header = None
        header_cache[reference] = header
        return header

    for group in control.calibrations:
        mode = _canonical_mode(group.mode)
        if mode is None:
            error(
                "unsupported-mode",
                f"Calibration {group.calib_id} uses unsupported mode {group.mode!r}",
            )
        if not group.flat_files:
            error("missing-assignment", f"Calibration {group.calib_id} has no flat files")
        if not group.arc_on_files:
            error("missing-assignment", f"Calibration {group.calib_id} has no arc-on files")
        if not group.arc_off_files:
            error("missing-assignment", f"Calibration {group.calib_id} has no arc-off files")
        roles = (
            (RawFrameKind.FLAT, group.flat_files),
            (RawFrameKind.ARC_ON, group.arc_on_files),
            (RawFrameKind.ARC_OFF, group.arc_off_files),
        )
        for role, references in roles:
            for reference in references:
                header = checked_header(reference, f"calibration {group.calib_id} {role.value}")
                if header is None:
                    continue
                if mode is not None and _canonical_mode(header.mode) != mode:
                    error(
                        "incompatible-calibration",
                        f"Calibration {group.calib_id} ({mode}) assigns {header.path.name} "
                        f"with header mode {header.mode!r} as {role.value}",
                    )
                classified_role = classify_raw_frame(header).kind
                if classified_role is not role:
                    error(
                        "incompatible-calibration",
                        f"Calibration {group.calib_id} assigns {header.path.name} as "
                        f"{role.value}, but its headers classify it as {classified_role.value}",
                    )

    for group in control.darks:
        if len(group.files) < SMALL_DARK_GROUP_SIZE:
            warning(
                "small-dark-group",
                f"Dark group {group.dark_id} has only {len(group.files)} frame(s)",
            )
        if not group.files:
            error("missing-assignment", f"Dark group {group.dark_id} has no files")
        for reference in group.files:
            header = checked_header(reference, f"dark group {group.dark_id}")
            if header is None:
                continue
            actual = _detector_configuration(header)
            expected = (group.itime, group.ndr, group.coadds)
            if actual != expected:
                error(
                    "incompatible-dark",
                    f"Dark group {group.dark_id} expects configuration {expected}, but "
                    f"{header.path.name} has {actual}",
                )
            if classify_raw_frame(header).kind is not RawFrameKind.DARK:
                error(
                    "incompatible-dark",
                    f"Dark group {group.dark_id} includes non-dark file {header.path.name}",
                )

    standard_targets = {standard.target: standard for standard in control.standards}
    standard_groups: dict[str, list[DataFrame]] = defaultdict(list)
    for frame in control.data:
        if frame.frametype is FrameType.STANDARD and frame.comb_id:
            standard_groups[frame.comb_id].append(frame)

    for group_id, members in _combination_groups(control.data).items():
        if problem := _combination_group_problem(members):
            error("incompatible-combination", f"Combination group {group_id!r} {problem}")
        if problem := _telluric_group_problem(members):
            error("incompatible-telluric", f"Science combination group {group_id!r} {problem}")

    for index, frame in enumerate(control.data, start=1):
        owner = f"data row {index} ({frame.filename})"
        header = checked_header(frame.filename, owner)
        if frame.frametype in {
            FrameType.FLAT,
            FrameType.ARC_ON,
            FrameType.ARC_OFF,
            FrameType.DARK,
            FrameType.IGNORE,
        }:
            continue
        mode = _canonical_mode(frame.mode)
        if mode is None:
            error("unsupported-mode", f"{owner} uses unsupported mode {frame.mode!r}")
        beam = _casefold(frame.beam)
        if beam not in {"a", "b"}:
            error("invalid-beam", f"{owner} has invalid beam {frame.beam!r}")
        if beam == "b":
            error(
                "unsupported-beam",
                f"{owner} is active but B-beam frames must be ignored in v0.1",
            )
        if not frame.calib or frame.calib not in calibration_ids:
            error(
                "invalid-reference",
                f"{owner} references unknown calibration ID {frame.calib!r}",
            )
        elif mode is not None and _canonical_mode(calibration_ids[frame.calib].mode) != mode:
            error(
                "incompatible-calibration",
                f"{owner} ({mode}) uses calibration {frame.calib} "
                f"({calibration_ids[frame.calib].mode})",
            )
        if beam == "a":
            if not frame.dark or frame.dark not in dark_ids:
                error(
                    "invalid-reference",
                    f"{owner} has no valid assigned dark (got {frame.dark!r})",
                )
            elif header is not None:
                actual = _detector_configuration(header)
                dark = dark_ids[frame.dark]
                expected = (dark.itime, dark.ndr, dark.coadds)
                if actual != expected:
                    error(
                        "incompatible-dark",
                        f"{owner} has detector configuration {actual}, incompatible with "
                        f"dark {frame.dark} configuration {expected}",
                    )
        if not frame.comb_id:
            error("missing-assignment", f"{owner} has no combination ID")
        if frame.frametype is FrameType.STANDARD:
            if not frame.target or frame.target not in standard_targets:
                error(
                    "invalid-reference",
                    f"{owner} target {frame.target!r} has no standards-table identity",
                )
        elif not frame.telluric_group:
            error("unresolved-telluric", f"{owner} has no assigned telluric group")
        elif frame.telluric_group not in standard_groups:
            error(
                "invalid-reference",
                f"{owner} references unknown telluric group {frame.telluric_group!r}",
            )
        else:
            group_modes = {
                _canonical_mode(standard.mode) for standard in standard_groups[frame.telluric_group]
            }
            if mode is not None and group_modes != {mode}:
                error(
                    "incompatible-telluric",
                    f"{owner} ({mode}) uses telluric group {frame.telluric_group} "
                    f"with modes {sorted(str(value) for value in group_modes)}",
                )
        if header is not None:
            if mode is not None and _canonical_mode(header.mode) != mode:
                error(
                    "header-mismatch",
                    f"{owner} mode {mode} disagrees with FITS header {header.mode!r}",
                )
            if frame.beam and _casefold(header.beam) != beam:
                error(
                    "header-mismatch",
                    f"{owner} beam {frame.beam} disagrees with FITS header {header.beam!r}",
                )

    used_telluric_groups = {
        frame.telluric_group
        for frame in control.data
        if frame.frametype is FrameType.SCIENCE and frame.telluric_group is not None
    }
    referenced_targets = {
        frame.target
        for group_name in used_telluric_groups
        for frame in standard_groups.get(group_name, ())
        if frame.target is not None
    }
    for target in sorted(referenced_targets):
        standard = standard_targets.get(target)
        if standard is None:
            continue
        for field_name in ("bmag", "vmag", "rv_kms"):
            value = getattr(standard, field_name)
            if isinstance(value, Placeholder):
                error(
                    "placeholder",
                    f"Standard {standard.standard_id} ({target}) has unresolved "
                    f"{field_name}={value}",
                )
    return ValidationReport(tuple(diagnostics))


def _split_config_and_tables(
    text: str,
) -> tuple[list[str], dict[str, list[tuple[int, str]]]]:
    config_lines: list[str] = []
    tables: dict[str, list[tuple[int, str]]] = {}
    active_table: str | None = None
    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            if active_table is None:
                config_lines.append(raw_line)
            continue
        marker = stripped.casefold().split()
        if len(marker) == 2 and marker[1] == "read":
            name = marker[0]
            if active_table is not None:
                raise ControlFileError(
                    f"Line {line_number}: table {name!r} starts inside {active_table!r}"
                )
            if name not in TABLE_COLUMNS:
                raise ControlFileError(f"Line {line_number}: unknown table {name!r}")
            if name in tables:
                raise ControlFileError(f"Line {line_number}: duplicate table {name!r}")
            active_table = name
            tables[name] = []
            continue
        if len(marker) == 2 and marker[1] == "end":
            name = marker[0]
            if active_table != name:
                raise ControlFileError(
                    f"Line {line_number}: unexpected end marker for table {name!r}"
                )
            active_table = None
            continue
        if active_table is not None:
            tables[active_table].append((line_number, stripped))
        else:
            config_lines.append(raw_line)
    if active_table is not None:
        raise ControlFileError(f"Unterminated table {active_table!r}")
    missing = set(TABLE_COLUMNS).difference(tables)
    if missing:
        raise ControlFileError(f"Missing required table(s): {', '.join(sorted(missing))}")
    return config_lines, tables


def _parse_table(name: str, lines: list[tuple[int, str]]) -> list[dict[str, str]]:
    if not lines:
        raise ControlFileError(f"Table {name!r} is missing its header row")
    header_line, header_text = lines[0]
    header = tuple(cell.strip() for cell in header_text.split("|"))
    expected = TABLE_COLUMNS[name]
    if header != expected:
        raise ControlFileError(
            f"Line {header_line}: table {name!r} columns are {header!r}; expected {expected!r}"
        )
    rows: list[dict[str, str]] = []
    for line_number, line in lines[1:]:
        cells = tuple(cell.strip() for cell in line.split("|"))
        if len(cells) != len(expected):
            raise ControlFileError(
                f"Line {line_number}: table {name!r} has {len(cells)} fields; "
                f"expected {len(expected)}"
            )
        rows.append(dict(zip(expected, cells, strict=True)))
    return rows


def _parse_calibration(row: Mapping[str, str]) -> CalibrationGroup:
    return CalibrationGroup(
        calib_id=_required_cell(row, "calib_id", "calibrations"),
        mode=_required_cell(row, "mode", "calibrations"),
        flat_files=_parse_file_list(row["flat_files"]),
        arc_on_files=_parse_file_list(row["arc_on_files"]),
        arc_off_files=_parse_file_list(row["arc_off_files"]),
    )


def _parse_dark(row: Mapping[str, str]) -> DarkGroup:
    dark_id = _required_cell(row, "dark_id", "darks")
    return DarkGroup(
        dark_id=dark_id,
        itime=_parse_float(row["itime"], f"dark {dark_id} itime"),
        ndr=_parse_int(row["ndr"], f"dark {dark_id} ndr"),
        coadds=_parse_int(row["coadds"], f"dark {dark_id} coadds"),
        files=_parse_file_list(row["files"]),
    )


def _parse_standard(row: Mapping[str, str]) -> Standard:
    standard_id = _required_cell(row, "standard_id", "standards")
    return Standard(
        standard_id=standard_id,
        target=_required_cell(row, "target", "standards"),
        bmag=_parse_numeric_or_placeholder(row["bmag"], f"standard {standard_id} bmag"),
        vmag=_parse_numeric_or_placeholder(row["vmag"], f"standard {standard_id} vmag"),
        rv_kms=_parse_numeric_or_placeholder(row["rv_kms"], f"standard {standard_id} rv_kms"),
    )


def _parse_data_frame(row: Mapping[str, str]) -> DataFrame:
    filename = _parse_reference(_required_cell(row, "filename", "data"))
    try:
        frametype = FrameType(row["frametype"].casefold())
    except ValueError as exception:
        raise ControlFileError(
            f"Data file {filename} has invalid frametype {row['frametype']!r}"
        ) from exception
    return DataFrame(
        filename=filename,
        frametype=frametype,
        target=row["target"] or None,
        mode=row["mode"] or None,
        beam=row["beam"] or None,
        calib=row["calib"] or None,
        dark=row["dark"] or None,
        comb_id=row["comb_id"] or None,
        telluric_group=row["telluric_group"] or None,
    )


def _build_calibration_groups(
    frames: tuple[ClassifiedFrame, ...], review_notes: list[SetupNote]
) -> tuple[tuple[CalibrationGroup, ...], dict[str, float]]:
    calibration_kinds = {RawFrameKind.FLAT, RawFrameKind.ARC_ON, RawFrameKind.ARC_OFF}
    candidates: list[tuple[str, dict[RawFrameKind, list[str]], float]] = []
    current: list[tuple[int, ClassifiedFrame]] = []
    use_observation_time = all(frame.header.mjd_obs is not None for frame in frames)

    def finish_current() -> None:
        if not current:
            return
        mode = _canonical_mode(current[0][1].header.mode)
        assert mode is not None
        roles: dict[RawFrameKind, list[str]] = defaultdict(list)
        for _, member in current:
            roles[member.kind].append(member.header.path.name)
        missing = [
            label
            for kind, label in (
                (RawFrameKind.FLAT, "flats"),
                (RawFrameKind.ARC_ON, "arc-on files"),
                (RawFrameKind.ARC_OFF, "arc-off files"),
            )
            if not roles[kind]
        ]
        if missing:
            names = ", ".join(member.header.path.name for _, member in current)
            detail = f"is incomplete (missing {', '.join(missing)}) and was not grouped"
            review_notes.append(
                SetupNote(
                    "incomplete_calibration",
                    f"{mode} calibration sequence [{names}] {detail}",
                    tuple(member.header.path.name for _, member in current),
                    f"{mode} calibration sequence {detail}",
                )
            )
        else:
            if use_observation_time:
                sequence_time = sum(
                    member.header.mjd_obs
                    for _, member in current
                    if member.header.mjd_obs is not None
                ) / len(current)
            else:
                sequence_time = (current[0][0] + current[-1][0]) / 2
            candidates.append((mode, roles, sequence_time))
        current.clear()

    for position, frame in enumerate(frames):
        mode = _canonical_mode(frame.header.mode)
        if frame.kind not in calibration_kinds or mode is None:
            finish_current()
            if frame.kind in calibration_kinds:
                review_notes.append(
                    _file_note(
                        "incomplete_calibration",
                        frame.header.path.name,
                        f"calibration has unsupported or missing mode {frame.header.mode!r}",
                    )
                )
            continue
        if current:
            current_mode = _canonical_mode(current[0][1].header.mode)
            current_has_arcs = any(
                member.kind in {RawFrameKind.ARC_ON, RawFrameKind.ARC_OFF} for _, member in current
            )
            if mode != current_mode or (frame.kind is RawFrameKind.FLAT and current_has_arcs):
                finish_current()
        current.append((position, frame))
    finish_current()

    groups: list[CalibrationGroup] = []
    positions: dict[str, float] = {}
    for number, (mode, roles, position) in enumerate(candidates, start=1):
        calibration_id = f"C{number:02d}"
        groups.append(
            CalibrationGroup(
                calib_id=calibration_id,
                mode=mode,
                flat_files=tuple(roles[RawFrameKind.FLAT]),
                arc_on_files=tuple(roles[RawFrameKind.ARC_ON]),
                arc_off_files=tuple(roles[RawFrameKind.ARC_OFF]),
            )
        )
        positions[calibration_id] = position
    return tuple(groups), positions


def _build_dark_groups(
    frames: tuple[ClassifiedFrame, ...], review_notes: list[SetupNote]
) -> tuple[DarkGroup, ...]:
    grouped: dict[tuple[float, int, int], list[str]] = defaultdict(list)
    for frame in frames:
        if frame.kind is not RawFrameKind.DARK:
            continue
        configuration = _detector_configuration(frame.header)
        if None in configuration:
            review_notes.append(
                _file_note(
                    "incomplete_dark",
                    frame.header.path.name,
                    "dark lacks ITIME, NDR, or CO_ADDS and was not grouped",
                )
            )
            continue
        valid_configuration = (configuration[0], configuration[1], configuration[2])
        assert all(value is not None for value in valid_configuration)
        key = (
            float(valid_configuration[0]),
            int(valid_configuration[1]),
            int(valid_configuration[2]),
        )
        grouped[key].append(frame.header.path.name)

    darks: list[DarkGroup] = []
    for number, (configuration, files) in enumerate(sorted(grouped.items()), start=1):
        itime, ndr, coadds = configuration
        dark_id = f"D{number:02d}"
        darks.append(DarkGroup(dark_id, itime, ndr, coadds, tuple(files)))
    return tuple(darks)


def _build_standards(
    frames: tuple[ClassifiedFrame, ...], overrides: SetupOverrides
) -> tuple[Standard, ...]:
    targets = sorted(
        {
            frame.object_name
            for frame in frames
            if _effective_frametype(frame) is FrameType.STANDARD and frame.object_name
        },
        key=lambda target: (target.casefold(), target),
    )
    used_ids: set[str] = set()
    override_by_target = {item.object_name: item for item in overrides.objects}
    standards: list[Standard] = []
    for target in targets:
        standard_id = _unique_identifier(_identifier(target), used_ids)
        used_ids.add(standard_id)
        override = override_by_target.get(target)
        standards.append(
            Standard(
                standard_id,
                target,
                (
                    override.bmag
                    if override is not None and override.bmag is not None
                    else Placeholder("enter B magnitude")
                ),
                (
                    override.vmag
                    if override is not None and override.vmag is not None
                    else Placeholder("enter V magnitude")
                ),
                (
                    override.rv_kms
                    if override is not None and override.rv_kms is not None
                    else Placeholder("enter verified radial velocity in km/s")
                ),
            )
        )
    return tuple(standards)


def _build_target_ids(
    base_frames: tuple[ClassifiedFrame, ...], resolved_frames: tuple[ClassifiedFrame, ...]
) -> dict[str, str]:
    # Allocate the usual IDs for classified header targets first, then reserve other raw
    # target identities before adding corrected names. A file rule must not transfer an
    # automatic ID from one raw target identity to another.
    target_kinds = {RawFrameKind.SCIENCE, RawFrameKind.STANDARD}
    target_sets = (
        {frame.object_name for frame in base_frames if frame.kind in target_kinds},
        {frame.object_name for frame in base_frames if _allows_object_rule(frame.header)},
        {frame.object_name for frame in resolved_frames if frame.kind in target_kinds},
    )
    target_ids: dict[str, str] = {}
    used_ids: set[str] = set()
    for targets in target_sets:
        unassigned = (name for name in targets if name and name not in target_ids)
        for target in sorted(unassigned, key=lambda name: (name.casefold(), name)):
            identifier = _unique_identifier(_identifier(target), used_ids)
            target_ids[target] = identifier
            used_ids.add(identifier)
    return target_ids


def _build_data_rows(
    frames: tuple[ClassifiedFrame, ...],
    target_ids: Mapping[str, str],
    review_notes: list[SetupNote],
) -> tuple[DataFrame, ...]:
    rows: list[DataFrame] = []
    for frame in frames:
        header = frame.header
        mode = _canonical_mode(header.mode) or header.mode
        beam = header.beam.upper() if header.beam else None
        frametype = _effective_frametype(frame) or FrameType.IGNORE
        if frametype in {FrameType.SCIENCE, FrameType.STANDARD} and beam != "A":
            if beam == "B":
                review_notes.append(
                    _file_note(
                        "b_beam", header.path.name, f"B-beam {frametype.value} defaults to ignore"
                    )
                )
            else:
                review_notes.append(
                    _file_note(
                        "invalid_beam",
                        header.path.name,
                        f"missing or invalid BEAM={header.beam!r}; defaults to ignore",
                    )
                )
            frametype = FrameType.IGNORE

        active = frametype in {FrameType.SCIENCE, FrameType.STANDARD}
        target = frame.object_name if active or frametype is FrameType.IGNORE else None
        comb_id = (
            f"{target_ids[target]}_{_identifier(mode)}" if active and target and mode else None
        )
        rows.append(
            DataFrame(header.path.name, frametype, target, mode, beam, None, None, comb_id, None)
        )

    return tuple(rows)


def _combination_groups(rows: Iterable[DataFrame]) -> dict[str, list[DataFrame]]:
    groups: dict[str, list[DataFrame]] = defaultdict(list)
    for row in rows:
        if row.frametype in {FrameType.SCIENCE, FrameType.STANDARD} and row.comb_id:
            groups[row.comb_id].append(row)
    return groups


def _combination_group_problem(members: list[DataFrame]) -> str | None:
    for field, label in (("frametype", "role"), ("target", "target"), ("mode", "mode")):
        values = {getattr(member, field) for member in members}
        if len(values) != 1 or None in values:
            return f"requires one {label}; found {', '.join(sorted(map(str, values)))}"
    return None


def _apply_combination_overrides(
    rows: tuple[DataFrame, ...],
    file_rules: Mapping[str, FileOverride],
    review_notes: list[SetupNote],
) -> tuple[DataFrame, ...]:
    by_filename = {row.filename: row for row in rows}
    automatic_groups = _combination_groups(rows)
    replaced: dict[str, DataFrame] = {}
    for filename, rule in file_rules.items():
        if rule.comb_id is None and rule.association == AssociationOverride():
            continue
        row = by_filename.get(filename)
        if row is None:
            raise ControlFileError(f"[files.{json.dumps(filename)}] matched no FITS file")
        if row.frametype not in {FrameType.SCIENCE, FrameType.STANDARD}:
            raise ControlFileError(
                f"[files.{json.dumps(filename)}] has combination or association fields, "
                f"but {filename} is {row.frametype.value} after classification and beam filtering; "
                "these fields require an active science or standard A exposure"
            )
        if row.target is None or _canonical_mode(row.mode) is None:
            raise ControlFileError(
                f"[files.{json.dumps(filename)}] requires a resolved target and a supported "
                f"mode (got target={row.target!r}, mode={row.mode!r})"
            )
        if rule.comb_id is not None:
            if reserved := automatic_groups.get(rule.comb_id):
                if problem := _combination_group_problem([*reserved, row]):
                    raise ControlFileError(
                        f"[files.{json.dumps(filename)}] comb_id={rule.comb_id!r} conflicts "
                        f"with its automatic group, which {problem}. Use a distinct comb_id."
                    )
            replaced[filename] = replace(row, comb_id=rule.comb_id)
            review_notes.append(
                _file_note(
                    "override",
                    filename,
                    f"comb_id={rule.comb_id} applied from file override "
                    f"(automatic comb_id={row.comb_id})",
                    rule=f"[files.{json.dumps(filename)}]",
                    field="comb_id",
                )
            )

    result = tuple(replaced.get(row.filename, row) for row in rows)
    # Preserve IDs when file rules already separate the roles. Only split a
    # remaining automatic collision, never repair an incompatible explicit group.
    standard_ids = {
        row.comb_id
        for row in result
        if row.frametype is FrameType.STANDARD and row.filename not in replaced
    }
    result = tuple(
        replace(row, comb_id=f"{row.comb_id}_science")
        if row.frametype is FrameType.SCIENCE
        and row.comb_id
        and row.comb_id in standard_ids
        and row.filename not in replaced
        else row
        for row in result
    )
    if replaced:
        groups = _combination_groups(result)
        ids_by_case: dict[str, set[str]] = defaultdict(set)
        for group_id in groups:
            ids_by_case[group_id.casefold()].add(group_id)
        for group_id in sorted({row.comb_id for row in replaced.values() if row.comb_id}):
            if problem := _combination_group_problem(groups[group_id]):
                raise ControlFileError(
                    f"Combination group {group_id!r} {problem}. "
                    "Use distinct file-level comb_id values."
                )
            if len(ids_by_case[group_id.casefold()]) > 1:
                conflicts = ", ".join(sorted(ids_by_case[group_id.casefold()]))
                raise ControlFileError(
                    f"Combination IDs {conflicts} differ only in case. Use distinct comb_id values."
                )
    return result


def _apply_associations(
    rows: tuple[DataFrame, ...],
    matching: Matching,
    file_rules: Mapping[str, FileOverride],
    base_frames: tuple[ClassifiedFrame, ...],
    calibrations: tuple[CalibrationGroup, ...],
    calibration_positions: Mapping[str, float],
    darks: tuple[DarkGroup, ...],
    overrides: SetupOverrides,
    review_notes: list[SetupNote],
) -> tuple[DataFrame, ...]:
    groups = _combination_groups(rows)
    headers = {frame.header.path.name: frame.header for frame in base_frames}
    assigned = _explicit_associations(
        groups, overrides, file_rules, calibrations, darks, base_frames, review_notes
    )
    dark_by_config = {(group.itime, group.ndr, group.coadds): group.dark_id for group in darks}
    use_observation_time = all(header.mjd_obs is not None for header in headers.values())
    resolved: list[DataFrame] = []
    for position, row in enumerate(rows):
        if row.frametype not in {FrameType.SCIENCE, FrameType.STANDARD}:
            resolved.append(row)
            continue
        header = headers[row.filename]
        mode = _canonical_mode(row.mode)
        explicit = assigned.get(row.filename, AssociationOverride())

        calib = explicit.calib
        if calib is None:
            frame_time = header.mjd_obs if use_observation_time else float(position)
            assert frame_time is not None
            nearest = _nearest_calibrations(mode, frame_time, calibrations, calibration_positions)
            if len(nearest) == 1:
                calib = nearest[0]
            elif nearest:
                review_notes.append(
                    _file_note(
                        "calibration",
                        row.filename,
                        f"equally near compatible calibrations {', '.join(nearest)}; "
                        "association left unresolved",
                        candidates=tuple(nearest),
                    )
                )
            else:
                review_notes.append(
                    _file_note(
                        "calibration", row.filename, "no unique compatible calibration was proposed"
                    )
                )

        dark = explicit.dark or dark_by_config.get(_detector_configuration(header))
        if dark is None:
            review_notes.append(
                _file_note(
                    "dark", row.filename, "no exact ITIME/NDR/CO_ADDS dark match was proposed"
                )
            )

        telluric_group = explicit.telluric_group
        if row.frametype is FrameType.SCIENCE and row.comb_id:
            ranking = matching.rankings[row.comb_id]
            if problem := ranking["ineligible"].get(telluric_group):
                raise ControlFileError(
                    f"{row.filename} telluric_group={telluric_group!r} incompatible "
                    f"with {row.comb_id}: {problem}"
                )
            telluric_group = telluric_group or ranking["automatic"]
            if not telluric_group:
                candidates = tuple(sorted(c["comb_id"] for c in ranking["candidates"]))
                detail = ", ".join(ranking["review_reasons"])
                if top := ranking["recommendation"]:
                    detail = f"consider {top} ({detail})"
                review_notes.append(
                    SetupNote(
                        "telluric",
                        f"{row.filename} ({row.comb_id}): telluric association is "
                        f"unresolved. {detail}",
                        (row.filename,),
                        detail,
                        candidates=candidates,
                    )
                )
        if row.comb_id is None:
            if row.frametype is FrameType.SCIENCE:
                review_notes.append(
                    _file_note(
                        "telluric", row.filename, "resolve the science group before matching"
                    )
                )
            review_notes.append(
                _file_note("combination", row.filename, "no combination ID could be proposed")
            )
        resolved.append(replace(row, calib=calib, dark=dark, telluric_group=telluric_group))

    for group_id, members in _combination_groups(resolved).items():
        if problem := _telluric_group_problem(members):
            raise ControlFileError(f"Science combination group {group_id!r} {problem}")
        if problem := _combination_group_problem(members):
            review_notes.append(
                SetupNote(
                    "combination",
                    f"Combination group {group_id!r} {problem}",
                    tuple(row.filename for row in members),
                )
            )
    return tuple(resolved)


def _nearest_calibrations(
    mode: str | None,
    frame_time: float,
    groups: tuple[CalibrationGroup, ...],
    positions: Mapping[str, float],
) -> list[str]:
    distances = {
        group.calib_id: abs(frame_time - positions[group.calib_id])
        for group in groups
        if group.mode == mode
    }
    minimum = min(distances.values(), default=None)
    return [group_id for group_id, distance in distances.items() if distance == minimum]


def _explicit_associations(
    groups: Mapping[str, list[DataFrame]],
    overrides: SetupOverrides,
    file_rules: Mapping[str, FileOverride],
    calibrations: tuple[CalibrationGroup, ...],
    darks: tuple[DarkGroup, ...],
    base_frames: tuple[ClassifiedFrame, ...],
    review_notes: list[SetupNote],
) -> dict[str, AssociationOverride]:
    group_rules = dict(overrides.associations)
    if not group_rules and all(
        rule.association == AssociationOverride() for rule in file_rules.values()
    ):
        return {}

    calibrations_by_id = {group.calib_id: group for group in calibrations}
    darks_by_id = {group.dark_id: group for group in darks}
    frames = {frame.header.path.name: frame for frame in base_frames}
    standard_groups = {
        group_id: members
        for group_id, members in groups.items()
        if any(row.frametype is FrameType.STANDARD for row in members)
    }
    catalog = {"calib": calibrations_by_id, "dark": darks_by_id, "telluric_group": standard_groups}

    for group_id, rule in group_rules.items():
        owner = f"[associations.{json.dumps(group_id)}]"
        if group_id not in groups:
            choices = ", ".join(sorted(groups)) or "(none)"
            raise ControlFileError(
                f"{owner} matched no final combination group. Available comb_id values: {choices}. "
                "Check classification and file-level comb_id rules."
            )
        members = groups[group_id]
        if problem := _combination_group_problem(members):
            raise ControlFileError(f"{owner} matches a group that {problem}")
        if _canonical_mode(members[0].mode) is None:
            raise ControlFileError(
                f"{owner} matches a group with unsupported mode {members[0].mode!r}"
            )
        for field in ASSOCIATION_FIELDS:
            if value := getattr(rule, field):
                _check_association_reference(field, value, owner, members[0], catalog, frames)

    result: dict[str, AssociationOverride] = {}
    for group_id, members in groups.items():
        group_rule = group_rules.get(group_id, AssociationOverride())
        group_owner = f"[associations.{json.dumps(group_id)}]"
        applied_group_fields: set[str] = set()
        for row in members:
            rule = file_rules.get(row.filename)
            file_fields = rule.association if rule else AssociationOverride()
            file_owner = f"[files.{json.dumps(row.filename)}]"
            values: dict[str, str] = {}
            for field in ASSOCIATION_FIELDS:
                if value := getattr(file_fields, field):
                    _check_association_reference(field, value, file_owner, row, catalog, frames)
                    owner = file_owner
                    source = f"file override {owner}"
                elif value := getattr(group_rule, field):
                    applied_group_fields.add(field)
                    owner = group_owner
                    source = f"group override {owner}"
                else:
                    continue
                if field == "dark":
                    group = darks_by_id[value]
                    expected = (group.itime, group.ndr, group.coadds)
                    actual = _detector_configuration(frames[row.filename].header)
                    if actual != expected:
                        raise ControlFileError(
                            f"{source} dark={value!r} has ITIME/NDR/CO_ADDS {expected}, "
                            f"incompatible with {row.filename} {actual}"
                        )
                values[field] = value
                review_notes.append(
                    _file_note(
                        "override",
                        row.filename,
                        f"{field}={value} applied from {source}",
                        rule=owner,
                        field=field,
                    )
                )
            if values:
                result[row.filename] = AssociationOverride(**values)
        for field in ASSOCIATION_FIELDS:
            if getattr(group_rule, field) and field not in applied_group_fields:
                review_notes.append(
                    SetupNote(
                        "superseded",
                        f"{group_owner}: {field} superseded by file overrides for all members",
                        tuple(row.filename for row in members),
                        rule=group_owner,
                        field=field,
                    )
                )
    return result


def _check_association_reference(
    field: str,
    value: str,
    owner: str,
    row: DataFrame,
    catalog: Mapping[str, Mapping[str, CalibrationGroup | DarkGroup | list[DataFrame]]],
    frames: Mapping[str, ClassifiedFrame],
) -> None:
    choices = catalog[field]
    if value not in choices:
        available = ", ".join(sorted(choices)) or "(none)"
        raise ControlFileError(
            f"{owner}: unknown {field} ID {value!r}. Available {field} IDs: {available}"
        )

    reference = choices[value]
    label = f"{owner} {field}={value!r}"
    mode = _canonical_mode(row.mode)
    if isinstance(reference, CalibrationGroup):
        if mode != reference.mode:
            raise ControlFileError(
                f"{label} uses mode {reference.mode}, incompatible with {row.filename} ({row.mode})"
            )
        inputs = (
            (RawFrameKind.FLAT, reference.flat_files),
            (RawFrameKind.ARC_ON, reference.arc_on_files),
            (RawFrameKind.ARC_OFF, reference.arc_off_files),
        )
    elif isinstance(reference, DarkGroup):
        inputs = ((RawFrameKind.DARK, reference.files),)
    else:
        if row.frametype is not FrameType.SCIENCE:
            raise ControlFileError(f"{label} requires a science exposure (got {row.filename})")
        if problem := _combination_group_problem(reference):
            raise ControlFileError(f"{label} references a standard group that {problem}")
        if mode != _canonical_mode(reference[0].mode):
            raise ControlFileError(
                f"{label} uses mode {reference[0].mode}, incompatible with "
                f"{row.filename} ({row.mode})"
            )
        return

    for role, filenames in inputs:
        for filename in filenames:
            if (actual := frames[filename].kind) is not role:
                raise ControlFileError(
                    f"{label} includes {filename} as {role.value}, but its headers classify it "
                    f"as {actual.value}; select a compatible {field} ID"
                )


def _telluric_group_problem(members: list[DataFrame]) -> str | None:
    tellurics = {
        member.telluric_group
        for member in members
        if member.frametype is FrameType.SCIENCE and member.telluric_group
    }
    if len(tellurics) > 1:
        return (
            f"has multiple telluric groups ({', '.join(sorted(tellurics))}). "
            "Assign one standard group to all science members or use file-level comb_id to split."
        )
    return None


def _validate_v01_settings(control: ControlFile, error: Callable[[str, str], None]) -> None:
    if control.extraction.background_method not in SUPPORTED_BACKGROUND_METHODS:
        error("unsupported-setting", "extraction.background_method must be spextool or on_slit")
    expected = (
        (control.extraction.reduction_mode, "A-Sky/Dark", "extraction.reduction_mode"),
        (control.extraction.n_apertures, 1, "extraction.n_apertures"),
        (control.extraction.optimal, True, "extraction.optimal"),
        (control.combine.statistic, "robust_weighted_mean", "combine.statistic"),
        (control.combine.j3_scale_order, 402, "combine.J3_scale_order"),
        (control.combine.kgas_scale_order, 224, "combine.Kgas_scale_order"),
        (control.combine.shift_spectra, False, "combine.shift_spectra"),
        (control.combine.prune, False, "combine.prune"),
        (control.combine.shape_correction, False, "combine.shape_correction"),
        (control.telluric.method, "IP", "telluric.method"),
        (control.telluric.find_shifts, False, "telluric.find_shifts"),
    )
    for actual, wanted, name in expected:
        if actual != wanted:
            error("unsupported-setting", f"{name}={actual!r}; v0.1 requires {wanted!r}")


def _diagnostic_adder(
    diagnostics: list[Diagnostic], severity: Severity
) -> Callable[[str, str], None]:
    def add(code: str, message: str) -> None:
        diagnostics.append(Diagnostic(severity, code, message))

    return add


def _index_unique(
    items: Iterable[tuple[str, object]],
    label: str,
    error: Callable[[str, str], None],
) -> dict[str, object]:
    indexed: dict[str, object] = {}
    for identifier, item in items:
        if identifier in indexed:
            error("duplicate-id", f"Duplicate {label} {identifier!r}")
        else:
            indexed[identifier] = item
    return indexed


def _resolve_raw_directory(control: ControlFile) -> Path:
    if control.shuck.raw_path.is_absolute():
        return control.shuck.raw_path
    base = control.source_path.parent if control.source_path is not None else Path.cwd()
    return base / control.shuck.raw_path


def _detector_configuration(
    header: RawFrameHeader,
) -> tuple[float | None, int | None, int | None]:
    return header.itime, header.ndr, header.coadds


def _canonical_mode(value: str | None) -> str | None:
    return {"j3": "J3", "kgas": "Kgas"}.get(_casefold(value))


def _state_is(value: str | None, expected: str) -> bool:
    return _casefold(value) == expected.casefold()


def _casefold(value: str | None) -> str:
    return value.strip().casefold() if value else ""


def _contains_word(value: str, word: str) -> bool:
    return re.search(rf"(?<![a-z0-9]){re.escape(word)}(?![a-z0-9])", value) is not None


def _identifier(value: str) -> str:
    identifier = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_")
    return identifier or "UNNAMED"


def _unique_identifier(identifier: str, used: set[str]) -> str:
    if identifier not in used:
        return identifier
    number = 2
    while f"{identifier}_{number}" in used:
        number += 1
    return f"{identifier}_{number}"


def _render_table(lines: list[str], name: str, rows: Iterable[Iterable[object]]) -> None:
    rendered_rows = [TABLE_COLUMNS[name]]
    rendered_rows.extend(tuple(str(value) for value in row) for row in rows)
    widths = tuple(
        max(len(row[column]) for row in rendered_rows) for column in range(len(TABLE_COLUMNS[name]))
    )

    lines.append(f"{name} read")
    for row in rendered_rows:
        padded = tuple(value.ljust(width) for value, width in zip(row, widths, strict=True))
        lines.append(" | ".join(padded))
    lines.extend((f"{name} end", ""))


def _render_bool(value: bool) -> str:
    return "true" if value else "false"


def _render_file_list(references: Iterable[FileReference]) -> str:
    return ",".join(str(reference) for reference in references)


def _override_table(document: Mapping[str, object], name: str) -> dict[str, Mapping[str, object]]:
    value = document.get(name, {})
    if not isinstance(value, Mapping):
        raise ControlFileError(f"Override section {name!r} must be a table")
    table: dict[str, Mapping[str, object]] = {}
    for identifier, fields in value.items():
        if not isinstance(identifier, str) or not identifier.strip():
            raise ControlFileError(f"Override section {name!r} has a blank or invalid key")
        if not isinstance(fields, Mapping):
            raise ControlFileError(f"Override {name}.{identifier!r} must be a table")
        table[identifier] = fields
    return table


def _reject_override_fields(values: Mapping[str, object], allowed: set[str], owner: str) -> None:
    unknown = set(values).difference(allowed)
    if unknown:
        names = ", ".join(sorted(unknown))
        raise ControlFileError(f"Unknown field(s) for override {owner}: {names}")


def _require_override_id(value: object, field: str, owner: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", value):
        raise ControlFileError(
            f"Override {owner} {field} must be an ID using ASCII letters, digits, "
            "underscores or hyphens, starting with a letter or digit"
        )
    return value


def _optional_override_id(values: Mapping[str, object], field: str, owner: str) -> str | None:
    return _require_override_id(values[field], field, owner) if field in values else None


def _parse_association_override(values: Mapping[str, object], owner: str) -> AssociationOverride:
    return AssociationOverride(
        **{field: _optional_override_id(values, field, owner) for field in ASSOCIATION_FIELDS}
    )


def _override_frametype(values: Mapping[str, object], owner: str) -> FrameType:
    value = values.get("frametype")
    if not isinstance(value, str):
        raise ControlFileError(f"Override {owner} must define frametype as a string")
    try:
        return FrameType(value.casefold())
    except ValueError as error:
        choices = ", ".join(item.value for item in FrameType)
        raise ControlFileError(
            f"Override {owner} has invalid frametype {value!r}; expected one of {choices}"
        ) from error


def _optional_override_float(values: Mapping[str, object], field: str, owner: str) -> float | None:
    value = values.get(field)
    if value is None:
        return None
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ControlFileError(f"Override {owner} field {field} must be a number")
    result = float(value)
    if not math.isfinite(result):
        raise ControlFileError(f"Override {owner} field {field} must be finite")
    return result


def _require_sections(parser: configparser.ConfigParser, names: Iterable[str]) -> None:
    missing = [name for name in names if not parser.has_section(name)]
    if missing:
        raise ControlFileError(f"Missing required section(s): {', '.join(missing)}")


def _config_string(parser: configparser.ConfigParser, section: str, option: str) -> str:
    try:
        value = parser.get(section, option).strip()
    except (configparser.NoOptionError, configparser.NoSectionError) as exception:
        raise ControlFileError(f"Missing required setting [{section}] {option}") from exception
    if not value:
        raise ControlFileError(f"Setting [{section}] {option} may not be blank")
    return value


def _config_int(parser: configparser.ConfigParser, section: str, option: str) -> int:
    return _parse_int(_config_string(parser, section, option), f"[{section}] {option}")


def _config_float(parser: configparser.ConfigParser, section: str, option: str) -> float:
    return _parse_float(_config_string(parser, section, option), f"[{section}] {option}")


def _config_bool(parser: configparser.ConfigParser, section: str, option: str) -> bool:
    value = _config_string(parser, section, option).casefold()
    if value == "true":
        return True
    if value == "false":
        return False
    raise ControlFileError(f"[{section}] {option} must be true or false, got {value!r}")


def _required_cell(row: Mapping[str, str], name: str, table: str) -> str:
    value = row[name]
    if not value:
        raise ControlFileError(f"Table {table!r} has a blank required field {name!r}")
    return value


def _parse_int(value: str, label: str) -> int:
    try:
        return int(value)
    except ValueError as exception:
        raise ControlFileError(f"{label} must be an integer, got {value!r}") from exception


def _parse_float(value: str, label: str) -> float:
    try:
        return float(value)
    except ValueError as exception:
        raise ControlFileError(f"{label} must be a number, got {value!r}") from exception


def _placeholder(value: str) -> Placeholder | None:
    stripped = value.strip()
    if stripped.startswith("<") and stripped.endswith(">") and len(stripped) > 2:
        return Placeholder(stripped[1:-1])
    return None


def _parse_reference(value: str) -> FileReference:
    return _placeholder(value) or value


def _parse_numeric_or_placeholder(value: str, label: str) -> NumericValue:
    placeholder = _placeholder(value)
    return placeholder if placeholder is not None else _parse_float(value, label)


def _parse_file_list(value: str) -> tuple[FileReference, ...]:
    if not value:
        return ()
    return tuple(_parse_reference(item.strip()) for item in value.split(",") if item.strip())
