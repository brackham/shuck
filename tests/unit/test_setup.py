import csv
import tomllib
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shuck.cli import main
from shuck.control import (
    ControlFileError,
    FrameType,
    RawFrameKind,
    build_setup_control,
    classify_raw_frame,
    parse_control_file,
    parse_setup_overrides,
    validate_control_file,
    write_control_file,
)
from shuck.io import read_fits_header

pytestmark = pytest.mark.usefixtures("small_detector")


def _write_frame(
    directory: Path,
    filename: str,
    *,
    object_name: str,
    datatype: str,
    mode: str = "J3",
    beam: str = "A",
    slit: str = "0.75",
    itime: float = 10.0,
    ndr: int = 4,
    coadds: int = 1,
    qth_lamp: str = "Off",
    arg_lamp: str = "Off",
    extra_header: dict[str, object] | None = None,
    extension_header: dict[str, object] | None = None,
) -> Path:
    mjd_obs = 60000.0 + len(tuple(directory.glob("*.fits"))) / 1000.0
    header = fits.Header(
        {
            "INSTRUME": "iSHELL Spectrograph",
            "OBJECT": object_name,
            "DATATYPE": datatype,
            "XDTILT": mode,
            "BEAM": beam,
            "SLIT": slit,
            "ITIME": itime,
            "NDR": ndr,
            "IA_NDR": ndr,
            "CO_ADDS": coadds,
            "IA_COADD": coadds,
            "MJD_OBS": mjd_obs,
            "QTH_LAMP": qth_lamp,
            "IR_LAMP": "Off",
            "ARG_LAMP": arg_lamp,
            "WINCOV": "Out",
            "CALMIR": "In" if qth_lamp == "On" or arg_lamp == "On" else "Out",
            "ARLMPSTG": "In" if arg_lamp == "On" else "Out",
        }
    )
    if extra_header:
        header.update(extra_header)
    path = directory / filename
    hdus = [fits.PrimaryHDU(header=header)]
    if mode == "Darks":
        hdus[0].header.update(
            IRAFNAME=filename,
            DATE_OBS="2023-02-25",
            TIME_OBS="00:00:00",
            TABLE_SE=0.5,
            DIVISOR=4,
            POSANGLE=0.0,
        )
        hdus[0].data = np.zeros((2, 2), dtype=np.int16)
        hdus.extend([fits.ImageHDU(hdus[0].data), fits.ImageHDU(hdus[0].data)])
    if extension_header is not None:
        hdus.append(fits.ImageHDU(header=fits.Header(extension_header)))
    fits.HDUList(hdus).writeto(path)
    return path


def _raw_directory(tmp_path: Path) -> Path:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "flat1.fits",
        object_name="QTH",
        datatype="calibration",
        qth_lamp="On",
        extra_header={"TCS_OBJ": "Stale Target"},
    )
    _write_frame(
        raw,
        "arc_on.fits",
        object_name="ThAr on",
        datatype="calibration",
        arg_lamp="On",
        extra_header={"TCS_OBJ": "Stale Target"},
    )
    _write_frame(
        raw,
        "arc_off.fits",
        object_name="ThAr off",
        datatype="calibration",
        beam="B",
        extra_header={"TCS_OBJ": "Stale Target"},
    )
    _write_frame(raw, "dark1.fits", object_name="no_name", datatype="calibration", mode="Darks")
    _write_frame(raw, "dark2.fits", object_name="no_name", datatype="calibration", mode="Darks")
    _write_frame(
        raw,
        "dark3.fits",
        object_name="dark",
        datatype="calibration",
        mode="Darks",
        itime=20.0,
        ndr=8,
    )
    for number in range(4, 7):
        _write_frame(
            raw,
            f"dark{number}.fits",
            object_name="no_name",
            datatype="calibration",
            mode="Darks",
        )
    for number in range(7, 10):
        _write_frame(
            raw,
            f"dark{number}.fits",
            object_name="no_name",
            datatype="calibration",
            mode="Darks",
            itime=20.0,
            ndr=8,
        )
    pointing = {"TCS_RA": "01:00:00", "TCS_DEC": "+10:00:00", "TCS_AM": 1.1}
    _write_frame(
        raw, "science_a.fits", object_name="Planet", datatype="target", extra_header=pointing
    )
    _write_frame(
        raw,
        "science_long_a.fits",
        extra_header=pointing,
        object_name="Planet",
        datatype="target",
        itime=20.0,
        ndr=8,
    )
    _write_frame(raw, "science_b.fits", object_name="Planet", datatype="target", beam="B")
    _write_frame(
        raw,
        "standard_a.fits",
        object_name="Std Star",
        datatype="standard",
        extra_header={**pointing, "TCS_RA": "01:10:00"},
    )
    _write_frame(raw, "standard_b.fits", object_name="Std Star", datatype="standard", beam="B")
    _write_frame(
        raw,
        "ambiguous.fits",
        object_name="telluric candidate",
        datatype="",
    )
    return raw


def test_setup_resolves_explicit_raw_and_night_directories_equivalently(
    tmp_path: Path,
) -> None:
    night = tmp_path / "night"
    night.mkdir()
    raw = _raw_directory(night)
    fits.PrimaryHDU().writeto(night / "unrelated.fits")
    output = tmp_path / "night.shuck"

    explicit_result = build_setup_control(raw, output_path=output)
    night_result = build_setup_control(night, output_path=output)

    assert explicit_result == night_result
    assert explicit_result.night_directory == night
    assert explicit_result.raw_directory == raw
    assert explicit_result.control.shuck.raw_path == Path("night/raw")
    assert explicit_result.control.shuck.calib_dir == Path("night/cal")
    assert (night / "cal").is_dir()
    assert (night / "proc").is_dir()
    assert (night / "qa").is_dir()
    assert not (night / "red").exists()


def test_setup_error_identifies_both_checked_directories(tmp_path: Path) -> None:
    empty_night = tmp_path / "empty-night"
    empty_night.mkdir()

    with pytest.raises(FileNotFoundError) as error:
        build_setup_control(empty_night)

    message = str(error.value)
    assert str(empty_night) in message
    assert str(empty_night / "raw") in message
    assert not (empty_night / "raw").exists()


def test_setup_cli_default_output_and_relative_paths_support_spaces(
    tmp_path: Path,
) -> None:
    night = tmp_path / "night with spaces"
    night.mkdir()
    raw = _raw_directory(night)
    expected_output = night / "night with spaces.shuck"

    assert main(["setup", str(night)]) == 0
    assert expected_output.is_file()
    control = parse_control_file(expected_output)
    assert control.shuck.raw_path == Path("raw")
    assert control.shuck.calib_dir == Path("cal")
    assert control.shuck.proc_dir == Path("proc")
    assert control.shuck.qa_dir == Path("qa")
    assert (night / "cal").is_dir()
    assert (night / "proc").is_dir()
    assert (night / "qa").is_dir()

    assert main(["setup", str(raw), "--overwrite"]) == 0
    assert expected_output.is_file()


def test_setup_classifies_groups_and_writes_explicit_associations(tmp_path: Path) -> None:
    raw = _raw_directory(tmp_path)
    output = tmp_path / "night.shuck"

    result = build_setup_control(raw, output_path=output)

    assert len(result.control.calibrations) == 1
    calibration = result.control.calibrations[0]
    assert calibration.mode == "J3"
    assert calibration.flat_files == ("flat1.fits",)
    assert calibration.arc_on_files == ("arc_on.fits",)
    assert calibration.arc_off_files == ("arc_off.fits",)
    assert [(dark.itime, dark.ndr, dark.coadds) for dark in result.control.darks] == [
        (10.0, 4, 1),
        (20.0, 8, 1),
    ]
    assert len(result.control.darks[0].files) == 5
    assert len(result.control.darks[1].files) == 4

    rows = {str(frame.filename): frame for frame in result.control.data}
    assert rows["science_a.fits"].frametype is FrameType.SCIENCE
    assert rows["science_a.fits"].calib == calibration.calib_id
    assert rows["science_a.fits"].dark == result.control.darks[0].dark_id
    assert rows["science_a.fits"].telluric_group == rows["standard_a.fits"].comb_id
    assert rows["science_long_a.fits"].comb_id == rows["science_a.fits"].comb_id
    assert rows["science_long_a.fits"].dark == result.control.darks[1].dark_id
    assert rows["science_b.fits"].frametype is FrameType.IGNORE
    assert rows["science_b.fits"].calib is None
    assert rows["standard_a.fits"].frametype is FrameType.STANDARD
    assert rows["standard_b.fits"].frametype is FrameType.IGNORE
    assert rows["flat1.fits"].frametype is FrameType.FLAT
    assert rows["arc_on.fits"].frametype is FrameType.ARC_ON
    assert rows["arc_off.fits"].frametype is FrameType.ARC_OFF
    assert rows["dark1.fits"].frametype is FrameType.DARK
    assert rows["ambiguous.fits"].frametype is FrameType.IGNORE
    assert any("ambiguous.fits" in note for note in result.review_notes)
    assert not any("Stale Target" in note or "no_name" in note for note in result.review_notes)

    write_control_file(result.control, output, review_notes=result.review_notes)
    reparsed = parse_control_file(output)
    assert len(reparsed.darks) == 2
    rendered = output.read_text(encoding="utf-8")
    assert "# REVIEW REQUIRED:" in rendered
    assert "[telluric]" in rendered


def test_setup_separates_calibration_sequences_and_assigns_nearest(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw, "flat_a1.fits", object_name="flat", datatype="calibration", mode="Kgas", qth_lamp="On"
    )
    _write_frame(
        raw, "flat_a2.fits", object_name="flat", datatype="calibration", mode="Kgas", qth_lamp="On"
    )
    _write_frame(
        raw, "arc_a_on.fits", object_name="arc", datatype="calibration", mode="Kgas", arg_lamp="On"
    )
    _write_frame(raw, "arc_a_off.fits", object_name="arc", datatype="calibration", mode="Kgas")
    _write_frame(raw, "science_early.fits", object_name="Planet", datatype="target", mode="Kgas")
    _write_frame(
        raw, "flat_b1.fits", object_name="flat", datatype="calibration", mode="Kgas", qth_lamp="On"
    )
    _write_frame(
        raw, "flat_b2.fits", object_name="flat", datatype="calibration", mode="Kgas", qth_lamp="On"
    )
    _write_frame(
        raw, "arc_b_on1.fits", object_name="arc", datatype="calibration", mode="Kgas", arg_lamp="On"
    )
    _write_frame(
        raw, "arc_b_on2.fits", object_name="arc", datatype="calibration", mode="Kgas", arg_lamp="On"
    )
    _write_frame(raw, "arc_b_off.fits", object_name="arc", datatype="calibration", mode="Kgas")
    _write_frame(raw, "science_late.fits", object_name="Planet", datatype="target", mode="Kgas")
    _write_frame(
        raw,
        "flat_incomplete.fits",
        object_name="flat",
        datatype="calibration",
        mode="Kgas",
        qth_lamp="On",
    )

    result = build_setup_control(raw)

    assert len(result.control.calibrations) == 2
    first, second = result.control.calibrations
    assert first.flat_files == ("flat_a1.fits", "flat_a2.fits")
    assert first.arc_on_files == ("arc_a_on.fits",)
    assert second.flat_files == ("flat_b1.fits", "flat_b2.fits")
    assert second.arc_on_files == ("arc_b_on1.fits", "arc_b_on2.fits")
    rows = {str(frame.filename): frame for frame in result.control.data}
    assert rows["science_early.fits"].calib == first.calib_id
    assert rows["science_late.fits"].calib == second.calib_id
    assert any(
        "flat_incomplete.fits" in note and "incomplete" in note for note in result.review_notes
    )


def test_setup_uses_explicit_calibration_roles_and_complete_five_flat_sequence(
    tmp_path: Path,
) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    for number in range(1, 6):
        _write_frame(
            raw,
            f"flat{number}.fits",
            object_name="QTH",
            datatype="calibration",
            qth_lamp="On",
            extra_header={"TCS_OBJ": "Previous Target"},
        )
    _write_frame(
        raw,
        "arc_on.fits",
        object_name="ThAr on",
        datatype="calibration",
        arg_lamp="On",
        extra_header={"TCS_OBJ": "Previous Target"},
    )
    _write_frame(
        raw,
        "arc_off.fits",
        object_name="ThAr off",
        datatype="calibration",
        beam="B",
        extra_header={"TCS_OBJ": "Previous Target"},
    )
    _write_frame(raw, "dark.fits", object_name="no_name", datatype="calibration", mode="Darks")
    _write_frame(raw, "science_a.fits", object_name="Target A", datatype="target")
    _write_frame(raw, "science_b.fits", object_name="Target A", datatype="target", beam="B")
    _write_frame(raw, "standard_b.fits", object_name="Standard", datatype="standard", beam="B")

    result = build_setup_control(raw)
    rows = {str(frame.filename): frame for frame in result.control.data}

    assert len(result.control.calibrations) == 1
    calibration = result.control.calibrations[0]
    assert len(calibration.flat_files) == 5
    assert calibration.arc_on_files == ("arc_on.fits",)
    assert calibration.arc_off_files == ("arc_off.fits",)
    assert rows["flat1.fits"].frametype is FrameType.FLAT
    assert rows["arc_on.fits"].frametype is FrameType.ARC_ON
    assert rows["arc_off.fits"].frametype is FrameType.ARC_OFF
    assert rows["dark.fits"].frametype is FrameType.DARK
    assert rows["science_a.fits"].calib == calibration.calib_id
    assert rows["science_b.fits"].frametype is FrameType.IGNORE
    assert rows["standard_b.fits"].frametype is FrameType.IGNORE
    notes = "\n".join(result.review_notes)
    assert "Previous Target" not in notes
    assert "no_name" not in notes


def test_calibration_classification_is_independent_of_target_standard_metadata(
    tmp_path: Path,
) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(raw, "target.fits", object_name="Mixed", datatype="target")
    _write_frame(raw, "standard.fits", object_name="Mixed", datatype="standard")
    calibration = _write_frame(
        raw,
        "qth.fits",
        object_name="QTH",
        datatype="calibration",
        qth_lamp="On",
        extra_header={"TCS_OBJ": "Mixed"},
    )

    classified = classify_raw_frame(read_fits_header(calibration))
    result = build_setup_control(raw)

    assert classified.kind is RawFrameKind.FLAT
    assert (
        next(row for row in result.control.data if row.filename == "qth.fits").frametype
        is FrameType.FLAT
    )
    assert not any("Mixed" in note and "qth.fits" in note for note in result.review_notes)


def test_setup_dark_matching_has_no_integration_time_tolerance(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "dark.fits",
        object_name="no_name",
        datatype="calibration",
        mode="Darks",
        itime=10.0,
    )
    _write_frame(
        raw,
        "science.fits",
        object_name="Planet",
        datatype="target",
        itime=10.000001,
    )

    result = build_setup_control(raw)

    science = next(frame for frame in result.control.data if frame.filename == "science.fits")
    assert science.dark is None
    assert any("exact ITIME/NDR/CO_ADDS" in note for note in result.review_notes)


def test_trusted_dark_signature_uses_normalized_header_values_without_object_reviews(
    tmp_path: Path,
) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "icm.2026A021.260406.DARK_99pt72.00001.a.fits",
        object_name="  NO_NAME  ",
        datatype=" CALIBRATION ",
        slit=" MirRoR ",
    )
    _write_frame(
        raw,
        "icm.2026A021.260406.dark_99pt72.00002.a.fits",
        object_name="no_name",
        datatype="calibration",
        slit="mirror",
    )

    result = build_setup_control(raw)
    rows = {str(frame.filename): frame for frame in result.control.data}

    assert all(row.frametype is FrameType.DARK for row in rows.values())
    assert not any("filename/header object disagreement" in note for note in result.review_notes)
    assert not any("no_name" in note.casefold() for note in result.review_notes)


def test_expected_calibration_filename_object_pairs_do_not_create_review_notes(
    tmp_path: Path,
) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "icm.2026A021.260406.FLAT.00001.a.fits",
        object_name="  qTh  ",
        datatype=" CALIBRATION ",
        qth_lamp="On",
    )
    _write_frame(
        raw,
        "icm.2026A021.260406.ARC.00002.a.fits",
        object_name=" ThAr On ",
        datatype="calibration",
        arg_lamp="On",
    )
    _write_frame(
        raw,
        "icm.2026A021.260406.arc.00003.b.fits",
        object_name="thar off",
        datatype="calibration",
        beam="B",
    )
    _write_frame(
        raw,
        "icm.2026A021.260406.flat_unknown.00004.a.fits",
        object_name="unknown calibration",
        datatype="calibration",
    )

    result = build_setup_control(raw)
    rows = {str(frame.filename): frame for frame in result.control.data}
    mismatch_notes = [
        note for note in result.review_notes if "filename/header object disagreement" in note
    ]

    assert rows["icm.2026A021.260406.FLAT.00001.a.fits"].frametype is FrameType.FLAT
    assert rows["icm.2026A021.260406.ARC.00002.a.fits"].frametype is FrameType.ARC_ON
    assert rows["icm.2026A021.260406.arc.00003.b.fits"].frametype is FrameType.ARC_OFF
    assert len(mismatch_notes) == 1
    assert "flat_unknown.00004.a.fits" in mismatch_notes[0]


def test_calibration_no_name_without_trusted_dark_signature_is_not_dark(tmp_path: Path) -> None:
    path = _write_frame(
        tmp_path,
        "icm.2026A021.260406.dark_99pt72.00001.a.fits",
        object_name="no_name",
        datatype="calibration",
        slit="0.75",
    )

    classified = classify_raw_frame(read_fits_header(path))

    assert classified.kind is RawFrameKind.AMBIGUOUS
    assert any("no unambiguous lamp/dark classification" in reason for reason in classified.reasons)


def test_conflicting_science_and_calibration_headers_remain_ambiguous(
    tmp_path: Path,
) -> None:
    path = _write_frame(
        tmp_path,
        "conflict.fits",
        object_name="science object",
        datatype="target",
        qth_lamp="On",
    )

    classified = classify_raw_frame(read_fits_header(path))

    assert classified.kind is RawFrameKind.AMBIGUOUS
    assert "conflicts" in classified.reasons[0]


def test_conflicting_detector_keyword_aliases_remain_ambiguous(tmp_path: Path) -> None:
    path = _write_frame(
        tmp_path,
        "conflicting_ndr.fits",
        object_name="Planet",
        datatype="target",
    )
    with fits.open(path, mode="update") as hdus:
        hdus[0].header["IA_NDR"] = 5

    classified = classify_raw_frame(read_fits_header(path))

    assert classified.kind is RawFrameKind.AMBIGUOUS
    assert "conflicting NDR keywords" in classified.reasons[0]


def test_identity_disagreement_preserves_role_and_both_names(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    path = _write_frame(
        raw,
        "conflicting_object.fits",
        object_name="HeaderTarget",
        datatype="target",
        extra_header={"TCS_OBJ": "DifferentTarget"},
    )

    header = read_fits_header(path)
    classified = classify_raw_frame(header)

    assert header.object_name == "HeaderTarget"
    assert header.tcs_object_name == "DifferentTarget"
    assert classified.kind is RawFrameKind.SCIENCE
    result = build_setup_control(raw)
    assert result.control.data[0].target == "HeaderTarget"
    assert any(
        "OBJECT='HeaderTarget' and TCS_OBJ='DifferentTarget'" in n for n in result.review_notes
    )
    _write_overrides(tmp_path, '[files."conflicting_object.fits"]\nobject="Corrected"')
    corrected = build_setup_control(raw)
    assert corrected.control.data[0].target == "Corrected"
    assert corrected.classifications[0].header == header


@pytest.mark.parametrize(
    "name,datatype,role",
    [
        ("HIP190367", " StAnDaRd ", FrameType.STANDARD),
        ("HD 12345", "TARGET", FrameType.SCIENCE),
        ("Gaia DR3 4217", "standard", FrameType.STANDARD),
        ("2MASS J0101-0202", "target", FrameType.SCIENCE),
        ("Science Field", "standard", FrameType.STANDARD),
        ("telluric candidate", "target", FrameType.SCIENCE),
        ("Dark Star", "target", FrameType.SCIENCE),
    ],
)
def test_datatype_sets_intent_independent_of_identity_and_beam(
    tmp_path: Path, name: str, datatype: str, role: FrameType
) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    for beam in ("A", "B"):
        _write_frame(
            raw,
            f"exposure.{beam}.fits",
            object_name=name,
            datatype=datatype,
            beam=beam,
            extra_header={"TCS_MAG": 8.0, "DTYPE_ID": 7},
        )
    result = build_setup_control(raw)
    assert [r.frametype for r in result.control.data] == [role, FrameType.IGNORE]
    assert all(
        f.frametype_source == f"DATATYPE={datatype.strip().lower()}" for f in result.classifications
    )
    assert tomllib.loads(result.proposed_overrides) == {}
    assert not any("classification" in n for n in result.review_notes)


def test_identity_comparison_ignores_formatting_without_changing_rule_keys(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "icm.2026A021.260406.wAsp80.00001.a.fits",
        object_name="WASP-80",
        datatype="target",
        extra_header={"TCS_OBJ": "wasp_ 80"},
    )
    _write_overrides(tmp_path, '[objects."WASP80"]\nframetype="standard"')
    result = build_setup_control(tmp_path)
    assert result.control.data[0].target == "WASP-80"
    assert result.control.data[0].frametype is FrameType.SCIENCE
    assert "WASP80: object override matched no target exposures" in result.review_notes
    assert not any("disagree" in n for n in result.review_notes)


def test_missing_names_do_not_supply_a_role_or_implicit_group(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "one.fits",
        object_name="",
        datatype="standard",
        extra_header={"TCS_OBJ": "Alias"},
    )
    _write_frame(
        raw,
        "icm.2026A021.260406.Tempting.00002.a.fits",
        object_name="no_name",
        datatype="target",
        extra_header={"TCS_OBJ": ""},
    )
    result = build_setup_control(raw)
    named, anonymous = result.control.data
    assert named.target == "Alias" and named.frametype is FrameType.STANDARD
    assert result.classifications[0].object_source == "TCS_OBJ"
    assert anonymous.target is None and anonymous.comb_id is None
    assert anonymous.frametype is FrameType.SCIENCE
    assert any("missing OBJECT" in n for n in result.review_notes)
    assert any("lacks a target name" in n for n in result.review_notes)
    assert any(
        "no combination ID" in e.message for e in validate_control_file(result.control).errors
    )


def test_unresolved_roles_need_deliberate_file_rules(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    for name, datatype in [
        ("missing", ""),
        ("unknown", "other"),
        ("conflict", "target"),
        ("repeat", "standard"),
    ]:
        path = _write_frame(raw, f"{name}.fits", object_name="HIP190367", datatype=datatype)
        with fits.open(path, mode="update") as hdus:
            header = hdus[0].header
            if name == "missing":
                del header["DATATYPE"]
            if name in {"conflict", "repeat"}:
                header.append(("DATATYPE", "STANDARD"))
    before = {p: p.read_bytes() for p in raw.iterdir()}
    result = build_setup_control(raw)
    assert [r.frametype for r in result.control.data] == [FrameType.IGNORE] * 3 + [
        FrameType.STANDARD
    ]
    assert tomllib.loads(result.proposed_overrides) == {}
    assert '# [files."conflict.fits"]' in result.proposed_overrides
    assert "repeat.fits" not in result.proposed_overrides
    notes = "\n".join(result.review_notes)
    assert notes.count("unresolved classification") == 3
    assert "conflicting DATATYPE" in notes and "missing DATATYPE" in notes
    assert result == build_setup_control(raw)
    _write_overrides(
        tmp_path,
        """
[files."missing.fits"]
frametype = "science"
object = "Recovered"

[files."conflict.fits"]
frametype = "standard"

[files."unknown.fits"]
frametype = "ignore"
""",
    )
    resolved = build_setup_control(raw)
    assert not any("unresolved classification" in s for s in resolved.review_notes)
    assert resolved.control.data[0].target == "Recovered"
    assert [r.frametype for r in resolved.control.data] == [
        FrameType.SCIENCE,
        FrameType.IGNORE,
        FrameType.STANDARD,
        FrameType.STANDARD,
    ]
    assert {p: p.read_bytes() for p in raw.iterdir()} == before


def test_role_provenance_and_calibration_precedence_in_log(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    for name, datatype, beam, lamps in [
        ("one", "target", "A", {}),
        ("two", "standard", "A", {}),
        ("three", "standard", "B", {}),
        ("flat", "calibration", "A", {"QTH_LAMP": "On"}),
        ("arc_on", "calibration", "A", {"ARG_LAMP": "On"}),
        ("arc_off", "calibration", "B", {"ARG_LAMP": "Off"}),
        ("dark", "calibration", "A", {"SLIT": "Mirror"}),
        ("missing", "", "A", {}),
    ]:
        _write_frame(
            raw,
            name + ".fits",
            object_name="HIP190367",
            datatype=datatype,
            beam=beam,
            extra_header=lamps,
        )
    before = {p: p.read_bytes() for p in raw.iterdir()}
    _write_overrides(
        tmp_path,
        """
[objects."HIP190367"]
frametype="standard"
[files."two.fits"]
frametype="science"
""",
    )
    assert main(["setup", str(tmp_path), "--write-log"]) == 0
    log_path = tmp_path / f"{tmp_path.name}.obslog.csv"
    with log_path.open(newline="") as stream:
        records = {r["filename"]: r for r in csv.DictReader(stream)}
    assert records["one.fits"]["DATATYPE"] == "target"
    assert records["one.fits"]["shuck_role_source"] == "object override"
    assert records["two.fits"]["shuck_role_source"] == "file override"
    assert records["three.fits"]["shuck_role"] == "standard"
    assert records["missing.fits"]["shuck_role"] == "ambiguous"
    assert [r["shuck_frametype"] for r in records.values()] == [
        "standard",
        "science",
        "ignore",
        "flat",
        "arc_on",
        "arc_off",
        "dark",
        "ignore",
    ]
    assert "ARG_LAMP=Off" in records["arc_off.fits"]["shuck_role_source"]
    assert {p: p.read_bytes() for p in raw.iterdir()} == before
    plan = parse_control_file(tmp_path / f"{tmp_path.name}.shuck")
    assert plan.data[1].telluric_group is None
    assert plan.data[1].comb_id != plan.data[0].comb_id
    assert plan.calibrations[0].arc_off_files == ("arc_off.fits",)
    assert plan.darks[0].files == ("dark.fits",)


def test_setup_write_log_is_complete_deterministic_and_read_only(tmp_path: Path) -> None:
    night = tmp_path / "night with spaces"
    raw = night / "raw"
    raw.mkdir(parents=True)
    _write_frame(
        raw,
        "z, first.fits",
        object_name='Target, "Quoted"',
        datatype="target",
        extra_header={
            "TCS_OBJ": 'Target, "Quoted"',
            "ONLY_A": "first-only",
            "COMMENT": "not a scalar column",
        },
        extension_header={"EXTKEY": 'extension, "quoted"'},
    )
    _write_frame(
        raw,
        "a_second.fits",
        object_name="Second Target",
        datatype="target",
        extra_header={"TCS_OBJ": "Second Target", "ONLY_B": "second-only"},
    )
    observatory_log = night / "obslog.txt"
    observatory_log.write_text("observatory-owned\n", encoding="utf-8")
    raw_before = {path.name: path.read_bytes() for path in raw.iterdir()}

    assert main(["setup", str(raw), "--write-log"]) == 0

    log_path = night / "night with spaces.obslog.csv"
    first_log = log_path.read_text(encoding="utf-8")
    with log_path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        columns = reader.fieldnames
    assert columns is not None
    assert columns[:7] == [
        "filename",
        "OBJECT",
        "TCS_OBJ",
        "DATATYPE",
        "ITIME",
        "XDTILT",
        "BEAM",
    ]
    assert "ONLY_A" in columns
    assert "ONLY_B" in columns
    assert "HDU1.EXTKEY" in columns
    assert "COMMENT" not in columns
    assert columns.index("ONLY_A") < columns.index("HDU1.EXTKEY") < columns.index("ONLY_B")
    assert [row["filename"] for row in rows] == ["z, first.fits", "a_second.fits"]
    assert rows[0]["ONLY_A"] == "first-only"
    assert rows[0]["ONLY_B"] == ""
    assert rows[1]["ONLY_A"] == ""
    assert rows[1]["ONLY_B"] == "second-only"
    assert rows[0]["HDU1.EXTKEY"] == 'extension, "quoted"'
    assert '"z, first.fits"' in first_log
    assert '"Target, ""Quoted"""' in first_log

    assert main(["setup", str(night), "--write-log"]) == 0
    assert log_path.read_text(encoding="utf-8") == first_log
    assert {path.name: path.read_bytes() for path in raw.iterdir()} == raw_before
    assert observatory_log.read_text(encoding="utf-8") == "observatory-owned\n"


def test_setup_does_not_write_log_without_option(tmp_path: Path) -> None:
    night = tmp_path / "260406"
    raw = night / "raw"
    raw.mkdir(parents=True)
    _write_frame(raw, "science.fits", object_name="Planet", datatype="target")

    assert main(["setup", str(night)]) == 0

    assert not (night / "260406.obslog.csv").exists()


def test_first_run_leaves_hd_science_unchanged_until_observer_edits_toml(
    tmp_path: Path,
) -> None:
    night = tmp_path / "260406"
    raw = night / "raw"
    raw.mkdir(parents=True)
    _write_frame(raw, "hd.fits", object_name="HD_106965", datatype="target")

    assert main(["setup", str(night)]) == 0

    control_path = night / "260406.shuck"
    override_path = night / "260406.overrides.toml"
    first_control = parse_control_file(control_path)
    override_text = override_path.read_text(encoding="utf-8")
    assert first_control.data[0].frametype is FrameType.SCIENCE
    assert tomllib.loads(override_text) == {}
    assert main(["setup", str(night)]) == 0
    assert parse_control_file(control_path) == first_control
    assert override_path.read_text() == override_text

    override_text += '\n[objects."HD_106965"]\nframetype = "standard"\n'
    override_path.write_text(override_text)

    assert main(["setup", str(night)]) == 0

    second_text = control_path.read_text(encoding="utf-8")
    second_control = parse_control_file(control_path)
    assert second_control.data[0].frametype is FrameType.STANDARD
    assert second_control.standards[0].target == "HD_106965"
    assert "applied from object override" in second_text
    assert override_path.read_text(encoding="utf-8") == override_text

    assert main(["setup", str(night)]) == 0
    assert control_path.read_text(encoding="utf-8") == second_text
    assert override_path.read_text(encoding="utf-8") == override_text


def test_override_precedence_and_file_object_override(tmp_path: Path) -> None:
    night = tmp_path / "260406"
    raw = night / "raw"
    raw.mkdir(parents=True)
    for filename in ("one.fits", "two.fits", "three.fits"):
        _write_frame(raw, filename, object_name="Planet", datatype="target")
    overrides = tmp_path / "custom overrides.toml"
    overrides.write_text(
        """
[objects."Planet"]
frametype = "standard"
bmag = 7.63
vmag = 7.54
rv_kms = -8.36

[objects."Renamed"]
frametype = "standard"

[files."one.fits"]
frametype = "ignore"

[files."two.fits"]
object = "Renamed"
""".lstrip(),
        encoding="utf-8",
    )

    result = build_setup_control(night, overrides_path=overrides)
    rows = {str(frame.filename): frame for frame in result.control.data}

    assert rows["one.fits"].frametype is FrameType.IGNORE
    assert rows["one.fits"].target == "Planet"
    assert rows["two.fits"].frametype is FrameType.STANDARD
    assert rows["two.fits"].target == "Renamed"
    assert rows["three.fits"].frametype is FrameType.STANDARD
    assert rows["three.fits"].target == "Planet"
    assert {standard.target for standard in result.control.standards} == {"Planet", "Renamed"}
    planet = next(standard for standard in result.control.standards if standard.target == "Planet")
    assert planet.bmag == 7.63
    assert planet.vmag == 7.54
    assert planet.rv_kms == -8.36
    notes = "\n".join(result.review_notes)
    assert "one.fits: frametype=ignore applied from file override" in notes
    assert "two.fits: object='Renamed' applied from file override" in notes
    assert "Planet: frametype=standard applied from object override" in notes
    assert result.proposed_overrides is None


def test_mixed_roles_get_separate_groups_and_no_object_suggestions(
    tmp_path: Path,
) -> None:
    night = tmp_path / "260406"
    raw = night / "raw"
    raw.mkdir(parents=True)
    _write_frame(raw, "hd.fits", object_name="HD_106965", datatype="target")
    _write_frame(raw, "wasp.fits", object_name="WASP107", datatype="standard")
    _write_frame(raw, "mixed_science.fits", object_name="Mixed", datatype="target")
    _write_frame(raw, "mixed_standard.fits", object_name="Mixed", datatype="standard")
    _write_frame(
        raw,
        "flat.fits",
        object_name="HD_CALIBRATION",
        datatype="calibration",
        qth_lamp="On",
    )

    result = build_setup_control(night)
    proposals = result.proposed_overrides
    notes = "\n".join(result.review_notes)

    assert proposals is not None
    assert tomllib.loads(proposals) == {}
    assert "Mixed: both science and standard roles" in notes
    assert "requires one role" not in notes
    rows = {row.filename: row for row in result.control.data}
    assert rows["hd.fits"].frametype is FrameType.SCIENCE
    assert rows["wasp.fits"].frametype is FrameType.STANDARD
    assert rows["flat.fits"].frametype is FrameType.FLAT
    assert rows["mixed_science.fits"].comb_id == "Mixed_J3_science"
    assert rows["mixed_standard.fits"].comb_id == "Mixed_J3"
    _write_overrides(night, proposals)
    rerun = build_setup_control(night)
    assert rerun.control == result.control
    assert rerun.review_notes == result.review_notes

    # Reviewed plans could already split off the standard with a file rule.
    _write_overrides(
        night,
        """
[files."mixed_standard.fits"]
comb_id = "Second_J3"

[associations."Mixed_J3"]
telluric_group = "Second_J3"
""",
    )
    reviewed = {r.filename: r for r in build_setup_control(night).control.data}
    assert reviewed["mixed_science.fits"].comb_id == "Mixed_J3"
    assert reviewed["mixed_science.fits"].telluric_group == "Second_J3"
    assert reviewed["mixed_standard.fits"].comb_id == "Second_J3"


def test_filename_object_disagreement_warns_without_renaming(tmp_path: Path) -> None:
    night = tmp_path / "260406"
    raw = night / "raw"
    raw.mkdir(parents=True)
    filename = "icm.2026A021.260406.FilenameTarget.00030.a.fits"
    _write_frame(raw, filename, object_name="HeaderTarget", datatype="target")

    result = build_setup_control(night)

    assert result.control.data[0].target == "HeaderTarget"
    assert any(
        "filename/header object disagreement" in note
        and "retained FITS OBJECT='HeaderTarget'" in note
        for note in result.review_notes
    )


def test_filename_cannot_change_role_or_beam(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(
        raw,
        "icm.2026A021.260406.Science.01.00001.b.fits",
        object_name="HIP190367",
        datatype="standard",
        beam="A",
    )
    result = build_setup_control(raw)
    assert result.control.data[0].frametype is FrameType.STANDARD
    assert any("filename beam disagrees" in note for note in result.review_notes)
    assert any("filename suggests 'Science.01'" in note for note in result.review_notes)


def test_mixed_format_labels_require_review_without_merging_identities(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    _write_frame(raw, "one.fits", object_name="A-B", datatype="standard")
    _write_frame(raw, "two.fits", object_name="a b", datatype="target")
    result = build_setup_control(raw)
    standard, science = result.control.data
    assert standard.target == "A-B" and science.target == "a b"
    assert science.telluric_group is None
    assert any("both science and standard roles" in note for note in result.review_notes)
    _write_overrides(
        tmp_path, f'[associations."{science.comb_id}"]\ntelluric_group="{standard.comb_id}"'
    )
    reviewed = build_setup_control(raw)
    assert reviewed.control.data[1].telluric_group == standard.comb_id


def _completed_setup_control(tmp_path: Path):
    raw = _raw_directory(tmp_path)
    output = tmp_path / "night.shuck"
    control = build_setup_control(raw, output_path=output).control
    completed_standard = replace(control.standards[0], bmag=7.6, vmag=7.5, rv_kms=12.0)
    return replace(control, standards=(completed_standard,))


def test_preflight_accepts_complete_associations_and_warns_for_small_darks(
    tmp_path: Path,
) -> None:
    control = _completed_setup_control(tmp_path)

    report = validate_control_file(control)

    assert report.ok
    dark_warnings = [item for item in report.warnings if item.code == "small-dark-group"]
    assert len(dark_warnings) == 1
    assert control.darks[1].dark_id in dark_warnings[0].message


def test_preflight_reports_missing_file_with_data_filename(tmp_path: Path) -> None:
    control = _completed_setup_control(tmp_path)
    science_index = next(
        index for index, frame in enumerate(control.data) if frame.frametype is FrameType.SCIENCE
    )
    frames = list(control.data)
    frames[science_index] = replace(frames[science_index], filename="missing.fits")

    report = validate_control_file(replace(control, data=tuple(frames)))

    assert not report.ok
    assert any(
        item.code == "missing-file" and "missing.fits" in item.message for item in report.errors
    )


def test_preflight_reports_invalid_and_unresolved_data_associations(tmp_path: Path) -> None:
    control = _completed_setup_control(tmp_path)
    science_index = next(
        index for index, frame in enumerate(control.data) if frame.frametype is FrameType.SCIENCE
    )
    frames = list(control.data)
    frames[science_index] = replace(
        frames[science_index], calib="C99", dark=None, telluric_group=None
    )

    report = validate_control_file(replace(control, data=tuple(frames)))

    messages = "\n".join(item.message for item in report.errors)
    assert "C99" in messages
    assert "assigned dark" in messages
    assert "telluric group" in messages
    assert "science_a.fits" in messages


def test_preflight_reports_unsupported_mode_and_incompatible_calibration(
    tmp_path: Path,
) -> None:
    control = _completed_setup_control(tmp_path)
    science_index = next(
        index for index, frame in enumerate(control.data) if frame.frametype is FrameType.SCIENCE
    )
    frames = list(control.data)
    frames[science_index] = replace(frames[science_index], mode="L3")

    report = validate_control_file(replace(control, data=tuple(frames)))

    assert any(item.code == "unsupported-mode" for item in report.errors)

    frames[science_index] = replace(frames[science_index], mode="Kgas")
    incompatible_report = validate_control_file(replace(control, data=tuple(frames)))
    assert any(item.code == "incompatible-calibration" for item in incompatible_report.errors)
    assert any(item.code == "header-mismatch" for item in incompatible_report.errors)


def test_setup_cli_writes_file_and_reduction_command_runs_preflight(tmp_path: Path, capsys) -> None:
    raw = _raw_directory(tmp_path)
    output = tmp_path / "night.shuck"

    assert main(["setup", str(raw), "-o", str(output)]) == 0
    assert output.is_file()
    assert not (tmp_path / f"{tmp_path.name}.shuck").exists()
    assert parse_control_file(output).shuck.format_version == 1

    assert main(["extract", str(output)]) == 2
    captured = capsys.readouterr()
    assert "Wrote" in captured.out
    assert "shuck: error:" in captured.err


def test_setup_cli_requires_overwrite_flag_to_replace_existing_file(tmp_path: Path, capsys) -> None:
    raw = _raw_directory(tmp_path)
    output = tmp_path / "night.shuck"
    output.write_text("keep me", encoding="utf-8")

    assert main(["setup", str(raw), "-o", str(output)]) == 2
    assert output.read_text(encoding="utf-8") == "keep me"
    assert "output file already exists" in capsys.readouterr().err

    assert main(["setup", str(raw), "-o", str(output), "--overwrite"]) == 0
    assert parse_control_file(output).shuck.format_version == 1
    assert not capsys.readouterr().err


@pytest.fixture
def association_night(tmp_path: Path) -> Path:
    raw = tmp_path / "raw"
    raw.mkdir()

    def calibration(suffix: str, mode: str = "J3") -> None:
        _write_frame(
            raw, f"flat_{suffix}.fits", object_name="QTH", datatype="calibration", mode=mode
        )
        for lamp in ("on", "off"):
            _write_frame(
                raw,
                f"arc_{lamp}_{suffix}.fits",
                object_name=f"ThAr {lamp}",
                datatype="calibration",
                mode=mode,
            )

    calibration("early")
    _write_frame(raw, "science_a.fits", object_name="Planet", datatype="target")
    _write_frame(raw, "science_long_a.fits", object_name="Planet", datatype="target", itime=20.0)
    _write_frame(raw, "science_b.fits", object_name="Planet", datatype="target", beam="B")
    _write_frame(raw, "science_late_a.fits", object_name="Planet", datatype="target")
    calibration("late")
    _write_frame(raw, "standard_a.fits", object_name="HD_100", datatype="standard")
    _write_frame(raw, "standard_late_a.fits", object_name="Old Pointing", datatype="standard")
    calibration("kgas", "Kgas")
    _write_frame(
        raw, "standard_kgas_a.fits", object_name="HD_300", datatype="standard", mode="Kgas"
    )
    for itime in (10.0, 20.0):
        _write_frame(
            raw,
            f"dark{int(itime)}.fits",
            object_name="no_name",
            datatype="calibration",
            slit="Mirror",
            mode="Darks",
            itime=itime,
        )
    return tmp_path


def _write_overrides(night: Path, rules: str) -> Path:
    path = night / f"{night.name}.overrides.toml"
    path.write_text(rules, encoding="utf-8")
    return path


def test_setup_association_example_validates_and_regenerates_deterministically(
    association_night: Path, capsys
) -> None:
    night = association_night
    raw = night / "raw"
    before = {path.name: path.read_bytes() for path in raw.iterdir()}
    output = night / f"{night.name}.shuck"

    assert main(["setup", str(night), "--write-log"]) == 0
    inferred = parse_control_file(output)
    rows = {row.filename: row for row in inferred.data}
    assert rows["science_a.fits"].comb_id == rows["science_late_a.fits"].comb_id == "Planet_J3"
    assert {rows[name].calib for name in ("science_a.fits", "science_late_a.fits")} == {
        "C01",
        "C02",
    }
    assert rows["science_a.fits"].dark == "D01"
    assert rows["science_long_a.fits"].dark == "D02"
    assert rows["science_a.fits"].telluric_group is None
    assert "Candidates — HD_100_J3, Old_Pointing_J3." in output.read_text()

    example = Path(__file__).parents[2] / "examples" / "association-overrides.toml"
    overrides = _write_overrides(night, example.read_text(encoding="utf-8"))
    reviewed_rules = overrides.read_bytes()
    assert main(["setup", str(night)]) == 0
    resolved = parse_control_file(output)
    rows = {row.filename: row for row in resolved.data}
    expected = {
        "science_a.fits": ("Planet_J3", "C02", "D01", "HD_100_J3"),
        "science_long_a.fits": ("Planet_J3", "C01", "D02", "HD_100_J3"),
        "science_late_a.fits": ("Planet_late_J3", "C02", "D01", "HD_200_late_J3"),
    }
    for filename, associations in expected.items():
        row = rows[filename]
        assert (row.comb_id, row.calib, row.dark, row.telluric_group) == associations
    assert rows["standard_late_a.fits"].target == "HD_200"
    assert rows["standard_late_a.fits"].comb_id == "HD_200_late_J3"
    assert rows["science_b.fits"].frametype is FrameType.IGNORE
    assert rows["science_b.fits"].comb_id is None
    assert validate_control_file(resolved).ok

    rendered = output.read_text(encoding="utf-8")
    assert (
        'telluric_group=HD_100_J3 applied from group override [associations."Planet_J3"]'
        in rendered
    )
    assert 'dark=D02 applied from file override [files."science_long_a.fits"]' in rendered
    assert "telluric association is unresolved" not in rendered
    assert main(["setup", str(raw)]) == 0
    assert output.read_text(encoding="utf-8") == rendered
    assert overrides.read_bytes() == reviewed_rules
    assert {path.name: path.read_bytes() for path in raw.iterdir()} == before
    assert not capsys.readouterr().err


def test_standard_membership_is_used_by_automatic_telluric_inference(tmp_path: Path) -> None:
    raw = _raw_directory(tmp_path)
    _write_overrides(tmp_path, '[files."standard_a.fits"]\ncomb_id = "Visit_standard_J3"\n')

    result = build_setup_control(raw)

    science = next(row for row in result.control.data if row.filename == "science_a.fits")
    assert science.telluric_group == "Visit_standard_J3"


def test_calibration_override_resolves_a_tie(association_night: Path) -> None:
    raw = association_night / "raw"
    for suffix, mjd in (("early", 60000.0), ("late", 60002.0)):
        for role, offset in (("flat", 0), ("arc_on", 0.25), ("arc_off", 0.5)):
            fits.setval(raw / f"{role}_{suffix}.fits", "MJD_OBS", value=mjd + offset)
    for position, filename in enumerate(
        ("science_a", "science_long_a", "science_b", "science_late_a")
    ):
        fits.setval(raw / f"{filename}.fits", "MJD_OBS", value=60001.25 + position * 0.125)
    for position, path in enumerate(sorted(raw.glob("standard*.fits"))):
        fits.setval(path, "MJD_OBS", value=60003.0 + position * 0.125)
    for role, offset in (("flat", 0), ("arc_on", 0.25), ("arc_off", 0.5)):
        fits.setval(raw / f"{role}_kgas.fits", "MJD_OBS", value=60004.0 + offset)
    for path in raw.glob("dark*.fits"):
        fits.setval(path, "MJD_OBS", value=60005.0)

    inferred = build_setup_control(association_night)
    row = next(row for row in inferred.control.data if row.filename == "science_a.fits")
    assert row.calib is None
    assert any(
        "equally near compatible calibrations C01, C02" in note for note in inferred.review_notes
    )

    _write_overrides(
        association_night,
        '[files."science_a.fits"]\ncalib="C02"\n[associations."HD_100_J3"]\ncalib="C01"\n',
    )
    resolved = build_setup_control(association_night)
    rows = {row.filename: row for row in resolved.control.data}
    assert rows["science_a.fits"].calib == "C02"
    assert rows["standard_a.fits"].calib == "C01"
    assert not any("equally near compatible calibrations" in note for note in resolved.review_notes)


def test_file_telluric_exception_and_group_field_shadowing(association_night: Path) -> None:
    _write_overrides(
        association_night,
        """
[files."science_late_a.fits"]
comb_id = "Planet_late_J3"
telluric_group = "HD_100_J3"

[associations."Planet_late_J3"]
telluric_group = "Old_Pointing_J3"
""",
    )

    result = build_setup_control(association_night)

    rows = {row.filename: row for row in result.control.data}
    assert rows["science_a.fits"].telluric_group is None
    assert rows["science_late_a.fits"].telluric_group == "HD_100_J3"
    assert any(
        "telluric_group superseded by file overrides" in note for note in result.review_notes
    )


@pytest.mark.parametrize(
    ("rules", "message"),
    [
        ('[associations."Planet_old_J3"]\ncalib="C01"', "matched no final combination group"),
        ('[features."Planet_J3"]\ncalib="C01"', "Unknown top-level override section"),
        ('[files."missing.fits"]\ndark="D01"', "matched no FITS file"),
        ('[files."science_b.fits"]\ncomb_id="New"', "require an active science or standard A"),
        ('[files."flat_early.fits"]\ncalib="C01"', "require an active science or standard A"),
        ('[associations."Planet_J3"]\ncalib="C99"', "unknown calib ID 'C99'"),
        ('[files."science_a.fits"]\ncalib="C03"', "uses mode Kgas, incompatible"),
        ('[associations."Planet_J3"]\ndark="D99"', "unknown dark ID 'D99'"),
        ('[associations."Planet_J3"]\ndark="D01"', "incompatible with science_long_a.fits"),
        ('[files."science_a.fits"]\ndark="D02"', "incompatible with science_a.fits"),
        ('[associations."Planet_J3"]\ntelluric_group="Planet_J3"', "unknown telluric_group ID"),
        ('[files."science_a.fits"]\ntelluric_group="HD_300_Kgas"', "uses mode Kgas, incompatible"),
        ('[files."standard_a.fits"]\ntelluric_group="HD_100_J3"', "requires a science exposure"),
        ('[files."science_a.fits"]\ncomb_id="HD_100_J3"', "requires one role"),
        ('[files."standard_a.fits"]\ncomb_id="HD_300_Kgas"', "requires one target"),
        ('[files."science_a.fits"]\ncomb_id="planet_j3"', "differ only in case"),
        (
            '[files."science_a.fits"]\ncomb_id="Shared"\n'
            '[files."standard_a.fits"]\ncomb_id="Shared"',
            "requires one role",
        ),
        (
            '[files."standard_a.fits"]\ncomb_id="Custom"\n'
            '[files."standard_kgas_a.fits"]\nobject="HD_100"\ncomb_id="Custom"',
            "requires one mode",
        ),
        (
            '[files."standard_a.fits"]\nframetype="ignore"\n'
            '[associations."Planet_J3"]\ntelluric_group="HD_100_J3"',
            "unknown telluric_group ID 'HD_100_J3'",
        ),
        (
            '[associations."Planet_J3"]\ntelluric_group="HD_100_J3"\n'
            '[files."science_a.fits"]\ntelluric_group="Old_Pointing_J3"',
            "multiple telluric groups",
        ),
        (
            '[associations."Planet_J3"]\ncalib="C99"\n[files."science_a.fits"]\ncalib="C01"',
            "unknown calib ID 'C99'",
        ),
    ],
)
def test_setup_rejects_invalid_association_overrides(
    association_night: Path, rules: str, message: str
) -> None:
    _write_overrides(association_night, rules)

    with pytest.raises(ControlFileError, match=message):
        build_setup_control(association_night)


@pytest.mark.parametrize(
    ("rules", "message"),
    [
        ('[files."one.fits"]\ncomb_id="../outside"', "comb_id must be an ID"),
        ('[files."one.fits"]\ncalib=1', "calib must be an ID"),
        ('[files."one.fits"]\ndark=""', "dark must be an ID"),
        ('[associations."Bad ID"]\ncalib="C01"', "group key must be an ID"),
        ('[associations."Group"]', "must define at least one association"),
        ('[associations."Group"]\ncomb_id="Other"', "Unknown field"),
    ],
)
def test_setup_validates_association_toml_types(tmp_path: Path, rules: str, message: str) -> None:
    with pytest.raises(ControlFileError, match=message):
        parse_setup_overrides(_write_overrides(tmp_path, rules))


def test_setup_keeps_automatic_ids_reserved_when_colliding_target_is_renamed(
    association_night: Path,
) -> None:
    night = association_night
    _write_frame(night / "raw", "dash.fits", object_name="Twin-A", datatype="target")
    _write_frame(night / "raw", "underscore.fits", object_name="Twin_A", datatype="target")
    original = {row.filename: row for row in build_setup_control(night).control.data}
    assert original["dash.fits"].comb_id == "Twin_A_J3"
    assert original["underscore.fits"].comb_id == "Twin_A_2_J3"
    rules = """
[files."dash.fits"]
object = "Renamed"
comb_id = "Renamed_visit_J3"

[associations."Twin_A_2_J3"]
telluric_group = "HD_100_J3"
"""
    _write_overrides(night, rules)
    rows = {row.filename: row for row in build_setup_control(night).control.data}
    assert rows["underscore.fits"].comb_id == original["underscore.fits"].comb_id
    assert rows["underscore.fits"].telluric_group == "HD_100_J3"
    assert rows["dash.fits"].telluric_group is None

    _write_overrides(night, rules.replace("Twin_A_2_J3", "Twin_A_J3"))
    with pytest.raises(ControlFileError, match="matched no final combination group"):
        build_setup_control(night)


def test_setup_keeps_legacy_unmatched_rules_as_review_notes(association_night: Path) -> None:
    night = association_night
    before = build_setup_control(night).control
    _write_overrides(
        night, '[objects."Absent"]\nframetype="ignore"\n[files."absent.fits"]\nframetype="ignore"\n'
    )

    result = build_setup_control(night)

    assert result.control == before
    assert "Absent: object override matched no target exposures" in result.review_notes
    assert "absent.fits: file override matched no FITS file" in result.review_notes


def test_setup_invalid_rules_leave_existing_plan_intact(association_night: Path, capsys) -> None:
    night = association_night
    output = night / f"{night.name}.shuck"
    assert main(["setup", str(night)]) == 0
    before = output.read_bytes()
    _write_overrides(night, '[associations."Stale_J3"]\ncalib="C01"\n')

    assert main(["setup", str(night)]) == 2

    error = capsys.readouterr().err
    assert '[associations."Stale_J3"] matched no final combination group' in error
    assert "Planet_J3" in error
    assert output.read_bytes() == before


def test_preflight_rejects_mixed_telluric_assignments_in_a_hand_edited_plan(
    association_night: Path,
) -> None:
    control = build_setup_control(association_night).control
    rows = {
        "science_a.fits": "HD_100_J3",
        "science_long_a.fits": "Old_Pointing_J3",
        "science_late_a.fits": "HD_100_J3",
    }
    updated = replace(
        control,
        data=tuple(
            replace(row, telluric_group=rows[row.filename]) if row.filename in rows else row
            for row in control.data
        ),
    )

    report = validate_control_file(updated)

    assert any(
        item.code == "incompatible-telluric" and "multiple telluric groups" in item.message
        for item in report.errors
    )


def test_setup_rejects_output_paths_that_overwrite_inputs(association_night: Path, capsys) -> None:
    night = association_night
    rules = _write_overrides(night, "# reviewed\n")
    for path in (rules, night / "raw" / "science_a.fits"):
        before = path.read_bytes()
        assert main(["setup", str(night), "-o", str(path), "--overwrite"]) == 2
        assert "Setup output must be outside raw/" in capsys.readouterr().err
        assert path.read_bytes() == before
