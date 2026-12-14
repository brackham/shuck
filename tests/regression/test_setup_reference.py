"""Replay the private observing inventories without running a numerical stage."""

import os
import tomllib
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest

from shuck.control import FrameType, RawFrameKind, build_setup_control, parse_control_file
from shuck.io import FITS_SUFFIXES


@pytest.mark.regression
@pytest.mark.parametrize(
    "night,science,standards,sky,exclusion",
    [
        ("260406", 26, 14, 42, "TOI3884.00030.a.fits"),
        ("260427", 46, 29, 75, "K2-3.00014.a.fits"),
        ("260428", 13, 11, 24, None),
    ],
)
def test_setup_inventory(tmp_path, night, science, standards, sky, exclusion):
    location = os.environ.get("SHUCK_REFERENCE_DATA")
    if not location:
        pytest.skip("set SHUCK_REFERENCE_DATA to the reviewed 260406 observing directory")
    root = Path(location).resolve()
    source = root if night == "260406" else root.parent / night
    plan = source / f"{night}.shuck"
    rules = source / f"{night}.overrides.toml"
    if not (plan.is_file() and rules.is_file() and (source / "raw").is_dir()):
        pytest.skip(f"requires the private {night} raw inventory and reviewed setup files")
    reviewed = parse_control_file(plan)
    scratch = tmp_path / night
    raw = scratch / "raw"
    raw.mkdir(parents=True)
    for path in (source / "raw").iterdir():
        if path.is_file() and path.suffix.casefold() in FITS_SUFFIXES:
            (raw / path.name).symlink_to(path)

    first = build_setup_control(scratch)
    assert tomllib.loads(first.proposed_overrides) == {}
    assert all(f.kind is not RawFrameKind.AMBIGUOUS for f in first.classifications)
    assert first.control.calibrations == reviewed.calibrations
    assert first.control.darks == reviewed.darks
    expected = {row.filename: row for row in reviewed.data}
    assert len(first.control.data) == len(expected)
    assert sum(r.frametype is FrameType.IGNORE and r.beam == "B" for r in first.control.data) == sky
    mismatches = Counter()
    correct = Counter()
    for row in first.control.data:
        ref = expected[row.filename]
        if exclusion and row.filename.endswith(exclusion):
            assert ref.frametype is FrameType.IGNORE and row.frametype is FrameType.SCIENCE
            continue
        assert (row.target, row.mode, row.beam, row.calib, row.dark) == (
            ref.target,
            ref.mode,
            ref.beam,
            ref.calib,
            ref.dark,
        )
        if row.frametype != ref.frametype:
            mismatches[row.target, row.frametype, ref.frametype] += 1
        else:
            correct[row.frametype] += 1
            assert row.comb_id == ref.comb_id
    # Eight reviewed Kgas standards carry DATATYPE=target on the reference night.
    if night == "260406":
        assert mismatches == {("HD_106965", FrameType.SCIENCE, FrameType.STANDARD): 8}
        assert any("both science and standard roles" in note for note in first.review_notes)
    else:
        assert not mismatches
    assert correct[FrameType.SCIENCE] == science
    assert correct[FrameType.STANDARD] == standards - mismatches.total()
    if night == "260428":
        arc = next(
            f for f in first.classifications if f.header.path.name.endswith("arc.00062.b.fits")
        )
        assert arc.header.object_name == "HIP190367" and arc.kind is RawFrameKind.ARC_OFF

    first.overrides_path.write_text(first.proposed_overrides)
    assert build_setup_control(scratch).control == first.control
    first.overrides_path.write_bytes(rules.read_bytes())
    resolved = build_setup_control(scratch)
    # The two production plans opted into on_slit separately from setup.
    assert resolved.control.extraction.background_method == "spextool"
    assert (
        replace(
            resolved.control,
            source_path=plan,
            extraction=replace(
                resolved.control.extraction, background_method=reviewed.extraction.background_method
            ),
        )
        == reviewed
    )
    assert first.overrides_path.read_bytes() == rules.read_bytes()
    assert resolved == build_setup_control(raw)
