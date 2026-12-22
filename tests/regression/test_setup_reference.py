"""Replay the private observing inventories without running a numerical stage."""

import json
import os
import tomllib
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest

from shuck.cli import main
from shuck.control import FrameType, RawFrameKind, build_setup_control, parse_control_file
from shuck.io import FITS_SUFFIXES
from shuck.setup_report import render_markdown
from shuck.setup_summary import build_setup_summary


@pytest.mark.regression
@pytest.mark.parametrize(
    "night,science,standards,sky,exclusion",
    [
        ("260406", 26, 14, 42, "TOI3884.00030.a.fits"),
        ("260427", 46, 29, 75, "K2-3.00014.a.fits"),
        ("260428", 13, 11, 24, None),
    ],
)
def test_setup_inventory(tmp_path, capsys, night, science, standards, sky, exclusion):
    location = os.environ.get("SHUCK_REFERENCE_DATA")
    if not location:
        pytest.skip("set SHUCK_REFERENCE_DATA to the reviewed 260406 observing directory")
    root = Path(location).resolve()
    source = root if night == "260406" else root.parent / night
    plan = source / f"{night}.shuck"
    rules = source / f"{night}.overrides.toml"
    if not (plan.is_file() and rules.is_file() and (source / "raw").is_dir()):
        pytest.skip(f"requires the private {night} raw inventory and reviewed setup files")
    scratch = tmp_path / night
    raw = scratch / "raw"
    raw.mkdir(parents=True)
    output = scratch / plan.name
    output.write_bytes(plan.read_bytes())
    reviewed = parse_control_file(output)
    for path in (source / "raw").iterdir():
        if path.is_file() and path.suffix.casefold() in FITS_SUFFIXES:
            (raw / path.name).symlink_to(path)

    first = build_setup_control(scratch)
    assert first.control.extraction.background_method == "spextool"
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

    draft = build_setup_summary(first)
    assert draft["counts"]["b_beam"] == sky
    assert draft["counts"]["unresolved_roles"] == 0
    assert draft["counts"]["decisions"] == {"260406": 6, "260427": 6, "260428": 4}[night]
    choices = {p["comb_id"]: p["matching"] for p in draft["products"]}
    assert (
        sum(len(c["candidates"]) for c in choices.values())
        == {"260406": 5, "260427": 13, "260428": 5}[night]
    )
    assert {k for k, c in choices.items() if c["status"] == "automatic"} == {
        "260406": {"WASP107_J3"},
        "260427": {"K2_3_Kgas", "K2_198_Kgas"},
        "260428": {"WASP_80_J3"},
    }[night]
    for row in reviewed.data:
        if row.frametype is FrameType.SCIENCE:
            assert choices[row.comb_id]["recommendation"] == row.telluric_group
    if night == "260406":
        assert choices["HD_106965_Kgas_science"]["status"] == "unresolved"
    if night == "260427":
        top, alternative = choices["K2_198_J3"]["candidates"]
        assert top["delta_airmass"] == pytest.approx(-0.13525)
        assert alternative["separation_deg"] == pytest.approx(100.7027, abs=0.0001)
        assert len(alternative["visit_pairs"]) == 2
        hip = choices["WASP_80_J3"]["candidates"][0]
        assert [pair["delta_min"] for pair in hip["visit_pairs"]] == pytest.approx(
            [-63.219, -28.997], abs=0.001
        )
    assert sorted(i for c in draft["concerns"] for i in c["note_indices"]) == list(
        range(len(first.review_notes))
    )
    if night == "260428":
        assert {c["scope"] for c in draft["concerns"] if c["category"] == "telluric"} == {
            "HATP12_J3",
            "HATP12_Kgas",
        }
        assert [
            choices[k]["candidates"][0]["delta_airmass"]
            for k in ("HATP12_J3", "HATP12_Kgas", "WASP_80_J3")
        ] == pytest.approx([0.33843, -0.21117, 0.084], abs=0.00001)
        assert "arc_off" in render_markdown(draft)
        assert draft["calibrations"][1]["arc_off"] == [arc.header.path.name]
        assert [d["id"] for d in draft["darks"] if d["used"]] == ["D10", "D11", "D12"]

    first.overrides_path.write_text(first.proposed_overrides)
    rerun = build_setup_control(scratch)
    assert rerun.control == first.control
    assert build_setup_summary(rerun) == draft
    first.overrides_path.write_bytes(rules.read_bytes())
    resolved = build_setup_control(scratch)
    assert first.overrides_path.read_bytes() == rules.read_bytes()
    assert resolved == build_setup_control(raw)
    summary = build_setup_summary(resolved)
    # Replay a pre-migration overwrite of the copied plan with the original TOML.
    assert main(["setup", str(scratch), "--write-log"]) == 0
    warning = capsys.readouterr().err
    assert parse_control_file(output) == resolved.control
    assert resolved.control.extraction.background_method == "spextool"
    assert first.overrides_path.read_bytes() == rules.read_bytes()
    log = scratch / f"{night}.obslog.csv"
    original_log = log.read_bytes()
    if night == "260406":
        assert not warning
        # The saved rules correct roles and an exclusion only. Require confirmation
        # of the two long gaps, then verify full equality with the archived plan.
        assert {p["comb_id"] for p in summary["products"] if not p["matching"]["selected"]} == {
            "TOI3884_J3",
            "WASP107_Kgas",
        }
        for row, ref in zip(resolved.control.data, reviewed.data, strict=True):
            assert (
                row == replace(ref, telluric_group=None)
                if ref.comb_id in {"TOI3884_J3", "WASP107_Kgas"}
                else row == ref
            )
        with first.overrides_path.open("a") as f:
            f.write(
                '\n[associations."TOI3884_J3"]\ntelluric_group="HD_106965_J3"\n'
                '[associations."WASP107_Kgas"]\ntelluric_group="HD_106965_Kgas"\n'
            )
    else:
        assert 'background_method = "on_slit"' in warning and rules.name in warning
        with first.overrides_path.open("a") as f:
            f.write('\n[extraction]\nbackground_method = "on_slit"\n')

    # Compare the entire serialized plan, including the method, at the same scratch path.
    persistent = first.overrides_path.read_bytes()
    assert main(["setup", str(scratch), "--write-log"]) == 0
    assert not capsys.readouterr().err
    assert first.overrides_path.read_bytes() == persistent
    assert parse_control_file(output) == reviewed
    assert log.read_bytes() == original_log
    report = scratch / f"{night}.setup.json"
    final = json.loads(report.read_text())
    if night == "260406":
        assert final["counts"]["decisions"] == 1
        assert final["extraction"]["background_method_source"] == "default"
    else:
        assert final == summary | {
            "extraction": {"background_method": "on_slit", "background_method_source": "override"}
        }
    paths = (output, first.overrides_path, log, report, scratch / f"{night}.setup.md")
    before = {path: path.read_bytes() for path in paths}
    assert main(["setup", str(raw), "--write-log"]) == 0
    assert not capsys.readouterr().err
    assert all(path.read_bytes() == data for path, data in before.items())
    assert summary["counts"]["blocks"] == {"260406": 8, "260427": 11, "260428": 6}[night]
    assert summary["counts"]["decisions"] == (3 if night == "260406" else 0)
    assert sum(p["active"] for p in summary["products"]) == science
    assert sum(p["active"] for p in summary["standards"]) == standards
    cuts = [r for r in summary["exposures"].values() if r["exclusion"] == "exclusion"]
    if exclusion:
        assert len(cuts) == 1 and cuts[0]["filename"].endswith(exclusion)
        assert cuts[0]["filename"] in render_markdown(summary)
    else:
        assert not cuts
    for item in summary["products"] + summary["standards"]:
        group = [r for r in reviewed.data if r.comb_id == item["comb_id"]]
        assert item["files"] == [r.filename for r in group]
        if group[0].frametype is FrameType.SCIENCE:
            assert item["matching"]["recommendation"] == group[0].telluric_group
            assert not item["matching"]["visit_conflict"]
        if night != "260406" and group[0].frametype is FrameType.SCIENCE:
            assert item["matching"]["status"] == "explicit"
            (assignment,) = item["assignments"]["telluric_group"]
            assert assignment["value"] == group[0].telluric_group
            assert assignment["source"] == f'[associations."{item["comb_id"]}"]'
    if night == "260427":
        hip = next(s for s in summary["standards"] if s["comb_id"] == "HIP190367_J3")
        assert len(hip["blocks"]) == 2 and hip["active"] == 11
        k23 = next(p for p in summary["products"] if p["comb_id"] == "K2_3_Kgas")
        assert k23["planned_s"] == pytest.approx(1374.7615)
    if night == "260406":
        assert any(c["category"] == "mixed_roles" for c in draft["concerns"])
        assert not any(c["category"] == "mixed_roles" for c in summary["concerns"])
        assert all(s["missing"] == ["bmag", "vmag", "rv_kms"] for s in summary["standards"])
