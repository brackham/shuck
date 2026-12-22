"""Night-level background selection, migration and extraction dispatch."""

import json
import tomllib
from dataclasses import replace
from unittest.mock import Mock

import pytest
from astropy.io import fits

from shuck import pipeline
from shuck.cli import main
from shuck.control import (
    ControlFileError,
    build_setup_control,
    parse_control_file,
    parse_control_text,
    parse_setup_overrides,
    render_control_file,
    validate_control_file,
)
from shuck.setup_report import render_markdown, render_terminal

ON_SLIT = '[extraction]\nbackground_method = "on_slit"\n'
REFERENCE = '[extraction]\nbackground_method = "spextool"\n'


def test_template_and_legacy_reports(night, capsys):
    root, write = night
    write("planet.fits")
    assert main(["setup", str(root)]) == 0
    template = (root / "night.overrides.toml").read_text()
    assert '# [extraction]\n# background_method = "on_slit"' in template
    assert "spextool" in template and tomllib.loads(template) == {}
    assert "Requested background: spextool (default)" in capsys.readouterr().out
    summary = json.loads((root / "night.setup.json").read_text())
    assert summary.pop("extraction") == {
        "background_method": "spextool",
        "background_method_source": "default",
    }
    # Version 2 reports from earlier releases lack the new object.
    assert "Requested background" not in render_markdown(summary)
    assert "Requested background" not in render_terminal(summary)


@pytest.mark.parametrize("explicit", [False, True])
def test_switch_and_remove_method(night, capsys, explicit):
    root, write = night
    write("planet.fits")
    write("star.fits", "Star", "standard")
    default = root / "night.overrides.toml"
    rules = root.parent / "other rules.toml" if explicit else default
    args = ["setup", str(root), "--write-log"]
    if explicit:
        default.write_text(ON_SLIT)
        args.extend(["--overrides", str(rules)])
    plan = root / "night.shuck"
    md = root / "night.setup.md"
    js = root / "night.setup.json"
    log = root / "night.obslog.csv"
    baseline = None
    for text, method, source, warn in (
        ("# reviewed\n", "spextool", "default", False),
        ("[extraction]\n", "spextool", "default", False),
        (ON_SLIT, "on_slit", "override", False),
        (REFERENCE, "spextool", "override", False),
        (ON_SLIT, "on_slit", "override", False),
        ("[extraction]\n", "spextool", "default", True),
    ):
        rules.write_text(text)
        assert parse_setup_overrides(rules).background_method == (
            method if source == "override" else None
        )
        assert main(args) == 0
        out, err = capsys.readouterr()
        if warn:
            assert "warning" in err and "default spextool" in err and str(rules) in err
            assert "[extraction]" in err and 'background_method = "on_slit"' in err
        else:
            assert not err
        label = "observer override" if source == "override" else "default"
        line = f"Requested background: {method} ({label})"
        assert line in out and f"- {line}" in md.read_text()
        summary = json.loads(js.read_text())
        assert summary.pop("extraction") == {
            "background_method": method,
            "background_method_source": source,
        }
        assert rules.read_bytes() == text.encode()
        if explicit:
            assert default.read_text() == ON_SLIT
        control = parse_control_file(plan)
        assert f"background_method = {method}\n" in plan.read_text()
        assert control == parse_control_text(render_control_file(control), source_path=plan)
        if baseline is None:
            baseline = control
            original_summary = summary
            original_log = log.read_bytes()
        assert control == replace(
            baseline, extraction=replace(baseline.extraction, background_method=method)
        )
        assert summary == original_summary and log.read_bytes() == original_log
        before = {p: p.read_bytes() for p in (plan, rules, md, js, log)}
        assert main(args) == 0
        assert not capsys.readouterr().err
        assert all(p.read_bytes() == data for p, data in before.items())


@pytest.mark.parametrize(
    "text,problem",
    [
        ('extraction = "on_slit"', "must be a table"),
        ("[[extraction]]", "must be a table"),
        ("[extraction]\nbackground_width = 1.2", "background_width"),
        ("[extraction.other]", "other"),
        ("[extraction", "Could not parse override file"),
        *[
            (
                f"[extraction]\nbackground_method = {value}",
                'background_method must be the string "spextool" or "on_slit"',
            )
            for value in ('"sky"', '"ON_SLIT"', '""', "true", "1", '["on_slit"]', "{}")
        ],
    ],
)
def test_invalid_method_preserves_setup_files(night, capsys, text, problem):
    root, write = night
    write("planet.fits")
    args = ["setup", str(root), "--write-log"]
    rules = root / "night.overrides.toml"
    rules.write_text(ON_SLIT)
    assert main(args) == 0
    rules.write_text(text)
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in root.iterdir() if p.is_file()}
    with pytest.raises(ControlFileError):
        parse_setup_overrides(rules)
    assert main([*args, "--overwrite"]) == 2
    assert problem in capsys.readouterr().err
    assert all((p.read_bytes(), p.stat().st_mtime_ns) == state for p, state in before.items())


def test_alternate_rules_cannot_overwrite_night_toml(night):
    root, write = night
    write("planet.fits")
    default = root / "night.overrides.toml"
    default.write_text(ON_SLIT)
    other = root / "other.toml"
    other.write_text(REFERENCE)
    args = ["setup", str(root), "--overrides", str(other), "-o", str(default), "--overwrite"]
    assert main(args) == 2
    assert default.read_text() == ON_SLIT and other.read_text() == REFERENCE


def test_warn_only_when_replacing_selected_plan(night, capsys):
    root, write = night
    write("planet.fits")
    rules = root / "night.overrides.toml"
    rules.write_text(ON_SLIT)
    assert main(["setup", str(root)]) == 0
    plan = root / "night.shuck"
    original = plan.read_bytes()
    rules.write_text("# no selection")
    other = root / "other.shuck"
    args = ["setup", str(root), "-o", str(other)]
    assert main(args) == 0
    assert not capsys.readouterr().err
    other.write_bytes(original)
    assert main(args) == 2 and other.read_bytes() == original
    assert "warning" not in capsys.readouterr().err
    assert main([*args, "--overwrite"]) == 0
    assert f"replacing on_slit in {other}" in capsys.readouterr().err
    assert parse_control_file(other).extraction.background_method == "spextool"
    assert plan.read_bytes() == original


def test_unreadable_incomplete_or_legacy_plan_does_not_block_setup(night, capsys):
    root, write = night
    write("planet.fits")
    assert main(["setup", str(root)]) == 0
    plan = root / "night.shuck"
    initial = plan.read_bytes()
    for previous in (
        b"\xff",
        b"[extraction]\nbackground_method = on_slit\n",
        initial.replace(b"background_method = spextool\n", b""),
        initial.replace(b"background_method = spextool", b"background_method = unsupported"),
    ):
        plan.write_bytes(previous)
        assert main(["setup", str(root)]) == 0
        assert not capsys.readouterr().err and plan.read_bytes() == initial


@pytest.mark.parametrize(
    "selection,cached,reuse",
    [
        (ON_SLIT, None, False),
        (ON_SLIT, "spextool", False),
        (ON_SLIT, "on_slit", True),
        (REFERENCE, "on_slit", False),
        ("", None, True),
    ],
)
def test_plan_dispatch_and_method_aware_reuse(night, monkeypatch, selection, cached, reuse):
    root, write = night
    for label in ("QTH", "ThAr on", "ThAr off", "dark"):
        write(f"{label}.fits", label, "calibration")
    write("planet.fits")
    write("cut.fits")
    write("star.fits", "Star", "standard")
    rules = root / "night.overrides.toml"
    rules.write_text(
        '[objects."Star"]\nframetype="standard"\nbmag=7\nvmag=7\nrv_kms=1\n'
        '[files."cut.fits"]\nframetype="ignore"\n'
        '[associations."Planet_J3"]\ntelluric_group="Star_J3"\n'
    )
    baseline = build_setup_control(root)
    rules.write_text(rules.read_text() + selection)
    assert main(["setup", str(root)]) == 0
    control = parse_control_file(root / "night.shuck")
    assert validate_control_file(control).ok
    method = "on_slit" if selection == ON_SLIT else "spextool"
    assert control == replace(
        baseline.control, extraction=replace(baseline.control.extraction, background_method=method)
    )
    for stem in ("planet", "star"):
        header = fits.Header()
        if cached:
            header["BGMETHOD"] = cached
        fits.PrimaryHDU(header=header).writeto(
            root / "proc" / f"{stem}.extracted.fits", checksum=True
        )

    # Exercise the actual cache gate and both group dispatches without numerical reduction.
    for name in (
        "load_ishell_detector_calibration",
        "read_ishell_raw_metadata",
        "read_extracted_exposure",
        "build_normalized_flat",
        "build_wavelength_solution",
        "build_distortion_solution",
        "build_master_dark",
        "write_normalized_flat",
        "write_wavelength_solution",
        "write_distortion_solution",
        "write_master_dark",
        "write_flat_qa",
        "write_wavecal_qa",
        "write_rectification_qa",
        "preprocess_exposure",
        "combine_preprocessed_exposures",
        "derive_extraction_model",
        "extract_exposure",
        "write_extracted_exposure",
        "write_extraction_qa",
    ):
        monkeypatch.setattr(pipeline, name, Mock(return_value=()))
    result = pipeline.run_pipeline(control, reuse_extractions=True)
    summary = json.loads(result.summary_file.read_text())
    assert summary["background_method"] == method
    assert summary["reused_extraction_groups"] == (["Planet_J3", "Star_J3"] if reuse else [])
    calls = pipeline.preprocess_exposure.call_args_list
    expected = [] if reuse else [("planet.fits", method), ("star.fits", method)]
    assert [(c.args[0].name, c.kwargs["background_method"]) for c in calls] == expected
