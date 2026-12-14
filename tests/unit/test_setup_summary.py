"""Synthetic setup replays. No reduction stages or private files."""

import csv
import json
from datetime import datetime, timedelta
from pathlib import Path

import pytest
from astropy.io import fits

from shuck.cli import main
from shuck.control import build_setup_control, parse_control_file, validate_control_file
from shuck.setup_report import render_markdown, render_terminal
from shuck.setup_summary import build_setup_summary


@pytest.fixture
def night(tmp_path):
    root = tmp_path / "night"
    raw = root / "raw"
    raw.mkdir(parents=True)

    def write(name, target="Planet", role="target", *, seconds=None, **cards):
        if seconds is None:
            seconds = len(list(raw.iterdir())) * 30
        utc = datetime(2026, 1, 1, 23, 59, 30) + timedelta(seconds=seconds)
        header = dict(
            INSTRUME="iSHELL Spectrograph",
            DATATYPE=role,
            OBJECT=target,
            MJD_OBS=61041 + seconds / 86400,
            DATE_OBS=utc.date().isoformat(),
            TIME_OBS=utc.time().isoformat(),
            BEAM="A",
            XDTILT="J3",
            SLIT="0.75",
            ITIME=10.0,
            NDR=4,
            CO_ADDS=2,
            TCS_AM=1.1,
            TCS_RA="01:23:45",
            TCS_DEC="-05:16:20",
        )
        header.update(cards)
        fits.PrimaryHDU(
            header=fits.Header({k: v for k, v in header.items() if v is not None})
        ).writeto(raw / name)

    return root, write


def _rules(root, text):
    (root / "night.overrides.toml").write_text(text)


def _summary(root):
    return build_setup_summary(build_setup_control(root))


def _concerns(s, category):
    return [c for c in s["concerns"] if c["category"] == category]


def _calibration(write, mode="J3"):
    for name, label in (("flat", "QTH"), ("on", "ThAr on"), ("off", "ThAr off")):
        write(
            f"{mode}_{name}.fits",
            label,
            "calibration",
            XDTILT=mode,
            BEAM="B" if name == "off" else "A",
        )


def test_blocks_follow_time_and_visits_not_reduction_membership(night):
    root, write = night
    write("z.fits")
    write("b.fits", BEAM="B", TCS_AM=1.4)
    write("cut.fits", ITIME=30, NDR=8, CO_ADDS=1, TCS_AM=1.5)
    write("a.fits", ITIME=30, NDR=8, CO_ADDS=1, TCS_AM=1.2)
    _calibration(write)
    write("again.fits")
    write("other.fits", "Other")
    write("return.fits")
    write("mode.fits", XDTILT="Kgas")
    write("role.fits", role="standard", XDTILT="Kgas")
    write("slit.fits", role="standard", XDTILT="Kgas", SLIT="0.375")
    _rules(root, '[files."cut.fits"]\nframetype="ignore"\n[files."a.fits"]\ncomb_id="split"')
    s = _summary(root)
    first, *rest = s["blocks"]
    assert first["files"] == ["z.fits", "b.fits", "cut.fits", "a.fits"]
    assert [first[k] for k in ("observed", "a", "b", "active", "excluded")] == [4, 3, 1, 2, 1]
    assert first["recorded_s"] == 100 and first["planned_s"] == 50
    assert first["elapsed_s"] == 90
    assert first["first_utc"] == "2026-01-01T23:59:30"
    assert first["last_utc"] == "2026-01-02T00:01:00"
    assert first["mean_airmass"] == pytest.approx(1.3)
    assert (first["min_airmass"], first["max_airmass"]) == (1.1, 1.5)
    assert (first["ra"], first["dec"]) == ("01:23:45", "-05:16:20")
    assert first["configurations"] == [
        dict(itime_s=10, ndr=4, coadds=2, observed=2, active=1),
        dict(itime_s=30, ndr=8, coadds=1, observed=2, active=1),
    ]
    assert [b["boundary"] for b in rest] == [
        "interruption",
        "shuck_object",
        "shuck_object",
        "mode",
        "observing_role",
        "slit",
    ]
    assert s["sequence"][1]["ids"] == ["C01"]
    p, split, *_ = s["products"]
    assert p["blocks"] == ["B01", "B02", "B04"] and p["planned_s"] == 60
    assert p["files"] == ["z.fits", "again.fits", "return.fits"]
    assert split["blocks"] == ["B01"] and split["comb_id"] == "split"
    assert _concerns(s, "mixed_roles")[0]["status"] == "review"
    assert _concerns(s, "telluric")[-1]["candidates"] == ["Planet_Kgas"]
    assert "2026-01-01 23:59:30–2026-01-02 00:01:00" in render_markdown(s)


def test_only_gap_beyond_integration_splits_visits(night):
    root, write = night
    write("a.fits", ITIME=300)
    write("b.fits", seconds=900)
    write("c.fits", seconds=1221)
    s = _summary(root)
    assert [b["files"] for b in s["blocks"]] == [["a.fits", "b.fits"], ["c.fits"]]
    assert s["blocks"][1]["boundary"] == "gap"
    assert s["products"][0]["planned_s"] == 640


def test_incomplete_metadata_and_time_fallbacks(night):
    root, write = night
    write(
        "f10.fits",
        MJD_OBS=None,
        DATE_OBS=None,
        ITIME=None,
        BEAM="B",
        TCS_AM=None,
        TCS_RA=None,
        TCS_DEC=None,
    )
    write("f2.fits", TIME_OBS=None, TCS_RA=None, TCS_DEC=None)
    s = _summary(root)
    (b,) = s["blocks"]
    assert s["order"] == "filename" and b["files"] == ["f2.fits", "f10.fits"]
    assert b["first_utc"] and b["last_utc"] is b["elapsed_s"] is None
    assert b["ra"] is b["dec"] is b["mean_airmass"] is b["recorded_s"] is None
    assert b["planned_s"] == 20 and s["products"][0]["mean_airmass"] == 1.1
    write("f11.fits", CO_ADDS=None, TCS_AM="not available")
    s = _summary(root)
    assert s["products"][0]["planned_s"] is None
    assert "Natural filename order" in render_markdown(s)
    json.dumps(s, allow_nan=False)


def test_complete_dates_can_restore_visit_order_without_reordering_plan(night):
    root, write = night
    write("second.fits", MJD_OBS=None, seconds=0)
    write("first.fits", seconds=30)
    result = build_setup_control(root)
    assert result.control.data[0].filename == "first.fits"
    s = build_setup_summary(result)
    assert s["order"] == "UTC" and s["blocks"][0]["files"] == ["second.fits", "first.fits"]


def test_unresolved_is_not_a_routine_exclusion(night):
    root, write = night
    write("missing.fits", role=None, BEAM="B")
    write("conflict.fits", role=None)
    write("b.fits", BEAM="B")
    write("cut.fits")
    write("beam.fits", BEAM=None)
    _rules(root, '[files."cut.fits"]\nframetype="ignore"')
    s = _summary(root)
    assert s["counts"]["ignored"] == 5
    assert s["counts"]["unresolved_roles"] == 2
    assert s["counts"]["decisions"] == 2
    assert s["counts"]["blocking"] == 0
    assert validate_control_file(build_setup_control(root).control).ok
    for category, names in (
        ("classification", ["missing.fits", "conflict.fits"]),
        ("exclusion", ["cut.fits"]),
        ("b_beam", ["b.fits"]),
        ("invalid_beam", ["beam.fits"]),
    ):
        (c,) = _concerns(s, category)
        assert c["files"] == names
        assert all(s["exposures"][name]["exclusion"] == category for name in names)
    assert "Check ignored files first" in render_markdown(s)
    assert "unresolved classification" in render_terminal(s)
    assert "missing.fits" in render_markdown(s)
    assert "ignore" == s["exposures"]["missing.fits"]["shuck_frametype"]
    assert "ambiguous" == s["exposures"]["missing.fits"]["shuck_role"]


def test_unidentified_active_target_and_ungrouped_inputs(night):
    root, write = night
    write("unknown.fits", target=None)
    write("flat.fits", "QTH", "calibration")
    write("bad_dark.fits", "dark", "calibration", NDR=None)
    s = _summary(root)
    (identity,) = _concerns(s, "identity")
    assert identity["status"] == "blocking" and len(identity["note_indices"]) == 2
    assert s["counts"]["products"] == 0
    assert _concerns(s, "incomplete_dark")[0]["files"] == ["bad_dark.fits"]
    (c,) = s["calibrations"]
    assert not c["complete"] and c["flat"] == ["flat.fits"] and c["id"] is None
    for category in ("calibration", "dark", "telluric"):
        assert _concerns(s, category)[0]["status"] == "blocking"


def test_candidates_and_evidence_consolidated_per_group(night):
    root, write = night
    _calibration(write)
    _calibration(write, "Kgas")
    write("dark.fits", "dark", "calibration")
    write("long_dark.fits", "dark", "calibration", ITIME=20)
    names = [f"target{i}.fits" for i in range(14)]
    for name in names:
        write(name)
    for star in ("Z", "A"):
        write(star + ".fits", star, "standard")
    s = _summary(root)
    (c,) = _concerns(s, "telluric")
    assert c["files"] == names and c["count"] == 14
    assert c["candidates"] == ["A_J3", "Z_J3"] == s["products"][0]["candidates"]
    assert len(c["note_indices"]) == 14
    for name, i in zip(names, c["note_indices"], strict=True):
        assert name in s["review_notes"][i]
    assert s["counts"]["decisions"] == 3 and s["counts"]["blocking"] == 1
    assert len(_concerns(s, "stellar_parameters")) == 2
    assert len(_concerns(s, "small_dark")) == 2
    cal, unused = s["calibrations"]
    assert cal["complete"] and cal["arc_off"] == ["J3_off.fits"]
    assert cal["groups"] == ["Planet_J3", "Z_J3", "A_J3"] and not unused["used"]
    dark, unused = s["darks"]
    assert dark["groups"] == cal["groups"] and dark["used"] and not unused["used"]
    assert "14 files" in render_terminal(s)
    assert render_markdown(s).count("Set telluric_group") == 1


def test_provenance_is_per_field_even_when_values_match(night):
    root, write = night
    _calibration(write)
    write("dark.fits", "dark", "calibration")
    write("one.fits")
    write("two.fits")
    write("star.fits", "Old")
    _rules(
        root,
        """[objects."Star"]
frametype="standard"
bmag=9.2
vmag=9.1
[files."star.fits"]
object="Star"
[files."one.fits"]
dark="D01"
telluric_group="Star_J3"
[associations."Planet_J3"]
telluric_group="Star_J3"
""",
    )
    s = _summary(root)
    one, two, star = [s["exposures"][n + ".fits"] for n in ("one", "two", "star")]
    assert star["object"] == "Old" and star["shuck_object"] == "Star"
    assert star["rules"] == dict(object='[files."star.fits"]', frametype='[objects."Star"]')
    assert star["header_role"] == "science" and star["shuck_role"] == "standard"
    assert one["sources"]["dark"] == '[files."one.fits"]'
    assert two["sources"]["dark"] == "automatic"
    assert one["sources"]["telluric_group"] == '[files."one.fits"]'
    assert two["sources"]["telluric_group"] == '[associations."Planet_J3"]'
    assert len(s["products"][0]["assignments"]["telluric_group"]) == 2
    (std,) = s["standards"]
    assert std["missing"] == ["rv_kms"] and std["parameters"]["bmag"] == 9.2
    assert std["science_groups"] == ["Planet_J3"]
    (c,) = _concerns(s, "stellar_parameters")
    assert c["status"] == "blocking" and c["id"] in s["products"][0]["concerns"]
    assert s["counts"]["decisions"] == 1
    _rules(
        root, (root / "night.overrides.toml").read_text().replace("vmag=9.1", "vmag=9.1\nrv_kms=0")
    )
    assert _summary(root)["counts"]["decisions"] == 0


def test_cli_consistency_preservation_and_reruns(night, capsys):
    root, write = night
    write("planet.fits")
    write("star.fits", "Star", "standard")
    write("icm.project.260101.arc.00062.b.fits", "Star", "calibration", ARG_LAMP="Off", BEAM="B")
    (root / "proc").mkdir()
    product = root / "proc" / "saved.fits"
    product.write_bytes(b"unchanged")
    inputs = {p: p.read_bytes() for p in root.rglob("*.fits")}
    assert main(["setup", str(root), "--write-log"]) == 0
    md = root / "night.setup.md"
    js = root / "night.setup.json"
    plan = root / "night.shuck"
    log = root / "night.obslog.csv"
    s = json.loads(js.read_text())
    assert s["schema_version"] == 1
    assert render_terminal(s) in capsys.readouterr().out
    assert md.read_text() == render_markdown(s)
    assert "arc_off" in md.read_text() and "OBJECT='Star'" in md.read_text()
    assert s["products"][0]["assignments"]["telluric_group"] == [
        {"value": "Star_J3", "source": "automatic", "count": 1}
    ]
    with log.open() as f:
        for row in csv.DictReader(f):
            for key in (k for k in row if k.startswith("shuck_")):
                assert s["exposures"][row["filename"]][key] == row[key]
    result = build_setup_control(root)
    assert parse_control_file(plan) == result.control
    assert s["review_notes"] == list(result.review_notes)
    assert sorted(i for c in s["concerns"] for i in c["note_indices"]) == list(
        range(len(result.notes))
    )
    before = {p: p.read_bytes() for p in (md, js, plan, log)}
    assert main(["setup", str(root / "raw")]) == 0
    assert all(p.read_bytes() == data for p, data in before.items())
    _rules(root, '[files."planet.fits"]\nframetype="ignore"')
    assert main(["setup", str(root)]) == 0
    assert json.loads(js.read_text())["counts"]["products"] == 0
    assert "planet.fits" in md.read_text() and md.read_bytes() != before[md]
    assert log.read_bytes() == before[log]
    assert all(p.read_bytes() == data for p, data in inputs.items())


def test_report_destinations_and_custom_paths(night, tmp_path: Path):
    root, write = night
    write("planet.fits")
    md = root / "night.setup.md"
    md.symlink_to(root / "raw" / "planet.fits")
    assert main(["setup", str(root)]) == 2
    assert not (root / "night.shuck").exists()
    md.unlink()
    assert main(["setup", str(root), "-o", str(md)]) == 2
    assert main(["setup", str(root), "--overrides", str(md)]) == 2
    args = [
        "setup",
        str(root),
        "-o",
        str(tmp_path / "custom.shuck"),
        "--overrides",
        str(tmp_path / "rules.toml"),
    ]
    assert main(args) == 0
    assert "../custom.shuck" in md.read_text() and "../rules.toml" in md.read_text()
    assert main(args) == 2
    assert main([*args, "--overwrite"]) == 0
    assert not (root / "night.obslog.csv").exists()
