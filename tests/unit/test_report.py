"""Offline QA archives with shared dependencies, mixed provenance and partial visits."""

import hashlib
import json
from dataclasses import replace
from html.parser import HTMLParser
from pathlib import Path
from types import SimpleNamespace
from urllib.parse import unquote, urlsplit

import numpy as np
import pytest
from astropy.io import fits

from shuck import cli
from shuck.control import DataFrame, FrameType, parse_control_file, write_control_file
from shuck.provenance import plan_digest
from shuck.report import generate_report
from shuck.report_data import collect


def put_json(path, data):
    path.write_text(json.dumps(data))


def primary(path, history=(), **values):
    hdu = fits.PrimaryHDU()
    hdu.header.update(values)
    for line in history:
        hdu.header.add_history(line)
    hdu.writeto(path)


@pytest.fixture
def archive(tmp_path):
    night = tmp_path / "night #1 & friends"
    raw, proc, qa = (night / name for name in ("raw", "proc", "qa"))
    for d in (raw, proc, qa):
        d.mkdir(parents=True)
    sample = parse_control_file(Path(__file__).parents[2] / "examples/260406.shuck")
    key, target = "visit 1", 'Star <& "x">'
    rows = tuple(
        DataFrame(
            name,
            role,
            target if role != FrameType.STANDARD else "HD 1",
            "J3",
            beam,
            "C01",
            "D01",
            group,
            std,
        )
        for name, role, beam, group, std in [
            ("late.a.fits", FrameType.SCIENCE, "A", key, "std"),
            ("early #1.a.fits", FrameType.SCIENCE, "A", key, "std"),
            ("omit.fits", FrameType.SCIENCE, "A", key, "std"),
            ("ignored.fits", FrameType.IGNORE, "B", None, None),
            ("second.fits", FrameType.SCIENCE, "A", "visit 2", "std"),
            ("standard.fits", FrameType.STANDARD, "A", "std", None),
        ]
    )
    control = replace(
        sample,
        source_path=night / "recipe.shuck",
        data=rows,
        calibrations=sample.calibrations[:1],
        darks=sample.darks[:1],
        standards=(replace(sample.standards[0], target="HD 1"),),
    )
    write_control_file(control, control.source_path)
    for name, time, itime, coadds in [
        ("late.a.fits", "04:30:00", 10, 3),
        ("early #1.a.fits", "04:00:00", 6, 2),
        ("omit.fits", "04:45:00", 100, 1),
        ("ignored.fits", "04:50:00", 500, 1),
    ]:
        primary(
            raw / name,
            ITIME=itime,
            CO_ADDS=coadds,
            TCS_AM=1.23,
            DATE_OBS="2026-04-27",
            TIME_OBS=time,
            INSTRUME="iSHELL",
        )
    files = ["late.a.fits", "early #1.a.fits"]
    primary(proc / f"{key}.combined.fits", [f"INPUT {n} SCALE 1.2" for n in files], NINPUTS=2)
    primary(proc / "late.a.extracted.fits", STAGE="EXTRACTED", BGMETHOD="on_slit", BGFALL=True)
    primary(proc / "early #1.a.extracted.fits", STAGE="EXTRACTED")
    primary(proc / "std.telluric.fits", BMAG=9.25, VMAG=9.1, CATRV=0.0)
    put_json(
        qa / f"combination_{key}.json",
        {"input_files": files, "median_signal_to_noise": {"414": 22}},
    )
    put_json(
        qa / "extraction_late.json",
        {"input_file": "late.a.fits", "trace_rms_arcsec": {"414": 0.01}},
    )
    (qa / "extraction_late.png").write_bytes(b"existing QA")
    put_json(qa / f"merge_{key}.json", {"median_signal_to_noise": 25.0})
    return control


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.refs = []
        self.anchors = set()
        self.images = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        for key in ("href", "src"):
            if key in attrs:
                self.refs.append(attrs[key])
        if "id" in attrs:
            self.anchors.add(attrs["id"])
        if tag == "img":
            self.images.append(attrs["src"])


def hashes(paths):
    return {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def test_group_inventory_and_observation_totals(archive):
    night = collect(archive)
    group = night.groups["visit 1"]
    assert group.obs.count == 2 and group.obs.seconds == 42
    assert group.obs.airmass == 1.23
    assert [x.name for x in group.exposures] == ["early #1.a.fits", "late.a.fits"]
    early, late = group.exposures
    assert early.method == "spextool (legacy)" and late.geometry == "Fallback"
    assert late.metric("trace_rms_arcsec") == 0.01 and late.scale == 1.2
    assert group.planned_only == ["omit.fits"]
    assert group.merged_snr == 25 and group.combined_snr == 22
    assert night.groups["visit 2"].obs.count is None
    assert night.groups["visit 2"].obs.seconds is None
    assert night.groups["std"].stellar["CATRV"] == 0
    assert all(g.calibrations == ["C01"] for g in night.groups.values())


def test_portable_report_cli_integrity_and_idempotence(archive, monkeypatch, capsys):
    monkeypatch.setattr(cli, "run_pipeline", lambda *a, **k: pytest.fail("report ran reduction"))
    root = archive.source_path.parent
    original = hashes(p for p in root.rglob("*") if p.is_file())
    assert cli.main(["qa", str(archive.source_path)]) == 0
    qa = root / "qa"
    assert str(qa / "index.html") in capsys.readouterr().out
    pages = {}
    for p in qa.rglob("*.html"):
        doc = Links()
        doc.feed(p.read_text())
        pages[p] = doc
    assert len(pages) == 8
    index = (qa / "index.html").read_text()
    assert "2026-04-27 04:00:00" in index and "2026-04-27 04:30:00" in index
    for path, doc in pages.items():
        for ref in doc.refs:
            link = urlsplit(ref)
            assert not link.scheme and not link.netloc and not ref.startswith("/")
            dest = (path.parent / unquote(link.path)).resolve() if link.path else path
            assert dest.is_file(), (path, ref)
            if link.fragment:
                assert unquote(link.fragment) in pages[dest].anchors
    text = (qa / "science/visit 1.html").read_text()
    assert "Star &lt;&amp; &quot;x&quot;&gt;" in text
    assert "extraction_late.png" not in text
    assert "../extraction_late.png" in pages[qa / "extractions/visit 1.html"].images
    assert len(list((qa / "calibrations").glob("*.html"))) == 1
    assert "visit%201.html" in (qa / "standard/std.html").read_text()
    assert "visit%202.html" in (qa / "standard/std.html").read_text()
    assert "Figure unavailable" in (qa / "science/visit 2.html").read_text()
    rendered = hashes(p for p in qa.rglob("*") if p.is_file())
    assert generate_report(archive) == qa / "index.html"
    assert hashes(rendered) == rendered and hashes(original) == original


def test_stale_plan_and_partial_run(archive):
    root = archive.source_path.parent
    summary = root / "proc/shuck_pipeline_summary.json"
    put_json(
        summary,
        {"through": "calibrate", "combined_files": [], "control_sha256": plan_digest(archive)},
    )
    night = collect(archive)
    assert any("outside the latest run" in m for m in night.issues)
    assert not any("fingerprint unavailable" in m for m in night.issues)
    changed = replace(archive, extraction=replace(archive.extraction, background_method="on_slit"))
    assert any("may be stale" in m for m in collect(changed).issues)


def test_shuckit_runs_report_only_after_science(archive, monkeypatch, capsys):
    monkeypatch.setattr(cli, "_preflight_control", lambda p: archive)
    monkeypatch.setattr(
        cli, "run_pipeline", lambda *a, **k: SimpleNamespace(summary_file="summary.json")
    )
    assert cli.shuckit_main([str(archive.source_path)]) == 0
    assert "Wrote QA report" in capsys.readouterr().out

    def fail(*args, **kwargs):
        raise OSError("permission denied")

    monkeypatch.setattr(cli, "generate_report", fail)
    assert cli.shuckit_main([str(archive.source_path)]) == 2
    assert "shuck qa" in capsys.readouterr().err


def test_refresh_merged_from_saved_arrays_preserves_originals(archive):
    root = archive.source_path.parent
    qa = root / "qa"
    fits_path = root / "proc/visit 1.merged.fits"
    primary_hdu = fits.PrimaryHDU()
    for n in ("early #1.a.fits", "late.a.fits"):
        primary_hdu.header.add_history(f"SCIENCE {n}")
    wave = np.linspace(1.1, 1.2, 30)
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name=k, format="D", array=v)
            for k, v in (
                ("WAVELENGTH", wave),
                ("FLUX", 2 * wave),
                ("UNCERTAINTY", wave),
                ("MASK", 0 * wave),
            )
        ],
        name="SPECTRUM",
    )
    fits.HDUList([primary_hdu, table]).writeto(fits_path)
    original = hashes([fits_path, qa / "merge_visit 1.json"])
    generate_report(archive, refresh_plots=True)
    assert (qa / "spectral-plots/merge_visit 1.png").stat().st_size > 1000
    generate_report(archive)
    assert "spectral-plots/merge_visit%201.png" in (qa / "science/visit 1.html").read_text()
    assert hashes(original) == original


def test_partial_log_and_legacy_metrics(archive):
    root = archive.source_path.parent
    (root / "raw/late.a.fits").unlink()
    qa = root / "qa"
    put_json(
        qa / "extraction_late.json",
        {
            "input_file": "late.a.fits",
            "median_signal_to_noise": 9.5,
            "finite_flux_fraction": {"400": 0.7, "410": 0.9},
        },
    )
    group = collect(archive).groups["visit 1"]
    assert group.obs.count == 2 and group.obs.seconds is None
    unknown = next(e for e in group.exposures if e.name == "late.a.fits")
    assert unknown.metric("median_signal_to_noise") == 9.5
    assert unknown.failed == pytest.approx(0.2)
    archive.source_path.with_suffix(".obslog.csv").write_text(
        "filename,DATE_OBS,TIME_OBS,ITIME,CO_ADDS,TCS_AM\nlate.a.fits,2026-04-27,04:30:00,10,3,1.23\n"
    )
    assert collect(archive).groups["visit 1"].obs.seconds == 42


def test_documented_observer_assumptions(archive):
    archive.source_path.with_suffix(".overrides.toml").write_text(
        '# Source: observer\n\n# Spectral type A9 V\n[objects."HD 1"]\n'
        "# Assumed velocity\nrv_kms=0\n"
    )
    html = generate_report(archive).parent / "standard/std.html"
    assert all(word in html.read_text() for word in ("Assumed velocity", "A9 V", "Correction FITS"))
