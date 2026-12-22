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

from shuck import cli, pipeline
from shuck.control import DataFrame, FrameType, parse_control_file, write_control_file
from shuck.provenance import plan_digest
from shuck.qa_organize import plan_organization
from shuck.qa_paths import QAPaths, diagnostic_pair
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
    assert len(pages) == 12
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
    assert len(list((qa / "calibrations").glob("*.html"))) == 2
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


def test_refresh_legacy_merge_updates_png_beside_unchanged_measurements(archive):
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
    assert (qa / "merge_visit 1.png").stat().st_size > 1000
    generate_report(archive)
    assert 'href="../merge_visit%201.png">PNG</a>' in (qa / "science/visit 1.html").read_text()
    assert not list(qa.rglob("refreshed"))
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


def test_organize_preview_and_archive_integrity(archive, capsys):
    root = archive.source_path.parent
    qa = root / "qa"
    user_file = qa / "observer notes.png"
    user_file.write_bytes(b"private notes")
    historical = qa / "extraction_not-planned.json"
    put_json(historical, {"input_file": "not-planned.fits", "order_count": 32})
    omitted = qa / "extraction_omit.json"
    put_json(omitted, {"input_file": "omit.fits", "order_count": 32})
    summary = root / "proc/shuck_pipeline_summary.json"
    old = {
        "through": "merge",
        "qa_files": ["/old/night/qa/extraction_late.png"],
        "control_file": "/old/night/test.shuck",
        "runtime_seconds": 44,
    }
    put_json(summary, old)
    timestamp = summary.stat().st_mtime_ns
    plan = plan_organization(archive)
    expected = {dst: src.read_bytes() for src, dst in plan.moves.items()}
    before = hashes(p for p in root.rglob("*") if p.is_file())
    args = ["qa", str(archive.source_path), "--organize"]
    assert cli.main([*args, "--dry-run"]) == 0
    assert hashes(p for p in root.rglob("*") if p.is_file()) == before
    assert "observer notes.png" in capsys.readouterr().err
    assert cli.main(args) == 0
    assert all(dst.read_bytes() == content for dst, content in expected.items())
    assert all(not p.exists() for p in plan.moves)
    assert (qa / "diagnostics/extraction/visit 1/extraction_late.a.png").is_file()
    assert (qa / "diagnostics/extraction/visit 1/extraction_omit.json").is_file()
    assert (qa / "diagnostics/unassigned/extraction/extraction_not-planned.json").is_file()
    assert "extraction_not-planned.json" in (qa / "extractions/index.html").read_text()
    assert "extraction_omit.json" in (qa / "extractions/index.html").read_text()
    assert set(p.name for p in qa.iterdir() if p.is_file()) == {"index.html", user_file.name}
    current = json.loads(summary.read_text())
    assert current == {
        **old,
        "qa_files": ["../qa/diagnostics/extraction/visit 1/extraction_late.a.png"],
    }
    assert summary.stat().st_mtime_ns == timestamp
    after = hashes(p for p in root.rglob("*") if p.is_file())
    assert all(
        after[p] == digest for p, digest in before.items() if p not in plan.moves and p != summary
    )
    assert cli.main(args) == 0 and cli.main(args[:2]) == 0
    assert hashes(p for p in root.rglob("*") if p.is_file()) == after


def test_collision_preserves_both_pairs_and_manifest(archive):
    paths = QAPaths.from_control(archive)
    src = paths.root / "extraction_late.png"
    dest, sidecar = diagnostic_pair(paths.prefix("extraction", "late.a", "visit 1"))
    dest.parent.mkdir(parents=True)
    dest.write_bytes(b"different exposure")
    plan = plan_organization(archive)
    assert plan.conflicts
    assert src not in plan.moves and src.with_suffix(".json") not in plan.moves
    plan.apply()
    assert dest.read_bytes() == b"different exposure" and src.read_bytes() == b"existing QA"
    assert not sidecar.exists()
    # An interrupted copy that already has identical bytes can finish on retry.
    dest.write_bytes(src.read_bytes())
    plan = plan_organization(archive)
    assert not plan.conflicts
    plan.apply()
    assert not src.exists() and sidecar.is_file()


def test_ambiguous_recorded_membership_preserved_as_unassigned(archive):
    root = archive.source_path.parent
    put_json(
        root / "qa/combination_previous.json",
        {"input_files": ["late.a.fits"], "scale_factors": [1]},
    )
    plan = plan_organization(archive)
    dest = plan.moves[root / "qa/extraction_late.json"]
    assert (
        dest.relative_to(root / "qa").as_posix()
        == "diagnostics/unassigned/extraction/extraction_late.a.json"
    )
    assert any("multiple recorded groups" in n for n in plan.messages)


@pytest.mark.parametrize("organized", [False, True])
def test_reused_extraction_manifest_records_discovered_pair(archive, monkeypatch, organized):
    root = archive.source_path.parent
    if organized:
        plan_organization(archive).apply()
    row = next(f for f in archive.data if f.filename == "late.a.fits")
    control = replace(
        archive, data=(row,), extraction=replace(archive.extraction, background_method="on_slit")
    )
    monkeypatch.setattr(pipeline, "load_ishell_detector_calibration", lambda *a: None)
    monkeypatch.setattr(
        pipeline, "load_flat_info", lambda *a: SimpleNamespace(plate_scale_arcsec_per_pixel=0.12)
    )
    monkeypatch.setattr(pipeline, "read_ishell_raw_metadata", lambda *a, **k: None)
    monkeypatch.setattr(pipeline, "read_extracted_exposure", lambda *a, **k: object())
    result = pipeline.run_pipeline(control, through="extract", reuse_extractions=True)
    assert len(result.qa_files) == 2
    if organized:
        assert all(p.parent == root / "qa/diagnostics/extraction/visit 1" for p in result.qa_files)
    else:
        assert all(p.parent == root / "qa" for p in result.qa_files)
    entries = json.loads(result.summary_file.read_text())["qa_files"]
    assert all(not Path(path).is_absolute() for path in entries)
    assert tuple((result.summary_file.parent / p).resolve() for p in entries) == result.qa_files


def test_empty_night_category_navigation_and_reserved_group_id(archive):
    root = archive.source_path.parent
    reserved = replace(archive, data=(replace(archive.data[0], comb_id="index"),))
    generate_report(reserved)
    qa = root / "qa"
    assert "groups/index.html" in (qa / "science/index.html").read_text()
    assert 'href="../index.html"' in (qa / "science/groups/index.html").read_text()
    for category in ("science", "standard", "extractions", "calibrations"):
        assert "Night overview" in (qa / category / "index.html").read_text()
        assert f"{category}/index.html" in (qa / "index.html").read_text()


def test_distinct_legacy_aliases_are_both_retained(archive):
    qa = QAPaths.from_control(archive).root
    src = qa / "extraction_late.a.png"
    src.write_bytes(b"other image")
    plan = plan_organization(archive)
    assert plan.conflicts
    assert not any(p.name.startswith("extraction_late") for p in plan.moves)
    plan.apply()
    assert (
        src.read_bytes() == b"other image"
        and (qa / "extraction_late.png").read_bytes() == b"existing QA"
    )


def test_fresh_merge_writer_uses_organized_paths(archive):
    from shuck.merge import MergedSpectrum
    from shuck.qa import write_merge_qa

    paths = QAPaths.from_control(archive)
    wave = np.linspace(1.1, 1.2, 30)
    product = MergedSpectrum(wave, 2 * wave, wave, np.zeros(len(wave), dtype=int), (400,), ())
    pair = write_merge_qa(product, paths.prefix("merge", "visit 2"))
    assert all(p.is_file() and p.parent == paths.root / "diagnostics/merge" for p in pair)
    assert paths.discover("merge", "visit 2") == pair
    assert not (paths.root / "merge_visit 2.png").exists()


def test_scientific_companions_from_legacy_products(archive):
    """Exercise generation, offline navigation, FITS immutability and stale-cache handling."""
    root = archive.source_path.parent
    proc, qa = root / "proc", root / "qa"
    # No telluric multiplier or merged FITS required for clean-order comparisons.
    path = proc / "visit 1.corrected.fits"
    primary = fits.PrimaryHDU()
    primary.header.update(SCIGRP="visit 1", STDGRP="std", AMDIFF=0.25)
    hdus = [primary]
    for i in range(12):
        w = 2.23 + 0.003 * i + np.linspace(0, 0.004, 210)
        flux = 1e-13 * (1 + 0.09 * np.cos(2 * np.pi * np.arange(len(w)) / len(w)))
        hdus.append(
            fits.BinTableHDU.from_columns(
                [
                    fits.Column(name=k, format=form, array=v)
                    for k, form, v in (
                        ("WAVELENGTH", "D", w),
                        ("FLUX", "D", flux),
                        ("UNCERTAINTY", "D", flux / 100),
                        ("MASK", "I", np.zeros_like(w)),
                    )
                ],
                name=f"ORDER{224 + i}",
            )
        )
    fits.HDUList(hdus).writeto(path)
    combined = proc / "visit 1.combined.fits"
    with fits.open(combined, mode="append") as hdus_combined:
        hdus_combined.append(hdus[1].copy())
    input_hashes = hashes(root.rglob("*.fits"))
    generate_report(archive, refresh_plots=True)
    pages = {}
    for p in qa.rglob("*.html"):
        parser = Links()
        parser.feed(p.read_text())
        pages[p] = parser
    for p, doc in pages.items():
        for ref in doc.refs:
            u = urlsplit(ref)
            assert not u.scheme and not u.netloc and not ref.startswith("/")
            dest = (p.parent / unquote(u.path)).resolve() if u.path else p
            assert dest.is_file()
            if u.fragment:
                assert unquote(u.fragment) in pages[dest].anchors
    product = qa / "science/visit 1.html"
    content = product.read_text()
    assert content.index('id="merged"') < content.index('id="absolute"')
    assert 'href="../combination_visit%201.png">PNG</a>' in content
    assert not list(qa.rglob("refreshed"))
    assert "Coherent order modulation" in content and "Experimental" in content
    assert "Coherent order modulation" in (qa / "index.html").read_text()
    assert 'href="#extractions"' in content
    assert "exposures_std.png" in (qa / "standard/std.html").read_text()
    companion = qa / "diagnostics/telluric/continuum_visit 1.json"
    record = json.loads(companion.read_text())
    assert (
        record["provenance"]["inputs"]["../proc/visit 1.corrected.fits"]["bytes"]
        == path.stat().st_size
    )
    assert record["provenance"]["settings"]["transmission_gt"] == 0.90
    assert len(record["provenance"]["transmission_windows_sha256"]) == 64
    assert record["flags"][0]["value"] == record["contrast_pct"]
    assert hashes(input_hashes) == input_hashes
    before = hashes(qa.rglob("*.*"))
    generate_report(archive)
    assert hashes(before) == before
    # A changed FITS timestamp invalidates the sidecar even with the same file size.
    path.touch()
    generate_report(archive)
    assert "continuum_visit%201.png" not in product.read_text()
    assert "inputs or metric version changed" in product.read_text()
    assert hashes(input_hashes) == input_hashes
