"""Native spectra and portable, display-only QA companions."""

import base64
import hashlib
import io
import json
import os
import shutil
from dataclasses import replace
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pytest
from astropy.io import fits
from PIL import Image, ImageChops, PngImagePlugin

from shuck import qa_spectral, report_viewers
from shuck.control import FrameType, parse_control_file, write_control_file
from shuck.merge import MergedSpectrum
from shuck.qa import write_merge_qa
from shuck.qa_orders import clear_pixels, transmission_windows
from shuck.qa_paths import QAPaths
from shuck.qa_spectral import plot_vectors, spectral_view
from shuck.report import generate_report
from shuck.report_plots import SavedOrder


def spectrum(flux):
    n = len(flux)
    return SavedOrder(
        402, np.linspace(1.27, 1.32, n), np.array(flux, float), np.full(n, 100.0), np.zeros(n, "i2")
    )


def test_clear_selection_and_signed_low_snr():
    s = spectrum(np.linspace(-5.0, 8.0, 1000))
    s.flux[100:110] = -20
    s.flux[-200:] = 1e10
    windows = np.array([1.26, s.wavelength_micron[-200]])
    view = spectral_view([s], windows=windows)
    assert view.clear and view.selected == 800
    assert view.flux[0] < -20 < 5 < view.flux[1] < 15
    assert view.above == 200 and view.full[1] > 1e10 and "200 above" in view.note
    assert view.wavelength == (1.27, 1.32)
    # Multiplying the errors makes every S/N negligible without changing the viewport.
    s.uncertainty *= 1e10
    assert spectral_view([s], windows=windows) == view


def test_atran_windows_and_pooled_orders():
    bounds = transmission_windows()
    assert clear_pixels(np.array([1.25, 1.8, 2.2]), bounds).tolist() == [True, False, True]
    a, b = spectrum(np.ones(1500)), spectrum(np.full(1500, 6.0))
    a.flux[90] = -1e9
    b.flux[800] = 1e9
    view = spectral_view([a, b])
    assert view.clear and view.below == view.above == 1
    assert 0 < view.flux[0] < 1 < 6 < view.flux[1] < 7
    assert view.full[0] < -1e9 < 1e9 < view.full[1]


@pytest.mark.parametrize("value", [-1e-15, 0, 3])
def test_sparse_and_missing_coverage(value):
    s = spectrum([value] * 300)
    for bounds in ([], [1.27, 1.271], [2.0, 2.1]):
        view = spectral_view([s], windows=np.asarray(bounds))
        assert not view.clear and view.selected == 300
        assert view.flux[0] < value < view.flux[1]
    t = spectrum([-30, 5, 1000])
    v = spectral_view([t])
    assert v.flux[0] < -30 and v.flux[1] > 1000
    t.mask[:] = 8
    assert spectral_view([t]).note == "No valid samples"


def test_gap_boundaries_and_invalid_values_preserve_native_arrays():
    s = spectrum(np.arange(12))
    s.wavelength_micron[7:] += 0.2
    s.wavelength_micron[1] = np.nan
    s.mask[2] = 8
    s.flux[3] = np.inf
    s.uncertainty[4:6] = [0, np.nan]
    source = [v.copy() for v in (s.wavelength_micron, s.flux, s.uncertainty, s.mask)]
    w, f, err = plot_vectors(s)
    assert np.isnan(f[1:6]).all() and np.isnan(err[1:6]).all()
    assert np.isnan(w[7]) and f[6] == 6 and f[8] == 7
    assert spectral_view([s]).total == 7
    for a, b in zip(source, (s.wavelength_micron, s.flux, s.uncertainty, s.mask), strict=True):
        np.testing.assert_array_equal(a, b)


def _table(order, name):
    return fits.BinTableHDU.from_columns(
        [
            fits.Column(name=k, format=fmt, array=v)
            for k, fmt, v in (
                ("WAVELENGTH", "D", order.wavelength_micron),
                ("FLUX", "D", order.flux),
                ("UNCERTAINTY", "D", order.uncertainty),
                ("MASK", "I", order.mask),
            )
        ],
        name=name,
    )


def _hashes(paths):
    return {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def _data(path):
    return json.loads(
        path.read_text().split("document.currentScript.shuck=", 1)[1].removesuffix(";\n")
    )


@pytest.fixture
def archive(tmp_path):
    root = tmp_path / "night #1 & friends"
    proc = root / "proc"
    proc.mkdir(parents=True)
    plan = parse_control_file(Path(__file__).parents[2] / "examples/260406.shuck")
    row = next(r for r in plan.data if r.frametype == FrameType.SCIENCE and r.beam == "A")
    plan = replace(
        plan,
        data=(replace(row, comb_id="visit 1", mode="J3", target="Star <&>"),),
        source_path=root / "night.shuck",
    )
    write_control_file(plan, plan.source_path)
    t = spectrum((1 + 0.2 * np.sin(np.arange(1001) / 10)) * 1e-14)
    t.uncertainty[:] = 1e-16
    t.mask[200:210] = 8
    t.mask[205] = 0
    t.flux[300] = np.nan
    t.flux[950] = 1e-10
    t.wavelength_micron[700:] += 0.01
    b = replace(t, order=403, flux=t.flux * 1.15)
    fits.HDUList([fits.PrimaryHDU(), _table(t, "ORDER402"), _table(b, "ORDER403")]).writeto(
        proc / "visit 1.corrected.fits"
    )
    merged_header = fits.PrimaryHDU()
    merged_header.header.add_history(f"SCIENCE {row.filename}")
    fits.HDUList([merged_header, _table(t, "SPECTRUM")]).writeto(proc / "visit 1.merged.fits")
    (root / "raw").mkdir()
    raw = fits.PrimaryHDU()
    raw.header.update(DATE_OBS="2026-04-28", ITIME=30, CO_ADDS=2, TCS_AM=1.23)
    raw.writeto(root / "raw" / row.filename)
    product = MergedSpectrum(t.wavelength_micron, t.flux, t.uncertainty, t.mask, (402, 403), ())
    paths = QAPaths.from_control(plan)
    write_merge_qa(product, paths.prefix("merge", "visit 1"))
    return plan, paths.root, t


def test_native_payload_provenance_and_static_fallback(archive, monkeypatch):
    plan, qa, s = archive
    source = _hashes([*qa.parent.rglob("*.fits"), *qa.rglob("*.json")])
    generate_report(plan, refresh_plots=True)
    assert source == _hashes(source)
    base = qa / "diagnostics/merge"
    page = qa / "science/visit 1.html"
    content = page.read_text()
    assert content.count("data-spectrum=") == 2
    assert "Original PNG" not in content and "Refreshed PNG" not in content
    assert not list(qa.rglob("refreshed"))
    merge_link = 'href="../diagnostics/merge/merge_visit%201.png">PNG</a>'
    assert [p.name for p in qa.iterdir() if p.is_file()] == ["index.html"]
    assert list(qa.rglob("plotly.min.js")) == [qa / "assets/plotly.min.js"]
    assert "MIT License" in (qa / "assets/plotly-LICENSE.txt").read_text()
    for kind in ("merge", "absolute"):
        stem = kind + "_visit 1"
        payload = _data(base / f"interactive/{stem}.js")
        assert payload["unit"] == "erg s⁻¹ cm⁻² Å⁻¹"
        assert payload["spectra"][0]["gaps"] == [700]
        url = stem.replace(" ", "%20")
        prefix = "../diagnostics/merge/"
        assert (
            f'<a href="{prefix}interactive/{url}.html">Open larger interactive view</a> · '
            f'<a href="{prefix}{url}.png">PNG</a> · '
            f'<a href="{prefix}full/{url}.png">Full-range PNG</a> · '
            f'<a href="{prefix}{url}.json">QA measurements (JSON)</a>'
        ) in content
        with Image.open(base / f"{stem}.png") as im:
            assert "Shuck-Display" in im.info
            if kind == "absolute":
                assert (
                    im.info["Shuck-QA"]
                    == json.loads((base / f"{stem}.json").read_text())["signature"]
                )
            assert json.loads(im.info["Shuck-View"]) == payload["view"]
        assert (base / f"full/{stem}.png").exists()
        for key, values in (
            ("wave", s.wavelength_micron),
            ("flux", s.flux),
            ("error", s.uncertainty),
            ("mask", s.mask),
        ):
            raw = base64.b64decode(payload["spectra"][0][key])
            np.testing.assert_array_equal(
                np.frombuffer(raw, "<u2" if key == "mask" else "<f8"), values
            )
    assert [o["order"] for o in payload["spectra"]] == [402, 403]
    assert payload["pairs"] == json.loads((base / "absolute_visit 1.json").read_text())["pairs"]
    before = _hashes(p for p in qa.rglob("*") if p.is_file())
    generate_report(plan, refresh_plots=True)
    assert before == _hashes(p for p in qa.rglob("*") if p.is_file())
    monkeypatch.setattr(report_viewers, "read_merged", lambda *a: pytest.fail("read arrays"))
    monkeypatch.setattr("shuck.report_science._calculate", lambda *a: pytest.fail("recalculated"))
    generate_report(plan)
    assert before == _hashes(p for p in qa.rglob("*") if p.is_file())
    for path in (
        qa / "assets/plotly.min.js",
        qa / "assets/viewer.js",
        base / "interactive/merge_visit 1.js",
        base / "interactive/merge_visit 1.html",
    ):
        data = path.read_bytes()
        path.write_bytes(data[:20])
        generate_report(plan)
        assert (
            'id="merged"' in page.read_text()
            and 'data-spectrum="../diagnostics/merge/interactive/merge' not in page.read_text()
        )
        assert merge_link in page.read_text()
        path.write_bytes(data)
    with monkeypatch.context() as m:
        m.setattr(qa_spectral, "POLICY", replace(qa_spectral.POLICY, padding=0.5))
        generate_report(plan)
        assert "data-spectrum=" not in page.read_text() and merge_link not in page.read_text()
    with monkeypatch.context() as m:
        m.setattr(report_viewers, "VIEWER_VERSION", 1000)
        generate_report(plan)
        assert "data-spectrum=" not in page.read_text() and merge_link in page.read_text()
    (base / "interactive/absolute_visit 1.js").unlink()
    generate_report(plan)
    assert page.read_text().count("data-spectrum=") == 1
    (qa.parent / "proc/visit 1.merged.fits").touch()
    generate_report(plan)
    assert "data-spectrum=" not in page.read_text() and merge_link not in page.read_text()


def test_legacy_display_migration_checks_signatures_and_manifest(archive):
    plan, qa, _ = archive
    paths = QAPaths(qa)
    base = qa / "diagnostics/merge"
    canonical = base / "merge_visit 1.png"
    original = canonical.read_bytes()
    generate_report(plan, refresh_plots=True)
    expected = canonical.read_bytes()
    old, earlier = paths.legacy_figures("merge", "visit 1")
    with Image.open(canonical) as im:
        metadata = PngImagePlugin.PngInfo()
        metadata.add_text("Shuck-QA", im.info["Shuck-Display"])
        for path in (old, earlier):
            path.parent.mkdir(parents=True)
            im.save(path, pnginfo=metadata)
    canonical.write_bytes(original)
    unknown = old.parent / "absolute_visit 1.png"
    unknown.write_bytes(original)
    summary = qa.parent / "proc/shuck_pipeline_summary.json"
    summary.write_text(json.dumps({"qa_files": ["../qa/spectral-plots/" + earlier.name]}))
    protected = _hashes([summary, earlier, unknown, *qa.rglob("*.json")])
    page = qa / "science/visit 1.html"
    generate_report(plan)
    assert "refreshed/merge_visit%201.png" in page.read_text()
    assert old.exists() and canonical.read_bytes() == original
    generate_report(plan, refresh_plots=True)
    assert canonical.read_bytes() == expected and not old.exists()
    assert 'href="../diagnostics/merge/merge_visit%201.png">PNG</a>' in page.read_text()
    assert 'href="../diagnostics/merge/refreshed/' not in page.read_text()
    assert 'href="../spectral-plots/' not in page.read_text()
    assert protected == _hashes(protected)


def test_obsolete_full_range_removed_only_for_generated_plots(archive):
    plan, qa, _ = archive
    generate_report(plan, new_reduction=True)
    full = qa / "diagnostics/merge/full"
    merged = full / "merge_visit 1.png"
    other = full / "absolute_visit 1.png"
    assert merged.is_file() and other.is_file()
    other.write_bytes((full.parent / merged.name).read_bytes())
    protected = _hashes([other])
    for filename, tables in [("merged", ["SPECTRUM"]), ("corrected", ["ORDER402", "ORDER403"])]:
        with fits.open(qa.parent / f"proc/visit 1.{filename}.fits", mode="update") as hdus:
            for name in tables:
                hdus[name].data["FLUX"][:] = 1e-14
    generate_report(plan, refresh_plots=True)
    assert not merged.exists() and _hashes(protected) == protected
    assert "Full-range PNG" not in (qa / "science/visit 1.html").read_text()


def test_unrecognized_destination_preserved_on_refresh(archive):
    plan, qa, _ = archive
    path = qa / "diagnostics/merge/merge_visit 1.png"
    Image.new("RGB", (10, 10), "red").save(path)
    old = QAPaths(qa).legacy_figures("merge", "visit 1")[0]
    old.parent.mkdir()
    old.symlink_to(path)
    before = _hashes([path, path.with_suffix(".json")])
    generate_report(plan, refresh_plots=True)
    assert _hashes(before) == before and old.is_symlink()
    assert "Retained unrecognized PNG" in (qa / "science/visit 1.html").read_text()


def test_absolute_signature_is_independent_of_display(archive):
    plan, qa, _ = archive
    generate_report(plan, refresh_plots=True)
    path = qa / "diagnostics/merge/absolute_visit 1.png"
    sidecar = path.with_suffix(".json")
    saved = _hashes([path, sidecar])
    with Image.open(path) as image:
        info = PngImagePlugin.PngInfo()
        info.add_text("Shuck-QA", "another measurement")
        info.add_text("Shuck-Display", image.info["Shuck-Display"])
        image.copy().save(path, pnginfo=info)
    generate_report(plan)
    page = (qa / "science/visit 1.html").read_text()
    assert "Outdated absolute figure" in page and "absolute_visit%201.json" in page
    assert 'href="../diagnostics/merge/absolute_visit%201.png"' not in page
    generate_report(plan, refresh_plots=True)
    assert _hashes(saved) == saved


@pytest.mark.skipif(not os.getenv("SHUCK_QA_BROWSER"), reason="set SHUCK_QA_BROWSER=chrome")
def test_browser_offline_controls(archive, tmp_path):
    from playwright.sync_api import sync_playwright

    plan, qa, s = archive
    generate_report(plan, new_reduction=True)
    copy = shutil.copytree(qa, tmp_path / "moved # QA")
    url = (copy / "science/visit 1.html").as_uri()
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel=os.environ["SHUCK_QA_BROWSER"])
        page = browser.new_page(offline=True)
        errors = []
        page.on("pageerror", lambda exc: errors.append(str(exc)))
        page.on(
            "request", lambda req: errors.append(req.url) if req.url.startswith("http") else None
        )
        page.goto(url)
        for ref in page.locator("[src],[href],[data-spectrum]").evaluate_all(
            "(els)=>els.map(e=>e.dataset.spectrum||e.getAttribute('src')||e.getAttribute('href'))"
        ):
            if not ref.startswith("#"):
                assert not ref.startswith(("/", "http:", "https:"))
                assert (copy / "science" / unquote(ref.split("#")[0])).is_file()
        g = page.locator("#merged .spectrum")
        page.locator("#merged").scroll_into_view_if_needed()
        page.wait_for_selector("#merged .interactive")
        default = g.evaluate("g=>g.layout.yaxis.range")
        assert g.evaluate("""g=>g.data.slice(0,3).every(t=>Number.isNaN(t.y[203])
                         && Number.isNaN(t.y[700])) && g.data[3].customdata[0]===205""")

        def click(section, name):
            page.locator("#" + section).get_by_role("button", name=name, exact=True).click()

        # Record the actual text painted into the downloaded canvas, including its legend.
        page.evaluate("""() => {
            const paint = CanvasRenderingContext2D.prototype.fillText;
            const save = HTMLCanvasElement.prototype.toBlob;
            CanvasRenderingContext2D.prototype.fillText = function (text, ...args) {
                (this.canvas.labels ??= []).push(text);
                return paint.call(this, text, ...args);
            };
            HTMLCanvasElement.prototype.toBlob = function (...args) {
                window.exportLabels = this.labels;
                return save.apply(this, args);
            };
        }""")

        def check_export(section, graph, legend):
            state = """g=>[g.layout.xaxis.range,g.layout.yaxis.range,g.layout.yaxis2?.visible,
                          g.data.map(t=>t.visible),g.clientWidth,g.clientHeight]"""
            before = graph.evaluate(state)
            snapshot = graph.evaluate("""g=>Plotly.toImage(g,{
                format:"png", scale:2, width:g.clientWidth, height:g.clientHeight
            })""")
            heading = page.locator(f"#{section} .view-heading > *").all_text_contents()
            assert "Star <&> · J3" in heading[0]
            assert "2026-04-28 · 1 exposure · 60.0 s · Airmass 1.230" in heading[1]
            assert ("S/N " in heading[1]) == (section == "merged")
            with page.expect_download() as export:
                click(section, "Export PNG")
            assert page.evaluate("window.exportLabels") == [*heading, *legend]
            assert graph.evaluate(state) == before
            with Image.open(export.value.path()) as image:
                assert image.format == "PNG"
                plot = Image.open(io.BytesIO(base64.b64decode(snapshot.split(",")[1])))
                offset = image.height - plot.height
                assert image.width == plot.width and offset > 0
                assert image.crop((0, 0, image.width, offset)).convert("L").getextrema()[0] < 100
                # Every pixel below the heading must match the visible Plotly view.
                actual = image.crop((0, offset, image.width, image.height))
                assert (
                    ImageChops.difference(actual.convert("RGB"), plot.convert("RGB")).getbbox()
                    is None
                )

        # Hover a real native pixel and compare the on-screen, rounded values.
        def hover(graph, i):
            x, y = graph.evaluate(
                """(g,i)=>{
                const {xaxis:x,yaxis:y}=g._fullLayout, r=g.getBoundingClientRect();
                return [r.x+x._offset+x.l2p(g.data[0].x[i]),
                        r.y+y._offset+y.l2p(g.data[0].y[i])];
            }""",
                i,
            )
            page.mouse.move(x, y)

        hover(g, 100)
        readout = page.locator("#merged .readout")
        page.wait_for_function(
            "()=>document.querySelector('#merged .readout').textContent.includes('mask 0')"
        )
        text = readout.inner_text()
        for value in (
            f"{s.wavelength_micron[100]:.9f} µm",
            f"{s.flux[100]:.6e}",
            f"{s.uncertainty[100]:.4e} erg s⁻¹ cm⁻² Å⁻¹",
            f"S/N {s.flux[100] / s.uncertainty[100]:.3f}",
        ):
            assert value in text
        box = g.locator(".xy .nsewdrag").bounding_box()
        page.mouse.move(box["x"] + 80, box["y"] + 30)
        page.mouse.down()
        page.mouse.move(box["x"] + 300, box["y"] + 100, steps=6)
        page.mouse.up()
        page.wait_for_function("""()=>{const g=document.querySelector('#merged .spectrum');
            return g.layout.xaxis.range[0]>1.27 && g._fullData.every(t=>t.xaxis==='x')}""")
        click("merged", "Pan")
        old = g.evaluate("g=>g.layout.xaxis.range")
        page.mouse.move(box["x"] + 140, box["y"] + 110)
        page.mouse.down()
        page.mouse.move(box["x"] + 200, box["y"] + 80, steps=6)
        page.mouse.up()
        assert g.evaluate("g=>g.layout.xaxis.range") != old
        click("merged", "Reset")
        assert g.evaluate("g=>g.layout.xaxis.range[0]") == 1.27
        click("merged", "Full range")
        assert g.evaluate("g=>g.layout.yaxis.range[1]") > 1e-10
        click("merged", "Reset")
        assert g.evaluate("g=>g.layout.yaxis.range") == default
        click("merged", "Uncertainty")
        assert g.evaluate("g=>g.data[1].visible") is False
        g.evaluate("""g=>Plotly.relayout(g, {"xaxis.range":[1.28,1.29],
                         "yaxis.range":[9e-15,1.1e-14]}).then(()=>true)""")
        check_export("merged", g, ["Flux density", "S/N"])
        page.locator("#absolute").scroll_into_view_if_needed()
        page.wait_for_selector("#absolute .interactive")
        a = page.locator("#absolute .spectrum")
        click("absolute", "402")
        assert a.evaluate("g=>g.data[1].visible") is False
        page.locator("#absolute .orders button").last.click(modifiers=["Shift"])
        assert a.evaluate("g=>g.data.filter(t=>t.visible).map(t=>t.name)") == ["403", "403"]
        check_export("absolute", a, ["Order 403"])
        click("absolute", "Largest mismatch")
        assert a.evaluate("g=>g.data.every(t=>t.visible)")
        check_export("absolute", a, ["Merged", "Order 402", "Order 403"])
        assert not errors
        nojs = browser.new_page(offline=True, java_script_enabled=False)
        nojs.goto(url)
        nojs.locator("#merged img").scroll_into_view_if_needed()
        assert nojs.locator("#merged img").is_visible()
        # A report may lose a payload after generation. The original image stays usable.
        (copy / "diagnostics/merge/interactive/merge_visit 1.js").unlink()
        with page.expect_event("requestfailed", predicate=lambda r: "merge_visit" in r.url):
            page.goto(url)
            page.locator("#merged").scroll_into_view_if_needed()
        assert page.locator("#merged img").is_visible()
        browser.close()
