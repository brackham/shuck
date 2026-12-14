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
from shuck.qa_panels import normalization, order_panels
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
    assert content.count("data-spectrum=") == 4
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
        native = payload
        if kind == "absolute":
            assert "spectra" not in payload
            native = _data(qa / "diagnostics/telluric/interactive/corrected_visit 1.js")
        assert native["spectra"][0]["gaps"] == [700]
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
            raw = base64.b64decode(native["spectra"][0][key])
            np.testing.assert_array_equal(
                np.frombuffer(raw, "<u2" if key == "mask" else "<f8"), values
            )
    assert [o["order"] for o in native["spectra"]] == [402, 403]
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
    assert page.read_text().count("data-spectrum=") == 3
    (qa.parent / "proc/visit 1.merged.fits").touch()
    generate_report(plan)
    assert 'data-spectrum="../diagnostics/merge' not in page.read_text()
    assert page.read_text().count("data-spectrum=") == 2 and merge_link not in page.read_text()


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


@pytest.fixture
def diagnostics(archive):
    """Small saved visit with a shared standard and a failed exposure across midnight."""
    plan, qa, order = archive
    root, proc = qa.parent, qa.parent / "proc"
    template = plan.data[0]
    rows = []
    names = [f"raw.{n:05}.a.fits" for n in range(12, 16)]
    for i, name in enumerate(names):
        rows.append(replace(template, filename=name, telluric_group="std"))
        raw = fits.PrimaryHDU()
        raw.header.update(
            DATE_OBS="2026-04-28" if i < 2 else "2026-04-29",
            TIME_OBS=["23:58:00", "23:59:00", "00:00:30", "00:02:00"][i],
            ITIME=30,
            CO_ADDS=2,
            TCS_AM=1.23,
        )
        raw.writeto(root / "raw" / name)
        metrics = dict(
            background_method="on_slit",
            median_signal_to_noise={"402": 0.09 if i == 2 else 30},
            background_by_order={
                "402": dict(
                    evidence="reference_fallback" if i == 2 else "measured",
                    nominal_edges_arcsec=[0, 5],
                    median_edges_arcsec=[0.25, 5.25],
                )
            },
        )
        path = QAPaths(qa).prefix("extraction", Path(name).stem, "visit 1")
        path.parent.mkdir(parents=True, exist_ok=True)
        Path(str(path) + ".json").write_text(json.dumps(metrics))
    rows.append(
        replace(
            template,
            filename="std.fits",
            frametype=FrameType.STANDARD,
            target="Reference",
            comb_id="std",
            telluric_group=None,
        )
    )
    plan = replace(plan, data=tuple(rows))
    write_control_file(plan, plan.source_path)
    with fits.open(proc / "visit 1.merged.fits", mode="update") as hdus:
        header = hdus[0].header
        del header["HISTORY"]
        for name in names:
            header.add_history(f"SCIENCE {name}")
    response = replace(order, flux=order.flux.copy(), uncertainty=order.uncertainty.copy())
    model = replace(
        order, flux=np.full_like(order.flux, 1e-13), uncertainty=np.zeros_like(order.flux)
    )
    counts = replace(order, flux=order.flux * 1e15, uncertainty=order.uncertainty * 1e15)
    counts.flux[950] = 0.01
    for key, members in (("visit 1", names), ("std", ["std.fits"])):
        primary = fits.PrimaryHDU()
        primary.header.update(COMBID=key, SCALEORD=402)
        for i, name in enumerate(members):
            primary.header.add_history(f"INPUT {name} SCALE {14 if i == 2 else 1}")
        fits.HDUList([primary, *[_table(counts, f"ORDER{n}") for n in (402, 403)]]).writeto(
            proc / f"{key}.combined.fits"
        )
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            *[
                _table(o, f"{kind}{n}")
                for n in (402, 403)
                for o, kind in ((response, "ORDER"), (model, "VEGA"))
            ],
        ]
    ).writeto(proc / "std.telluric.fits")
    return plan, qa, counts


def test_linked_diagnostic_payloads_and_currency(diagnostics, monkeypatch):
    plan, qa, counts = diagnostics
    inputs = _hashes([*qa.parent.rglob("*.fits"), *qa.rglob("*.json"), plan.source_path])
    generate_report(plan, new_reduction=True)
    assert inputs == _hashes(inputs)
    page = qa / "science/visit 1.html"
    content = page.read_text()
    assert content.count("data-spectrum=") == 6
    assert content.count("data-corrected=") == 3 and content.count("data-combined=") == 2
    assert 'data-gallery="../extractions/visit%201.html"' in content
    assert (qa / "standard/std.html").read_text().count("data-spectrum=") == 2
    combination = qa / "diagnostics/combination/interactive"
    telluric = qa / "diagnostics/telluric/interactive"
    native = _data(combination / "combined_visit 1.js")["spectra"][0]
    np.testing.assert_array_equal(
        np.frombuffer(base64.b64decode(native["flux"]), "<f8"), counts.flux
    )
    assert native["median"] == np.median(counts.flux[(counts.mask == 0) & np.isfinite(counts.flux)])
    response = _data(telluric / "response_std.js")
    assert "wave" not in response["models"][0]
    assert response["models"][0]["positive"] == 1e-13
    for folder, kind in [
        (combination, "combination"),
        (telluric, "telluric"),
        (telluric, "continuum"),
        (combination, "exposures"),
    ]:
        stem = kind + "_visit 1"
        d = _data(folder / f"{stem}.js")
        png = folder.parent / f"{stem}.png"
        assert (folder / f"{stem}.html").is_file()
        assert "spectra" not in d
        with Image.open(png) as im:
            assert im.info["Shuck-Display"]
            if kind != "exposures":
                assert json.loads(im.info["Shuck-View"]) == d["view"]
            if kind in ("exposures", "continuum"):
                m = json.loads(png.with_suffix(".json").read_text())
                assert im.info["Shuck-QA"] == m["signature"]
        if kind == "telluric":
            assert d["uncorrected"] and d["multiplier"] == "erg cm⁻² Å⁻¹ DN⁻¹"
            panel = d["view"]["panels"]["response"]
            assert panel["limits"][1] < 1e-12 < 1e-10 < panel["full"][1]
            assert (folder.parent / f"full/{stem}.png").is_file()
        if kind == "combination":
            assert d["scales"][2][1] == 14 and d["unit"] == "DN/s"
            assert d["view"]["panels"]["flux"]["limits"][0] <= 0
        if kind == "continuum":
            assert d["metrics"]["profiles"] == m["profiles"]
            assert d["metrics"]["stack"] == [None] * 20
        if kind == "exposures":
            assert d["rows"] == m["exposures"] and len(d["flags"]) == 2
            assert d["rows"][2]["displacement"] is None and d["rows"][1]["displacement"] == 0.25
    before = _hashes(p for p in qa.rglob("*") if p.is_file())
    monkeypatch.setattr("shuck.report_science._calculate", lambda *a: pytest.fail("measured"))
    generate_report(plan, refresh_plots=True)
    assert before == _hashes(p for p in qa.rglob("*") if p.is_file())
    monkeypatch.setattr(report_viewers, "read_product", lambda *a: pytest.fail("read arrays"))
    generate_report(plan)
    assert before == _hashes(p for p in qa.rglob("*") if p.is_file())
    for file, missing in [
        (combination / "combined_std.js", 1),
        (telluric / "corrected_visit 1.js", 3),
        (combination / "exposures_visit 1.html", 1),
    ]:
        saved = file.read_bytes()
        file.write_bytes(saved[:-5])
        generate_report(plan)
        assert page.read_text().count("data-spectrum=") == 6 - missing
        assert "telluric_visit%201.png" in page.read_text()
        file.write_bytes(saved)
    with fits.open(qa.parent / "proc/std.telluric.fits", mode="update") as hdus:
        hdus["VEGA402"].data["FLUX"][0] *= 2
    generate_report(plan)
    assert page.read_text().count("data-spectrum=") == 5
    assert "Outdated telluric figure" in page.read_text()


@pytest.mark.skipif(not os.getenv("SHUCK_QA_BROWSER"), reason="set SHUCK_QA_BROWSER=chrome")
def test_diagnostic_controls_and_exports(diagnostics, tmp_path):
    from playwright.sync_api import sync_playwright

    plan, qa, counts = diagnostics
    generate_report(plan, refresh_plots=True)
    copy = shutil.copytree(qa, tmp_path / "relocated #2 & friends")
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel=os.environ["SHUCK_QA_BROWSER"])
        page = browser.new_page(offline=True, viewport={"width": 1440, "height": 1080})
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.on(
            "request", lambda req: errors.append(req.url) if req.url.startswith("http") else None
        )
        page.add_init_script("""const paint=CanvasRenderingContext2D.prototype.fillText;
          CanvasRenderingContext2D.prototype.fillText=function(text,...args){
            (this.canvas.labels ??= []).push(text);
            return paint.call(this,text,...args);
          };
          const save=HTMLCanvasElement.prototype.toBlob;
          HTMLCanvasElement.prototype.toBlob=function(...args){
            window.labels=this.labels; return save.apply(this,args);
          };""")
        graph = page.locator(".spectrum")

        def click(name):
            page.get_by_role("button", name=name, exact=True).click()

        def inspect(kind):
            path = next(copy.glob(f"diagnostics/*/interactive/{kind}_visit 1.html"))
            page.goto(path.as_uri())
            page.wait_for_selector("figure.interactive")

        def export(label):
            state = """g=>[Object.keys(g.layout).filter(k=>k.includes("axis")).map(k=>
              [g.layout[k].range,g.layout[k].domain]),g.data.map(t=>t.visible),
              g.clientWidth,g.clientHeight]"""
            before = graph.evaluate(state)
            with page.expect_download() as dl:
                click("Export PNG")
            assert graph.evaluate(state) == before
            labels = page.evaluate("window.labels")
            assert labels[:2] == page.locator(".view-heading > *").all_text_contents()
            assert label in labels and "Order 403" not in labels
            with Image.open(dl.value.path()) as im:
                assert im.format == "PNG" and im.height > 2 * before[-1]

        for kind in ("combination", "telluric", "continuum"):
            inspect(kind)
            page.get_by_label("Isolate order").select_option("402")
            assert graph.evaluate("g=>g.data.every(t=>!t.visible || t.meta.order!==403)")
            if kind == "continuum":
                assert graph.evaluate("""g=>g.layout.xaxis2.range.join()==="0,1" &&
                  g.data.some(t=>t.meta.role==='stack' && t.visible && t.y.every(y=>y==null))""")
                click("Profiles")
                assert graph.evaluate("g=>g.data.every(t=>t.meta.role!=='profiles'||!t.visible)")
            else:
                assert graph.evaluate("g=>g._fullData.every(t=>t.xaxis==='x')")
                if kind == "telluric":
                    assert graph.evaluate("""g=>g.data.some(t=>t.meta.role==='model' &&
                         t.y[100]===1 && t.visible)""")
                    click("Modified Vega")
                    click("Uncorrected science")
                    assert graph.evaluate("""g=>g.data.some(t=>t.meta.role==='raw'&&t.visible)
                         && !g.data.some(t=>t.meta.role==='model'&&t.visible)""")
                else:
                    graph.evaluate("""g=>g.emit('plotly_hover',{points:[{
                        data:g.data[0],pointNumber:100}]})""")
                    text = page.locator(".readout").inner_text()
                    assert f"{counts.flux[100]:.6e}".replace("e+00", "e+0") in text
                    assert "DN/s" in text
                    assert f"{counts.wavelength_micron[100]:.9f}" in text
            graph.evaluate("""g=>Plotly.relayout(g,{"xaxis.range":[1.28,1.29]}).then(()=>true)""")
            export("Order 402")
            click("Full range")
            if kind == "telluric":
                assert graph.evaluate("g=>g.layout.yaxis2.range[1]>1e-10")
            click("Reset")
            assert page.get_by_label("Isolate order").input_value() == "all"

        inspect("exposures")
        assert graph.evaluate("""g=>g.data.length===9 && g.data.every(t=>t.type==='scatter')
             && g.data[7].y[2]===null && g.data[7].y[1]===.25""")
        assert "Low extracted S/N" in page.locator(".exposures").inner_text()
        graph.evaluate("""g=>Plotly.relayout(g,{"xaxis.range":
           ["2026-04-28 23:59:00","2026-04-29 00:01:00"]}).then(()=>true)""")
        assert graph.evaluate("""g=>g.layout.xaxis.range.join()===g.layout.xaxis9.range.join()""")
        page.get_by_label("Select exposure").select_option("2")
        assert graph.evaluate("g=>g.data.every(t=>t.marker.line.width[2]>0)")
        export("Reference-window fallback")
        page.get_by_role("link", name="Open extraction 00014").click()
        assert page.url.endswith("visit%201.html#exp-3")
        assert "raw.00014.a.fits" in page.locator("#exp-3").inner_text()
        page.set_viewport_size({"width": 390, "height": 844})
        inspect("telluric")
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        # Check both rendering fallbacks with the complete, relocated diagnostic set.
        page.add_init_script("""const get = HTMLCanvasElement.prototype.getContext;
            HTMLCanvasElement.prototype.getContext = function (type,...args) {
              return type.includes('webgl') ? null : get.call(this,type,...args);
            };""")
        inspect("combination")
        assert graph.evaluate("g=>g.data.every(t=>t.type==='scatter')")
        nojs = browser.new_page(offline=True, java_script_enabled=False)
        nojs.goto((copy / "science/visit 1.html").as_uri())
        for section in ("combination", "extractions", "telluric", "continuum"):
            assert nojs.locator("#" + section + " figure img").is_visible()
        (copy / "diagnostics/telluric/interactive/response_std.js").unlink()
        with page.expect_event("requestfailed", predicate=lambda req: "response_std" in req.url):
            page.goto((copy / "diagnostics/telluric/interactive/telluric_visit 1.html").as_uri())
        assert page.locator("figure img").is_visible()
        assert not errors
        browser.close()


def test_panel_ranges_preserve_signed_absorption_and_all_snr(monkeypatch):
    source = spectrum(np.full(1000, 12.0))
    source.flux[10:15] = -3.0
    source.flux[850:] = 5000.0
    source.uncertainty[120] = 0.0001
    source.mask[899] = 2
    original = source.flux.copy()
    monkeypatch.setattr(
        "shuck.qa_panels.display_windows", lambda: np.array([1.26, source.wavelength_micron[850]])
    )
    panels = order_panels([source])["panels"]
    lo, hi = panels["flux"]["limits"]
    assert lo < -0.25 < 0 < 1 < hi < 2
    assert panels["flux"]["outside"] == 149
    assert panels["flux"]["full"][1] > 5000 / 12
    assert panels["snr"]["limits"] == panels["snr"]["full"]
    assert panels["snr"]["limits"][1] > 120000
    np.testing.assert_array_equal(source.flux, original)
    source.flux[:] = 0
    assert normalization(source) is None
    assert order_panels([source])["panels"]["flux"]["total"] == 0
    assert order_panels([source])["panels"]["snr"]["total"] == 999
    source.flux[:500] = -1
    source.flux[500:] = 1
    assert normalization(source, positive=True) == 1
    assert normalization(source) == -1
