"""Illumination geometry, sky covariance and selection on controlled iSHELL-like orders."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from scipy.special import ndtr

from shuck.calibration.rectify import RectificationGeometry, RectifiedOrder
from shuck.control import (
    parse_control_file,
    parse_control_text,
    render_control_file,
    validate_control_file,
)
from shuck.extraction.background import SlitBounds, edge_samples, extract_on_slit, fit_slit_bounds
from shuck.extraction.optimal import ExtractedExposure, ExtractedOrder, write_extracted_exposure
from shuck.extraction.profile import ApertureLocation
from shuck.extraction.trace import SpectralTrace


def detector_scene(
    shift,
    sky=8.0,
    seed=37,
    source=45.0,
    fwhm=0.8,
    noise=0.35,
    gradient=0.0,
    bad_fraction=0.0,
    depth=0.3,
    width=3.0,
    tilted=False,
):
    """A synthetic detector order with known slit, blaze and absorption lines."""
    rng = np.random.default_rng(seed)
    n = 512
    x = np.arange(n)
    spatial = np.arange(41) * 0.125
    y = (np.arange(73)[:, None] - 16) * 0.125
    zero = 0.04 * np.sin(x / 140) if tilted else np.zeros(n)
    disp = np.broadcast_to(shift, (n,))
    slit = ndtr((y - zero - disp) / 0.09) * ndtr((5 + zero + disp - y) / 0.09)
    pos = 2.50 + zero + 0.2 * disp
    psf = np.exp(-0.5 * ((y - pos) / (fwhm / 2.35482)) ** 2)
    psf /= psf.sum(axis=0)
    blaze = 0.45 + 0.55 * np.sin(np.pi * x / (n - 1)) ** 2
    absorption = sum(depth * np.exp(-0.5 * ((x - v) / width) ** 2) for v in [45, 249, 463])
    truth = source * blaze * (1 - absorption)
    background = sky * (1 + gradient * (y - pos))
    image = slit * background + truth * psf
    variance = noise**2 + 0.01 * np.maximum(image, 0)
    image += rng.normal(size=image.shape) * np.sqrt(variance)
    mask = (rng.random(image.shape) < bad_fraction).astype(np.uint16)
    xi = np.broadcast_to(x[None, :], (41, n)).astype(float)
    yi = 16 + spatial[:, None] / 0.125 + zero / 0.125
    geo = RectificationGeometry(224, x, x / 100000 + 2.2, spatial, xi, yi)
    return geo, image, variance, mask, psf, truth, absorption


@pytest.mark.parametrize("shift", [-0.65, 0, 0.65])
def test_two_detector_edges_recover_signed_shift(shift):
    geo, img, _, mask, *_ = detector_scene(shift, tilted=True)
    samples = edge_samples(img, mask, geo)
    bounds = fit_slit_bounds(samples[None, ...], (geo,))[geo.order]
    assert bounds.evidence == "continuum"
    assert bounds.support >= 5
    np.testing.assert_allclose(np.median(bounds.low), shift, atol=0.10)
    np.testing.assert_allclose(np.median(bounds.high), 5 + shift, atol=0.10)
    assert 0.05 < bounds.scatter < 0.2


def test_weak_and_discordant_edges_are_unmeasured():
    geo, img, _, mask, *_ = detector_scene(0, sky=0)
    samples = edge_samples(img, mask, geo)
    result = fit_slit_bounds(samples[None, ...], (geo,))[224]
    assert result.evidence == "reference_fallback"
    assert np.isnan(result.low).all() and np.isnan(result.scatter)
    samples = np.tile([0.60, 8, 0.62, 7, -0.55, 8, -0.6, 7], (1, 8, 1))
    samples = np.concatenate((samples, np.zeros((1, 8, 8))), axis=-1)
    assert fit_slit_bounds(samples, (geo,))[224].evidence == "reference_fallback"


def fitted_order():
    geo, image, var, mask, psf, truth, _ = detector_scene(
        0.6, gradient=0.12, noise=0.10, source=130
    )
    order = RectifiedOrder(
        224, geo.wavelength_micron, geo.spatial_arcsec, image[16:57], var[16:57], mask[16:57]
    )
    trace = np.full(len(truth), 2.62)
    bounds = SlitBounds(np.full(len(truth), 0.6), np.full(len(truth), 5.6), 0.07, "continuum", 20)
    return order, psf[16:57], trace, bounds, truth


def test_asymmetric_background_brackets_source_and_propagates_shared_error():
    order, psf, trace, bounds, truth = fitted_order()
    order.mask[:3, 2] = 1
    order.mask[30:, 15] = 2
    f, e, m, b, diag = extract_on_slit(order, psf, trace, 1, 0.8, bounds, 1, 1, 1.1, 2)
    good = m == 0
    assert np.median(abs(f[good] / truth[good] - 1)) < 0.035
    assert np.median(b[good]) == pytest.approx(8, abs=0.12)
    assert not diag.selected[:8].any()
    assert not diag.selected[abs(order.spatial_arcsec[:, None] - trace) < 1.1].any()
    assert not diag.selected[order.mask != 0].any()
    assert m[15] & 8 and np.isnan(f[15]) and np.isnan(e[15])
    assert np.isfinite(e[good]).all()
    assert np.median(diag.uncertainty[good]) > 0
    # A known profile on independent, equal-variance pixels has an analytic
    # flux variance, including repeated use of precisely the same sky estimate.
    spatial = order.spatial_arcsec[:, None]
    model = np.where(abs(spatial - 2.5) <= 0.5, 1 / 9, 0) * np.ones_like(order.image)
    clean = replace(
        order, image=80 * model + 3, variance=np.ones_like(model), mask=np.zeros_like(order.mask)
    )
    fallback = replace(bounds, evidence="reference_fallback")
    _, error, _, _, diagnostic = extract_on_slit(
        clean, model, np.full(len(trace), 2.5), 1, 0.5, fallback, 1, 1, 1.1, 2
    )
    n = diagnostic.selected.sum(axis=0)
    np.testing.assert_allclose(error**2, 9 + 81 / n)


def test_method_control_and_fits_provenance(tmp_path):
    example = Path(__file__).parents[2] / "examples/260406.shuck"
    control = parse_control_file(example)
    assert control.extraction.background_method == "spextool"
    updated = replace(control, extraction=replace(control.extraction, background_method="on_slit"))
    assert parse_control_text(render_control_file(updated)).extraction == updated.extraction
    invalid = replace(control, extraction=replace(control.extraction, background_method="unsafe"))
    assert any("background_method" in d.message for d in validate_control_file(invalid).diagnostics)
    order, psf, trace, bounds, _ = fitted_order()
    flux, err, mask, bg, diag = extract_on_slit(order, psf, trace, 1, 0.8, bounds, 1, 1, 1.1, 2)
    extracted = ExtractedOrder(224, order.wavelength_micron, flux, err, mask, trace, bg, diag)
    tr = SpectralTrace(
        224, np.array([2.6]), np.array([]), np.array([]), np.array([], bool), 0.01, True
    )
    ap = ApertureLocation(224, 2.6, 1, 0.8, True)
    file = write_extracted_exposure(
        ExtractedExposure(
            (extracted,), (), (ap,), (tr,), Path("source"), background_method="on_slit"
        ),
        tmp_path / "data.fits",
    )
    with fits.open(file, checksum=True) as h:
        assert h[0].header["BGMETHOD"] == "on_slit"
        assert (h[0].header["PSFRAD"], h[0].header["BGSTART"], h[0].header["BGWIDTH"]) == (
            1.0,
            1.1,
            2.0,
        )
        assert h[1].header["BGEVID"] == "continuum"
        np.testing.assert_array_equal(h[1].data["BGUSED"].T, diag.selected)
        np.testing.assert_allclose(h[1].data["BGERR"], diag.uncertainty, rtol=1e-6)


@pytest.mark.parametrize("shift", [-1.5, 1.5])
def test_coherent_large_displacement_cannot_fall_back(shift):
    geo, img, _, mask, *_ = detector_scene(shift, sky=12)
    geometry = fit_slit_bounds(edge_samples(img, mask, geo)[None, ...], (geo,))[224]
    assert geometry.evidence == "unsafe_displacement"
    order, psf, trace, _, _ = fitted_order()
    with pytest.raises(ValueError, match="exceeds"):
        extract_on_slit(order, psf, trace, 1, 0.8, geometry, 1, 1, 1.1, 2)


def test_extraction_qa_records_fallback_and_renders_detector_overlay(tmp_path):
    import json

    from shuck.extraction.preprocess import SlitPreview
    from shuck.extraction.profile import SpatialProfile
    from shuck.qa import write_extraction_qa

    order, psf, trace, bounds, _ = fitted_order()
    bounds = replace(
        bounds,
        low=np.full_like(trace, np.nan),
        high=np.full_like(trace, np.nan),
        scatter=np.nan,
        evidence="reference_fallback",
        support=0,
    )
    f, e, m, b, diag = extract_on_slit(order, psf, trace, 1, 0.8, bounds, 1, 1, 1.1, 2)
    extracted = ExtractedOrder(order.order, order.wavelength_micron, f, e, m, trace, b, diag)
    ap = ApertureLocation(224, 2.62, 1, 0.8, True)
    tr = SpectralTrace(
        224, np.array([2.62]), np.array([]), np.array([]), np.array([], bool), 0.01, True
    )
    profile = SpatialProfile(224, order.spatial_arcsec, psf[:, 0])
    mid = len(trace) // 2
    xx, yy = np.meshgrid(np.arange(mid - 96, mid + 96), np.arange(len(psf)))
    preview = SlitPreview(
        224,
        order.image[:, mid - 96 : mid + 96],
        (mid - 96, mid + 96, 0, 41),
        xx,
        yy,
        order.image[:, ::8],
    )
    product = ExtractedExposure(
        (extracted,),
        (profile,),
        (ap,),
        (tr,),
        Path("raw.fits"),
        background_method="on_slit",
        slit_preview=preview,
        reference_fallback=True,
    )
    plot, metrics = write_extraction_qa(product, tmp_path / "sky")
    details = json.loads(metrics.read_text())["background_by_order"]["224"]
    assert plot.stat().st_size > 1000
    assert details["fallback_fraction"] == 1
    assert details["median_edges_arcsec"] == [None, None]
    assert details["median_accepted_rows"] > 0
    assert details["median_sky_sigma_dn_per_s"] > 0


def test_emission_lines_locate_slit_with_faint_continuum():
    g, image, _, mask, *_ = detector_scene(-0.5, sky=0, source=30, seed=444)
    y = (np.arange(image.shape[0])[:, None] - 16) * 0.125
    line_columns = (np.arange(image.shape[1]) % 29) < 4
    image += 20 * line_columns * ndtr((y + 0.5) / 0.09) * ndtr((4.5 - y) / 0.09)
    bounds = fit_slit_bounds(edge_samples(image, mask, g)[None, ...], (g,))[224]
    assert bounds.evidence == "sky_lines"
    np.testing.assert_allclose(bounds.low, -0.5, atol=0.1)


def test_dispersion_and_order_dependence_of_separate_edges():
    g, *_ = detector_scene(0)
    gs = tuple(replace(g, order=n) for n in range(220, 226))
    x = np.linspace(-1, 1, len(gs))[:, None]
    phase = (np.arange(8) + 0.5) * 2 / 8 - 1
    low = 0.35 + 0.1 * x + 0.08 * phase
    high = 0.36 - 0.04 * x + 0.09 * phase
    samples = np.zeros((len(gs), 8, 16))
    samples[:, :, 0] = low
    samples[:, :, 2] = high
    samples[:, :, 1] = samples[:, :, 3] = 7
    measured = fit_slit_bounds(samples, gs)
    np.testing.assert_allclose(measured[220].low[[0, -1]], [0.17, 0.33])
    np.testing.assert_allclose(measured[225].high[[0, -1]], [5.23, 5.41])
