"""Scientific behavior of the saved-product diagnostics, independent of private data."""

import numpy as np
import pytest

from shuck.qa_observing import exposure_flags
from shuck.qa_orders import clear_pixels, continuum, overlap_agreement, transmission_windows
from shuck.report_plots import SavedOrder
from shuck.report_science import modulation_flags


def synthetic(mode, seed, snr, *, ripple=0, additive=0, gray=0, features=True):
    """A smooth sloped continuum, fixed-wavelength stellar bands and optional order errors."""
    rng = np.random.default_rng(seed)
    phase = (np.arange(600) + 0.5) / 600
    origin, step = (1.28, 0.002) if mode == "J3" else (2.26, 0.009)
    windows = transmission_windows()
    stars = rng.uniform(0, 17.4, 60)
    orders = []
    for i in range(18):
        x = 17 - i + 1.4 * phase
        w = origin + x * step
        flux = np.exp(-0.035 * x)
        if features:
            flux *= 1 - 0.35 * np.exp(-0.5 * ((x - 8) / 0.64) ** 2)
            for line in stars:
                flux *= 1 - 0.5 * np.exp(-0.5 * ((x - line) / 0.009) ** 2)
            flux *= np.where(clear_pixels(w, windows), 1, 0.5)
        pattern = np.cos(2 * np.pi * phase)
        err = np.full_like(w, np.median(flux) / snr)
        flux = flux * (1 + ripple * pattern) * (1 + gray * (-1) ** i) + additive * pattern
        flux += rng.normal(0, err)
        flags = np.where(rng.random(len(w)) < 0.09, 8, 0)
        flux[230:242] = np.nan
        orders.append(SavedOrder(400 + i if mode == "J3" else 211 + i, w, flux, err, flags))
    return orders, windows


@pytest.mark.parametrize("mode", ["J3", "Kgas"])
@pytest.mark.parametrize("snr", [8, 30, 120])
def test_slopes_lines_atmosphere_and_noise(mode, snr):
    orders, windows = synthetic(mode, 71, snr)
    m = continuum(orders, windows)
    assert m["measured_orders"] >= 8
    assert abs(m["contrast_pct"]) < 3
    assert not modulation_flags(m, "star")


@pytest.mark.parametrize("mode", ["J3", "Kgas"])
@pytest.mark.parametrize("error", [{"ripple": 0.06}, {"additive": 0.045}])
def test_coherent_distortion(mode, error):
    orders, windows = synthetic(mode, 42, 30, **error)
    result = continuum(orders, windows)
    assert -16 < result["contrast_pct"] < -6
    assert result["span_pct"] > 8
    assert result["same_sign_fraction"] > 0.8
    assert modulation_flags(result, "star")[0]["level"] == "Experimental"


def test_scale_error_independent_of_phase():
    orders, windows = synthetic("Kgas", 8, 100, gray=0.05, features=False)
    assert 8 < overlap_agreement(orders, windows)["disagreement_pct"] < 12
    assert not modulation_flags(continuum(orders, windows), "star")


def test_overlap_interpolation_variance_mask_and_gap():
    x = np.arange(31.0) + 0.5
    y = np.arange(35.0)
    a = SavedOrder(224, x, np.full(31, 2.2), np.full(31, 0.1), np.zeros(31))
    b = SavedOrder(225, y, np.full(35, 2.0), np.full(35, 0.2), np.zeros(35))
    result = overlap_agreement([b, a], [-1, 40])
    row = result["pairs"][0]
    assert row["samples"] == 31
    assert row["mismatch_pct"] == pytest.approx(10)
    assert row["pixel_error_pct"] == pytest.approx(50 * np.hypot(0.1, 1.1 * 0.2 / np.sqrt(2)))
    b.mask[3] = 8
    b.wavelength_micron[10] = np.nan
    a.mask[20] = 1
    row = overlap_agreement([a, b], [-1, 40])["pairs"][0]
    assert row["samples"] == 26
    b.mask[2:] = 8
    result = overlap_agreement([a, b], [-1, 40])
    assert result["measured_pairs"] == 0 and result["disagreement_pct"] is None
    assert result["pairs"][0]["range_um"] is not None


def test_missing_edges_and_low_signal():
    orders, windows = synthetic("Kgas", 19, 30)
    for o in orders:
        o.mask[:120] = 8
    result = continuum(orders, windows)
    assert result["contrast_pct"] is None and result["span_pct"] is None
    for o in orders:
        o.uncertainty[:] = 100
    assert continuum(orders, windows)["measured_orders"] == 0
    assert overlap_agreement(orders, windows)["disagreement_pct"] is None


def test_exposure_flags_require_matched_peers_and_keep_missing():
    rows = [
        dict(name=str(i), snr=s, scale=k, seconds=t)
        for i, (s, k, t) in enumerate(
            [
                (30, 1, 60),
                (32, 1.1, 60),
                (28, 0.9, 60),
                (0.1, 14, 60),
                (2, 1, 5),
                (None, None, None),
            ]
        )
    ]
    flags = exposure_flags(rows)
    assert [(f["subject"], f["metric"]) for f in flags] == [
        ("3", "Low extracted S/N"),
        ("3", "Extreme combination scale"),
    ]
    assert len(rows) == 6


def test_measured_slit_and_fallback(tmp_path):
    from types import SimpleNamespace

    from astropy.io import fits

    from shuck.qa_metadata import Observation
    from shuck.qa_observing import exposure_rows
    from shuck.report_data import Diagnostic, Exposure

    exposures = []
    for geometry, name in [("Measured", "star.00001.a.fits"), ("Fallback", "star.00002.a.fits")]:
        w = np.linspace(1.3, 1.31, 12)
        mask = np.zeros(len(w))
        mask[:3] = 8
        error = np.ones(len(w))
        error[3] = 0
        data = [
            fits.Column(name=k, format="D", array=v)
            for k, v in (
                ("WAVELENGTH", w),
                ("FLUX", w * 0 + 10),
                ("UNCERTAINTY", error),
                ("MASK", mask),
                ("BACKGROUND", w * 0 + 2),
                ("SLITLOW", w * 0 + 0.3),
                ("SLITHIGH", w * 0 + 4.3),
            )
        ]
        data.append(fits.Column(name="BGUSED", format="5X", array=np.ones((len(w), 5), bool)))
        tab = fits.BinTableHDU.from_columns(data, name="ORDER402")
        tab.header.update(BGROW0=0.0, BGSTEP=1.0, APFWHM=0.6, APPOS=2.2, TRCRMS=0.01)
        fits.HDUList([fits.PrimaryHDU(), tab]).writeto(
            tmp_path / name.replace(".fits", ".extracted.fits")
        )
        exposures.append(
            Exposure(
                name,
                Observation("2026-04-27", "00:01:00", 60, 1.1),
                Diagnostic(tmp_path / "x.png", tmp_path / "x.json", {}),
                "on_slit",
                geometry,
                None,
                None,
                1,
                None,
                None,
            )
        )
    a, b = exposure_rows(SimpleNamespace(exposures=exposures), tmp_path)
    assert a["displacement"] == pytest.approx(0.3)
    assert b["displacement"] is None
    assert a["invalid_pct"] == pytest.approx(100 / 3)
    assert a["background"] == 2 and a["snr"] == 10 and a["fwhm"] == 0.6


def test_corrected_table_units():
    from astropy.io import fits

    from shuck.report_plots import spectral_vectors

    hdu = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="WAVELENGTH", unit="nm", format="D", array=[1300.0]),
            fits.Column(name="FLUX", unit="erg s-1 cm-2 nm-1", format="D", array=[2e-12]),
            fits.Column(name="UNCERTAINTY", unit="erg s-1 cm-2 nm-1", format="D", array=[1e-13]),
            fits.Column(name="MASK", format="I", array=[0]),
        ]
    )
    wave, flux, sigma, mask = spectral_vectors(hdu, flux_unit="erg s-1 cm-2 Angstrom-1")
    np.testing.assert_allclose(wave, [1.3])
    np.testing.assert_allclose(flux, [2e-13], atol=0)
    np.testing.assert_allclose(sigma, [1e-14], atol=0)
    assert not mask[0]
