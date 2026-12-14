"""Read the paired saved products without running a reduction or writing to the archive."""

import os
from pathlib import Path

import pytest
from astropy.io import fits

from shuck.control import parse_control_file
from shuck.qa_observing import exposure_flags, exposure_rows
from shuck.qa_orders import continuum, overlap_agreement, transmission_windows
from shuck.report_data import collect
from shuck.report_plots import read_orders
from shuck.report_science import modulation_flags


@pytest.mark.regression
def test_saved_wasp80_and_failed_k23():
    location = os.environ.get("SHUCK_QA_VALIDATION_NIGHT")
    if not location:
        pytest.skip("set SHUCK_QA_VALIDATION_NIGHT to the paired private 260427 directory")
    night = Path(location)
    for path, archived in ((night / "spextool_reference", True), (night, False)):
        group = "WASP_80_Kgas"
        source = path / "proc" / f"{group}.corrected.fits"
        with fits.open(source) as h:
            orders = read_orders(h)
            assert h[0].header.get("BGMETHOD", "spextool") == (
                "spextool" if archived else "on_slit"
            )
        windows = transmission_windows()
        m = continuum(orders, windows)
        overlap = overlap_agreement(orders, windows)
        assert bool(modulation_flags(m, group)) == archived
        assert m["measured_orders"] == 28 and overlap["measured_pairs"] == 27
        # Independent issue 11 measurements, allowing for stricter bin coverage.
        assert m["contrast_pct"] == pytest.approx(-8.45 if archived else -1.47, abs=0.25)
        assert m["span_pct"] == pytest.approx(13.96 if archived else 4.0, abs=0.65)
        assert overlap["disagreement_pct"] == pytest.approx(3.30 if archived else 0.89, abs=0.02)
        inventory = collect(parse_control_file(path / "260427.shuck"))
        rows = exposure_rows(inventory.groups["K2_3_Kgas"], inventory.proc)
        flags = exposure_flags(rows)
        if archived:
            assert len(flags) == 2 and all(".00014.a." in f["subject"] for f in flags)
        else:
            assert not flags and not any(".00014.a." in r["name"] for r in rows)


@pytest.mark.regression
def test_saved_hatp12_j3_view():
    """The archived low-transmission tail must remain reachable at full resolution."""
    from shuck.qa_spectral import spectral_view
    from shuck.report_plots import SavedOrder, spectral_vectors

    location = os.environ.get("SHUCK_QA_VALIDATION_NIGHT")
    if not location:
        pytest.skip("set SHUCK_QA_VALIDATION_NIGHT to 260427 next to 260428")
    product = Path(location).parent / "260428/proc/HATP12_J3.merged.fits"
    if not product.is_file():
        pytest.skip("requires the independent saved 260428 J3 spectrum")
    with fits.open(product, memmap=False) as hdus:
        s = SavedOrder(0, *spectral_vectors(hdus["SPECTRUM"]))
    view = spectral_view([s])
    assert s.flux.size == 19635 and view.total == 16651 and view.selected == 12225
    assert view.flux[0] < s.flux[9613] < 1.29e-14 < view.flux[1] < 3e-14
    assert s.wavelength_micron[9613] == pytest.approx(1.312580738, abs=1e-9)
    assert view.full[0] < -2e-10 and view.full[1] > 4.26e-10
    assert (view.below, view.above) == (458, 827)
