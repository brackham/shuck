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
