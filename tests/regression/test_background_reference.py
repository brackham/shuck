"""Rebuild both 260406 science groups through the omitted-key reference path."""

import os
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shuck.control import parse_control_file
from shuck.pipeline import run_pipeline


@pytest.mark.regression
@pytest.mark.parametrize("group", ["TOI3884_J3", "TOI3884_Kgas"])
def test_reference_extraction_preserves_archived_orders(group, tmp_path):
    root = os.environ.get("SHUCK_REFERENCE_DATA")
    if not root:
        pytest.skip("set SHUCK_REFERENCE_DATA to the private 260406 Shuck archive")
    night = Path(root).resolve()
    if not (night / "260406.shuck").is_file() or not (night / "proc").is_dir():
        pytest.skip("requires archived 260406.shuck, raw, and proc extractions")
    control = parse_control_file(night / "260406.shuck")
    # The edited 260406 reduction excluded early acquisitions that appear in
    # the setup proposal. Reproduce the archived group trace membership.
    provenance = fits.getheader(night / "proc" / f"{group}.combined.fits")["HISTORY"]
    members = {line.split()[1] for line in provenance if line.startswith("INPUT ")}
    rows = tuple(r for r in control.data if r.comb_id == group and r.filename in members)
    assert {r.filename for r in rows} == members
    assert rows and control.extraction.background_method == "spextool"
    control = replace(
        control,
        data=rows,
        source_path=tmp_path / "260406.shuck",
        shuck=replace(
            control.shuck,
            raw_path=night / "raw",
            calib_dir=tmp_path / "cal",
            proc_dir=tmp_path / "proc",
            qa_dir=tmp_path / "qa",
        ),
    )
    result = run_pipeline(control, through="extract")
    for path in result.extracted_files:
        with fits.open(path) as actual, fits.open(night / "proc" / path.name) as expected:
            assert actual[0].header["BGMETHOD"] == "spextool"
            for order in expected[1:]:
                for column in ("WAVELENGTH", "FLUX", "UNCERTAINTY", "MASK", "TRACE", "BACKGROUND"):
                    np.testing.assert_array_equal(
                        actual[order.name].data[column], order.data[column]
                    )
