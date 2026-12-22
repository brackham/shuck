"""Synthetic iSHELL observing sequence for setup tests."""

from datetime import datetime, timedelta

import numpy as np
import pytest
from astropy.io import fits


@pytest.fixture
def small_detector(monkeypatch):
    """Use compact MEFs for setup and metadata-only validation tests."""
    monkeypatch.setattr("shuck.io.ISHELL_DETECTOR_SHAPE", (2, 2))


@pytest.fixture
def night(tmp_path, small_detector):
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
            MJD_OBS=61042 + (seconds - 30) / 86400,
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
        if target == "dark":
            header.update(IRAFNAME=name, TABLE_SE=0.5, DIVISOR=4, POSANGLE=0.0, TCS_HA="00:00:00")
        header.update(cards)
        primary = fits.PrimaryHDU(
            header=fits.Header({k: v for k, v in header.items() if v is not None})
        )
        if target == "dark":
            primary.data = np.zeros((2, 2), dtype=np.int16)
            fits.HDUList(
                [primary, fits.ImageHDU(primary.data), fits.ImageHDU(primary.data)]
            ).writeto(raw / name)
        else:
            primary.writeto(raw / name)

    return root, write
