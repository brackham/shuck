"""Dark metadata at the setup, native MEF and master-dark boundaries."""

import numpy as np
import pytest
from astropy.io import fits

from shuck.calibration.dark import build_master_dark
from shuck.control import (
    RawFrameKind,
    build_setup_control,
    classify_raw_frame,
    validate_control_file,
)
from shuck.detector import IShellDetectorCalibration
from shuck.io import (
    ISHELL_DETECTOR_SHAPE,
    RawIShellFitsError,
    read_fits_header,
    read_ishell_raw,
    read_ishell_raw_metadata,
)

POINTING = {
    "TCS_AM": ("airmass", 1.1),
    "TCS_RA": ("ra", "01:23:45"),
    "TCS_DEC": ("dec", "-05:16:20"),
    "TCS_HA": ("hour_angle", "00:00:00"),
}


@pytest.fixture
def dark(night):
    root, write = night
    write("input.fits", "dark", "calibration", SLIT="Mirror", POSANGLE=282.0, TCS_OK=1)
    return root / "raw" / "input.fits", build_setup_control(root).control


@pytest.mark.parametrize("missing", [(), *((key,) for key in POINTING), tuple(POINTING)])
@pytest.mark.parametrize("blank", [False, True])
def test_dark_retains_each_available_card(dark, missing, blank):
    path, plan = dark
    with fits.open(path, mode="update") as hdus:
        header = hdus[0].header
        header.add_history("preserve me")
        for key in missing:
            if blank:
                header[key] = "   "
            else:
                del header[key]
        # TCS_OK alone must neither discard valid cards nor identify the role.
        if blank or len(missing) == len(POINTING):
            header["TCS_OK"] = 0
    assert validate_control_file(plan).ok
    frame = read_ishell_raw(path)
    assert frame.header.tostring() == fits.getheader(path).tostring()
    assert frame.metadata == read_ishell_raw_metadata(path)
    assert frame.metadata.position_angle == 282.0
    for key, (field, expected) in POINTING.items():
        assert getattr(frame.metadata, field) == (None if key in missing else expected)
    if missing:
        for reader in (read_ishell_raw_metadata, read_ishell_raw):
            with pytest.raises(RawIShellFitsError, match=missing[0]):
                reader(path, expected_role="object")


def test_preflight_opens_dark_once_without_pixels(dark, monkeypatch):
    path, plan = dark
    opened = []
    original = fits.open

    def record(*args, **kwargs):
        hdus = original(*args, **kwargs)
        opened.append(list(hdus))
        return hdus

    monkeypatch.setattr(fits, "open", record)
    assert validate_control_file(plan).ok
    assert len(opened) == 1  # Both the dark table and the data table name this file.
    read_ishell_raw_metadata(path)
    assert len(opened) == 2
    assert all(not hdu._data_loaded for hdus in opened for hdu in hdus)


@pytest.mark.parametrize(
    "keyword,value",
    [
        ("INSTRUME", "Other"),
        ("ITIME", 0),
        ("NDR", 1.5),
        ("NDR", True),
        ("CO_ADDS", -1),
        ("TABLE_SE", "nan"),
        ("TABLE_SE", 100.0),  # Impossible multiple-read variance factor.
        ("DIVISOR", 0),
        ("IRAFNAME", " "),
        ("DATE_OBS", "2026-02-30"),
        ("TIME_OBS", "bad"),
        ("MJD_OBS", "inf"),
        ("BEAM", "Z"),
        ("POSANGLE", "nan"),
        ("TCS_RA", "bad"),
        ("TCS_AM", 0),
        *(
            (key, None)
            for key in (
                "INSTRUME",
                "ITIME",
                "NDR",
                "CO_ADDS",
                "TABLE_SE",
                "DIVISOR",
                "IRAFNAME",
                "DATE_OBS",
                "TIME_OBS",
                "MJD_OBS",
                "BEAM",
                "OBJECT",
                "XDTILT",
                "POSANGLE",
            )
        ),
    ],
)
def test_bad_dark_card_fails_with_file_and_keyword(dark, keyword, value):
    path, plan = dark
    with fits.open(path, mode="update") as hdus:
        h = hdus[0].header
        del h["TCS_DEC"]
        if value is None:
            del h[keyword]
        else:
            h[keyword] = value
    (error,) = validate_control_file(plan).errors
    assert keyword in error.message and path.name in error.message
    for reader in (read_ishell_raw_metadata, read_ishell_raw):
        with pytest.raises(RawIShellFitsError, match=keyword) as exc:
            reader(path)
        assert path.name in str(exc.value)
    with pytest.raises(RawIShellFitsError, match=keyword):
        build_master_dark([path], None)


@pytest.mark.parametrize("malformed", ["missing", "shape", "table"])
def test_invalid_dark_structure(dark, malformed):
    path, plan = dark
    with fits.open(path) as hdus:
        if malformed == "missing":
            broken = hdus[:2]
        elif malformed == "shape":
            broken = [*hdus[:2], fits.ImageHDU(np.zeros((2, 3)))]
        else:
            broken = [*hdus[:2], fits.BinTableHDU()]
        fits.HDUList(broken).writeto(path.with_suffix(".broken"))
    path.with_suffix(".broken").replace(path)
    (error,) = validate_control_file(plan).errors
    assert "HDU" in error.message and path.name in error.message
    for reader in (read_ishell_raw_metadata, read_ishell_raw):
        with pytest.raises(RawIShellFitsError, match="HDU"):
            reader(path)


@pytest.mark.parametrize(
    "datatype,object_name",
    [
        ("target", "Planet"),
        ("standard", "Star"),
        ("calibration", "QTH"),
        ("calibration", "ThAr on"),
        ("calibration", "ThAr off"),
    ],
)
@pytest.mark.parametrize("keyword", [*POINTING, "POSANGLE"])
def test_other_roles_still_require_pointing(dark, datatype, object_name, keyword):
    path, plan = dark
    with fits.open(path, mode="update") as hdus:
        h = hdus[0].header
        h.update(DATATYPE=datatype, OBJECT=object_name, SLIT="0.75")
        del h[keyword]
    assert not validate_control_file(plan).ok
    for reader in (read_ishell_raw_metadata, read_ishell_raw):
        with pytest.raises(RawIShellFitsError, match=keyword):
            reader(path)


@pytest.mark.parametrize("conflict", ["missing", "target", "duplicate", "alias", "unknown"])
def test_uncertain_role_cannot_relax_requirements(dark, conflict):
    path, plan = dark
    with fits.open(path, mode="update") as hdus:
        h = hdus[0].header
        del h["TCS_AM"]
        h["TCS_OK"] = 0
        if conflict == "missing":
            del h["DATATYPE"]
        elif conflict == "target":
            h["DATATYPE"] = "target"
        elif conflict == "duplicate":
            h.append(("DATATYPE", "standard"))
        elif conflict == "alias":
            h["IA_NDR"] = 8
        else:
            h["OBJECT"] = "no_name"
    assert classify_raw_frame(read_fits_header(path)).kind is RawFrameKind.AMBIGUOUS
    assert not validate_control_file(plan).ok
    for reader in (read_ishell_raw_metadata, read_ishell_raw):
        with pytest.raises(RawIShellFitsError, match="TCS_AM"):
            reader(path)
    with pytest.raises(RawIShellFitsError, match="confirmed dark"):
        build_master_dark([path], None)


def _native_dark(path, *, pointing):
    # Use native dimensions so amplifier correction and static masks run unchanged.
    header = fits.Header(
        dict(
            INSTRUME="iSHELL Spectrograph",
            DATATYPE="calibration",
            OBJECT="dark",
            BEAM="A",
            XDTILT="J1",
            SLIT="Mirror",
            POSANGLE=282.0,
            IRAFNAME=path.name,
            ITIME=89.89,
            TABLE_SE=0.463351,
            NDR=32,
            CO_ADDS=1,
            DIVISOR=32,
            DATE_OBS="2026-01-01",
            TIME_OBS="00:00:00",
            MJD_OBS=61041.0,
            TCS_OK=int(pointing),
        )
    )
    if pointing:
        header.update({key: value for key, (_, value) in POINTING.items()})
    pedestal = np.full(ISHELL_DETECTOR_SHAPE, 3200, dtype=np.int16)
    signal = np.full_like(pedestal, 3100)
    signal[5, 6] = 3000
    signal[21, 17] = -3200
    fits.HDUList(
        [
            fits.PrimaryHDU(pedestal - signal, header=header),
            fits.ImageHDU(pedestal),
            fits.ImageHDU(signal),
        ]
    ).writeto(path)
    return path


@pytest.fixture(scope="module")
def detector(tmp_path_factory):
    root = tmp_path_factory.mktemp("native")
    raw = root / "raw"
    raw.mkdir()
    complete = _native_dark(raw / "complete.fits", pointing=True)
    missing = _native_dark(raw / "missing.fits", pointing=False)
    good = np.ones(ISHELL_DETECTOR_SHAPE, dtype=bool)
    good[3, 4] = False
    calibration = IShellDetectorCalibration(
        bias_dn=np.broadcast_to(30000.0, good.shape),
        linearity_limits_and_coefficients=np.broadcast_to(
            np.array([0.0, 1.0, 1.0, 0.0001])[:, None, None], (4, *good.shape)
        ),
        bad_pixel_good=good,
        hot_pixel_good=np.ones_like(good),
        source_directory=root,
    )
    return complete, missing, calibration


def test_native_dark_pointing_is_numerically_inert(detector):
    complete, missing, calibration = detector
    plan = build_setup_control(complete.parents[1]).control
    assert validate_control_file(plan).ok
    assert len(plan.darks) == 1 and len(plan.darks[0].files) == 2
    a, b = read_ishell_raw(complete), read_ishell_raw(missing)
    assert a.metadata.airmass == 1.1 and b.metadata.airmass is None
    for field in ("raw_image", "variance", "mask"):
        np.testing.assert_array_equal(getattr(a, field), getattr(b, field))
    del a, b
    a = build_master_dark([complete], calibration)
    b = build_master_dark([missing], calibration)
    both = build_master_dark([complete, missing], calibration)
    assert a.image[5, 6] > 0 and a.mask[21, 17] == 129 and a.mask[3, 4] == 130
    for field in ("image", "variance", "mask"):
        np.testing.assert_array_equal(getattr(a, field), getattr(b, field))
    np.testing.assert_array_equal(both.mask, a.mask)
    np.testing.assert_array_equal(both.variance, a.variance / 2)


@pytest.mark.parametrize("keyword,value", [("ITIME", 89.89000001), ("NDR", 31), ("CO_ADDS", 2)])
def test_dark_configuration_must_match_exactly(tmp_path, detector, keyword, value):
    complete, _, calibration = detector
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / complete.name).symlink_to(complete)
    other = _native_dark(raw / "other.fits", pointing=False)
    plan = build_setup_control(tmp_path).control
    with fits.open(other, mode="update") as hdus:
        hdus[0].header[keyword] = value
    (error,) = validate_control_file(plan).errors
    assert keyword in error.message and other.name in error.message
    with pytest.raises(ValueError, match=keyword):
        build_master_dark([complete, other], calibration)
