"""Mock the VizieR transport. No test requires an installed Astroquery or network."""

import json
import tomllib
from urllib.parse import parse_qs, urlsplit
from xml.etree import ElementTree as ET

import pytest

from shuck import standard_catalog as catalog
from shuck.cli import main
from shuck.control import parse_control_file
from shuck.standard_catalog import ASCC, ELS, GAIA, XHIP

STAR = dict(
    ASCC=17,
    HD=111,
    HIP=222,
    TYC1=1,
    TYC2=2,
    TYC3=3,
    RAJ2000=15.0,
    DEJ2000=0.0,
    pmRA=0.0,
    pmDE=0.0,
    Bmag=7.1,
    Vmag=7.0,
    e_Bmag=0.03,
    e_Vmag=0.01,
    SpType="A0 V",
)
SLEW = dict(LS_VALID=1, LS_CS="fk5", LS_RA="01:00:00", LS_DEC="+00:00:00", LS_EQ=2000, LS_EP=2000)
DR3 = dict(Source=1112223334445556667, HIP=222, RA_ICRS=15, DE_ICRS=0, RV=-4.3, e_RV=0.18)
TYPES = dict(HIP=222, HD=111, RAJ2000=15, DEJ2000=0, Classes="*", SpType="A0V")
STRINGS = "SpType Classes q_RV r_RV rSpType VarFlag ClassELS v1 v2 v3 v4 d12 d3 d4 d5 d6".split()


def _votable(rows, tables):
    root = ET.Element("VOTABLE", version="1.4", xmlns="http://www.ivoa.net/xml/VOTable/v1.3")
    for name in tables:
        resource = ET.SubElement(root, "RESOURCE")
        table = ET.SubElement(resource, "TABLE", name=name)
        fields = catalog.COLUMNS[name].split()
        for key in fields:
            unit = next((unit for unit, cols in catalog.UNITS.items() if key in cols.split()), None)
            if key in STRINGS:
                ET.SubElement(table, "FIELD", name=key, datatype="char", arraysize="*")
            elif unit:
                ET.SubElement(table, "FIELD", name=key, datatype="double", unit=unit)
            else:
                ET.SubElement(table, "FIELD", name=key, datatype="long")
        data = ET.SubElement(ET.SubElement(table, "DATA"), "TABLEDATA")
        for row in rows[name]:
            tr = ET.SubElement(data, "TR")
            for key in fields:
                td = ET.SubElement(tr, "TD")
                if row.get(key) is not None:
                    td.text = str(row[key])
    return ET.tostring(root, encoding="unicode")


@pytest.fixture
def service(monkeypatch, tmp_path):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    rows = {ASCC: [STAR.copy()], GAIA: [DR3.copy()], ELS: [], XHIP: [TYPES.copy()]}
    calls = []

    def respond(url):
        query = parse_qs(urlsplit(url).query)
        calls.append(query)
        tables = query["-source"][0].split(",")
        if "-c" in query:
            assert query["-c.rs"] == ["30"]
            return _votable(rows, tables)
        requested = {k: v[0] for k, v in query.items() if not k.startswith("-")}
        matches = [
            s
            for s in rows.get("named", rows[ASCC])
            if all(str(s[k]) == v for k, v in requested.items())
        ]
        return _votable({ASCC: matches}, tables)

    monkeypatch.setattr(catalog, "_fetch", respond)
    return rows, calls


def _star(write, label="HD_111", name="std.fits", **headers):
    write(
        name,
        label,
        "standard",
        **({"TCS_RA": "01:00:00", "TCS_DEC": "+00:00:05", **SLEW} | headers),
    )


def _run(root, flag="--resolve-standards"):
    assert main(["setup", str(root), "--write-log", flag]) == 0
    s = json.loads((root / "night.setup.json").read_text())
    (review,) = s["catalog"]["reviews"]
    return review


@pytest.mark.parametrize("label", ["HD_111", "hip00222", "TYC 1-2-3", "ASCC 17"])
def test_alias_review_approval_and_offline_regeneration(night, service, capsys, label, monkeypatch):
    root, write = night
    rows, calls = service
    write("planet.fits")
    _star(write, label)
    _star(write, label, "sky.fits", BEAM="B", TCS_RA="15:00:00")
    _star(write, label, "visit.fits", XDTILT="Kgas", seconds=3000)
    review = _run(root)
    assert len(calls) == 1
    assert len(review["positions"]) == 4
    assert review["identity"] == "consistent"
    (star,) = review["candidates"]
    assert star["max_arcsec"] == pytest.approx({"slew": 0, "pointing": 5}, abs=1e-6)
    assert star["parameters"] == {"bmag": 7.1, "vmag": 7, "rv_kms": -4.3}
    assert star["uncertainties"]["rv_kms"] == 0.18
    assert not star["missing"] and not star["suitability"]
    assert "Gaia DR3 1112223334445556667" in star["aliases"]
    ov = root / "night.overrides.toml"
    assert tomllib.loads(ov.read_text()) == {}
    assert review["adopted"] == dict.fromkeys(star["parameters"])
    plan = root / "night.shuck"
    s = json.loads((root / "night.setup.json").read_text())
    assert s["products"][0]["matching"]["selected"]
    md = (root / "night.setup.md").read_text()
    assert review["suggestion"] in md and "7.1 ± 0.03" in md
    assert "suggestions only" in capsys.readouterr().out
    ov.write_text(review["suggestion"])
    monkeypatch.setattr(catalog.Catalog, "query", lambda *a: pytest.fail("offline cache access"))
    assert main(["setup", str(root)]) == 0
    adopted = parse_control_file(plan).standards[0]
    assert adopted.target == label and adopted.rv_kms == -4.3 and adopted.vmag == 7
    offline = json.loads((root / "night.setup.json").read_text())
    assert "catalog" not in offline and offline["standards"][0]["catalog_id"] == "HD 111"
    assert offline["products"][0]["matching"] == s["products"][0]["matching"]
    assert ov.read_text() == review["suggestion"]


def test_background_selection_preserves_catalog_review(night, service):
    root, write = night
    _star(write)
    rules = root / "night.overrides.toml"
    approved = '[objects."HD_111"]\nframetype="standard"\ncatalog_id="HD 111"\nbmag=8.0\n'
    rules.write_text(approved)
    # Warm the mock cache so both reports have identical query provenance.
    assert _run(root)["queries"][0]["status"] == "live"
    review = _run(root)
    assert review["queries"][0]["status"] == "cached"
    selected = approved + '\n[extraction]\nbackground_method = "on_slit"\n'
    rules.write_text(selected)
    assert _run(root) == review
    assert review["identity"] == "consistent" and review["adopted"]["bmag"] == 8.0
    assert rules.read_text() == selected
    assert parse_control_file(root / "night.shuck").extraction.background_method == "on_slit"
    summary = json.loads((root / "night.setup.json").read_text())
    assert summary["standards"][0]["catalog_id"] == "HD 111"
    assert summary["extraction"]["background_method_source"] == "override"


def test_typo_stays_positional_until_explicitly_approved(night, service):
    root, write = night
    rows, calls = service
    _star(write, "HIP999999")
    rows[GAIA][0]["RV"] = None
    rows[ASCC][0]["Bmag"] = None
    rows[ASCC][0]["SpType"] = "A9V"
    rows[XHIP][0].update(RV=23.0, e_RV=12.0, q_RV="C")
    review = _run(root)
    assert len(calls) == 2 and calls[1]["HIP"] == ["999999"]
    assert review["identity"] == "position only"
    assert review["candidates"][0]["missing"] == ["bmag", "rv_kms"]
    assert "Spectral classification" in review["candidates"][0]["suitability"][0]
    rules = tomllib.loads(review["suggestion"])["objects"]
    assert rules == {"HIP999999": dict(frametype="standard", catalog_id="HD 111", vmag=7.0)}
    assert "23.0 ± 12.0 (C)" in (root / "night.setup.md").read_text()
    (root / "night.overrides.toml").write_text(review["suggestion"])
    updated = _run(root)
    assert updated["identity"] == "consistent" and not updated["suggestion"]
    assert parse_control_file(root / "night.shuck").data[0].comb_id == "HIP999999_J3"
    assert len(calls) == 2


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        ("ambiguous", "ambiguous"),
        ("wrong", "coordinate mismatch"),
        ("conflict", "name conflict"),
        ("empty", "unresolved"),
        ("gaia", "unverified"),
        ("unsafe", "unverified"),
        ("unknown_pm", "unverified"),
        ("unknown_position", "unverified"),
    ],
)
def test_unresolved_evidence_never_selects_or_suggests(night, service, change, expected):
    root, write = night
    rows, _ = service
    _star(write)
    if change == "ambiguous":
        rows[ASCC].append(dict(STAR, ASCC=19, HIP=777, HD=888, DEJ2000=0.00032))
    if change == "wrong":
        rows[ASCC][0]["DEJ2000"] = 0.005
    if change == "conflict":
        rows["named"] = [dict(STAR, DEJ2000=-30)]
        rows[ASCC] = [dict(STAR, ASCC=19, HIP=777, HD=888)]
    if change == "empty":
        rows[ASCC] = []
    if change == "gaia":
        rows[GAIA].append(dict(DR3, Source=555))
    if change == "unsafe":
        rows[GAIA][0]["HIP"] = 123
    if change == "unknown_pm":
        rows[ASCC][0]["pmRA"] = None
    if change == "unknown_position":
        rows[ASCC][0]["RAJ2000"] = None
    review = _run(root)
    assert review["identity"] == expected and not review["suggestion"]
    if change in {"gaia", "unsafe"}:
        assert "rv_kms" in review["candidates"][0]["missing"]


@pytest.mark.parametrize(
    "cards",
    [
        dict(LS_CS="app"),
        dict(LS_EQ=None),
        dict(LS_RA="15"),
        dict(TCS_RA=None),
        dict(TCS_OK=0),
        dict(TCS_NSRA=1.0),
        dict(MJD_OBS=None, DATE_OBS=None),
        dict(TCS_OBJ="HD 10"),
        dict(MJD_OBS=50000.0),
    ],
)
def test_incomplete_or_invalid_headers(night, service, cards):
    root, write = night
    _star(write, **cards)
    review = _run(root)
    assert review["identity"] == "unverified"
    assert review["notes"] and not review["suggestion"]


def test_motion_and_equinox_are_distinct(night, service):
    # mu_alpha* = 1 arcsec/yr at +60 degrees means 2 RA seconds of arc per year.
    root, write = night
    rows, _ = service
    rows[ASCC][0].update(DEJ2000=60, pmRA=1000)
    rows[GAIA] = []
    rows[XHIP] = []
    _star(
        write,
        LS_RA="01:00:01.16667",
        LS_DEC="+60:00:00",
        TCS_RA="01:00:04.634",
        TCS_DEC="+60:00:00",
    )
    review = _run(root)
    (c,) = review["candidates"]
    assert review["identity"] == "consistent"
    assert max(c["max_arcsec"].values()) < 0.02


def test_spectral_warnings_and_incomplete_photometry(night, service):
    root, write = night
    rows, _ = service
    _star(write)
    rows[ASCC][0].update(SpType="A1IV-IIIe", v4="X", d4="D")
    rows[XHIP][0].update(SpType="Ap", Classes="Be*,V*", RV=11.0, e_RV=0.5)
    c = _run(root)["candidates"][0]
    assert c["missing"] == ["bmag", "vmag"]
    warnings = " ".join(c["suitability"])
    for word in ("A0 V", "emission", "peculiar", "multiplicity", "variability", "velocities"):
        assert word in warnings


def test_discrepant_rv_withheld_without_losing_measurements(night, service, capsys):
    root, write = night
    rows, _ = service
    _star(write)
    rows[GAIA][0].update(RV=-8.36, e_RV=0.63)
    rows[XHIP][0].update(RV=7.90, e_RV=1.30, q_RV="A", r_RV="564")
    review = _run(root)
    fields = tomllib.loads(review["suggestion"])["objects"]["HD_111"]
    assert fields == dict(frametype="standard", catalog_id="HD 111", bmag=7.1, vmag=7.0)
    assert GAIA not in review["suggestion"]
    (candidate,) = review["candidates"]
    assert candidate["rv_discrepancy"] is True and not candidate["missing"]
    assert candidate["parameters"]["rv_kms"] == -8.36
    assert candidate["uncertainties"]["rv_kms"] == 0.63
    assert candidate["records"][XHIP]["r_RV"] == "564"
    md = (root / "night.setup.md").read_text()
    assert "-8.36 ± 0.63" in md and "7.9 ± 1.3 (A)" in md
    assert "Gaia DR3 RV" in md and "XHIP RV reference · 564" in md
    for report in (md, capsys.readouterr().out):
        assert "Gaia and XHIP velocities differ" in report
        assert "RV suggestion withheld" in report


@pytest.mark.parametrize(
    ("gaia_error", "xhip_rv", "xhip_error", "discrepancy"),
    [
        (0.3, -4.0, 0.4, False),
        (0.3, -2.5, 0.4, False),  # Exactly three combined errors.
        (0.3, -2.49, 0.4, True),
        (None, 10.0, 0.4, None),
        (0.3, 10.0, None, None),
        (0.3, None, None, None),
    ],
)
def test_gaia_rv_suggestion_threshold(night, service, gaia_error, xhip_rv, xhip_error, discrepancy):
    root, write = night
    rows, _ = service
    _star(write)
    rows[GAIA][0].update(RV=-4.0, e_RV=gaia_error)
    rows[XHIP][0].update(RV=xhip_rv, e_RV=xhip_error)
    review = _run(root)
    fields = tomllib.loads(review["suggestion"])["objects"]["HD_111"]
    assert review["candidates"][0]["rv_discrepancy"] is discrepancy
    assert fields.get("rv_kms") == (None if discrepancy else -4.0)


def test_missing_gaia_rv_is_distinct_from_conflict(night, service, capsys):
    root, write = night
    rows, _ = service
    _star(write)
    rows[GAIA][0].update(RV=None, e_RV=None)
    rows[XHIP][0].update(RV=7.9, e_RV=1.3)
    review = _run(root)
    (candidate,) = review["candidates"]
    assert candidate["rv_discrepancy"] is None and candidate["missing"] == ["rv_kms"]
    assert "rv_kms" not in review["suggestion"]
    md = (root / "night.setup.md").read_text()
    terminal = capsys.readouterr().out
    assert "Missing catalog fields · rv_kms" in md and "missing rv_kms" in terminal
    assert "RV suggestion withheld" not in md + terminal


def test_discrepant_rv_keeps_observer_choice(night, service):
    root, write = night
    rows, _ = service
    _star(write)
    rows[XHIP][0].update(RV=7.90, e_RV=1.30)
    ov = root / "night.overrides.toml"
    original = '[objects."HD_111"]\nframetype="standard"\nrv_kms=2.0\n'
    ov.write_text(original)
    review = _run(root)
    (candidate,) = review["candidates"]
    assert candidate["rv_discrepancy"] is True and candidate["delta"]["rv_kms"] == -6.3
    assert review["adopted"]["rv_kms"] == 2.0 and "rv_kms" not in review["suggestion"]
    assert ov.read_text() == original
    assert parse_control_file(root / "night.shuck").standards[0].rv_kms == 2.0


def test_explicit_values_and_association_win_even_on_refresh(night, service):
    root, write = night
    rows, calls = service
    write("planet.fits")
    _star(write)
    ov = root / "night.overrides.toml"
    ov.write_text(
        '[objects."HD_111"]\nframetype="standard"\nbmag=7.8\nrv_kms=0.0\n'
        '[associations."Planet_J3"]\ntelluric_group="HD_111_J3"\n'
    )

    def artifacts():
        return [p.read_bytes() for p in (root / "night.shuck", ov, root / "night.obslog.csv")]

    assert main(["setup", str(root), "--write-log"]) == 0
    original = artifacts()
    assert not calls
    review = _run(root)
    assert review["adopted"] == dict(bmag=7.8, vmag=None, rv_kms=0)
    assert review["candidates"][0]["delta"] == dict(bmag=-0.7, vmag=None, rv_kms=-4.3)
    assert "zero" in " ".join(review["notes"])
    assert tomllib.loads(review["suggestion"]) == dict(catalog_id="HD 111", vmag=7)
    assert artifacts() == original
    rows[GAIA][0]["RV"] = 14
    assert _run(root)["queries"][0]["status"] == "cached"
    review = _run(root, "--refresh-standards")
    assert len(calls) == 2 and review["candidates"][0]["parameters"]["rv_kms"] == 14
    assert artifacts() == original


def test_cache_rechecks_each_pointing(night, service):
    root, write = night
    _, calls = service
    _star(write)
    assert _run(root)["identity"] == "consistent"
    _star(write, name="other.fits", TCS_DEC="-00:00:14")
    result = _run(root)
    assert result["candidates"][0]["max_arcsec"]["pointing"] == pytest.approx(14)
    assert len(calls) == 1
    _star(write, name="wrong.fits", TCS_DEC="+00:00:16")
    result = _run(root)
    assert result["identity"] == "coordinate mismatch" and not result["suggestion"]


def test_stale_corrupt_and_failed_lookups(night, service, monkeypatch, tmp_path):
    root, write = night
    _, calls = service
    _star(write)
    _run(root)
    (path,) = (tmp_path / "cache").rglob("*.json")
    path.write_text("bad")
    assert "Unreadable" in str(_run(root)["notes"])
    assert len(calls) == 2
    entry = json.loads(path.read_text())
    entry["retrieved_utc"] = "2000-01-01T00:00:00+00:00"
    path.write_text(json.dumps(entry))

    def fail(url):
        raise TimeoutError("unreachable")

    monkeypatch.setattr(catalog, "_fetch", fail)
    review = _run(root)
    assert review["identity"] == "lookup failed" and not review["suggestion"]
    assert "Stale" in str(review["notes"]) and "unreachable" in str(review["notes"])
    assert json.loads(path.read_text()) == entry
    monkeypatch.setattr(catalog, "_fetch", lambda url: "<html>maintenance</html>")
    assert _run(root, "--refresh-standards")["identity"] == "lookup failed"


def test_tcs_only_reuses_stable_identifier_and_rejects_new_field(night, service):
    root, write = night
    _, calls = service
    _star(write, LS_VALID=0)
    first = _run(root)
    assert first["identity"] == "consistent"
    assert calls[0]["HD"] == ["111"]
    _star(write, name="visit.fits", TCS_DEC="+00:00:07", LS_VALID=0)
    second = _run(root)
    assert len(calls) == 2
    assert all(q["status"] == "cached" for q in second["queries"])
    assert second["candidates"][0]["max_arcsec"]["pointing"] == pytest.approx(7)
    _star(write, name="next.fits", TCS_DEC="+01:00:00", LS_VALID=0)
    assert _run(root)["identity"] == "coordinate mismatch"
    assert len(calls) == 3


def test_mixed_roles_and_nonstandard_frames(night, service):
    root, write = night
    _, calls = service
    write("science.fits", "HD_111", "target")
    write("other.fits", "HIP444", "standard", BEAM="B")
    _star(write)
    review = _run(root)
    assert not review["suggestion"] and "mixed roles" in str(review["notes"])
    assert len(calls) == 1


@pytest.mark.parametrize("value", ['""', "7", '"  "'])
def test_invalid_catalog_id(night, service, value):
    root, write = night
    _star(write)
    (root / "night.overrides.toml").write_text(
        f'[objects."HD_111"]\nframetype="standard"\ncatalog_id={value}\n'
    )
    assert main(["setup", str(root)]) == 2


def test_external_emission_and_multiplicity_flags(night, service):
    root, write = night
    rows, _ = service
    rows[ELS] = [dict(Source=DR3["Source"], ClassELS="BeStar")]
    rows[GAIA][0].update(NSS=1, VarFlag="VARIABLE")
    _star(write)
    candidate = _run(root)["candidates"][0]
    warnings = " ".join(candidate["suitability"])
    assert "emission" in warnings and "multiplicity" in warnings and "variability" in warnings


def test_invalid_service_units_and_missing_keys(night, service, monkeypatch):
    root, write = night
    rows, _ = service
    _star(write)
    xml = _votable(rows, rows).replace('unit="km/s"', 'unit="m/s"')
    monkeypatch.setattr(catalog, "_fetch", lambda url: xml)
    review = _run(root)
    assert review["identity"] == "lookup failed" and "units" in str(review["notes"])
    rows[ASCC][0]["ASCC"] = None
    monkeypatch.setattr(catalog, "_fetch", lambda url: _votable(rows, rows))
    assert _run(root)["identity"] == "lookup failed"


def test_unqueryable_label_and_no_pointing(night, service):
    root, write = night
    _, calls = service
    _star(write, "visitor standard", LS_VALID=0, TCS_RA=None)
    result = _run(root)
    assert result["identity"] == "unresolved" and not calls and not result["suggestion"]


def test_wrong_approved_id_stays_authoritative_and_is_flagged(night, service):
    root, write = night
    _star(write)
    ov = root / "night.overrides.toml"
    text = '[objects."HD_111"]\nframetype="standard"\ncatalog_id="HD 999"\nbmag=8.0\n'
    ov.write_text(text)
    review = _run(root)
    assert review["identity"] == "approved ID not confirmed"
    assert not review["suggestion"] and review["adopted"]["bmag"] == 8.0
    assert ov.read_text() == text


def test_output_cannot_overwrite_hardlinked_rules(night, service):
    root, write = night
    _star(write)
    ov = root / "night.overrides.toml"
    ov.write_text("# existing choices")
    (root / "night.shuck").hardlink_to(ov)
    assert main(["setup", str(root), "--resolve-standards"]) == 2
    assert ov.read_text() == "# existing choices"
