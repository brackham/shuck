"""Setup-only comparisons against small analytic observing sequences."""

import json

import pytest

from shuck.control import ControlFileError, build_setup_control, validate_control_file
from shuck.setup_report import render_markdown, render_terminal
from shuck.setup_summary import build_setup_summary


def _match(root):
    result = build_setup_control(root)
    summary = build_setup_summary(result)
    json.dumps(summary, allow_nan=False)
    (product,) = summary["products"]
    return product["matching"], summary


def _star(write, name="A", time=600, air=1.1, ra="01:25:00", **extra):
    write(name + ".fits", name, "standard", seconds=time, TCS_AM=air, TCS_RA=ra, **extra)


def test_single_group_means_midnight_and_wrap(night):
    root, write = night
    write("one.fits", seconds=0, TCS_AM=1.1, TCS_RA="23:59:00", TCS_DEC="+00:00:00")
    write("two.fits", seconds=60, TCS_AM=1.2, ITIME=30, TCS_RA="23:59:00", TCS_DEC="+00:00:00")
    write("dark.fits", "dark", "calibration", seconds=120)
    _star(write, time=90, air=1.17, ra="00:01:00", TCS_DEC="+00:00:00")
    m, s = _match(root)
    (c,) = m["candidates"]
    g = s["products"][0]["observations"]
    assert g["first_utc"] == "2026-01-01T23:59:30"
    assert g["mean_utc"] == "2026-01-02T00:00:00"
    assert g["last_utc"] == "2026-01-02T00:00:30"
    assert g["count"] == 2 and g["integration_s"] == 80
    assert g["mean_airmass"] == pytest.approx(1.15)
    assert g["integration_weighted_airmass"] == pytest.approx(1.175)
    assert (g["min_airmass"], g["max_airmass"]) == (1.1, 1.2)
    assert c["standard_order"] == "after" and c["delta_min"] == c["abs_min"] == 1
    assert c["delta_airmass"] == pytest.approx(0.02)
    assert c["separation_deg"] == pytest.approx(0.5)
    assert c["distance"]["score"] == pytest.approx(0.2 + 1 / 60 + 0.25 * 0.5 / 30)
    assert m["status"] == "automatic" and m["selected"] == "A_J3"
    assert s["standards"][0]["missing"] == ["bmag", "vmag", "rv_kms"]
    assert "A_J3 | +0.020 | +1.0 | 0.5" in render_markdown(s)
    assert "Supply bmag, vmag, rv_kms" in render_terminal(s)


@pytest.mark.parametrize(
    "worse",
    [
        dict(air=1.17),
        dict(time=3000),
        dict(ra="05:00:00"),
    ],
)
def test_multiple_clear_preferences_and_observer_precedence(night, worse):
    root, write = night
    write("science.fits")
    _star(write, "Z")
    _star(write, "A", **worse)
    m, _ = _match(root)
    assert m["automatic"] == m["selected"] == m["recommendation"] == "Z_J3"
    assert [c["comb_id"] for c in m["candidates"]] == ["Z_J3", "A_J3"]
    ov = root / "night.overrides.toml"
    ov.write_text('[associations."Planet_J3"]\ntelluric_group="A_J3"')
    choice, s = _match(root)
    assert choice["status"] == "explicit" and choice["selected"] == "A_J3"
    assert choice["recommendation"] == m["recommendation"]
    assert "Observer selected `A_J3` over `Z_J3`" in render_markdown(s)
    assert not any(c["category"] == "telluric" for c in s["concerns"])
    ov.write_text(ov.read_text() + '\n[files."science.fits"]\ntelluric_group="Z_J3"')
    final, s = _match(root)
    assert final["selected"] == "Z_J3" and final["status"] == "explicit"
    assert s["exposures"]["science.fits"]["sources"]["telluric_group"] == '[files."science.fits"]'


@pytest.mark.parametrize("air,expected", [(1.1, None), (1.101, "A_J3")])
def test_ties_require_review_even_with_deterministic_order(night, air, expected):
    root, write = night
    write("science.fits")
    _star(write, "Z", air=air)
    _star(write, "A")
    m, s = _match(root)
    assert [c["rank"] for c in m["candidates"]] == [1, 2 if expected else 1]
    assert m["recommendation"] == expected and m["selected"] is None
    assert m["status"] == ("review" if expected else "unresolved")
    assert _match(root) == (m, s)
    assert "Set telluric_group" in render_terminal(s)
    assert any(
        d.code == "unresolved-telluric"
        for d in validate_control_file(build_setup_control(root).control).errors
    )


@pytest.mark.parametrize(
    "worse,reason",
    [
        (dict(air=1.23), "airmass"),
        (dict(time=3700), "60 min"),
        (dict(ra="06:00:00"), "30 deg"),
    ],
)
def test_even_sole_poor_match_needs_confirmation(night, worse, reason):
    root, write = night
    write("science.fits")
    _star(write, **worse)
    m, s = _match(root)
    assert m["status"] == "review" and reason in str(m["review_reasons"])
    assert "Consider A_J3" in render_terminal(s)
    _star(write, "B", air=1.9)
    assert _match(root)[0]["selected"] is None


def test_score_win_reversed_by_time_weight(night):
    root, write = night
    write("science.fits")
    _star(write, "A", time=0, air=1.14)
    _star(write, "B", time=2520)
    m, _ = _match(root)
    assert m["lead"] == pytest.approx(0.3)
    assert m["recommendation"] == "A_J3" and m["automatic"] is None
    assert "lead depends on weights" in m["review_reasons"]


def test_large_tradeoff_survives_weight_change_but_needs_review(night):
    root, write = night
    write("science.fits")
    _star(write, "A", time=0, air=1.16)
    _star(write, "B", time=7200)
    m, _ = _match(root)
    assert m["recommendation"] == "A_J3" and m["selected"] is None
    assert "another standard is materially closer in airmass" in m["review_reasons"]


@pytest.mark.parametrize(
    "extra,field,issue",
    [
        (dict(air=None), "delta_airmass", "missing or invalid"),
        (dict(air=0.9), "delta_airmass", "missing or invalid"),
        (dict(ra=None), "separation_deg", "missing coordinates"),
        (dict(ra="15.4"), "separation_deg", "invalid sexagesimal"),
        (dict(ra="25:01:02"), "separation_deg", "invalid sexagesimal"),
        (dict(TCS_DEC="+91:00:00"), "separation_deg", "invalid sexagesimal"),
        (dict(TIME_OBS=None, MJD_OBS=None), "delta_min", "missing UTC"),
        (dict(DATE_OBS="2026-01-05"), "delta_min", "inconsistent UTC"),
        (dict(TCS_OBJ="Other"), None, "disagrees"),
        (dict(ra="01:23:45"), None, "possible same object"),
    ],
)
def test_bad_metadata_never_improves_a_rank(night, extra, field, issue):
    root, write = night
    write("science.fits")
    _star(write, **extra)
    m, s = _match(root)
    (c,) = m["candidates"]
    assert m["status"] == "unresolved" and c["rank"] is None
    assert issue in str(c["issues"]) and issue in render_markdown(s)
    if field:
        assert c[field] is None
    _star(write, "B")
    m, _ = _match(root)
    assert m["recommendation"] == "B_J3" and m["selected"] is None


def test_inconsistent_active_pointing_exclusions_and_inactive_groups(night):
    root, write = night
    write("planet.fits")
    _star(write)
    write("bad.fits", "A", "standard", seconds=610, TCS_RA="02:00:00", TCS_AM=2)
    write("nod.fits", "A", "standard", seconds=620, BEAM="B", TCS_RA=None)
    _star(write, "B")
    _star(write, "C", BEAM="B")
    m, _ = _match(root)
    assert m["selected"] is None and "inconsistent pointings" in str(m["candidates"][-1]["issues"])
    (root / "night.overrides.toml").write_text(
        '[objects."B"]\nframetype="ignore"\n[files."bad.fits"]\nframetype="ignore"'
    )
    m, s = _match(root)
    assert m["selected"] == "A_J3" and len(m["candidates"]) == 1
    assert s["standards"][0]["files"] == ["A.fits"]
    assert m["candidates"][0]["delta_airmass"] == 0


def test_instrumental_requirements_and_explicit_slit_mismatch(night):
    root, write = night
    write("planet.fits")
    _star(write, "K", XDTILT="Kgas")
    _star(write, "Narrow", SLIT=0.375)
    _star(write, "Unknown", SLIT=None)
    _star(write, "Bad", SLIT=0.9)
    _star(write, "Other", INSTRUME="camera")
    rules = root / "night.overrides.toml"
    rules.write_text('[files."Other.fits"]\nframetype="standard"')
    m, s = _match(root)
    assert m["status"] == "unavailable"
    assert m["ineligible"] == {
        "K_Kgas": "different or unsupported mode",
        "Narrow_J3": "different slit widths",
        "Unknown_J3": "standard missing or invalid slit",
        "Bad_J3": "standard unsupported IP slit",
        "Other_J3": "standard unsupported or missing instrument",
    }
    assert "No compatible active standard" in render_markdown(s)
    rules.write_text('[associations."Planet_J3"]\ntelluric_group="Narrow_J3"')
    with pytest.raises(ControlFileError, match="different slit widths"):
        build_setup_control(root)


def test_visit_conflict_can_be_resolved_with_existing_file_rules(night):
    root, write = night
    write("early.fits", seconds=0)
    _star(write, "A", time=60)
    _star(write, "B", time=3000)
    write("late.fits", seconds=3060)
    m, s = _match(root)
    assert m["visit_conflict"] and not m["selected"]
    assert "B01 → A_J3, B04 → B_J3" in render_markdown(s)
    assert "separate combination groups" in render_markdown(s)
    assert s["products"][0]["files"] == ["early.fits", "late.fits"]
    (root / "night.overrides.toml").write_text(
        '[files."late.fits"]\ncomb_id="Later"\n[associations."Later"]\ntelluric_group="B_J3"'
    )
    split = build_setup_summary(build_setup_control(root))
    assert [p["matching"]["selected"] for p in split["products"]] == ["A_J3", "B_J3"]


def test_combined_standard_has_no_shortcut_through_a_near_visit(night):
    root, write = night
    _star(write, time=0, air=1.0)
    write("science.fits", seconds=4200)
    write("late.fits", "A", "standard", seconds=8400, TCS_RA="01:25:00", TCS_AM=1.2)
    m, s = _match(root)
    (c,) = m["candidates"]
    assert c["delta_min"] == 0 and c["delta_airmass"] == pytest.approx(0)
    assert c["distance"]["minutes"] == 70 and c["distance"]["airmass"] == pytest.approx(0.1)
    assert [p["standard_order"] for p in c["visit_pairs"]] == ["before", "after"]
    assert m["selected"] is None and "visit separation > 60 min" in render_markdown(s)
    write("close.fits", "A", "standard", seconds=4210, TCS_RA="01:25:00")
    m, s = _match(root)
    assert m["selected"] is None and s["standards"][0]["active"] == 3
