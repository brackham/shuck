"""Offline spectral displays, derived only from saved spectra and current QA sidecars."""

from __future__ import annotations

import base64
import hashlib
import json
from dataclasses import asdict
from functools import cached_property
from importlib.metadata import distribution
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from shuck.provenance import combined_inputs
from shuck.qa import draw_combination, draw_merge, draw_telluric
from shuck.qa_metadata import fmt, number
from shuck.qa_orders import clear_pixels, valid
from shuck.qa_panels import MULTIPLIER_LABEL, NORMALIZED_DEPTH, normalization, order_panels
from shuck.qa_paths import write_report_file
from shuck.qa_science_plots import EXPOSURE_FIELDS, absolute_plot, continuum_plot, exposure_plot
from shuck.qa_spectral import (
    FLUX_LABEL,
    display_range,
    display_settings,
    display_windows,
    gap_indices,
    spectral_view,
)
from shuck.report_data import Viewer
from shuck.report_plots import (
    _table_signature,
    check_telluric,
    png_info,
    read_merged,
    read_product,
    retire_png,
    select_png,
    write_plot,
)

TITLES = {
    "merge": "Merged spectrum",
    "absolute": "Absolute-flux order comparison",
    "combination": "Combined spectrum",
    "telluric": "Telluric correction",
    "exposures": "Exposure quality",
    "continuum": "Order-scale continuum modulation",
}
VIEWER_VERSION = 2
ASSETS = Path(__file__).with_name("report_assets")


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _signature(record):
    return _digest(json.dumps(record, sort_keys=True).encode())


def _assets(paths, refresh):
    """One unmodified Plotly bundle and license per night, from the pinned wheel."""
    package = distribution("plotly")
    license_text = package.read_text("licenses/LICENSE.txt")
    if not license_text:
        raise ValueError("Plotly license unavailable")
    files = {
        "plotly.min.js": package.locate_file("plotly/package_data/plotly.min.js").read_bytes(),
        "plotly-LICENSE.txt": license_text.encode(),
        "viewer.js": (ASSETS / "viewer.js").read_bytes(),
        "report.css": (ASSETS / "report.css").read_bytes(),
    }
    for name, data in files.items():
        path = paths.asset(name)
        if not path.is_file() or path.read_bytes() != data:
            if not refresh:
                raise ValueError(f"missing or outdated {name}")
            write_report_file(path, data)
    return {"plotly": package.version, **{k: _digest(v) for k, v in files.items()}}


def _encode(values, dtype="<f8"):
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode("ascii")


def _native(s):
    # Preserve even invalid samples. Only the drawing vectors acquire gaps.
    return dict(
        order=getattr(s, "order", None),
        wave=_encode(s.wavelength_micron),
        flux=_encode(s.flux),
        error=_encode(s.uncertainty),
        mask=_encode(s.mask, "<u2"),
        gaps=gap_indices(s.wavelength_micron).tolist(),
    )


def _script(path, signature, data=None):
    """Classic scripts work under file:// without local fetch, XHR or module imports."""
    if data is not None:
        body = (
            b"document.currentScript.shuck="
            + json.dumps(
                dict(signature=signature, **data), separators=(",", ":"), allow_nan=False
            ).encode()
            + b";\n"
        )
        write_report_file(path, f"// {signature} {_digest(body)}\n".encode() + body)
    else:
        header, _, body = path.read_bytes().partition(b"\n")
        if header != f"// {signature} {_digest(body)}".encode():
            raise ValueError(f"outdated data in {path.name}")
    return path, signature


def _source(path):
    stat = path.stat()
    return path.name, stat.st_size, stat.st_mtime_ns, _digest(path.read_bytes())


def _tables(kind, orders, models):
    spectra = []
    for s in orders:
        native = _native(s)
        if kind != "response":
            native["median"] = normalization(s)
        if kind == "combined":
            native["positive"] = normalization(s, positive=True)
        spectra.append(native)
    data = dict(spectra=spectra)
    if kind == "response":
        data["models"] = []
        by_order = {s["order"]: s for s in spectra}
        for model in models:
            entry = dict(_native(model), positive=normalization(model, positive=True))
            if entry["wave"] == by_order[model.order]["wave"]:
                del entry["wave"]
            data["models"].append(entry)
    return data


class _Products:
    """Cache reads and signed native scripts for one report, including shared standards."""

    def __init__(self, night, build):
        self.night = night
        self.build = build
        self.settings = display_settings()
        self.stamps = {}
        self.tables = {}
        self.scripts = {}

    @cached_property
    def assets(self):
        return _assets(self.night.paths, self.build)

    def stamp(self, path):
        if path not in self.stamps:
            self.stamps[path] = _source(path)
        return self.stamps[path]

    def read(self, path, kind, group):
        if path not in self.tables:
            self.tables[path] = (
                read_merged(path, group) if kind == "merged" else read_product(path, kind, group)
            )
        return self.tables[path]

    def shared(self, path, kind, group):
        if path not in self.scripts:
            script = self.night.paths.spectral(kind, group.id, "interactive", "js")
            signature = _signature(
                [kind, group.id, self.stamp(path), self.settings, VIEWER_VERSION]
            )
            data = _tables(kind, *self.tables[path][:2]) if self.build else None
            self.scripts[path] = _script(script, signature, data)
        return self.scripts[path]


def _inputs(night, group, kind):
    """Map a viewer's roles to saved products. No extraction arrays enter the browser."""
    files = {}

    def add(role, owner, product):
        suffix = "telluric" if product == "response" else product
        files[role] = (night.proc / f"{owner.id}.{suffix}.fits", product, owner)

    if kind in ("merge", "absolute"):
        if kind == "merge" or (night.proc / f"{group.id}.merged.fits").is_file():
            add("merged", group, "merged")
    if kind in ("absolute", "telluric", "continuum"):
        add("corrected", group, "corrected")
    if kind == "telluric":
        standard = night.groups.get(group.standard)
        if not standard:
            return None
        add("response", standard, "response")
        add("standard", standard, "combined")
    if kind == "combination" or (
        kind == "telluric" and (night.proc / f"{group.id}.combined.fits").is_file()
    ):
        add("combined", group, "combined")
    return files if all(p.is_file() for p, _, _ in files.values()) else None


def _merge(data, group, merged, output, full, metadata):
    draw_merge(merged, output, group.obs, png_metadata=metadata, full_path=full)
    windows = display_windows()
    view = spectral_view([merged], windows=windows)
    good = valid(merged)
    err = merged.uncertainty[good]
    selected = err[clear_pixels(merged.wavelength_micron[good], windows)] if view.clear else err
    data.update(
        view=asdict(view),
        note=view.note,
        unit=FLUX_LABEL,
        spectra=[_native(merged)],
        subtitle=group.obs.subtitle(group.merged_snr),
        overlaps=merged.overlap_ranges,
        error_range=[0, display_range(selected, robust=True)[1]],
        error_full=[0, display_range(err)[1]],
        snr_range=display_range(merged.flux[good] / err),
    )


def _combination(data, group, metrics, products, output, full, metadata):
    orders, _, header = products["combined"]
    scale = header.get("SCALEORD", metrics.get("scale_order", "—"))
    view = order_panels(orders)
    draw_combination(
        orders, scale, output, group.combined_obs, png_metadata=metadata, full_path=full, view=view
    )
    inputs = list(combined_inputs(header)) or list(
        zip(metrics.get("input_files") or [], metrics.get("scale_factors") or [], strict=False)
    )
    data.update(
        view=view,
        unit="DN/s",
        scales=[(name, number(value)) for name, value in inputs],
        subtitle=group.combined_obs.subtitle(group.combined_snr) + f" · Scale order {scale}",
    )


def _telluric(data, group, standard, products, output, full, metadata):
    orders, _, header = products["corrected"]
    multipliers, models, corr = products["response"]
    check_telluric(group, standard, header, corr)

    def aligned(items):
        lookup = {o.order: o for o in items}
        return [lookup[o.order] for o in orders]

    standards = aligned(products["standard"][0])
    models, multipliers = aligned(models), aligned(multipliers)
    uncorrected = ()
    if "combined" in products:
        raw, _, combo = products["combined"]
        science = {line[8:] for line in header.get("HISTORY", []) if line.startswith("SCIENCE ")}
        inputs = {name for name, _ in combined_inputs(combo)}
        if not (science and inputs and science != inputs):
            selected = {s.order for s in orders}
            uncorrected = [o for o in raw if o.order in selected]
    view = order_panels(
        orders, standards=standards, models=models, multipliers=multipliers, uncorrected=uncorrected
    )
    delta, velocity = header.get("AMDIFF"), corr.get("VEGASHFT")
    draw_telluric(
        orders,
        multipliers,
        standards,
        models,
        output,
        target=group.obs.target,
        mode=group.obs.mode,
        standard=standard.obs.target,
        difference=delta,
        velocity=velocity,
        png_metadata=metadata,
        full_path=full,
        view=view,
    )
    fields = [data["subtitle"], f"Standard {standard.obs.target}"]
    if delta is not None:
        fields.append(f"Δairmass (std − sci) {delta:+.3f}")
    if velocity is not None:
        fields.append(f"Vega shift {velocity:+.3f} km/s")
    data.update(
        view=view,
        subtitle=" · ".join(filter(None, fields)),
        unit=FLUX_LABEL,
        multiplier=MULTIPLIER_LABEL,
        uncorrected=bool(uncorrected),
    )


def _draw(group, kind, diag, products, standard, output, full, stamp):
    data = dict(
        kind=kind,
        title=f"{group.obs.target} · {group.obs.mode} — {TITLES[kind]}",
        subtitle=group.obs.subtitle(None),
    )
    m = diag.metrics
    metadata = {"Shuck-Display": stamp}
    if kind == "merge":
        _merge(data, group, products["merged"], output, full, metadata)
    elif kind == "combination":
        _combination(data, group, m, products, output, full, metadata)
    elif kind == "telluric":
        _telluric(data, group, standard, products, output, full, metadata)
    elif kind == "exposures":
        rows = m["exposures"]
        if [r["name"] for r in rows] != [x.name for x in group.exposures]:
            raise ValueError("exposure membership differs from gallery")
        exposure_plot(rows, m["flags"], group, output, m["signature"], display=stamp)
        data.update(rows=rows, flags=m["flags"], fields=EXPOSURE_FIELDS)
        if not group.membership_known:
            data["subtitle"] += " · Planned members"
        if missing := sum(not r["utc"] for r in rows):
            data["subtitle"] += f" · UTC unavailable for {missing}"
    else:
        orders = products["corrected"][0]
        if kind == "absolute":
            merged = products.get("merged")
            absolute_plot(
                orders, merged, m, group, output, m["signature"], display=stamp, full_path=full
            )
            view = spectral_view([*orders, merged] if merged else orders)
            data.update(pairs=m["pairs"])
        else:
            if m["orders"] != [o.order for o in orders]:
                raise ValueError("continuum and corrected order lists differ")
            view = spectral_view(orders)
            continuum_plot(
                orders, m, group, output, m["signature"], display=stamp, full_path=full, view=view
            )
            data.update(
                metrics={k: v for k, v in m.items() if k not in ("provenance", "signature")}
            )
            data["subtitle"] += (
                f" · Stack contrast {fmt(m['contrast_pct'], 2)}% · Span {fmt(m['span_pct'], 2)}%"
                + f" · {m['measured_orders']}/{len(orders)} contrasts · Experimental"
            )
        data.update(view=asdict(view), note=view.note, unit=FLUX_LABEL)
    return data


def _static(night, group, kind, diag, stamp, products, standard):
    full = night.paths.spectral(kind, group.id, "full", "png")
    data = None
    if products is not None:
        with TemporaryDirectory() as tmp:
            default = Path(tmp) / diag.png.name
            expanded = Path(tmp) / "full.png"
            data = _draw(group, kind, diag, products, standard, default, expanded, stamp)
            write_plot(diag.png, default)
            if expanded.exists():
                write_plot(full, expanded)
            else:
                old = png_info(full)
                if old.get("Shuck-Range") == "full" and (
                    old.get("Shuck-Display") or old.get("Shuck-QA")
                ):
                    retire_png(night, full)
    select_png(night, group, kind, diag, stamp, refreshed=products is not None)
    info = png_info(full)
    if (
        info.get("Shuck-Range") == "full"
        and info.get("Shuck-Display", info.get("Shuck-QA")) == stamp
    ):
        diag.full_png = full
    return data


def _select(cache, group, kind, diag):
    night = cache.night
    files = _inputs(night, group, kind)
    if files is None:
        return
    script = night.paths.spectral(kind, group.id, "interactive", "js")
    standard = night.groups.get(group.standard)
    stamps = {name: cache.stamp(p) for name, (p, _, _) in files.items()}
    if kind == "exposures":
        for path in (
            night.proc / f"{group.id}.combined.fits",
            group.diagnostics["combination"].json,
        ):
            if path.is_file():
                stamps[path.name] = cache.stamp(path)
        for exposure in group.exposures:
            path = night.proc / f"{Path(exposure.name).stem}.extracted.fits"
            for p in (path, exposure.diagnostic.json):
                if p.is_file():
                    stamps[p.name] = cache.stamp(p)
    context = [asdict(group.combined_obs if kind == "combination" else group.obs), diag.metrics]
    if kind == "telluric":
        context.append(
            [
                standard.id,
                standard.obs.target,
                [x.name for x in standard.exposures],
                [x.name for x in group.exposures],
            ]
        )
    if kind in ("combination", "telluric"):
        context.append(dict(version=2, normalized_depth=NORMALIZED_DEPTH, clear=True))
    if kind == "exposures":
        context.append(EXPOSURE_FIELDS)
    # Recognize signed Phase 1 PNGs when opening an older night without a refresh.
    stamp = _signature([kind, list(stamps.values()), *context, cache.settings])
    if kind in ("combination", "telluric") and not cache.build:
        sources = [
            p for name, (p, _, _) in files.items() if name != "combined" or kind == "combination"
        ]
        old = _table_signature(group, kind, sources, standard)
        if png_info(diag.png).get("Shuck-Display") == old:
            select_png(night, group, kind, diag, old, refreshed=False)
            return
    products = {key: cache.read(*entry) for key, entry in files.items()} if cache.build else None
    data = _static(night, group, kind, diag, stamp, products, standard)
    if not cache.build and not script.is_file():
        return
    sources = {}
    for role, entry in files.items():
        if role == "merged":
            if kind == "absolute":
                merged = group.diagnostics["merge"].viewer
                if not merged:
                    raise ValueError("merged display unavailable")
                sources[role] = (merged.payload, merged.signature)
        else:
            sources[role] = cache.shared(*entry)
    signature = _signature(
        [stamp, VIEWER_VERSION, cache.assets, {k: v[1] for k, v in sources.items()}]
    )
    _script(script, signature, data)
    gallery = night.paths.report("extractions", group.id) if kind == "exposures" else None
    diag.viewer = Viewer(script.with_suffix(".html"), script, signature, sources, gallery)


def select_viewers(night, *, refresh, new_reduction):
    """Select signed displays without reading spectral arrays on plain report builds."""
    cache = _Products(night, refresh or new_reduction)
    for group in night.groups.values():
        for kind in TITLES:
            diag = group.diagnostics.get(kind) or group.scientific.get(kind)
            if not diag:
                continue
            try:
                _select(cache, group, kind, diag)
            except (ImportError, KeyError, ValueError, TypeError, OSError, IndexError) as exc:
                group.issues.append(f"Could not load {kind} display: {exc}. Try --refresh-plots.")
