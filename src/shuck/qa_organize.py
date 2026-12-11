"""Explicit, previewable migration of flat Shuck diagnostic archives."""

from __future__ import annotations

import hashlib
import json
import shutil
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
from PIL import Image

from shuck.provenance import combined_inputs
from shuck.qa_paths import (
    CALIBRATION_STAGES,
    CATEGORIES,
    SPECTRAL_STAGES,
    STAGES,
    QAPaths,
    basename,
    diagnostic_pair,
    manifest_path,
)


def _digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").digest()


def _metrics(path):
    if path.is_file() and not path.is_symlink():
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            return data if isinstance(data, dict) else {}
        except (OSError, ValueError):
            pass
    return {}


class _Identities:
    """Match legacy prefixes to products using the plan and recorded memberships."""

    def __init__(self, control, paths, proc, messages):
        self.paths = paths
        self.aliases = defaultdict(set)
        self.recorded = defaultdict(set)
        self.planned = defaultdict(set)
        groups = set()
        for row in control.data:
            if basename(row.filename):
                self.add("extraction", Path(row.filename).stem)
                if basename(row.comb_id):
                    self.planned[row.filename].add(row.comb_id)
                    groups.add(row.comb_id)
        for cal in control.calibrations:
            if basename(cal.calib_id):
                for stage in CALIBRATION_STAGES:
                    self.add(stage, cal.calib_id)
        combined = {p.name.removesuffix(".combined.fits"): p for p in proc.glob("*.combined.fits")}
        # Old groups may exist only as a combination JSON.
        combination_dir = paths.stage_directory("combination")
        for directory in (paths.root, combination_dir):
            for p in directory.glob("combination_*.json"):
                if "scale_factors" in _metrics(p):
                    groups.add(p.stem.removeprefix("combination_"))
        for group in sorted(groups | combined.keys()):
            for stage in SPECTRAL_STAGES:
                self.add(stage, group)
            qa = paths.discover("combination", group)[1]
            listed = _metrics(qa).get("input_files", [])
            members = (
                {name for name in listed if basename(name)} if isinstance(listed, list) else set()
            )
            if group in combined:
                try:
                    members.update(
                        name for name, _ in combined_inputs(fits.getheader(combined[group], 0))
                    )
                except (OSError, ValueError) as exc:
                    messages.append(f"Unreadable membership in {combined[group].name}: {exc}")
            for name in members:
                if basename(name):
                    self.add("extraction", Path(name).stem)
                    self.recorded[name].add(group)

    def add(self, stage, key):
        for prefix in self.paths.legacy_prefixes(stage, key):
            self.aliases[prefix.name].add(key)

    def destination(self, prefix, data, listed, messages):
        stage, _, label = prefix.name.partition("_")
        if stage not in STAGES or not basename(label):
            return None
        candidates = self.aliases[prefix.name]
        source = data.get("input_file") if stage == "extraction" else None
        if source is not None:
            if not basename(source) or prefix not in self.paths.legacy_prefixes(
                stage, Path(source).stem
            ):
                messages.append(f"Conflicting exposure identity: {prefix.name}")
                return None
            key = Path(source).stem
        elif len(candidates) == 1:
            key = next(iter(candidates))
        elif candidates:
            messages.append(f"Ambiguous filename: {prefix.name}")
            return None
        elif listed:
            key = label
        else:
            # Distinctive sidecar fields also recognize products from retired groups.
            marker = {
                "flat": "in_order_percentiles",
                "wavecal": "rms_angstrom",
                "rectification": "slope_fit_used_count",
                "combination": "scale_factors",
                "telluric": "standard_group",
                "merge": "overlap_ranges_micron",
            }
            if marker.get(stage) not in data:
                return None
            key = label
        group = None
        if stage == "extraction":
            name = source or f"{key}.fits"
            groups = self.recorded[name] or self.planned[name]
            if len(groups) == 1:
                group = next(iter(groups))
            else:
                why = "multiple recorded groups" if groups else "no recorded group"
                messages.append(f"Preserve {prefix.name} in unassigned ({why})")
        return self.paths.prefix(stage, key, group)


@dataclass
class Organization:
    paths: QAPaths
    summary: Path
    original: bytes | None
    entries: list[str]
    moves: dict[Path, Path] = field(default_factory=dict)
    messages: list[str] = field(default_factory=list)
    conflicts: bool = False

    def schedule(self, pairs):
        """Check every alias before accepting any member of a conflicting pair."""
        sources = defaultdict(list)
        for pair in pairs:
            for src, dst in pair:
                sources[dst].append(src)
        blocked = set()
        for dst, candidates in sources.items():
            if dst.resolve() != dst or (dst.exists() and not dst.is_file()):
                blocked.add(dst)
                continue
            files = [*candidates, dst] if dst.exists() else candidates
            if any(p.is_symlink() for p in files):
                blocked.add(dst)
            elif len(files) > 1 and len({_digest(p) for p in files}) > 1:
                blocked.add(dst)
        for pair in pairs:
            conflicts = [dst for _, dst in pair if dst in blocked]
            if conflicts:
                self.conflicts = True
                self.messages.append(
                    "Conflict; retained "
                    + ", ".join(src.name for src, _ in pair)
                    + " (destination "
                    + str(conflicts[0])
                    + ")"
                )
            else:
                self.moves.update(pair)

    def updated_entries(self):
        # Preserve order and membership, including historic absolute paths from
        # before a night directory was moved. Match flat files and companion plots
        # separately because both can have the same basename.
        moved = {
            src.relative_to(self.paths.root): manifest_path(dst, self.summary)
            for src, dst in self.moves.items()
        }
        result = []
        for entry in self.entries:
            p = Path(entry)
            if p.parent.name == self.paths.legacy_plots.name:
                name = Path(p.parent.name) / p.name
            elif p.parent.name == self.paths.root.name or basename(entry):
                name = Path(p.name)
            else:
                result.append(entry)
                continue
            result.append(moved.get(name, entry))
        return result

    def apply(self):
        # Keep every source until all copies and the manifest are in place. A retry
        # recognizes completed copies, including after an interrupted manifest update.
        for src, dst in self.moves.items():
            if src.is_symlink() or dst.resolve() != dst:
                raise ValueError(f"Path changed after preview; retained {src}")
            dst.parent.mkdir(parents=True, exist_ok=True)
            if not dst.exists():
                with src.open("rb") as reader, dst.open("xb") as writer:
                    shutil.copyfileobj(reader, writer)
                shutil.copystat(src, dst)
            if dst.is_symlink() or _digest(src) != _digest(dst):
                raise ValueError(f"Destination differs from source; retained both: {dst}")
        if self.original is not None:
            if self.summary.read_bytes() != self.original:
                raise ValueError(f"Run summary changed during migration: {self.summary}")
            data = json.loads(self.original)
            updated = self.updated_entries()
            if updated != self.entries:
                data["qa_files"] = updated
                with TemporaryDirectory(dir=self.summary.parent) as tmp:
                    staged = Path(tmp) / self.summary.name
                    staged.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                    # The report uses this timestamp as the last completed run time.
                    shutil.copystat(self.summary, staged)
                    staged.replace(self.summary)
        for src, dst in self.moves.items():
            if _digest(src) != _digest(dst):
                raise ValueError(f"File changed during migration; retained both: {src}")
            src.unlink()
        legacy = self.paths.legacy_plots
        if legacy.is_dir() and not legacy.is_symlink() and not any(legacy.iterdir()):
            legacy.rmdir()


def plan_organization(control):
    paths = QAPaths.from_control(control)
    proc = (control.source_path.resolve().parent / control.shuck.proc_dir).resolve()
    summary = proc / "shuck_pipeline_summary.json"
    if summary.is_symlink():
        raise ValueError(f"Review symlinked run summary before organizing: {summary}")
    original = summary.read_bytes() if summary.is_file() else None
    data = json.loads(original) if original is not None else {}
    if not isinstance(data, dict):
        raise ValueError(f"Expected a JSON object in {summary}")
    entries = data.get("qa_files", [])
    if not isinstance(entries, list) or not all(isinstance(v, str) for v in entries):
        raise ValueError(f"Invalid qa_files in {summary}")
    plan = Organization(paths, summary, original, entries)
    recorded = {Path(v).name for v in entries}
    pairs = []
    prefixes = set()
    for src in sorted(paths.root.iterdir() if paths.root.is_dir() else []):
        if src.is_symlink():
            plan.messages.append(f"Retained symlink: {src.name}")
        elif src.is_file() and src.suffix in (".png", ".json"):
            prefixes.add(src.with_suffix(""))
        elif src != paths.report() and not (
            src.is_dir()
            and src.name
            in {
                *CATEGORIES,
                paths.asset("").name,
                paths.diagnostics.name,
                paths.legacy_plots.name,
            }
        ):
            plan.messages.append(f"Unrecognized; retained: {src.name}")
    ids = _Identities(control, paths, proc, plan.messages) if prefixes else None
    for prefix in sorted(prefixes):
        png, metrics = diagnostic_pair(prefix)
        files = [p for p in (png, metrics) if p.is_file()]
        dest = ids.destination(
            prefix, _metrics(metrics), any(p.name in recorded for p in files), plan.messages
        )
        if dest is None:
            plan.messages.append(
                "Unrecognized or ambiguous; retained: " + ", ".join(p.name for p in files)
            )
            continue
        pairs.append([(p, Path(f"{dest}{p.suffix}")) for p in files])
    legacy = paths.legacy_plots
    if legacy.is_dir() and not legacy.is_symlink():
        for src in sorted(legacy.iterdir()):
            stage, _, key = src.stem.partition("_")
            if (
                src.is_file()
                and src.suffix == ".png"
                and stage in SPECTRAL_STAGES
                and basename(key)
            ):
                try:
                    with Image.open(src) as image:
                        if image.info.get("Shuck-QA"):
                            pairs.append([(src, paths.refreshed(stage, key))])
                            continue
                except (OSError, ValueError):
                    pass
            plan.messages.append(f"Unrecognized; retained: {legacy.name}/{src.name}")
    plan.schedule(pairs)
    return plan
