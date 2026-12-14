"""Filesystem conventions shared by reduction, report generation and archive migration."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

CALIBRATION_STAGES = ("flat", "wavecal", "rectification")
SPECTRAL_STAGES = ("combination", "telluric", "merge")
STAGES = (*CALIBRATION_STAGES, "extraction", *SPECTRAL_STAGES)
DISPLAY_STAGES = {
    "merge": "merge",
    "absolute": "merge",
    "combination": "combination",
    "exposures": "combination",
    "combined": "combination",
    "telluric": "telluric",
    "continuum": "telluric",
    "corrected": "telluric",
    "response": "telluric",
}
CATEGORIES = {
    "science": "Science products",
    "standard": "Telluric standards",
    "calibrations": "Calibration sets",
    "extractions": "Extraction galleries",
}


def basename(value):
    return isinstance(value, str) and value not in ("", ".", "..") and Path(value).name == value


def diagnostic_pair(prefix):
    return Path(f"{prefix}.png"), Path(f"{prefix}.json")


def writer_paths(prefix):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    return diagnostic_pair(prefix)


def manifest_path(path, summary):
    """QA manifest entries travel with the night, relative to the summary's directory."""
    return os.path.relpath(path, summary.parent)


@dataclass(frozen=True)
class QAPaths:
    root: Path

    @classmethod
    def from_control(cls, control):
        return cls((control.source_path.resolve().parent / control.shuck.qa_dir).resolve())

    @property
    def diagnostics(self):
        return self.root / "diagnostics"

    @property
    def legacy_plots(self):
        return self.root / "spectral-plots"

    def prefix(self, stage, key, group=None):
        if stage not in STAGES or not basename(key):
            raise ValueError(f"Invalid QA product: {stage} {key!r}")
        directory = self.stage_directory(stage)
        if stage == "extraction":
            if group is None:
                directory = self.diagnostics / "unassigned" / stage
            elif basename(group):
                directory /= group
            else:
                raise ValueError(f"Invalid extraction group: {group!r}")
        return directory / f"{stage}_{key}"

    def stage_directory(self, stage):
        return self.diagnostics / stage

    def legacy_prefixes(self, stage, key):
        full = self.root / f"{stage}_{key}"
        # The earliest writers used with_suffix and dropped the final .a beam.
        return tuple(dict.fromkeys((full, full.with_suffix(""))))

    def discover(self, stage, key, group=None):
        """Prefer an organized pair. Never combine sidecars from different pairs."""
        prefixes = (self.prefix(stage, key, group), *self.legacy_prefixes(stage, key))
        for prefix in prefixes:
            pair = diagnostic_pair(prefix)
            if any(p.is_file() for p in pair):
                return pair
        return diagnostic_pair(prefixes[0])

    def legacy_figures(self, kind, key):
        """Old display-only copies. New plots use the PNG beside the measurements."""
        stage = DISPLAY_STAGES[kind]
        directory = self.prefix(stage, key).parent
        name = f"{kind}_{key}.png"
        return directory / "refreshed" / name, self.legacy_plots / name

    def spectral(self, kind, key, directory, suffix):
        if kind not in DISPLAY_STAGES or not basename(key):
            raise ValueError(f"Invalid spectral figure: {kind} {key!r}")
        return self.stage_directory(DISPLAY_STAGES[kind]) / directory / f"{kind}_{key}.{suffix}"

    def report(self, category=None, key=None):
        directory = self.root if category is None else self.root / category
        if key is not None and not basename(key):
            raise ValueError(f"Invalid QA report ID: {key!r}")
        # "index" is also a valid user-selected combination ID.
        if key and key.casefold() == "index":
            directory /= "groups"
        return directory / ("index.html" if key is None else f"{key}.html")

    def asset(self, name):
        return self.root / "assets" / name


def write_report_file(path, data):
    if path.resolve() != path:
        raise ValueError(f"Report destination follows a symlink: {path}")
    if path.suffix == ".html" and path.is_file():
        with path.open("rb") as stream:
            if b" | Shuck QA</title>" not in stream.read(8192):
                raise ValueError(f"Report destination contains a different document: {path}")
    if path.is_file() and path.read_bytes() == data:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        staged = Path(tmp) / path.name
        staged.write_bytes(data)
        staged.replace(path)
