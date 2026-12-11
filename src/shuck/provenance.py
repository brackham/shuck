"""Reduction provenance and reproducibility metadata."""

import hashlib

from shuck.control import ControlFile, render_control_file


def plan_digest(control: ControlFile) -> str:
    """Identify the parsed reduction plan independent of comments and its location."""
    return hashlib.sha256(render_control_file(control).encode()).hexdigest()


def combined_inputs(header):
    """Yield raw filenames and recorded scale factors from combined FITS HISTORY."""
    for line in header.get("HISTORY", []):
        if line.startswith("INPUT "):
            name, _, scale = line[6:].rpartition(" SCALE ")
            if name:
                yield name, scale
