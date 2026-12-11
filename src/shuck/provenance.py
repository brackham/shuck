"""Reduction provenance and reproducibility metadata."""

import hashlib

from shuck.control import ControlFile, render_control_file


def plan_digest(control: ControlFile) -> str:
    """Identify the parsed reduction plan independent of comments and its location."""
    return hashlib.sha256(render_control_file(control).encode()).hexdigest()
