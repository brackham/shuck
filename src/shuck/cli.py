"""Command-line entry points for shuck."""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence
from pathlib import Path

from shuck.control import (
    SUPPORTED_BACKGROUND_METHODS,
    ControlFile,
    ControlFileError,
    SetupResult,
    build_setup_control,
    parse_control_file,
    validate_control_file,
    write_control_file,
)
from shuck.io import write_fits_observation_log
from shuck.pipeline import run_pipeline
from shuck.qa_organize import plan_organization
from shuck.report import generate_report
from shuck.setup_report import control_notes, render_markdown, render_terminal
from shuck.setup_summary import build_setup_summary

STAGES = ("calibrate", "extract", "combine", "telluric", "merge")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="shuck")
    subparsers = parser.add_subparsers(dest="command", required=True)

    setup = subparsers.add_parser(
        "setup", help="Generate a .shuck plan and Markdown and JSON night summaries."
    )
    setup.add_argument(
        "directory",
        metavar="DIRECTORY",
        help="Raw-data directory or night directory containing an immediate raw/ subdirectory.",
    )
    setup.add_argument(
        "-o",
        "--output",
        help="Output path (default: <night-directory>/<night-directory>.shuck).",
    )
    setup.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace an existing control file (required for an existing explicit --output).",
    )
    setup.add_argument(
        "--overrides",
        help="Override TOML path (default: <night-directory>/<night-directory>.overrides.toml).",
    )
    setup.add_argument(
        "--write-log",
        action="store_true",
        help="Write <night-directory>/<night-directory>.obslog.csv from all FITS headers.",
    )

    setup.add_argument(
        "--resolve-standards",
        action="store_true",
        help="Review standard identities and values with VizieR (may use network).",
    )
    setup.add_argument(
        "--refresh-standards",
        action="store_true",
        help="Resolve standards using fresh VizieR queries, bypassing the local cache.",
    )

    qa = subparsers.add_parser("qa", help="Build an offline HTML report from saved products.")
    qa.add_argument("control_file")
    qa.add_argument(
        "--organize",
        action="store_true",
        help="Move recognized legacy diagnostics into stage directories.",
    )
    qa.add_argument(
        "--dry-run", action="store_true", help="Preview --organize without writing files."
    )
    qa.add_argument(
        "--refresh-plots",
        action="store_true",
        help="Refresh scientific QA, spectral PNGs and offline viewers from saved products.",
    )

    for stage in STAGES:
        command = subparsers.add_parser(stage, help=f"Run the {stage} stage.")
        command.add_argument("control_file")
        if stage != "calibrate":
            command.add_argument(
                "--reuse-extractions",
                action="store_true",
                help="Reuse current checksummed extraction products instead of recomputing them.",
            )

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "qa":
        try:
            control = parse_control_file(args.control_file)
        except (OSError, ValueError) as exc:
            print(f"shuck: cannot read QA control file: {exc}", file=sys.stderr)
            return 2
        if args.dry_run and (not args.organize or args.refresh_plots):
            parser.error("--dry-run requires --organize and cannot refresh plots")
        conflicts = False
        if args.organize:
            try:
                plan = plan_organization(control)
                for src, dst in plan.moves.items():
                    print(
                        f"{src.relative_to(plan.paths.root)} → {dst.relative_to(plan.paths.root)}"
                    )
                for message in plan.messages:
                    print(f"shuck: review: {message}", file=sys.stderr)
                conflicts = plan.conflicts
                changed = sum(
                    a != b for a, b in zip(plan.entries, plan.updated_entries(), strict=True)
                )
                print(
                    f"{len(plan.moves)} diagnostic files to organize, "
                    f"{changed} QA manifest paths to update"
                )
                if args.dry_run:
                    return int(conflicts)
                plan.apply()
            except (OSError, ValueError) as exc:
                print(f"shuck: could not organize QA: {exc}", file=sys.stderr)
                return 2
        return _report(control, refresh_plots=args.refresh_plots and not conflicts) or int(
            conflicts
        )
    if args.command == "setup":
        try:
            _setup(args)
        except (OSError, ValueError) as exception:
            print(f"shuck: error: {exception}", file=sys.stderr)
            return 2
        return 0

    control = _preflight_control(
        args.control_file,
        allow_standard_placeholders=args.command in {"calibrate", "extract", "combine"},
    )
    if control is None:
        return 2
    if args.command in STAGES:
        try:
            result = run_pipeline(
                control,
                through=args.command,
                reuse_extractions=getattr(args, "reuse_extractions", False),
            )
        except (OSError, ValueError, RuntimeError) as exception:
            print(f"shuck: error: {exception}", file=sys.stderr)
            return 2
        print(f"Wrote pipeline summary {result.summary_file}")
        return 0
    print(f"shuck: error: command {args.command!r} is not implemented yet", file=sys.stderr)
    return 2


def _warn_background_reset(result: SetupResult) -> None:
    """Consult the previous plan only to warn before an implicit reset."""
    if result.background_method_overridden or not result.output_path.is_file():
        return
    try:
        previous = parse_control_file(result.output_path).extraction.background_method
    except (ControlFileError, UnicodeDecodeError):
        return  # An incomplete or unreadable draft cannot establish the previous method.
    method = result.control.extraction.background_method
    if previous in SUPPORTED_BACKGROUND_METHODS and previous != method:
        print(
            f"shuck: warning: replacing {previous} in {result.output_path} with the "
            f'default {method}. To keep {previous}, set background_method = "{previous}" '
            f"under [extraction] in {result.overrides_path} and rerun setup.",
            file=sys.stderr,
        )


def _setup(args: argparse.Namespace) -> None:
    result = build_setup_control(
        args.directory,
        output_path=args.output,
        overrides_path=args.overrides,
    )
    output_path = result.output_path
    reviewed_default_rerun = args.output is None and result.proposed_overrides is None
    if output_path.exists() and not args.overwrite and not reviewed_default_rerun:
        raise ControlFileError(f"output file already exists: {output_path}")
    summary = build_setup_summary(result)
    paths = {key: result.night_directory / name for key, name in summary["files"].items()}
    reports = [paths["markdown"], paths["json"]]
    if args.write_log:
        reports.append(paths["obslog"])
    # Check for collisions before touching an existing plan or observer rules.
    for path in reports:
        if (
            path.is_symlink()
            or (path.exists() and (not path.is_file() or path.stat().st_nlink > 1))
            or path.resolve() in {output_path.resolve(), result.overrides_path.resolve()}
        ):
            raise ControlFileError(f"Unsafe or conflicting setup report path: {path}")
    if args.resolve_standards or args.refresh_standards:
        from shuck.setup_catalog import resolve_standards

        summary["catalog"] = resolve_standards(result, summary, refresh=args.refresh_standards)
    markdown = render_markdown(summary)
    structured = json.dumps(summary, ensure_ascii=False, indent=2, allow_nan=False)
    _warn_background_reset(result)
    write_control_file(
        result.control,
        output_path,
        review_notes=control_notes(summary),
        review_required=bool(summary["counts"]["decisions"]),
    )
    if result.proposed_overrides is not None:
        with result.overrides_path.open("x", encoding="utf-8") as stream:
            stream.write(result.proposed_overrides)
    if args.write_log:
        write_fits_observation_log(
            result.raw_directory, paths["obslog"], annotations=result.log_annotations()
        )
    paths["markdown"].write_text(markdown, encoding="utf-8")
    paths["json"].write_text(structured + "\n", encoding="utf-8")
    print(render_terminal(summary))
    for path in (output_path, *reports):
        print(f"Wrote {path}")
    action = "Wrote override template" if result.proposed_overrides is not None else "Read"
    print(f"{action} {result.overrides_path}")


def shuckit_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="shuckit")
    parser.add_argument("control_file")
    parser.add_argument(
        "--reuse-extractions",
        action="store_true",
        help="Reuse current checksummed extraction products instead of recomputing them.",
    )
    args = parser.parse_args(argv)
    control = _preflight_control(args.control_file)
    if control is None:
        return 2
    try:
        result = run_pipeline(
            control,
            through="merge",
            reuse_extractions=args.reuse_extractions,
        )
    except (OSError, ValueError, RuntimeError) as exception:
        print(f"shuck: error: {exception}", file=sys.stderr)
        return 2
    print(f"Wrote pipeline summary {result.summary_file}")
    return _report(control, new_reduction=True)


def _report(control, *, refresh_plots=False, new_reduction=False):
    try:
        path = generate_report(control, refresh_plots=refresh_plots, new_reduction=new_reduction)
    except Exception as exc:
        print(
            f"shuck: HTML report failed: {exc}. Check the QA directory and retry "
            f'with shuck qa "{control.source_path}".',
            file=sys.stderr,
        )
        return 2
    print(f"Wrote QA report {path}")
    return 0


def _preflight(path: str | Path) -> bool:
    return _preflight_control(path) is not None


def _preflight_control(
    path: str | Path,
    *,
    allow_standard_placeholders: bool = False,
) -> ControlFile | None:
    try:
        control = parse_control_file(path)
    except ControlFileError as exception:
        print(f"shuck: error: {exception}", file=sys.stderr)
        return None
    report = validate_control_file(control)
    blocking = []
    for diagnostic in report.diagnostics:
        deferred_standard_metadata = (
            allow_standard_placeholders
            and diagnostic.code == "placeholder"
            and diagnostic.message.startswith("Standard ")
        )
        severity = "warning" if deferred_standard_metadata else diagnostic.severity.value
        print(
            f"shuck: {severity}: [{diagnostic.code}] {diagnostic.message}",
            file=sys.stderr,
        )
        if diagnostic.severity.value == "error" and not deferred_standard_metadata:
            blocking.append(diagnostic)
    return control if not blocking else None
