#!/usr/bin/env python3
"""Run Combine FitDiagnostics for every datacard in a directory.

Usage from the LLPCombine directory:
    python3 runFitDiagnostics.py datacards_BigGuy_NonCompressed_FullRegions_v54_AllYears
    python3 runFitDiagnostics.py datacards_LittleGuy_Compressed_FullRegions_v54_AllYears

Pass one signal-point directory to run only that card. Results and logs are
written next to each card as fitDiagnostics_yield.root and
fitDiagnostics_yield.log.

Every run verifies both fit_b and fit_s covariances and saved background
errors. --robust-hesse opts into strategy 2, tolerance 0.01 and robust Hesse.
"""

from __future__ import annotations

import argparse
import json
import math
import shlex
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Tuple

from macro.masked_fit_tools import (
    BASE_FIT_OPTIONS, ROBUST_TOLERANCE, covariance_options, inspect_fit_output, sha256, write_json,
)


OUTPUT_STEM = "fitDiagnostics_yield"
COMBINE_OPTIONS = BASE_FIT_OPTIONS


def find_card_directories(input_dir: Path) -> List[Tuple[Path, Path]]:
    """Return (working directory, card file) pairs for a card or card set."""
    if not input_dir.is_dir():
        raise FileNotFoundError(f"Datacard directory does not exist: {input_dir}")

    direct_cards = sorted(input_dir.glob("*.txt"))
    if direct_cards:
        if len(direct_cards) != 1:
            names = ", ".join(card.name for card in direct_cards)
            raise ValueError(
                f"Expected one datacard in {input_dir}, found {len(direct_cards)}: {names}"
            )
        return [(input_dir, direct_cards[0])]

    card_jobs = []
    for point_dir in sorted(path for path in input_dir.iterdir() if path.is_dir()):
        cards = sorted(point_dir.glob("*.txt"))
        if not cards:
            continue
        if len(cards) != 1:
            names = ", ".join(card.name for card in cards)
            raise ValueError(
                f"Expected one datacard in {point_dir}, found {len(cards)}: {names}"
            )
        card_jobs.append((point_dir, cards[0]))

    if not card_jobs:
        raise FileNotFoundError(f"No datacards found directly under {input_dir}")
    return card_jobs


def tail(path: Path, nlines: int = 20) -> str:
    try:
        return "".join(path.read_text(errors="replace").splitlines(keepends=True)[-nlines:])
    except OSError:
        return "(could not read the log)\n"


def card_channels(card: Path) -> List[str]:
    rows = [line.split() for line in card.read_text().splitlines()]
    shapes = {row[2] for row in rows if len(row) >= 4 and row[:2] == ['shapes', '*']
              and row[2] != '*'}
    bins = {name for row in rows if row and row[0] == 'bin' for name in row[1:]}
    channels = sorted(bins or shapes)
    if not channels:
        raise ValueError(f'No channel labels found in {card}')
    return channels


def inspect_diagnostics(output: Path, card: Path, log: Path, robust_hesse: bool) -> dict:
    channels = card_channels(card)
    fits = {}
    for kind in ['fit_b', 'fit_s']:
        try:
            fits[kind] = inspect_fit_output(
                output, channels, log, robust_hesse, fit_kind=kind,
                require_masks=False, allow_zero_errors=True,
            )
        except (OSError, ValueError, RuntimeError, ImportError) as exc:
            fits[kind] = {'quality_ok': False, 'issues': [str(exc)], 'fit_kind': kind}
    return {
        'schema': 'llpcombine-fit-diagnostics-checks-v1',
        'quality_ok': all(item['quality_ok'] for item in fits.values()),
        'fits': fits, 'card_sha256': sha256(card),
        'root_sha256': sha256(output), 'log_sha256': sha256(log),
        'statistical_coverage_validated': False,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Combine FitDiagnostics for every SMS datacard in a directory."
    )
    parser.add_argument(
        "datacard_dir",
        type=Path,
        help="datacard set directory, or one signal-point directory containing a .txt card",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="print the Combine commands without running them"
    )
    parser.add_argument(
        "--force", action="store_true", help="rerun points that already have the output ROOT file"
    )
    parser.add_argument('--robust-hesse', action='store_true',
                        help='opt into strategy 2 and --robustHesse 1')
    parser.add_argument('--minimizer-tolerance', type=float,
                        help=f'override Combine minimizer tolerance (default with --robust-hesse: {ROBUST_TOLERANCE})')
    parser.add_argument('--fallback-minimizer', action='append', default=[], metavar='ALGORITHM',
                        help='Combine --cminFallbackAlgo specification, e.g. Minuit2,Migrad,1:0.001; repeat in order')
    parser.add_argument('--num-toys-for-shapes', type=int,
                        help='covariance resampling count (Combine default: 200)')
    parser.add_argument('--seed', type=int, help='Combine seed (default: 123456)')
    args = parser.parse_args(argv)
    if args.minimizer_tolerance is not None and (
            not math.isfinite(args.minimizer_tolerance) or args.minimizer_tolerance <= 0):
        parser.error('--minimizer-tolerance must be finite and positive')
    if any(not spec.strip() for spec in args.fallback_minimizer):
        parser.error('--fallback-minimizer requires a nonempty algorithm specification')
    if args.num_toys_for_shapes is not None and args.num_toys_for_shapes <= 0:
        parser.error('--num-toys-for-shapes must be positive')
    if args.seed is not None and args.seed <= 0:
        parser.error('--seed must be positive')

    input_dir = args.datacard_dir.expanduser().resolve()
    try:
        jobs = find_card_directories(input_dir)
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    print(f"Found {len(jobs)} datacard(s) under {input_dir}")
    print('Checking both background-only and signal-plus-background fit outputs.')
    if args.robust_hesse:
        tolerance = args.minimizer_tolerance or ROBUST_TOLERANCE
        print(f'Robust Hesse enabled: strategy 2; tolerance {tolerance:g}')
    options = covariance_options(args.robust_hesse, args.num_toys_for_shapes, args.seed,
                                 minimizer_tolerance=args.minimizer_tolerance)
    for spec in args.fallback_minimizer:
        options.extend(['--cminFallbackAlgo', spec])
    completed = 0
    skipped = 0
    failures: List[Tuple[Path, Path, Optional[int], str]] = []

    for card_dir, card in jobs:
        output = card_dir / f"{OUTPUT_STEM}.root"
        log = card_dir / f"{OUTPUT_STEM}.log"
        settings_path = card_dir / f'{OUTPUT_STEM}.settings.json'
        checks_path = card_dir / f'{OUTPUT_STEM}.checks.json'
        settings = {
            'card_sha256': sha256(card), 'robust_hesse': args.robust_hesse,
            'num_toys_for_shapes': args.num_toys_for_shapes or 200,
            'seed': args.seed if args.seed is not None else 123456,
        }
        if args.minimizer_tolerance is not None:
            settings['minimizer_tolerance'] = args.minimizer_tolerance
        if args.fallback_minimizer:
            settings['fallback_minimizers'] = args.fallback_minimizer
        existing = output.exists() and not args.force
        command = ['combine', *COMBINE_OPTIONS, '-d', card.name, '-n', '_yield', *options]
        if args.dry_run:
            if existing:
                print(f'  Would verify existing {output}; use --force to apply new options/rerun')
            else:
                print(f"  (cd {card_dir} && {shlex.join(command)})")
            continue

        inspection = None
        recorded_settings = None
        try:
            if existing:
                print(f'Checking existing FitDiagnostics for {card_dir.name}')
                if settings_path.is_file():
                    record = json.loads(settings_path.read_text())
                    recorded_settings = record.get('settings')
                    if recorded_settings != settings:
                        raise ValueError('existing fit settings/input card differ; use --force to regenerate')
                    if (record.get('root_sha256') != sha256(output)
                            or not log.is_file() or record.get('log_sha256') != sha256(log)):
                        raise ValueError('existing ROOT/log files differ from their settings record; use --force')
                elif options:
                    raise ValueError('existing numerical settings are unrecorded; use --force to apply the requested options')
            else:
                print(f'Running FitDiagnostics for {card_dir.name}')
                with log.open('w') as log_file:
                    result = subprocess.run(command, cwd=card_dir, stdout=log_file,
                                            stderr=subprocess.STDOUT, check=False)
                if result.returncode != 0:
                    raise ValueError(f'Combine exited with code {result.returncode}')
                if not output.is_file():
                    raise ValueError(f'expected {output.name} was not created')
                recorded_settings = settings
                write_json(settings_path, {'settings': settings, 'command': command,
                                          'root_sha256': sha256(output), 'log_sha256': sha256(log)})
            inspection = inspect_diagnostics(output, card, log, args.robust_hesse)
            inspection['recorded_fit_settings'] = recorded_settings
            inspection['requested_settings'] = settings
            write_json(checks_path, inspection)
            if not inspection['quality_ok']:
                reasons = [f"{kind}: {issue}" for kind, item in inspection['fits'].items()
                           for issue in item['issues']]
                raise ValueError('; '.join(reasons))
            if existing:
                skipped += 1
                print(f'  Verified both existing fits; checks: {checks_path}')
            else:
                completed += 1
                print(f'  Wrote and verified {output}')
        except (OSError, ValueError, RuntimeError, ImportError) as exc:
            failures.append((card_dir, log, None, str(exc)))
            if inspection is None:
                try:
                    write_json(checks_path, {
                        'schema': 'llpcombine-fit-diagnostics-checks-v1', 'quality_ok': False,
                        'issues': [str(exc)], 'requested_settings': settings,
                        'recorded_fit_settings': recorded_settings,
                    })
                except OSError:
                    pass  # preserve the original failure if the report cannot be written
            print(f'  FAILED: {exc}; see {log} and {checks_path.name} when available')

    if args.dry_run:
        print(f"Dry run complete: {len(jobs)} datacard(s) inspected; no outputs changed")
        return 0

    print(f"FitDiagnostics complete: {completed} ran, {skipped} existing outputs verified, {len(failures)} failed")
    for card_dir, log, code, reason in failures:
        print(f"\n{card_dir.name}: {reason}" + (f" (exit {code})" if code is not None else ""))
        print(tail(log), end="")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
