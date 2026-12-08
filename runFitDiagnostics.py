#!/usr/bin/env python3
"""Run Combine FitDiagnostics for every datacard in a directory.

Usage from the LLPCombine directory:
    python3 runFitDiagnostics.py datacards_BigGuy_NonCompressed_FullRegions_v54_AllYears
    python3 runFitDiagnostics.py datacards_LittleGuy_Compressed_FullRegions_v54_AllYears

Pass one signal-point directory to run only that card. Results and logs are
written next to each card as fitDiagnostics_yield.root and
fitDiagnostics_yield.log.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Tuple


OUTPUT_STEM = "fitDiagnostics_yield"
COMBINE_OPTIONS = (
    "-M", "FitDiagnostics",
    "--saveShapes",
    "--saveWithUncertainties",
    "--saveOverallShapes",
)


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


def main() -> int:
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
    args = parser.parse_args()

    input_dir = args.datacard_dir.expanduser().resolve()
    try:
        jobs = find_card_directories(input_dir)
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    print(f"Found {len(jobs)} datacard(s) under {input_dir}")
    completed = 0
    skipped = 0
    failures: List[Tuple[Path, Path, Optional[int], str]] = []

    for card_dir, card in jobs:
        output = card_dir / f"{OUTPUT_STEM}.root"
        log = card_dir / f"{OUTPUT_STEM}.log"
        if output.exists() and not args.force:
            print(f"Skipping {card_dir.name}: {output.name} already exists (use --force to rerun)")
            skipped += 1
            continue

        command = ["combine", *COMBINE_OPTIONS, "-d", card.name, "-n", "_yield"]
        print(f"Running FitDiagnostics for {card_dir.name}")
        if args.dry_run:
            print(f"  (cd {card_dir} && {' '.join(command)})")
            continue

        try:
            with log.open("w") as log_file:
                result = subprocess.run(
                    command,
                    cwd=card_dir,
                    stdout=log_file,
                    stderr=subprocess.STDOUT,
                    check=False,
                )
            if result.returncode != 0:
                failures.append((card_dir, log, result.returncode, "Combine exited with an error"))
                print(f"  FAILED (exit {result.returncode}); see {log}")
            elif not output.is_file():
                failures.append(
                    (card_dir, log, result.returncode, "expected output ROOT file was not created")
                )
                print(f"  FAILED (no {output.name}); see {log}")
            else:
                completed += 1
                print(f"  Wrote {output}")
        except OSError as exc:
            failures.append((card_dir, log, None, str(exc)))
            print(f"  FAILED to launch Combine: {exc}")

    if args.dry_run:
        print(f"Dry run complete: {len(jobs)} command(s) shown")
        return 0

    print(f"FitDiagnostics complete: {completed} ran, {skipped} skipped, {len(failures)} failed")
    for card_dir, log, code, reason in failures:
        print(f"\n{card_dir.name}: {reason}" + (f" (exit {code})" if code is not None else ""))
        print(tail(log), end="")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
