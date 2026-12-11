#!/usr/bin/env python3
"""Run expected significance and optional saturated goodness-of-fit over a datacard set.

Usage from LLPCombine (inside the CMSSW/Combine environment):
    python3 runSignificanceAndGOF.py datacards_BigGuy_NonCompressed_FullRegions_vAdjAmp_AllYears
    python3 runSignificanceAndGOF.py datacards_LittleGuy_Compressed_FullRegions_vAdjAmp_AllYears --n-toys 1000

Each product is written next to its signal-point datacard with a unique name.
The set-level JSON and CSV summaries are written into the datacard-set directory.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


SIGNIFICANCE_NAME = "_expected"
GOF_OBS_NAME = "_gof_observed"
GOF_TOYS_NAME = "_gof_toys"


def find_card_directories(input_dir: Path) -> list[tuple[Path, Path]]:
    """Return (working directory, card file) pairs for a card or card set."""
    if not input_dir.is_dir():
        raise FileNotFoundError(f"Datacard directory does not exist: {input_dir}")

    direct_cards = sorted(input_dir.glob("*.txt"))
    if direct_cards:
        if len(direct_cards) != 1:
            names = ", ".join(card.name for card in direct_cards)
            raise ValueError(f"Expected one datacard in {input_dir}, found {len(direct_cards)}: {names}")
        return [(input_dir, direct_cards[0])]

    jobs: list[tuple[Path, Path]] = []
    for point_dir in sorted(path for path in input_dir.iterdir() if path.is_dir()):
        cards = sorted(point_dir.glob("*.txt"))
        if not cards:
            continue
        if len(cards) != 1:
            names = ", ".join(card.name for card in cards)
            raise ValueError(f"Expected one datacard in {point_dir}, found {len(cards)}: {names}")
        jobs.append((point_dir, cards[0]))

    if not jobs:
        raise FileNotFoundError(f"No datacards found directly under {input_dir}")
    return jobs


def combine_output(card_dir: Path, name: str, method: str, seed: int | None = None) -> Path:
    suffix = f".{seed}" if seed is not None else ""
    return card_dir / f"higgsCombine{name}.{method}.mH120{suffix}.root"


def run_command(command: list[str], card_dir: Path, log_path: Path, dry_run: bool) -> tuple[bool, str]:
    print(f"  (cd {card_dir} && {' '.join(command)})")
    if dry_run:
        return True, "dry-run"
    try:
        with log_path.open("w") as log_file:
            result = subprocess.run(
                command, cwd=card_dir, stdout=log_file, stderr=subprocess.STDOUT, check=False
            )
    except OSError as exc:
        return False, str(exc)
    if result.returncode:
        return False, f"Combine exited with code {result.returncode}; see {log_path}"
    return True, ""


def read_limit_tree(path: Path) -> list[float]:
    """Read the `limit` branch from a Combine ROOT output with PyROOT."""
    import ROOT  # type: ignore[import-not-found]

    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Could not open ROOT file: {path}")
    try:
        tree = root_file.Get("limit")
        if not tree or not tree.GetBranch("limit"):
            raise RuntimeError(f"No `limit` tree/branch in {path}")
        values = [float(entry.limit) for entry in tree]
    finally:
        root_file.Close()
    if not values:
        raise RuntimeError(f"Empty `limit` tree in {path}")
    return values


def make_gof_plot(signal_name: str, observed: float, toys: list[float], p_value: float, output: Path) -> None:
    """Make a ROOT-based plot, avoiding additional Python plotting dependencies on LPC."""
    import ROOT  # type: ignore[import-not-found]

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    valid_toys = [value for value in toys if math.isfinite(value)]
    if not valid_toys:
        raise RuntimeError("No finite toy statistics available for GOF plot")
    xmin = min(0.0, min(valid_toys), observed)
    xmax = max(valid_toys + [observed])
    if xmax <= xmin:
        xmax = xmin + 1.0
    padding = 0.05 * (xmax - xmin)
    xmin -= padding
    xmax += padding
    nbins = max(20, min(80, int(math.sqrt(len(valid_toys)) * 2)))

    canvas = ROOT.TCanvas("gof_canvas", "Saturated GOF", 900, 700)
    hist = ROOT.TH1D("gof_toys", f"{signal_name} saturated GOF;Test statistic t;Toy experiments", nbins, xmin, xmax)
    hist.SetDirectory(0)
    for value in valid_toys:
        hist.Fill(value)
    hist.SetLineColor(ROOT.kAzure + 2)
    hist.SetLineWidth(2)
    hist.SetFillColorAlpha(ROOT.kAzure - 9, 0.45)
    hist.Draw("HIST")

    ymax = max(hist.GetMaximum() * 1.35, 1.0)
    hist.SetMaximum(ymax)
    line = ROOT.TLine(observed, 0.0, observed, ymax * 0.92)
    line.SetLineColor(ROOT.kRed + 1)
    line.SetLineWidth(3)
    line.Draw("same")
    label = ROOT.TLatex()
    label.SetNDC(True)
    label.SetTextSize(0.035)
    label.DrawLatex(0.15, 0.86, f"Observed t = {observed:.4g}")
    label.DrawLatex(0.15, 0.81, f"Toy p-value = {p_value:.4g}")
    label.DrawLatex(0.15, 0.76, f"Toys = {len(valid_toys)}")
    canvas.SaveAs(str(output))
    canvas.Close()


def run_product(
    command: list[str], output: Path, log: Path, card_dir: Path, dry_run: bool, force: bool
) -> tuple[bool, str]:
    if output.is_file() and not force:
        print(f"  Skipping existing {output.name} (use --force to rerun)")
        return True, "existing"
    ok, error = run_command(command, card_dir, log, dry_run)
    if not ok:
        return False, error
    if dry_run:
        return True, "dry-run"
    if not output.is_file():
        return False, f"Expected output was not created: {output.name}; see {log}"
    return True, "ran"


def process_card(
    card_dir: Path, card: Path, args: argparse.Namespace
) -> dict[str, Any]:
    result: dict[str, Any] = {
        "signal_point": card_dir.name,
        "datacard": str(card),
        "expected_significance": None,
        "gof_observed_statistic": None,
        "gof_p_value": None,
        "gof_tail_toys": None,
        "gof_valid_toys": None,
        "gof_requested_toys": args.n_toys if "gof" in args.products else None,
        "gof_toy_seed": args.seed if "gof" in args.products else None,
        "gof_algorithm": "saturated" if "gof" in args.products else None,
        "gof_toy_generation": "frequentist" if "gof" in args.products else None,
        "gof_p_value_estimator": "(tail_toys + 1) / (valid_toys + 1)" if "gof" in args.products else None,
        "gof_signal_strength": "floating (Combine default)" if "gof" in args.products else None,
        "significance_method": "Asimov expected Significance" if "significance" in args.products else None,
        "significance_expect_signal": 1.0 if "significance" in args.products else None,
        "status": "ok",
        "errors": [],
    }

    if "significance" in args.products:
        sig_file = combine_output(card_dir, SIGNIFICANCE_NAME, "Significance")
        sig_log = card_dir / "significance_expected.log"
        command = [
            "combine", "-M", "Significance", "-d", card.name, "-n", SIGNIFICANCE_NAME,
            "-t", "-1", "--expectSignal=1",
        ]
        ok, why = run_product(command, sig_file, sig_log, card_dir, args.dry_run, args.force)
        if not ok:
            result["errors"].append(f"significance: {why}")
        elif not args.dry_run:
            try:
                result["expected_significance"] = read_limit_tree(sig_file)[0]
                result["significance_root"] = str(sig_file)
            except Exception as exc:
                result["errors"].append(f"significance readout: {exc}")

    if "gof" in args.products:
        obs_file = combine_output(card_dir, GOF_OBS_NAME, "GoodnessOfFit")
        toys_file = combine_output(card_dir, GOF_TOYS_NAME, "GoodnessOfFit", args.seed)
        obs_log = card_dir / "gof_saturated_observed.log"
        toys_log = card_dir / "gof_saturated_toys.log"
        obs_command = [
            "combine", "-M", "GoodnessOfFit", "-d", card.name,
            "--algo=saturated", "-n", GOF_OBS_NAME,
        ]
        toys_command = [
            "combine", "-M", "GoodnessOfFit", "-d", card.name,
            "--algo=saturated", "-n", GOF_TOYS_NAME,
            "--toysFrequentist", "-t", str(args.n_toys), "-s", str(args.seed),
        ]
        ok_obs, why_obs = run_product(obs_command, obs_file, obs_log, card_dir, args.dry_run, args.force)
        ok_toys, why_toys = run_product(toys_command, toys_file, toys_log, card_dir, args.dry_run, args.force)
        if not ok_obs:
            result["errors"].append(f"GOF observed: {why_obs}")
        if not ok_toys:
            result["errors"].append(f"GOF toys: {why_toys}")
        if ok_obs and ok_toys and not args.dry_run:
            try:
                observed = read_limit_tree(obs_file)[0]
                toys = read_limit_tree(toys_file)
                valid_toys = [value for value in toys if math.isfinite(value)]
                tail_count = sum(value >= observed for value in valid_toys)
                # Plus-one estimate avoids reporting an exact zero for finite toy samples.
                p_value = (tail_count + 1) / (len(valid_toys) + 1)
                plot_file = card_dir / "gof_saturated.pdf"
                make_gof_plot(card_dir.name, observed, valid_toys, p_value, plot_file)
                result.update({
                    "gof_observed_statistic": observed,
                    "gof_p_value": p_value,
                    "gof_tail_toys": tail_count,
                    "gof_valid_toys": len(valid_toys),
                    "gof_observed_root": str(obs_file),
                    "gof_toys_root": str(toys_file),
                    "gof_plot": str(plot_file),
                })
            except Exception as exc:
                result["errors"].append(f"GOF readout/plot: {exc}")

    if result["errors"]:
        result["status"] = "failed"
    return result


def write_summaries(output_dir: Path, rows: list[dict[str, Any]], args: argparse.Namespace) -> None:
    json_path = output_dir / "significance_gof_summary.json"
    csv_path = output_dir / "significance_gof_summary.csv"
    summary = {
        "schema": "llpcombine-significance-gof-summary",
        "schema_version": 2,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "datacard_set": str(output_dir),
        "analysis_label": args.analysis_label,
        "analysis_config": args.analysis_config,
        "fit_config": args.fit_config,
        "skim_set": args.skim_set,
        "products": sorted(args.products),
        "gof_settings": ({
            "method": "GoodnessOfFit",
            "algorithm": "saturated",
            "toy_generation": "frequentist (--toysFrequentist)",
            "requested_toys_per_point": args.n_toys,
            "seed": args.seed,
            "signal_strength": "floating (Combine default)",
            "tail_rule": "toy statistic >= observed statistic",
            "p_value_estimator": "(tail_toys + 1) / (valid_toys + 1)",
        } if "gof" in args.products else None),
        "significance_settings": ({
            "method": "Significance",
            "data": "Asimov (-t -1)",
            "expect_signal": 1.0,
        } if "significance" in args.products else None),
        "results": rows,
    }
    json_path.write_text(json.dumps(summary, indent=2) + "\n")
    columns = [
        "signal_point", "expected_significance", "gof_observed_statistic", "gof_p_value",
        "gof_tail_toys", "gof_valid_toys", "gof_requested_toys", "gof_toy_seed",
        "gof_algorithm", "gof_toy_generation", "gof_p_value_estimator", "gof_signal_strength",
        "significance_method", "significance_expect_signal", "status", "errors",
        "datacard", "significance_root", "gof_observed_root", "gof_toys_root", "gof_plot",
    ]
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "errors": "; ".join(row.get("errors", []))})
    print(f"Wrote summaries: {json_path} and {csv_path}")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run expected significance and optional saturated GOF on every datacard in a set."
    )
    parser.add_argument("datacard_dir", type=Path, help="one point directory or a datacard-set directory")
    parser.add_argument(
        "--products", default="significance",
        help="comma-separated products to run: significance,gof (default: significance only)",
    )
    parser.add_argument("--n-toys", type=int, default=1000, help="GOF toys per signal point (default: 1000)")
    parser.add_argument("--seed", type=int, default=12456, help="GOF toy seed (default: 12456)")
    parser.add_argument("--analysis-label", help="optional label such as BigGuy Full AdjAmp AllYears")
    parser.add_argument("--analysis-config", help="analysis YAML used to make the BFI yields")
    parser.add_argument("--fit-config", help="fit YAML used to make the datacards")
    parser.add_argument("--skim-set", help="optional input-skim label, e.g. vAdjAmp")
    parser.add_argument("--dry-run", action="store_true", help="show Combine commands without running")
    parser.add_argument("--force", action="store_true", help="rerun even when the named ROOT output exists")
    args = parser.parse_args()

    try:
        args.products = {name.strip().lower() for name in args.products.split(",") if name.strip()}
        if not args.products or not args.products <= {"significance", "gof"}:
            raise ValueError("--products must contain significance and/or gof")
        if args.n_toys <= 0:
            raise ValueError("--n-toys must be positive")
        if args.seed < 0:
            raise ValueError("--seed must be nonnegative")
        input_dir = args.datacard_dir.expanduser().resolve()
        jobs = find_card_directories(input_dir)
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    print(f"Found {len(jobs)} datacard(s) under {input_dir}")
    print(f"Products: {', '.join(sorted(args.products))}" + (f"; GOF toys: {args.n_toys}" if "gof" in args.products else ""))
    rows = []
    for index, (card_dir, card) in enumerate(jobs, 1):
        print(f"[{index}/{len(jobs)}] {card_dir.name}")
        rows.append(process_card(card_dir, card, args))

    if not args.dry_run:
        write_summaries(input_dir, rows, args)
    failed = [row for row in rows if row["status"] != "ok"]
    if args.dry_run:
        print(f"Dry run complete: {len(jobs)} card(s) planned")
    else:
        print(f"Complete: {len(jobs) - len(failed)} successful, {len(failed)} failed")
        for row in failed:
            print(f"  {row['signal_point']}: {'; '.join(row['errors'])}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
