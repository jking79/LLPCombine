#!/usr/bin/env python3
"""Run one background-only saturated GoF test for a validation card set.

Run once for BigGuy and once for LittleGuy. The selected card is a carrier for
the shared validation background model; the signal strength is fixed to zero
for both the observed statistic and the frequentist toys.

Examples from LLPCombine inside the CMSSW/Combine environment:
    python3 runValidationGOF.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears \
        --model BigGuy --signal-point gogoGZ_2300_1300_1000_10 --dry-run
    python3 runValidationGOF.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears \
        --model LittleGuy --signal-point gogoGZ_2300_1300_1000_10

The input is the ordinary, unmasked validation datacard set. This test does not
use the all_validation channel mask used by the held-out closure FitDiagnostics.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from runSignificanceAndGOF import make_gof_plot, read_limit_tree


MANIFEST_DEFAULT = Path("config_master/adjamp/closure_masks.json")
BACKGROUND_ONLY_SUFFIX = "ValidationBackgroundOnly"


def card_directories(card_set: Path) -> dict[str, tuple[Path, Path]]:
    """Map point-directory names to (directory, card) for a datacard set."""
    if not card_set.is_dir():
        raise FileNotFoundError(f"Datacard set does not exist: {card_set}")
    found: dict[str, tuple[Path, Path]] = {}
    for point_dir in sorted(path for path in card_set.iterdir() if path.is_dir()):
        cards = sorted(point_dir.glob("*.txt"))
        if not cards:
            continue
        if len(cards) != 1:
            raise ValueError(f"Expected one datacard in {point_dir}, found {len(cards)}")
        found[point_dir.name] = (point_dir, cards[0])
    if not found:
        raise FileNotFoundError(f"No point datacards found under {card_set}")
    return found


def _float_token(token: str, context: str) -> float:
    try:
        value = float(token)
    except ValueError as exc:
        raise ValueError(f"Expected a number in {context}, found {token!r}") from exc
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number in {context}: {token!r}")
    return value


def background_signature(card: Path) -> dict[str, Any]:
    """Summarize observed data and background columns to validate point-card equivalence."""
    lines = card.read_text(errors="replace").splitlines()
    observation_index = next(
        (i for i, line in enumerate(lines) if line.split()[:1] == ["observation"]), None
    )
    if observation_index is None:
        raise ValueError(f"{card}: no observation row")
    observation_fields = lines[observation_index].split()[1:]
    observations = tuple(_float_token(v, f"{card} observation") for v in observation_fields)

    process_rows: list[tuple[int, list[str]]] = []
    for i in range(observation_index + 1, len(lines)):
        fields = lines[i].split()
        if fields[:1] == ["process"]:
            process_rows.append((i, fields[1:]))
        if len(process_rows) == 2:
            break
    if len(process_rows) != 2:
        raise ValueError(f"{card}: expected process-name and process-id rows")

    def integer_row(values: list[str]) -> bool:
        try:
            [int(value) for value in values]
            return True
        except ValueError:
            return False

    names_row = next((row for row in process_rows if not integer_row(row[1])), None)
    ids_row = next((row for row in process_rows if integer_row(row[1])), None)
    if names_row is None or ids_row is None:
        raise ValueError(f"{card}: could not distinguish process names and process ids")
    process_names = names_row[1]
    process_ids = [int(value) for value in ids_row[1]]

    process_bin_row = next(
        ((i, line.split()[1:]) for i, line in enumerate(lines[observation_index + 1:], observation_index + 1)
         if line.split()[:1] == ["bin"]), None
    )
    rate_row = next(
        ((i, line.split()[1:]) for i, line in enumerate(lines) if line.split()[:1] == ["rate"]), None
    )
    if process_bin_row is None or rate_row is None:
        raise ValueError(f"{card}: incomplete process table")
    process_bins = process_bin_row[1]
    rates = [_float_token(v, f"{card} rate") for v in rate_row[1]]
    ncols = len(process_ids)
    if not (len(process_names) == len(process_bins) == len(rates) == ncols):
        raise ValueError(f"{card}: inconsistent process table column counts")
    if len(observations) != len(set(process_bins)):
        raise ValueError(f"{card}: observation and process-bin counts differ")

    background_columns = [i for i, process_id in enumerate(process_ids) if process_id > 0]
    if not background_columns:
        raise ValueError(f"{card}: no background process columns (expected signal id <= 0)")
    if not any(process_id <= 0 for process_id in process_ids):
        raise ValueError(f"{card}: no signal process column found")

    background_rows = tuple(
        (process_bins[i], process_names[i], process_ids[i], rates[i]) for i in background_columns
    )
    background_effects = []
    rate_index = rate_row[0]
    background_processes = {process_names[i] for i in background_columns}
    for line in lines[rate_index + 1:]:
        fields = line.split()
        if len(fields) == ncols + 2:
            background_effects.append((fields[0], fields[1], tuple(fields[i + 2] for i in background_columns)))
        elif len(fields) >= 4 and fields[1] == "rateParam":
            channel, process = fields[2], fields[3]
            if (channel == "*" or channel in set(process_bins)) and (process == "*" or process in background_processes):
                background_effects.append(tuple(fields))

    return {
        "observations": observations,
        "background_columns": background_rows,
        "background_effects": tuple(background_effects),
        "n_channels": len(observations),
    }


def verify_background_equivalence(
    cards: dict[str, tuple[Path, Path]], representative: str
) -> dict[str, Any]:
    """Require data and the background-only card model to match across the signal grid."""
    ref = background_signature(cards[representative][1])
    checked = 0
    mismatch = []
    fields = ("observations", "background_columns", "background_effects", "n_channels")
    for point, (_, card) in cards.items():
        if point == representative:
            checked += 1
            continue
        current = background_signature(card)
        different = [field for field in fields if current[field] != ref[field]]
        if different:
            mismatch.append(f"{point}: {', '.join(different)}")
        checked += 1
    if mismatch:
        sample = "\n  ".join(mismatch[:8])
        suffix = "\n  ..." if len(mismatch) > 8 else ""
        raise ValueError(
            "Validation cards do not share one background-only model; cannot reduce the GoF to one card. "
            f"Differences from {representative}:\n  {sample}{suffix}"
        )
    encoded = json.dumps(ref, sort_keys=True, separators=(",", ":")).encode()
    return {
        "cards_checked": checked,
        "channels": ref["n_channels"],
        "background_signature_sha256": hashlib.sha256(encoded).hexdigest(),
        "matched_fields": list(fields),
    }


def read_manifest_config(path: Path, model: str) -> dict[str, Any]:
    data = json.loads(path.read_text())
    try:
        return dict(data["models"][model])
    except (KeyError, TypeError) as exc:
        raise ValueError(f"No {model} configuration in {path}") from exc


def run_one(command: list[str], card_dir: Path, log_path: Path, output: Path,
            dry_run: bool, force: bool) -> tuple[bool, str]:
    if output.is_file() and not force:
        print(f"  Reusing {output.name} (use --force to rerun)")
        return True, "existing"
    print(f"  (cd {card_dir} && {' '.join(command)})")
    if dry_run:
        return True, "dry-run"
    try:
        with log_path.open("w") as stream:
            result = subprocess.run(command, cwd=card_dir, stdout=stream, stderr=subprocess.STDOUT, check=False)
    except OSError as exc:
        return False, str(exc)
    if result.returncode:
        return False, f"Combine exited with code {result.returncode}; see {log_path}"
    if not output.is_file():
        return False, f"Combine completed but did not create {output.name}; see {log_path}"
    return True, "ran"


def write_outputs(card_set: Path, model: str, card: Path, card_dir: Path, config: dict[str, Any],
                  consistency: dict[str, Any], args: argparse.Namespace) -> int:
    suffix = f"_{model}{BACKGROUND_ONLY_SUFFIX}"
    observed_name = suffix + "_observed"
    toys_name = suffix + "_toys"
    observed_root = card_dir / f"higgsCombine{observed_name}.GoodnessOfFit.mH120.root"
    toys_root = card_dir / f"higgsCombine{toys_name}.GoodnessOfFit.mH120.{args.seed}.root"
    observed_log = card_dir / f"gof_{model}_validation_background_only_observed.log"
    toys_log = card_dir / f"gof_{model}_validation_background_only_toys.log"

    fixed_r = ["--setParameters", "r=0", "--freezeParameters", "r"]
    observed_command = ["combine", "-M", "GoodnessOfFit", "-d", card.name,
                       "--algo=saturated", "-n", observed_name, *fixed_r]
    toys_command = ["combine", "-M", "GoodnessOfFit", "-d", card.name,
                    "--algo=saturated", "-n", toys_name, *fixed_r,
                    "--toysFrequentist", "-t", str(args.n_toys), "-s", str(args.seed)]

    print(f"{model} validation background-only GoF: {card.parent.name}")
    ok_obs, status_obs = run_one(observed_command, card_dir, observed_log, observed_root, args.dry_run, args.force)
    ok_toys, status_toys = run_one(toys_command, card_dir, toys_log, toys_root, args.dry_run, args.force)
    if args.dry_run:
        return 0

    summary_path = card_set / f"validation_gof_{model}_background_only_summary.json"
    csv_path = card_set / f"validation_gof_{model}_background_only_summary.csv"
    plot_path = card_set / f"validation_gof_{model}_background_only.pdf"
    result: dict[str, Any] = {
        "status": "ok" if ok_obs and ok_toys else "failed",
        "observed_statistic": None,
        "p_value": None,
        "tail_toys": None,
        "valid_toys": None,
        "requested_toys": args.n_toys,
        "seed": args.seed,
        "observed_root": str(observed_root),
        "toys_root": str(toys_root),
        "observed_log": str(observed_log),
        "toys_log": str(toys_log),
        "plot": None,
        "errors": [message for ok, message in ((ok_obs, status_obs), (ok_toys, status_toys)) if not ok],
    }
    if ok_obs and ok_toys:
        try:
            observed = read_limit_tree(observed_root)[0]
            toys = [value for value in read_limit_tree(toys_root) if math.isfinite(value)]
            if not toys:
                raise RuntimeError("No finite toy statistics in Combine output")
            tail_count = sum(value >= observed for value in toys)
            p_value = (tail_count + 1) / (len(toys) + 1)
            make_gof_plot(f"{model} validation background-only", observed, toys, p_value, plot_path)
            result.update({
                "observed_statistic": observed,
                "p_value": p_value,
                "tail_toys": tail_count,
                "valid_toys": len(toys),
                "plot": str(plot_path),
            })
        except Exception as exc:
            result["status"] = "failed"
            result["errors"].append(f"GoF readout/plot: {exc}")

    payload = {
        "schema": "llpcombine-validation-background-only-gof",
        "schema_version": 1,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "model": model,
        "selection": "Validation",
        "skim_set": args.skim_set,
        "years": args.years,
        "br": args.br,
        "datacard_set": str(card_set),
        "representative_signal_point": card.parent.name,
        "datacard": str(card),
        "analysis_config": args.analysis_config or config.get("analysis_config"),
        "fit_config": args.fit_config or config.get("fit_config"),
        "fit_mode": "unmasked validation card; no channel mask applied",
        "background_only": True,
        "signal_strength": {"parameter": "r", "value": 0.0, "frozen": True},
        "gof_settings": {
            "method": "GoodnessOfFit",
            "algorithm": "saturated",
            "toy_generation": "frequentist (--toysFrequentist)",
            "requested_toys": args.n_toys,
            "seed": args.seed,
            "tail_rule": "toy statistic >= observed statistic",
            "p_value_estimator": "(tail_toys + 1) / (valid_toys + 1)",
        },
        "background_consistency": consistency,
        "commands": {"observed": observed_command, "toys": toys_command},
        "result": result,
    }
    summary_path.write_text(json.dumps(payload, indent=2) + "\n")
    columns = ["model", "selection", "representative_signal_point", "observed_statistic", "p_value",
               "tail_toys", "valid_toys", "requested_toys", "seed", "status", "datacard", "plot", "errors"]
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerow({
            "model": model, "selection": "Validation", "representative_signal_point": card.parent.name,
            **{key: result.get(key) for key in columns if key in result},
            "status": result["status"], "datacard": str(card), "plot": result.get("plot"),
            "errors": "; ".join(result["errors"]),
        })
    print(f"Wrote model-level GoF summary: {summary_path} and {csv_path}")
    if result["plot"]:
        print(f"Wrote GoF plot: {plot_path}")
    return 0 if result["status"] == "ok" else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("datacard_set", type=Path, help="combined Run 2+Run 3 validation datacard set")
    parser.add_argument("--model", choices=("BigGuy", "LittleGuy"), required=True)
    parser.add_argument("--signal-point", required=True,
                        help="one explicit point directory, e.g. gogoGZ_2300_1300_1000_10")
    parser.add_argument("--manifest", type=Path, default=MANIFEST_DEFAULT,
                        help="model config manifest used to record analysis/fit YAML provenance")
    parser.add_argument("--analysis-config", help="override AnalysisConfig path in the summary")
    parser.add_argument("--fit-config", help="override FitConfig path in the summary")
    parser.add_argument("--skim-set", default="vAdjAmp")
    parser.add_argument("--years", default="AllYears")
    parser.add_argument("--br", default="Z50G50")
    parser.add_argument("--n-toys", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=12456)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-background-check", action="store_true",
                        help="skip the check that all cards have identical observations and background columns")
    args = parser.parse_args()

    if args.n_toys <= 0:
        parser.error("--n-toys must be positive")
    if args.seed < 0:
        parser.error("--seed must be nonnegative")
    try:
        card_set = args.datacard_set.expanduser().resolve()
        cards = card_directories(card_set)
        if args.signal_point not in cards:
            available = ", ".join(sorted(cards)[:8])
            raise ValueError(f"Signal point {args.signal_point!r} not found under {card_set}; examples: {available}")
        config = read_manifest_config(args.manifest.expanduser().resolve(), args.model)
        consistency = ({"cards_checked": 1, "check_skipped": True} if args.skip_background_check
                       else verify_background_equivalence(cards, args.signal_point))
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    card_dir, card = cards[args.signal_point]
    print(f"Found {len(cards)} validation signal-point cards; will run one GoF for {args.model}.")
    print(f"Background-only check: r=0 fixed; {consistency.get('cards_checked', 0)} card(s) checked.")
    if args.dry_run:
        # Write-outs and Combine commands are shown by the run helper, but do not create files.
        suffix = f"_{args.model}{BACKGROUND_ONLY_SUFFIX}"
        fixed_r = ["--setParameters", "r=0", "--freezeParameters", "r"]
        print(f"  (cd {card_dir} && combine -M GoodnessOfFit -d {card.name} --algo=saturated -n {suffix}_observed {' '.join(fixed_r)})")
        print(f"  (cd {card_dir} && combine -M GoodnessOfFit -d {card.name} --algo=saturated -n {suffix}_toys {' '.join(fixed_r)} --toysFrequentist -t {args.n_toys} -s {args.seed})")
        print("Dry run only; no outputs were created.")
        return 0
    return write_outputs(card_set, args.model, card, card_dir, config, consistency, args)


if __name__ == "__main__":
    raise SystemExit(main())
