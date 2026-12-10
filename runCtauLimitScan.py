#!/usr/bin/env python3
"""Prepare, review, and run a c-tau limit scan with the Python BFI/BF tools.

The workflow is deliberately staged:

  prepare: run macro/bfi.py with per-mass-point source selection, measure SR
           efficiencies and effective statistics, and write a reliability file.
  limits:  build cards and run RunAndCollectLimits.py only for entries whose
           reliability_decisions.json ``include`` field is true.

The reliability file is intended to be reviewed and can be edited between the
two stages. ``auto_include`` records the threshold-based decision; ``include``
is the decision consumed by the limits stage.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
DEFAULT_TARGETS = [1, 5, 10, 20, 30, 40, 50, 100, 150, 300]
MODELS = {
    "BigGuy": {
        "signal": "gogoGZ",
        "analysis": ROOT / "config_master/adjamp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml",
        "fit": ROOT / "config_master/adjamp/BigGuy_NonCompressed_FullRegions_FitConfig.yaml",
    },
    "LittleGuy": {
        "signal": "gogoGZ",
        "analysis": ROOT / "config_master/adjamp/LittleGuy_Compressed_FullRegions_AnalysisConfig.yaml",
        "fit": ROOT / "config_master/adjamp/LittleGuy_Compressed_FullRegions_FitConfig.yaml",
    },
}

# Keep the decision policy named and centralized so later policy variants can
# be added without changing how the scan is run or how its manifest is read.
RELIABILITY_PROFILES = {
    "default": {"min_n_eff": 3.0, "min_efficiency": 1e-6},
}


def ctau_tag(value: float) -> str:
    if math.isclose(value, round(value), rel_tol=0, abs_tol=1e-10):
        return str(int(round(value)))
    return ("%g" % value).replace(".", "p")


def parse_targets(text: str) -> list[float]:
    try:
        values = [float(item.strip()) for item in text.split(",") if item.strip()]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("ctau values must be comma-separated numbers") from exc
    if not values or any(not math.isfinite(x) or x <= 0 for x in values):
        raise argparse.ArgumentTypeError("give one or more positive, finite ctau values")
    if len({ctau_tag(x) for x in values}) != len(values):
        raise argparse.ArgumentTypeError("ctau values must be unique")
    return values


def target_key(value: float) -> str:
    return ctau_tag(float(value))


def run_logged(command: list[str], cwd: Path, logfile: Path, dry_run: bool) -> None:
    printable = "(cd %s && %s)" % (shlex.quote(str(cwd)), shlex.join(command))
    print(printable, flush=True)
    if dry_run:
        return
    logfile.parent.mkdir(parents=True, exist_ok=True)
    with logfile.open("w") as out:
        proc = subprocess.Popen(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, bufsize=1)
        assert proc.stdout is not None
        for line in proc.stdout:
            sys.stdout.write(line)
            out.write(line)
        rc = proc.wait()
    if rc:
        raise subprocess.CalledProcessError(rc, command)


def scan_paths(output: Path, model: str) -> dict[str, Path]:
    base = output / model
    return {
        "base": base,
        "bfi": base / "bfi",
        "efficiency": base / "efficiency",
        "logs": base / "logs",
        "cards_root": base,
    }


def output_jsons(bfi_dir: Path, targets: list[float]) -> dict[str, Path]:
    out = {}
    for target in targets:
        tag = target_key(target)
        # bfi.py inserts _ctau<TAG> before its existing BR suffix.
        matches = sorted(p for p in bfi_dir.glob("*.json")
                         if not p.name.endswith(".signorm.json") and f"_ctau{tag}_" in p.name)
        if len(matches) != 1:
            raise FileNotFoundError("expected one BFI JSON for c-tau %s in %s; found %d" %
                                    (tag, bfi_dir, len(matches)))
        sidecar = matches[0].with_name(matches[0].name[:-5] + ".signorm.json")
        if not sidecar.is_file():
            raise FileNotFoundError("missing BFI signal-normalization sidecar: %s" % sidecar)
        out[tag] = matches[0]
    return out


def load_efficiency(eff_dir: Path) -> dict[tuple[str, int, int, int, str], dict[str, Any]]:
    rows: dict[tuple[str, int, int, int, str], dict[str, Any]] = {}
    for path in sorted(eff_dir.glob("*_eff.json")):
        payload = json.loads(path.read_text())
        mode = payload.get("signal")
        masses = payload.get("masses", [])
        if not mode or len(masses) != 3:
            continue
        mass_key = (str(mode), *(int(x) for x in masses))
        for point in payload.get("points", []):
            key = (*mass_key, target_key(float(point["ctau"])))
            rows[key] = point
    return rows


def source_warnings(point: dict[str, Any], target: float, min_n_eff: float) -> list[str]:
    warnings = []
    sources = point.get("source_ctau") or []
    ratios = [target / float(src) for src in sources if src is not None and float(src) > 0]
    max_up = max((ratio for ratio in ratios if ratio > 1), default=1.0)
    if max_up > 1.5:
        warnings.append("source lifetime reweighted up by %.3g; review MC-stat precision" % max_up)
    raw_check = point.get("raw_check")
    if raw_check and not raw_check.get("ok", True):
        warnings.append("generated-point raw-efficiency cross-check failed")
    low_channels = [name for name, channel in (point.get("channels") or {}).items()
                    if channel.get("n_eff") is None or float(channel["n_eff"]) < min_n_eff]
    if low_channels:
        warnings.append("low-stat SR channel(s): " + ", ".join(low_channels))
    return warnings


def make_decision(model: str, mode: str, masses: tuple[int, int, int], tau: float,
                  point: dict[str, Any] | None, profile_name: str) -> dict[str, Any]:
    profile = RELIABILITY_PROFILES[profile_name]
    neff = point.get("n_eff") if point else None
    efficiency = point.get("eff_total") if point else None
    reasons = []
    if neff is None or not math.isfinite(float(neff)):
        reasons.append("aggregate SR N_eff is unavailable")
    elif float(neff) < profile["min_n_eff"]:
        reasons.append("aggregate SR N_eff %.6g is below %.6g" % (float(neff), profile["min_n_eff"]))
    if efficiency is None or not math.isfinite(float(efficiency)):
        reasons.append("aggregate SR efficiency is unavailable")
    elif float(efficiency) < profile["min_efficiency"]:
        reasons.append("aggregate SR efficiency %.6g is below %.6g" %
                        (float(efficiency), profile["min_efficiency"]))
    auto_include = not reasons
    return {
        "model": model,
        "signal": mode,
        "mass": list(masses),
        "ctau_cm": tau,
        "selection": "FullRegions",
        "skim_set": "vAdjAmp",
        "years": "AllYears",
        "br": "Z50G50",
        "bfi_signal": "%s_%d_%d_%d_%s" % (mode, *masses, ctau_tag(tau)),
        "efficiency_file": point.get("file") if point else None,
        "generated_sample": point.get("generated") if point else None,
        "source_ctau_cm": point.get("source_ctau") if point else None,
        "sr_yield": point.get("sr_yield") if point else None,
        "n_eff": neff,
        "efficiency": efficiency,
        "channel_metrics": point.get("channels") if point else None,
        "warnings": source_warnings(point, tau, profile["min_n_eff"]) if point else [],
        "profile": profile_name,
        "thresholds": dict(profile),
        "auto_include": auto_include,
        "include": auto_include,
        "status": "reliable" if auto_include else "review",
        "reasons": reasons,
    }


def write_reliability_files(output: Path, records: list[dict[str, Any]], profile: str,
                            targets: list[float]) -> tuple[Path, Path]:
    payload = {
        "schema": "llpcombine-ctau-reliability-decisions",
        "schema_version": 1,
        "profile": profile,
        "thresholds": dict(RELIABILITY_PROFILES[profile]),
        "scan_label": "FullRegions_vAdjAmp_AllYears_Z50G50_ctauScan",
        "scan_scope": {"selection": "FullRegions", "skim_set": "vAdjAmp", "years": "AllYears", "br": "Z50G50"},
        "target_ctau_cm": targets,
        "instructions": "Review each record and edit include if needed. The limits stage uses include, not auto_include.",
        "records": records,
    }
    json_path = output / "reliability_decisions.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n")
    csv_path = output / "reliability_decisions.csv"
    fields = ["model", "signal", "mass", "ctau_cm", "n_eff", "efficiency", "generated_sample",
              "source_ctau_cm", "auto_include", "include", "status", "reasons", "warnings"]
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in records:
            flat = dict(row)
            for key in ("mass", "source_ctau_cm", "reasons", "warnings"):
                flat[key] = json.dumps(flat.get(key))
            writer.writerow({key: flat.get(key) for key in fields})
    return json_path, csv_path


def prepare(args: argparse.Namespace, output: Path) -> None:
    manifest_path = output / "scan_manifest.json"
    if manifest_path.exists() and not args.force and not args.dry_run:
        raise FileExistsError("%s already exists; use --force to refresh the scan manifest" % manifest_path)
    if not args.dry_run:
        output.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema": "llpcombine-ctau-limit-scan",
        "schema_version": 1,
        "status": "preparing" if not args.dry_run else "dry_run",
        "created_by": Path(__file__).name,
        "python_tools": ["macro/bfi.py", "macro/bf.py"],
        "limit_backend": "Combine via macro/RunAndCollectLimits.py",
        "target_ctau_cm": args.targets,
        "br": "Z50G50",
        "reliability_profile": args.profile,
        "models": {},
        "limits_outputs": [],
    }
    json_paths: dict[str, dict[str, Path]] = {}
    for model, config in MODELS.items():
        paths = scan_paths(output, model)
        if not args.dry_run:
            for key in ("bfi", "efficiency", "logs"):
                paths[key].mkdir(parents=True, exist_ok=True)
        bfi_cmd = [sys.executable, str(ROOT / "macro/bfi.py"), "--sample-tool", "src/SampleTool.cpp",
                   "--auto-source", "--target-ctau", ",".join(ctau_tag(x) for x in args.targets),
                   "--threads", str(args.threads), "--batch", str(args.batch), "--continue",
                   "-o", str(paths["bfi"]), str(config["analysis"])]
        run_logged(bfi_cmd, ROOT, paths["logs"] / "bfi.log", args.dry_run)
        manifest["models"][model] = {
            "analysis_config": str(config["analysis"].relative_to(ROOT)),
            "fit_config": str(config["fit"].relative_to(ROOT)),
            "bfi_directory": str(paths["bfi"].relative_to(output)),
            "efficiency_directory": str(paths["efficiency"].relative_to(output)),
            "target_jsons": {},
        }
        if not args.dry_run:
            json_paths[model] = output_jsons(paths["bfi"], args.targets)
            eff_cmd = [sys.executable, str(ROOT / "macro/LifetimeEff.py"), "--json",
                       *[str(p) for p in json_paths[model].values()], "--outdir", str(paths["efficiency"]),
                       "--signal", config["signal"], "--no-root"]
            run_logged(eff_cmd, ROOT, paths["logs"] / "lifetime_eff.log", False)
            manifest["models"][model]["target_jsons"] = {
                tag: str(path.relative_to(output)) for tag, path in json_paths[model].items()
            }
    if args.dry_run:
        print("Dry run only; no BFI, efficiency, or decision outputs were created.")
        return

    all_records = []
    for model, config in MODELS.items():
        points = load_efficiency(scan_paths(output, model)["efficiency"])
        observed_masses = sorted({(key[1], key[2], key[3]) for key in points if key[0] == config["signal"]})
        expected = {(config["signal"], *mass, target_key(tau)) for mass in observed_masses for tau in args.targets}
        for key in sorted(expected):
            mode, m_parent, m_n2, m_n1, tag = key
            point = points.get(key)
            tau = float(tag.replace("p", "."))
            all_records.append(make_decision(model, mode, (m_parent, m_n2, m_n1), tau, point, args.profile))
    decisions, csv_path = write_reliability_files(output, all_records, args.profile, args.targets)
    manifest["status"] = "prepared"
    manifest["reliability_decisions"] = str(decisions.relative_to(output))
    manifest["reliability_summary"] = {
        "included": sum(bool(row["include"]) for row in all_records),
        "review_or_excluded": sum(not bool(row["include"]) for row in all_records),
        "csv": str(csv_path.relative_to(output)),
    }
    (output / "scan_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("Wrote %s" % decisions)
    print("Initial decisions: %d included, %d excluded/review" %
          (manifest["reliability_summary"]["included"], manifest["reliability_summary"]["review_or_excluded"]))


def limits(args: argparse.Namespace, output: Path) -> None:
    decisions_path = output / "reliability_decisions.json"
    if not decisions_path.is_file():
        raise FileNotFoundError("missing %s; run the prepare stage first" % decisions_path)
    payload = json.loads(decisions_path.read_text())
    if payload.get("schema") != "llpcombine-ctau-reliability-decisions":
        raise ValueError("unsupported reliability decision file schema")
    records = payload.get("records", [])
    manifest_path = output / "scan_manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {"models": {}}
    selected_by_model_tau: dict[tuple[str, str], list[str]] = {}
    for record in records:
        if not record.get("include", False):
            continue
        model = record["model"]
        tag = target_key(float(record["ctau_cm"]))
        selected_by_model_tau.setdefault((model, tag), []).append(record["bfi_signal"])

    for (model, tag), signals in sorted(selected_by_model_tau.items()):
        config = MODELS[model]
        model_paths = scan_paths(output, model)
        candidates = [p for p in model_paths["bfi"].glob("*.json")
                      if not p.name.endswith(".signorm.json") and f"_ctau{tag}_" in p.name]
        if len(candidates) != 1:
            raise FileNotFoundError("expected one BFI JSON for %s c-tau %s; found %d" %
                                    (model, tag, len(candidates)))
        bfi_json = candidates[0]
        selected = set(signals)
        fit = config["fit"]
        extra = "Ctau%s_Z50G50" % tag
        bf_cmd = [sys.executable, str(ROOT / "macro/bf.py"), "--fit", str(fit), "--BFI", str(bfi_json),
                  "--out-dir", str(model_paths["cards_root"]), "--extra", extra]
        for signal in sorted(selected):
            bf_cmd.extend(["--signal", signal])
        run_logged(bf_cmd, ROOT, model_paths["logs"] / ("bf_ctau%s.log" % tag), args.dry_run)
        fitname_match = re.search(r"^\s*fitname\s*:\s*['\"]?([^'\"#\s]+)", fit.read_text(), re.MULTILINE)
        if not fitname_match:
            raise ValueError("could not read fitname from %s" % fit)
        card_root = "datacards_%s_%s" % (fitname_match.group(1), extra)
        card_dir = model_paths["cards_root"] / card_root
        for signal in sorted(selected):
            signal_dir = card_dir / signal
            if not args.dry_run and not (signal_dir / (signal + ".txt")).is_file():
                raise FileNotFoundError("expected datacard was not written: %s" % (signal_dir / (signal + ".txt")))
        rcl_cmd = [sys.executable, str(ROOT / "macro/RunAndCollectLimits.py"),
                   "--directory", card_root + "/", "--signal", config["signal"], "--ctau", tag]
        # RunAndCollectLimits.py requires Combine/ROOT; its cwd keeps its JSON and ROOT outputs in this scan.
        run_logged(rcl_cmd, model_paths["base"], model_paths["logs"] /
                   ("limits_ctau%s.log" % tag), args.dry_run)
        limit_name = "%s_%s_limits_ctau-%s.json" % (card_root[len("datacards_"):], config["signal"], tag)
        manifest.setdefault("limits_outputs", []).append(str((model_paths["base"] / "limits" / limit_name)
                                                              .relative_to(output)))
    if args.dry_run:
        print("Dry run only; no datacards or limits were created.")
        return
    manifest["status"] = "limits_run"
    manifest["limits_source_decisions"] = str(decisions_path.relative_to(output))
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=["prepare", "limits"], help="prepare inputs/QC or run approved limits")
    parser.add_argument("--output-dir", default="ctau_scan_vAdjAmp_AllYears_Z50G50",
                        help="dedicated scan directory (default: %(default)s)")
    parser.add_argument("--targets", type=parse_targets, default=DEFAULT_TARGETS,
                        metavar="CTAU,...", help="target proper decay lengths in cm")
    parser.add_argument("--profile", choices=sorted(RELIABILITY_PROFILES), default="default",
                        help="reliability threshold profile (default: %(default)s)")
    parser.add_argument("--threads", type=int, default=8, help="ROOT threads for bfi.py")
    parser.add_argument("--batch", type=int, default=8, help="input batch size for bfi.py")
    parser.add_argument("--dry-run", action="store_true", help="print commands without running tools")
    parser.add_argument("--force", action="store_true", help="allow prepare to refresh an existing manifest")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    output = Path(args.output_dir).expanduser().resolve()
    try:
        if args.stage == "prepare":
            prepare(args, output)
        else:
            limits(args, output)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print("ERROR: %s" % exc, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
