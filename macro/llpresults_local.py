#!/usr/bin/env python3
"""Collect this checkout's limit, significance, GOF, and sparse-bin products.

This is intentionally separate from the imported macro/llpresults.py. It reads
the limits JSON written by RunAndCollectLimits.py, point-level products from
runSignificanceAndGOF.py, and optional model-level validation GoF summaries
from runValidationGOF.py, using a YAML manifest to associate files and record
analysis provenance.

    python3 macro/llpresults_local.py list config/llpresults_local.yaml
    python3 macro/llpresults_local.py table config/llpresults_local.yaml --csv results.csv
    python3 macro/llpresults_local.py export config/llpresults_local.yaml -o results.json
    python3 macro/llpresults_local.py audit config/llpresults_local.yaml --output-dir audit

Audit inputs are optional per set: datacards, BFI JSON, AnalysisConfig, and
FitConfig.  The audit reports raw support and card rates; it never removes bins.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import yaml


POINT_RE = re.compile(r"^(\d+(?:\.\d+|p\d+)?)_(\d+(?:\.\d+|p\d+)?)_(\d+(?:\.\d+|p\d+)?)_([\d.p]+)$")
LIMIT_KEYS = ("exp-2", "exp-1", "exp0", "exp+1", "exp+2", "obs")
SUMMARY_SCHEMA = "llpcombine-analysis-results"


def number_token(token: str) -> int | float:
    value = float(token.replace("p", "."))
    return int(value) if value.is_integer() else value


def parse_point(token: str) -> tuple[tuple[int | float, ...], int | float] | None:
    match = POINT_RE.fullmatch(token)
    if not match:
        return None
    return (tuple(number_token(x) for x in match.groups()[:3]), number_token(match.group(4)))


def resolve_path(base: Path, value: Any, required: bool = False) -> Path | None:
    if value in (None, ""):
        if required:
            raise ValueError("manifest is missing a required file path")
        return None
    path = Path(str(value)).expanduser()
    return (base / path).resolve() if not path.is_absolute() else path.resolve()


def read_manifest(path: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Manifest not found: {path}")
    data = yaml.safe_load(path.read_text()) or {}
    runs = data.get("runs")
    if not isinstance(runs, list) or not runs:
        raise ValueError("Manifest must contain a non-empty 'runs' list")
    base = path.parent.resolve()
    loaded = []
    labels = set()
    for raw in runs:
        if not isinstance(raw, dict) or not raw.get("label"):
            raise ValueError("Each manifest run needs a label")
        entry = dict(raw)
        label = str(entry["label"])
        if label in labels:
            raise ValueError(f"Duplicate run label in manifest: {label}")
        labels.add(label)
        for key in ("limits", "gof", "validation_gof", "datacards", "bfi_json", "analysis_config", "fit_config", "fit_diagnostics"):
            resolved = resolve_path(base, entry.get(key))
            if resolved is not None:
                if key in ("limits", "gof", "validation_gof", "bfi_json", "analysis_config", "fit_config", "fit_diagnostics") and not resolved.is_file():
                    raise FileNotFoundError(f"{label}: {key} file not found: {resolved}")
                if key == "datacards" and not resolved.is_dir():
                    raise FileNotFoundError(f"{label}: datacard directory not found: {resolved}")
                entry[key] = resolved
        loaded.append(entry)
    return data, loaded


def normalize_run(entry: dict[str, Any]) -> dict[str, Any]:
    records: dict[tuple[str, str], dict[str, Any]] = {}
    validation_gof: dict[str, Any] | None = None
    if entry.get("limits"):
        limits_path: Path = entry["limits"]
        limit_data = json.loads(limits_path.read_text())
        if not isinstance(limit_data, dict):
            raise ValueError(f"Limits JSON must be an object: {limits_path}")
        for key, values in limit_data.items():
            parsed = parse_point(str(key))
            if parsed is None or not isinstance(values, dict):
                continue
            mass, ctau = parsed
            signal = str(entry.get("signal") or "unknown")
            point_name = f"{signal}_{key}" if signal != "unknown" else str(key)
            row = base_record(entry, point_name, mass, ctau)
            row["limits"] = {field: safe_float(values.get(field)) for field in LIMIT_KEYS if field in values}
            records[(point_name, row["signal"])] = row

    summary_meta: dict[str, Any] = {}
    if entry.get("gof"):
        gof_path: Path = entry["gof"]
        summary = json.loads(gof_path.read_text())
        if isinstance(summary, list):  # summaries written before schema v2
            gof_rows = summary
        elif isinstance(summary, dict):
            summary_meta = summary
            gof_rows = summary.get("results", [])
        else:
            raise ValueError(f"Unrecognized GOF summary format: {gof_path}")
        if not isinstance(gof_rows, list):
            raise ValueError(f"GOF summary 'results' must be a list: {gof_path}")
        for raw in gof_rows:
            point = str(raw.get("signal_point", ""))
            parsed = parse_point(point.removeprefix(str(raw.get("signal", "")) + "_"))
            # Current runner stores the standard signal point token (e.g. gogoGZ_2300_...).
            if parsed is None:
                parsed = parse_signal_point(point)
            if parsed is None:
                continue
            mass, ctau = parsed
            signal = str(raw.get("signal") or signal_from_point(point) or entry.get("signal", "gogoGZ"))
            key = (point, signal)
            row = records.get(key)
            if row is None:
                same_point = [candidate for (candidate_point, _), candidate in records.items() if candidate_point == point]
                if len(same_point) == 1:
                    row = same_point[0]
            if row is None:
                row = base_record(entry, point, mass, ctau)
                row["signal"] = signal
                records[key] = row
            for name in (
                "expected_significance", "gof_observed_statistic", "gof_p_value", "gof_tail_toys",
                "gof_valid_toys", "gof_requested_toys", "gof_toy_seed", "gof_algorithm",
                "gof_toy_generation", "gof_p_value_estimator", "gof_signal_strength", "status", "errors",
            ):
                if name in raw:
                    row[name] = raw[name]
            row["gof_summary"] = str(gof_path)

    if entry.get("validation_gof"):
        validation_gof_path: Path = entry["validation_gof"]
        validation_summary = json.loads(validation_gof_path.read_text())
        if (not isinstance(validation_summary, dict)
                or validation_summary.get("schema") != "llpcombine-validation-background-only-gof"
                or validation_summary.get("schema_version") != 1):
            raise ValueError(f"Unsupported validation GoF summary schema: {validation_gof_path}")
        if entry.get("model") and validation_summary.get("model") != entry["model"]:
            raise ValueError(
                f"{validation_gof_path}: model {validation_summary.get('model')!r} does not match "
                f"manifest model {entry['model']!r}"
            )
        result = validation_summary.get("result") or {}
        validation_gof = {
            "model": validation_summary.get("model"),
            "selection": validation_summary.get("selection"),
            "status": result.get("status"),
            "background_only": validation_summary.get("background_only"),
            "signal_strength": validation_summary.get("signal_strength"),
            "representative_signal_point": validation_summary.get("representative_signal_point"),
            "observed_statistic": result.get("observed_statistic"),
            "p_value": result.get("p_value"),
            "tail_toys": result.get("tail_toys"),
            "valid_toys": result.get("valid_toys"),
            "requested_toys": result.get("requested_toys"),
            "seed": result.get("seed"),
            "plot": result.get("plot"),
            "errors": result.get("errors", []),
            "summary": str(validation_gof_path),
            "settings": validation_summary.get("gof_settings"),
            "background_consistency": validation_summary.get("background_consistency"),
        }

    rows = sorted(records.values(), key=lambda r: (r["signal"], r["br"], r["mass"], r["ctau_cm"]))
    return {
        "label": str(entry["label"]),
        "metadata": {key: entry.get(key) for key in (
            "model", "selection", "skim_set", "years", "br", "signal", "lumi_fb",
            "analysis_config", "fit_config", "datacards", "fit_diagnostics", "limits", "gof",
            "validation_gof", "bfi_json",
        )},
        "gof_settings": summary_meta.get("gof_settings") if summary_meta else None,
        "significance_settings": summary_meta.get("significance_settings") if summary_meta else None,
        "validation_gof": validation_gof,
        "records": rows,
    }


def safe_float(value: Any) -> float | None:
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if math.isfinite(out) else None


def effective_events(weighted_yield: float, stat_error: float, epsilon: float) -> float:
    if stat_error > epsilon:
        return (weighted_yield / stat_error) ** 2
    return math.inf if abs(weighted_yield) > epsilon else 0.0


def parse_signal_point(point: str) -> tuple[tuple[int | float, ...], int | float] | None:
    match = re.fullmatch(r".+?_(\d+(?:\.\d+|p\d+)?)_(\d+(?:\.\d+|p\d+)?)_(\d+(?:\.\d+|p\d+)?)_([\d.p]+)", point)
    if not match:
        return None
    return (tuple(number_token(x) for x in match.groups()[:3]), number_token(match.group(4)))


def signal_from_point(point: str) -> str | None:
    match = re.match(r"^(.+?)_\d+(?:\.\d+|p\d+)_\d+(?:\.\d+|p\d+)_\d+(?:\.\d+|p\d+)_", point)
    return match.group(1) if match else None


def base_record(entry: dict[str, Any], token: str, mass: tuple[Any, ...], ctau: Any) -> dict[str, Any]:
    return {
        "run": str(entry["label"]),
        "model": entry.get("model", "unknown"),
        "selection": entry.get("selection", "unknown"),
        "skim_set": entry.get("skim_set", "unknown"),
        "years": entry.get("years", "unknown"),
        "br": entry.get("br", "unknown"),
        "signal": entry.get("signal") or signal_from_point(token) or "unknown",
        "signal_point": token,
        "mass": list(mass),
        "m_parent": mass[0],
        "m_n2": mass[1],
        "m_n1": mass[2],
        "ctau_cm": ctau,
        **{k: entry[k] for k in ("late_time_cut", "timing_tag", "source_method") if k in entry},
        "lumi_fb": entry.get("lumi_fb"),
        "limits": {},
    }


def load_all(manifest_path: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    manifest, entries = read_manifest(manifest_path)
    runs = [normalize_run(entry) for entry in entries]
    return manifest, runs


def list_runs(runs: list[dict[str, Any]]) -> int:
    for run in runs:
        rows = run["records"]
        limit_rows = sum(bool(row.get("limits")) for row in rows)
        gof_rows = sum(row.get("gof_p_value") is not None for row in rows)
        print(f"{run['label']}")
        print(f"  model/selection/skim: {run['metadata'].get('model') or '?'} / "
              f"{run['metadata'].get('selection') or '?'} / {run['metadata'].get('skim_set') or '?'}")
        print(f"  points: {len(rows)}; limits: {limit_rows}; GOF p-values: {gof_rows}")
        if rows:
            signals = sorted({str(row['signal']) for row in rows})
            ctaus = sorted({float(row['ctau_cm']) for row in rows})
            print(f"  signal(s): {', '.join(signals)}; cτ [cm]: {', '.join(map(str, ctaus))}")
        settings = run.get("gof_settings")
        if settings:
            print(f"  GOF: {settings.get('algorithm')}; {settings.get('requested_toys_per_point')} frequentist toys; "
                  f"seed {settings.get('seed')}")
        model_gof = run.get("validation_gof")
        if model_gof:
            print(f"  Validation background-only GoF: p={model_gof.get('p_value')}; "
                  f"t={model_gof.get('observed_statistic')}; "
                  f"toys={model_gof.get('valid_toys')}/{model_gof.get('requested_toys')}; "
                  f"r={((model_gof.get('signal_strength') or {}).get('value'))} frozen; "
                  f"card={model_gof.get('representative_signal_point')}")
    return 0


TABLE_FIELDS = (
    "run", "model", "selection", "skim_set", "years", "br", "signal", "m_parent", "m_n2", "m_n1",
    "ctau_cm", "lumi_fb", "exp-2", "exp-1", "exp0", "exp+1", "exp+2", "obs", "expected_significance",
    "gof_observed_statistic", "gof_p_value", "gof_tail_toys", "gof_valid_toys", "gof_requested_toys",
    "gof_toy_seed", "gof_algorithm", "gof_toy_generation", "gof_p_value_estimator",
    "gof_signal_strength", "status",
)


def result_rows(runs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for run in runs:
        for record in run["records"]:
            row = {field: record.get(field) for field in TABLE_FIELDS}
            for key in LIMIT_KEYS:
                row[key] = record.get("limits", {}).get(key)
            rows.append(row)
    return rows


def write_table(runs: list[dict[str, Any]], output: Path | None) -> int:
    rows = result_rows(runs)
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=TABLE_FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote {len(rows)} row(s): {output}")
    else:
        writer = csv.DictWriter(sys.stdout, fieldnames=TABLE_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return 0


def write_export(manifest: dict[str, Any], runs: list[dict[str, Any]], output: Path) -> int:
    payload = {
        "schema": SUMMARY_SCHEMA,
        "schema_version": 1,
        "manifest": manifest,
        "runs": runs,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    print(f"Wrote normalized results: {output}")
    return 0


# ---------------------------------------------------------------------------
# Sparse-statistics audit
# ---------------------------------------------------------------------------

def fit_bin_mapping(fit_config: Path) -> dict[str, list[str]]:
    config = yaml.safe_load(fit_config.read_text()) or {}
    mapping: dict[str, list[str]] = defaultdict(list)
    for section_name in ("shape_transfer_fit", "ABCD_fit"):
        section = config.get(section_name, {}) or {}
        associations = section.get("bin_association", {}) or {}
        for fit_channel, raw_bins in associations.items():
            if isinstance(raw_bins, dict):
                raw_bins = [item for value in raw_bins.values() for item in (value if isinstance(value, list) else [value])]
            if isinstance(raw_bins, list):
                mapping[str(fit_channel)].extend(str(item) for item in raw_bins)
            elif raw_bins is not None:
                mapping[str(fit_channel)].append(str(raw_bins))
    return {key: sorted(set(values)) for key, values in mapping.items()}


def card_observations_and_rates(card: Path) -> tuple[list[dict[str, Any]], set[str]]:
    lines = [line.split() for line in card.read_text(errors="replace").splitlines()]
    obs_bins: list[str] = []
    observations: dict[str, float] = {}
    channel_names: set[str] = set()
    for i, tokens in enumerate(lines):
        if tokens and tokens[0] == "observation" and i > 0:
            previous = lines[i - 1]
            if previous and previous[0] == "bin":
                obs_bins = previous[1:]
                observations = {name: safe_float(value) or 0.0 for name, value in zip(obs_bins, tokens[1:])}
                channel_names.update(obs_bins)
                break

    process_table = None
    for i, tokens in enumerate(lines):
        if not tokens or tokens[0] != "process" or i < 1:
            continue
        process_ids = lines[i + 1] if i + 1 < len(lines) else []
        if not process_ids or process_ids[0] != "process":
            continue
        try:
            ids = [int(x) for x in process_ids[1:]]
        except ValueError:
            continue
        previous = lines[i - 1]
        rates = next((row[1:] for row in lines[i + 2:] if row and row[0] == "rate"), None)
        if previous and previous[0] == "bin" and rates is not None:
            process_table = (previous[1:], tokens[1:], ids, rates)
            break

    channel_names.update(row[2] for row in lines if row and row[0] == "shapes" and len(row) > 2 and row[2] != "*")
    card_rows: list[dict[str, Any]] = []
    if process_table:
        bins, processes, ids, rates = process_table
        if len({len(bins), len(processes), len(ids), len(rates)}) != 1:
            raise ValueError(f"Mismatched process table column counts in {card}")
        by_channel: dict[str, dict[str, Any]] = {}
        for channel, process, process_id, raw_rate in zip(bins, processes, ids, rates):
            entry = by_channel.setdefault(channel, {
                "channel": channel,
                "observed": observations.get(channel),
                "background_rate": 0.0,
                "background_processes": [],
                "zero_or_negative_processes": [],
                "flags": [],
            })
            rate = safe_float(raw_rate)
            if rate is None:
                entry["zero_or_negative_processes"].append({"process": process, "rate": raw_rate, "reason": "invalid"})
                continue
            # Combine convention: signal process IDs are <= 0; backgrounds are > 0.
            if process_id > 0:
                entry["background_rate"] += rate
                entry["background_processes"].append({"process": process, "rate": rate})
                if rate <= 0:
                    entry["zero_or_negative_processes"].append({"process": process, "rate": rate})
        for entry in by_channel.values():
            if entry["background_rate"] <= 0:
                entry["flags"].append("zero_or_negative_total_background_rate")
            if entry["observed"] == 0:
                entry["flags"].append("zero_observation_informational")
        card_rows = sorted(by_channel.values(), key=lambda x: x["channel"])
    return card_rows, channel_names


def audit_bfi(
    bfi_path: Path,
    analysis_config: Path | None,
    fit_config: Path | None,
    min_neff: float,
    epsilon: float,
    min_control_events: float,
) -> tuple[list[dict[str, Any]], list[str]]:
    raw = json.loads(bfi_path.read_text())
    if not isinstance(raw, dict):
        raise ValueError(f"Expected BFI JSON object: {bfi_path}")
    sample_cfg = yaml.safe_load(analysis_config.read_text()) if analysis_config else {}
    sample_cfg = (sample_cfg or {}).get("samples", {}) or {}
    signal_keys = set(str(x) for x in (sample_cfg.get("signals") or []))
    data_keys = set(str(x) for x in (sample_cfg.get("data") or [])) | {"data"}
    mapping = fit_bin_mapping(fit_config) if fit_config else {}
    fitted_to_raw = {raw_bin: fit_channel for fit_channel, bins in mapping.items() for raw_bin in bins}
    expected_bins = set(fitted_to_raw) if fitted_to_raw else set(raw)
    report: list[dict[str, Any]] = []
    problems: list[str] = []
    if mapping:
        missing = sorted(expected_bins - set(raw))
        if missing:
            problems.append(f"{len(missing)} FitConfig analysis bin(s) are absent from BFI JSON: {', '.join(missing[:8])}")
    for bin_name in sorted(expected_bins & set(raw)):
        processes = raw.get(bin_name, {})
        if not isinstance(processes, dict):
            continue
        fit_channel = fitted_to_raw.get(bin_name)
        data_values = processes.get("data")
        if isinstance(data_values, (list, tuple)) and len(data_values) >= 3:
            data_count = safe_float(data_values[0])
            # Normalization anchors are CR bins inside a shape-transfer SR group.
            is_control = bool(fit_channel and "CR" in bin_name and "SR" not in bin_name)
            data_flags = []
            if is_control and data_count is not None:
                if data_count <= 0:
                    data_flags.append("zero_data_events_in_control_bin")
                elif data_count < min_control_events:
                    data_flags.append("sparse_data_control_bin")
            if data_flags:
                report.append({
                    "kind": "bfi_data_control_support",
                    "analysis_bin": bin_name,
                    "fit_channel": fit_channel,
                    "observed_events": data_count,
                    "flags": data_flags,
                })
        mc = []
        for process, values in processes.items():
            is_signal = process in signal_keys or any(str(process).startswith(signal + "_") for signal in signal_keys)
            if process in data_keys or is_signal or not isinstance(values, (list, tuple)) or len(values) < 3:
                continue
            try:
                raw_count, weighted_yield, stat_error = map(float, values[:3])
            except (TypeError, ValueError):
                continue
            if not all(math.isfinite(x) for x in (raw_count, weighted_yield, stat_error)):
                continue
            neff = effective_events(weighted_yield, stat_error, epsilon)
            if raw_count <= 0 or abs(weighted_yield) <= epsilon or neff < min_neff:
                flags = []
                if raw_count <= 0:
                    flags.append("zero_selected_events")
                if abs(weighted_yield) <= epsilon:
                    flags.append("near_zero_weighted_yield")
                if neff < min_neff:
                    flags.append("low_effective_events")
                mc.append({
                    "process": str(process),
                    "selected_events": raw_count,
                    "weighted_yield": weighted_yield,
                    "stat_error": stat_error,
                    "effective_events": None if not math.isfinite(neff) else neff,
                    "flags": flags,
                })
        # Aggregate selected background-MC support across year-specific samples.
        all_mc = []
        for process, values in processes.items():
            is_signal = process in signal_keys or any(str(process).startswith(signal + "_") for signal in signal_keys)
            if process in data_keys or is_signal or not isinstance(values, (list, tuple)) or len(values) < 3:
                continue
            try:
                triple = tuple(float(x) for x in values[:3])
            except (TypeError, ValueError):
                continue
            if all(math.isfinite(x) for x in triple):
                all_mc.append(triple)
        n_raw = sum(x[0] for x in all_mc)
        total_yield = sum(x[1] for x in all_mc)
        total_error = math.sqrt(sum(x[2] ** 2 for x in all_mc))
        neff_parts = [effective_events(x[1], x[2], epsilon) for x in all_mc]
        total_neff = math.inf if any(math.isinf(x) for x in neff_parts) else sum(neff_parts)
        if all_mc and (n_raw <= 0 or abs(total_yield) <= epsilon or total_neff < min_neff):
            report.append({
                "kind": "bfi_background_support",
                "analysis_bin": bin_name,
                "fit_channel": fit_channel,
                "selected_events": n_raw,
                "weighted_yield": total_yield,
                "stat_error": total_error,
                "effective_events": None if not math.isfinite(total_neff) else total_neff,
                "flags": [flag for flag, yes in (
                    ("zero_selected_events", n_raw <= 0),
                    ("near_zero_weighted_yield", abs(total_yield) <= epsilon),
                    ("low_effective_events", total_neff < min_neff),
                ) if yes],
            })
        if all_mc:
            for row in mc:
                row.update({"kind": "bfi_process_support", "analysis_bin": bin_name,
                            "fit_channel": fit_channel})
                report.append(row)
    if analysis_config and (not sample_cfg.get("signals") or not sample_cfg.get("data")):
        problems.append("AnalysisConfig did not identify signal/data sample keys; BFI process classification is incomplete")
    elif not any(
        isinstance(processes, dict) and any(
            name not in data_keys
            and name not in signal_keys
            and not any(str(name).startswith(signal + "_") for signal in signal_keys)
            and isinstance(values, (list, tuple)) and len(values) >= 3
            for name, values in processes.items()
        )
        for bin_name, processes in raw.items() if bin_name in expected_bins
    ):
        problems.append("No background-MC process keys were found in this BFI JSON; MC effective-count checks are not applicable")
    return report, problems


def audit_fitdiagnostics(path: Path, channels: set[str], epsilon: float) -> tuple[list[dict[str, Any]], list[str]]:
    try:
        import ROOT  # type: ignore[import-not-found]
    except ImportError as exc:
        return [], [f"PyROOT is required to inspect {path}: {exc}"]
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        return [], [f"Could not open FitDiagnostics ROOT file: {path}"]
    rows = []
    notes = []
    try:
        fit_tree = root_file.Get("tree_fit_s")
        fit_status = None
        if fit_tree and fit_tree.GetEntries() and fit_tree.GetBranch("fit_status"):
            fit_tree.GetEntry(0)
            fit_status = int(fit_tree.fit_status)
            if fit_status != 0:
                notes.append(f"FitDiagnostics reports fit_status={fit_status} in {path.name}")
        for shape_set in ("shapes_prefit", "shapes_fit_s"):
            shape_dir = root_file.GetDirectory(shape_set)
            for channel in sorted(channels):
                channel_dir = shape_dir.GetDirectory(channel) if shape_dir else None
                hist = channel_dir.Get("total_background") if channel_dir else None
                if not hist:
                    rows.append({"kind": "fitdiagnostics_prediction", "shape_set": shape_set,
                                 "channel": channel, "prediction": None,
                                 "flags": ["missing_total_background_shape"]})
                    continue
                prediction = float(hist.Integral())
                errors = [float(hist.GetBinError(i)) for i in range(1, hist.GetNbinsX() + 1)]
                uncertainty = math.sqrt(sum(error * error for error in errors))
                flags = ["zero_or_negative_background_prediction"] if prediction <= epsilon else []
                rows.append({"kind": "fitdiagnostics_prediction", "shape_set": shape_set,
                             "channel": channel, "prediction": prediction,
                             "prediction_uncertainty": uncertainty, "fit_status": fit_status,
                             "flags": flags})
    finally:
        root_file.Close()
    return rows, notes


def audit_run(entry: dict[str, Any], args: argparse.Namespace) -> dict[str, Any]:
    min_neff = args.min_effective_events
    epsilon = args.zero_epsilon
    report: dict[str, Any] = {
        "label": entry["label"], "card_bins": [], "fitdiagnostics_bins": [],
        "bfi_sparse_bins": [], "problems": [],
    }
    card_channels: set[str] = set()
    if entry.get("datacards"):
        card_files = sorted(entry["datacards"].glob("*/*.txt"))
        if not card_files:
            report["problems"].append(f"No signal-point datacards under {entry['datacards']}")
        else:
            card, = [card_files[0]]
            card_rows, card_channels = card_observations_and_rates(card)
            report["representative_card"] = str(card)
            report["card_bins"] = card_rows
            if entry.get("fit_config"):
                fit_bins = {raw_bin for bins in fit_bin_mapping(entry["fit_config"]).values() for raw_bin in bins}
                absent = sorted(fit_bins - card_channels)
                if absent:
                    report["problems"].append(
                        f"FitConfig maps {len(absent)} analysis bin(s) absent from the representative card: {', '.join(absent[:8])}"
                    )
    if entry.get("bfi_json"):
        rows, problems = audit_bfi(
            entry["bfi_json"], entry.get("analysis_config"), entry.get("fit_config"),
            min_neff, epsilon, args.min_control_events,
        )
        report["bfi_sparse_bins"] = rows
        report["problems"].extend(problems)
    if entry.get("fit_diagnostics"):
        rows, notes = audit_fitdiagnostics(entry["fit_diagnostics"], card_channels, epsilon)
        report["fitdiagnostics_bins"] = rows
        report["problems"].extend(notes)
    if not entry.get("datacards") and not entry.get("bfi_json"):
        report["problems"].append("No datacards or BFI JSON configured for audit")
    return report


def run_audit(entries: list[dict[str, Any]], args: argparse.Namespace) -> int:
    reports = [audit_run(entry, args) for entry in entries]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "sparse_bin_audit.json"
    csv_path = args.output_dir / "sparse_bin_audit.csv"
    payload = {
        "schema": "llpcombine-sparse-bin-audit",
        "schema_version": 1,
        "thresholds": {"minimum_effective_events": args.min_effective_events,
                       "minimum_control_events": args.min_control_events,
                       "zero_epsilon": args.zero_epsilon},
        "runs": reports,
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n")
    rows = []
    for run in reports:
        for kind, key in (("card_prediction", "card_bins"), ("fitdiagnostics_prediction", "fitdiagnostics_bins"),
                          ("bfi_support", "bfi_sparse_bins")):
            for item in run[key]:
                rows.append({"run": run["label"], "kind": kind, **item})
    csv_columns = sorted({key for row in rows for key in row})
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=csv_columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(value) if isinstance(value, (list, dict)) else value for key, value in row.items()})
    for run in reports:
        flagged = sum(bool(row.get("flags") or row.get("zero_or_negative_processes"))
                      for key in ("card_bins", "fitdiagnostics_bins", "bfi_sparse_bins") for row in run[key])
        print(f"{run['label']}: {flagged} flagged record(s), {len(run['problems'])} audit note(s)")
        for problem in run["problems"]:
            print(f"  NOTE: {problem}")
    print(f"Wrote {json_path} and {csv_path}")
    # Audit findings are report data, not a request to change/remove bins or a failed fit.
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    subs = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (
        ("list", "summarize what each configured run contains"),
        ("table", "write one row per run and signal point"),
        ("export", "write normalized JSON for the c-tau limit plotter"),
        ("audit", "scan cards and BFI JSON for empty/sparse prediction support"),
    ):
        sub = subs.add_parser(name, help=help_text)
        sub.add_argument("manifest", type=Path, help="YAML manifest describing result sets")
        if name == "table":
            sub.add_argument("--csv", type=Path, help="write CSV instead of tab-separated stdout")
        elif name == "export":
            sub.add_argument("-o", "--output", type=Path, required=True, help="normalized results JSON path")
        elif name == "audit":
            sub.add_argument("--output-dir", type=Path, default=Path("sparse_bin_audit"))
            sub.add_argument("--min-effective-events", type=float, default=10.0,
                             help="flag BFI MC support below this effective count (default: 10)")
            sub.add_argument("--min-control-events", type=float, default=5.0,
                             help="flag control bins below this observed count (default: 5)")
            sub.add_argument("--zero-epsilon", type=float, default=1e-10,
                             help="absolute epsilon for sentinel/near-zero yields (default: 1e-10)")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        manifest_path = args.manifest.expanduser().resolve()
        manifest, entries = read_manifest(manifest_path)
        if args.command == "audit":
            return run_audit(entries, args)
        runs = [normalize_run(entry) for entry in entries]
        if args.command == "list":
            return list_runs(runs)
        if args.command == "table":
            output = args.csv.expanduser().resolve() if args.csv else None
            return write_table(runs, output)
        if args.command == "export":
            output = args.output.expanduser().resolve()
            return write_export(manifest, runs, output)
    except (OSError, ValueError, json.JSONDecodeError, yaml.YAMLError) as exc:
        print(f"llpresults_local: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
