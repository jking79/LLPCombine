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
import hashlib
import json
import math
import re
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
DEFAULT_TARGETS = [0.1, 1, 5, 10, 20, 30, 40, 50, 100, 150, 300]
NATIVE_SOURCE_REQUIRED_TARGETS = (0.1,)
MODELS = {
    "BigGuy": {
        "signal": "gogoGZ",
        "analysis": ROOT / "config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml",
        "fit": ROOT / "config_adjAmp/BigGuy_NonCompressed_FullRegions_FitConfig.yaml",
    },
    "LittleGuy": {
        "signal": "gogoGZ",
        "analysis": ROOT / "config_adjAmp/LittleGuy_Compressed_FullRegions_AnalysisConfig.yaml",
        "fit": ROOT / "config_adjAmp/LittleGuy_Compressed_FullRegions_FitConfig.yaml",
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


def read_timing(path: Path | None) -> dict[str, Any] | None:
    if path is None:
        return None
    payload = json.loads(path.read_text())
    if (not isinstance(payload, dict) or payload.get("format_version") != 1
            or payload.get("tree_name") != "kuSkimTree"):
        raise ValueError("Expected a format-1 kuSkimTree sidecar manifest")
    cut = payload.get("late_time_cut")
    if (isinstance(cut, bool) or not isinstance(cut, (int, float))
            or not math.isfinite(cut) or not -2.5 < cut < 20):
        raise ValueError("Sidecar late_time_cut must be finite and between -2.5 and 20")
    inputs = payload.get("inputs")
    if not isinstance(inputs, list) or not inputs:
        raise ValueError("Sidecar manifest must contain source/sidecar input pairs")
    # The identity survives an scp relocation of the sidecar directory.
    identity = []
    for item in inputs:
        if (not isinstance(item, dict) or not item.get("source") or not item.get("sidecar")
                or isinstance(item.get("entries"), bool) or not isinstance(item.get("entries"), int)
                or item["entries"] < 0):
            raise ValueError("Invalid source/sidecar/entries record in sidecar manifest")
        identity.append([item["source"], Path(item["sidecar"]).name, item["entries"]])
    digest = hashlib.sha256(json.dumps([float(cut), sorted(identity)], sort_keys=True).encode()).hexdigest()
    token = "%.6g" % cut
    if "." not in token and "e" not in token:
        token += ".0"
    return {"late_time_cut": float(cut), "timing_tag": "latecut" + token.replace("-", "m").replace(".", "p"),
            "manifest_identity": digest, "sidecar_manifest": str(path.resolve())}


def same_timing(left: dict | None, right: dict | None) -> bool:
    return all((left or {}).get(k) == (right or {}).get(k)
               for k in ("late_time_cut", "timing_tag", "manifest_identity"))


def scope_timing(timing: dict | None) -> dict:
    return {k: timing[k] for k in ("late_time_cut", "timing_tag")} if timing else {}


def scan_label(timing: dict | None) -> str:
    label = "FullRegions_vAdjAmp_AllYears_Z50G50_ctauScan"
    return label + "_" + timing["timing_tag"] if timing else label


def config_hashes(config: dict) -> dict[str, str]:
    return {key + "_sha256": hashlib.sha256(config[key].read_bytes()).hexdigest()
            for key in ("analysis", "fit")}


def write_results_manifest(output: Path, entries: list[dict]) -> Path:
    import yaml
    path = output / "llpresults_local_ctau_scan.yaml"
    path.write_text(yaml.safe_dump({"schema_version": 1, "runs": entries}, sort_keys=False))
    print("Results export manifest: %s" % path)
    return path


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
    if point.get("source_method", "single") == "single" and max_up > 1.5:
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
                  point: dict[str, Any] | None, profile_name: str,
                  source_method: str = "single") -> dict[str, Any]:
    profile = RELIABILITY_PROFILES[profile_name]
    neff = point.get("n_eff") if point else None
    efficiency = point.get("eff_total") if point else None
    source_ctaus = (point.get("source_ctau") or []) if point else []
    native_source_available = any(math.isclose(float(source), tau, rel_tol=0, abs_tol=1e-9)
                                  for source in source_ctaus if source is not None)
    reasons = []
    if any(math.isclose(tau, required, rel_tol=0, abs_tol=1e-9)
           for required in NATIVE_SOURCE_REQUIRED_TARGETS) and not native_source_available:
        reasons.append("target %.6g cm requires a generated sample at that lifetime" % tau)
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
        "native_source_available": native_source_available,
        "source_method": source_method,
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
                            targets: list[float], timing: dict | None = None,
                            source_method: str = "single") -> tuple[Path, Path]:
    payload = {
        "schema": "llpcombine-ctau-reliability-decisions",
        "schema_version": 1,
        "profile": profile,
        "thresholds": dict(RELIABILITY_PROFILES[profile]),
        "native_source_required_cm": list(NATIVE_SOURCE_REQUIRED_TARGETS),
        "scan_label": scan_label(timing) + ("_mixed" if source_method == "mixed" else ""),
        "scan_scope": {"selection": "FullRegions", "skim_set": "vAdjAmp", "years": "AllYears", "br": "Z50G50",
                       "source_method": source_method, **scope_timing(timing)},
        "target_ctau_cm": targets,
        "instructions": "Review each record and edit include if needed. The limits stage uses include, not auto_include.",
        "records": records,
    }
    for row in records:
        row.update(scope_timing(timing))
    json_path = output / "reliability_decisions.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n")
    csv_path = output / "reliability_decisions.csv"
    fields = ["model", "signal", "mass", "ctau_cm", "late_time_cut", "timing_tag", "source_method",
              "native_source_available",
              "n_eff", "efficiency", "generated_sample",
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
    timing = args.timing
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text())
        if not same_timing(previous.get("timing"), timing):
            raise ValueError("Output directory belongs to a different timing selection; choose another --output-dir")
        if previous.get("source_method", "single") != args.source_method:
            raise ValueError("Output directory belongs to a different source method; choose another --output-dir")
    elif any(p.is_file() for model in MODELS for p in (output / model / "bfi").glob("*.json")):
        raise ValueError("Existing BFI outputs lack scan provenance; choose a fresh --output-dir")
    if manifest_path.exists() and not args.force and not args.dry_run:
        raise FileExistsError("%s already exists; use --force to refresh the scan manifest" % manifest_path)
    if not args.dry_run:
        output.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema": "llpcombine-ctau-limit-scan",
        "schema_version": 1,
        "status": "preparing" if not args.dry_run else "dry_run",
        "created_by": Path(__file__).name,
        "timing": timing,
        "source_method": args.source_method,
        "python_tools": ["macro/bfi.py", "macro/bf.py"],
        "limit_backend": "Combine via macro/RunAndCollectLimits.py",
        "target_ctau_cm": args.targets,
        "native_source_required_cm": list(NATIVE_SOURCE_REQUIRED_TARGETS),
        "br": "Z50G50",
        "reliability_profile": args.profile,
        "models": {},
        "limits_outputs": [],
    }
    if not args.dry_run:
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    json_paths: dict[str, dict[str, Path]] = {}
    for model, config in MODELS.items():
        paths = scan_paths(output, model)
        if not args.dry_run:
            for key in ("bfi", "efficiency", "logs"):
                paths[key].mkdir(parents=True, exist_ok=True)
        bfi_cmd = [sys.executable, str(ROOT / "macro/bfi.py"), "--sample-tool", "src/SampleTool.cpp",
                   "--auto-source", "--target-ctau", ",".join(str(x) for x in args.targets),
                   "--threads", str(args.threads), "--batch", str(args.batch),
                   "-o", str(paths["bfi"]), str(config["analysis"])]
        if args.source_method == "mixed":
            bfi_cmd.append("--mix-sources")
        if not args.force:
            bfi_cmd.append("--continue")
        if timing and timing.get("sidecar_manifest"):
            bfi_cmd.extend(["--sidecar-manifest", timing["sidecar_manifest"]])
        elif timing and timing["timing_tag"] == "stored2p5_masterMix":
            bfi_cmd.append("--stored-wpts-2p5")
        run_logged(bfi_cmd, ROOT, paths["logs"] / "bfi.log", args.dry_run)
        manifest["models"][model] = {
            "analysis_config": str(config["analysis"].relative_to(ROOT)),
            "fit_config": str(config["fit"].relative_to(ROOT)),
            "bfi_directory": str(paths["bfi"].relative_to(output)),
            "efficiency_directory": str(paths["efficiency"].relative_to(output)),
            "target_jsons": {},
            **config_hashes(config),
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
            if point and point.get("source_method", "single") != args.source_method:
                raise ValueError("BFI efficiency metadata has the wrong source method for %s" % (key,))
            tau = float(tag.replace("p", "."))
            all_records.append(make_decision(model, mode, (m_parent, m_n2, m_n1), tau,
                                             point, args.profile, args.source_method))
    decisions, csv_path = write_reliability_files(output, all_records, args.profile, args.targets,
                                                  timing, args.source_method)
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
    if manifest.get("source_method", "single") != args.source_method:
        raise ValueError("Requested source method does not match the prepared scan")
    if payload.get("scan_scope", {}).get("source_method", "single") != args.source_method:
        raise ValueError("Reliability decisions do not match the prepared source method")
    timing = manifest.get("timing")
    if args.timing is not None and not same_timing(args.timing, timing):
        raise ValueError("Requested sidecars do not match this prepared scan")
    scope = payload.get("scan_scope", {})
    if any(scope.get(k) != (timing or {}).get(k) for k in ("late_time_cut", "timing_tag")):
        raise ValueError("Reliability decisions do not match the prepared scan timing")
    selected_by_model_tau: dict[tuple[str, str], list[str]] = {}
    for record in records:
        if any(record.get(k, scope.get(k)) != (timing or {}).get(k)
               for k in ("late_time_cut", "timing_tag")):
            raise ValueError("A reliability record has a different timing selection")
        if not record.get("include", False):
            continue
        model = record["model"]
        tag = target_key(float(record["ctau_cm"]))
        selected_by_model_tau.setdefault((model, tag), []).append(record["bfi_signal"])

    result_entries = []
    limit_outputs = []
    for (model, tag), signals in sorted(selected_by_model_tau.items()):
        config = MODELS[model]
        saved = manifest.get("models", {}).get(model, {})
        if any(saved.get(k, v) != v for k, v in config_hashes(config).items()):
            raise ValueError("%s configs changed since prepare; regenerate the scan inputs" % model)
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
        if timing:
            extra += "_" + timing["timing_tag"]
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
        limit_path = model_paths["base"] / "limits" / limit_name
        limit_outputs.append(str(limit_path.relative_to(output)))
        if not args.dry_run:
            collected = json.loads(limit_path.read_text())
            expected = {s[len(config["signal"]) + 1:] for s in selected}
            required = ("exp-2", "exp-1", "exp0", "exp+1", "exp+2")
            invalid = [s for s in expected if not isinstance(collected.get(s), dict)
                       or any(not isinstance(collected[s].get(k), (int, float))
                              or not math.isfinite(collected[s][k]) for k in required)]
            if invalid:
                raise ValueError("Missing or incomplete limits for %s: %s" % (model, ", ".join(sorted(invalid))))
        lumi_match = re.search(r"^\s*luminosity\s*:\s*([0-9.eE+-]+)", config["analysis"].read_text(), re.MULTILINE)
        if not lumi_match:
            raise ValueError("Could not read luminosity from %s" % config["analysis"])
        result_entries.append({
            "label": "%s_Ctau%s_vAdjAmp_AllYears_Z50G50%s%s" %
                     (model, tag, "_" + timing["timing_tag"] if timing else "",
                      "_mixed" if args.source_method == "mixed" else ""),
            "model": model, "selection": "FullRegions", "skim_set": "vAdjAmp", "years": "AllYears",
            "br": "Z50G50", "signal": config["signal"], "lumi_fb": float(lumi_match.group(1)),
            "limits": str(limit_path.relative_to(output)), "source_method": args.source_method,
            **scope_timing(timing),
        })
    if args.dry_run:
        print("Dry run only; no datacards or limits were created.")
        return
    if not result_entries:
        raise ValueError("No points are included in the reliability decisions")
    results_manifest = write_results_manifest(output, result_entries)
    manifest["results_manifest"] = results_manifest.name
    manifest["limits_outputs"] = limit_outputs
    manifest["status"] = "limits_run"
    manifest["limits_source_decisions"] = str(decisions_path.relative_to(output))
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=["prepare", "limits"], help="prepare inputs/QC or run approved limits")
    parser.add_argument("--output-dir", default=None,
                        help="scan directory (default: ctau_scan_vAdjAmp_AllYears_Z50G50, with timing suffix for sidecars)")
    timing = parser.add_mutually_exclusive_group()
    timing.add_argument("--sidecar-manifest", type=Path,
                        help="optional timing sidecar manifest, e.g. late_time_sidecars_cut2p25/sidecar_manifest.json")
    timing.add_argument("--stored-wpts-2p5", action="store_true",
                        help="use stored skim flags with separate stored2p5_masterMix scan outputs")
    parser.add_argument("--targets", type=parse_targets, default=DEFAULT_TARGETS,
                        metavar="CTAU,...", help="target proper decay lengths in cm")
    parser.add_argument("--profile", choices=sorted(RELIABILITY_PROFILES), default="default",
                        help="reliability threshold profile (default: %(default)s)")
    parser.add_argument("--source-method", choices=("mixed", "single"), default="mixed",
                        help="combine generated lifetimes (default) or use one source per target")
    parser.add_argument("--threads", type=int, default=8, help="ROOT threads for bfi.py")
    parser.add_argument("--batch", type=int, default=8, help="input batch size for bfi.py")
    parser.add_argument("--dry-run", action="store_true", help="print commands without running tools")
    parser.add_argument("--force", action="store_true", help="allow prepare to refresh an existing manifest")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        args.timing = read_timing(args.sidecar_manifest.expanduser().resolve() if args.sidecar_manifest else None)
        if args.stored_wpts_2p5:
            args.timing = {"late_time_cut": 2.5, "timing_tag": "stored2p5_masterMix", "manifest_identity": None}
        default_output = "ctau_scan_vAdjAmp_AllYears_Z50G50"
        if args.timing:
            default_output += "_" + args.timing["timing_tag"]
        if args.source_method == "mixed":
            default_output += "_mixed"
        output = Path(args.output_dir or default_output).expanduser().resolve()
        print("Scan output: %s" % output)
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
