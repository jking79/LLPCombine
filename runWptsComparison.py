#!/usr/bin/env python3
"""Compare blinded adjAmp WPTS selections using Python BFI and nominal fit equations.

FullRegions supplies S/sqrt(S+B) per SR, category and summed search for every
signal point. FullRegions and Validation supply active control occupancy audits.
These are nominal prefit proxies, not significances or expected limits. No
Combine execution, SR-data unblinding, Asimov rounding, or rate floors are used.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys
from collections import defaultdict

import yaml

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "macro"))
import bf
import bfi
from runLLPWorkflow import Analysis, timing_tag

DEFAULT_CUTS = [2.75, 2.5, 2.25, 2.0, 1.75]
MODELS = {"BigGuy": "BigGuy_NonCompressed", "LittleGuy": "LittleGuy_Compressed"}


def tag(cut):
    return timing_tag(Analysis("", "", "", Path("manifest"), cut))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def portable_manifest(source, destination, dry_run=False):
    """Keep copied LPC manifests intact; write a local view only when needed."""
    if not source.exists() and dry_run:
        return source
    meta = read_json(source)
    changed = False
    for row in meta["inputs"]:
        recorded = row["sidecar"]
        if recorded.startswith("root://"):
            continue
        path = Path(recorded)
        path = path if path.is_absolute() else source.parent / path
        if not path.is_file():
            path = source.parent / Path(recorded).name
        if not path.is_file():
            raise ValueError(f"Missing sidecar named in {source}: {recorded}")
        path = str(path.resolve())
        changed |= path != recorded
        row["sidecar"] = path
    if not changed:
        return source
    if not dry_run:
        write_json(destination, meta)
    print(f"  {'Would write' if dry_run else 'Using'} relocated manifest view: {destination}", flush=True)
    return destination


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def read_json(path):
    return json.loads(Path(path).read_text())


def count(data, name):
    value = data[name]["data"][0]
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0 or int(value) != value:
        raise ValueError(f"{name}: invalid observed control count {value!r}")
    return int(value)


def check_blinding(data, validation_bins=()):
    """Reject FullRegions SR data, allowing only selection-verified VR targets."""
    for name, processes in data.items():
        if "SR" not in name or name in validation_bins:
            continue
        for process, values in processes.items():
            if process == "data" or process.startswith("MET"):
                if (len(values) != 3 or values[0] != 0
                        or any(not math.isfinite(v) or v < 0 or v > 1e-9 for v in values[1:])):
                    raise ValueError(f"Refusing unblinded SR data in {name}/{process}")


def topology(fit):
    """Return active controls with all roles; target category per SR bin."""
    if not fit.datadriven or fit.datasplit != "none" or fit.templates:
        raise ValueError("This comparison supports the current unsplit data-driven fits without ABCD template_processes")
    roles, targets = defaultdict(set), {}
    for source, destinations in fit.shape_ch_ass.items():
        for target in destinations:
            src, dst = fit.shape_bin_ass[source], fit.shape_bin_ass[target]
            fixed = (source, target) in fit.shape_tf_ass
            anchor = next((n[-2:] for n in dst if "CR" in n and "SR" not in n), None)
            if not fixed and anchor is None:
                raise ValueError(f"No normalization anchor for {target}")
            for name in src:
                roles[name].add("fixed-transfer source" if fixed else "source template")
                if not fixed and name.endswith(anchor):
                    roles[name].add("source anchor")
            for name in dst:
                if "SR" in name:
                    targets[name] = target
                else:
                    roles[name].add("normalization anchor")
    for target, processes in fit.abcd_ch_ass.items():
        for name in fit.abcd_bin_ass[target]:
            if "SR" in name:
                targets[name] = target
        for channels in processes.values():
            for channel in channels:
                for name in fit.abcd_bin_ass[channel]:
                    roles[name].add("ABCD control")
    if any("SR" in name for name in roles):
        raise ValueError("An SR is configured as an observed control")
    if set(roles) | set(targets) != fit.bins:
        raise ValueError("Fit contains bins outside the supported active transfer associations")
    return roles, targets


def background_predictions(fit, data):
    """Unrounded plug-in expectations; dependency counts retain shared anchors.

    A zero numerator is reported as zero with a sparse-control flag. A zero
    denominator is undefined and never replaced by an arbitrary rate floor.
    """
    roles, targets = topology(fit)
    components = defaultdict(list)
    for source, destinations in fit.shape_ch_ass.items():
        for target in destinations:
            src = {name[-2:]: name for name in fit.shape_bin_ass[source]}
            dst = fit.shape_bin_ass[target]
            fixed = fit.shape_tf_ass.get((source, target))
            anchor_name = next((n for n in dst if "CR" in n and "SR" not in n), None)
            for name in dst:
                if name not in targets:
                    continue
                source_bin = src[name[-2:]]
                if fixed is not None:
                    deps = {source_bin}
                    value, status = count(data, source_bin) * fixed, "ok"
                else:
                    source_anchor = src[anchor_name[-2:]]
                    deps = {source_bin, source_anchor, anchor_name}
                    denominator = count(data, source_anchor)
                    value = count(data, anchor_name) * count(data, source_bin) / denominator if denominator else None
                    status = "ok" if denominator else "zero source-anchor denominator"
                components[name].append((value, deps, status))
    for target, processes in fit.abcd_ch_ass.items():
        for name in fit.abcd_bin_ass[target]:
            if name not in targets:
                continue
            for process, channels in processes.items():
                matches = [n for ch in channels for n in fit.abcd_bin_ass[ch] if n[-2:] == name[-2:]]
                if len(matches) != 3:
                    raise ValueError(f"{name}/{process}: expected exactly three matching ABCD controls")
                x, y, denominator = [count(data, n) for n in matches]
                value = x * y / denominator if denominator else None
                components[name].append((value, set(matches), "ok" if denominator else "zero ABCD denominator"))
    result = {}
    for name, category in targets.items():
        parts = components[name]
        if not parts:
            raise ValueError(f"No background prediction for {name}")
        errors = [status for value, _, status in parts if value is None]
        value = None if errors else sum(part[0] for part in parts)
        if value is not None and (not math.isfinite(value) or value < 0):
            raise ValueError(f"{name}: invalid background prediction {value}")
        result[name] = {"B": value, "category": category,
                        "dependencies": set().union(*(p[1] for p in parts)),
                        "status": "; ".join(errors) or "ok"}
    return roles, result


def metric(signal, background):
    if background is None or signal < 0:
        return None
    return signal / math.sqrt(signal + background) if signal + background > 0 else 0.0


def analyze(data, fit, model, selection, cut, minimum, validation_bins=()):
    check_blinding(data, validation_bins if selection == "Validation" else ())
    if fit.bins - data.keys():
        raise ValueError(f"BFI is missing active bins: {sorted(fit.bins - data.keys())}")
    roles, predictions = background_predictions(fit, data)
    controls = [{"model": model, "selection": selection, "wpts_cut": cut, "bin": name,
                 "roles": "; ".join(sorted(role)), "observed_count": count(data, name),
                 "below_minimum": count(data, name) < minimum}
                for name, role in sorted(roles.items())]
    backgrounds, scores = [], []
    common = {"model": model, "selection": selection, "wpts_cut": cut}
    for name, pred in sorted(predictions.items()):
        deps = pred["dependencies"]
        sparse = sorted(n for n in deps if count(data, n) < minimum)
        backgrounds.append(dict(common, bin=name, category=pred["category"], B=pred["B"],
                                status=pred["status"], min_control_count=min(count(data, n) for n in deps),
                                controls_meet_minimum=not sparse, sparse_controls=";".join(sparse),
                                control_dependencies=";".join(sorted(deps))))
    if selection != "FullRegions":
        return controls, backgrounds, scores
    signals = bf.signals_in(data)
    if not signals:
        raise ValueError("No signal points in BFI JSON")
    scopes = [("bin", n, [n]) for n in sorted(predictions)]
    for category in sorted({p["category"] for p in predictions.values()}):
        scopes.append(("category", category, sorted(n for n, p in predictions.items() if p["category"] == category)))
    scopes.append(("search_total", "all_SR_bins", sorted(predictions)))
    for signal in signals:
        for scope, name, bins in scopes:
            entries = [data[n][signal] for n in bins]
            if any(len(v) != 3 or any(not math.isfinite(x) for x in v) or v[0] < 0 or v[2] < 0 for v in entries):
                raise ValueError(f"{signal}: invalid signal counts/weights")
            s = sum(v[1] for v in entries)
            valid = all(predictions[n]["B"] is not None for n in bins)
            b = sum(predictions[n]["B"] for n in bins) if valid else None
            deps = set().union(*(predictions[n]["dependencies"] for n in bins))
            sparse = sorted(n for n in deps if count(data, n) < minimum)
            status = "undefined background" if not valid else "negative weighted signal" if s < 0 else "sparse controls" if sparse else "ok"
            scores.append(dict(common, signal=signal, scope=scope, bin_or_category=name,
                               S=s, B=b, s_over_sqrt_s_plus_b=metric(s, b),
                               selected_signal_events=sum(v[0] for v in entries),
                               signal_staterror=math.sqrt(sum(v[2]**2 for v in entries)),
                               min_control_count=min(count(data, n) for n in deps),
                               controls_meet_minimum=not sparse, sparse_controls=";".join(sparse),
                               status=status))
    return controls, backgrounds, scores


def make_jobs(args):
    overrides = {}
    for item in args.sidecar_manifest:
        value, sep, path = item.partition("=")
        if not sep:
            raise ValueError("--sidecar-manifest expects CUT=PATH")
        cut = float(value)
        if cut in overrides or cut not in args.cuts:
            raise ValueError(f"Duplicate or unrequested sidecar threshold {value}")
        overrides[cut] = Path(path).expanduser().resolve()
    selections = ["FullRegions", "Validation"] if args.selection == "both" else [args.selection]
    jobs = []
    for cut in args.cuts:
        manifest = overrides.get(cut)
        if manifest is None and cut != 2.5:
            manifest = args.sidecar_root / ("late_time_sidecars_cut" + tag(cut)[7:]) / "sidecar_manifest.json"
        if manifest is not None and manifest.exists():
            meta = read_json(manifest)
            if (not isinstance(meta, dict) or meta.get("tree_name") != "kuSkimTree"
                    or meta.get("format_version") != 1 or isinstance(meta.get("late_time_cut"), bool)
                    or meta.get("late_time_cut") != cut):
                raise ValueError(f"Wrong threshold or schema in {manifest}")
        elif manifest is not None and not args.dry_run:
            raise ValueError(f"Missing sidecar manifest: {manifest}")
        for model in args.models:
            for selection in selections:
                stem = f"{MODELS[model]}_{selection}"
                config = args.config_dir / (stem + "_AnalysisConfig.yaml")
                fit = args.config_dir / (stem + "_FitConfig.yaml")
                cfg = bfi.load_config(str(config), assume_yes=True)
                parsed = bfi.build_parser().parse_args([str(config)])
                folder = args.output_dir / "bfi" / tag(cut)
                points = bfi.plan_points(cfg, parsed, str(folder))
                if len(points) != 1:
                    raise ValueError("Use base configs without lifetime scans")
                fit_config = bf.FitConfig(str(fit))
                topology(fit_config)
                if fit_config.bins - {n.name for n in cfg.bins}:
                    raise ValueError(f"{fit}: references undefined analysis bins")
                jobs.append(dict(model=model, selection=selection, cut=cut, manifest=manifest,
                                 source_manifest=manifest,
                                 config=config, fit=fit, json=Path(points[0].path),
                                 metadata=Path(points[0].path + ".job.json")))
    return jobs


def signature(job, args):
    sidecar = bfi.load_sidecar_manifest(str(job["manifest"])) if job["manifest"] else None
    cfg = yaml.safe_load(job["config"].read_text())
    catalog = bfi.load_sample_catalog(str(args.sample_tool))
    for kind in ("data", "signals", "backgrounds"):
        for key in cfg["samples"].get(kind, []):
            if not catalog.get(key):
                raise ValueError(f"{job['config']}: missing or empty sample key {key}")
            if sidecar:
                for source in catalog[key]:
                    bfi._sidecar_path(source, sidecar)
    parsed = bfi.load_config(str(job["config"]), assume_yes=True)
    expected_signals = sorted(bfi.Inputs(parsed, catalog, parsed.luminosity, False).sig_units)
    if not expected_signals:
        raise ValueError(f"No configured signal samples in {job['config']}")
    return {"schema": 1, "wpts_cut": job["cut"], "sr_data_blinded": True,
            "expected_signals": expected_signals,
            "analysis_sha256": digest(job["config"]), "sample_tool_sha256": digest(args.sample_tool),
            "bfi_sha256": digest(ROOT / "macro/bfi.py"),
            "llpcombine_sha256": digest(ROOT / "macro/llpcombine.py"),
            "sidecar_sha256": digest(job["manifest"]) if sidecar else None,
            "source_manifest_sha256": digest(job["source_manifest"]) if sidecar else None,
            "sidecar_namespace": sidecar["namespace"] if sidecar else None}


def run_job(job, args):
    if job["source_manifest"]:
        job["manifest"] = portable_manifest(job["source_manifest"],
                            args.output_dir / "manifests" / tag(job["cut"]) / "sidecar_manifest.json",
                            args.dry_run)
    command = [sys.executable, str(ROOT / "macro/bfi.py"), str(job["config"]),
               "--sample-tool", str(args.sample_tool), "--threads", str(args.threads),
               "--batch", str(args.batch), "--cache-dir", str(args.output_dir / "cache" / tag(job["cut"])),
               "-o", str(job["json"].parent)]
    if job["manifest"]:
        command += ["--sidecar-manifest", str(job["manifest"])]
    label = f"{job['model']} {job['selection']} WPTS {job['cut']:g}"
    print(f"\n[{label}] {shlex.join(command)}", flush=True)
    if args.dry_run:
        if job["manifest"] and not job["manifest"].exists():
            print("  Manifest not present yet; metadata/file checks deferred to execution.")
        return
    wanted = signature(job, args)
    reusable = (job["json"].exists() and job["metadata"].exists()
                and read_json(job["metadata"]).get("signature") == wanted
                and read_json(job["metadata"]).get("bfi_sha256") == digest(job["json"]))
    if args.from_bfi and not reusable:
        raise ValueError(f"No matching, provenance-checked BFI result for {label}: {job['json']}")
    if reusable and not args.force:
        print("  Reusing matching BFI JSON.", flush=True)
        return
    if job["json"].exists() and not args.force:
        raise ValueError(f"Existing BFI output differs or lacks provenance: {job['json']}. Use a new output directory or --force.")
    snapshots = args.output_dir / "config_snapshots"
    snapshots.mkdir(parents=True, exist_ok=True)
    for path in (job["config"], job["fit"], args.sample_tool):
        (snapshots / (digest(path)[:12] + "_" + path.name)).write_bytes(path.read_bytes())
    log = args.output_dir / "logs" / f"{tag(job['cut'])}_{job['model']}_{job['selection']}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as output:
        proc = subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in proc.stdout:
            print(line, end="", flush=True)
            output.write(line)
        rc = proc.wait()
    if rc:
        raise ValueError(f"BFI failed ({rc}); see {log}")
    if signature(job, args) != wanted:
        raise ValueError("Inputs/configs changed during BFI; refusing to certify its output")
    cfg = bfi.load_config(str(job["config"]), assume_yes=True)
    check_blinding(read_json(job["json"]), cfg.validation_data_bins)
    if sorted(bf.signals_in(read_json(job["json"]))) != wanted["expected_signals"]:
        raise ValueError(f"BFI signal coverage does not match the configured sample set: {job['json']}")
    write_json(job["metadata"], {"signature": wanted, "bfi_sha256": digest(job["json"])})


def write_csv(path, rows):
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def report(jobs, args):
    controls, backgrounds, scores = [], [], []
    signal_sets = {}
    for job in jobs:
        data = read_json(job["json"])
        key = (job["model"], job["selection"])
        points = set(bf.signals_in(data))
        if points != set(read_json(job["metadata"])["signature"]["expected_signals"]):
            raise ValueError(f"Incomplete configured signal coverage in {job['json']}")
        if key in signal_sets and signal_sets[key] != points:
            raise ValueError(f"Signal-point set differs across cuts for {key}")
        signal_sets[key] = points
        cfg = bfi.load_config(str(job["config"]), assume_yes=True)
        c, b, s = analyze(data, bf.FitConfig(str(job["fit"])), *key, job["cut"], args.min_events,
                          validation_bins=cfg.validation_data_bins)
        controls += c; backgrounds += b; scores += s
    baseline = {(r["model"], r["signal"], r["scope"], r["bin_or_category"]): r["s_over_sqrt_s_plus_b"]
                for r in scores if r["wpts_cut"] == 2.5}
    groups = defaultdict(list)
    for row in scores:
        key = (row["model"], row["signal"], row["scope"], row["bin_or_category"])
        reference = baseline.get(key)
        value = row["s_over_sqrt_s_plus_b"]
        row["relative_to_wpts2p5"] = value / reference if reference and value is not None else None
        groups[key].append(row)
    best = []
    for key, rows in sorted(groups.items()):
        valid = [r for r in rows if r["s_over_sqrt_s_plus_b"] is not None]
        passing = [r for r in valid if r["controls_meet_minimum"]]
        entry = dict(zip(("model", "signal", "scope", "bin_or_category"), key))
        for label, candidates in (("any", valid), ("controls_pass", passing)):
            chosen = max(candidates, key=lambda r: r["s_over_sqrt_s_plus_b"]) if candidates else None
            entry["best_cut_" + label] = chosen["wpts_cut"] if chosen else None
            entry["best_score_" + label] = chosen["s_over_sqrt_s_plus_b"] if chosen else None
        best.append(entry)
    write_csv(args.output_dir / "control_counts.csv", controls)
    write_csv(args.output_dir / "sparse_controls.csv", [r for r in controls if r["below_minimum"]] or controls[:0])
    control_groups = defaultdict(dict)
    for row in controls:
        control_groups[(row["model"], row["selection"], row["bin"], row["roles"])][row["wpts_cut"]] = row["observed_count"]
    wide_controls = []
    for key, values in sorted(control_groups.items()):
        row = dict(zip(("model", "selection", "bin", "roles"), key))
        row.update({"count_" + tag(cut): values[cut] for cut in args.cuts})
        row["minimum_across_cuts"] = min(values.values())
        row["cuts_below_minimum"] = ";".join(f"{cut:g}" for cut in args.cuts if values[cut] < args.min_events)
        wide_controls.append(row)
    write_csv(args.output_dir / "control_counts_wide.csv", wide_controls)
    write_csv(args.output_dir / "background_predictions.csv", backgrounds)
    write_csv(args.output_dir / "sensitivity_by_bin.csv", [r for r in scores if r["scope"] == "bin"])
    write_csv(args.output_dir / "sensitivity_by_category.csv", [r for r in scores if r["scope"] == "category"])
    write_csv(args.output_dir / "signal_point_summary.csv", [r for r in scores if r["scope"] == "search_total"])
    wide_signals = []
    for key, rows in sorted(groups.items()):
        if key[2] != "search_total":
            continue
        by_cut = {r["wpts_cut"]: r for r in rows}
        row = {"model": key[0], "signal": key[1]}
        for cut in args.cuts:
            row["score_" + tag(cut)] = by_cut[cut]["s_over_sqrt_s_plus_b"]
            row["controls_pass_" + tag(cut)] = by_cut[cut]["controls_meet_minimum"]
        wide_signals.append(row)
    write_csv(args.output_dir / "signal_point_summary_wide.csv", wide_signals)
    write_csv(args.output_dir / "best_cuts.csv", best)
    description = ["# WPTS comparison", "", "Cuts: " + ", ".join(f"{c:g}" for c in args.cuts) + ".", "",
                   "SR data remain blinded, including validation target bins named SR. Observed counts are reported only for active control/template/anchor bins. Validation is used for control occupancy and nominal background reporting; sensitivity scores use FullRegions only.", "",
                   "B is the nominal prefit prediction from the configured shape-transfer, fixed-transfer and ABCD equations. Components are summed. No nuisance profiling, source-statistical uncertainty propagation, rate floors, or Asimov integer rounding is applied. Undefined denominator predictions remain undefined.", "",
                   "The score is S/sqrt(S+B) at nominal signal strength for each signal point, per bin, per category, and with S and B summed over each search. The summed score is a heuristic and does not combine bins through a likelihood. BigGuy and LittleGuy are reported separately. Signal statistical errors are retained; they are not included in this metric.", "",
                   f"Controls below {args.min_events} observed events are flagged. Scores list the sparse controls on which their prediction depends. best_cuts.csv provides unrestricted and threshold-passing maxima; a blank passing result means no tested cut meets the occupancy requirement. Ties follow the supplied cut order. These rankings do not establish closure or replace expected limits.", "",
                   "The default 2.5 reference reads the skims' original timing flags. Other cuts use their corresponding sidecars. An explicit 2.5 sidecar override can be supplied.", "",
                   "| Search | Selection | WPTS | Active controls | Below minimum | Undefined target predictions |",
                   "| --- | --- | ---: | ---: | ---: | ---: |"]
    for job in jobs:
        c = [r for r in controls if (r["model"],r["selection"],r["wpts_cut"]) == (job["model"],job["selection"],job["cut"])]
        b = [r for r in backgrounds if (r["model"],r["selection"],r["wpts_cut"]) == (job["model"],job["selection"],job["cut"])]
        description.append(f"| {job['model']} | {job['selection']} | {job['cut']:g} | {len(c)} | {sum(r['below_minimum'] for r in c)} | {sum(r['B'] is None for r in b)} |")
    description += ["", "Start with control_counts_wide.csv and signal_point_summary_wide.csv for side-by-side threshold comparisons. Detailed files: control_counts.csv, sparse_controls.csv, background_predictions.csv, sensitivity_by_bin.csv, sensitivity_by_category.csv, signal_point_summary.csv, best_cuts.csv, comparison.json. BFI JSONs, logs, cache, and config snapshots are retained in their own subdirectories."]
    (args.output_dir / "summary.md").write_text("\n".join(description) + "\n")
    write_json(args.output_dir / "comparison.json", {"format_version": 1, "sr_data_blinded": True,
               "cuts": args.cuts, "min_control_events": args.min_events, "controls": controls,
               "backgrounds": backgrounds, "sensitivity": scores, "best_cuts": best,
               "inputs": [{"model": j["model"], "selection": j["selection"], "cut": j["cut"],
                           "bfi": str(j["json"]), "fit_config": str(j["fit"]),
                           "fit_sha256": digest(j["fit"]), "provenance": read_json(j["metadata"])} for j in jobs]})
    print(f"\nComparison complete: {args.output_dir / 'summary.md'}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuts", nargs="+", type=float, default=DEFAULT_CUTS)
    parser.add_argument("--models", nargs="+", choices=list(MODELS), default=list(MODELS))
    parser.add_argument("--selection", choices=["both", "FullRegions", "Validation"], default="both")
    parser.add_argument("--sidecar-root", type=Path, default=ROOT,
                        help="directory containing late_time_sidecars_cut2p75/, cut2p25/, cut2p0/, cut1p75/")
    parser.add_argument("--sidecar-manifest", action="append", default=[], metavar="CUT=PATH",
                        help="override a cut's manifest location; default 2.5 uses original flags")
    parser.add_argument("--config-dir", type=Path, default=ROOT / "config_adjAmp")
    parser.add_argument("--sample-tool", type=Path, default=ROOT / "src/SampleTool.cpp")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results_private/wpts_comparison_masterMix")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--batch", type=int, default=8)
    parser.add_argument("--min-events", type=int, default=5)
    parser.add_argument("--dry-run", action="store_true", help="show BFI commands; do not read EOS or write outputs")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--from-bfi", action="store_true", help="only summarize provenance-matching results from a previous run")
    mode.add_argument("--force", action="store_true", help="rerun BFI and replace this comparison's outputs")
    args = parser.parse_args(argv)
    if (any(not math.isfinite(c) or not -2.5 < c < 20 for c in args.cuts)
            or len({tag(c) for c in args.cuts}) != len(args.cuts)):
        parser.error("cuts must be distinct finite thresholds between -2.5 and 20")
    if args.threads < 1 or args.batch < 1 or args.min_events < 1 or len(set(args.models)) != len(args.models):
        parser.error("threads, batch and minimum events must be positive; models must be unique")
    for key in ("sidecar_root", "config_dir", "sample_tool", "output_dir"):
        setattr(args, key, getattr(args, key).expanduser().resolve())
    try:
        jobs = make_jobs(args)
        for job in jobs:
            run_job(job, args)
        if not args.dry_run:
            report(jobs, args)
        return 0
    except (ValueError, KeyError, OSError) as exc:
        print(f"Comparison stopped: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
