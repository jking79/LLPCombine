#!/usr/bin/env python3
"""Run the combined or single-era BFI/BF workflow for BigGuy and LittleGuy.

Examples (from the LLPCombine directory on LPC):
    python3 runLLPWorkflow.py -FullCombo                 # v54 inputs
    python3 runLLPWorkflow.py -FullCombo --years run2 --bfi-only
    python3 runLLPWorkflow.py -FullCombo --model LittleGuy --robust-hesse --continue-on-fit-failure
    python3 runLLPWorkflow.py -ValidateCombo             # v54 inputs
    python3 runLLPWorkflow.py -FullComboAdjAmp           # adjAmp inputs
    python3 runLLPWorkflow.py -FullComboAdjAmp --years run2 --stored-wpts-2p5 --bfi-only
    python3 runLLPWorkflow.py -ValidateComboAdjAmp --years run3 --sidecar-manifest late_time_sidecars_ref25_masterMix/sidecar_manifest.json --bfi-only
    python3 runLLPWorkflow.py -ValidateComboAdjAmp       # adjAmp inputs
    python3 runLLPWorkflow.py -FullComboAdjAmp --robust-hesse --dry-run

The AdjAmp variants run Python BFI/BF, then FitDiagnostics and (for FullCombo)
RunAndCollectLimits for both analyses. v54 Validation also uses Python with
the preserved v54 SampleTool; v54 FullRegions retains the C++ BFI/BF chain.
Each skim set uses its own configs, outputs, and sample tool.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parent
SIGNAL = "gogoGZ"


@dataclass(frozen=True)
class Analysis:
    label: str
    analysis_config: str
    fit_config: str
    manifest: Path | None = None
    late_time_cut: float | None = None
    stored_timing: bool = False


@dataclass(frozen=True)
class Workflow:
    key: str
    kind: str
    skim_version: str
    bfi_binary: str | None
    sample_tool: str | None
    analyses: tuple[Analysis, ...]


V54_ANALYSES = {
    "full": (
        Analysis(
            "BigGuy",
            "config_v54/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml",
            "config_v54/BigGuy_NonCompressed_FullRegions_FitConfig.yaml",
        ),
        Analysis(
            "LittleGuy",
            "config_v54/LittleGuy_Compressed_FullRegions_AnalysisConfig.yaml",
            "config_v54/LittleGuy_Compressed_FullRegions_FitConfig.yaml",
        ),
    ),
    "validation": (
        Analysis(
            "BigGuy",
            "config_v54/BigGuy_NonCompressed_Validation_AnalysisConfig.yaml",
            "config_v54/BigGuy_NonCompressed_Validation_FitConfig.yaml",
        ),
        Analysis(
            "LittleGuy",
            "config_v54/LittleGuy_Compressed_Validation_AnalysisConfig.yaml",
            "config_v54/LittleGuy_Compressed_Validation_FitConfig.yaml",
        ),
    ),
}

ADJAMP_ANALYSES = {
    "full": (
        Analysis(
            "BigGuy",
            "config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml",
            "config_adjAmp/BigGuy_NonCompressed_FullRegions_FitConfig.yaml",
        ),
        Analysis(
            "LittleGuy",
            "config_adjAmp/LittleGuy_Compressed_FullRegions_AnalysisConfig.yaml",
            "config_adjAmp/LittleGuy_Compressed_FullRegions_FitConfig.yaml",
        ),
    ),
    "validation": (
        Analysis(
            "BigGuy",
            "config_adjAmp/BigGuy_NonCompressed_Validation_AnalysisConfig.yaml",
            "config_adjAmp/BigGuy_NonCompressed_Validation_FitConfig.yaml",
        ),
        Analysis(
            "LittleGuy",
            "config_adjAmp/LittleGuy_Compressed_Validation_AnalysisConfig.yaml",
            "config_adjAmp/LittleGuy_Compressed_Validation_FitConfig.yaml",
        ),
    ),
}

WORKFLOWS = {
    "full_v54": Workflow("full_v54", "full", "v54", "BFI_v54.x", None, V54_ANALYSES["full"]),
    "validation_v54": Workflow("validation_v54", "validation", "v54", None, "src/SampleTool_v54.cpp", V54_ANALYSES["validation"]),
    "full_adjamp": Workflow("full_adjamp", "full", "AdjAmp", None, "src/SampleTool.cpp", ADJAMP_ANALYSES["full"]),
    "validation_adjamp": Workflow("validation_adjamp", "validation", "AdjAmp", None, "src/SampleTool.cpp", ADJAMP_ANALYSES["validation"]),
}


class WorkflowError(RuntimeError):
    pass


def timing_tag(analysis: Analysis) -> str:
    if analysis.stored_timing:
        return "stored2p5_masterMix"
    if analysis.manifest is None:
        return ""
    if analysis.late_time_cut is None:
        raise WorkflowError("Sidecar analysis has no late-time threshold")
    # Match sidecar threshold precision, retaining the existing 2.0 output names.
    token = "%.6g" % analysis.late_time_cut
    if "." not in token and "e" not in token:
        token += ".0"
    return "latecut" + token.replace("-", "m").replace(".", "p")


def read_sidecar_cut(manifest: Path) -> float:
    meta = json.loads(manifest.read_text())
    if (not isinstance(meta, dict) or meta.get("format_version") != 1
            or meta.get("tree_name") != "kuSkimTree"):
        raise WorkflowError("Expected a format-1 kuSkimTree sidecar manifest")
    cut = meta.get("late_time_cut")
    if (isinstance(cut, bool) or not isinstance(cut, (int, float))
            or not math.isfinite(cut) or not -2.5 < cut < 20):
        raise WorkflowError("Manifest late_time_cut must be a finite number greater than -2.5 and less than 20")
    return float(cut)


def yaml_value(path: Path, key: str) -> str:
    match = re.search(rf"^\s*{re.escape(key)}:\s*[\"']([^\"']+)[\"']", path.read_text(), re.M)
    if not match:
        raise WorkflowError(f"Could not read {key!r} from {path.relative_to(ROOT)}")
    return match.group(1)


def output_json_path(analysis: Analysis) -> Path:
    config_path = ROOT / analysis.analysis_config
    text = config_path.read_text()
    output_name = yaml_value(config_path, "output_json")

    # BFI adds this tag for configs without an explicit decayWeights block.
    if not re.search(r"^decayWeights\s*:", text, re.M):
        output = Path(output_name)
        output_name = f"{output.stem}_Z50G50{output.suffix}"

    output_dir_match = re.search(r"^\s*output_dir:\s*[\"']?([^\"'\s]+)", text, re.M)
    output_dir = output_dir_match.group(1) if output_dir_match else "./json/"
    if timing_tag(analysis):
        output_dir = "json_" + timing_tag(analysis)
    return ROOT / output_dir / output_name


def fit_name(analysis: Analysis) -> str:
    name = yaml_value(ROOT / analysis.fit_config, "fitname")
    return name + "_" + timing_tag(analysis) if timing_tag(analysis) else name


def card_root(analysis: Analysis) -> Path:
    return ROOT / f"datacards_{fit_name(analysis)}"


def limits_json(analysis: Analysis) -> Path:
    return ROOT / "limits" / f"{fit_name(analysis)}_{SIGNAL}_limits.json"


def signal_card_dirs(root: Path) -> list[Path]:
    return sorted(
        path for path in root.iterdir()
        if path.is_dir() and path.name.startswith(f"{SIGNAL}_") and any(path.glob("*.txt"))
    )


def check_tools(workflow: Workflow) -> None:
    if workflow.sample_tool:
        required = [ROOT / "macro" / "bfi.py", ROOT / "macro" / "bf.py", ROOT / workflow.sample_tool]
    else:
        required = [ROOT / str(workflow.bfi_binary), ROOT / "BF.x"]
    required.append(ROOT / "runFitDiagnostics.py")
    required.append(ROOT / "macro" / "masked_fit_tools.py")
    if workflow.kind == "full":
        required.append(ROOT / "macro" / "RunAndCollectLimits.py")
    missing = [str(path.relative_to(ROOT)) for path in required if not path.is_file()]
    if missing:
        raise WorkflowError("Required file(s) are missing: " + ", ".join(missing))

    for command in ("combine",):
        if shutil.which(command) is None:
            raise WorkflowError(f"{command!r} is not on PATH. Load the LLPCombine/Combine environment first.")
    if workflow.kind == "full" and shutil.which("combineTool.py") is None:
        raise WorkflowError("'combineTool.py' is not on PATH. Load the Combine environment first.")


def check_configs(analyses: Iterable[Analysis]) -> None:
    for analysis in analyses:
        for relative in (analysis.analysis_config, analysis.fit_config):
            if not (ROOT / relative).is_file():
                raise WorkflowError(f"Missing config: {relative}")


def conflicts(workflow: Workflow, bfi_only: bool, from_bfi: bool) -> list[Path]:
    found: list[Path] = []
    for analysis in workflow.analyses:
        paths = [] if from_bfi else [output_json_path(analysis)]
        if not bfi_only:
            paths.append(card_root(analysis))
        for path in paths:
            if path.exists():
                found.append(path)
        if not bfi_only and workflow.kind == "full" and limits_json(analysis).exists():
            found.append(limits_json(analysis))
    return found


def run_logged(label: str, command: list[str], log_path: Path) -> None:
    print(f"[{label}] {' '.join(command)}")
    with log_path.open("w") as log_file:
        result = subprocess.run(
            command,
            cwd=ROOT,
            stdout=log_file,
            stderr=subprocess.STDOUT,
            check=False,
            text=True,
        )
    if result.returncode != 0:
        raise WorkflowError(f"{label} failed with exit code {result.returncode}; see {log_path}")


def validate_fit_diagnostics(root: Path, points: list[Path]) -> None:
    missing = [point.name for point in points if not (point / "fitDiagnostics_yield.root").is_file()]
    if missing:
        raise WorkflowError(
            f"FitDiagnostics did not produce output for {len(missing)} signal point(s): "
            + ", ".join(missing[:8])
            + (" ..." if len(missing) > 8 else "")
        )


def validate_limits(analysis: Analysis, points: list[Path]) -> None:
    missing: list[str] = []
    for point in points:
        mass = point.name.split("_", 1)[1]
        root_file = point / f"higgsCombine_{mass}.AsymptoticLimits.mH120.root"
        if not root_file.is_file():
            missing.append(point.name)
    if missing:
        raise WorkflowError(
            f"Limits are missing for {len(missing)} signal point(s): "
            + ", ".join(missing[:8])
            + (" ..." if len(missing) > 8 else "")
        )

    summary = limits_json(analysis)
    if not summary.is_file():
        raise WorkflowError(f"Limit summary JSON was not written: {summary}")
    try:
        contents = json.loads(summary.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise WorkflowError(f"Could not read limit summary {summary}: {exc}") from exc
    if len(contents) != len(points):
        raise WorkflowError(
            f"Limit summary has {len(contents)} point(s), expected {len(points)}: {summary}"
        )


def fit_diagnostics_command(fit_root, force=False, robust_hesse=False,
                            shape_toys=None, seed=None) -> list[str]:
    command = [sys.executable, 'runFitDiagnostics.py', str(fit_root)]
    if force:
        command.append('--force')
    if robust_hesse:
        command.append('--robust-hesse')
    if shape_toys is not None:
        command.extend(['--num-toys-for-shapes', str(shape_toys)])
    if seed is not None:
        command.extend(['--seed', str(seed)])
    return command


def run_analysis(
    analysis: Analysis,
    workflow: Workflow,
    log_dir: Path,
    force: bool,
    threads: int,
    batch: int,
    bfi_only: bool,
    from_bfi: bool,
    dry_run: bool,
    robust_hesse: bool = False,
    fitdiag_shape_toys: int | None = None,
    fitdiag_seed: int | None = None,
    continue_on_fit_failure: bool = False,
) -> str | None:
    print(f"\n=== {analysis.label} ({workflow.skim_version}, {workflow.kind}) ===")
    json_path = output_json_path(analysis)
    fit_root = card_root(analysis)
    fitdiag_command = fit_diagnostics_command(fit_root, force, robust_hesse,
                                             fitdiag_shape_toys, fitdiag_seed)

    if workflow.sample_tool:
        bfi_command = [
            sys.executable,
            "macro/bfi.py",
            "--sample-tool",
            workflow.sample_tool,
            "--threads",
            str(threads),
            "--batch",
            str(batch),
            analysis.analysis_config,
        ]
        if analysis.manifest:
            bfi_command.extend(["--sidecar-manifest", str(analysis.manifest), "-o", str(json_path.parent)])
        elif analysis.stored_timing:
            bfi_command.extend(["--stored-wpts-2p5", "-o", str(json_path.parent)])
        if analysis.stored_timing:
            bfi_command.extend(["--cache-dir", "bfi_cache_" + timing_tag(analysis)])
        bf_command = [
            sys.executable,
            "macro/bf.py",
            "--fit",
            analysis.fit_config,
            "--BFI",
            str(json_path),
        ]
        if timing_tag(analysis):
            bf_command.extend(["--extra", timing_tag(analysis)])
    else:
        bfi_command = [str(ROOT / str(workflow.bfi_binary)), "--verbosity", "2", analysis.analysis_config]
        bf_command = [str(ROOT / "BF.x"), "--BFI", str(json_path), "--config", analysis.fit_config]

    if dry_run:
        if not from_bfi:
            print(" ", " ".join(bfi_command))
        print("  BFI JSON:", json_path.relative_to(ROOT))
        if workflow.kind == "validation":
            print("  validation targets: actual VR data (selection-checked); requires current blinding_metadata")
        if not bfi_only:
            print(" ", " ".join(bf_command))
            preview = ['python3', 'runFitDiagnostics.py', str(fit_root.relative_to(ROOT)),
                       *fitdiag_command[3:]]
            print(' ', shlex.join(preview))
            if workflow.kind == "full":
                print(f"  python3 macro/RunAndCollectLimits.py --directory {fit_root.relative_to(ROOT)}/ --signal {SIGNAL}")
                print("  limits JSON:", limits_json(analysis).relative_to(ROOT))
        return

    if not from_bfi:
        run_logged(f"{analysis.label} BFI", bfi_command, log_dir / f"{analysis.label}_BFI.log")
    if not json_path.is_file():
        raise WorkflowError(f"BFI reported success but did not write {json_path}")

    if workflow.kind == "validation":
        # Also covers --from-bfi: never fit legacy validation placeholder observations.
        from macro.bfi import validate_blinding_provenance
        try:
            validate_blinding_provenance(json_path, ROOT / analysis.analysis_config,
                                         expected_cut=None if analysis.stored_timing else analysis.late_time_cut,
                                         stored_timing=analysis.stored_timing)
        except ValueError as exc:
            raise WorkflowError(str(exc)) from exc

    if bfi_only:
        return

    run_logged(
        f"{analysis.label} BF",
        bf_command,
        log_dir / f"{analysis.label}_BF.log",
    )
    points = signal_card_dirs(fit_root)
    if not points:
        raise WorkflowError(f"BF reported success but no {SIGNAL} datacards were found under {fit_root}")
    print(f"Found {len(points)} {SIGNAL} signal-point datacard(s).")

    fit_failure = None
    try:
        run_logged(
            f"{analysis.label} FitDiagnostics",
            fitdiag_command,
            log_dir / f"{analysis.label}_FitDiagnostics.log",
        )
        validate_fit_diagnostics(fit_root, points)
    except WorkflowError as exc:
        if not continue_on_fit_failure:
            raise
        fit_failure = str(exc)
        print(f"WARNING: {fit_failure}. Continuing with independent stages.", file=sys.stderr, flush=True)

    if workflow.kind == "full":
        run_logged(
            f"{analysis.label} limits",
            [
                sys.executable,
                "macro/RunAndCollectLimits.py",
                "--directory",
                f"{fit_root.relative_to(ROOT)}/",
                "--signal",
                SIGNAL,
            ],
            log_dir / f"{analysis.label}_Limits.log",
        )
        validate_limits(analysis, points)
    return fit_failure


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Run the LLPCombine workflow for v54 or AdjAmp skims.")
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("-FullCombo", dest="workflow", action="store_const", const="full_v54",
                       help="FullRegions, v54 skims, with limits")
    modes.add_argument("-ValidateCombo", dest="workflow", action="store_const", const="validation_v54",
                       help="Validation, v54 skims, with FitDiagnostics")
    modes.add_argument("-FullComboAdjAmp", "-FullAdjAmp", dest="workflow", action="store_const", const="full_adjamp",
                       help="FullRegions, AdjAmp skims, with limits")
    modes.add_argument("-ValidateComboAdjAmp", "-ValidateAdjAmp", dest="workflow", action="store_const", const="validation_adjamp",
                       help="Validation, AdjAmp skims, with FitDiagnostics")
    parser.add_argument("--years", choices=("all", "run2", "run3"), default="all",
                        help="data period for independent fits (default: all, combined Run 2+Run 3)")
    parser.add_argument("--model", choices=("BigGuy", "LittleGuy"), help="run only this search (default: both)")
    parser.add_argument("--continue-on-fit-failure", action="store_true",
                        help="continue to FullRegions limits and remaining searches after FitDiagnostics fails; "
                             "return exit code 1 at the end if any fit failed")
    parser.add_argument("--dry-run", action="store_true", help="show the selected steps without running them")
    parser.add_argument("--threads", type=int, default=8, help="ROOT threads for Python BFI (default: 8)")
    parser.add_argument("--batch", type=int, default=8, help="inputs per Python BFI event-loop batch (default: 8)")
    parser.add_argument(
        "--force",
        action="store_true",
        help="allow replacing existing JSON/card outputs; BF recreates each signal card directory",
    )
    timing = parser.add_mutually_exclusive_group()
    timing.add_argument("--sidecar-manifest", type=Path,
                        help="AdjAmp timing sidecars; the manifest threshold sets the output tag")
    timing.add_argument("--stored-wpts-2p5", action="store_true",
                        help="use stored AdjAmp flags without sidecars, in separate stored2p5_masterMix outputs")
    parser.add_argument('--robust-hesse', action='store_true',
                        help='pass opt-in robust Hesse settings to FitDiagnostics for both analyses')
    parser.add_argument('--fitdiag-shape-toys', type=int,
                        help='FitDiagnostics covariance resampling count; does not change limit settings')
    parser.add_argument('--fitdiag-seed', type=int,
                        help='FitDiagnostics seed; does not change limit settings')
    stages = parser.add_mutually_exclusive_group()
    stages.add_argument("--bfi-only", action="store_true", help="write BFI JSONs for both analyses and stop")
    stages.add_argument("--from-bfi", action="store_true", help="start BF from the existing BFI JSONs")
    args = parser.parse_args(argv)
    if args.fitdiag_shape_toys is not None and args.fitdiag_shape_toys <= 0:
        parser.error('--fitdiag-shape-toys must be positive')
    if args.fitdiag_seed is not None and args.fitdiag_seed <= 0:
        parser.error('--fitdiag-seed must be positive')

    workflow = WORKFLOWS[args.workflow]
    try:
        if args.years != "all":
            era = {"run2": "Run2Only", "run3": "Run3Only"}[args.years]
            if workflow.skim_version == "AdjAmp":
                if workflow.kind == "full" and not args.stored_wpts_2p5:
                    raise WorkflowError("Single-era AdjAmp FullRegions requires --stored-wpts-2p5")
                if workflow.kind == "validation" and not args.sidecar_manifest:
                    raise WorkflowError("Single-era AdjAmp Validation requires a 2.5 --sidecar-manifest "
                                        "to correct the original signal validation flags")
            folder = Path(workflow.analyses[0].analysis_config).parent / era
            analyses = tuple(
                replace(a, analysis_config=str(folder / Path(a.analysis_config).name),
                        fit_config=str(folder / Path(a.fit_config).name))
                for a in workflow.analyses
            )
            workflow = replace(workflow, key=f"{workflow.key}_{era}", analyses=analyses)
        if args.stored_wpts_2p5:
            if workflow.skim_version != "AdjAmp":
                raise WorkflowError("Stored WPTS comparison requires an AdjAmp workflow")
            analyses = tuple(replace(a, stored_timing=True, late_time_cut=2.5) for a in workflow.analyses)
            workflow = replace(workflow, key=workflow.key + "_" + timing_tag(analyses[0]), analyses=analyses)
        if args.sidecar_manifest:
            if workflow.skim_version != "AdjAmp":
                raise WorkflowError("Sidecars require an AdjAmp workflow")
            manifest = args.sidecar_manifest.resolve()
            cut = read_sidecar_cut(manifest)
            if args.years != "all" and cut != 2.5:
                raise WorkflowError("Single-era AdjAmp Validation requires a 2.5 sidecar manifest")
            analyses = tuple(replace(a, manifest=manifest, late_time_cut=cut) for a in workflow.analyses)
            workflow = replace(workflow, key=workflow.key + "_" + timing_tag(analyses[0]), analyses=analyses)
        analyses = tuple(a for a in workflow.analyses if not args.model or a.label == args.model)
        workflow = replace(workflow, analyses=analyses)
        if args.from_bfi and not args.dry_run:
            for a in analyses:
                if not output_json_path(a).is_file():
                    raise WorkflowError(f"Missing BFI input: {output_json_path(a)}")
        check_configs(analyses)
        if not args.dry_run and not args.bfi_only:
            check_tools(workflow)

        existing = conflicts(workflow, args.bfi_only, args.from_bfi)
        if existing and not args.force and not args.dry_run:
            listing = "\n  ".join(str(path.relative_to(ROOT)) for path in existing)
            raise WorkflowError(
                "Existing outputs would be replaced. Move them aside or rerun with --force:\n  " + listing
            )

        run_stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        log_dir = ROOT / "workflow_logs" / f"{run_stamp}_{workflow.key}"

        if args.dry_run:
            backend = "Python bfi.py/bf.py" if workflow.sample_tool else f"{workflow.bfi_binary} + BF.x"
            order = ", then ".join(a.label for a in analyses)
            print(f"Mode: {workflow.kind}; skim set: {workflow.skim_version}; backend: {backend}; order: {order}")
            if args.continue_on_fit_failure:
                print("FitDiagnostics failures will be reported after the remaining stages.")
            if existing:
                print("Existing paths detected; a real run needs --force:")
                for path in existing:
                    print(f"  {path.relative_to(ROOT)}")
            for analysis in analyses:
                run_analysis(analysis, workflow, log_dir, args.force, args.threads, args.batch,
                             args.bfi_only, args.from_bfi, True,
                             robust_hesse=args.robust_hesse,
                             fitdiag_shape_toys=args.fitdiag_shape_toys,
                             fitdiag_seed=args.fitdiag_seed)
            print("\nDry run only; no outputs were created.")
            return 0

        if existing and args.force:
            print("--force enabled: BF will replace per-signal card folders, including their prior ROOT outputs.")
        log_dir.mkdir(parents=True, exist_ok=False)
        print(f"Logs: {log_dir.relative_to(ROOT)}")
        fit_failures = []
        for analysis in analyses:
            failure = run_analysis(analysis, workflow, log_dir, args.force, args.threads, args.batch,
                         args.bfi_only, args.from_bfi, False,
                         continue_on_fit_failure=args.continue_on_fit_failure,
                         robust_hesse=args.robust_hesse,
                         fitdiag_shape_toys=args.fitdiag_shape_toys,
                         fitdiag_seed=args.fitdiag_seed)
            if failure:
                fit_failures.append(failure)
        if fit_failures:
            print("\nRemaining stages completed with FitDiagnostics failures:", file=sys.stderr)
            for failure in fit_failures:
                print(f"  {failure}", file=sys.stderr)
            return 1
        print("\nWorkflow completed successfully.")
        return 0
    except (WorkflowError, OSError, json.JSONDecodeError) as exc:
        print(f"Workflow stopped: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
