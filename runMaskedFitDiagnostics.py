#!/usr/bin/env python3
"""Run background-only FitDiagnostics with configured validation channels masked.

The mask manifest is config_adjAmp/closure_masks.json. Each run builds
or reuses a workspace containing Combine channel-mask parameters, masks the
requested channels, and writes a distinct fitDiagnostics_masked_<mask>.root
and log next to each input card. Existing unmasked FitDiagnostics outputs are
left untouched.

Examples from the LLPCombine directory:
    python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears --model BigGuy --mask all_validation --dry-run
    python3 runMaskedFitDiagnostics.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears --model LittleGuy --mask all_validation

Optional production covariance settings: --robust-hesse. Optional ABCD
resampling diagnostic: --check-abcd-bands, or --band-check-only to leave the
production ROOT output alone. See --help for toy counts, seeds and thresholds.
Use --profile-abcd for asymmetric ABCD intervals, or --profile-abcd-only to
produce them from existing counting cards without modifying the masked fits.
"""

from __future__ import annotations

import argparse
import json
import math
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from macro.masked_fit_tools import (
    FIT_OPTIONS, ROBUST_TOLERANCE, fit_command, inspect_fit_output, run_band_check, sha256, write_json,
)
from macro.abcd_profile import DEFAULT_CL, produce_profiles


MANIFEST_DEFAULT = Path("config_adjAmp/closure_masks.json")
WORKSPACE_NAME = "workspace_with_channel_masks.root"
DEFAULT_BAND_POINT = "gogoGZ_2300_1300_1000_10"


def find_card_directories(input_dir: Path) -> List[Tuple[Path, Path]]:
    """Return (working directory, card) jobs for a card or a set of point dirs."""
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

    jobs: List[Tuple[Path, Path]] = []
    for point_dir in sorted(path for path in input_dir.iterdir() if path.is_dir()):
        cards = sorted(point_dir.glob("*.txt"))
        if not cards:
            continue
        if len(cards) != 1:
            names = ", ".join(card.name for card in cards)
            raise ValueError(
                f"Expected one datacard in {point_dir}, found {len(cards)}: {names}"
            )
        jobs.append((point_dir, cards[0]))

    if not jobs:
        raise FileNotFoundError(f"No datacards found directly under {input_dir}")
    return jobs


def card_channels(card: Path) -> set[str]:
    """Read channel labels from the standard `shapes * CHANNEL ...` card rows."""
    channels = set()
    for line in card.read_text(errors="replace").splitlines():
        fields = line.split()
        if len(fields) >= 4 and fields[:2] == ["shapes", "*"]:
            channels.add(fields[2])
    if not channels:
        raise ValueError(f"No `shapes * CHANNEL ...` rows found in {card}")
    return channels


def channel_prefix_present(prefix: str, channels: set[str]) -> bool:
    return any(channel.startswith(prefix) for channel in channels)


def load_configuration(manifest: Path, model: str, mask: str) -> Tuple[dict, List[str]]:
    try:
        data = json.loads(manifest.read_text())
    except OSError as exc:
        raise FileNotFoundError(f"Cannot read mask manifest {manifest}: {exc}") from exc
    except json.JSONDecodeError as exc:
        raise ValueError(f"Invalid JSON in mask manifest {manifest}: {exc}") from exc

    models = data.get("models", {})
    if model not in models:
        raise ValueError(f"Model {model!r} is not defined in {manifest}")
    model_config = models[model]
    masks = model_config.get("masks", {})
    if mask not in masks:
        available = ", ".join(sorted(masks))
        raise ValueError(f"Unknown mask {mask!r} for {model}; choose from: {available}")

    channels = masks[mask]
    if not isinstance(channels, list) or not channels or not all(
        isinstance(channel, str) for channel in channels
    ):
        raise ValueError(f"Mask {model}/{mask} must be a non-empty list of channel names")
    if len(channels) != len(set(channels)):
        raise ValueError(f"Mask {model}/{mask} contains duplicate channels")
    return model_config, channels


def validate_card(
    card: Path, channels: set[str], targets: Sequence[str], model_config: dict
) -> None:
    missing_targets = sorted(set(targets) - channels)
    if missing_targets:
        raise ValueError(
            f"{card}: mask channels missing from card: {', '.join(missing_targets)}"
        )

    missing_anchors = sorted(set(model_config.get("anchors_kept", [])) - channels)
    if missing_anchors:
        raise ValueError(
            f"{card}: configured normalization anchors missing from card: "
            f"{', '.join(missing_anchors)}"
        )

    absent_controls = [
        prefix
        for prefix in model_config.get("controls_kept", [])
        if not channel_prefix_present(prefix, channels)
    ]
    if absent_controls:
        raise ValueError(
            f"{card}: configured control channels missing from card: "
            f"{', '.join(absent_controls)}"
        )


def run_logged(command: Sequence[str], cwd: Path, log_path: Path) -> int:
    with log_path.open("w") as log_file:
        result = subprocess.run(
            list(command),
            cwd=cwd,
            stdout=log_file,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return result.returncode


def tail(path: Path, nlines: int = 20) -> str:
    try:
        return "".join(path.read_text(errors="replace").splitlines(keepends=True)[-nlines:])
    except OSError:
        return "(could not read the log)\n"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Run masked background-only FitDiagnostics for validation closure."
    )
    parser.add_argument(
        "datacard_dir",
        type=Path,
        help="validation datacard set, or one signal-point directory containing a .txt card",
    )
    parser.add_argument("--model", required=True, choices=("BigGuy", "LittleGuy"))
    parser.add_argument("--mask", required=True, help="mask name from the manifest")
    parser.add_argument(
        "--manifest", type=Path, default=MANIFEST_DEFAULT,
        help=f"JSON mask manifest (default: {MANIFEST_DEFAULT})",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="print commands without creating or running outputs"
    )
    parser.add_argument(
        "--force", action="store_true",
        help="rebuild the masked workspace and rerun even when masked output exists",
    )
    parser.add_argument(
        "--robust-hesse", action="store_true",
        help="opt into strategy 2 and --robustHesse 1",
    )
    parser.add_argument(
        "--minimizer-tolerance", type=float,
        help=f"override Combine minimizer tolerance (default with --robust-hesse: {ROBUST_TOLERANCE})",
    )
    parser.add_argument(
        "--num-toys-for-shapes", type=int,
        help="covariance resampling draws for production bands (Combine default: 200)",
    )
    parser.add_argument("--seed", type=int, help="production Combine seed (default: 123456)")
    parser.add_argument(
        "--check-abcd-bands", action="store_true",
        help="also check ABCD band stability at multiple resampling counts/seeds for one point",
    )
    parser.add_argument(
        "--band-check-only", action="store_true",
        help="run the ABCD stability check without replacing any production FitDiagnostics output",
    )
    parser.add_argument(
        "--band-check-point", default=DEFAULT_BAND_POINT,
        help=f"representative point when given a whole card set (default: {DEFAULT_BAND_POINT})",
    )
    parser.add_argument("--band-toys", nargs='+', type=int, default=[2000, 10000],
                        help="at least two distinct positive resampling counts (default: 2000 10000)")
    parser.add_argument("--band-seeds", nargs='+', type=int, default=[12345, 23456, 34567],
                        help="at least two distinct positive seeds (default: 12345 23456 34567)")
    parser.add_argument("--band-relative-tolerance", type=float, default=0.10,
                        help="maximum seed spread/median-error change for a stable diagnostic (default: 0.10)")
    parser.add_argument("--band-central-tolerance", type=float, default=1e-4,
                        help="maximum relative central-prediction spread (default: 1e-4)")
    parser.add_argument('--profile-abcd', action='store_true',
                        help='also produce asymmetric total-ABCD profile intervals for one point')
    parser.add_argument('--profile-abcd-only', action='store_true',
                        help='profile the validated masked ABCD likelihood without rerunning FitDiagnostics')
    parser.add_argument('--profile-point', default=DEFAULT_BAND_POINT,
                        help='profile representative when given a whole card set')
    parser.add_argument('--profile-channels', nargs='+',
                        help='ABCD targets to profile (default: all delayed-photon ABCD targets)')
    parser.add_argument('--profile-cl', type=float, default=DEFAULT_CL,
                        help='profile confidence level (default: 0.682689492, DeltaNLL=0.5)')
    args = parser.parse_args(argv)
    args.check_abcd_bands = args.check_abcd_bands or args.band_check_only
    args.profile_abcd = args.profile_abcd or args.profile_abcd_only
    diagnostics_only = args.band_check_only or args.profile_abcd_only
    if not 0 < args.profile_cl < 1:
        parser.error('--profile-cl must be between zero and one')
    if args.num_toys_for_shapes is not None and args.num_toys_for_shapes <= 0:
        parser.error('--num-toys-for-shapes must be positive')
    if args.minimizer_tolerance is not None and (
            not math.isfinite(args.minimizer_tolerance) or args.minimizer_tolerance <= 0):
        parser.error('--minimizer-tolerance must be finite and positive')
    if args.seed is not None and args.seed <= 0:
        parser.error('--seed must be positive')
    if args.check_abcd_bands:
        if len(set(args.band_toys)) < 2 or len(args.band_toys) != len(set(args.band_toys)) or min(args.band_toys) <= 0:
            parser.error('--band-toys needs at least two distinct positive counts')
        if len(set(args.band_seeds)) < 2 or len(args.band_seeds) != len(set(args.band_seeds)) or min(args.band_seeds) <= 0:
            parser.error('--band-seeds needs at least two distinct positive seeds')
        if not 0 < args.band_relative_tolerance < 1 or not 0 < args.band_central_tolerance < 1:
            parser.error('band tolerances must be finite numbers between 0 and 1')

    manifest = args.manifest.expanduser().resolve()
    input_dir = args.datacard_dir.expanduser().resolve()
    try:
        model_config, targets = load_configuration(manifest, args.model, args.mask)
        jobs = find_card_directories(input_dir)
        band_point = None
        profile_point = None
        abcd_targets = model_config.get('masks', {}).get('delayed_photon_abcd', [])
        profile_channels = args.profile_channels or abcd_targets
        if args.profile_channels and not args.profile_abcd:
            raise ValueError('--profile-channels requires --profile-abcd or --profile-abcd-only')
        if args.profile_abcd:
            if (not abcd_targets or not set(abcd_targets).issubset(targets)
                    or not set(profile_channels).issubset(abcd_targets)
                    or len(profile_channels) != len(set(profile_channels))):
                raise ValueError('Profiles require distinct ABCD targets and every ABCD target masked')
            candidates = jobs if len(jobs) == 1 else [job for job in jobs if job[0].name == args.profile_point]
            if len(candidates) != 1:
                raise ValueError(f'Profile point not found: {args.profile_point}; provide a point directory or --profile-point')
            profile_point = candidates[0][0]
        if args.check_abcd_bands:
            if not abcd_targets or not set(abcd_targets).issubset(targets):
                raise ValueError('ABCD checks require all ABCD targets to be masked; use all_validation or delayed_photon_abcd')
            candidates = jobs if len(jobs) == 1 else [job for job in jobs if job[0].name == args.band_check_point]
            if len(candidates) != 1:
                raise ValueError(f'Band-check point not found: {args.band_check_point}; provide a point directory or --band-check-point')
            band_point = candidates[0][0]
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    print(f"Model: {args.model}; mask: {args.mask}; target channels: {len(targets)}")
    print(f"Found {len(jobs)} datacard(s) under {input_dir}")
    print(f"Mask manifest: {manifest}")
    if args.robust_hesse:
        tolerance = args.minimizer_tolerance or ROBUST_TOLERANCE
        print(f'Robust Hesse enabled: strategy 2; tolerance {tolerance:g}; no covariance-warning override')
    if band_point:
        print(f'ABCD band check: {band_point.name}; counts {args.band_toys}; seeds {args.band_seeds}')
    if profile_point:
        print(f'Asymmetric ABCD profiles: {profile_point.name}; confidence {args.profile_cl:.6g}; targets stay masked')

    completed = 0
    skipped = 0
    failures: List[Tuple[Path, Path, Optional[int], str]] = []

    def profile_card(card_dir, card):
        try:
            produce_profiles(card, manifest, args.model, args.mask, targets,
                             profile_channels, args.profile_cl, args.force, args.dry_run)
        except (OSError, ValueError, RuntimeError) as exc:
            failures.append((card_dir, card, None, f'ABCD profile failed: {exc}'))
            print(f'  FAILED ABCD profile: {exc}')

    for card_dir, card in jobs:
        do_band_check = card_dir == band_point
        do_profile = card_dir == profile_point
        if diagnostics_only and not do_band_check and not do_profile:
            continue

        try:
            channels = card_channels(card)
            validate_card(card, channels, targets, model_config)
        except (OSError, ValueError) as exc:
            failures.append((card_dir, card, None, str(exc)))
            print(f"FAILED validation for {card_dir.name}: {exc}")
            continue

        if diagnostics_only and do_profile and not do_band_check:
            # The validated factorized likelihood is read from the card. No target
            # observation enters it, and no workspace/production fit is modified.
            profile_card(card_dir, card)
            continue

        output_stem = f"fitDiagnostics_masked_{args.mask}"
        output = card_dir / f"{output_stem}.root"
        fit_log = card_dir / f"{output_stem}.log"
        workspace = card_dir / WORKSPACE_NAME
        workspace_log = card_dir / "text2workspace_channel_masks.log"
        settings_file = card_dir / f"{output_stem}.settings.json"
        settings = {
            'model': args.model, 'mask': args.mask, 'robust_hesse': args.robust_hesse,
            'num_toys_for_shapes': args.num_toys_for_shapes or 200,
            'seed': args.seed if args.seed is not None else 123456,
            'card_sha256': sha256(card), 'manifest_sha256': sha256(manifest),
        }
        if args.minimizer_tolerance is not None:
            settings['minimizer_tolerance'] = args.minimizer_tolerance
        check_quality = (args.robust_hesse or args.minimizer_tolerance is not None
                         or args.num_toys_for_shapes is not None or args.seed is not None)
        skip_production = not diagnostics_only and output.exists() and not args.force

        if skip_production:
            print(f"Skipping {card_dir.name}: {output.name} already exists (use --force to rerun)")
            skipped += 1
            if check_quality and not args.dry_run:
                try:
                    saved_settings = json.loads(settings_file.read_text())
                    if saved_settings.get('settings') != settings:
                        raise ValueError('existing fit settings differ or are unrecorded; use --force for the requested options')
                    inspection = inspect_fit_output(output, targets, fit_log, args.robust_hesse)
                    if not inspection['quality_ok']:
                        raise ValueError('; '.join(inspection['issues']))
                except (OSError, ValueError, RuntimeError, ImportError) as exc:
                    failures.append((card_dir, fit_log, None, str(exc)))
                    print(f'  FAILED existing-output verification: {exc}')
            if do_profile and not do_band_check:
                profile_card(card_dir, card)
            if not do_band_check:
                continue

        need_workspace = (
            args.force
            or not workspace.is_file()
            or workspace.stat().st_mtime < card.stat().st_mtime
        )
        workspace_command = [
            "text2workspace.py", card.name,
            "--channel-masks",
            "-o", workspace.name,
        ]
        combine_command = fit_command(workspace.name, channels, targets, f'_masked_{args.mask}',
                                      args.robust_hesse, args.num_toys_for_shapes, args.seed,
                                      minimizer_tolerance=args.minimizer_tolerance)

        print(f"Processing masked background fit for {card_dir.name}")
        if args.dry_run:
            if need_workspace:
                print(f"  (cd {card_dir} && {' '.join(workspace_command)})")
            else:
                print(f"  (reuse {workspace})")
            if not diagnostics_only and not skip_production:
                print(f"  (cd {card_dir} && {shlex.join(combine_command)})")
            if do_band_check:
                run_band_check(card, workspace, channels, targets, abcd_targets, args.mask,
                               args.robust_hesse, args.band_toys, args.band_seeds,
                               args.band_relative_tolerance, args.band_central_tolerance,
                               run_logged, force=args.force, dry_run=True,
                               minimizer_tolerance=args.minimizer_tolerance)
            if do_profile:
                profile_card(card_dir, card)
            continue

        if need_workspace:
            try:
                rc = run_logged(workspace_command, card_dir, workspace_log)
            except OSError as exc:
                failures.append((card_dir, workspace_log, None, f"could not launch text2workspace.py: {exc}"))
                print(f"  FAILED to launch text2workspace.py: {exc}")
                continue
            if rc != 0 or not workspace.is_file():
                failures.append((card_dir, workspace_log, rc, "masked workspace creation failed"))
                print(f"  FAILED to create {workspace.name}; see {workspace_log}")
                continue

        if not diagnostics_only and not skip_production:
            try:
                rc = run_logged(combine_command, card_dir, fit_log)
                if rc != 0 or not output.is_file():
                    raise ValueError(f'Combine exit {rc}; expected {output.name}')
                inspection = inspect_fit_output(output, targets, fit_log, args.robust_hesse) if check_quality else None
                write_json(settings_file, {'settings': settings, 'command': combine_command,
                                           'inspection': inspection})
                if inspection is not None and not inspection['quality_ok']:
                    raise ValueError('; '.join(inspection['issues']))
                completed += 1
                print(f"  Wrote {output}")
            except (OSError, ValueError, RuntimeError, ImportError) as exc:
                failures.append((card_dir, fit_log, None, str(exc)))
                print(f'  FAILED: {exc}; see {fit_log}')
        if do_band_check:
            report = run_band_check(card, workspace, channels, targets, abcd_targets, args.mask,
                                    args.robust_hesse, args.band_toys, args.band_seeds,
                                    args.band_relative_tolerance, args.band_central_tolerance,
                                    run_logged, force=args.force,
                                    minimizer_tolerance=args.minimizer_tolerance)
            if report['status'] != 'stable_with_tested_samples':
                summary = card_dir / f'band_stability_{args.mask}' / 'band_stability_summary.md'
                failures.append((card_dir, summary, None, f"ABCD band check: {report['status']}"))
        if do_profile:
            profile_card(card_dir, card)

    if args.dry_run:
        print(f"Dry run complete: {len(jobs)} card(s) inspected; no outputs were created")
        return 1 if failures else 0

    print(f"Masked FitDiagnostics complete: {completed} ran, {skipped} skipped, {len(failures)} failed")
    for card_dir, log, code, reason in failures:
        print(f"\n{card_dir.name}: {reason}" + (f" (exit {code})" if code is not None else ""))
        if log.suffix == ".log":
            print(f"Log: {log}")
            print(tail(log), end="")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
