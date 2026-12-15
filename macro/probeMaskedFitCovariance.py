#!/usr/bin/env python3
"""Run isolated covariance trials for one existing BigGuy validation workspace.

Run on LPC from LLPCombine. Outputs go under POINT/covariance_trials/;
the existing workspace, datacards and production fit outputs are preserved.
"""
import argparse
import json
from pathlib import Path
import shlex
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('point_dir', type=Path)
    parser.add_argument('--manifest', type=Path,
                        default=Path('config_master/adjamp/closure_masks.json'))
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    point = args.point_dir.resolve()
    workspace = point / 'workspace_with_channel_masks.root'
    if not workspace.is_file():
        parser.error('Expected an existing workspace: ' + str(workspace))
    model = json.loads(args.manifest.read_text())['models']['BigGuy']
    targets = model['masks']['all_validation']
    cards = list(point.glob('*.txt'))
    if len(cards) != 1:
        parser.error('Expected exactly one datacard in the point directory')
    channels = sorted({r[2] for line in cards[0].read_text().splitlines()
                       if len(r := line.split()) >= 4 and r[:2] == ['shapes', '*']})
    if not set(targets).issubset(channels):
        parser.error('Mask targets are missing from the card')
    parameters = ','.join('mask_' + ch + '=' + str(int(ch in targets))
                          for ch in channels)
    trials = {
        'baseline': [],
        'strategy2': ['--cminDefaultMinimizerStrategy', '2',
                      '--cminDefaultMinimizerTolerance', '0.01'],
        'robustHesse': ['--cminDefaultMinimizerStrategy', '2',
                        '--cminDefaultMinimizerTolerance', '0.01',
                        '--robustHesse', '1'],
    }
    for label, options in trials.items():
        output = point / 'covariance_trials' / label
        if output.exists() and any(output.iterdir()):
            parser.error('Refusing to overwrite an existing trial: ' + str(output))
        command = ['combine', '-M', 'FitDiagnostics', '--saveShapes',
                   '--saveWithUncertainties', '--saveOverallShapes', '--skipSBFit',
                   '-d', str(workspace), '--setParameters', parameters,
                   '-n', '_masked_all_validation_' + label, '-v', '3', *options]
        print(label + ': ' + shlex.join(command), flush=True)
        print('  working directory: ' + str(output), flush=True)
        if args.dry_run:
            continue
        output.mkdir(parents=True)
        log = output / 'combine.log'
        with log.open('w') as stream:
            result = subprocess.run(command, cwd=output, stdout=stream,
                                    stderr=subprocess.STDOUT)
        print('  exit code: ' + str(result.returncode) + '; log: ' + str(log), flush=True)
        if result.returncode:
            return result.returncode
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
