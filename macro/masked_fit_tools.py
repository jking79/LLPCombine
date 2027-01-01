"""Shared FitDiagnostics covariance checks and masked-band resampling stability.

ROOT/NumPy are imported only when inspecting a completed fit. Dry runs need
only the Python standard library. All stability outputs are separate from the
production FitDiagnostics file.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shlex
from statistics import median


BASE_FIT_OPTIONS = (
    '-M', 'FitDiagnostics', '--saveShapes', '--saveWithUncertainties',
    '--saveOverallShapes',
)
FIT_OPTIONS = (*BASE_FIT_OPTIONS, '--skipSBFit')
ROBUST_TOLERANCE = 0.01


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def covariance_options(robust_hesse=False, shape_toys=None, seed=None, *, minimizer_tolerance=None):
    options = []
    if robust_hesse:
        options.extend(['--cminDefaultMinimizerStrategy', '2'])
        if minimizer_tolerance is None:
            minimizer_tolerance = ROBUST_TOLERANCE
    if minimizer_tolerance is not None:
        options.extend(['--cminDefaultMinimizerTolerance', str(minimizer_tolerance)])
    if robust_hesse:
        options.extend(['--robustHesse', '1'])
        options.extend(['-v', '1'])  # retain covariance/drop diagnostics in the log
    if shape_toys is not None:
        options.extend(['--numToysForShapes', str(shape_toys)])
    if seed is not None:
        options.extend(['-s', str(seed)])
    return options


def fit_command(workspace, channels, targets, name, robust_hesse=False,
                shape_toys=None, seed=None, *, minimizer_tolerance=None):
    target_set = set(targets)
    parameters = ','.join(f'mask_{ch}={int(ch in target_set)}' for ch in sorted(channels))
    return ['combine', *FIT_OPTIONS, '-d', str(workspace),
            '--setParameters', parameters, '-n', name,
            *covariance_options(robust_hesse, shape_toys, seed, minimizer_tolerance=minimizer_tolerance)]


def dropped_parameter_messages(log, fit_kind):
    """Combine prints each fit's status after its Hessian diagnostics."""
    pending = []
    by_fit = {}
    for line in log.splitlines():
        if re.search(r'\bdropp(?:ed|ing)\b', line, re.I):
            pending.append(line)
        status = re.match(r'\s*Fit (B-only|S\+B),\s*status\s*=', line, re.I)
        if status:
            kind = 'fit_b' if status.group(1).lower() == 'b-only' else 'fit_s'
            by_fit.setdefault(kind, []).extend(pending)
            pending = []
    # Keep the conservative check for older logs without fit status markers.
    return by_fit.get(fit_kind, []) + pending


def inspect_fit_output(path, targets, log_path, robust_hesse=False, *,
                       fit_kind='fit_b', require_masks=True, allow_zero_errors=False):
    """Validate saved covariance and target errors, including externally supplied Hesse.

    This checks numerical quality, not statistical coverage or completeness of
    the likelihood's uncertainty model.
    """
    import numpy as np
    import ROOT

    issues = []
    if fit_kind not in ('fit_b', 'fit_s'):
        raise ValueError(f'Unsupported FitDiagnostics result: {fit_kind}')
    shape_folder = 'shapes_fit_b' if fit_kind == 'fit_b' else 'shapes_fit_s'
    result = {'quality_ok': False, 'issues': issues, 'parameters': {}, 'targets': {},
              'fit_kind': fit_kind, 'shape_folder': shape_folder}
    log = Path(log_path).read_text(errors='replace')
    dropped = dropped_parameter_messages(log, fit_kind)
    result['dropped_parameter_messages'] = dropped
    if dropped:
        issues.append('parameters were dropped from the Hessian')
    label = 'b-only' if fit_kind == 'fit_b' else 's+b'
    warnings = [line for line in log.splitlines()
                if 'Unable to determine uncertainties' in line
                and (label in line or ('b-only' not in line and 's+b' not in line))]
    if warnings:
        issues.append('Combine reported unreliable covariance/disabled uncertainty saving')
    masks = {name: float(value) for name, value in re.findall(
        r'Set Default Value of Parameter (mask_\S+) To : (\S+)', log)}
    masked = {name[5:] for name, value in masks.items() if value == 1}
    if require_masks and (not masks or masked != set(targets)):
        issues.append('logged channel-mask assignments do not match the requested holdout')
    if not require_masks and masked:
        issues.append('unmasked FitDiagnostics log unexpectedly contains active channel masks')
    result['masked_channels'] = sorted(name[5:] for name, value in masks.items() if value == 1)
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise ValueError(f'Cannot open fit output: {path}')
    try:
        fit = root_file.Get(fit_kind)
        if not fit:
            raise ValueError(f'Missing {fit_kind} in {path}')
        result.update(status=int(fit.status()), covQual=int(fit.covQual()),
                      edm=float(fit.edm()), invalid_nll=int(fit.numInvalidNLL()))
        if fit.status() != 0:
            issues.append(f'fit status is {fit.status()}, expected 0')
        if not math.isfinite(fit.edm()):
            issues.append('estimated distance to minimum is nonfinite')
        if fit.covQual() != 3 and not (robust_hesse and fit.covQual() == -1):
            issues.append(f'covariance quality {fit.covQual()} is not acceptable for these settings')
        pars = list(fit.floatParsFinal())
        names = [par.GetName() for par in pars]
        if set(names) != {par.GetName() for par in fit.floatParsInit()}:
            issues.append('initial and final floating-parameter sets differ')
        matrix = fit.covarianceMatrix()
        covariance = np.array([[matrix[i][j] for j in range(len(pars))]
                               for i in range(len(pars))])
        if not pars or not np.isfinite(covariance).all() or np.any(np.diag(covariance) <= 0):
            issues.append('covariance has missing/nonfinite entries or nonpositive variances')
        else:
            sigma = np.sqrt(np.diag(covariance))
            correlation = covariance / np.outer(sigma, sigma)
            smallest = float(np.linalg.eigvalsh(correlation)[0])
            result['minimum_correlation_eigenvalue'] = smallest
            if smallest <= 0:
                issues.append('covariance is not positive definite')
        for par in pars:
            value, error = float(par.getVal()), float(par.getError())
            result['parameters'][par.GetName()] = {'value': value, 'error': error}
            if not math.isfinite(value) or not math.isfinite(error) or error <= 0:
                issues.append(f'nonfinite value or nonpositive parameter error: {par.GetName()}')
        for channel in targets:
            hist = root_file.Get(f'{shape_folder}/{channel}/total_background')
            if not hist or hist.GetNbinsX() != 1:
                issues.append(f'missing single-bin background shape: {channel}')
                continue
            value, error = float(hist.GetBinContent(1)), float(hist.GetBinError(1))
            entry = {'value': value, 'error': error}
            for component in ['bkg', 'bkgprompt']:
                shape = root_file.Get(f'{shape_folder}/{channel}/{component}')
                if shape:
                    entry[component] = {'value': float(shape.GetBinContent(1)),
                                        'error': float(shape.GetBinError(1))}
            result['targets'][channel] = entry
            if (not math.isfinite(value) or value < 0 or not math.isfinite(error)
                    or error < 0 or (error == 0 and not allow_zero_errors)):
                issues.append(f'nonfinite/negative prediction or missing uncertainty: {channel}')
        if allow_zero_errors and targets and not any(
                entry['error'] > 0 for entry in result['targets'].values()):
            issues.append('all checked background prediction errors are zero')
    finally:
        root_file.Close()
    result['quality_ok'] = not issues
    return result


def _spread(values):
    middle = median(values)
    return (max(values) - min(values)) / middle if middle > 0 else float('inf')


def assess_band_stability(trials, channels, toy_counts, seeds,
                          relative_tolerance=0.10, central_tolerance=1e-4):
    """Compare seed spread and changes of median errors as toy count increases."""
    levels = sorted(toy_counts)
    expected = {(count, seed) for count in levels for seed in seeds}
    valid = [trial for trial in trials if trial.get('inspection', {}).get('quality_ok')]
    actual = {(trial['shape_toys'], trial['seed']) for trial in valid}
    issues = []
    if len(trials) != len(expected) or actual != expected or len(valid) != len(trials):
        issues.append('the requested toy-count/seed grid has missing or invalid fits')
    parameter_sets = [set(trial['inspection']['parameters']) for trial in valid]
    if parameter_sets and any(names != parameter_sets[0] for names in parameter_sets):
        issues.append('floating-parameter sets differ between trials')
    summary = {
        'status': 'incomplete_or_invalid' if issues else 'pending', 'issues': issues,
        'relative_error_spread_tolerance': relative_tolerance,
        'relative_central_spread_tolerance': central_tolerance,
        'shape_toy_counts': levels, 'seeds': list(seeds), 'channels': {},
        'statistical_coverage_validated': False,
        'interpretation': 'Sampling-stability diagnostic for covariance-derived symmetric errors; '
                          'it does not validate Gaussian coverage or add missing model uncertainties.',
    }
    if issues:
        return summary
    for channel in channels:
        groups = {count: [trial['inspection']['targets'][channel] for trial in valid
                           if trial['shape_toys'] == count] for count in levels}
        by_level = {str(count): {
            'median_error': median(row['error'] for row in rows),
            'minimum_error': min(row['error'] for row in rows),
            'maximum_error': max(row['error'] for row in rows),
            'relative_seed_spread': _spread([row['error'] for row in rows]),
        } for count, rows in groups.items()}
        medians = [by_level[str(count)]['median_error'] for count in levels]
        changes = [abs(b - a) / b for a, b in zip(medians, medians[1:])]
        centrals = [row['value'] for rows in groups.values() for row in rows]
        central_spread = (max(centrals) - min(centrals)) / max(abs(median(centrals)), 1e-12)
        largest = by_level[str(levels[-1])]
        stable = (largest['relative_seed_spread'] <= relative_tolerance
                  and max(changes, default=0) <= relative_tolerance
                  and central_spread <= central_tolerance)
        central = median(centrals)
        summary['channels'][channel] = {
            'status': 'stable_with_tested_samples' if stable else 'unstable',
            'central_prediction': central, 'relative_central_spread': central_spread,
            'by_toy_count': by_level, 'relative_median_error_changes': changes,
            'largest_toy_count_median_error': largest['median_error'],
            'error_exceeds_prediction': largest['median_error'] > central,
        }
    summary['status'] = ('stable_with_tested_samples' if all(
        row['status'] == 'stable_with_tested_samples' for row in summary['channels'].values())
        else 'unstable')
    return summary


def _clean_json(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: _clean_json(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_clean_json(item) for item in value]
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(_clean_json(value), indent=2, allow_nan=False) + '\n')


def write_band_report(directory, report):
    write_json(directory / 'band_stability_summary.json', report)
    with (directory / 'band_stability_summary.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['channel', 'status', 'central_prediction', 'shape_toys',
                         'median_error', 'minimum_error', 'maximum_error', 'relative_seed_spread',
                         'maximum_relative_median_error_change', 'error_exceeds_prediction'])
        for channel, item in report['channels'].items():
            for count, level in item['by_toy_count'].items():
                writer.writerow([channel, item['status'], item['central_prediction'], count,
                                 level['median_error'], level['minimum_error'],
                                 level['maximum_error'], level['relative_seed_spread'],
                                 max(item['relative_median_error_changes'], default=0),
                                 item['error_exceeds_prediction']])
    with (directory / 'band_stability_trials.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['shape_toys', 'seed', 'fit_quality_ok', 'target', 'prediction', 'error'])
        for trial in report['trials']:
            for channel in report['checked_abcd_targets']:
                row = trial.get('inspection', {}).get('targets', {}).get(channel, {})
                writer.writerow([trial['shape_toys'], trial['seed'],
                                 trial.get('inspection', {}).get('quality_ok', False), channel,
                                 row.get('value'), row.get('error')])
    lines = ['# ABCD band resampling check', '', f"Assessment: **{report['status']}**", '',
             report['interpretation'], '',
             f"Seeds: {report['seeds']}; resampling counts: {report['shape_toy_counts']}.",
             f"Error spread/median-change tolerance: {report['relative_error_spread_tolerance']:.1%}.", '',
             '| Target | Assessment | Prediction | Median error at largest count | Seed spread | Median-error change | Error > prediction |',
             '|---|---|---:|---:|---:|---:|---|']
    for channel, item in report['channels'].items():
        spread = item['by_toy_count'][str(max(report['shape_toy_counts']))]['relative_seed_spread']
        lines.append(f"| {channel} | {item['status']} | {item['central_prediction']:.6g} | "
                     f"{item['largest_toy_count_median_error']:.6g} | {spread:.1%} | "
                     f"{max(item['relative_median_error_changes'], default=0):.1%} | "
                     f"{'review' if item['error_exceeds_prediction'] else 'no'} |")
    for issue in report['issues']:
        lines.extend(['', '- ' + issue])
    for trial in report['trials']:
        for issue in trial.get('inspection', {}).get('issues', []):
            lines.extend(['', f"- {trial['shape_toys']} draws, seed {trial['seed']}: {issue}"])
    lines.extend(['', 'Large/nonlinear sparse-bin errors still need a coverage review, even if this '
                  'sampling check is stable. These are covariance resampling draws, not GoF toys.', ''])
    (directory / 'band_stability_summary.md').write_text('\n'.join(lines))


def run_band_check(card, workspace, channels, targets, abcd_targets, mask, robust_hesse,
                   toy_counts, seeds, relative_tolerance, central_tolerance,
                   run_logged, force=False, dry_run=False, *, minimizer_tolerance=None):
    directory = card.parent / f'band_stability_{mask}'
    provenance = {} if dry_run else {'card_sha256': sha256(card), 'workspace_sha256': sha256(workspace)}
    trials = []
    for count in sorted(toy_counts):
        for seed in seeds:
            workdir = directory / f'toys_{count}' / f'seed_{seed}'
            name = f'_masked_{mask}_bands_t{count}_s{seed}'
            output = workdir / f'fitDiagnostics{name}.root'
            log = workdir / 'combine.log'
            command = fit_command(workspace.resolve(), channels, targets, name,
                                  robust_hesse, count, seed, minimizer_tolerance=minimizer_tolerance)
            print(f'  Band check: {count} resampling draws, seed {seed}', flush=True)
            if dry_run:
                print(f'    (cd {workdir} && {shlex.join(command)})')
                continue
            metadata = dict(provenance, command=command)
            settings_file = workdir / 'settings.json'
            trial = {'shape_toys': count, 'seed': seed, 'output': str(output),
                     'log': str(log), 'inspection': {'quality_ok': False, 'issues': []}}
            trials.append(trial)
            try:
                reuse = False
                if workdir.exists() and any(workdir.iterdir()) and not force:
                    if settings_file.is_file() and output.is_file() and log.is_file():
                        reuse = json.loads(settings_file.read_text()) == metadata
                    if not reuse:
                        raise ValueError(f'Existing band trial has missing/stale provenance: {workdir}; use --force')
                if not reuse:
                    workdir.mkdir(parents=True, exist_ok=True)
                    write_json(settings_file, metadata)
                    code = run_logged(command, workdir, log)
                    if code != 0 or not output.is_file():
                        raise ValueError(f'Combine exit {code}; expected output: {output}')
                else:
                    print(f'    Reusing matching trial: {output}')
                inspection = inspect_fit_output(output, targets, log, robust_hesse)
                # Inspect every held-out target, then compare only the ABCD targets.
                trial['inspection'] = inspection
            except (OSError, ValueError, RuntimeError, ImportError) as exc:
                trial['inspection']['issues'].append(str(exc))
                print(f'    FAILED: {exc}', flush=True)
    if dry_run:
        return None
    report = assess_band_stability(trials, abcd_targets, toy_counts, seeds,
                                   relative_tolerance, central_tolerance)
    report.update(schema='llpcombine-masked-abcd-band-stability-v1',
                  card=str(card), workspace=str(workspace), mask=mask,
                  robust_hesse=robust_hesse, provenance=provenance, trials=trials,
                  checked_abcd_targets=list(abcd_targets))
    write_band_report(directory, report)
    print(f"  ABCD band assessment: {report['status']}; report: {directory / 'band_stability_summary.md'}")
    return report
