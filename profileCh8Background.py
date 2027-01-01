#!/usr/bin/env python3
"""Profile the four BigGuy FullRegions delayed-photon yields at fixed r=0."""
import argparse
import math
from pathlib import Path

from scipy.optimize import brentq, minimize_scalar

from macro.abcd_profile import _rows, extract_model, poisson_delta, profile_prompt
from macro.masked_fit_tools import sha256, write_json
from runFitDiagnostics import find_card_directories, inspect_diagnostics

TARGETS = tuple('Ch8SRgeq1PhoNotBHLateTightIso' + suffix for suffix in ('00', '10', '01', '11'))


def best_prompt(model, halo, observed):
    """Solve the control score equations jointly with the Asimov target count."""
    c, b, a = (control.count for control in model.controls)

    def prompt(eta):
        return model.prompt_coefficient * (c - eta) * (b - eta) / (a + eta)

    def score(eta):
        q = prompt(eta)
        return q * (1 - observed / (q + halo)) - eta

    eta = brentq(score, -a + 1e-9, min(c, b) - 1e-9)
    return prompt(eta)


def intervals(card, background):
    rows = _rows(card)
    obs = next(row[1:] for row in rows if row[0] == 'observation')
    bins = next(row[1:] for row in rows if row[0] == 'bin' and len(row) == len(obs) + 1)
    counts = dict(zip(bins, map(float, obs)))
    # Extract the isolated control blocks first. The likelihood below restores
    # all four target observations and profiles their common halo nuisance.
    models = {key: extract_model(card, key, TARGETS) for key in TARGETS}
    if any(set(m.bh_nuisances) != {'TF_Ch8SRgeq1PhoNotBHLateTightIso'} for m in models.values()):
        raise ValueError('Expected one common Ch8 beam-halo transfer nuisance')
    if len({c.channel for m in models.values() for c in m.controls}) != 12:
        raise ValueError('Expected independent ABCD controls')
    for key, model in models.items():
        # BF truncates each process separately before summing the Asimov count.
        expected = int(model.central - model.bh_nominal) + int(model.bh_nominal)
        if counts[key] != expected or counts[key] <= 0:
            raise ValueError(f'{key}: expected a positive, truncated background Asimov count')

    def likelihood(theta, target=None, prediction=None):
        value = 0.5 * theta**2
        for key, model in models.items():
            halo = model.bh_nominal * math.exp(model.bh_log_sigma * theta)
            q = prediction - halo if key == target else best_prompt(model, halo, counts[key])
            if q <= 0:
                return math.inf
            value += profile_prompt(model, q)[0] + poisson_delta(counts[key], q + halo, counts[key])
        return value

    def minimize_theta(target=None, prediction=None):
        opt = minimize_scalar(likelihood, args=(target, prediction), bounds=(-5, 5),
                              method='bounded', options={'xatol': 1e-9})
        if not opt.success or not math.isfinite(opt.fun) or abs(opt.x) > 4.99:
            raise ValueError('Could not profile the common halo nuisance')
        return opt

    best = minimize_theta()
    result = {}
    for key, model in models.items():
        halo = model.bh_nominal * math.exp(model.bh_log_sigma * best.x)
        center = best_prompt(model, halo, counts[key]) + halo
        if not math.isclose(center, background['targets'][key]['value'], rel_tol=1e-4):
            raise ValueError(f'{key}: profile minimum disagrees with fit_b')

        def delta(y):
            return minimize_theta(key, y).fun - best.fun

        if abs(delta(center)) > 1e-7:
            raise ValueError(f'{key}: inconsistent likelihood minimum')
        lower = brentq(lambda y: delta(y) - 0.5, center / 4, center)
        upper = brentq(lambda y: delta(y) - 0.5, center, 4 * center)
        if any(abs(delta(x) - 0.5) > 1e-6 for x in (lower, upper)):
            raise ValueError(f'{key}: inaccurate profile endpoints')
        result[key] = dict(prediction=center, lower=lower, upper=upper, asimov=counts[key])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('point', type=Path, help='BigGuy FullRegions signal-point card directory')
    args = parser.parse_args()
    jobs = find_card_directories(args.point)
    if len(jobs) != 1:
        parser.error('Choose one signal-point directory')
    folder, card = jobs[0]
    root = folder / 'fitDiagnostics_yield.root'
    checks = inspect_diagnostics(root, card, root.with_suffix('.log'), True)
    background = checks['fits']['fit_b']
    if not background['quality_ok']:
        raise ValueError(f"Background fit failed: {background['issues']}")
    report = dict(schema='llpcombine-ch8-fullregions-profile-v1', fit='fit_b', r=0,
                  delta_nll=0.5, card_sha256=sha256(card), root_sha256=sha256(root),
                  intervals=intervals(card, background))
    output = folder / 'ch8_profile_intervals.json'
    write_json(output, report)
    for key, interval in report['intervals'].items():
        print(f"{key}: {interval['prediction']:.4f} [{interval['lower']:.4f}, {interval['upper']:.4f}]")
    print(f"Wrote {output}")


if __name__ == '__main__':
    main()
