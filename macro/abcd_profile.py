"""Asymmetric profiles of factorized, masked ABCD counting predictions.

The supported block is three independent Poisson control means, a ratio
C*B/A, and a fixed or independently log-normal-constrained BH contribution.
Factorization is proved from the datacard before profiling; target observations
are never used. Unsupported couplings fail rather than silently approximating
the full likelihood. No Gaussian covariance draws or new priors are used.
"""
from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import NormalDist


DEFAULT_CL = 0.6826894921370859


class UnsupportedProfileModel(ValueError):
    pass


@dataclass
class Control:
    parameter: str
    channel: str
    count: float
    coefficient: float
    lower: float
    upper: float

    @property
    def mle(self):
        return min(self.upper, max(self.lower, self.count))


@dataclass
class ABCDModel:
    target: str
    prompt_process: str
    controls: list[Control]  # C, B, A in the datacard's ratio expression
    prompt_coefficient: float
    bh_process: str
    bh_nominal: float
    bh_nuisances: dict

    @property
    def bh_log_sigma(self):
        return math.sqrt(sum(k*k for k in self.bh_nuisances.values()))

    @property
    def central(self):
        c, b, a = [item.mle for item in self.controls]
        return self.prompt_coefficient * c * b / a + self.bh_nominal

    @property
    def prompt_range(self):
        c, b, a = self.controls
        return (self.prompt_coefficient*c.lower*b.lower/a.upper,
                self.prompt_coefficient*c.upper*b.upper/a.lower)


def _rows(card):
    return [line.split('#', 1)[0].split() for line in Path(card).read_text().splitlines()
            if line.split('#', 1)[0].strip()]


def extract_model(card, target, masked_channels):
    """Reject any retained-likelihood coupling omitted by the factorized profile."""
    masked = set(masked_channels)
    if target not in masked:
        raise UnsupportedProfileModel(f'{target}: target is not masked')
    rows = _rows(card)
    if any(row[0] == 'shapes' and (len(row) != 4 or row[3] != 'FAKE') for row in rows):
        raise UnsupportedProfileModel('Profiles require counting channels (shapes ... FAKE), not shape templates')
    observations = next(row[1:] for row in rows if row[0] == 'observation')
    obs_bins = next(row[1:] for row in rows if row[0] == 'bin' and len(row) == len(observations)+1)
    counts = dict(zip(obs_bins, map(float, observations)))
    rates = list(map(float, next(row[1:] for row in rows if row[0] == 'rate')))
    bins = next(row[1:] for row in rows if row[0] == 'bin' and len(row) == len(rates)+1)
    procs = next(row[1:] for row in rows if row[0] == 'process' and not row[1].lstrip('-').isdigit())
    ids = list(map(int, next(row[1:] for row in rows if row[0] == 'process' and row[1].lstrip('-').isdigit())))
    if not len(bins) == len(procs) == len(ids) == len(rates):
        raise UnsupportedProfileModel('Inconsistent datacard column lengths')
    if any(not math.isfinite(rate) or rate < 0 for rate in rates):
        raise UnsupportedProfileModel('Explicit finite nonnegative datacard rates are required')
    headers = {'imax', 'jmax', 'kmax', 'shapes', 'bin', 'observation', 'process', 'rate'}
    for row in rows:
        if row[0] in headers or set(row[0]) == {'-'}:
            continue
        if len(row) < 2 or row[1] not in ('lnN', 'rateParam', 'group'):
            raise UnsupportedProfileModel(f'Unsupported datacard declaration: {row}')
    lnns = [row for row in rows if len(row)>1 and row[1] == 'lnN']
    if len({row[0] for row in lnns}) != len(lnns):
        raise UnsupportedProfileModel('Repeated lnN declarations require a full-likelihood profile')
    for row in lnns:
        if len(row) != len(rates)+2:
            raise UnsupportedProfileModel(f'Malformed lnN row: {row[0]}')
    params = [row for row in rows if len(row)>1 and row[1] == 'rateParam']
    if any(pattern != '*' and any(char in pattern for char in '*?[]')
           for row in params for pattern in row[2:4]):
        raise UnsupportedProfileModel('Partial channel/process patterns require a full-likelihood profile')
    def attached(column):
        return [row for row in params if row[2] in (bins[column], '*') and row[3] in (procs[column], '*')]
    def coeff(row, column):
        value = row[column+2]
        if value == '-':
            return 0.
        if '/' in value:
            raise UnsupportedProfileModel(f'Asymmetric lnN coefficient is unsupported: {row[0]}')
        factor = float(value)
        if not math.isfinite(factor) or factor <= 0:
            raise UnsupportedProfileModel(f'Invalid lnN coefficient: {row[0]}')
        return math.log(factor)
    target_cols = [i for i, ch in enumerate(bins) if ch == target and ids[i] > 0]
    ratio_candidates = []
    for i in target_cols:
        for row in attached(i):
            if re.sub(r'[()\s]', '', row[4]) == '@0*@1/@2':
                ratio_candidates.append((i, row))
    if len(ratio_candidates) != 1:
        raise UnsupportedProfileModel(f'{target}: expected exactly one C*B/A rateParam')
    prompt_col, ratio = ratio_candidates[0]
    if len(attached(prompt_col)) != 1 or any(coeff(row, prompt_col) != 0 for row in lnns):
        raise UnsupportedProfileModel(f'{target}: additional prompt factors are not supported')
    names = ratio[5].split(',')
    if len(names) != 3 or len(set(names)) != 3:
        raise UnsupportedProfileModel(f'{target}: ratio must have three independent control parameters')
    if set(names) & {row[0] for row in lnns}:
        raise UnsupportedProfileModel('A control rate parameter also has a Gaussian nuisance constraint')
    controls = []
    control_cols = []
    for name in names:
        direct = []
        for row in params:
            if row[0] == name:
                try:
                    float(row[4])
                except ValueError:
                    continue
                direct.append(row)
        if len(direct) != 1:
            raise UnsupportedProfileModel(f'{name}: expected exactly one direct control rateParam')
        row = direct[0]
        matches = [i for i in range(len(rates)) if ids[i]>0 and bins[i] == row[2] and procs[i] == row[3]]
        if len(matches) != 1 or row[2] in masked:
            raise UnsupportedProfileModel(f'{name}: control must be one retained background column')
        column = matches[0]
        if len(attached(column)) != 1 or any(coeff(item, column) != 0 for item in lnns):
            raise UnsupportedProfileModel(f'{name}: control has additional nuisance/rate factors')
        other = [i for i in range(len(rates)) if bins[i] == row[2] and ids[i]>0 and i != column and rates[i] != 0]
        if other:
            raise UnsupportedProfileModel(f'{name}: control contains an additional background component')
        bounds = re.fullmatch(r'\[([^,]+),([^]]+)\]', ''.join(row[5:]))
        if not bounds:
            raise UnsupportedProfileModel(f'{name}: explicit finite positive rate bounds are required')
        low, high = map(float, bounds.groups())
        alpha = rates[column]
        n = counts[row[2]]
        if not all(math.isfinite(x) for x in (low, high, alpha, n)) or not 0 < low < high or alpha <= 0 or n < 0:
            raise UnsupportedProfileModel(f'{name}: invalid bounds, coefficient or observed control count')
        controls.append(Control(name, row[2], n, alpha, alpha*low, alpha*high))
        control_cols.append(column)
    if len({item.channel for item in controls}) != 3:
        raise UnsupportedProfileModel('Controls must be independent Poisson observations')
    bh_cols = [i for i in target_cols if i != prompt_col and rates[i] != 0]
    if len(bh_cols) > 1:
        raise UnsupportedProfileModel(f'{target}: more than one additional background component')
    bh_col = bh_cols[0] if bh_cols else None
    bh_nominal = rates[bh_col] if bh_col is not None else 0.
    if not math.isfinite(bh_nominal) or bh_nominal < 0:
        raise UnsupportedProfileModel('Negative/nonfinite BH background')
    if bh_col is not None and attached(bh_col):
        raise UnsupportedProfileModel('BH contribution has a nontrivial rateParam')
    bh_nuisances = {row[0]: coeff(row, bh_col) for row in lnns
                    if bh_col is not None and coeff(row, bh_col) != 0}
    # Transitive formula dependencies, including any unknown retained formula.
    dependencies = {}
    for row in params:
        try:
            float(row[4])
        except ValueError:
            dependencies.setdefault(row[0], set()).update(row[5].split(','))
    def leaves(name, trail=()):
        if name in trail:
            raise UnsupportedProfileModel('Cyclic rateParam dependency')
        if name not in dependencies:
            return {name}
        result = set()
        for dep in dependencies[name]:
            result.update(leaves(dep, (*trail, name)))
        return result
    for i, channel in enumerate(bins):
        if channel in masked or ids[i] <= 0:
            continue
        for row in attached(i):
            overlap = leaves(row[0]) & set(names)
            if overlap and i not in control_cols:
                raise UnsupportedProfileModel(f'Control parameters also affect retained channel {channel}')
        if any(row[0] in bh_nuisances and coeff(row, i) != 0 for row in lnns):
            raise UnsupportedProfileModel(f'BH nuisance also affects retained channel {channel}')
    alpha_c, alpha_b, alpha_a = [item.coefficient for item in controls]
    coefficient = rates[prompt_col]*alpha_a/(alpha_c*alpha_b)
    if not math.isfinite(coefficient) or coefficient <= 0:
        raise UnsupportedProfileModel('Invalid prompt prediction coefficient')
    if any(item.mle in (item.lower, item.upper) for item in controls):
        raise UnsupportedProfileModel('A control MLE is on its rate boundary; a boundary-specific interval is required')
    return ABCDModel(target, procs[prompt_col], controls, coefficient,
                     procs[bh_col] if bh_col is not None else '', bh_nominal, bh_nuisances)


def poisson_delta(count, mean, mle):
    if mean <= 0:
        return math.inf
    return mean-mle + count*math.log(mle/mean) if count else mean-mle


def profile_prompt(model, prediction):
    low, high = model.prompt_range
    if prediction <= 0 or prediction < low*(1-1e-12) or prediction > high*(1+1e-12):
        return math.inf, []
    c, b, a = model.controls
    target = math.log(prediction/model.prompt_coefficient)
    eta_low = min(c.count-c.upper, b.count-b.upper, a.lower-a.count)
    eta_high = max(c.count-c.lower, b.count-b.lower, a.upper-a.count)
    means = []
    for _ in range(100):
        eta = (eta_low+eta_high)/2
        means = [min(item.upper, max(item.lower, item.count+sign*eta))
                 for item, sign in zip(model.controls, (-1, -1, 1))]
        value = math.log(means[0])+math.log(means[1])-math.log(means[2])
        if abs(value-target) < 1e-13:
            break
        if value > target:
            eta_low = eta
        else:
            eta_high = eta
    if abs(value-target) > 1e-7:
        raise ValueError('Constrained Poisson profile failed to satisfy the target ratio')
    nll = sum(poisson_delta(item.count, mean, item.mle) for item, mean in zip(model.controls, means))
    return max(0., nll), means


def _golden(function, low, high):
    ratio = (math.sqrt(5)-1)/2
    left, right = high-ratio*(high-low), low+ratio*(high-low)
    fl, fr = function(left), function(right)
    for _ in range(65):
        if high-low < 1e-10:
            break
        if fl <= fr:
            high, right, fr = right, left, fl
            left = high-ratio*(high-low)
            fl = function(left)
        else:
            low, left, fl = left, right, fr
            right = low+ratio*(high-low)
            fr = function(right)
    return min([(fl, left), (fr, right), (function(low), low), (function(high), high)])


def profile_total(model, prediction, delta_nll):
    sigma, bh = model.bh_log_sigma, model.bh_nominal
    def evaluate(theta):
        halo = bh*math.exp(sigma*theta)
        value, means = profile_prompt(model, prediction-halo)
        return value+.5*theta*theta, means, halo
    if not bh or not sigma:
        value, means, halo = evaluate(0.)
        return {'delta_nll': value, 'theta': 0., 'control_means': means, 'bh': halo}
    # Any endpoint with DeltaNLL <= cutoff necessarily has |theta| <= sqrt(2*cutoff).
    # The extra margin brackets all confidence-set solutions without truncating one.
    limit = math.sqrt(2*delta_nll)+2
    pmin, pmax = model.prompt_range
    if prediction <= pmin:
        return {'delta_nll': math.inf, 'theta': None, 'control_means': [], 'bh': None}
    high = min(limit, math.log((prediction-pmin)/bh)/sigma)
    low = -limit
    if prediction > pmax:
        low = max(low, math.log((prediction-pmax)/bh)/sigma)
    if low >= high:
        return {'delta_nll': math.inf, 'theta': None, 'control_means': [], 'bh': None}
    # Bracket every coarse local minimum instead of assuming a globally quadratic profile.
    grid = [low+(high-low)*i/32 for i in range(33)]
    if low < 0 < high:
        grid = sorted(set([*grid, 0.]))
    scores = [evaluate(t)[0] for t in grid]
    candidates = list(zip(scores, grid))
    for i in range(1, len(grid)-1):
        if scores[i] <= scores[i-1] and scores[i] <= scores[i+1]:
            candidates.append(_golden(lambda t: evaluate(t)[0], grid[i-1], grid[i+1]))
    _, theta = min(candidates)
    value, means, halo = evaluate(theta)
    return {'delta_nll': value, 'theta': theta, 'control_means': means, 'bh': halo}


def profile_interval(model, confidence_level=DEFAULT_CL):
    if not math.isfinite(confidence_level) or not 0 < confidence_level < 1:
        raise ValueError('Confidence level must be between zero and one')
    cutoff = .5*NormalDist().inv_cdf((1+confidence_level)/2)**2
    central = model.central
    endpoints = {}
    conditional = {}
    pmin, pmax = model.prompt_range
    floor = pmin+(model.bh_nominal if not model.bh_log_sigma else 0.)
    for side in ['lower', 'upper']:
        inside = central
        outside = (central+floor)/2 if side == 'lower' else central*2+1
        for _ in range(120):
            state = profile_total(model, outside, cutoff)
            if state['delta_nll'] >= cutoff:
                break
            outside = (outside+floor)/2 if side == 'lower' else outside*2+1
        else:
            raise ValueError(f'{model.target}: could not bracket the {side} confidence crossing')
        for _ in range(65):
            point = (inside+outside)/2
            state = profile_total(model, point, cutoff)
            if state['delta_nll'] >= cutoff:
                outside = point
            else:
                inside = point
            if abs(inside-outside) < max(1e-9, central*1e-10):
                break
        point = (inside+outside)/2
        state = profile_total(model, point, cutoff)
        if not math.isfinite(state['delta_nll']) or abs(state['delta_nll']-cutoff) > 1e-6:
            raise ValueError(f'{model.target}: inaccurate {side} confidence crossing')
        if any(mean <= item.lower*(1+1e-6) or mean >= item.upper*(1-1e-6)
               for item, mean in zip(model.controls, state['control_means'])):
            raise ValueError(f'{model.target}: confidence crossing depends on an artificial rate boundary')
        endpoints[side] = point
        conditional[side] = state
    best = profile_total(model, central, cutoff)
    if best['delta_nll'] > 1e-7:
        raise ValueError('Profile does not reproduce the unconditional maximum')
    return {
        'status': 'ok', 'prediction': central, 'lower': endpoints['lower'], 'upper': endpoints['upper'],
        'error_lo': central-endpoints['lower'], 'error_hi': endpoints['upper']-central,
        'confidence_level': confidence_level, 'delta_nll_cutoff': cutoff,
        'conditional_endpoints': conditional, 'model': asdict(model),
    }


def produce_profiles(card, manifest, model_name, mask_name, masked_channels,
                     channels, confidence_level=DEFAULT_CL, force=False, dry_run=False):
    card, manifest = Path(card), Path(manifest)
    output = card.parent / f'abcd_profile_intervals_{mask_name}.json'
    if dry_run:
        for channel in channels:
            extract_model(card, channel, masked_channels)
        print(f'  Profile total ABCD predictions for {channels}; output: {output}')
        return None
    provenance = {
        'card_sha256': hashlib.sha256(card.read_bytes()).hexdigest(),
        'mask_manifest_sha256': hashlib.sha256(manifest.read_bytes()).hexdigest(),
    }
    request = {'model': model_name, 'mask': mask_name, 'channels': list(channels),
               'masked_channels': sorted(masked_channels), 'confidence_level': confidence_level,
               'provenance': provenance}
    if output.exists() and not force:
        old = json.loads(output.read_text())
        if old.get('request') != request or old.get('status') != 'ok':
            raise ValueError(f'Existing profile output does not match this request: {output}; use --force')
        print(f'  Reusing matching asymmetric ABCD intervals: {output}')
        return old
    intervals = {channel: profile_interval(extract_model(card, channel, masked_channels), confidence_level)
                 for channel in channels}
    result = {
        'schema': 'llpcombine-masked-abcd-profile-v1', 'status': 'ok', 'request': request,
        'method': 'profile_likelihood', 'likelihood': 'validated_factorized_masked_poisson_block',
        'target_observations_used': False, 'signal_strength': 0.,
        'fixed_template_counting_uncertainty_added': False,
        'statistical_coverage_validated': False,
        'confidence_construction': 'asymptotic one-parameter likelihood-ratio cutoff',
        'intervals': intervals,
    }
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    with output.with_suffix('.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['channel', 'prediction', 'lower', 'upper', 'error_lo', 'error_hi', 'confidence_level'])
        for channel, interval in intervals.items():
            writer.writerow([channel, *[interval[key] for key in
                ['prediction', 'lower', 'upper', 'error_lo', 'error_hi', 'confidence_level']]])
    print(f'  Wrote asymmetric masked ABCD intervals: {output}')
    return result
