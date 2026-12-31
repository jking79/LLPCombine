#!/usr/bin/env python3
"""
bfi.py
------
Python (PyROOT/RDataFrame) counterpart of BFI.x, with a built-in ctau scan.

It reads the same AnalysisConfig YAML as BFI.x and writes the same BFI JSON
({bin: {process: [nevents, weighted_nevents, staterror]}}), so BF.x and
macro/run_ctau_scan_bf.sh consume its output unchanged.

For master Validation configs, analysis.data_blinding: validation allows actual
VR counts only when every target selection requires a validation flag. FullRegions
SRs stay blinded by default. Blinding provenance is written in blinding_metadata/
beside the output JSONs; runLLPWorkflow checks it before fitting validation cards.

Next to each JSON it also writes <name>.signorm.json: for every signal process,
the number of events produced (sCrossSection [pb] x 1000 x luminosity [fb^-1],
summed over the year keys merged into it) and whether its ctau is a generated
sample or reweighted.  It is the denominator of the absolute signal efficiency
(macro/LifetimeEff.py); nothing else reads it, and the BFI JSON is unchanged.
The skimmer normalizes evtFillWgt to sCrossSection over the whole generated
sample (nTotEvts from EventCount.txt, not the skim), so a yield divided by
this number is the efficiency x acceptance of the selection.

Why it exists
-------------
run_ctau_scan_bfi.sh launches BFI.x once per ctau, and every launch re-reads
and re-selects all data and background even though only the signal weights
change.  Here the work is split by what actually depends on ctau:

  * data + background yields  -> depend only on (input files, cuts)
                                 cached per (input, bin) in <cache-dir>/yields.json
  * signal MC                 -> ctau/BR reweighting is a per-event weight, so the
                                 selected events (evtFillWgt, Xa_ctau, Xb_ctau,
                                 decay kind) are stored per (file, bin) in
                                 <cache-dir>/sig_*.npz and every ctau/BR point is
                                 then pure numpy (no ROOT, no I/O)

A new ctau, a new BR point or a new luminosity therefore costs nothing but
the final arithmetic.  Only a change to the cuts of a bin, or to the input
files, triggers ROOT for that (input, bin).  Bins are cut-hashed, so adding a
bin only processes the new bin.

Usage
-----
Single BFI JSON (same naming rules as BFI.x, e.g. Name_Z50G50.json):

    python3 macro/bfi.py config_v54/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml

ctau scan (same output names as run_ctau_scan_bfi.sh: Name_ctau30_Z50G50.json):

    python3 macro/bfi.py --source-ctau 50 --target-ctau 5,10,20,30,75,100 \\
        config_v54/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml

ctau scan over a signal key with several ctau samples per mass point (e.g. 0.1, 20, 300 cm): each target uses
the sample at that ctau, else the closest one above it reweighted down, else the longest one reweighted up:

    python3 macro/bfi.py --auto-source --target-ctau 0.1,1,5,10,20,50,100,300,400 CONFIG.yaml

Show what would be written and what is / is not in the cache (no ROOT needed):

    python3 macro/bfi.py --dry-run --source-ctau 50 --target-ctau 30 CONFIG.yaml

Use post-skim alternate timing selections from a sidecar manifest (the output
directory must be separate from the original BFI JSONs):

    python3 macro/bfi.py --sidecar-manifest late_time_sidecars_cut2p0/sidecar_manifest.json \\
        -o json_latecut2p0 config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml

Validate against a JSON made by BFI.x:

    python3 macro/bfi.py -o json_py/ --compare json/ --source-ctau 50 --target-ctau 30 CONFIG.yaml

(-o must differ from the directory holding the reference JSONs; bfi.py refuses to overwrite them.)

Must be run somewhere PyROOT is available (e.g. LPC el9 after cmsenv).  The
config parsing, weights, aggregation and JSON assembly need only numpy + PyYAML,
so a fully cached run works without ROOT.
"""

import argparse
import hashlib
import itertools
import json
import math
import os
import re
import sys
import time
from collections import OrderedDict

import numpy as np
import yaml

try:
    import fcntl
except ImportError:  # pragma: no cover
    fcntl = None

TREE_NAME = "kuSkimTree"
CONFIG_TREE_NAME = "kuSkimConfigTree"
SPLIT_TYPES = ("none", "yearSplit", "runSplit")
RUNYR_MAP = OrderedDict([("Run3", ["22", "23", "24", "25", "26"]),
                         ("Run2", ["18", "17", "16"])])
# Integrated luminosity in fb^-1 of each data-taking year, read from llpcombine.LUMI_FB (the only place
# the numbers are defined: edit them there).  "MET16" -> "16".
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mixed_selections import MIX_PHOTON, STORED_FLAGS, define_rdf, inputs as mixed_inputs
from llpcombine import LUMI_FB as _LUMI_FB     # noqa: E402  (llpcombine imports bfi only lazily: no cycle)
YEAR_LUMI = OrderedDict((k[3:], v) for k, v in _LUMI_FB.items())
LUMI_RUNS = ("Run2", "Run3")    # LumiMap::Runs()
CACHE_VERSION = 1
# bumped when the signal selection itself changes (2: FastSim drops Trigger_* cuts), so
# signal rows cached under the old selection are recomputed; data/bkg yields are kept
SIGNAL_CACHE_VERSION = 2
# <cache-dir>/sigmeta_*.json: sCrossSection and nTotEvts of a signal file (kept apart from sig_*.npz, so adding
# them did not invalidate the cached signal rows); bumped when what is stored there changes
SIGNAL_META_VERSION = 1
# format of the <name>.signorm.json sidecar of each BFI JSON (see the module docstring)
SIGNAL_NORM_VERSION = 1
SIDECAR_ALIAS = "lateTimeSidecar"
SIDECAR_OUTPUT_FIELDS = frozenset([
    MIX_PHOTON,
    "nblNonpromptPhotons", "nblPromptPhotons",
    "passNPhoGe1SelectionEarlyBeamHaloCR",
    "passNPhoGe1SelectionLateBeamHaloCR",
    "passNPhoGe1SelectionEarlyNotBHCR",
    "passNPhoGe1SelectionEarlyMedIsoCR",
    "passNPhoGe1SelectionLateMedIsoCR",
    "passNPhoGe1SelectionEarlyTightIsoCR",
    "passNPhoGe1SelectionLateNotBHTightIsoSR",
    "passNPhoGe1SelectionCompEarlyBeamHaloCR",
    "passNPhoGe1SelectionCompLateBeamHaloCR",
    "passNPhoGe1SelectionCompEarlyNotBHCR",
    "passNPhoGe1SelectionCompEarlyMedIsoCR",
    "passNPhoGe1SelectionCompLateMedIsoCR",
    "passNPhoGe1SelectionCompEarlyTightIsoCR",
    "passNPhoGe1SelectionCompLateNotBHTightIsoSR",
    "passNPhoGe1SelectionLateSignal",
    "passNPhoGe1SelectionEarlyBeamHaloValCR",
    "passNPhoGe1SelectionLateBeamHaloValCR",
    "passNPhoGe1SelectionEarlyNotBHValCR",
    "passNPhoGe1SelectionEarlyMedIsoValCR",
    "passNPhoGe1SelectionLateMedIsoValCR",
    "passNPhoGe1SelectionEarlyTightIsoValCR",
    "passNPhoGe1SelectionLateNotBHTightIsoValSR",
    "passNPhoEq1SelectionPromptMedIsoCR",
    "passNPhoEq2SelectionPromptMedIsoCR",
    "passNPhoEq2SelectionCompPromptMedIsoCR",
    "passNPhoEq1SelectionPromptTightIsoSR",
    "passNPhoEq2SelectionPromptTightIsoSR",
    "passNPhoEq2SelectionCompPromptTightIsoSR",
    "passNPhoEq1SelectionPromptMedIsoValCR",
    "passNPhoEq2SelectionPromptMedIsoValCR",
    "passNPhoEq2SelectionCompPromptMedIsoValCR",
    "passNPhoEq1SelectionPromptTightIsoValSR",
    "passNPhoEq2SelectionPromptTightIsoValSR",
    "passNPhoEq2SelectionCompPromptTightIsoValSR",
])
BLIND_YIELD = 1e-12  # BFI.x value for blinded SR data
# Validation targets may use actual VR data only with the explicit analysis policy.
# FastSim ntuples carry no HLT decision (all Trigger_* false): same substitution as
# BuildFitInput::FilterRegions in BFI.x
_TRIGGER_TERM = re.compile(r"\bTrigger_\w+\b")


def log(msg):
    print(msg)
    sys.stdout.flush()


def warn(msg):
    print("WARNING: " + msg, file=sys.stderr)
    sys.stderr.flush()


# ============================================================================
# Ports of BuildFitTools.h helpers (BFTool / ReweightTool)
# ============================================================================

def normalize_ctau_token(tok):
    """Port of BFTool::NormalizeCtauToken (ct0p1 -> 10, ct0p01 -> 1, ct0p001 -> 0.1, ct0p5 -> 50, ct-3p0 -> 300).

    0p... tokens are metres -> cm as in BuildFitTools.h since 691bd8f: int() truncation when >= 1 cm (as the C++
    int cast; so 0p29 -> 28 from floating point, kept for parity with BFI.x), otherwise std::to_string's "%f"
    with trailing zeros trimmed.  Before 691bd8f, 0p01 and 0p1 both became 10."""
    ctau = tok
    if ctau.startswith("ct"):
        ctau = ctau[2:]
    if not ctau:
        raise ValueError("Could not parse empty ctau token: " + tok)

    if ctau.startswith("0p"):
        num_ctau = float(ctau.replace("p", ".", 1)) * 100
        if num_ctau >= 1:
            return str(int(num_ctau))
        ctau = "%f" % num_ctau                      # std::to_string(double)
        dec = ctau.find(".")
        last = len(ctau.rstrip("0"))                # find_last_not_of('0') + 1
        if last > dec:
            ctau = ctau[:last]
        return ctau

    # ct-3p0 is treated like ct3p0: 3.0 m -> 300 cm
    if ctau.startswith("-"):
        ctau = ctau[1:]
    if "p" in ctau:
        meters = float(ctau.replace("p", "."))
        return str(int(math.floor(meters * 100.0 + 0.5)))
    if not ctau.isdigit():
        raise ValueError("Could not parse ctau token: " + tok)
    return ctau


def n2ctau_token(tok):
    """N2ctau-300cm -> '300', N2ctau-0p1cm -> '0p1': the value is already in cm (BFTool::GetSignalTokens takes
    whole numbers only; a 'p' decimal is accepted here and kept as the ctau_to_tag token)."""
    val = tok[len("N2ctau-"):-len("cm")]
    if not re.match(r"^\d+(p\d+)?$", val):
        raise ValueError("Could not parse ctau token: " + tok)
    return val if "p" not in val else ctau_to_tag(float(val.replace("p", ".")))


# Split SUSY (central splitSUSY samples, skim names from skim_submit.py): long-lived gluino -> q qbar N1, no N2.
# splitSUSY_M2000_100_ctau-10cm_2018__... -> gogoQQ_2000_0_100_10; the ctau token is already in cm.
# Python pipeline only: BFTool::GetSignalTokens (BFI.x) does not know these names.
SPLITSUSY_NAME_RE = re.compile(r"(?:^|_)splitSUSY_M(\d+)_(\d+)_ctau-(\d+(?:p\d+)?)cm(?=_|$)")


def get_signal_tokens(path):
    """Port of BFTool::GetSignalTokens: file name -> mode_mGl_mN2_mN1_ctau (plus splitSUSY names, see above)."""
    sig = path.split("/")[-1]
    m = SPLITSUSY_NAME_RE.search(sig)
    if m:
        mgo, mn1, val = m.groups()
        ctau = val if "p" not in val else ctau_to_tag(float(val.replace("p", ".")))
        return "_".join(("gogoQQ", mgo, "0", mn1, ctau))
    mode, mgo, mn2, mn1, ctau = "x", "0", "0", "0", "10"
    for tok in sig.split("_"):
        if tok in ("gogoGZ", "gogoG", "gogoZ", "sqsqG"):
            mode = tok
        # SMS-style names, e.g. T5Zg_mGo-2300_mN2-1200_mN1-1000_N2ctau-300cm
        elif tok == "T5Zg":
            mode = "gogoGZ"
        # T5HH: gluino -> qq N2, N2 -> H N1 (no Z/photon decay, so no BR reweighting)
        elif tok == "T5HH":
            mode = "gogoHH"
        elif tok.startswith("mGl-") or tok.startswith("mGo-"):
            mgo = tok.split("-")[1]
        elif tok.startswith("mN2-"):
            mn2 = tok.split("-")[1]
        elif tok.startswith("mN1-"):
            mn1 = tok.split("-")[1]
        elif tok.startswith("ct"):
            ctau = normalize_ctau_token(tok)
        # N2ctau-300cm: already in cm.  Only with the unit: an un-renamed N2ctau-0p5 (meters) keeps the fallback
        elif tok.startswith("N2ctau-") and tok.endswith("cm"):
            ctau = n2ctau_token(tok)
    if mode == "x" or mgo == "0" or mn2 == "0" or mn1 == "0":
        raise ValueError("Could not parse signal filename: " + sig)
    return "_".join((mode, mgo, mn2, mn1, ctau))


def round_number(s, ndigits=1):
    """Port of BFTool::RoundNumber (operates on std::to_string output)."""
    dot = s.find(".")
    if s[dot + 1] == "0":
        return s[:dot]
    return s[:dot + 1 + ndigits]


def ctau_to_tag(ctau):
    """Port of CtauToTag in main.cpp: 50 -> '50', 0.01 -> '0p01', 1.5 -> '1p5'."""
    if ctau == math.floor(ctau):
        return str(int(ctau))
    return ("%g" % ctau).replace(".", "p")


def reweighted_signal_name(procname, tau_old, tau_new):
    """Port of ReweightedSignalName in JSONFactory.cpp (..._50 -> ..._30)."""
    if float(np.float32(tau_old)) != -1:
        repl = round_number("_" + "%f" % tau_old)
        new = round_number("_" + "%f" % tau_new)
        pos = procname.rfind(repl)
        if pos != -1:
            procname = procname[:pos] + new + procname[pos + len(repl):]
    return procname


def lifetime_weight(ctau, tau_old, tau_new):
    """Port of ReweightTool::LifetimeReweight, keeping its float32 arithmetic."""
    to = np.float32(tau_old)
    tn = np.float32(tau_new)
    inv_old = 1.0 / float(to)
    inv_new = 1.0 / float(tn)
    ratio = float(np.float32(to / tn))
    c = np.asarray(ctau, dtype=np.float32).astype(np.float64)
    return (ratio * np.exp(c * (inv_old - inv_new))).astype(np.float32)


def decay_weights(z_old, z_new, g_old, g_new):
    """
    Port of ReweightTool::DecayReweight.  Returns the weight for each decay kind
    as a lookup table indexed by kind+1, kind in {-1: none, 0: ZZ, 1: GZ, 2: GG}.
    (In BFI.x an event with none of Evt_isZZ/GZ/GG gets weight 0.)
    Models without Z/photon decays (NO_DECAY_BR_MODES, e.g. T5HH) do not use this table: see assemble.
    """
    pzz0 = z_old * z_old          # ROOT::Math::binomial_pdf(2, p, 2) == p^2
    pgg0 = g_old * g_old
    pgz0 = 1. - (pzz0 + pgg0)
    pzz1 = z_new if z_new in (0, 1) else z_new * z_new
    pgg1 = g_new if g_new in (0, 1) else g_new * g_new
    pgz1 = 1. - (pzz1 + pgg1)
    if pzz0 == 0 or pgg0 == 0 or pgz0 == 0:
        raise ValueError("source Z/photon decay rates must be strictly between 0 and 1")
    return np.array([0.0, pzz1 / pzz0, pgz1 / pgz0, pgg1 / pgg0])


# ============================================================================
# Config (port of ConfigParser / SimpleYAMLParser semantics, using PyYAML)
# ============================================================================

class BinConfig(object):
    def __init__(self, name, cuts):
        self.name = name
        self.cuts = list(cuts)
        # Same combination as ConfigParser::GetCombinedCuts
        self.combined = "".join(("(%s)" if i == 0 else " && (%s)") % c
                                for i, c in enumerate(self.cuts))
        self.hash = hashlib.sha1(self.combined.encode()).hexdigest()[:16]


class AnalysisConfig(object):
    def __init__(self):
        self.name = "default_analysis"
        self.luminosity = 400.0
        self.output_json = "output.json"
        self.output_dir = "./json/"
        self.verbosity = 1
        self.dry_run = False
        self.sample_lifetime = -1.0
        self.target_lifetime = -1.0
        self.sample_zrate = -1.0
        self.sample_grate = -1.0
        self.target_zrate = -1.0
        self.target_grate = -1.0
        self.backgrounds = []
        self.signals = []
        self.data = []
        self.sample_split = "none"
        self.sig_lumi = {}
        self.data_blinding = "signal_regions"
        self.validation_data_bins = set()
        self.mc_closure = False
        self.mc_closure_background_mode = "combined"
        self.bins = []


def _strip_cut_parens(expr):
    expr = expr.strip()
    while expr.startswith("(") and expr.endswith(")"):
        depth = 0
        for i, char in enumerate(expr):
            depth += (char == "(") - (char == ")")
            if depth == 0 and i != len(expr) - 1:
                return expr
        expr = expr[1:-1].strip()
    return expr


def _split_cut(expr, operator):
    parts, start, depth, i = [], 0, 0, 0
    while i < len(expr):
        char = expr[i]
        depth += (char == "(") - (char == ")")
        if depth == 0 and expr.startswith(operator, i):
            parts.append(expr[start:i])
            i += len(operator)
            start = i
        else:
            i += 1
    return parts + [expr[start:]]


def validation_cut_facts(expr, negated=False):
    """(requires VR flag on EVERY accepting path, requires a full-SR flag).

    Only positive boolean ValCR/ValSR selection flags establish a VR. Negations,
    scalar cuts and vector reducers cannot establish one. AND/OR are handled
    structurally, so '(ValFlag || true)' cannot authorize reading SR data.
    """
    expr = _strip_cut_parens(expr)
    for operator in ("||", "&&"):
        parts = _split_cut(expr, operator)
        if len(parts) > 1:
            facts = [validation_cut_facts(part, negated) for part in parts]
            is_or = (operator == "||") != negated
            requires_vr = (all if is_or else any)(v for v, _ in facts)
            return requires_vr, any(sr for _, sr in facts)
    if expr.startswith("!") and not expr.startswith("!="):
        return validation_cut_facts(expr[1:], not negated)
    atom = re.fullmatch(r"(?:bfiLate_)?(pass\w+)(?:\s*(==|!=|>=|<=|>|<)\s*([01](?:\.0*)?))?", expr)
    if atom:
        flag, op, value = atom.groups()
        if op:
            value = float(value)
            comparisons = {"==": lambda x: x == value, "!=": lambda x: x != value,
                           ">=": lambda x: x >= value, "<=": lambda x: x <= value,
                           ">": lambda x: x > value, "<": lambda x: x < value}
            zero, one = comparisons[op](0), comparisons[op](1)
        else:
            zero, one = False, True
        if negated:
            zero, one = not zero, not one
        positive = one and not zero
        validation = bool(re.search(r"Val(?:CR|SR)$", flag))
        return positive and validation, positive and "SR" in flag and not validation
    # Unknown flag expressions cannot grant permission, and any full-SR flag in
    # one is conservatively forbidden. Ordinary kinematics/reducers have none.
    flags = re.findall(r"(?:bfiLate_)?(pass\w+)", expr)
    return False, any("SR" in flag and not re.search(r"Val(?:CR|SR)$", flag) for flag in flags)


def validation_data_bins(cfg):
    policy = getattr(cfg, "data_blinding", "signal_regions")
    if policy not in ("signal_regions", "validation"):
        raise ValueError("analysis.data_blinding must be signal_regions or validation")
    if policy == "signal_regions":
        return set()
    if not re.search(r"(?:^|_)Validation(?:_|$)", cfg.name):
        raise ValueError("validation data_blinding requires a Validation analysis, not " + cfg.name)
    targets = set()
    for b in cfg.bins:
        if "SR" not in b.name:
            continue
        required_vr, full_sr = validation_cut_facts(b.combined)
        if not required_vr or full_sr:
            raise ValueError("Validation target %s is not protected by a required ValCR/ValSR selection "
                             "on every path, or requires a FullRegions SR flag" % b.name)
        targets.add(b.name)
    return targets


def data_bin_is_blinded(cfg, bin_name, unblind=False):
    return (not unblind and "SR" in bin_name
            and bin_name not in getattr(cfg, "validation_data_bins", set()))


def _flatten(x):
    """Flatten nested YAML lists (each '- *anchor' alias is itself a list)."""
    if isinstance(x, (list, tuple)):
        for item in x:
            for y in _flatten(item):
                yield y
    elif x is not None:
        yield str(x)


def _as_list(x):
    return list(_flatten(x)) if x is not None else []


def _get(d, *keys):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def _confirm(prompt, assume_yes):
    print(prompt)
    if assume_yes:
        print("  --yes given, proceeding")
        return True
    if not sys.stdin.isatty():
        print("  not an interactive session; re-run with --yes to proceed")
        return False
    return input("Are you sure you want to proceed? y/n\n").strip() == "y"


def _lround(x):
    """std::lround: halves away from zero."""
    return int(math.floor(abs(x) + 0.5)) * (1 if x >= 0 else -1)


def _run_of_year(year):
    for run, years in RUNYR_MAP.items():
        if year in years:
            return run
    return ""


def _sum_lumi(years):
    """SumLumi: over a std::set<string>, i.e. in sorted order."""
    total = 0.
    for y in sorted(years):
        total += YEAR_LUMI.get(y, 0.)
    return total


def _join_years(years):
    return ",".join(sorted(years)) or "-"


def resolve_luminosities(cfg, raw, datayrs, sigyrs, assume_yes):
    """Port of ResolveLuminosities (ConfigParser.cpp): each signal year's luminosity from the data years, run by run.
      - a single signal year in a run: the summed luminosity of that run's data years
      - several signal years in a run: each its own year's (asks first when the run has more data years)
    sampleLumis entries override that.  analysis.luminosity becomes the sum over all data years, which is also
    what signals without a year suffix are scaled to."""
    cfg.sig_lumi = {}
    unsuffixed = [s for s in cfg.signals if not signal_year_token(s)]
    if unsuffixed and sigyrs:
        raise ValueError("signals without a year suffix (%s) cannot be mixed with year-suffixed signals (years %s)"
                         % (unsuffixed[0], _join_years(sigyrs)))

    user = {}       # sampleLumis: {2022: 20} -> "22"
    for k, v in (_get(raw, "sampleLumis") or {}).items():
        if isinstance(v, (dict, list)):
            continue
        key = str(k)
        year = key[2:] if len(key) == 4 and key.startswith("20") else key
        if not is_known_year(year):
            print("WARNING: sampleLumis year %s is not a known data-taking year. Not setting lumi." % key)
            continue
        if year not in sigyrs:
            print("Signal for year %s not specified. Not setting lumi." % year)
            continue
        user[year] = float(v)

    if not datayrs:
        print("WARNING: no data samples specified, so the year-by-year luminosity map is not applied. "
              "Year-suffixed signals use sampleLumis where given, everything else analysis.luminosity (%g fb^-1)."
              % cfg.luminosity)
        cfg.sig_lumi = user
        return

    datalumi = _sum_lumi(datayrs)
    if _get(raw, "analysis", "luminosity") is not None and _lround(cfg.luminosity) != _lround(datalumi):
        print("WARNING: analysis.luminosity is %g fb^-1 but data years %s amount to %g fb^-1. Using %g fb^-1."
              % (cfg.luminosity, _join_years(datayrs), datalumi, datalumi))
    cfg.luminosity = datalumi

    if unsuffixed and cfg.sample_split != "none":
        print("WARNING: signal %s has no year suffix and will not enter any %s bin. Give it a _YY suffix to include "
              "it in the split fit." % (unsuffixed[0], cfg.sample_split))

    source, underscaled = {}, []
    for run in LUMI_RUNS:
        D = set(y for y in datayrs if _run_of_year(y) == run)
        S = set(y for y in sigyrs if _run_of_year(y) == run)
        if not S:
            if D and sigyrs:
                print("WARNING: %s has data years %s but no signal sample; its bins will get no signal."
                      % (run, _join_years(D)))
            continue
        if not D:
            raise ValueError("signal years %s belong to %s but no %s data is specified" % (_join_years(S), run, run))
        if len(S) == 1:
            (y,) = S
            cfg.sig_lumi[y] = _sum_lumi(D)
            source[y] = run + " total"
            continue
        nodata = S - D
        if nodata:
            raise ValueError("%s has several signal years (%s) but no data for %s (data years %s)"
                             % (run, _join_years(S), _join_years(nodata), _join_years(D)))
        for y in S:
            cfg.sig_lumi[y] = YEAR_LUMI[y]
            source[y] = "year"
        if S != D:
            underscaled.append("%s (signal %s, data %s)" % (run, _join_years(S), _join_years(D)))

    if user:
        for y in sorted(user):
            expected = cfg.sig_lumi.get(y, 0.)
            if _lround(user[y]) != _lround(expected):
                print("WARNING: sampleLumis for 20%s is %g fb^-1 but the data years would give it %g fb^-1."
                      % (y, user[y], expected))
            cfg.sig_lumi[y] = user[y]
            source[y] = "sampleLumis"
        if set(sigyrs) != set(datayrs):
            if not _confirm("WARNING: sampleLumis is set but the signal years (%s) do not match the data years (%s)."
                            % (_join_years(sigyrs), _join_years(datayrs)), assume_yes):
                raise SystemExit(1)
    elif underscaled:
        if not _confirm("WARNING: fewer signal years than data years in: %s. Only the signal years' luminosities are "
                        "applied, so the signal yields do not correspond to the full data luminosity of the run."
                        % " ".join(underscaled), assume_yes):
            raise SystemExit(1)

    print("=== Signal luminosity ===")
    for s in cfg.signals:
        y = signal_year_token(s)
        print("  %s  %s  %g fb^-1 (%s)" % (_run_of_year(y) if y else "all", s,
                                          cfg.sig_lumi.get(y, 0.) if y else cfg.luminosity,
                                          source.get(y, "") if y else "all data years"))


_KIN_PARAM = re.compile(r"^[A-Za-z0-9_]+$")
_KIN_INDEX = re.compile(r"^[0-9]+$")


def _is_number(s):
    """IsNumber (strtod over the whole string)."""
    if not s or "_" in s or s != s.strip():
        return False
    try:
        float(s)
        return True
    except ValueError:
        return False


def read_kinematic_tables(text):
    """Port of ReadKinematicTables: kinematics: <split>: <param>: [v0, v1, ...] -> {split: {param: [text]}}.
    The values keep their YAML text, so a resolved cut reads exactly as if the number had been written there."""
    root = yaml.compose(text)
    if not isinstance(root, yaml.MappingNode):
        return {}
    kin = next((v for k, v in root.value if isinstance(k, yaml.ScalarNode) and k.value == "kinematics"), None)
    if kin is None or not isinstance(kin, yaml.MappingNode):
        return {}
    tables = {}
    for skey, snode in kin.value:
        split = skey.value
        if not isinstance(snode, yaml.MappingNode):
            raise ValueError("kinematics entry 'kinematics.%s' must be nested as kinematics: <split>: <parameter>: "
                             "[...]" % split)
        for pkey, pnode in snode.value:
            where = "kinematics.%s.%s" % (split, pkey.value)
            if isinstance(pnode, yaml.MappingNode):
                raise ValueError("kinematics entry '%s' must be nested as kinematics: <split>: <parameter>: [...]"
                                 % where)
            if not isinstance(pnode, yaml.SequenceNode) or not pnode.flow_style:
                raise ValueError("kinematics entry '%s' must be an inline array, e.g. [2000, 2600]" % where)
            vals = []
            for item in pnode.value:
                v = item.value if isinstance(item, yaml.ScalarNode) else None
                if v is None or not _is_number(v):
                    raise ValueError("%s contains non-numeric value '%s'" % (where, v))
                vals.append(v)
            tables.setdefault(split, {})[pkey.value] = vals
    return tables


def resolve_kinematic_placeholders(cut, split, bin_name, tables):
    """Port of ResolveKinematicPlaceholders: every ${param[index]} in a cut -> the value for this split."""
    out, pos = [], 0
    while True:
        start = cut.find("${", pos)
        if start == -1:
            out.append(cut[pos:])
            return "".join(out)
        out.append(cut[pos:start])
        context = "bin '%s' (split '%s'), cut \"%s\"" % (bin_name, split, cut)
        end = cut.find("}", start)
        if end == -1:
            raise ValueError("unterminated placeholder in " + context)
        placeholder = cut[start:end + 1]
        body = cut[start + 2:end]
        open_ = body.find("[")
        param = body[:open_] if open_ > 0 else ""
        index = body[open_ + 1:-1] if open_ > 0 else ""
        if not (open_ > 0 and body.endswith("]") and open_ + 2 < len(body)
                and _KIN_PARAM.match(param) and _KIN_INDEX.match(index)):
            raise ValueError("malformed placeholder %s in %s; expected ${parameter[index]}" % (placeholder, context))
        if not split:
            raise ValueError("placeholder %s in %s: the data years span both runs, so an unsplit config cannot "
                             "pick a kinematics block; use samples.split: \"runSplit\" (--datasplit run)"
                             % (placeholder, context))
        if split not in tables:
            raise ValueError("placeholder %s in %s but no kinematics.%s block is defined" % (placeholder, context, split))
        if param not in tables[split]:
            raise ValueError("unknown kinematic parameter '%s' in %s for %s; kinematics.%s defines: %s"
                             % (param, placeholder, context, split, " ".join(sorted(tables[split]))))
        vals = tables[split][param]
        i = len(vals) if len(index) > 9 else int(index)
        if i >= len(vals):
            raise ValueError("index %s out of range for kinematics.%s.%s (size %d) in %s"
                             % (index, split, param, len(vals), context))
        out.append(vals[i])
        pos = end + 1


def load_config(path, assume_yes=False):
    with open(path) as f:
        text = f.read().replace("\t", "  ")  # stray tabs are legal for BFI.x, not for YAML
    try:
        raw = yaml.safe_load(text) or {}
    except yaml.YAMLError as e:
        raise ValueError("%s is not standard YAML (BFI.x's own parser is more lenient: "
                         "duplicate anchors, aliases used before definition, ...): %s" % (path, e))
    cfg = AnalysisConfig()

    def setval(attr, *keys, **kw):
        v = _get(raw, *keys)
        if v is not None:
            setattr(cfg, attr, kw.get("conv", lambda x: x)(v))

    setval("name", "analysis", "name", conv=str)
    setval("data_blinding", "analysis", "data_blinding", conv=str)
    setval("luminosity", "analysis", "luminosity", conv=float)
    setval("output_json", "analysis", "output_json", conv=str)
    setval("output_dir", "analysis", "output_dir", conv=str)
    setval("sample_lifetime", "lifetimeWeights", "sampleLifetime", conv=float)
    setval("target_lifetime", "lifetimeWeights", "targetLifetime", conv=float)
    setval("sample_zrate", "decayWeights", "sampleZrate", conv=float)
    setval("sample_grate", "decayWeights", "sampleGrate", conv=float)
    setval("target_zrate", "decayWeights", "targetZrate", conv=float)
    setval("target_grate", "decayWeights", "targetGrate", conv=float)
    setval("verbosity", "options", "verbosity", conv=int)
    setval("dry_run", "options", "dry_run", conv=bool)
    setval("mc_closure", "mc_closure", "enabled", conv=bool)
    setval("mc_closure_background_mode", "mc_closure", "background_mode",
           conv=lambda x: str(x).lower())

    cfg.backgrounds = _as_list(_get(raw, "samples", "backgrounds"))
    cfg.signals = _as_list(_get(raw, "samples", "signals"))
    cfg.data = _as_list(_get(raw, "samples", "data"))
    split = _get(raw, "samples", "split")
    cfg.sample_split = str(split) if split is not None else "none"
    if cfg.sample_split not in SPLIT_TYPES:
        raise ValueError("sampleSplit type %s is not valid, use one of: %s"
                         % (cfg.sample_split, " ".join(SPLIT_TYPES)))

    # data keys end in their year (MET18), signal keys carry it after their last underscore (gogoGZ_18)
    datayrs = set()
    for d in cfg.data:
        y = data_year_token(d)
        if not y:
            raise ValueError("cannot determine the data-taking year of data sample '%s'" % d)
        datayrs.add(y)
    sigyrs = set(y for y in (signal_year_token(s) for s in cfg.signals) if y)
    resolve_luminosities(cfg, raw, datayrs, sigyrs, assume_yes)

    if cfg.sample_split == "yearSplit":
        binsplits = sorted(datayrs & sigyrs)
    elif cfg.sample_split == "runSplit":
        binsplits = ["Run2", "Run3"]
    else:
        binsplits = [""]

    # optional run-dependent kinematic vectors referenced by ${param[index]} in cuts
    tables = read_kinematic_tables(text) if "kinematics" in raw else {}
    # unsplit bins read the kinematics of the one run all the data years belong to (none if they span both)
    data_runs = set(_run_of_year(y) for y in datayrs)
    unsplit_run = data_runs.pop() if len(data_runs) == 1 else ""
    bins = _get(raw, "bins") or {}
    for binsplit in binsplits:
        for name, body in bins.items():
            name = str(name)
            if "." in name:  # BFI.x skips keys like bins.X.cuts
                continue
            bin_name = name + ("_" + binsplit if binsplit else "")
            cuts = _as_list(body.get("cuts") if isinstance(body, dict) else body)
            kin_split = binsplit or unsplit_run
            cfg.bins.append(BinConfig(bin_name, [resolve_kinematic_placeholders(c, kin_split, bin_name, tables)
                                                 for c in cuts]))

    if cfg.luminosity <= 0:
        raise ValueError("Luminosity must be positive")
    if not cfg.bins:
        raise ValueError("No analysis bins defined")
    if cfg.mc_closure:
        if not cfg.backgrounds:
            raise ValueError("MC closure requires at least one background sample")
        if cfg.mc_closure_background_mode not in ("combined", "separate"):
            raise ValueError("mc_closure.background_mode must be 'combined' or 'separate'")
    cfg.validation_data_bins = validation_data_bins(cfg)
    return cfg


def sidecar_cut_prefix(late_cut):
    token = ("%.6g" % float(late_cut)).replace("-", "m").replace(".", "p")
    return "latecut_" + token + "_"


def _path_aliases(path):
    """Matching forms for source paths from SampleTool and sidecar manifests."""
    values = {str(path)}
    if not str(path).startswith("root://"):
        values.add(os.path.abspath(os.path.expanduser(str(path))))
        values.add(os.path.normpath(str(path)))
    return values


def load_sidecar_manifest(path):
    with open(path, encoding="utf-8") as handle:
        manifest = json.load(handle)
    if manifest.get("format_version") != 1 or manifest.get("tree_name") != TREE_NAME:
        raise ValueError("%s is not a supported late-time sidecar manifest" % path)
    late_cut = float(manifest["late_time_cut"])
    prefix = sidecar_cut_prefix(late_cut)
    files = {}
    identity = []
    manifest_dir = os.path.dirname(os.path.abspath(path))
    for item in manifest.get("inputs", []):
        source = str(item["source"])
        side = str(item["sidecar"])
        if not side.startswith("root://") and not os.path.isabs(side):
            side = os.path.abspath(os.path.join(manifest_dir, side))
        for alias in _path_aliases(source):
            if alias in files and files[alias] != side:
                raise ValueError("source path %s maps to more than one sidecar" % source)
            files[alias] = side
        stat_info = None
        if not side.startswith("root://"):
            if not os.path.isfile(side):
                raise ValueError("sidecar file is missing: %s" % side)
            stat = os.stat(side)
            stat_info = [stat.st_size, getattr(stat, "st_mtime_ns", int(stat.st_mtime * 1e9))]
        identity.append([source, side, int(item.get("entries", -1)), stat_info])
    if not files:
        raise ValueError("sidecar manifest %s contains no source/sidecar pairs" % path)
    identity.sort(key=lambda item: item[0])
    namespace = hashlib.sha1(json.dumps([late_cut, identity], sort_keys=True).encode()).hexdigest()[:16]
    return {"manifest_path": os.path.abspath(path), "late_cut": late_cut, "prefix": prefix,
            "files": files, "namespace": namespace, "records": manifest.get("inputs", []),
            "compressed_mixdel": manifest.get("compressed_mixdel", False)}


def _sidecar_path(source, sidecar):
    for alias in _path_aliases(source):
        if alias in sidecar["files"]:
            return sidecar["files"][alias]
    raise ValueError("no sidecar in %s for configured input %s" %
                     (sidecar["manifest_path"], source))


def apply_sidecar_cuts(cfg, sidecar):
    """Rewrite skimmer-produced timing flags to this manifest's sidecar columns."""
    fields = set()
    bins = []
    for old_bin in cfg.bins:
        new_cuts = []
        for cut in old_bin.cuts:
            updated = cut
            for name in sorted(SIDECAR_OUTPUT_FIELDS, key=len, reverse=True):
                if re.search(r"\b" + re.escape(name) + r"\b", updated):
                    fields.add(name)
                    updated = re.sub(r"\b" + re.escape(name) + r"\b",
                                     "bfiLate_" + name, updated)
            new_cuts.append(updated)
        bins.append(BinConfig(old_bin.name, new_cuts))
    if MIX_PHOTON in fields and sidecar.get("records") and not sidecar.get("compressed_mixdel"):
        raise ValueError("This manifest lacks the compressed MixDel flag. Regenerate with makeLateTimeSidecars.py.")
    if not fields:
        raise ValueError("--sidecar-manifest was provided, but this config does not use any supported "
                         "late-time selection fields")
    cfg.bins = bins
    required_columns = sorted(fields)
    for record in sidecar["records"]:
        side_path = _sidecar_path(record["source"], sidecar)
        if not side_path.startswith("root://") and not os.path.isfile(side_path):
            raise ValueError("sidecar file is missing: %s" % side_path)
    return required_columns


# ============================================================================
# Sample catalog (single source of truth: MasterDict in src/SampleTool.cpp)
# ============================================================================

def _strip_cpp_comments(text):
    out, i, n, instr = [], 0, len(text), False
    while i < n:
        c = text[i]
        if instr:
            out.append(c)
            if c == "\\" and i + 1 < n:
                out.append(text[i + 1])
                i += 1
            elif c == '"':
                instr = False
        elif c == '"':
            instr = True
            out.append(c)
        elif text.startswith("//", i):
            while i < n and text[i] != "\n":
                i += 1
            continue
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j == -1 else j + 2
            continue
        else:
            out.append(c)
        i += 1
    return "".join(out)


def load_sample_catalog(sample_tool_cpp, samples_json=None):
    """Parse MasterDict[...] = {pathPrefix+"file", ...}; from SampleTool.cpp."""
    catalog = OrderedDict()
    if sample_tool_cpp and os.path.exists(sample_tool_cpp):
        with open(sample_tool_cpp) as f:
            text = _strip_cpp_comments(f.read())
        prefix = ""
        pat = re.compile(r'(?:string\s+)?pathPrefix\s*=\s*"([^"]*)"\s*;'
                         r'|MasterDict\["([^"]+)"\]\s*=\s*\{(.*?)\}\s*;', re.S)
        for m in pat.finditer(text):
            if m.group(1) is not None:
                prefix = m.group(1)
                continue
            files = []
            for it in re.finditer(r'(pathPrefix\s*\+\s*)?"([^"]*)"', m.group(3)):
                files.append((prefix if it.group(1) else "") + it.group(2))
            catalog[m.group(2)] = files
    if samples_json:
        with open(samples_json) as f:
            for k, v in json.load(f).items():
                catalog[k] = [v] if isinstance(v, str) else list(v)
    return catalog


# ============================================================================
# Year / run bin splitting (port of BuildFitInput helpers)
# ============================================================================

INCLUSIVE, RUN, YEAR = "inclusive", "run", "year"


def is_known_year(tok):
    return any(tok in yrs for yrs in RUNYR_MAP.values())


def resolve_bin_split(binname):
    pos = binname.rfind("_")
    if pos == -1 or pos + 1 >= len(binname):
        return (INCLUSIVE, "")
    suffix = binname[pos + 1:]
    if suffix in RUNYR_MAP:
        return (RUN, suffix)
    if is_known_year(suffix):
        return (YEAR, suffix)
    return (INCLUSIVE, "")


def data_year_token(procname):
    year = procname[-2:] if len(procname) >= 2 else ""
    return year if is_known_year(year) else ""


def signal_year_token(procname):
    pos = procname.rfind("_")
    if pos == -1 or pos + 1 >= len(procname):
        return ""
    year = procname[pos + 1:]
    return year if is_known_year(year) else ""


def strip_signal_year_token(procname, year):
    if not year:
        return procname
    pos = procname.rfind("_")
    return procname if pos == -1 else procname[:pos]


def should_add_to_bin(split, proc_year):
    mode, suffix = split
    if mode == INCLUSIVE:
        return True
    if not proc_year:
        return False
    if mode == YEAR:
        return suffix == proc_year
    return proc_year in RUNYR_MAP.get(suffix, [])


class Proc(object):
    """BFTool Process: raw count, weighted count, stat error (added in quadrature)."""
    __slots__ = ("n", "w", "err")

    def __init__(self, n=0, w=0.0, err=0.0):
        self.n, self.w, self.err = int(n), float(w), float(err)

    def add(self, o):
        self.n += o.n
        self.w += o.w
        self.err = math.sqrt(self.err * self.err + o.err * o.err)

    def as_list(self):
        return [self.n, self.w, self.err]


def add_or_merge(procs, name, proc):
    if name in procs:
        procs[name].add(proc)
    else:
        procs[name] = proc


# ============================================================================
# Output planning (port of the CLI/YAML override logic in main.cpp)
# ============================================================================

class Point(object):
    """One output JSON: a full set of reweighting parameters."""

    def __init__(self, path, tau_old=-1., tau_new=-1., z_old=.5, g_old=.5, z_new=.5, g_new=.5, auto=False,
                 mix=False):
        self.path = path
        self.tau_old, self.tau_new = tau_old, tau_new
        self.z_old, self.g_old, self.z_new, self.g_new = z_old, g_old, z_new, g_new
        self.auto = auto    # --auto-source: tau_old is chosen per mass point (auto_sources), not this one
        self.mix = mix      # --mix-sources: every ctau sample of a mass point combined (mixture_yield)

    @property
    def lifetime_reweight(self):
        return float(np.float32(self.tau_old)) != -1

    def with_source(self, tau_old):
        return Point(self.path, tau_old, self.tau_new, self.z_old, self.g_old, self.z_new, self.g_new)


# --auto-source: reweighting up from a sample's ctau by more than this factor gets a warning (the weights grow
# with the decay length; past 2x their variance is infinite).  Reweighting down is always bounded.
AUTO_SOURCE_WARN_RATIO = 1.5


def split_signal_key(subkey):
    """gogoGZ_1800_1750_1700_0p1[_<year>] -> ((mode, mGo, mN2, mN1, year), ctau in cm)."""
    t = subkey.split("_")
    return tuple(t[:4]) + ("_".join(t[5:]),), float(t[4].replace("p", "."))


def retag_signal_ctau(name, ctau):
    """gogoGZ_1800_1750_1700_20[_<year>] -> the same name with ctau_to_tag(ctau) as its ctau token."""
    t = name.split("_")
    t[4] = ctau_to_tag(ctau)
    return "_".join(t)


def auto_sources(subkeys, tau_new):
    """--auto-source: for each mass point (and year) among the signal keys, the one sample a target ctau is made
    from: the sample at exactly tau_new (used as is), else the closest one above it (reweighted down), else the
    longest one (reweighted up).  Returns {subkey: tau_old}, -1 for a sample used as is; others are left out."""
    groups = OrderedDict()
    for k in subkeys:
        g, c = split_signal_key(k)
        groups.setdefault(g, []).append((c, k))
    out = OrderedDict()
    for items in groups.values():
        items.sort()
        exact = [k for c, k in items if math.isclose(c, tau_new, rel_tol=1e-6)]
        if exact:
            out[exact[0]] = -1.
            continue
        above = [(c, k) for c, k in items if c > tau_new]
        c, k = above[0] if above else items[-1]
        out[k] = c
    return out


def log_auto_sources(subkeys, tau_new):
    """One line per mass point: where the ctau tau_new point comes from; warns on a large upward reweight."""
    for k, tau_old in auto_sources(subkeys, tau_new).items():
        if tau_old < 0:
            log("  ctau %s <- %s (sample used as is)" % (ctau_to_tag(tau_new), k))
            continue
        log("  ctau %s <- %s (reweighted %s)" % (ctau_to_tag(tau_new), k, "down" if tau_old > tau_new else "up"))
        if tau_new > AUTO_SOURCE_WARN_RATIO * tau_old:
            warn("ctau %s is reweighted up %.2gx from the %s cm sample %s (no longer sample to reweight down "
                 "from): expect large signal MC stat uncertainties" % (ctau_to_tag(tau_new), tau_new / tau_old,
                                                                      ctau_to_tag(tau_old), k))


# --mix-sources: all the ctau samples of one mass point (and year) make every target ctau together.  An event of
# sample j (generated at ctau_j, N_j = nTotEvts produced) gets
#     w = evtFillWgt_j * lumi * N_j f_new(c1, c2) / sum_i N_i f_i(c1, c2),     f_tau(c1, c2) = exp(-(c1+c2)/tau) / tau^2
# (c1, c2: the two N2 proper decay lengths, Xa_ctau/Xb_ctau).  The denominator is the density of the combined sample,
# so the weights are the target density over the combined one: unbiased, every sample contributes where it has
# events, no seam where the source changes, and the smallest weights (largest effective statistics) of any
# combination.  With one sample it is exactly the single-sample lifetime reweight.

def mix_groups(subkeys):
    """{(mode, mGo, mN2, mN1, year): [(ctau, subkey), ...] sorted by ctau}."""
    groups = OrderedDict()
    for k in subkeys:
        g, c = split_signal_key(k)
        groups.setdefault(g, []).append((c, k))
    return OrderedDict((g, sorted(v)) for g, v in groups.items())


def mixture_yield(parts, tau_new, dweights):
    """(count, sum w, sqrt(sum w^2)) of one bin from every ctau sample of one mass point and year.
    parts: [(rows, sig_lumi, tau_i, N_i)], rows as signal_yield takes them ([evtFillWgt, Xa_ctau, Xb_ctau, kind])."""
    logn = np.log(np.array([float(n) for _, _, _, n in parts]))
    taus = np.array([float(t) for _, _, t, _ in parts])
    n_tot, sw, sw2 = 0, 0.0, 0.0
    for j, (rows, lumi, _, _) in enumerate(parts):
        if rows.shape[0] == 0:
            continue
        if np.isnan(rows[:, 1]).any() or np.isnan(rows[:, 2]).any():
            raise RuntimeError("signal file has no Xa_ctau/Xb_ctau; cannot combine lifetime samples")
        s = rows[:, 1] + rows[:, 2]
        log_num = -s / tau_new - 2. * math.log(tau_new)
        log_den = np.logaddexp.reduce(logn[:, None] - s[None, :] / taus[:, None] - 2. * np.log(taus)[:, None], axis=0)
        w = rows[:, 0] * lumi * np.exp(logn[j] + log_num - log_den)
        w = w * dweights[rows[:, 3].astype(np.int64) + 1]
        n_tot += rows.shape[0]
        sw += float(np.sum(w))
        sw2 += float(np.sum(w * w))
    return n_tot, sw, math.sqrt(sw2)


def log_mix_sources(subkeys, tau_new):
    for g, items in mix_groups(subkeys).items():
        log("  ctau %s <- %s combined (%s cm samples)" % (ctau_to_tag(tau_new), "_".join(x for x in g if x),
                                                           ", ".join(ctau_to_tag(c) for c, _ in items)))


def _insert_suffix(filename, suffix):
    dot = filename.rfind(".")
    return filename + suffix if dot == -1 else filename[:dot] + suffix + filename[dot:]


def plan_points(cfg, args, output_dir):
    yaml_had_reweighting = cfg.sample_lifetime > 0
    yaml_had_decay = cfg.target_zrate >= 0 or cfg.target_grate >= 0

    auto = getattr(args, "auto_source", False)
    mix = getattr(args, "mix_sources", False)
    if mix and not auto:
        raise ValueError("--mix-sources combines the ctau samples per target ctau: give it with --auto-source")
    if auto and args.source_ctau is not None:
        raise ValueError("--auto-source picks the source ctau per target: drop --source-ctau")
    tau_old = args.source_ctau if args.source_ctau and args.source_ctau > 0 else cfg.sample_lifetime
    cli_targets = [x for group in (args.target_ctau or []) for x in group]
    if auto and not cli_targets and not yaml_had_reweighting:
        raise ValueError("--auto-source needs target ctau value(s): --target-ctau (or "
                         "lifetimeWeights.targetLifetime in the YAML)")
    if cli_targets:
        targets = cli_targets
        if not (tau_old > 0) and not auto:
            raise ValueError("--target-ctau needs a source ctau (--source-ctau or "
                             "lifetimeWeights.sampleLifetime in the YAML)")
    elif yaml_had_reweighting:
        targets = [cfg.target_lifetime]
    else:
        targets = [-1.]

    z_old = args.source_zrate if args.source_zrate is not None and args.source_zrate >= 0 else cfg.sample_zrate
    g_old = args.source_grate if args.source_grate is not None and args.source_grate >= 0 else cfg.sample_grate
    z_new = args.target_zrate if args.target_zrate is not None and args.target_zrate >= 0 else cfg.target_zrate
    g_new = args.target_grate if args.target_grate is not None and args.target_grate >= 0 else cfg.target_grate
    if (z_new < 0) != (g_new < 0):
        raise ValueError("give both --target-zrate and --target-grate (or neither)")
    if z_new < 0 and g_new < 0:  # SMS samples are generated at 50/50
        z_new = g_new = 0.5
    if z_old < 0:
        z_old = 0.5
    if g_old < 0:
        g_old = 0.5

    br_suffix = ""
    if not yaml_had_decay:
        br_suffix = "_Z%dG%d" % (int(math.floor(z_new * 100 + 0.5)), int(math.floor(g_new * 100 + 0.5)))

    points = []
    for tgt in targets:
        name = cfg.output_json
        # BFI.x suffixes _ctauN when --target-ctau is given and the YAML has no
        # lifetimeWeights block; a multi-point scan always needs distinct names.
        if cli_targets and (not yaml_had_reweighting or len(targets) > 1):
            name = _insert_suffix(name, "_ctau" + ctau_to_tag(tgt))
        name = _insert_suffix(name, br_suffix) if br_suffix else name
        if auto:
            points.append(Point(os.path.join(output_dir, name), -1., tgt, z_old, g_old, z_new, g_new, auto=True,
                                mix=mix))
            continue
        points.append(Point(os.path.join(output_dir, name), tau_old if tgt > 0 else -1., tgt,
                            z_old, g_old, z_new, g_new))
    return points


# ============================================================================
# Persistent caches
# ============================================================================

def _sha(*parts):
    return hashlib.sha1("|".join(parts).encode()).hexdigest()


class _Lock(object):
    def __init__(self, path):
        self.path, self.fh = path, None

    def __enter__(self):
        if fcntl is not None:
            self.fh = open(self.path, "a")
            fcntl.flock(self.fh, fcntl.LOCK_EX)
        return self

    def __exit__(self, *exc):
        if self.fh is not None:
            fcntl.flock(self.fh, fcntl.LOCK_UN)
            self.fh.close()


class YieldCache(object):
    """(input, cut) -> [count, sum(evtFillWgt), sum(evtFillWgt^2)] for data and background."""

    def __init__(self, cache_dir, enabled=True, refresh=False):
        self.dir, self.enabled, self.refresh = cache_dir, enabled, refresh
        self.path = os.path.join(cache_dir, "yields.json")
        self.units = {}
        self.new = {}
        if enabled:
            self.units = self._read()

    def _read(self):
        try:
            with open(self.path) as f:
                d = json.load(f)
            return d.get("units", {}) if d.get("version") == CACHE_VERSION else {}
        except (IOError, OSError, ValueError):
            return {}

    def get(self, unit_id, h):
        val = self.new.get(unit_id, {}).get("bins", {}).get(h)  # computed in this run
        if val is not None or not self.enabled or self.refresh:
            return val
        return self.units.get(unit_id, {}).get("bins", {}).get(h)

    def put(self, unit_id, desc, h, val):
        u = self.new.setdefault(unit_id, {"desc": desc, "bins": {}})
        u["bins"][h] = list(val)

    def flush(self):
        if not self.enabled or not self.new:
            return
        os.makedirs(self.dir, exist_ok=True)
        with _Lock(self.path + ".lock"):
            disk = self._read()
            for uid, u in self.new.items():
                disk.setdefault(uid, {"desc": u["desc"], "bins": {}})["bins"].update(u["bins"])
            tmp = "%s.%d.tmp" % (self.path, os.getpid())
            with open(tmp, "w") as f:
                json.dump({"version": CACHE_VERSION, "units": disk}, f)
            os.replace(tmp, self.path)
            self.units = disk
        # keep new entries readable via get(); they are now also on disk


class SignalCache(object):
    """file -> {valid, {cut hash: ndarray (N,4) of [evtFillWgt, Xa_ctau, Xb_ctau, kind]}}."""

    def __init__(self, cache_dir, enabled=True, refresh=False, recheck_invalid=False, namespace=None):
        self.dir, self.enabled, self.refresh = cache_dir, enabled, refresh
        self.recheck_invalid = recheck_invalid  # forget cached "invalid file" verdicts, validate again
        self.namespace = namespace
        self.mem = {}

    def _path(self, f):
        parts = (str(CACHE_VERSION), "sig%d" % SIGNAL_CACHE_VERSION, f)
        if self.namespace:
            parts += (self.namespace,)
        return os.path.join(self.dir, "sig_%s.npz" % _sha(*parts)[:20])

    def entry(self, f):
        if f in self.mem:
            return self.mem[f]
        e = {"valid": None, "rows": {}}
        p = self._path(f)
        if self.enabled and not self.refresh and os.path.exists(p):
            try:
                z = np.load(p, allow_pickle=False)
                e["valid"] = bool(z["__valid__"][0])
                e["rows"] = {k: z[k] for k in z.files if not k.startswith("__")}
                if self.recheck_invalid and not e["valid"]:
                    e["valid"] = None
            except Exception as ex:  # corrupt cache file: recompute
                warn("ignoring unreadable cache file %s (%s)" % (p, ex))
        self.mem[f] = e
        return e

    def save(self, f):
        if not self.enabled:
            return
        e = self.mem[f]
        os.makedirs(self.dir, exist_ok=True)
        p = self._path(f)
        tmp = "%s.%d.tmp.npz" % (p[:-4], os.getpid())
        arrays = dict(e["rows"])
        arrays["__valid__"] = np.array([1 if e["valid"] else 0])
        with _Lock(p + ".lock"):
            np.savez_compressed(tmp, **arrays)
            os.replace(tmp, p)

    # -- per-file metadata (sCrossSection, nTotEvts): only the .signorm.json sidecars need it ----------------
    def _meta_path(self, f):
        parts = (str(CACHE_VERSION), "meta%d" % SIGNAL_META_VERSION, f)
        if self.namespace:
            parts += (self.namespace,)
        return os.path.join(self.dir, "sigmeta_%s.json" % _sha(*parts)[:20])

    def meta(self, f):
        """{"xsec_pb": .., "nTotEvts": ..} of signal file f, or None if not read yet."""
        e = self.entry(f)
        if "meta" not in e:
            e["meta"] = None
            p = self._meta_path(f)
            if self.enabled and not self.refresh and os.path.exists(p):
                try:
                    with open(p) as fh:
                        e["meta"] = json.load(fh)
                except Exception as ex:  # corrupt cache file: read the file again
                    warn("ignoring unreadable cache file %s (%s)" % (p, ex))
        return e["meta"]

    def save_meta(self, f, meta):
        self.entry(f)["meta"] = meta
        if not self.enabled:
            return
        os.makedirs(self.dir, exist_ok=True)
        p = self._meta_path(f)
        tmp = "%s.%d.tmp" % (p, os.getpid())
        with _Lock(p + ".lock"):
            with open(tmp, "w") as fh:
                json.dump(meta, fh)
            os.replace(tmp, p)


# ============================================================================
# RDataFrame backend
# ============================================================================

class _YieldBooking(object):
    def __init__(self, books, weighted):
        self.books, self.weighted = books, weighted

    def triggers(self):
        return [next(iter(self.books.values()))[0]] if self.books else []

    def result(self):
        out = {}
        for h, (cnt, sw, sw2) in self.books.items():
            n = int(cnt.GetValue())
            out[h] = (n, float(sw.GetValue()), float(sw2.GetValue())) if self.weighted \
                else (n, float(n), float(n))
        return out


class _SignalBooking(object):
    def __init__(self, takes):
        self.takes = takes

    def triggers(self):
        return [next(iter(self.takes.values()))] if self.takes else []

    def result(self):
        out = {}
        for h, take in self.takes.items():
            vec = take.GetValue()
            n = int(vec.size())
            flat = itertools.chain.from_iterable(vec)
            out[h] = np.fromiter(flat, dtype=np.float64, count=4 * n).reshape(n, 4)
        return out


# One progress bar for every event loop of a batch.  The callbacks run on ROOT's worker
# threads, so they live in C++: a Python callback would take the GIL on every update.
_PROGRESS_CPP = r"""
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "ROOT/RDataFrame.hxx"
#include "ROOT/TThreadExecutor.hxx"

namespace bfi_progress {
using Clock = std::chrono::steady_clock;
std::atomic<unsigned long long> gDone{0};
unsigned long long gTotal = 0;
std::atomic<bool> gActive{false};
bool gTty = false;
int gLastDecile = 0;
std::mutex gMutex;
Clock::time_point gStart, gLast;

// Entries of `tree` summed over `files`, the files opened in parallel (xrootd round trips).
unsigned long long CountEntries(const std::vector<std::string> &files, const std::string &tree)
{
   if (files.empty())
      return 0;
   ROOT::TThreadExecutor pool; // shares the implicit-MT pool (a different size only warns)
   auto one = [&tree](const std::string &path) -> unsigned long long {
      std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
      if (!f || f->IsZombie()) {
         if (path.rfind("root://", 0) == 0)
            throw std::runtime_error("XRootD open failed for " + path +
                                     "; check EOS connectivity and credentials");
         return 0;
      }
      auto t = f->Get<TTree>(tree.c_str());
      if (!t && path.rfind("root://", 0) == 0)
         throw std::runtime_error("XRootD input " + path + " has no tree " + tree);
      return t ? t->GetEntries() : 0;
   };
   auto sum = [](const std::vector<unsigned long long> &v) {
      unsigned long long s = 0;
      for (auto x : v)
         s += x;
      return s;
   };
   return pool.MapReduce(one, files, sum);
}

// Caller holds gMutex.
void Draw(unsigned long long done, bool final)
{
   double frac = gTotal ? std::min(1.0, double(done) / gTotal) : 1.0;
   if (!gTty) { // log file: one line per 10%
      int decile = int(frac * 10);
      if (!final && decile <= gLastDecile)
         return;
      gLastDecile = decile;
   }
   double sec = std::chrono::duration<double>(Clock::now() - gStart).count();
   double rate = sec > 0 ? done / sec : 0;
   const int W = 30;
   std::string bar(W, '-');
   std::fill(bar.begin(), bar.begin() + int(frac * W), '#');
   char tail[64] = "";
   if (final)
      std::snprintf(tail, sizeof tail, "done in %.1fs", sec);
   else if (rate > 0)
      std::snprintf(tail, sizeof tail, "ETA %.0fs", (gTotal - std::min(done, gTotal)) / rate);
   std::fprintf(stderr, "%s  [%s] %5.1f%%  %.2fM/%.2fM evts  %.2fM evt/s  %-16s%s", gTty ? "\r" : "",
                bar.c_str(), 100 * frac, done / 1e6, gTotal / 1e6, rate / 1e6, tail,
                (final || !gTty) ? "\n" : "");
   std::fflush(stderr);
}

void Start(unsigned long long total, bool tty)
{
   std::lock_guard<std::mutex> lk(gMutex);
   gDone = 0;
   gTotal = total;
   gTty = tty;
   gLastDecile = 0;
   gStart = gLast = Clock::now();
   gActive = true;
   if (gTty) {
      std::fprintf(stderr, "\r  [%s]   0.0%%  %.2fM evts  starting (compiling cuts)...", std::string(30, '-').c_str(),
                   total / 1e6);
      std::fflush(stderr);
   }
}

void Add(unsigned long long n)
{
   if (!gActive)
      return;
   unsigned long long done = (gDone += n);
   std::unique_lock<std::mutex> lk(gMutex, std::try_to_lock);
   if (!lk.owns_lock())
      return;
   auto now = Clock::now();
   if (gTty && now - gLast < std::chrono::milliseconds(200))
      return;
   gLast = now;
   Draw(done, false);
}

// ok: the loops finished (the last partial chunks per thread are never reported, so draw the total).
void Stop(bool ok)
{
   std::lock_guard<std::mutex> lk(gMutex);
   if (!gActive)
      return;
   gActive = false;
   if (ok)
      Draw(gTotal, true);
   else if (gTty)
      std::fprintf(stderr, "\n");
}

void Attach(ROOT::RDF::RResultPtr<ULong64_t> &count, unsigned long long every)
{
   count.OnPartialResultSlot(every, [every](unsigned int, ULong64_t &) { Add(every); });
}
} // namespace bfi_progress
"""


class RDFBackend(object):
    """
    Books everything for one input as a single event loop.  Cuts are applied as a
    prefix tree of chained Filters, so a cut shared by many bins (baseline, cleaning,
    kinematics, channel...) is JIT-compiled once and evaluated once per event, and
    later cuts only run on events that survived the earlier ones (same short-circuit
    as the '(a) && (b) && ...' expression BFI.x builds).
    """

    def __init__(self, threads=0, sidecar=None, sidecar_fields=None, progress=True):
        import ROOT
        self.ROOT = ROOT
        self.sidecar = sidecar
        self.sidecar_fields = sorted(set(sidecar_fields or []))
        ROOT.gROOT.SetBatch(True)
        if threads != 1:
            if threads > 0:
                ROOT.ROOT.EnableImplicitMT(threads)
            else:
                ROOT.ROOT.EnableImplicitMT()
        self._typed_sum = True
        self._progress = False
        self._pending = []   # (entries, Count handle) of every frame booked since the last run()
        self._frames = []    # keep source and friend TChains alive until their RDF event loops finish
        # On macOS the optional helper can fail while materializing libc++ /
        # TThreadExecutor symbols and leave Cling unusable for later RDF work.
        # Do not attempt that declaration: a caught exception is too late.
        if progress and sys.platform != "darwin":
            try:
                declared = ROOT.gInterpreter.Declare(_PROGRESS_CPP)
                self._progress = declared is not False and hasattr(ROOT, "bfi_progress")
            except Exception:
                pass
            if not self._progress:
                warn("progress bar unavailable (could not compile its C++ helper); continuing without it")
        elif progress:
            log("C++ progress bar disabled on macOS; input/batch completion messages remain enabled")

    # -- helpers ------------------------------------------------------------
    def _frame(self, files):
        if self.sidecar:
            chain = self.ROOT.TChain(TREE_NAME)
            friend = self.ROOT.TChain(TREE_NAME)
            for source in files:
                side = _sidecar_path(source, self.sidecar)
                if chain.Add(str(source)) == 0:
                    raise RuntimeError("could not add source skim to TChain: %s" % source)
                if friend.Add(str(side)) == 0:
                    raise RuntimeError("could not add sidecar to friend TChain: %s" % side)
            if chain.GetEntries() != friend.GetEntries():
                raise RuntimeError("source/friend entry totals differ (%d vs %d) for %d source file(s)"
                                   % (chain.GetEntries(), friend.GetEntries(), len(files)))
            if not chain.AddFriend(friend, SIDECAR_ALIAS):
                raise RuntimeError("could not attach late-time sidecar friend tree")
            self._frames.append((chain, friend))
            df = self.ROOT.RDataFrame(chain)
            for name in self.sidecar_fields:
                df = df.Define("bfiLate_" + name,
                               "%s.%s%s" % (SIDECAR_ALIAS, self.sidecar["prefix"], name))
            if self._progress:
                vec = self.ROOT.std.vector("string")()
                for f in files:
                    vec.push_back(f)
                n = int(self.ROOT.bfi_progress.CountEntries(vec, TREE_NAME))
                cnt = df.Count()
                self.ROOT.bfi_progress.Attach(cnt, max(1000, min(100000, n // 500)))
                self._pending.append((n, cnt))
            return df
        vec = self.ROOT.std.vector("string")()
        for f in files:
            vec.push_back(f)
        df = self.ROOT.RDataFrame(TREE_NAME, vec)
        if self._progress:
            n = int(self.ROOT.bfi_progress.CountEntries(vec, TREE_NAME))
            cnt = df.Count()
            # ~500 updates per input; a thread's last partial chunk goes unreported, hence the cap
            self.ROOT.bfi_progress.Attach(cnt, max(1000, min(100000, n // 500)))
            self._pending.append((n, cnt))
        return df

    def _sum(self, node, col):
        if self._typed_sum:  # typed call avoids a JIT compile per action
            try:
                return node.Sum["double"](col)
            except Exception:
                self._typed_sum = False
        return node.Sum(col)

    @staticmethod
    def _cut_nodes(df, bins):
        """bins: {key: [cut strings]} -> {key: RNode after all its cuts} via a prefix tree."""
        tree, out = {}, {}
        requested = {name for cuts in bins.values() for cut in cuts for name in cut_names(cut)}
        df = define_rdf(df, requested)
        for key, cuts in bins.items():
            node, level = df, tree
            for c in cuts:
                if c not in level:
                    level[c] = (node.Filter(c), {})
                node, level = level[c]
            out[key] = node
        return out

    # -- API ------------------------------------------------------------------
    def branch_names(self, path):
        """Branch/leaf names of TREE_NAME in `path`, or None if it cannot be read (left to later warnings)."""
        f = self.ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            if str(path).startswith("root://"):
                raise RuntimeError(
                    "XRootD open failed for %s; check the XRootD client, credentials, "
                    "and EOS availability. No /eos FUSE fallback is used." % path
                )
            return None
        try:
            t = f.Get(TREE_NAME)
            if not t:
                if str(path).startswith("root://"):
                    raise RuntimeError("XRootD input %s has no tree %s" % (path, TREE_NAME))
                return None
            names = set(b.GetName() for b in t.GetListOfBranches()) | \
                set(l.GetName() for l in t.GetListOfLeaves())
        finally:
            f.Close()
        if not self.sidecar:
            return names
        side_path = _sidecar_path(path, self.sidecar)
        sf = self.ROOT.TFile.Open(side_path)
        if not sf or sf.IsZombie():
            raise RuntimeError("could not open sidecar %s for source %s" % (side_path, path))
        try:
            st = sf.Get(TREE_NAME)
            if not st:
                raise RuntimeError("sidecar %s has no tree %s" % (side_path, TREE_NAME))
            source_entries = int(self._entry_count(path))
            side_entries = int(st.GetEntries())
            if source_entries != side_entries:
                raise RuntimeError("source/friend entry counts differ for %s (%d vs %d)"
                                   % (path, source_entries, side_entries))
            index_branch = self.sidecar["prefix"] + "source_entry"
            if not st.GetBranch(index_branch):
                raise RuntimeError("sidecar %s has no alignment branch %s" % (side_path, index_branch))
            for entry, expected in ((0, 0), (max(0, side_entries - 1), max(0, side_entries - 1))):
                if side_entries and st.GetEntry(entry) <= 0:
                    raise RuntimeError("could not read sidecar alignment entry %d in %s" % (entry, side_path))
                leaf = st.GetLeaf(index_branch)
                if side_entries and (not leaf or int(leaf.GetValue()) != expected):
                    raise RuntimeError("sidecar source-entry alignment is invalid at entry %d in %s" %
                                       (entry, side_path))
            side_names = set(b.GetName() for b in st.GetListOfBranches())
            missing = [self.sidecar["prefix"] + name for name in self.sidecar_fields
                       if self.sidecar["prefix"] + name not in side_names]
            if missing:
                raise RuntimeError("sidecar %s lacks required branches: %s" %
                                   (side_path, ", ".join(missing)))
            names.update("bfiLate_" + name for name in self.sidecar_fields)
            return names
        finally:
            sf.Close()

    def _entry_count(self, path):
        f = self.ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            raise RuntimeError("could not open source skim %s" % path)
        try:
            t = f.Get(TREE_NAME)
            if not t:
                raise RuntimeError("source skim %s has no tree %s" % (path, TREE_NAME))
            return t.GetEntries()
        finally:
            f.Close()

    def signal_valid(self, path):
        f = self.ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            if str(path).startswith("root://"):
                raise RuntimeError(
                    "XRootD open failed for %s; check the XRootD client, credentials, "
                    "and EOS availability. No /eos FUSE fallback is used." % path
                )
            warn("Signal file %s could not be opened. Skipping (not cached, retried next run)..." % path)
            return None  # possibly transient (xrootd): must not be cached as invalid
        try:
            t = f.Get(CONFIG_TREE_NAME)
            if not t:
                if str(path).startswith("root://"):
                    raise RuntimeError("XRootD input %s has no %s" % (path, CONFIG_TREE_NAME))
                warn("Signal file %s has no %s. Skipping..." % (path, CONFIG_TREE_NAME))
                return False
            t.GetEntry(0)
            if int(getattr(t, "nTotEvts", 0)) == 0:
                warn("sample %s has bad weights (nTotEvts == 0). Skipping..." % path)
                return False
            return True
        finally:
            f.Close()

    def signal_meta(self, path):
        """sCrossSection [pb] and nTotEvts from the first entry of the config tree (as BFI.x reads them).  The
        skimmer copies nTotEvts from EventCount.txt, so both describe the whole generated sample, not the skim.
        None if the file cannot be read (not cached: retried next run)."""
        f = self.ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            if str(path).startswith("root://"):
                raise RuntimeError(
                    "XRootD open failed for %s; check the XRootD client, credentials, "
                    "and EOS availability. No /eos FUSE fallback is used." % path
                )
            warn("Signal file %s could not be opened to read its cross section" % path)
            return None
        try:
            t = f.Get(CONFIG_TREE_NAME)
            if not t or t.GetEntries() == 0:
                if str(path).startswith("root://"):
                    raise RuntimeError("XRootD input %s has no readable %s entries" %
                                       (path, CONFIG_TREE_NAME))
                return None
            t.GetEntry(0)
            return {"xsec_pb": float(getattr(t, "sCrossSection")), "nTotEvts": float(getattr(t, "nTotEvts"))}
        finally:
            f.Close()

    def book_yields(self, files, bins, weighted):
        df = self._frame(files)
        if weighted:
            df = df.Define("bfi_w", "double(evtFillWgt)").Define("bfi_w2", "bfi_w*bfi_w")
        books = {}
        for h, node in self._cut_nodes(df, bins).items():
            books[h] = (node.Count(),
                        self._sum(node, "bfi_w") if weighted else None,
                        self._sum(node, "bfi_w2") if weighted else None)
        return _YieldBooking(books, weighted)

    def signal_is_fastsim(self, path):
        """sMCType == 2 in the skim's config tree (same test as BFI.x LoadSig_KeyValue)."""
        f = self.ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            if str(path).startswith("root://"):
                raise RuntimeError(
                    "XRootD open failed for %s; check the XRootD client, credentials, "
                    "and EOS availability. No /eos FUSE fallback is used." % path
                )
            return False
        try:
            t = f.Get(CONFIG_TREE_NAME)
            if not t or not t.GetBranch("sMCType"):
                if str(path).startswith("root://") and not t:
                    raise RuntimeError("XRootD input %s has no %s" % (path, CONFIG_TREE_NAME))
                return False
            t.GetEntry(0)
            return int(t.sMCType) == 2
        finally:
            f.Close()

    def book_signal(self, path, bins):
        if self.signal_is_fastsim(path):
            log("  %s is FastSim (sMCType == 2): Trigger_* requirements will be dropped" % path)
            bins = OrderedDict((h, [_TRIGGER_TERM.sub("true", c) for c in cuts])
                               for h, cuts in bins.items())
        df = self._frame([path])
        cols = set(str(c) for c in df.GetColumnNames())
        for need in ("evtFillWgt", "Evt_isZZ", "Evt_isGZ", "Evt_isGG"):
            if need not in cols:
                raise RuntimeError("%s has no branch %s" % (path, need))
        nan = 'std::nan("")'
        xa = "double(Xa_ctau)" if "Xa_ctau" in cols else nan  # only needed for lifetime reweighting
        xb = "double(Xb_ctau)" if "Xb_ctau" in cols else nan
        kind = "(Evt_isGG ? 2.0 : (Evt_isGZ ? 1.0 : (Evt_isZZ ? 0.0 : -1.0)))"
        df = df.Define("bfi_row", "ROOT::VecOps::RVec<double>{double(evtFillWgt), %s, %s, %s}"
                       % (xa, xb, kind))
        takes = {}
        for h, node in self._cut_nodes(df, bins).items():
            takes[h] = node.Take["ROOT::VecOps::RVec<double>"]("bfi_row")
        return _SignalBooking(takes)

    def run(self, bookings):
        """Run the event loops of several inputs together (ROOT >= 6.26), else lazily."""
        handles = [t for b in bookings for t in b.triggers()]
        pending, self._pending = self._pending, []
        bar = self.ROOT.bfi_progress if self._progress and handles else None
        if bar:
            bar.Start(sum(n for n, _ in pending), sys.stderr.isatty())
        ok = False
        try:
            if len(handles) > 1 and hasattr(self.ROOT.RDF, "RunGraphs"):
                try:
                    self.ROOT.RDF.RunGraphs(handles)
                    ok = True
                except Exception:
                    # Not usable with this ROOT/cppyy: each loop then runs on first result
                    # access instead.  A genuine I/O error is raised again there.
                    pass
            elif handles:
                handles[0].GetValue()   # one input, or no RunGraphs: run now, so the bar tracks it
                for h in handles[1:]:
                    h.GetValue()
                ok = True
        finally:
            if bar:
                bar.Stop(ok)
            self._frames = []


# ============================================================================
# Pipeline
# ============================================================================

class Unit(object):
    """One cached input: a background file, a signal file or a data key (chain of files)."""

    def __init__(self, kind, name, files, hashes, cache_namespace=None):
        self.kind, self.name, self.files = kind, name, files
        self.hashes = hashes  # cut hashes this input is needed for
        if cache_namespace:
            self.id = _sha(kind, TREE_NAME, ",".join(sorted(files)), cache_namespace)
        else:
            self.id = _sha(kind, TREE_NAME, ",".join(sorted(files)))
        self.desc = "%s %s" % (kind, name)


class Inputs(object):
    """Everything the config needs to read, independent of any ctau/BR point."""

    def __init__(self, cfg, catalog, lumi, unblind, cache_namespace=None):
        cfg.validation_data_bins = validation_data_bins(cfg)
        self.cfg, self.lumi, self.unblind = cfg, lumi, unblind
        self.cache_namespace = cache_namespace
        bins = OrderedDict((b.name, b) for b in cfg.bins)
        self.bins = bins
        self.cuts_by_hash = OrderedDict((b.hash, b.cuts) for b in cfg.bins)
        all_hashes = set(b.hash for b in cfg.bins)

        self.bkg_units, self.data_units, self.sig_units = [], [], OrderedDict()
        for key in cfg.backgrounds:
            if key not in catalog:
                print("Bkg: %s not found ... skipping ..." % key)
                continue
            for i, f in enumerate(catalog[key]):
                self.bkg_units.append(Unit("bkg", "%s_%d" % (key, i), [f], set(all_hashes), cache_namespace))

        if not cfg.mc_closure:
            for key in cfg.data:
                if key not in catalog:
                    print("Data sample: %s not found ... skipping ..." % key)
                    continue
                yr = data_year_token(key)
                need = set(b.hash for b in cfg.bins
                           if should_add_to_bin(resolve_bin_split(b.name), yr)
                           and not data_bin_is_blinded(cfg, b.name, unblind))
                self.data_units.append(Unit("data", key, catalog[key], need, cache_namespace))

        by_file = OrderedDict()  # signal file -> Unit (union of needed bins over its subkeys)
        for key in cfg.signals:
            if key not in catalog:
                print("Sig: %s not found ... skipping ..." % key)
                continue
            yr = signal_year_token(key)     # LumiMap::SignalYearToken: a known year after the last underscore
            if yr and yr not in cfg.sig_lumi:
                print("Lumi for year %s not specified in yaml. Setting to overall luminosity %g"
                      % (yr, lumi))
            sig_lumi = cfg.sig_lumi.get(yr, lumi) if yr else lumi
            for f in catalog[key]:
                subkey = get_signal_tokens(f) + ("_" + yr if yr else "")
                proc_year = signal_year_token(subkey)
                need = set(b.hash for b in cfg.bins
                           if should_add_to_bin(resolve_bin_split(b.name), proc_year))
                if f not in by_file:
                    by_file[f] = Unit("sig", subkey, [f], set(), cache_namespace)
                by_file[f].hashes |= need
                other = self.sig_units.get(subkey)
                if other is not None and other[0].files[0] != f:
                    raise ValueError(
                        "two different signal files map to the same process key %s:\n    %s\n    %s\n"
                        "BFI.x would silently keep only one.  The ctau (or another) token of the file "
                        "name is not recognised by BFTool::GetSignalTokens/NormalizeCtauToken "
                        "(it only looks at tokens starting with 'ct')."
                        % (subkey, other[0].files[0], f))
                self.sig_units[subkey] = (by_file[f], sig_lumi)
        self.sig_files = by_file

    # -- cache bookkeeping ------------------------------------------------------
    def missing_yields(self, ycache):
        out = []
        for u in self.bkg_units + self.data_units:
            miss = [h for h in u.hashes if ycache.get(u.id, h) is None]
            if miss:
                out.append((u, miss))
        return out

    def missing_signal(self, scache):
        out = []
        for f, u in self.sig_files.items():
            e = scache.entry(f)
            if e["valid"] is False:
                continue
            miss = [h for h in u.hashes if h not in e["rows"]]
            if e["valid"] is None or miss:
                out.append((u, miss))
        return out

    def count(self, units):
        return sum(len(u.hashes) for u in units)


_STRING_LIT = re.compile(r'"(?:\\.|[^"\\])*"')
_IDENT = re.compile(r'(?<!\w)(?<!\.)(?<!::)(?<!->)([A-Za-z_]\w*)\b(?!\s*\()')  # not calls, members, scoped names
_NOT_BRANCH = frozenset("true false nullptr NULL std ROOT double float int long short char bool "
                        "unsigned signed size_t sizeof".split())


def cut_names(cut):
    """Names in a cut expression that RDataFrame will look up as tree branches."""
    return set(n for n in _IDENT.findall(_STRING_LIT.sub('""', cut)) if n not in _NOT_BRANCH)


def check_branches(backend, jobs, cuts_by_hash):
    """
    jobs: [(unit, hashes)] about to be read.  Raise ValueError naming the inputs whose tree
    lacks a branch the cuts use, instead of RDataFrame's JIT error.  Only the first file of an
    input is opened (RDataFrame takes its schema from it too).
    """
    branch_names = getattr(backend, "branch_names", None)
    if branch_names is None:
        return
    seen, bad = {}, []
    for u, miss in jobs:
        if u.files[0] not in seen:
            seen[u.files[0]] = branch_names(u.files[0])
        have = seen[u.files[0]]
        if have is None:
            continue
        used = set()
        for h in miss:
            for c in cuts_by_hash[h]:
                used |= cut_names(c)
        flags = used.intersection(STORED_FLAGS)
        used.difference_update(flags)
        used.update(mixed_inputs(flags))
        lacking = sorted(used - have)
        if lacking:
            bad.append((u, lacking))
    if bad:
        lines = ["cuts use names that are not branches of %s in %d input(s) (first file of each checked):"
                 % (TREE_NAME, len(bad))]
        for u, lacking in bad:
            lines.append("  %s  %s\n      missing: %s" % (u.desc, u.files[0], ", ".join(lacking)))
        lines.append("Point these samples at a skim that has the branches, or change the cuts "
                     "(--no-preflight skips this check).")
        raise ValueError("\n".join(lines))


def process_yields(inputs, ycache, backend_factory, batch):
    todo = inputs.missing_yields(ycache)
    total = inputs.count(inputs.bkg_units + inputs.data_units)
    nmiss = sum(len(m) for _, m in todo)
    log("data+bkg : %d (input,bin) pairs, %d cached, %d to process in %d input(s)"
        % (total, total - nmiss, nmiss, len(todo)))
    if not todo:
        return
    backend = backend_factory()
    for i in range(0, len(todo), batch):
        t0 = time.time()
        chunk = todo[i:i + batch]
        bookings = [backend.book_yields(u.files, OrderedDict((h, inputs.cuts_by_hash[h]) for h in miss),
                                        u.kind == "bkg") for u, miss in chunk]
        backend.run(bookings)
        for (u, miss), bk in zip(chunk, bookings):
            for h, val in bk.result().items():
                ycache.put(u.id, u.desc, h, val)
        ycache.flush()
        log("  [%d/%d] %s  (%.1fs)" % (min(i + batch, len(todo)), len(todo),
                                       ", ".join(u.name for u, _ in chunk), time.time() - t0))


def process_signal(inputs, scache, backend_factory, batch):
    todo = inputs.missing_signal(scache)
    total = inputs.count(inputs.sig_files.values())
    nmiss = sum(len(m) for _, m in todo)
    log("signal   : %d (file,bin) pairs, %d cached, %d to process in %d file(s)"
        % (total, total - nmiss, nmiss, len(todo)))
    skipped = [u.name for f, u in inputs.sig_files.items() if scache.entry(f)["valid"] is False]
    if skipped:
        warn("%d signal file(s) are cached as invalid and skipped: %s  (use --recheck-invalid "
             "to validate them again)" % (len(skipped), ", ".join(skipped)))
    if not todo:
        return
    backend = backend_factory()
    for u, _ in todo:
        e = scache.entry(u.files[0])
        if e["valid"] is None:
            e["valid"] = backend.signal_valid(u.files[0])
            if e["valid"] is not None:
                scache.save(u.files[0])
            if e["valid"]:      # the file is being opened anyway: read what the .signorm.json sidecar needs
                read_signal_meta(backend, scache, u.files[0])
    todo = [(u, [h for h in u.hashes if h not in scache.entry(u.files[0])["rows"]])
            for u, _ in todo if scache.entry(u.files[0])["valid"]]
    todo = [(u, m) for u, m in todo if m]
    for i in range(0, len(todo), batch):
        t0 = time.time()
        chunk = todo[i:i + batch]
        bookings = [backend.book_signal(u.files[0], OrderedDict((h, inputs.cuts_by_hash[h]) for h in miss))
                    for u, miss in chunk]
        backend.run(bookings)
        for (u, _), bk in zip(chunk, bookings):
            e = scache.entry(u.files[0])
            e["rows"].update(bk.result())
            scache.save(u.files[0])
        log("  [%d/%d] %s  (%.1fs)" % (min(i + batch, len(todo)), len(todo),
                                       ", ".join(u.name for u, _ in chunk), time.time() - t0))


def read_signal_meta(backend, scache, f):
    reader = getattr(backend, "signal_meta", None)
    if reader is None:      # a backend that cannot tell (test doubles): remembered, so it is not asked again
        scache.save_meta(f, {"xsec_pb": None, "nTotEvts": None})
        return
    m = reader(f)
    if m is not None:
        scache.save_meta(f, m)


def process_signal_meta(inputs, scache, backend_factory):
    """sCrossSection/nTotEvts of the valid signal files whose cache predates them (new files get them while
    being validated in process_signal); opens nothing when every file has them."""
    todo = [f for f in inputs.sig_files if scache.entry(f)["valid"] and scache.meta(f) is None]
    if not todo:
        return
    log("signal   : reading the cross section of %d cached file(s) for the .signorm.json sidecar" % len(todo))
    backend = backend_factory()
    for f in todo:
        read_signal_meta(backend, scache, f)


# ============================================================================
# Assembly (port of BuildFitInput::Construct/Add*BinObjects + JSONFactory)
# ============================================================================

def signal_yield(rows, lumi, point, dweights):
    """(count, sum evtrwt, sqrt(sum evtrwt^2)) for one file/bin under one reweighting point."""
    n = rows.shape[0]
    if n == 0:
        return 0, 0.0, 0.0
    w = rows[:, 0] * lumi                                   # evtwt
    if point.lifetime_reweight:
        if np.isnan(rows[:, 1]).any():
            raise RuntimeError("signal file has no Xa_ctau/Xb_ctau; cannot reweight lifetime")
        w = w * lifetime_weight(rows[:, 1], point.tau_old, point.tau_new).astype(np.float64)
        w = w * lifetime_weight(rows[:, 2], point.tau_old, point.tau_new).astype(np.float64)
    w = w * dweights[rows[:, 3].astype(np.int64) + 1]       # decayWeight
    return n, float(np.sum(w)), math.sqrt(float(np.sum(w * w)))


def valid_signal_keys(inputs, scache):
    return [k for k, (u, _) in inputs.sig_units.items() if scache.entry(u.files[0])["valid"]]


# Signal modes without a Z/photon decay (T5HH: N2 -> H N1; split SUSY: gluino -> q qbar N1).  Their events carry
# none of Evt_isZZ/GZ/GG, which the Z/photon BR table weights 0, so they take a unit decay weight instead and refuse
# a BR reweighting.
NO_DECAY_BR_MODES = ("gogoHH", "gogoQQ")
UNIT_DECAY_WEIGHTS = np.ones(4)


def assemble(inputs, point, ycache, scache):
    cfg, lumi = inputs.cfg, inputs.lumi
    dweights = decay_weights(point.z_old, point.z_new, point.g_old, point.g_new)
    br_reweighted = (point.z_new, point.g_new) != (point.z_old, point.g_old)
    sig_memo = {}
    valid_sig = valid_signal_keys(inputs, scache)
    # --auto-source: only each mass point's source sample, each with its own tau_old
    srcs = None
    mix_members = {}        # --mix-sources: representative subkey -> every subkey of its mass point and year
    if point.auto and point.mix:
        srcs = OrderedDict()
        for items in mix_groups(valid_sig).values():
            srcs[items[0][1]] = point
            mix_members[items[0][1]] = [k for _, k in items]
    elif point.auto:
        srcs = OrderedDict((k, point.with_source(t)) for k, t in auto_sources(valid_sig, point.tau_new).items())

    def sig_val(subkey, h):
        key = (subkey, h)
        if key not in sig_memo:
            unit, sig_lumi = inputs.sig_units[subkey]
            e = scache.entry(unit.files[0])
            dw = dweights
            if subkey.split("_")[0] in NO_DECAY_BR_MODES:
                if br_reweighted:
                    raise RuntimeError("%s has no Z/photon decay: a Z/photon BR reweighting (Z%gG%g -> Z%gG%g) does not "
                                       "apply to it; run it without --target-zrate/--target-grate or --scan br="
                                       % (subkey, point.z_old, point.g_old, point.z_new, point.g_new))
                dw = UNIT_DECAY_WEIGHTS
            if subkey in mix_members:
                parts = []
                for k in mix_members[subkey]:
                    u, lum = inputs.sig_units[k]
                    ntot = (scache.meta(u.files[0]) or {}).get("nTotEvts")
                    if not ntot:
                        raise RuntimeError("--mix-sources needs nTotEvts of %s (not in the signal cache)" % u.files[0])
                    parts.append((scache.entry(u.files[0])["rows"][h], lum, split_signal_key(k)[1], ntot))
                sig_memo[key] = mixture_yield(parts, point.tau_new, dw)
            else:
                sig_memo[key] = signal_yield(e["rows"][h], sig_lumi, point if srcs is None else srcs[subkey], dw)
        return sig_memo[key]

    out = {}

    def put(binname, proc, p):
        out.setdefault(binname, {})[proc] = p.as_list()

    for b in cfg.bins:
        split = resolve_bin_split(b.name)

        combined = OrderedDict()                            # background, summed by process prefix
        for u in inputs.bkg_units:
            n, sw, sw2 = ycache.get(u.id, b.hash)
            add_or_merge(combined, u.name.split("_")[0],
                         Proc(n, lumi * sw, lumi * math.sqrt(sw2)))

        data_procs = OrderedDict()
        if cfg.mc_closure:
            total = Proc()
            for p in combined.values():
                total.add(p)
            total_name = "totalData"
        else:
            total, total_name = Proc(), "data"
            for u in inputs.data_units:
                if not should_add_to_bin(split, data_year_token(u.name)):
                    continue
                if data_bin_is_blinded(cfg, b.name, inputs.unblind):
                    p = Proc(0, BLIND_YIELD, BLIND_YIELD)
                else:
                    n = ycache.get(u.id, b.hash)[0]
                    p = Proc(n, n, 0.0)   # BFI.x data staterror is 0 (data_evtwt is never filled)
                total.add(p)
                add_or_merge(data_procs, u.name, p)

        sigs = OrderedDict()
        for subkey in valid_sig:
            if srcs is not None and subkey not in srcs:
                continue
            proc_year = signal_year_token(subkey)
            if not should_add_to_bin(split, proc_year):
                continue
            name = subkey
            if split[0] in (INCLUSIVE, RUN):
                name = strip_signal_year_token(subkey, proc_year)
            if srcs is not None:
                name = retag_signal_ctau(name, point.tau_new)
            add_or_merge(sigs, name, Proc(*sig_val(subkey, b.hash)))

        for name, p in data_procs.items():
            put(b.name, name, p)
        if not (cfg.mc_closure and cfg.mc_closure_background_mode == "combined"):
            for name, p in combined.items():
                put(b.name, name, p)
        for name, p in sigs.items():
            put(b.name, name if point.auto else reweighted_signal_name(name, point.tau_old, point.tau_new), p)
        put(b.name, total_name, total)
    return out


def signal_norm_path(json_path):
    """Name_Z50G50.json -> Name_Z50G50.signorm.json"""
    return _insert_suffix(json_path, ".signorm")


def signal_norms(inputs, point, scache):
    """The .signorm.json content for `point`.  One entry per signal process, named as assemble names it in an
    inclusive bin (no year token; a year-split bin's name carries one, strip it to look the entry up):

      produced             events produced = sum over the year keys merged into the process of
                           sCrossSection [pb] * 1000 * lumi [fb^-1]; None if a file's cross section is unknown.
                           evtFillWgt sums to sCrossSection*1000 over the generated sample, so yield / produced
                           is the efficiency.  The ctau/BR reweighting keeps that sum on average (BR: exactly),
                           so the same number serves every point.
      nTotEvts             sum of nTotEvts over the same keys (raw count / nTotEvts cross-checks the efficiency
                           of a point that is not reweighted)
      lifetime_reweighted  False when the ctau is the sample's own (a generated point)
      source_ctau          ctau [cm] of every contributing sample
      terms                every contributing file: key, file, xsec_pb, lumi_fb, nTotEvts
                           For a mixture, produced is counted once per year, while nTotEvts
                           and terms include every generated sample in that year.
    """
    valid = valid_signal_keys(inputs, scache)
    mix_members = {}
    if point.auto and point.mix:    # one entry per mass point and year, marked reweighted (all samples combined)
        srcs = OrderedDict()
        for items in mix_groups(valid).values():
            representative = items[0][1]
            srcs[representative] = 1.
            mix_members[representative] = [key for _, key in items]
    else:
        srcs = auto_sources(valid, point.tau_new) if point.auto else None
    sigs = OrderedDict()
    for subkey in valid:
        if srcs is not None and subkey not in srcs:
            continue
        unit, sig_lumi = inputs.sig_units[subkey]
        year = signal_year_token(subkey)
        name = strip_signal_year_token(subkey, year)
        if srcs is not None:
            name = retag_signal_ctau(name, point.tau_new)
            reweighted = srcs[subkey] >= 0
        else:
            name = reweighted_signal_name(name, point.tau_old, point.tau_new)
            reweighted = point.lifetime_reweight
        members = mix_members.get(subkey, [subkey])
        member_terms = []
        for member in members:
            source_unit, source_lumi = inputs.sig_units[member]
            source_meta = scache.meta(source_unit.files[0]) or {}
            member_terms.append(OrderedDict([("key", member), ("file", source_unit.files[0]),
                                             ("xsec_pb", source_meta.get("xsec_pb")),
                                             ("lumi_fb", source_lumi),
                                             ("nTotEvts", source_meta.get("nTotEvts"))]))
        xsecs = [term["xsec_pb"] for term in member_terms]
        if len(members) > 1 and all(x is not None for x in xsecs):
            if any(not math.isclose(float(x), float(xsecs[0]), rel_tol=1e-5) for x in xsecs[1:]):
                raise ValueError("mixed lifetime samples have inconsistent cross sections: %s" % members)
        if len(members) > 1 and any(not math.isclose(float(term["lumi_fb"]), float(sig_lumi))
                                     for term in member_terms):
            raise ValueError("mixed lifetime samples have inconsistent luminosities: %s" % members)
        xsec = xsecs[0]
        s = sigs.get(name)
        if s is None:
            s = sigs[name] = OrderedDict([("produced", 0.0), ("nTotEvts", 0.0), ("lifetime_reweighted", False),
                                          ("source_ctau", []), ("terms", [])])
        s["terms"].extend(member_terms)
        s["source_ctau"].extend(split_signal_key(member)[1] for member in members)
        s["lifetime_reweighted"] = s["lifetime_reweighted"] or bool(reweighted)
        if xsec is None or s["produced"] is None:
            s["produced"] = None
        else:
            s["produced"] += xsec * 1000. * sig_lumi
        if any(term["nTotEvts"] is None for term in member_terms) or s["nTotEvts"] is None:
            s["nTotEvts"] = None
        else:
            s["nTotEvts"] += sum(term["nTotEvts"] for term in member_terms)
    unknown = [n for n, s in sigs.items() if s["produced"] is None]
    if unknown:
        warn("no cross section known for %d signal process(es) (e.g. %s): their efficiency cannot be computed"
             % (len(unknown), unknown[0]))
    br_rw = not (math.isclose(point.z_old, point.z_new) and math.isclose(point.g_old, point.g_new))
    return OrderedDict([("version", SIGNAL_NORM_VERSION),
                        ("source_method", "mixed" if point.auto and point.mix else "single"),
                        ("ctau", point.tau_new), ("zrate", point.z_new),
                        ("grate", point.g_new), ("br_reweighted", br_rw), ("signals", sigs)])


def write_json(obj, path):
    d = os.path.dirname(path)
    if d and not os.path.isdir(d):
        os.makedirs(d)
    with open(path, "w") as f:
        json.dump(obj, f, indent=4, sort_keys=True)
        f.write("\n")



def blinding_provenance_path(path):
    return os.path.join(os.path.dirname(str(path)), "blinding_metadata", os.path.basename(str(path)))


def _file_sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def write_blinding_provenance(path, config_path, inputs, late_cut=None, stored_timing=False):
    cfg = inputs.cfg
    payload = {"version": 1, "data_blinding": cfg.data_blinding,
               "full_unblind": bool(inputs.unblind), "late_time_cut": late_cut,
               "validation_data_bins": sorted(cfg.validation_data_bins),
               "blinded_bins": sorted(b.name for b in cfg.bins
                                      if data_bin_is_blinded(cfg, b.name, inputs.unblind)),
               "config_sha256": _file_sha256(config_path), "json_sha256": _file_sha256(path)}
    if stored_timing:
        payload["timing_tag"] = "stored2p5"
        payload["nominal_late_time_cut"] = 2.5
    write_json(payload, blinding_provenance_path(path))


def validate_blinding_provenance(path, config_path, expected_cut=None, stored_timing=False):
    """Reject legacy/tampered validation JSONs before resuming at the card stage."""
    meta_path = blinding_provenance_path(path)
    message = ("%s: validation BFI data provenance is missing or stale. Rerun the validation BFI step "
               "with the current code/config (without --continue), then rebuild cards and fits; "
               "do not use --unblind." % path)
    try:
        with open(meta_path) as handle:
            saved = json.load(handle)
    except (OSError, ValueError):
        raise ValueError(message)
    cfg = load_config(str(config_path), assume_yes=True)
    if (cfg.data_blinding != "validation" or saved.get("version") != 1
        or saved.get("data_blinding") != "validation" or saved.get("full_unblind") is not False
        or saved.get("validation_data_bins") != sorted(cfg.validation_data_bins)
        or saved.get("blinded_bins") != []
        or saved.get("late_time_cut") != expected_cut
        or saved.get("timing_tag") != ("stored2p5" if stored_timing else None)
        or saved.get("config_sha256") != _file_sha256(config_path)
        or saved.get("json_sha256") != _file_sha256(path)):
        raise ValueError(message)
    return saved


def compare_json(a, b, rtol=1e-9, atol=1e-12):
    """
    Compare two BFI JSONs (a=new, b=reference).  Returns a list of
    (kind, bin, process, detail) problems; empty means they agree.
    """
    problems = []
    for binname in sorted(set(a) | set(b)):
        if binname not in a or binname not in b:
            problems.append(("bin_only_ref" if binname not in a else "bin_only_new", binname, "", ""))
            continue
        for proc in sorted(set(a[binname]) | set(b[binname])):
            if proc not in a[binname] or proc not in b[binname]:
                problems.append(("proc_only_ref" if proc not in a[binname] else "proc_only_new",
                                 binname, proc, ""))
                continue
            x, y = a[binname][proc], b[binname][proc]
            if x[0] != y[0]:
                problems.append(("count", binname, proc, "%s vs %s" % (x[0], y[0])))
            for i, what in ((1, "weighted"), (2, "err")):
                if abs(x[i] - y[i]) > atol + rtol * abs(y[i]):
                    problems.append((what, binname, proc, "%r vs %r" % (x[i], y[i])))
    return problems


def format_problems(problems, limit=6):
    """Group compare_json output by what is wrong, so a systematic difference reads as one line."""
    lines = []
    titles = (("bin_only_new", "bins only in bfi.py output"), ("bin_only_ref", "bins only in reference"),
              ("proc_only_new", "processes only in bfi.py output"),
              ("proc_only_ref", "processes only in reference"))
    for kind, title in titles:
        items = [p for p in problems if p[0] == kind]
        if not items:
            continue
        if kind.startswith("bin"):
            names = sorted(set(p[1] for p in items))
        else:
            per_proc = {}
            for _, b, proc, _ in items:
                per_proc.setdefault(proc, set()).add(b)
            names = ["%s (%d bins)" % (k, len(v)) for k, v in sorted(per_proc.items())]
        lines.append("%s: %d" % (title, len(names)))
        lines += ["    " + n for n in names[:limit]] + (["    ..."] if len(names) > limit else [])
    for kind in ("count", "weighted", "err"):
        items = [p for p in problems if p[0] == kind]
        if items:
            lines.append("%s differs in %d entries, e.g.:" % (kind, len(items)))
            lines += ["    %s / %s: %s" % (b, proc, d) for _, b, proc, d in items[:limit]]
    return lines


# ============================================================================
# CLI
# ============================================================================

def _float_list(text):
    try:
        return [float(x) for x in text.split(",") if x.strip()]
    except ValueError:
        raise argparse.ArgumentTypeError("expected a number or a comma separated list, got %r" % text)


def build_parser():
    here = os.path.dirname(os.path.abspath(__file__))
    p = argparse.ArgumentParser(
        description="Build BFI JSON(s) from an AnalysisConfig YAML with RDataFrame; "
                    "data/background/signal selections are cached so a ctau or BR scan "
                    "does not re-read the inputs.",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("Usage\n-----")[1])
    p.add_argument("configs", nargs="+", metavar="CONFIG", help="AnalysisConfig YAML file(s)")
    p.add_argument("-o", "--output-dir", default="", help="output directory (default: analysis.output_dir)")
    p.add_argument("-l", "--luminosity", type=float, default=-1., help="override analysis.luminosity")
    p.add_argument("--source-ctau", type=float, default=None, help="ctau the signal was generated with")
    p.add_argument("--target-ctau", action="append", type=_float_list, default=None, metavar="CTAU[,CTAU...]",
                   help="ctau value(s) to reweight to, comma separated and/or repeated (one JSON each)")
    p.add_argument("--mix-sources", action="store_true",
                   help="with --auto-source: make every target ctau from ALL the ctau samples of a mass point "
                        "combined (mixture weights), instead of from one sample")
    p.add_argument("--auto-source", action="store_true",
                   help="with several ctau samples per mass point: make each target ctau from the sample at that "
                        "ctau, else the closest one above (reweighted down), else the longest (reweighted up); "
                        "excludes --source-ctau")
    p.add_argument("--source-zrate", type=float, default=None)
    p.add_argument("--source-grate", type=float, default=None)
    p.add_argument("--target-zrate", type=float, default=None)
    p.add_argument("--target-grate", type=float, default=None)
    p.add_argument("--continue", dest="skip_existing", action="store_true",
                   help="skip outputs whose JSON already exists")
    p.add_argument("--unblind", action="store_true", help="fill SR data yields (asks for confirmation)")
    p.add_argument("--yes", action="store_true", help="answer yes to the luminosity-mismatch prompt")
    p.add_argument("--recheck-invalid", action="store_true",
                   help="validate signal files again that the cache remembers as invalid (keeps all yields)")
    p.add_argument("--no-preflight", action="store_true",
                   help="do not check that the cut branches exist in each input before reading")
    p.add_argument("--dry-run", action="store_true", help="print outputs and cache status, read nothing")
    p.add_argument("--cache-dir", default="bfi_cache", help="cache directory (default: bfi_cache)")
    p.add_argument("--no-cache", action="store_true", help="do not read or write the cache")
    p.add_argument("--refresh-cache", action="store_true",
                   help="ignore cached entries, recompute and overwrite them")
    p.add_argument("--threads", type=int, default=0, help="ROOT implicit MT threads (0 = all, 1 = off)")
    p.add_argument("--batch", type=int, default=8,
                   help="number of inputs whose event loops run together (default: 8)")
    p.add_argument("--no-progress", action="store_true",
                   help="disable the optional C++ progress helper (always disabled on macOS)")
    p.add_argument("--sample-tool", default=os.path.join(here, "..", "src", "SampleTool.cpp"),
                   help="C++ file whose MasterDict defines the sample keys")
    p.add_argument("--samples-json", default=None,
                   help="JSON {key: [files]} that adds to / overrides the SampleTool samples")
    timing = p.add_mutually_exclusive_group()
    timing.add_argument("--stored-wpts-2p5", action="store_true",
                        help="mark stored skim flags as the nominal 2.5 comparison; does not reclassify them")
    timing.add_argument("--sidecar-manifest", default=None,
                   help="attach late-time reclassification friend trees from makeLateTimeSidecars.py; "
                        "supported skimmer timing fields in CONFIG are redirected to these branches")
    p.add_argument("--compare", default=None, metavar="REF",
                   help="reference BFI.x JSON (or a directory of same-named JSONs) to compare against; "
                        "must not be the file that would be written, use -o")
    return p


def reference_path(args, out_path):
    """Reference JSON for one output (--compare may be a file or a directory of same-named files)."""
    if not args.compare:
        return None
    if os.path.isdir(args.compare):
        return os.path.join(args.compare, os.path.basename(out_path))
    return args.compare


def run_config(config_path, args, backend_factory=None):
    if config_path.lower().endswith(".json"):
        raise ValueError("%s is a JSON file, but CONFIG must be the AnalysisConfig YAML. "
                         "To compare with a BFI.x JSON use: bfi.py --compare REF.json CONFIG.yaml"
                         % config_path)
    sidecar = load_sidecar_manifest(args.sidecar_manifest) if args.sidecar_manifest else None
    if args.stored_wpts_2p5 and not args.output_dir:
        raise ValueError("--stored-wpts-2p5 requires a separate -o/--output-dir")
    if sidecar and not args.output_dir:
        raise ValueError("--sidecar-manifest requires an explicit -o/--output-dir to keep the alternate-cut "
                         "BFI JSON separate from existing results")
    cfg = load_config(config_path, assume_yes=args.yes)
    # Validate before rewriting the flag names to sidecar aliases; Inputs checks again.
    sidecar_fields = apply_sidecar_cuts(cfg, sidecar) if sidecar else []
    log("Data policy: %s; %d validation target(s) use actual data; full SR data %s"
        % (cfg.data_blinding, len(cfg.validation_data_bins),
           "UNBLINDED (--unblind)" if args.unblind else "blinded"))
    if sidecar:
        log("Using late-time sidecars: cut %.6g, %d alternate selection branch(es)"
            % (sidecar["late_cut"], len(sidecar_fields)))
    lumi = args.luminosity if args.luminosity > 0 else cfg.luminosity
    output_dir = args.output_dir or cfg.output_dir
    points = plan_points(cfg, args, output_dir)

    log("=== %s: %d bin(s), luminosity %g, split %s ===" % (cfg.name, len(cfg.bins), lumi, cfg.sample_split))
    for p in points:
        ref = reference_path(args, p.path)
        if ref and os.path.exists(ref) and os.path.exists(p.path) and os.path.samefile(ref, p.path):
            raise ValueError("--compare reference %s is the file bfi.py would write; give -o a different "
                             "directory so the BFI.x JSON is not overwritten" % ref)
    todo = []
    for p in points:
        if args.skip_existing and os.path.exists(p.path):
            if cfg.data_blinding == "validation":
                validate_blinding_provenance(p.path, config_path, expected_cut=sidecar["late_cut"] if sidecar else None,
                                             stored_timing=args.stored_wpts_2p5)
            log("  already done: %s" % p.path)
        else:
            todo.append(p)
    if not todo:
        return 0

    catalog = load_sample_catalog(args.sample_tool, args.samples_json)
    inputs = Inputs(cfg, catalog, lumi, args.unblind,
                    cache_namespace=sidecar["namespace"] if sidecar else None)
    if sidecar:
        required_files = set()
        units = inputs.bkg_units + inputs.data_units + list(inputs.sig_files.values())
        for unit in units:
            required_files.update(unit.files)
        missing_sidecars = [path for path in sorted(required_files)
                            if not any(alias in sidecar["files"] for alias in _path_aliases(path))]
        if missing_sidecars:
            raise ValueError("sidecar manifest does not cover %d configured input file(s), e.g. %s"
                             % (len(missing_sidecars), ", ".join(missing_sidecars[:5])))
    ycache = YieldCache(args.cache_dir, enabled=not args.no_cache, refresh=args.refresh_cache)
    scache = SignalCache(args.cache_dir, enabled=not args.no_cache, refresh=args.refresh_cache,
                        recheck_invalid=args.recheck_invalid,
                        namespace=sidecar["namespace"] if sidecar else None)

    if args.dry_run or cfg.dry_run:
        total = inputs.count(inputs.bkg_units + inputs.data_units)
        miss = sum(len(m) for _, m in inputs.missing_yields(ycache))
        stotal = inputs.count(inputs.sig_files.values())
        smiss = sum(len(m) for _, m in inputs.missing_signal(scache))
        log("data+bkg : %d (input,bin) pairs, %d not in cache" % (total, miss))
        log("signal   : %d (file,bin) pairs, %d not in cache" % (stotal, smiss))
        for p in todo:
            log("  would write %s%s" % (p.path, "   (ctau %g, auto source)" % p.tau_new if p.auto else
                                        "" if not p.lifetime_reweight else
                                        "   (ctau %g -> %g)" % (p.tau_old, p.tau_new)))
            if p.auto:
                log_auto_sources(list(inputs.sig_units), p.tau_new)
        return 0

    if backend_factory is None:
        holder = []

        def backend_factory():
            if not holder:
                holder.append(RDFBackend(args.threads, sidecar=sidecar, sidecar_fields=sidecar_fields,
                                         progress=not args.no_progress))
            return holder[0]

    if not args.no_preflight:
        jobs = inputs.missing_yields(ycache) + [(u, m) for u, m in inputs.missing_signal(scache) if m]
        if jobs:
            check_branches(backend_factory(), jobs, inputs.cuts_by_hash)
    process_yields(inputs, ycache, backend_factory, max(1, args.batch))
    process_signal(inputs, scache, backend_factory, max(1, args.batch))
    process_signal_meta(inputs, scache, backend_factory)

    status = 0
    for p in todo:
        if p.auto:
            (log_mix_sources if p.mix else log_auto_sources)(valid_signal_keys(inputs, scache), p.tau_new)
        out = assemble(inputs, p, ycache, scache)
        write_json(out, p.path)
        write_blinding_provenance(p.path, config_path, inputs,
                                  late_cut=sidecar["late_cut"] if sidecar else None,
                                  stored_timing=args.stored_wpts_2p5)
        write_json(signal_norms(inputs, p, scache), signal_norm_path(p.path))
        line = "  wrote %s" % p.path
        if args.compare:
            ref = reference_path(args, p.path)
            if not os.path.exists(ref):
                line += "   [no reference %s]" % ref
            else:
                with open(ref) as f:
                    problems = compare_json(out, json.load(f))
                line += "   [matches %s]" % ref if not problems else "   [%d DIFFERENCES vs %s]" % (len(problems), ref)
                for pr in format_problems(problems):
                    line += "\n      " + pr
                if problems:
                    status = 1
        log(line)
    return status


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.compare and args.compare.lower().endswith((".yaml", ".yml")):
        print("ERROR: --compare takes the reference BFI JSON (or a directory of them), not %s.\n"
              "       The YAML is the positional argument: bfi.py --compare REF.json CONFIG.yaml" % args.compare,
              file=sys.stderr)
        return 2
    if args.unblind:
        print("WARNING unblinding analysis!!!!!!!")
        if input("Are you sure you want to proceed? y/n\n").strip() != "y":
            return 1
    status = 0
    for c in args.configs:
        try:
            status |= run_config(c, args)
        except ValueError as e:
            print("ERROR: %s" % e, file=sys.stderr)
            return 2
    return status


if __name__ == "__main__":
    sys.exit(main())
