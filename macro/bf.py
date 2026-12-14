#!/usr/bin/env python3
"""
bf.py
-----
Python counterpart of BF.x: BFI yields + fit-config YAML -> Combine datacards,
optionally straight from the AnalysisConfig YAML (no BFI JSON on disk).

It ports the code path BFmain.cpp actually runs (BuildFit::PrepFit,
BuildShapeTransferFit, BuildABCDFit, SetObservations, DoSystematics,
WriteDatacard) and writes the same text file, in the same directory layout:

    datacards[_<fitname>][_<extra>]/<signal>/<signal>.txt

Two ways to feed it
-------------------
1. Existing BFI JSON(s), exactly like BF.x --BFI:

       python3 macro/bf.py --fit config_master/X_FitConfig.yaml --BFI json/X_Z50G50.json

2. The AnalysisConfig YAML: bfi.py's cached yield machinery runs in-process and
   its result goes straight into the datacard builder, no JSON in between
   (--dump-bfi DIR also writes the intermediate BFI JSONs, each with its bfi.py
   .signorm.json sidecar for macro/LifetimeEff.py):

       python3 macro/bf.py --fit config_master/X_FitConfig.yaml \\
           --analysis config_master/X_AnalysisConfig.yaml \\
           --source-ctau 50 --target-ctau 5,10,30 -j 8

   With --target-ctau each point gets the extra name run_ctau_scan_bf.sh uses
   (Z50G50_ctau30 -> datacards_<fitname>_Z50G50_ctau30/<signal>/), and bf.py then does
   what run_ctau_scan_bf.sh does after BF.x:
     1. renames the signal subdirectories from the source to the target ctau
        (rename_ctau_datacards.py --apply; --source-ctau, else auto-detected),
     2. with --method Significance|AsymptoticLimits, runs combineTool.py (T2W, then the
        method with -t -1) in every signal directory (needs cmsenv; -j runs them in parallel),
     3. moves all signal directories into datacards_<fitname>_<Z..G..>_ctauScan/, the
        single directory RunAndCollectLimits.py / CollectSignificance_simple.py read.
   --no-postprocess skips 1 and 3 and leaves the raw per-ctau directories.
   --auto-source instead of --source-ctau: with several ctau samples per mass point, each target is made from
   the sample at that ctau, else the closest one above it, else the longest one (bfi.py); the cards are
   already named at the target ctau, so step 1 is skipped.

Run split
---------
`datasplit: run` in the fit config (or --datasplit run, which overrides it either way) builds one copy of the
fit per run from yields made with bfi.py's samples.split: runSplit (<bin>_Run2, <bin>_Run3): shape transfer,
ABCD and templates run per run, with the per-run parameters named <name>_Run2/<name>_Run3, the template
transfer factors included (one per run).  Systematics are one nuisance per run (<name>_Run2, ...) unless the fit
config gives them `split_correlation: correlated` (a name with $BIN differs per run through its bins anyway).
The input is checked first: every fit bin present for
both runs and none unsplit, data eras and each signal in the bins of both runs; with --analysis, samples.split
must be runSplit and the data and signal keys must each include a year of both runs.  Without a split the
datacards are unchanged.

Parallelism
-----------
-j N builds datacards in N worker processes, one task per (input, signal).  Every
task is independent (BF.x also builds one CombineHarvester object per signal), so
the output does not depend on N.  Only the datacard stage is process-parallel: the
yields stage of --analysis runs in the main process with bfi.py's own machinery
(cache + ROOT implicit MT, see --threads).

The datacard text is written by bf.py itself (CombineHarvester is not needed).

Fidelity to BF.x
----------------
Tracks BF.x on datasplit_dev (5da70c4): observed rates are doubles kept per (bin, process) and summed in
SetObservations (the asimov MC yields are float(int()) first, as there).  ABCD templates come from the fit
config's ABCD_fit.template_processes (BFmain.cpp no longer hard-codes any): per run, the target channel is split
into template + residual before any ABCD rateParam exists, the control-region rateParams start from the
residual, and a blinded SR observation is the sum of its ABCD predictions.  Iteration order follows
std::map/std::set (sorted).  A rateParam value belongs to its parameter name, so setting a name again changes
every line with that name; that is an assumption about CombineHarvester, see below.

Checked against real BF.x datacards (148 cards, made before the template step existed:
the ctau-scan tarball plus four newer cards with rateParam ranges and several background
processes):
  * writer: card -> model -> text is byte-identical for all of them
  * builder: for the tarball cards, inputs reconstructed from the card (BFI JSON
    and a matching fit config) reproduce the card byte-for-byte (no templates).  That covered the datadriven +
    asimov shape-transfer and ABCD path before the datasplit_dev rewrite; check the current one against BF.x
    from datasplit_dev with --compare.

Compare against any BF.x output with

    python3 macro/bf.py ... -o new/ --compare old/     # old/ = directory BF.x wrote into

Legacy fit types not called from BFmain.cpp (BuildABCDFitSingleBin,
BuildMultiChannel9bin, ...) are not ported.
"""

import argparse
import difflib
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import multiprocessing

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))

SIGKEYS = ["gogoZ", "gogoG", "gogoGZ", "gogoHH", "gogoQQ", "sqsqZ", "sqsqG", "sqsqGZ"]
DATAKEYS = ["data"]     # aggregate data key (BFI sums every data era in a bin into it); exact match
DATA_ERA_PREFIXES = ("MET", "JetMET", "DisplacedJet")   # per-era keys BFI writes next to it; never a bkg process
BKG_PROC = "bkg"
SMALL = 1e-8   # avoids zero rates/observations in the fit

# run split (fit config `datasplit: run`, or --datasplit run): bfi.py's samples.split runSplit writes every bin
# twice, <bin>_Run2 and <bin>_Run3, each filled only with the data eras and year-suffixed signal keys of its run
# (bfi.RUNYR_MAP).  Each run gets its own copy of the fit.
DATASPLITS = ("none", "run")
RUN_YEARS = OrderedDict([("Run2", ["16", "17", "18"]), ("Run3", ["22", "23", "24", "25", "26"])])
RUNS = tuple(RUN_YEARS)


def log(msg):
    print(msg, flush=True)


def warn(msg):
    print("WARNING: %s" % msg, file=sys.stderr, flush=True)


def f32(x):
    """Round to single precision (BF.x keeps observed rates in float)."""
    return float(np.float32(x))


def contains_any(s, subs):
    return any(sub in s for sub in subs)


def sdiv(a, b):
    """C++ double division: x/0 is +-inf or nan, not an exception."""
    with np.errstate(all="ignore"):
        return float(np.float64(a) / np.float64(b))


def trunc_int(x, what):
    """C++ int(x) as used by the asimov code; out-of-range is undefined there, an error here."""
    if not math.isfinite(x) or abs(x) >= 2147483648.:
        raise ValueError("%s is %r, cannot convert to int" % (what, x))
    return float(int(x))


def with_run(bin_, run):
    """Fit-config bin name -> its name in the yields of one run (run None: no split)."""
    return bin_ if run is None else bin_ + "_" + run


def split_run(bin_):
    """'<bin>_Run2' -> ('<bin>', 'Run2'); a name without an exact run suffix -> (name, None)."""
    for run in RUNS:
        if bin_.endswith("_" + run):
            return bin_[:-len(run) - 1], run
    return bin_, None


def run_of_year(year):
    for run, years in RUN_YEARS.items():
        if year in years:
            return run
    return None


def parse_datasplit(value, where):
    """Fit-config / command-line datasplit -> 'none' or 'run'."""
    if value is None:
        return "none"
    if not isinstance(value, str) or value not in DATASPLITS:
        raise ValueError("%s: datasplit must be one of %s, got %r (bf.py supports the run split only)"
                         % (where, ", ".join(DATASPLITS), value))
    return value


def check_run_split_samples(data_keys, signal_keys):
    """
    Sample keys of an AnalysisConfig for a run split, before any yields are made.  bfi.py puts a data key into
    the bins of its year's run and a signal key only when it carries a year suffix (gogoGZ10_18); a key it
    cannot place is dropped from every split bin without a word, so each one must have a known year, and each
    run needs at least one data year and one signal year.  data_keys None: no data (MC closure), not checked.
    """
    years = OrderedDict([("data", {}), ("signal", {})])
    for key in data_keys or []:
        run = run_of_year(key[-2:])
        if run is None:
            raise ValueError("run split: data key %r has no known year (last two characters, one of %s)"
                             % (key, ", ".join(y for ys in RUN_YEARS.values() for y in ys)))
        years["data"].setdefault(run, []).append(key)
    for key in signal_keys or []:
        year = key[key.rfind("_") + 1:] if "_" in key else ""       # LumiMap::SignalYearToken
        run = run_of_year(year)
        if run is None:
            raise ValueError("run split: signal key %r has no year suffix (e.g. %s_18 and %s_22); bfi.py leaves "
                             "a signal without one out of every Run2/Run3 bin" % (key, key, key))
        years["signal"].setdefault(run, []).append(key)
    for what, keys in (("data", data_keys), ("signal", signal_keys)):
        if keys is None and what == "data":
            continue
        for run in RUNS:
            if run not in years[what]:
                raise ValueError("run split needs at least one %s year of each run, but %s has none (%s years: %s); "
                                 "given: %s" % (what, run, run, ", ".join(RUN_YEARS[run]),
                                                ", ".join(keys or []) or "nothing"))


# ============================================================================
# Fit config (BuildFit::BuildFit)
# ============================================================================

class Syst(object):
    """yamlSys"""

    def __init__(self, node, key):
        try:
            self.type = str(node["type"])
            self.name = str(node["name"])
            self.init_val = float(node["init_val"])
        except (KeyError, TypeError):
            raise ValueError("systematic '%s' needs type, name and init_val" % key)
        self.bins = [str(b) for b in node.get("bins") or []]
        procs = node.get("procs")
        self.procs = [str(p) for p in procs] if procs else [BKG_PROC]
        # run split only: split_correlation uncorrelated (the default) = one nuisance per run, <name>_Run2/_Run3;
        # correlated = one nuisance for both runs.  A name with $BIN already differs per run through the bin.
        corr = node.get("split_correlation", "uncorrelated")
        if corr not in ("correlated", "uncorrelated"):
            raise ValueError("Systematic '%s' has invalid split_correlation '%s'; expected 'correlated' or "
                             "'uncorrelated'" % (self.name, corr))
        self.correlated = corr == "correlated"
        if "correlated" in node:        # bf.py's own key before BF.x had one; BF.x would silently ignore it
            raise ValueError("systematic '%s': `correlated:` is not read by BF.x, use split_correlation: correlated "
                             "or uncorrelated" % key)
        for b in self.bins:
            if split_run(b)[1]:
                raise ValueError("Systematic '%s' bin '%s' carries a split suffix; configure unsuffixed bins and use "
                                 "split_correlation" % (self.name, b))


def bin_idx(bin_):
    """DataSplit::BinIdx: the two-character bin index, ignoring any run suffix."""
    base = split_run(bin_)[0]
    if len(base) < 3:
        raise ValueError("Bin name '%s' is too short to contain a channel and a two-character bin index" % bin_)
    return base[-2:]


def channel_of(bin_):
    """DataSplit::Channel: the bin without its run suffix and index."""
    bin_idx(bin_)
    return split_run(bin_)[0][:-2]


class TemplateProcess(object):
    """ABCDTemplateProcess: target-channel bin i gets `process` = source-channel bin i * a transfer factor."""

    def __init__(self, source, target, process, tf):
        self.source_channel, self.target_channel, self.process = source, target, process
        self.auto = tf is None
        self.transfer_factor = 1. if tf is None else tf


def abcd_process_of_channel(abcd_ch_ass, cr_ch):
    """BuildFit::ABCDProcessOfChannel: the ABCD process whose control regions include cr_ch ('' if none)."""
    procs = sorted(set(proc for sr in abcd_ch_ass.values() for proc, chs in sr.items() if cr_ch in chs))
    if len(procs) > 1:
        raise ValueError("Channel '%s' is a control region of more than one ABCD process (%s)" % (cr_ch, ", ".join(procs)))
    return procs[0] if procs else ""


def parse_abcd_templates(node, abcd_bin_ass, abcd_ch_ass):
    """BuildFit::ParseABCDTemplates: ABCD_fit.template_processes, with the same checks."""
    if not isinstance(node, list):
        raise ValueError("ABCD_fit.template_processes must be a list")
    out = []
    for entry in node:
        entry = entry if isinstance(entry, dict) else {}
        for key in ("source_channel", "target_channel", "process", "transfer_factor"):
            if entry.get(key) is None:
                raise ValueError("ABCD_fit.template_processes entry is missing required key '%s'" % key)
        src, tgt, proc = str(entry["source_channel"]), str(entry["target_channel"]), str(entry["process"])
        label = "ABCD template '%s' (%s -> %s)" % (proc, src, tgt)
        raw_tf = entry["transfer_factor"]
        if raw_tf == "auto":
            tf = None
        else:
            try:
                if isinstance(raw_tf, bool):
                    raise ValueError
                tf = float(raw_tf)
            except (TypeError, ValueError):
                tf = float("nan")
            if not math.isfinite(tf):
                raise ValueError("%s: transfer_factor must be 'auto' or a finite number, got '%s'" % (label, raw_tf))
            if tf < 0.:
                raise ValueError("%s: transfer_factor must not be negative, got '%s'" % (label, raw_tf))
        if not proc:
            raise ValueError(label + ": process must not be empty")
        for ch in (src, tgt):
            if ch not in abcd_bin_ass:
                raise ValueError("%s: channel '%s' is not in ABCD_fit.bin_association" % (label, ch))
        if src == tgt:
            raise ValueError(label + ": source and target channels must differ")
        if not abcd_bin_ass[tgt]:
            raise ValueError(label + ": target channel has no bins")
        source_idx = set(bin_idx(b) for b in abcd_bin_ass[src])
        for b in abcd_bin_ass[tgt]:
            if bin_idx(b) not in source_idx:
                raise ValueError("%s: target bin '%s' has no source bin with index %s" % (label, b, bin_idx(b)))
        abcd_proc = abcd_process_of_channel(abcd_ch_ass, tgt)
        if not abcd_proc:
            raise ValueError(label + ": target channel is not a control region of any ABCD_fit.channel_association "
                             "process")
        if proc == abcd_proc:
            raise ValueError(label + ": process is already the ABCD process of the target channel; a template must "
                             "add a distinct process")
        for other in out:
            if other.target_channel == tgt:
                raise ValueError("ABCD_fit.template_processes contains multiple templates for target channel '%s' "
                                 "(processes '%s' and '%s'). Multiple templates per target channel are not supported "
                                 "by the current data-driven model." % (tgt, other.process, proc))
        out.append(TemplateProcess(src, tgt, proc, tf))
    return out


def _map_of_lists(node, what):
    if node is None:
        return {}
    if not isinstance(node, dict):
        raise ValueError("%s must be a map of lists" % what)
    return dict((str(k), [str(x) for x in (v or [])]) for k, v in node.items())


def _shape_channel_association(node):
    """shape_transfer_fit.channel_association as BuildFit's constructor reads it (07f9dcb).  Each anchor channel
    maps to a list of buoy channels, a single buoy channel, or a map buoy -> transfer factor; a map's numbers
    become externally set transfer factors (_shape_tf_ass).  Returns (shape_ch_ass, shape_tf_ass)."""
    what = "shape_transfer_fit.channel_association"
    if node is None:
        return {}, {}
    if not isinstance(node, dict):
        raise ValueError("%s must be a map" % what)
    ch_ass, tf_ass = {}, {}
    for anchor, buoys in node.items():
        anchor = str(anchor)
        ch_ass[anchor] = []
        if isinstance(buoys, list):
            ch_ass[anchor] = [str(x) for x in buoys]
        elif isinstance(buoys, dict):
            for buoy, tf in buoys.items():
                if isinstance(tf, bool) or not isinstance(tf, (int, float)):
                    raise ValueError("%s.%s.%s: transfer factor must be a number, got %r" % (what, anchor, buoy, tf))
                ch_ass[anchor].append(str(buoy))
                tf_ass[(anchor, str(buoy))] = float(tf)
        elif buoys is not None:                 # scalar: one buoy channel
            ch_ass[anchor].append(str(buoys))
    return ch_ass, tf_ass


def _yaml_bool(node, key, required=False):
    if key not in node:
        if required:
            raise ValueError("fit config is missing '%s'" % key)
        return None
    v = node[key]
    if not isinstance(v, bool):
        raise ValueError("fit config '%s' must be true/false, got %r" % (key, v))
    return v


class FitConfig(object):
    def __init__(self, path, datasplit=None):
        """datasplit: 'none'/'run' overriding the config's own `datasplit` (None: use the config's, else none)."""
        if not os.path.exists(path):
            raise ValueError("fit config %s does not exist" % path)
        with open(path) as f:
            base = yaml.safe_load(f)
        if not isinstance(base, dict):
            raise ValueError("fit config %s is empty or not a map" % path)
        self.path = path
        self.fitname = str(base.get("fitname", "") or "")
        self.datasplit = parse_datasplit(base.get("datasplit"), "fit config %s" % path)
        if datasplit is not None:
            self.datasplit = parse_datasplit(datasplit, "--datasplit")

        self.railguard = True
        self.railguard_min = 1.0e-6
        self.railguard_max = 1000000.0     # BuildFit.h default since 07f9dcb (was 1e4)
        self.floor_zero_init = True
        guard = base.get("rateparam_railguard")
        if guard:
            if "enabled" in guard:
                self.railguard = bool(guard["enabled"])
            if "min" in guard:
                self.railguard_min = float(guard["min"])
            if "max" in guard:
                self.railguard_max = float(guard["max"])
            if "floor_zero_init" in guard:
                self.floor_zero_init = bool(guard["floor_zero_init"])
        if self.railguard and self.railguard_max <= self.railguard_min:
            raise ValueError("Invalid rateparam_railguard range: max (%g) must be greater than min (%g)"
                             % (self.railguard_max, self.railguard_min))
        if self.railguard and self.railguard_min <= 0.:
            raise ValueError("Invalid rateparam_railguard min: %g must be positive" % self.railguard_min)
        if self.railguard:
            for v in (self.railguard_min, self.railguard_max):
                if float("%.1g" % v) != v:
                    warn("rateparam_railguard bound %g: CombineHarvester's precision for range bounds has only been "
                         "confirmed for 1e-06 and 1e+04; check the datacard against BF.x with --compare" % v)

        self.shape_bin_ass, self.shape_ch_ass = {}, {}
        self.shape_tf_ass = {}                  # (anchor ch, buoy ch) -> externally set transfer factor
        stf = base.get("shape_transfer_fit")
        if stf:
            self.shape_bin_ass = _map_of_lists(stf.get("bin_association"), "shape_transfer_fit.bin_association")
            self.shape_ch_ass, self.shape_tf_ass = _shape_channel_association(stf.get("channel_association"))

        self.abcd_bin_ass, self.abcd_ch_ass = {}, {}    # abcd_ch_ass[sr_ch][proc] = [cr channels]
        abcd = base.get("ABCD_fit")
        if abcd:
            self.abcd_bin_ass = _map_of_lists(abcd.get("bin_association"), "ABCD_fit.bin_association")
            for key, node in (abcd.get("channel_association") or {}).items():
                key = str(key)
                self.abcd_ch_ass[key] = {}
                if isinstance(node, list):
                    self.abcd_ch_ass[key][BKG_PROC] = [str(x) for x in node]
                elif isinstance(node, dict):
                    for proc, chs in node.items():
                        self.abcd_ch_ass[key][str(proc)] = [str(x) for x in (chs or [])]
        # ABCD_fit.template_processes (BF.x no longer hard-codes any template)
        self.templates = []
        if abcd and abcd.get("template_processes") is not None:
            self.templates = parse_abcd_templates(abcd["template_processes"], self.abcd_bin_ass, self.abcd_ch_ass)

        self.systs = []
        for key, node in (base.get("systematics") or {}).items():   # document order, like YAML::Node
            self.systs.append(Syst(node, key))

        self.asimov = _yaml_bool(base, "asimov", required=True)
        self.datadriven = _yaml_bool(base, "datadriven", required=True)
        pbp = _yaml_bool(base, "preserve_background_processes")
        self.preserve_bkg = bool(pbp)

        self.bins = set()           # every bin the fit uses, as the config names it
        for d in (self.shape_bin_ass, self.abcd_bin_ass):
            for bins in d.values():
                self.bins.update(bins)
        # the fit config describes the logical topology; run suffixes are added internally (in any datasplit)
        for b in sorted(self.bins):
            if split_run(b)[1]:
                raise ValueError("Fit config bin '%s' carries a split suffix; configure unsuffixed bin names and set "
                                 "'datasplit' instead" % b)
        for s in self.systs:        # ValidateSystematics
            if self.datasplit == "run" and s.correlated and "$BIN" in s.name:
                raise ValueError("Systematic '%s' has split_correlation: correlated but its name contains $BIN. With "
                                 "datasplit: run the bin names carry a split suffix, so $BIN resolves to a different "
                                 "nuisance in each split and cannot be correlated. Remove $BIN from the name or use "
                                 "split_correlation: uncorrelated." % s.name)
        for s in self.systs:
            unknown = [b for b in s.bins if b not in self.bins]
            if unknown:
                log("Warning: systematic '%s' lists bins that are not in the fit: %s" % (s.name, " ".join(unknown)))

    @property
    def runs(self):
        return list(RUNS) if self.datasplit == "run" else [None]


def check_split_yields(fit, yields, signals=()):
    """
    The yields must have exactly the bins fit.datasplit asks for: with a run split every fit bin as <bin>_Run2 and
    <bin>_Run3 and none unsplit, data eras of each run in its bins (unless the input has no per-era data keys, as
    in an MC closure), and each signal in `signals` in the bins of both runs.  Without a split, an input that
    only has the run-split bins is caught here, with the fix, instead of as a missing bin later.
    """
    if fit.datasplit == "none":
        missing = [b for b in sorted(fit.bins) if b not in yields]
        if missing and any(with_run(b, r) in yields for b in missing for r in RUNS):
            raise ValueError("the input has run-split bins (%s) but datasplit is none: set datasplit: run in the "
                             "fit config or pass --datasplit run" % with_run(missing[0], RUNS[0]))
        return
    unsplit = [b for b in sorted(fit.bins) if b in yields]
    if unsplit:
        raise ValueError("datasplit run, but the input has unsplit bins (%s, ...): make the yields with "
                         "samples.split: runSplit" % unsplit[0])
    for run in RUNS:
        missing = [with_run(b, run) for b in sorted(fit.bins) if with_run(b, run) not in yields]
        if len(missing) == len(fit.bins):
            raise ValueError("datasplit run, but the input has no %s bins at all (e.g. %s)" % (run, missing[0]))
        if missing:
            raise ValueError("datasplit run: %d fit bin(s) missing from the input: %s%s"
                             % (len(missing), ", ".join(missing[:5]), ", ..." if len(missing) > 5 else ""))
    eras = dict((run, set()) for run in RUNS)
    any_era = False
    for run in RUNS:
        for b in fit.bins:
            for proc in yields[with_run(b, run)]:
                if proc.startswith(DATA_ERA_PREFIXES):
                    any_era = True
                    if proc[-2:] in RUN_YEARS[run]:
                        eras[run].add(proc)
    if any_era:
        for run in RUNS:
            if not eras[run]:
                raise ValueError("datasplit run, but the %s bins hold no %s data era (years %s): a run split needs "
                                 "data from both runs" % (run, run, ", ".join(RUN_YEARS[run])))
    for s in signals:
        for run in RUNS:
            if not any(s in yields[with_run(b, run)] for b in fit.bins):
                raise ValueError("datasplit run, but signal %s has no yields in the %s bins: the analysis config "
                                 "needs a year-suffixed signal key of each run (e.g. gogoGZ10_18 and gogoGZ10_22)"
                                 % (s, run))


# ============================================================================
# Card model
# ============================================================================

class Card(object):
    """
    What CombineHarvester holds when BF.x calls WriteDatacard.

    procs    list of dict(bin, process, signal, rate)   (insertion order)
    obs      OrderedDict bin -> rate
    entries  list of dict(name, type, bin, process, value, formula, args)
             one per (systematic, bin, process); a rateParam is one entry per (name, bin, process)
    params   name -> value of a rateParam.  The value belongs to the parameter, not to the
             entry: setting a name again (AddTemplateProcessABCD does) changes every line with it
    ranges   name -> (min, max) for rateParams that got a range
    """

    def __init__(self):
        self.procs = []
        self.obs = OrderedDict()
        self.entries = []
        self.params = {}
        self.ranges = {}
        self.param_names = set()
        self.rp_index = {}

    def match(self, procs, bins):
        return [p for p in self.procs if p["process"] in procs and p["bin"] in bins]


def resolve_name(name, bin_, proc):
    return name.replace("$BIN", bin_).replace("$PROCESS", proc)


# ============================================================================
# Fit builder (BuildFit)
# ============================================================================

class FitBuilder(object):
    def __init__(self, fit, verbose=False, templates=None):
        """templates: the ABCD template processes (TemplateProcess list); None = the fit config's."""
        self.fit = fit
        self.verbose = verbose
        self.templates = fit.templates if templates is None else templates
        # anchor bins, exactly as the BuildFit constructor derives them
        self.shape_bin_ass = dict((k, list(v)) for k, v in fit.shape_bin_ass.items())
        self.anchor_bins = {}
        for anchor_ch in sorted(fit.shape_ch_ass):
            for buoy_ch in fit.shape_ch_ass[anchor_ch]:
                for buoy_bin in self.shape_bin_ass.setdefault(buoy_ch, []):
                    if "CR" in buoy_bin:
                        idx = buoy_bin[-2:]
                        self.anchor_bins[buoy_ch] = idx
                        self.anchor_bins[anchor_ch] = idx
                        break
        self.bins_superset = set()
        self.bins_superset_abcd = set()
        for bins in self.shape_bin_ass.values():
            self.bins_superset.update(bins)
        for bins in fit.abcd_bin_ass.values():
            self.bins_superset.update(bins)
            self.bins_superset_abcd.update(bins)
        # the same bins as the yields name them: one copy per run with a run split, else the config names
        self.runs = fit.runs
        self.all_bins = set(with_run(b, r) for b in self.bins_superset for r in self.runs)
        self.all_bins_abcd = set(with_run(b, r) for b in self.bins_superset_abcd for r in self.runs)

    def say(self, msg):
        if self.verbose:
            log(msg)

    # ---- yields ----------------------------------------------------------

    def yv(self, bin_, proc, index, context):
        y = self.yields
        if bin_ not in y:
            raise ValueError("BF JSON error in %s: missing bin '%s'" % (context, bin_))
        if proc not in y[bin_]:
            raise ValueError("BF JSON error in %s: missing process '%s' in bin '%s'" % (context, proc, bin_))
        arr = y[bin_][proc]
        if not isinstance(arr, list):
            raise ValueError("BF JSON error in %s: bin '%s', process '%s' is not an array" % (context, bin_, proc))
        if index >= len(arr):
            raise ValueError("BF JSON error in %s: bin '%s', process '%s' has %d yield entries, cannot read index %d"
                             % (context, bin_, proc, len(arr), index))
        v = arr[index]
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise ValueError("BF JSON error in %s: bin '%s', process '%s', yield index %d is %r, expected number"
                             % (context, bin_, proc, index, v))
        return float(v)

    def yv0(self, bin_, proc, index, context):
        if bin_ not in self.yields:
            return 0.
        if proc not in self.yields[bin_]:
            warn("BF JSON warning in %s: missing process '%s' in bin '%s', using 0" % (context, proc, bin_))
            return 0.
        return self.yv(bin_, proc, index, context)

    # ---- helpers ----------------------------------------------------------

    def fit_bkg_procs(self):
        if self.fit.preserve_bkg and not self.fit.datadriven:
            return list(self.bkgprocs)
        return [BKG_PROC]

    def expand_procs(self, configured):
        out = []
        for p in configured:
            if p == "bkg":
                out += self.fit_bkg_procs()
            elif p == "sig":
                out.append(self.signal)
            else:
                out.append(p)
        return out

    def guard(self, value):
        f = self.fit
        if not f.railguard:
            return value
        if f.floor_zero_init and (not math.isfinite(value) or value <= f.railguard_min):
            return f.railguard_min
        return value

    def add_syst(self, procs, bins, name, type_, value=None, formula=None, args=None):
        card = self.card
        for p in card.match(procs, bins):
            resolved = resolve_name(name, p["bin"], p["process"])
            entry = dict(name=resolved, type=type_, bin=p["bin"], process=p["process"],
                         value=value, formula=formula, args=args)
            if type_ == "rateParam":
                card.param_names.add(resolved)
                if formula is None:
                    card.params[resolved] = value
                key = (resolved, p["bin"], p["process"])
                if key in card.rp_index:                       # same line again: overwrite it
                    card.entries[card.rp_index[key]] = entry
                    continue
                card.rp_index[key] = len(card.entries)
            card.entries.append(entry)

    def add_rate_param(self, procs, bins, name, init):
        self.add_syst(procs, bins, name, "rateParam", value=self.guard(init))
        if not self.fit.railguard:
            return
        seen = set()
        for b in bins:
            for p in procs:
                resolved = resolve_name(name, b, p)
                if resolved in seen:
                    continue
                seen.add(resolved)
                if resolved in self.card.param_names:
                    self.card.ranges[resolved] = (self.fit.railguard_min, self.fit.railguard_max)

    def insert_proc(self, bin_, proc, rate, signal=False):
        self.card.procs.append(dict(bin=bin_, process=proc, signal=signal, rate=rate))

    def get_process(self, crbin):
        crch = channel_of(crbin)
        for srch in sorted(self.fit.abcd_ch_ass):
            for proc in sorted(self.fit.abcd_ch_ass[srch]):
                if crch in self.fit.abcd_ch_ass[srch][proc]:
                    return proc
        return BKG_PROC

    def get_buoy_bin(self, buoy_ch):
        pos = buoy_ch.find("SR")
        if pos < 0:
            raise ValueError("shape transfer buoy channel '%s' has no 'SR' in its name (GetBuoyBin needs it)" % buoy_ch)
        return buoy_ch[:pos] + "CR" + buoy_ch[pos + 2:] + self.anchor_bins.get(buoy_ch, "")

    def tot_yield(self, bin_):
        return sum(self.yv0(bin_, proc, 1, "getTotYield") for proc in self.bkgprocs)

    def base_bin(self, bin_):
        """(config bin name, run) of a bin as the yields name it; (bin_, None) without a run split."""
        return split_run(bin_) if self.runs != [None] else (bin_, None)

    def run_name(self, name, run):
        """A parameter of one run's copy of the fit: <name>_<run> (unchanged without a split)."""
        return name if run is None else name + "_" + run

    # ---- PrepFit ----------------------------------------------------------

    # observed rates are _obs_rates[bin][process] (double), summed per bin in SetObservations.

    def obs_set(self, bin_, proc, value):
        self.obs.setdefault(bin_, {})[proc] = float(value)

    def sum_obs(self, bin_):
        """BuildFit::SumObs: contributions below 1e-10 (blinded data) are skipped."""
        procs = self.obs.setdefault(bin_, {})
        total = 0.
        for proc in sorted(procs):
            if procs[proc] < 1e-10:
                continue
            total += procs[proc]
        return total

    def load_observations(self):
        self.obs = {}
        for b in sorted(self.yields):
            proc = self.get_process(b)      # the process this control region belongs to
            self.obs_set(b, proc, self.yv(b, "data", 1, "LoadObservations"))
            if self.obs[b][proc] == 0:
                self.obs_set(b, proc, SMALL)

    def build_asimov_data(self):
        self.obs = {}
        for b in sorted(self.yields):
            if b not in self.all_bins:
                continue
            for proc in sorted(self.yields[b]):
                if contains_any(proc, SIGKEYS) or proc == "data":
                    continue
                y = self.yv(b, proc, 1, "BuildAsimovData")
                # float(int(...)) in BF.x: single precision, then kept in the double map
                self.obs_set(b, proc, f32(trunc_int(y, "asimov yield of %s in %s" % (proc, b))))
                if self.obs[b][proc] == 0:
                    self.obs_set(b, proc, SMALL)
        if not self.obs:
            log("Error: no observation yields set. This may be due to a mismatch in binnames between "
                "the BFI json and the fit config yaml file")

    def get_bkg_procs(self):
        self.bkgprocs = []
        for b in sorted(self.yields):
            for proc in sorted(self.yields[b]):
                if (contains_any(proc, SIGKEYS) or proc == "data_obs" or proc in DATAKEYS
                        or proc.startswith(DATA_ERA_PREFIXES)):
                    continue
                if proc not in self.bkgprocs:
                    self.bkgprocs.append(proc)

    def get_data_procs(self):
        found = set()
        for b in sorted(self.yields):
            for proc in self.yields[b]:
                if proc in DATAKEYS:
                    found.add(proc)
        self.bkgprocs = sorted(found)

    def sum_bkgs(self):
        for b in sorted(self.all_bins):
            wt = unwt = sq = 0.
            for proc in self.bkgprocs:
                wt += self.yv(b, proc, 1, "sumBkgs")
                unwt += self.yv(b, proc, 0, "sumBkgs")
                err = self.yv(b, proc, 2, "sumBkgs")
                sq += err * err
            self.yields[b][BKG_PROC] = [unwt, wt, math.sqrt(sq)]

    def prep(self, yields, signal):
        """BuildFit::PrepFit"""
        check_split_yields(self.fit, yields, [signal])
        self.yields = dict((b, dict(p)) for b, p in yields.items())    # sumBkgs edits its copy
        self.card = Card()
        self.signal = signal
        self.cats = [b for b in sorted(self.yields) if b in self.all_bins]
        self.say("built cats")
        if self.fit.asimov and not self.fit.datadriven:
            self.build_asimov_data()
        else:
            self.load_observations()
        if self.fit.datadriven:
            self.get_data_procs()
        else:
            self.get_bkg_procs()
        if not self.fit.preserve_bkg or self.fit.datadriven:
            self.sum_bkgs()
        self.direct_mc_inserted = False
        for b in self.cats:                       # SetSignalRates
            y = self.yv(b, signal, 1, "SetSignalRates")
            self.insert_proc(b, signal, y if y != 0 else SMALL, signal=True)

    # ---- fits -------------------------------------------------------------

    def insert_direct_mc_backgrounds(self):
        if self.direct_mc_inserted or not self.fit.preserve_bkg or self.fit.datadriven:
            return
        for b in sorted(self.all_bins):
            for proc in self.fit_bkg_procs():
                self.insert_proc(b, proc, self.yv0(b, proc, 1, "InsertDirectMCBackgroundProcesses"))
        self.direct_mc_inserted = True

    def build_shape_transfer_fit(self):
        f = self.fit
        if f.preserve_bkg and not f.datadriven:
            self.insert_direct_mc_backgrounds()
            return
        if not f.shape_ch_ass:
            return
        for run in self.runs:
            self.shape_transfer_run(run)

    def shape_transfer_run(self, run):
        """One run's copy of the shape transfer fit (run None: the whole fit, no split).  Bin indices and channel
        names come from the config names; only the yields/card lookups carry the run suffix."""
        f = self.fit
        fit_bkgprocs = self.fit_bkg_procs()
        for anchor_ch in sorted(f.shape_ch_ass):
            buoy_chs = f.shape_ch_ass[anchor_ch]
            anchor_bins = self.shape_bin_ass.setdefault(anchor_ch, [])
            for ab in anchor_bins:
                for proc in fit_bkgprocs:
                    anchor_rate = self.yv0(with_run(ab, run), proc, 1, "BuildShapeTransferFit anchor rate")
                    if anchor_rate == 0:
                        anchor_rate = SMALL
                    self.insert_proc(with_run(ab, run), proc, anchor_rate)
                    idx = ab[-2:]
                    for buoy_ch in buoy_chs:
                        buoy_bins = self.shape_bin_ass.setdefault(buoy_ch, [])
                        if len(buoy_bins) != len(anchor_bins):
                            continue
                        if idx == self.anchor_bins.get(buoy_ch, ""):
                            buoy_bin = self.get_buoy_bin(buoy_ch)
                        else:
                            buoy_bin = buoy_ch + idx
                        if buoy_bin not in buoy_bins:
                            continue
                        # an externally set TF goes into the buoy's expected rate (TF * anchor), not a rateParam
                        tf = f.shape_tf_ass.get((anchor_ch, buoy_ch))
                        self.insert_proc(with_run(buoy_bin, run), proc, anchor_rate * tf if tf is not None else anchor_rate)

        for anchor_ch in sorted(f.shape_ch_ass):
            buoy_chs = f.shape_ch_ass[anchor_ch]
            self.shape_bin_ass[anchor_ch]        # .at(): must exist
            anchor_key = with_run(anchor_ch + self.anchor_bins.get(anchor_ch, ""), run)
            anchor_tot = self.tot_yield(anchor_key)
            for buoy_ch in buoy_chs:
                buoy_bin = with_run(self.get_buoy_bin(buoy_ch), run)
                buoy_tot = self.tot_yield(buoy_bin)
                transfer = sdiv(buoy_tot, anchor_tot) if anchor_tot > 0. else float("nan")
                fixed_tf = (anchor_ch, buoy_ch) in f.shape_tf_ass
                if fixed_tf:
                    transfer = f.shape_tf_ass[(anchor_ch, buoy_ch)]
                if ((anchor_tot <= 0. and self.anchor_bins.get(anchor_ch, "") != "")
                        or not math.isfinite(transfer) or transfer < 0.):
                    raise ValueError("Cannot construct shape transfer for %s%s (anchor channel %s): anchor bin %s yield "
                                     "%g, buoy bin %s yield %g; the transfer factor buoy/anchor must be finite and "
                                     "non-negative, which needs a positive anchor yield"
                                     % (buoy_ch, ", " + run if run else "", anchor_ch, anchor_key, anchor_tot,
                                        buoy_bin, buoy_tot))
                buoy_bins = self.shape_bin_ass.setdefault(buoy_ch, [])
                run_bins = [with_run(b, run) for b in buoy_bins]
                # an externally set TF is already in the buoy rates: no rateParam for it
                if f.preserve_bkg and not f.datadriven:
                    for proc in fit_bkgprocs:
                        a = self.yv0(anchor_key, proc, 1, "BuildShapeTransferFit proc transfer anchor")
                        b = self.yv0(buoy_bin, proc, 1, "BuildShapeTransferFit proc transfer buoy")
                        if not fixed_tf:
                            self.add_rate_param([proc], run_bins, self.run_name(buoy_ch + "Norm_" + proc, run),
                                                sdiv(b, a) if a > 0 else 1.)
                elif not fixed_tf:
                    self.add_rate_param([BKG_PROC], run_bins, self.run_name(buoy_ch + "Norm", run), transfer)
                if f.datadriven and f.asimov:
                    for bb in buoy_bins:
                        if "CR" in bb:
                            continue
                        anchor_rate = self.yv(with_run(anchor_ch + bb[-2:], run), BKG_PROC, 1,
                                              "BuildShapeTransferFit datadriven asimov observation")
                        self.obs_set(with_run(bb, run), BKG_PROC,
                                     trunc_int(transfer * anchor_rate, "asimov observation in %s" % with_run(bb, run)))

    def build_abcd_fit(self):
        """BuildFit::BuildABCDFit.  Per run, never mixing runs:
          1. decompose every template target bin into template + ABCD residual (compute_templates)
          2. add the ABCD processes, at rate 1
          3. create each CR rateParam once, from the residual where the channel is templated, else the data yield
          4. the SR formulas A = B*C/D and, for a datadriven asimov fit, the SR observation = the predictions
          5. the template processes and their own transfer-factor rateParams"""
        f = self.fit
        if f.preserve_bkg and not f.datadriven:
            self.insert_direct_mc_backgrounds()
            return
        if not f.abcd_ch_ass:
            return
        self.compute_templates()
        for cat in self.cats:                       # BuildCatsSubset(_fit_bins_abcd): in _cats order
            if cat not in self.all_bins_abcd:
                continue
            # the ABCD processes start at rate 1 (rate * rateParam = expectation); since 07f9dcb only these,
            # not every non-signal process already in an ABCD bin
            if "SR" not in cat:
                self.insert_proc(cat, self.get_process(cat), 1.)
            else:
                for proc in sorted(f.abcd_ch_ass.get(channel_of(cat), {})):
                    self.insert_proc(cat, proc, 1.)
        for run in self.runs:
            self.abcd_constraints_run(run)
        for result in self.template_results:
            self.add_template_process(result)

    def data_driven_yield(self, bin_, context):
        return self.yv(bin_, BKG_PROC, 1, context)

    def abcd_control_yield(self, crbin):
        """The residual after the template in a templated target bin, the full data-driven yield otherwise."""
        if crbin in self.template_bins:
            return self.template_bins[crbin]["residual"]
        return self.data_driven_yield(crbin, "BuildABCDFit CR rate")

    def compute_template(self, tmpl, run):
        """BuildFit::ComputeABCDTemplate: target bin i = TF * source bin i + residual, in one run.  TF auto: the
        minimum target/source over bins with a source yield, so no residual is negative; a number that makes one
        negative is an error."""
        label = "ABCD template '%s' (%s -> %s%s)" % (tmpl.process, tmpl.source_channel, tmpl.target_channel,
                                                    ", " + run if run else "")
        abcd_proc = abcd_process_of_channel(self.fit.abcd_ch_ass, tmpl.target_channel)
        tbins = self.fit.abcd_bin_ass.get(tmpl.target_channel) or []
        if not tbins:
            raise ValueError(label + ": target channel has no bins")
        bins = []
        for logical in tbins:
            b = dict(target=with_run(logical, run), source=with_run(tmpl.source_channel + bin_idx(logical), run),
                     process=tmpl.process, abcd_process=abcd_proc)
            b["source_yield"] = self.data_driven_yield(b["source"], "ABCD template source yield")
            b["target_yield"] = self.data_driven_yield(b["target"], "ABCD template target yield")
            bins.append(b)
        tf = tmpl.transfer_factor
        if tmpl.auto:
            tf = float("inf")
            for b in bins:
                if b["source_yield"] > 0.:
                    tf = min(tf, b["target_yield"] / b["source_yield"])
            if not math.isfinite(tf):
                raise ValueError(label + ": cannot compute an automatic transfer factor, every source bin has zero "
                                 "yield")
        for b in bins:
            b["template"] = tf * b["source_yield"]
            b["residual"] = b["target_yield"] - b["template"]
            # only floating-point rounding is tolerated (auto TF makes the minimising bin's residual exactly zero)
            tol = 1e-9 * max(1., abs(b["target_yield"]))
            if b["residual"] < -tol:
                raise ValueError("ABCD template '%s' gives a negative residual\n  split: %s\n  bin index: %s\n"
                                 "  source bin: %s\n  target bin: %s\n  source yield: %g\n  target yield: %g\n"
                                 "  transfer factor: %g%s\n  template prediction: %g\n  residual: %g"
                                 % (tmpl.process, run or "none", bin_idx(b["target"]), b["source"], b["target"],
                                    b["source_yield"], b["target_yield"], tf, " (auto)" if tmpl.auto else "",
                                    b["template"], b["residual"]))
            if b["residual"] < 0.:
                b["residual"] = 0.
                b["template"] = b["target_yield"]
        return dict(tmpl=tmpl, run=run, tf=tf, bins=bins)

    def compute_templates(self):
        self.template_results, self.template_bins = [], {}
        for tmpl in self.templates:
            for run in self.runs:
                result = self.compute_template(tmpl, run)
                self.say("ABCD template %s%s transfer factor = %g%s" % (tmpl.process, " " + run if run else "",
                                                                        result["tf"], " (auto)" if tmpl.auto else ""))
                for b in result["bins"]:
                    if b["target"] in self.template_bins:
                        raise ValueError("ABCD target bin '%s' is templated more than once" % b["target"])
                    self.template_bins[b["target"]] = b
                self.template_results.append(result)

    def abcd_constraints_run(self, run):
        """BuildFit::BuildABCDConstraintsForSplit: A = B*C/D within one run (run None: no split)."""
        f = self.fit
        done = set()                                # each (CR bin, process) rateParam is created once
        predictions = {}                            # SR bin -> process -> datadriven asimov prediction
        for sr_ch in sorted(f.abcd_ch_ass):
            sr_bins = f.abcd_bin_ass.get(sr_ch, [])
            for proc in sorted(f.abcd_ch_ass[sr_ch]):
                cr_chs = f.abcd_ch_ass[sr_ch][proc]
                for logical_sr in sr_bins:
                    sr_bin = with_run(logical_sr, run)
                    idx = bin_idx(logical_sr)
                    match = [with_run(cr_bin, run) for cr_ch in cr_chs for cr_bin in f.abcd_bin_ass.get(cr_ch, [])
                             if bin_idx(cr_bin) == idx]
                    if len(match) < 3:
                        raise ValueError("ABCD SR bin '%s' (process '%s') needs three control-region bins with index "
                                         "%s, found %d" % (sr_bin, proc, idx, len(match)))
                    cr_yields = []
                    for crbin in match:
                        cr_yields.append(self.abcd_control_yield(crbin))
                        if (crbin, proc) not in done:
                            done.add((crbin, proc))
                            self.add_rate_param([proc], [crbin], "scale_$BIN", cr_yields[-1])
                    if f.asimov and f.datadriven:
                        pred = cr_yields[0] * sdiv(cr_yields[1], cr_yields[2])
                        if not math.isfinite(pred):
                            raise ValueError("ABCD asimov prediction for SR bin '%s' (process '%s') is not finite: "
                                             "%s = %g, %s = %g, %s = %g" % (sr_bin, proc, match[0], cr_yields[0],
                                                                           match[1], cr_yields[1], match[2],
                                                                           cr_yields[2]))
                        predictions.setdefault(sr_bin, {})[proc] = trunc_int(pred, "ABCD prediction for %s" % sr_bin)
                    args = ",".join("scale_" + b for b in match)
                    self.add_syst([proc], [sr_bin], "scale_$BIN_$PROCESS", "rateParam",
                                  formula="(@0*@1/@2)", args=args)
        # BF.x since 07f9dcb: each ABCD prediction sets only its own process's entry; other processes already in
        # the SR bin's observation (e.g. the beam-halo contribution) are kept and summed by SetObservations
        for sr_bin, preds in predictions.items():
            self.obs.setdefault(sr_bin, {}).update(preds)

    def add_template_process(self, result):
        """BuildFit::AddABCDTemplateProcess: the template process in every target bin of its run, rate = the source
        bin's yield times scale_<target>_<process>[_<run>]; for a datadriven asimov fit the target observation is
        written as template + residual."""
        tmpl, run = result["tmpl"], result["run"]
        target_bins = set(b["target"] for b in result["bins"])
        source_rates = dict((b["target"], b["source_yield"]) for b in result["bins"])
        cats = [c for c in self.cats if c in target_bins]
        if len(cats) != len(target_bins):
            raise ValueError("ABCD template '%s' (%s%s): target bins missing from the fit categories"
                             % (tmpl.process, tmpl.target_channel, ", " + run if run else ""))
        for c in cats:
            self.insert_proc(c, tmpl.process, 0.)
        for p in self.card.procs:
            if p["process"] == tmpl.process and p["bin"] in source_rates:
                p["rate"] = source_rates[p["bin"]]
        self.add_rate_param([tmpl.process], sorted(target_bins),
                            self.run_name("scale_" + tmpl.target_channel + "_$PROCESS", run), result["tf"])
        if not (self.fit.asimov and self.fit.datadriven):
            return
        for b in result["bins"]:
            original = self.sum_obs(b["target"])
            obs = self.obs[b["target"]] = {}
            obs[b["abcd_process"]] = b["residual"]
            obs[b["process"]] = b["template"]
            if b["residual"] <= 0. and b["template"] <= 0.:     # an empty target keeps the loaded observation
                obs[b["abcd_process"]] = original
            if abs(self.sum_obs(b["target"]) - original) > 1e-6 * max(1., abs(original)):
                raise ValueError("ABCD template decomposition changed the observation of '%s'" % b["target"])

    def set_observations(self):
        if not self.obs:
            log("Error: please call PrepFit to initialize observations")
            return
        for b in self.cats:
            self.card.obs[b] = self.sum_obs(b)

    def do_systematics(self):
        """BuildFit::DoSystematics.  With a run split a systematic is one nuisance per run (<name>_Run2 on the Run2
        bins, ...) unless the fit config gives it split_correlation: correlated; a name with $BIN keeps its name
        (it already differs per run through the bin)."""
        for s in self.fit.systs:
            procs = self.expand_procs(s.procs)
            bins = s.bins if s.bins else sorted(self.bins_superset)
            if s.type not in ("lnN", "lnU", "rateParam"):
                raise ValueError("systematic '%s': type '%s' is not supported by bf.py (lnN, lnU, rateParam)"
                                 % (s.name, s.type))
            nuisance_bins = {}
            for run in self.runs:
                name = s.name if (run is None or s.correlated or "$BIN" in s.name) else self.run_name(s.name, run)
                nuisance_bins.setdefault(name, []).extend(with_run(b, run) for b in bins)
            for name in sorted(nuisance_bins):      # std::map order
                self.add_syst(procs, nuisance_bins[name], name, s.type, value=s.init_val)

    def build(self, yields, signal):
        self.prep(yields, signal)
        self.build_shape_transfer_fit()
        self.build_abcd_fit()                       # includes ABCD_fit.template_processes
        self.set_observations()
        self.do_systematics()
        return self.card


# ============================================================================
# Datacard text (CombineHarvester::WriteDatacard layout)
# ============================================================================

def cell(s, width):
    """Left-justified in `width`, always followed by at least one space."""
    return s.ljust(width - 1) + " "


def _g(x):
    return "%g" % x


def _obs(x):
    """Whole numbers (and the 1e-8 placeholder) as 400.0, anything else with four decimals."""
    s = "%.4f" % x
    return "%.1f" % x if float(s) == math.floor(float(s)) else s


def write_card_text(card):
    bins = sorted(set(p["bin"] for p in card.procs) | set(card.obs))
    # columns: signals first, then backgrounds, each in insertion order
    cols = [p for p in card.procs if p["signal"]] + [p for p in card.procs if not p["signal"]]
    ids = {}                                     # signals 0 (-1, ...), backgrounds 1, 2, ... by first appearance
    nsig = nbkg = 0
    for p in cols:
        if p["process"] in ids:
            continue
        if p["signal"]:
            ids[p["process"]] = -nsig
            nsig += 1
        else:
            nbkg += 1
            ids[p["process"]] = nbkg
    nprocs = len(ids)

    sysrows = OrderedDict()                      # name -> (type, {(bin, proc): value})
    params = []
    for e in card.entries:
        if e["type"] == "rateParam":
            params.append(e)
        else:
            sysrows.setdefault((e["name"], e["type"]), {})[(e["bin"], e["process"])] = e["value"]
    namew = max([len(n) for n, _ in sysrows] + [0]) + 1
    lab1 = 13
    lab2 = max(namew + 8, lab1)

    out = []
    out.append("imax    %d number of bins" % len(bins))
    out.append("jmax    %d number of processes minus 1" % (nprocs - 1))
    out.append("kmax    * number of nuisance parameters")
    dash = "-" * 80
    out.append(dash)
    for b in bins:
        out.append("shapes * %s FAKE" % b)
    out.append(dash)
    out.append(cell("bin", lab1) + "".join(cell(b, 16) for b in sorted(card.obs)))
    out.append(cell("observation", lab1) + "".join(cell(_obs(card.obs[b]), 16) for b in sorted(card.obs)))
    out.append(dash)
    pitch = [max(16, len(p["process"]) + 1) for p in cols]
    out.append(cell("bin", lab2) + "".join(cell(p["bin"], w) for p, w in zip(cols, pitch)))
    out.append(cell("process", lab2) + "".join(cell(p["process"], w) for p, w in zip(cols, pitch)))
    out.append(cell("process", lab2) + "".join(cell(str(ids[p["process"]]), w) for p, w in zip(cols, pitch)))
    out.append(cell("rate", lab2) + "".join(cell(_g(p["rate"]), w) for p, w in zip(cols, pitch)))
    out.append(dash)
    for (name, type_) in sorted(sysrows):
        vals = sysrows[(name, type_)]
        row = cell(name, namew) + cell(type_, 8)
        row += "".join(cell(_g(vals[(p["bin"], p["process"])]) if (p["bin"], p["process"]) in vals else "-", w)
                       for p, w in zip(cols, pitch))
        out.append(row)
    # value rateParams first, formula rateParams after them, each sorted by name
    for e in sorted(params, key=lambda e: (e["formula"] is not None, e["name"], e["bin"], e["process"])):
        line = cell(e["name"], namew) + cell("rateParam", 11) + e["bin"] + " " + cell(e["process"], 11)
        if e["formula"] is not None:
            line += cell(e["formula"], 21) + e["args"]
        else:
            line += _g(card.params.get(e["name"], e["value"]))
            if e["name"] in card.ranges:
                line += " [%.4g,%.4g]" % card.ranges[e["name"]]
        out.append(line)
    return "\n".join(out) + "\n"


# ============================================================================
# Yield input
# ============================================================================

def load_json(path):
    with open(path) as f:
        return json.load(f)


def signals_in(yields):
    """JSONFactory::GetSigProcs"""
    sigs = set()
    for b in yields:
        for proc in yields[b]:
            if contains_any(proc, SIGKEYS):
                sigs.add(proc)
    return sorted(sigs)


def yields_for(yields, signal):
    """Everything except the other signals; BF.x's result for one signal does not depend on them."""
    return dict((b, dict((p, v) for p, v in procs.items() if p == signal or not contains_any(p, SIGKEYS)))
                for b, procs in yields.items())


def datacard_dir(root, fitname, extra, signal):
    d = "datacards"
    if len(fitname) > 1:
        d += "_" + fitname
    if len(extra) > 1:
        d += "_" + extra
    return os.path.join(root, d, signal)


# ============================================================================
# One task = one datacard (runs in a worker process)
# ============================================================================

def build_one(task):
    fit_path, datasplit, yields, signal, outdir, verbose = task
    fit = FitConfig(fit_path, datasplit)
    card = FitBuilder(fit, verbose).build(yields, signal)
    text = write_card_text(card)
    shutil.rmtree(outdir, ignore_errors=True)
    os.makedirs(outdir)
    path = os.path.join(outdir, signal + ".txt")
    with open(path, "w") as f:
        f.write(text)
    return path


def run_tasks(tasks, jobs):
    if jobs <= 1 or len(tasks) <= 1:
        return [build_one(t) for t in tasks]
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=min(jobs, len(tasks)), mp_context=ctx) as ex:
        return list(ex.map(build_one, tasks))


# ============================================================================
# Ctau-scan post-processing (what run_ctau_scan_bf.sh does after BF.x)
# ============================================================================

CTAU_EXTRA = re.compile(r"ctau([0-9p]+)$")     # extra name of a scan point: Z50G50_ctau30


def ctau_tag(x):
    """50 -> '50', 0.01 -> '0p01' (the token BFI puts into names)."""
    x = float(x)
    return "%d" % x if x == int(x) else str(x).replace(".", "p")


def subdirs(path):
    return [os.path.join(path, n) for n in sorted(os.listdir(path)) if os.path.isdir(os.path.join(path, n))]


def rename_signal_dirs(dc_dir, source_tag, target_tag):
    """rename_ctau_datacards.py --apply on one datacard directory."""
    sys.path.insert(0, HERE)
    import rename_ctau_datacards as rn
    if source_tag is None:
        src = rn.detect_source_ctau(dc_dir, target_tag)
        if src is None:
            raise ValueError("could not detect the source ctau in %s; pass --source-ctau" % dc_dir)
        source_tag = str(src)
    if source_tag == target_tag:
        return 0
    n = 0
    for old, new in rn.find_renames(dc_dir, source_tag, target_tag):
        if os.path.exists(new):
            log("  skipped (target exists, native sample already present): %s" % os.path.basename(new))
            continue
        os.rename(old, new)
        n += 1
    return n


def run_combine(sig_dir, method):
    """combineTool.py T2W, then the method, inside one signal directory (as run_ctau_scan_bf.sh)."""
    cards = [os.path.basename(c) for c in sorted(glob.glob(os.path.join(sig_dir, "*.txt")))]
    if not cards:
        raise ValueError("no datacard *.txt in %s" % sig_dir)
    if method == "Significance":
        run = ["-M", "Significance", "-t", "-1", "--expectSignal=1"]
    else:
        run = ["-M", "AsymptoticLimits", "-t", "-1"]
    steps = [["-M", "T2W", "-i"] + cards + ["-o", "ws.root", "--parallel", "1"],
             run + ["-d", "ws.root", "--parallel", "1"]]
    for step in steps:
        try:
            r = subprocess.run(["combineTool.py"] + step, cwd=sig_dir, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, universal_newlines=True)
        except OSError as e:
            raise ValueError("cannot run combineTool.py (%s); run inside the CMSSW + Combine environment" % e)
        if r.returncode != 0:
            raise ValueError("combineTool.py -M %s failed in %s:\n%s" % (step[1], sig_dir, (r.stderr or r.stdout)[-1500:]))
    return sig_dir


def postprocess(args, fitname, points):
    """points = {extra: datacard directory}; rename -> combine -> consolidate, in that order."""
    scan = OrderedDict((e, d) for e, d in points.items() if CTAU_EXTRA.search(e))
    if not scan:
        return
    src_tag = ctau_tag(args.source_ctau) if args.source_ctau is not None else None
    if not args.no_postprocess and not args.auto_source:     # --auto-source names the cards at the target ctau
        for extra, dc in scan.items():
            tgt = CTAU_EXTRA.search(extra).group(1)
            n = rename_signal_dirs(dc, src_tag, tgt)
            log("  renamed %d signal dir(s) to ctau %s in %s/" % (n, tgt, dc))
    if args.method:
        sig_dirs = [s for dc in scan.values() for s in subdirs(dc)]
        log("  Combine (%s) in %d signal dir(s), %d at a time" % (args.method, len(sig_dirs), max(1, args.jobs)))
        with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
            for d in ex.map(lambda s: run_combine(s, args.method), sig_dirs):
                log("  combined %s" % d)
    if args.no_postprocess:
        return
    combined_dirs = OrderedDict()
    for extra, dc in scan.items():
        combined = os.path.dirname(datacard_dir(args.out_dir, fitname, CTAU_EXTRA.sub("ctauScan", extra), "x"))
        os.makedirs(combined, exist_ok=True)
        for sig in subdirs(dc):
            dest = os.path.join(combined, os.path.basename(sig))
            shutil.rmtree(dest, ignore_errors=True)
            shutil.move(sig, dest)
            combined_dirs[combined] = combined_dirs.get(combined, 0) + 1
        try:
            os.rmdir(dc)      # the now-empty per-ctau directory; a non-empty one is kept
        except OSError:
            pass
    for combined, n in combined_dirs.items():
        log("  consolidated %d signal dir(s) into %s/" % (n, combined))


# ============================================================================
# Comparison with BF.x output
# ============================================================================

def compare_files(new, ref):
    with open(new) as a, open(ref) as b:
        x, y = a.read(), b.read()
    if x == y:
        return []
    return list(difflib.unified_diff(y.splitlines(), x.splitlines(), ref, new, lineterm="", n=0))


# ============================================================================
# Input from the AnalysisConfig (bfi.py in-process)
# ============================================================================

def check_analysis_split(fit, cfg):
    """The AnalysisConfig's samples.split must make the bins the fit's datasplit reads, and for a run split its
    sample keys must cover both runs; checked before any yields are made."""
    want = "runSplit" if fit.datasplit == "run" else "none"
    if cfg.sample_split != want:
        raise ValueError("datasplit %s needs samples.split: %s in the analysis config, which has %s (llpcombine.py "
                         "sets it in its _effective.yaml)" % (fit.datasplit, want, cfg.sample_split))
    if fit.datasplit == "run":
        check_run_split_samples(None if cfg.mc_closure else cfg.data, cfg.signals)


def bfi_inputs(args, fit):
    """[(extra, yields)] from bfi.py's machinery, no JSON needed."""
    sys.path.insert(0, HERE)
    import bfi
    bargs = bfi.build_parser().parse_args([args.analysis])
    for name in ("luminosity", "source_ctau", "target_ctau", "auto_source", "mix_sources", "source_zrate", "source_grate",
                 "target_zrate", "target_grate", "unblind", "yes", "cache_dir", "no_cache", "refresh_cache", "threads",
                 "batch", "sample_tool", "samples_json"):
        v = getattr(args, name)
        if v is not None:
            setattr(bargs, name, v)
    cfg = bfi.load_config(args.analysis, assume_yes=bargs.yes)
    check_analysis_split(fit, cfg)
    lumi = bargs.luminosity if bargs.luminosity > 0 else cfg.luminosity
    points = bfi.plan_points(cfg, bargs, args.dump_bfi or "bfi_points")
    catalog = bfi.load_sample_catalog(bargs.sample_tool, bargs.samples_json)
    inputs = bfi.Inputs(cfg, catalog, lumi, bargs.unblind)
    ycache = bfi.YieldCache(bargs.cache_dir, enabled=not bargs.no_cache, refresh=bargs.refresh_cache)
    scache = bfi.SignalCache(bargs.cache_dir, enabled=not bargs.no_cache, refresh=bargs.refresh_cache)
    holder = []

    def backend_factory():
        if not holder:
            holder.append(bfi.RDFBackend(bargs.threads))
        return holder[0]

    bfi.process_yields(inputs, ycache, backend_factory, max(1, bargs.batch))
    bfi.process_signal(inputs, scache, backend_factory, max(1, bargs.batch))
    if args.dump_bfi or bargs.mix_sources:   # the .signorm.json sidecars / --mix-sources need nTotEvts per file
        bfi.process_signal_meta(inputs, scache, backend_factory)

    scan = bool([x for g in (bargs.target_ctau or []) for x in g])
    result = []
    for p in points:
        if p.auto:
            (bfi.log_mix_sources if p.mix else bfi.log_auto_sources)(bfi.valid_signal_keys(inputs, scache), p.tau_new)
        y = bfi.assemble(inputs, p, ycache, scache)
        if args.dump_bfi:
            bfi.write_json(y, p.path)
            bfi.write_blinding_provenance(p.path, args.analysis, inputs)
            bfi.write_json(bfi.signal_norms(inputs, p, scache), bfi.signal_norm_path(p.path))
            log("  wrote %s (+ .signorm.json)" % p.path)
        parts = []
        if args.extra:
            parts.append(args.extra)
        if scan:
            parts.append("Z%dG%d" % (int(math.floor(p.z_new * 100 + 0.5)), int(math.floor(p.g_new * 100 + 0.5))))
            parts.append("ctau" + bfi.ctau_to_tag(p.tau_new))
        result.append(("_".join(parts), y))
    return result


# ============================================================================
# CLI
# ============================================================================

def _float_list(text):
    try:
        return [float(x) for x in text.split(",") if x.strip()]
    except ValueError:
        raise argparse.ArgumentTypeError("expected a number or a comma separated list, got %r" % text)


def build_parser():
    p = argparse.ArgumentParser(
        description="Build Combine datacards (BF.x) from BFI yields, or straight from an AnalysisConfig.",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("Two ways to feed it")[1])
    p.add_argument("-c", "--fit", "--config", dest="fit", required=True, help="fit config YAML (BF.x --config)")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("-i", "--BFI", dest="bfi", action="append", metavar="JSON",
                     help="BFI JSON (BF.x --BFI); repeat for several, each gets its own datacard directory")
    src.add_argument("--analysis", metavar="CONFIG", help="AnalysisConfig YAML: run bfi.py in-process")
    p.add_argument("--datasplit", choices=DATASPLITS, default=None,
                   help="run: one copy of the fit per run on <bin>_Run2/<bin>_Run3 yields (bfi.py samples.split "
                        "runSplit); none: no split (default: the fit config's datasplit, else none)")
    p.add_argument("-e", "--extra", default="", help="additional name for the datacard directory")
    p.add_argument("--CRFit", action="store_true", help="only the first signal (single-signal CR fit)")
    p.add_argument("--signal", action="append", default=None, metavar="NAME",
                   help="only build this signal (repeatable); not a BF.x option, handy with --compare")
    p.add_argument("-o", "--out-dir", default=".", help="directory that holds datacards*/ (default: .)")
    p.add_argument("-j", "--jobs", type=int, default=1, help="worker processes for the datacard stage (default 1)")
    p.add_argument("--method", choices=["Significance", "AsymptoticLimits"], default=None,
                   help="ctau scan: also run combineTool.py (T2W, then this method with -t -1) in every signal "
                        "directory; needs the CMSSW + Combine environment (default: datacards only)")
    p.add_argument("--no-postprocess", action="store_true",
                   help="ctau scan: keep the raw per-ctau directories (skip the signal-dir rename and the "
                        "consolidation into datacards_<fit>_<Z..G..>_ctauScan/)")
    p.add_argument("--compare", default=None, metavar="DIR",
                   help="directory with BF.x datacards (same datacards*/<signal>/<signal>.txt layout) to diff against")
    p.add_argument("--verbose", action="store_true", help="print the BF.x-style progress messages")
    g = p.add_argument_group("--analysis options (same meaning as in bfi.py)")
    g.add_argument("--dump-bfi", default=None, metavar="DIR", help="also write the BFI JSON(s) into DIR")
    g.add_argument("-l", "--luminosity", type=float, default=None)
    g.add_argument("--source-ctau", type=float, default=None)
    g.add_argument("--target-ctau", action="append", type=_float_list, default=None, metavar="CTAU[,CTAU...]")
    g.add_argument("--auto-source", action="store_true", default=None,
                   help="pick each target ctau's source sample per mass point (see bfi.py); excludes --source-ctau")
    g.add_argument("--mix-sources", action="store_true", default=None,
                   help="with --auto-source: every target ctau from all the ctau samples of a mass point combined")
    g.add_argument("--source-zrate", type=float, default=None)
    g.add_argument("--source-grate", type=float, default=None)
    g.add_argument("--target-zrate", type=float, default=None)
    g.add_argument("--target-grate", type=float, default=None)
    g.add_argument("--unblind", action="store_true", default=None)
    g.add_argument("--yes", action="store_true", default=None)
    g.add_argument("--cache-dir", default=None)
    g.add_argument("--no-cache", action="store_true", default=None)
    g.add_argument("--refresh-cache", action="store_true", default=None)
    g.add_argument("--threads", type=int, default=None)
    g.add_argument("--batch", type=int, default=None)
    g.add_argument("--sample-tool", default=None)
    g.add_argument("--samples-json", default=None)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.compare and os.path.realpath(args.compare) == os.path.realpath(args.out_dir):
            raise ValueError("--compare %s is the directory bf.py would write into; give -o a different "
                             "directory so the BF.x datacards are not overwritten" % args.compare)
        fit = FitConfig(args.fit, args.datasplit)
        if args.analysis:
            inputs = bfi_inputs(args, fit)
        else:
            if len(args.bfi) > 1 and args.extra:
                raise ValueError("--extra names one datacard directory; give --BFI once with it")
            # several JSONs would share one directory: name each after its file
            inputs = [(args.extra if len(args.bfi) == 1 else os.path.splitext(os.path.basename(j))[0], load_json(j))
                      for j in args.bfi]

        tasks = []
        points = OrderedDict()
        for extra, yields in inputs:
            sigs = signals_in(yields)
            if args.signal:
                sigs = [s for s in sigs if s in args.signal]
            if args.CRFit:
                if not sigs:
                    raise ValueError("requested CR fit, but no signal processes were found in the input JSON")
                sigs = sigs[:1]
            check_split_yields(fit, yields, sigs)      # every input, before any worker starts
            for s in sigs:
                d = datacard_dir(args.out_dir, fit.fitname, extra, s)
                points[extra] = os.path.dirname(d)
                tasks.append((args.fit, args.datasplit, yields_for(yields, s), s, d, args.verbose))
        if not tasks:
            log("no matching signal processes found, nothing to write")
            return 1 if args.signal else 0
        dirs = [t[3] for t in tasks]
        if len(set(dirs)) != len(dirs):
            dup = sorted(d for d in set(dirs) if dirs.count(d) > 1)[0]
            raise ValueError("two inputs would write into %s; give them distinct --extra names" % dup)
        paths = run_tasks(tasks, args.jobs)
    except ValueError as e:
        print("\nbf.py failed while building datacards\n  fit config: %s\n  error: %s" % (args.fit, e), file=sys.stderr)
        return 2

    status = 0
    for path in paths:
        line = "  wrote %s" % path
        if args.compare:
            ref = os.path.join(args.compare, os.path.relpath(path, args.out_dir))
            if not os.path.exists(ref):
                line += "   [no reference %s]" % ref
            else:
                diff = compare_files(path, ref)
                line += "   [identical to %s]" % ref if not diff else "   [DIFFERS from %s]" % ref
                if diff:
                    status = 1
                    line += "\n" + "\n".join("      " + d for d in diff[:20])
        log(line)

    if args.analysis:      # a ctau scan (extra ...ctau<N>): the steps run_ctau_scan_bf.sh does after BF.x
        try:
            postprocess(args, fit.fitname, points)
        except (ValueError, OSError) as e:
            print("\nbf.py failed after building the datacards\n  error: %s" % e, file=sys.stderr)
            return 2
    return status


if __name__ == "__main__":
    sys.exit(main())
