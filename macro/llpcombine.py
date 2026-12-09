#!/usr/bin/env python3
"""
llpcombine.py
-------------
One entry point for the LLPCombine workflow:

    analysis config -> datacards [-> rename/consolidate] -> Combine (limits, significance, FitDiagnostics) -> plot

It only DRIVES the existing tools (bf.py, rename_ctau_datacards.py, combineTool.py,
RunAndCollectLimits.py, PlotLimits.py, CollectSignificance_simple.py) as subprocesses.  It does not
import or modify them, so when one of them changes, the only thing to touch is its stage below.

`run` builds datacards and then does whatever --do asks for (default: datacards only):

    python3 macro/llpcombine.py run -c F.yaml --analysis A.yaml                  # one job, the samples' own ctau/BR
    python3 macro/llpcombine.py run -c F.yaml --analysis A.yaml --do fitdiag     # + FitDiagnostics on data_obs
    python3 macro/llpcombine.py run ... --do fitdiag --combine-args "-t -1 --expectSignal 0" --points 'gogoGZ_2300_*'
    python3 macro/llpcombine.py run ... --target-zrate 1 --target-grate 0 --do limits   # one BR point, limits JSON

    python3 macro/llpcombine.py run -c F.yaml --analysis A.yaml --source-ctau 50 \\
        --scan ctau=1,5,10,20,30,40,50,100,150,300 --do plot -j 8                # ctau scan: limits + ctau plot
    python3 macro/llpcombine.py run ... --scan ctau=1,10,50 --scan br=Z100G0,Z50G50,Z0G100 --do plot
                                                      # ctau x BR grid: one bf.py call per BR, overlay plot
    python3 macro/llpcombine.py run ... --signals T5ZgCompressed --auto-source \\
        --scan ctau=0.1,1,5,10,20,50,100,300,400 --do limits   # several ctau samples per mass point: each target
                                                      # from the sample at it, else the closest one above (else below)
    python3 macro/llpcombine.py run ... --do limits,significance,fitdiag       # several at once
    python3 macro/llpcombine.py run ... --signals T5ZgCompressed --auto-source \\
        --scan ctau=0.1,1,5,10,20,50,100,300 --do efficiency,plot     # + signal efficiency vs ctau plots
    python3 macro/llpcombine.py run ... --years run3                 # Run 3 data only, lumi = sum of 2022-2026
    python3 macro/llpcombine.py run ... --years 16,17,18,22 --signals gogoGZFastNominalSxy   # FastSim signal key
    python3 macro/llpcombine.py run ... --scan ctau=1,10,50 --scan br=Z50G50 --do plot --mask Pho,Mixed
                                                      # limits with every photon-dependent bin masked (SV only)
    python3 macro/llpcombine.py run ... --do plot --mask-bins 'DelPho_.*|Eq2Pho_.*'     # mask exactly these bins
    python3 macro/llpcombine.py run ... --plan        # print every command, run nothing
    python3 macro/llpcombine.py run ... --from limits # redo this stage and what depends on it
    python3 macro/llpcombine.py run ... --refresh-cache --do limits   # rebuild everything, no cached yields
    python3 macro/llpcombine.py status runs/<name>    # what is done / missing
    python3 macro/llpcombine.py run --from-dir runs/<name> --do fitdiag -j 8   # add a stage to a finished run,
                                                      # its datacard settings read from its run.json
    python3 macro/llpcombine.py run --like runs/<name> --signals gogoGZFastNominalSxy --name <new> --do limits
                                                      # a new run: <name>'s settings but the ones given

What gets built
    no --scan          one job, exactly as bf.py --analysis without --target-ctau: the samples' own ctau (or the
                       YAML's lifetimeWeights) and BR -> datacards/datacards_<fit>/
    --target-zrate/-grate  one BR point -> datacards/datacards_<fit>_Z..G../
    --scan br=...      several BR points, one bf.py call each -> datacards/datacards_<fit>_Z..G../ per point
    --scan ctau=...    a ctau scan (optionally x --scan br=): bf.py's per-ctau dirs, renamed and consolidated
                       into datacards/datacards_<fit>_Z..G.._ctauScan/ (one per BR)

Actions (--do, comma separated or repeated; each pulls in what it needs, in this order)
    datacards      bf.py (always; the default when --do is not given)
    consolidate    rename + merge the per-ctau dirs (automatic with --scan ctau=, never given by hand)
    limits         AsymptoticLimits (-j points at a time) + the limits JSON (RunAndCollectLimits.py)
    significance   Significance (-t -1 --expectSignal=1) in every signal dir + the significance .txt
    fitdiag        FitDiagnostics --saveShapes --saveWithUncertainties (-j points at a time), fitting the cards'
                   data_obs (no -t unless --combine-args adds it); --points picks signal dirs, links in
                   results/fitdiag/
    plot           limits + the limit-vs-ctau plot (needs --scan ctau=; one per BR, plus a multi-BR overlay)
    efficiency     signal efficiency x acceptance and SR share vs ctau per SR channel, per mass point
                   (LifetimeEff.py on the BFI JSONs; turns --dump-bfi on; no Combine, so no cmsenv needed).
                   Works with --scan ctau= (one JSON per ctau) and without (a signal key with several generated
                   lifetimes, e.g. T5Zg 0.1/20/300 cm, gives them all from one JSON).  Generated points are
                   filled markers, reweighted ones open.  -> results/lifetimeEff/<BR>/: _eff.pdf, _share.pdf,
                   _eff.json and a .root with the canvases (c_eff, c_share) and graphs, when PyROOT imports
--goal datacards|limits|significance still works: --do datacards | limits,plot | significance.

Channel mask (limits and plot only): --mask SV|Pho|Mixed[,...] masks those classes of MASK_CLASSES below (every
bin of the cards must be listed there, or the run stops naming it); --mask-bins REGEX masks the bins it fully
matches.  Each point gets a --channel-masks workspace (ws_with_masks.root) and AsymptoticLimits --setParameters
mask_<bin>=1,...; the results are ..._mask<tag> files next to the unmasked ones (tag: PhoMixed, or Bins<hash>).

Everything of one `run` lives under one directory (default runs/<fitname>):

    datacards/   bf.py output (datacards_<fit>[...]/<signal>/<signal>.txt), per-ctau dirs consolidated for a scan
    bfi/         the BFI JSONs and their .signorm.json sidecars, with --dump-bfi (or --do efficiency)
    results/     limits/ (limits JSON + their plots), significance .txt, brOverlay/ (multi-BR overlay), fitdiag/,
                 lifetimeEff/<BR>/ (efficiency plots, numbers and a .root with the canvases)
    run.json     which stages finished and with which settings.  A rerun skips a finished stage whose own
                 settings did not change, and redoes it (and what depends on it) when they did.  Datacard
                 settings (configs, overrides, scan, bf.py arguments) are the exception: changing them needs
                 --from datacards (or another --name), so a typo cannot wipe a finished run.  A stage that
                 stopped part way (a failed point, Ctrl-C) resumes on the same command: limits and fitdiag
                 skip the points already done; --from <stage> or new settings redo every point.

Standalone verbs, one-shot (no run.json, nothing to resume) -- each is `run`'s adapter for one tool,
callable on its own to debug a single point or redo one step by hand:

    python3 macro/llpcombine.py yields --analysis A.yaml --source-ctau 50 --target-ctau 30 -o DIR
    python3 macro/llpcombine.py datacards -c F.yaml --analysis A.yaml -o DIR                  # native ctau
    python3 macro/llpcombine.py datacards -c F.yaml --analysis A.yaml --target-ctau 30 -o DIR
    python3 macro/llpcombine.py datacards -c F.yaml --bfi Z50G50_ctau30.json -o DIR
    python3 macro/llpcombine.py combine DIR/datacards_.../ --method Significance -j 8
    python3 macro/llpcombine.py combine DIR/datacards_.../ --method FitDiagnostics -n X --combine-args "-t -1"
    python3 macro/llpcombine.py combine runs/<name> --method FitDiagnostics -j 8     # every card set of a run
    python3 macro/llpcombine.py collect DIR/datacards_.../ --goal limits -s gogoGZ
    python3 macro/llpcombine.py plot results/....json --lumi 259.3 -m 2300 1300 1000
    python3 macro/llpcombine.py plot runs/*/results/limits/*_ctauScan_gogoGZ_limits.json --lumi 259.3   # BR overlay
    python3 macro/llpcombine.py efficiency --json runs/<name>/bfi/*.json -o DIR      # efficiency plots, BFI JSONs
    python3 macro/llpcombine.py efficiency --analysis A.yaml --signals T5ZgCompressed_22 -o DIR   # bfi.py first

AnalysisConfig overrides (run, yields, datacards --analysis): --years picks the data eras (run2, run3, all, or
MET16..MET26), replacing samples.data and dropping the YAML's sampleLumis; --signals replaces the signal sample
key(s) (e.g. FastSim vs FullSim); --lumi sets the luminosity outright (bfi.py/bf.py -l); --samples-json adds or
redefines sample keys.  The luminosities themselves follow BFI's ConfigParser: analysis.luminosity becomes the sum
over the data years (LUMI_FB below), and a year-suffixed signal gets its run's total when it is the only signal year
of that run, else its own year's (sampleLumis overriding either).  The bins, regions and cuts always come from the YAML: the tools get a copy of it,
<name>_effective.yaml in the run/output directory, in which only analysis/samples/sampleLumis are rewritten.

Run split (run, datacards, yields): the fit config's `datasplit: run`, or --datasplit run|none overriding it,
builds one copy of the fit per run on <bin>_Run2/<bin>_Run3 bins; samples.split is set to match (runSplit) in
the _effective.yaml.  The data years (the YAML's, or --years) and the year-suffixed signal keys must each
include at least one Run 2 and one Run 3 year, or the run stops before any yields are made:
    python3 macro/llpcombine.py run -c F.yaml --analysis A.yaml --datasplit run --years 18,22,23

Pass-through: --bf-args "..." goes to bf.py (run), --combine-args "..." to combineTool.py (run: the stages that
take it, fitdiag for now; combine --method FitDiagnostics).  A bare `--` still works too: everything after it
goes to bf.py (run, datacards), bfi.py (yields), or combineTool.py (combine --method FitDiagnostics).

Adding an action: write stage_<name>(run) and add one Stage(...) line to STAGES.

Needs (LPC): cmsenv for `combine` and any action that runs Combine.  Datacard-only steps do not.
"""

import argparse
import contextlib
import fnmatch
import glob
import hashlib
import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor, as_completed

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)             # LLPCombine/, for shortening the paths printed to the terminal
PYTHON = sys.executable

# One entry per tool the controller drives: the ONLY places that know how to call them.
SCRIPTS = {
    "bf": os.path.join(HERE, "bf.py"),
    "bfi": os.path.join(HERE, "bfi.py"),
    "rename": os.path.join(HERE, "rename_ctau_datacards.py"),
    "limits": os.path.join(HERE, "RunAndCollectLimits.py"),
    "plot_limits": os.path.join(HERE, "PlotLimits.py"),
    "collect_sig": os.path.join(HERE, "CollectSignificance_simple.py"),
    "lifetime_eff": os.path.join(HERE, "LifetimeEff.py"),
}

# the old --goal values, as --do lists (the stages themselves are STAGES, next to their bodies below)
GOAL_ALIASES = OrderedDict([("datacards", ["datacards"]), ("limits", ["limits", "plot"]),
                            ("significance", ["significance"])])
MANIFEST_VERSION = 2        # 2: per-stage settings in run.json; 1 (no "version"): one settings block for the run
PER_CTAU = re.compile(r"^(datacards_.+)_ctau([0-9p]+)$")     # datacards_<fit>_Z50G50_ctau30

# Integrated luminosity (fb^-1) of each data-era key of SampleTool's MasterDict.  --years picks a subset and
# analysis.luminosity becomes the sum of the picked entries, so nobody has to know the per-year numbers.
# This is the ONE luminosity table of the Python pipeline: bfi.py (and so bf.py) builds YEAR_LUMI from it.
LUMI_FB = OrderedDict([
    ("MET16", 36.31375334),
    ("MET17", 41.47984914),
    ("MET18", 59.83242240),
    ("MET22", 34.74861939),
    ("MET23", 28.39726347),
    ("MET24", 108.95279750),
    ("MET25", 109.15061210),
    ("MET26", 25.79379009),
])
ERA_GROUPS = OrderedDict([("run2", ["MET16", "MET17", "MET18"]),
                          ("run3", ["MET22", "MET23", "MET24", "MET25", "MET26"]),
                          ("all", list(LUMI_FB))])
# Limit-plot defaults per analysis: the high-dm (BigGuy) limits sit about a decade lower than the compressed
# (LittleGuy) ones, and each has its own benchmark mass points (mGo, mN2, mN1).  --ymin/--ymax and -m override
# them; neither analysis detected -> PlotLimits.py's own defaults.
PLOT_DEFAULTS = OrderedDict([
    ("BigGuy", {"yrange": (1e-2, 1e2), "mass_points": [(2300, 1300, 1000), (2500, 1200, 500)]}),
    ("LittleGuy", {"yrange": (1e-1, 1e3), "mass_points": [(2300, 2200, 2100), (2300, 2250, 2200)]}),
])
# top-level AnalysisConfig blocks the overrides may rewrite; everything else (bins, regions, cuts) is copied as is
OVERRIDE_BLOCKS = ("analysis", "samples", "sampleLumis")
# the fit's datasplit (bf.py) -> the samples.split the AnalysisConfig needs for bfi.py to make matching bins
SAMPLE_SPLIT = OrderedDict([("none", "none"), ("run", "runSplit")])

# --mask classes per analysis: which channels are SV-only, photon-only, or SV + photon (Mixed).  Keyed by the bin
# name without its trailing bin index (Ch5CRgeq1PhoBHEarlyBin01 -> Ch5CRgeq1PhoBHEarlyBin, MixDel_SR10 -> MixDel_SR).
# Every bin of a datacard must be listed under its analysis, or --mask stops and names it: a bin nobody classified
# is never silently left unmasked.  The analysis is analysis_kind() of the fit/analysis names.
MASK_CLASSES = OrderedDict([
    ("BigGuy", OrderedDict([
        ("SV", ["Ch1CRGeLep", "Ch2CRGeLep", "Ch2SRGeLep", "Ch3CRGeHad", "Ch4CRGeHad", "Ch4SRGeHad"]),
        ("Pho", ["Ch5CRgeq1PhoBHEarlyBin", "Ch6CRgeq1PhoBHLateBin", "Ch7CRgeq1PhoNotBHEarlyBin",
                 "Ch8SRgeq1PhoNotBHLateBin", "Ch9CReq1PhoMedIsoPromptBin", "Ch10CReq1PhoTightIsoPromptBin",
                 "Ch10SReq1PhoTightIsoPromptBin", "Ch11CReq2PhoMedIsoPromptBin", "Ch12CReq2PhoTightIsoPromptBin",
                 "Ch12SReq2PhoTightIsoPromptBin", "Ch15CRgeq1PhoMedIsoEarly", "Ch16CRgeq1PhoMedIsoLate",
                 "Ch17CRgeq1PhoTightIsoEarly"]),
        ("Mixed", ["Ch13CRgeq1SVLowDxygeq1PhoNotBHLate", "Ch14CRgeq1SVHighDxygeq1PhoNotBHLate",
                   "Ch14SRgeq1SVHighDxygeq1PhoNotBHLate"]),
    ])),
    ("LittleGuy", OrderedDict([
        ("SV", ["SVonly_AnchorCR", "SVonly_CR", "SVonly_SR"]),
        ("Pho", ["DelPho_BHEarlyCR", "DelPho_BHLateCR", "DelPho_NotBHEarlyCR", "DelPho_NotBHLateSR",
                 "DelPho_MedIsoEarlyCR", "DelPho_MedIsoLateCR", "DelPho_TightIsoEarlyCR",
                 "Eq2Pho_MedIsoCR", "Eq2Pho_TightIsoCR", "Eq2Pho_TightIsoSR"]),
        ("Mixed", ["MixDel_AnchorCR", "MixDel_CR", "MixDel_SR", "MixPrompt_AnchorCR", "MixPrompt_CR", "MixPrompt_SR"]),
    ])),
])
MASK_WS = "ws_with_masks.root"      # the name RunAndCollectLimits.py --mask uses too, so it reuses ours


class StageError(Exception):
    pass


class SettingsError(Exception):
    pass


def log(msg):
    print(msg, flush=True)


def quote(cmd):
    return " ".join(shlex.quote(str(c)) for c in cmd)


def short(path):
    """Absolute path under REPO -> relative to REPO, for what gets printed (never for what gets run).
    A cvmfs/CMSSW path (the interpreter, /cvmfs libraries) is outside REPO and comes back unchanged."""
    path = str(path)
    if not path.startswith(REPO + os.sep):
        return path
    rel = os.path.relpath(path, REPO)
    return rel + "/" if path.endswith(os.sep) and not rel.endswith("/") else rel      # relpath drops a trailing slash


def disp(cmd):
    """cmd, for printing: the interpreter as 'python3' and every REPO path shortened."""
    return [("python3" if str(c) == PYTHON else short(c)) for c in cmd]


def file_sha1(path):
    """Contents hash of a config, so editing it in place (e.g. new input files) is a settings change."""
    with open(path, "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def ctau_tag(x):
    """50 -> '50', 0.01 -> '0p01' (the token BFI puts into names)."""
    x = float(x)
    return "%d" % x if x == int(x) else str(x).replace(".", "p")


def sh(cmd, plan, cwd=None):
    """Print a command and (unless --plan) run it, output streaming to the terminal.
    The printed form is shortened for readability; the command actually run always uses full paths,
    so it works regardless of the caller's own cwd."""
    log("$ " + quote(disp(cmd)) + ("    (in %s)" % short(cwd) if cwd else ""))
    if plan:
        return
    if subprocess.call([str(c) for c in cmd], cwd=cwd) != 0:
        raise StageError("command failed: " + quote(disp(cmd)))


# ============================================================================
# AnalysisConfig overrides: data years (-> luminosity), signal sample keys, luminosity.  The selection
# (bins, regions, cuts) always comes from the YAML; only the analysis/samples/sampleLumis blocks change.
# ============================================================================

def parse_years(text):
    """'run2', 'run3', 'all', 'MET16', '16', '2016', or a comma list of them -> data keys in LUMI_FB order."""
    picked = set()
    for tok in (t.strip() for t in text.split(",")):
        if not tok:
            continue
        if tok.lower() in ERA_GROUPS:
            picked.update(ERA_GROUPS[tok.lower()])
            continue
        yy = tok.upper()[3:] if tok.upper().startswith("MET") else (tok[2:] if len(tok) == 4 else tok)
        if "MET" + yy not in LUMI_FB or (len(tok) == 4 and not tok.startswith("20")):
            raise argparse.ArgumentTypeError("--years: unknown year %r (known: %s, or %s)"
                                             % (tok, ", ".join(LUMI_FB), ", ".join(ERA_GROUPS)))
        picked.add("MET" + yy)
    if not picked:
        raise argparse.ArgumentTypeError("--years: no year given")
    return [k for k in LUMI_FB if k in picked]


def existing_file(text):
    if not os.path.isfile(text):
        raise argparse.ArgumentTypeError("no such file: %s (relative paths are from %s)" % (text, os.getcwd()))
    return text


def parse_keys(text):
    keys = [k.strip() for k in text.split(",") if k.strip()]
    if not keys:
        raise argparse.ArgumentTypeError("expected one or more comma separated sample keys")
    return keys


def add_override_args(p, lumi_help):
    g = p.add_argument_group("AnalysisConfig overrides (the event selection itself always comes from the YAML)")
    g.add_argument("--years", type=parse_years, default=None, metavar="Y1,Y2,...",
                   help="data eras replacing samples.data: run2, run3, all, or MET16..MET26 (also 16 or 2016); "
                        "analysis.luminosity becomes the sum of theirs (%s fb-1)"
                        % ", ".join("%s %g" % kv for kv in LUMI_FB.items()))
    g.add_argument("--signals", type=parse_keys, default=None, metavar="KEY[,KEY...]",
                   help="signal sample key(s) replacing samples.signals, e.g. a FastSim key")
    g.add_argument("--lumi", type=float, default=None, help=lumi_help)
    g.add_argument("--samples-json", type=existing_file, default=None, metavar="JSON",
                   help="JSON {key: [files]} adding to / overriding SampleTool's sample keys (passed to bfi.py)")


def has_overrides(args):
    return any(getattr(args, a, None) is not None for a in ("years", "signals", "lumi", "samples_json"))


def add_datasplit_arg(p, default_help):
    p.add_argument("--datasplit", choices=list(SAMPLE_SPLIT), default=None,
                   help="run: one copy of the fit per run (Run2/Run3 bins, samples.split runSplit), needing data and "
                        "signal keys of both runs; none: no split (default: %s)" % default_help)


def _bf():
    sys.path.insert(0, HERE)
    import bf
    return bf


def fit_datasplit(fit, override):
    """The datasplit bf.py builds `fit` with: --datasplit, else the fit config's own (else none)."""
    try:
        return _bf().FitConfig(fit, override).datasplit
    except ValueError as e:
        raise SettingsError(str(e))


def _bfi():
    sys.path.insert(0, HERE)
    import bfi
    return bfi


def resolved_lumi(raw, samples, lumi_yaml):
    """The luminosity BFI ends up with for these samples (bfi.resolve_luminosities, the port of ConfigParser's
    ResolveLuminosities): the sum over the data years, or the YAML's without data.  Its errors (a data key without a
    year, a run with signal years but no data, ...) are raised here, before any yields are made."""
    bfi = _bfi()
    cfg = bfi.AnalysisConfig()
    cfg.luminosity = lumi_yaml
    cfg.signals = list(samples.get("signals") or [])
    cfg.sample_split = str(samples.get("split") or "none")
    datayrs = set()
    for d in samples.get("data") or []:
        y = bfi.data_year_token(d)
        if not y:
            raise SettingsError("cannot determine the data-taking year of data sample '%s'" % d)
        datayrs.add(y)
    sigyrs = set(y for y in (bfi.signal_year_token(x) for x in cfg.signals) if y)
    try:
        with contextlib.redirect_stdout(io.StringIO()):     # its warnings come again from bfi.py itself
            bfi.resolve_luminosities(cfg, raw, datayrs, sigyrs, assume_yes=True)
    except ValueError as e:
        raise SettingsError(str(e))
    return cfg.luminosity


def check_run_split(raw, samples):
    """Run split: every data and signal key must have a year and both runs must be covered, checked here so a bad
    --years (or config) stops before bfi.py makes any yields.  An MC closure has no data to check."""
    mc_closure = bool((raw.get("mc_closure") or {}).get("enabled"))
    try:
        _bf().check_run_split_samples(None if mc_closure else list(samples.get("data") or []),
                                      list(samples.get("signals") or []))
    except ValueError as e:
        raise SettingsError(str(e))


def _plain(x):
    """OrderedDict -> dict, recursively (yaml.safe_dump cannot represent OrderedDict)."""
    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_plain(v) for v in x]
    return x


def _dump_block(key, d):
    """One top-level mapping in block style, each value as JSON (valid YAML flow), as the configs write them."""
    return "%s:\n%s" % (key, "".join("  %s: %s\n" % (k, json.dumps(_plain(v))) for k, v in d.items()))


def _top_blocks(lines):
    """{top-level key: (first line, end line)} of a YAML text, by indentation, trailing blank lines excluded."""
    starts = [(m.group(1), i) for i, m in enumerate(re.match(r"^([A-Za-z_][\w.]*)\s*:", ln) for ln in lines) if m]
    blocks = {}
    for n, (key, i) in enumerate(starts):
        end = starts[n + 1][1] if n + 1 < len(starts) else len(lines)
        while end > i + 1 and (not lines[end - 1].strip() or lines[end - 1].startswith("#")):
            end -= 1      # blank lines and the next block's heading comments stay where they are
        blocks.setdefault(key, (i, end))
    return blocks


def effective_analysis(src, out_dir, args, datasplit=None):
    """Apply --years/--signals/--lumi/--samples-json, and the fit's datasplit, to the AnalysisConfig `src`.
    datasplit ('none'/'run', None: keep the config's samples.split) sets samples.split to what bf.py needs; with a
    run split the (overridden) data and signal keys are checked to cover both runs.
    Returns (path to give bfi.py/bf.py, its text or None, luminosity, overrides dict or None).  Without overrides
    the path is `src` itself.  Otherwise it is <out_dir>/<name>_effective.yaml, for the caller to write (with
    write_text) once it is committed to it: the source text with only the analysis/samples/sampleLumis blocks
    rewritten (anchors and aliases elsewhere untouched), checked to parse to the source config but for them."""
    with open(src) as f:
        text = f.read()
    raw = yaml.safe_load(text.replace("\t", "  ")) or {}
    lumi0 = float((raw.get("analysis") or {}).get("luminosity", 0))
    split0 = str((raw.get("samples") or {}).get("split") or "none")        # bfi.py's default
    split = SAMPLE_SPLIT[datasplit] if datasplit else split0
    if not has_overrides(args) and split == split0:
        if split == "runSplit":
            check_run_split(raw, raw.get("samples") or {})
        return src, None, resolved_lumi(raw, raw.get("samples") or {}, lumi0), None
    new = OrderedDict((k, OrderedDict(raw.get(k) or {})) for k in OVERRIDE_BLOCKS)
    ov = OrderedDict()
    if split != split0:
        new["samples"]["split"] = ov["split"] = split
    if args.years is not None:
        new["samples"]["data"] = ov["data"] = list(args.years)
    if args.signals is not None:
        new["samples"]["signals"] = ov["signals"] = list(args.signals)
    # with --years the signal luminosities follow from the data years (BFI's ResolveLuminosities): a sampleLumis
    # written for the YAML's own data years would override them, so it goes
    if args.years is not None and new["sampleLumis"]:
        new["sampleLumis"] = OrderedDict()
        ov["sampleLumis"] = "dropped (--years)"
    # what BFI makes of the data years; --lumi then overrides it (-l to bfi.py/bf.py)
    years_lumi = resolved_lumi(dict(raw, **{k: _plain(v) for k, v in new.items()}), new["samples"], lumi0)
    lumi = args.lumi if args.lumi is not None else years_lumi
    if lumi <= 0:
        raise SettingsError("luminosity must be positive (got %g)" % lumi)
    new["analysis"]["luminosity"] = ov["luminosity"] = lumi
    if args.samples_json is not None:
        ov["samples_json"] = os.path.abspath(args.samples_json)
        ov["samples_json_sha1"] = file_sha1(args.samples_json)

    check_sample_keys(args, new["samples"])
    if split == "runSplit":
        check_run_split(raw, new["samples"])

    lines = text.splitlines(True)
    blocks = _top_blocks(lines)
    for key in sorted((k for k in blocks if k in OVERRIDE_BLOCKS), key=lambda k: -blocks[k][0]):  # bottom-up
        i, end = blocks[key]
        lines[i:end] = [_dump_block(key, new[key])] if new[key] else []
    for key in OVERRIDE_BLOCKS:
        if key not in blocks and new[key]:
            lines.append("\n" + _dump_block(key, new[key]))
    out_text = "# generated by llpcombine.py from %s\n# overrides: %s\n\n%s" % (src, json.dumps(ov), "".join(lines))

    expect = dict(raw)
    expect.update((k, _plain(new[k])) for k in OVERRIDE_BLOCKS if new[k])
    for k in OVERRIDE_BLOCKS:
        if not new[k] and k in blocks:      # emptied (sampleLumis under --years): removed
            expect.pop(k, None)
    got = yaml.safe_load(out_text.replace("\t", "  ")) or {}
    for k in set(expect) | set(got):
        if json.dumps(got.get(k), sort_keys=True, default=str) != json.dumps(expect.get(k), sort_keys=True, default=str):
            raise SettingsError("could not rewrite %s safely (top-level %r came out different); "
                                "edit a copy of the YAML by hand instead" % (src, k))

    path = os.path.join(out_dir, os.path.splitext(os.path.basename(src))[0] + "_effective.yaml")
    note = " (--lumi; the data years alone give %g)" % years_lumi if args.lumi is not None else ""
    log("analysis config: %s -> %s\n  data %s   luminosity %g fb-1%s   signals %s%s" % (
        short(os.path.abspath(src)), short(os.path.abspath(path)), "+".join(new["samples"].get("data") or []) or "-",
        lumi, note, ",".join(new["samples"].get("signals") or []) or "-",
        "   split %s" % split if split != "none" else ""))
    return path, out_text, lumi, ov


def write_text(path, text, plan):
    if text is None or plan:
        return
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def check_sample_keys(args, samples):
    """Fail now, not after a long bfi.py run that just skipped them, on overridden keys no catalog defines."""
    tool = os.path.join(REPO, "src", "SampleTool.cpp")
    if not os.path.exists(tool):
        return
    sys.path.insert(0, HERE)
    import bfi
    catalog = bfi.load_sample_catalog(tool, args.samples_json)
    for what, attr in (("data", "years"), ("signals", "signals")):
        bad = [k for k in samples.get(what) or [] if k not in catalog] if getattr(args, attr) is not None else []
        if bad:
            raise SettingsError("samples.%s key(s) %s not defined in %s%s" % (
                what, ", ".join(bad), short(tool), " or " + args.samples_json if args.samples_json else ""))


def samples_json_args(args):
    return ["--samples-json", os.path.abspath(args.samples_json)] if getattr(args, "samples_json", None) else []


def split_args(text):
    """--bf-args / --combine-args "..." -> argv list, split like a shell would."""
    return shlex.split(text) if text else []


def select_points(dirs, patterns):
    """The signal dirs whose name matches one of the --points glob patterns (all of them without patterns)."""
    if not patterns:
        return list(dirs)
    return [d for d in dirs if any(fnmatch.fnmatchcase(os.path.basename(d), p) for p in patterns)]



# ============================================================================
# Unblinding guard
# ============================================================================
# bfi.py blinds data by bin NAME only (any bin with "SR" in it), and --unblind lifts that for every bin.  The guard
# looks at what each bin actually selects.  Skimmer flags follow KUCMSSkimmer's convention (as LLPStandardPlots'
# src/selections.py classifies them): ...ValSR/...ValCR = validation region, a CR by construction; ...SR = signal
# region; ...CR = control region; no suffix = inclusive (overlaps the SRs, e.g. passNPhoGe1SelectionLateSignal).
# A bin touches a real SR when it REQUIRES an SR flag, or requires an inclusive flag and no CR flag, or requires no
# flag at all (raw cuts cannot be classified, so they count as SR).  Vetoed flags (!flag, == 0) never count.
# --unblind on such a config stops unless --unblind-signal-region is also given: validation configs unblind with
# --unblind alone, the real unblinding takes the second, deliberate flag.

_FLAG_TOKEN_RE = re.compile(r'(!\s*)?\b(pass\w+)\b(?:\s*(==|!=)\s*(\d+))?')


def _flag_class(flag):
    if re.search(r"Val(SR|CR)", flag):
        return "cr"
    if "SR" in flag:
        return "sr"
    if "CR" in flag:
        return "cr"
    return "inclusive"


def _flatten(x):
    if isinstance(x, (list, tuple)):
        for y in x:
            for z in _flatten(y):
                yield z
    elif x is not None:
        yield str(x)


def real_sr_bins(analysis_yaml):
    """[(bin, reason)] for every bin of the AnalysisConfig that selects (part of) a real signal region."""
    with open(analysis_yaml) as f:
        raw = yaml.safe_load(f) or {}
    out = []
    for name, body in (raw.get("bins") or {}).items():
        cuts = list(_flatten(body.get("cuts") if isinstance(body, dict) else body))
        required = []
        for cut in cuts:
            for m in _FLAG_TOKEN_RE.finditer(cut):
                neg, flag, op, val = m.groups()
                vetoed = bool(neg) or (op == "==" and val == "0") or (op == "!=" and val != "0")
                if not vetoed:
                    required.append(flag)
        classes = set(_flag_class(fl) for fl in required)
        if "sr" in classes:
            out.append((str(name), "requires %s" % ", ".join(sorted(fl for fl in required if _flag_class(fl) == "sr"))))
        elif not required:
            out.append((str(name), "requires no skimmer selection flag (cannot be classified)"))
        elif "inclusive" in classes and "cr" not in classes:
            out.append((str(name), "requires only inclusive flags (%s)" % ", ".join(sorted(set(required)))))
    return out


def check_unblind(args, passthrough):
    """None, or the error message when --unblind would open a real signal region without --unblind-signal-region."""
    if "--unblind" not in passthrough or not getattr(args, "analysis", None):
        return None
    bad = real_sr_bins(args.analysis)
    if not bad:
        log("unblind guard: every bin of %s is a CR or validation region: --unblind allowed" % args.analysis)
        return None
    if getattr(args, "unblind_signal_region", False):
        log("unblind guard: --unblind-signal-region given: UNBLINDING %d real signal-region bin(s) of %s"
            % (len(bad), args.analysis))
        return None
    lines = ["  %-45s %s" % b for b in bad[:25]] + (["  ... and %d more" % (len(bad) - 25)] if len(bad) > 25 else [])
    return ("--unblind would show data in %d bin(s) of %s that select a real signal region:\n%s\n"
            "Use a validation config, or add --unblind-signal-region to really unblind the analysis."
            % (len(bad), args.analysis, "\n".join(lines)))


def add_unblind_sr_arg(p):
    p.add_argument("--unblind-signal-region", action="store_true",
                   help="allow --unblind (passed to bf.py/bfi.py) on a config whose bins select real signal "
                        "regions; without it --unblind works on CR/validation-only configs only")

# ============================================================================
# One run = one directory + a manifest of finished stages
# ============================================================================

class Run:
    def __init__(self, args, bf_extra):
        self.args = args
        self.plan = args.plan
        self.bf_extra = list(bf_extra) + split_args(args.bf_args)     # `--` and --bf-args: both go to bf.py
        self.combine_args = split_args(args.combine_args)
        with open(args.fit) as f:
            self.fitname = str(yaml.safe_load(f).get("fitname", "fit"))
        self.root = os.path.abspath(args.out or os.path.join("runs", args.name or self.fitname))
        # the AnalysisConfig bf.py reads: args.analysis, or its copy with --years/--signals/--lumi and the fit's
        # datasplit (--datasplit, else the fit config's) applied
        self.analysis, self.analysis_text, lumi, self.overrides = effective_analysis(
            args.analysis, self.root, args, datasplit=fit_datasplit(args.fit, args.datasplit))
        self.lumi = "%g" % lumi
        self.dc = os.path.join(self.root, "datacards")
        self.res = os.path.join(self.root, "results")
        self.bfi_dir = os.path.join(self.root, "bfi") if args.dump_bfi else None
        self.mpath = os.path.join(self.root, "run.json")
        self.ctaus = args.scan.get("ctau")      # "1,5,10" as bf.py takes it, or None: no ctau scan
        self.brs = br_points(args)      # [(zrate, grate), ...], or [None] = bf.py's default (YAML, else 50/50)
        # the limits' channel mask: None, {"classes": [...]} (--mask) or {"bins": REGEX} (--mask-bins)
        self.mask = OrderedDict([("classes", args.mask)]) if args.mask else \
            OrderedDict([("bins", args.mask_bins)]) if args.mask_bins else None
        self.mask_tag = mask_tag(self.mask)
        # the run's settings as a whole: what `status` and llpresults.py show.  Keys that are new since per-stage
        # settings are only written when given, so a run.json from before them keeps the same params block.
        self.params = self.legacy_params()
        for key, v in (("combine_args", self.combine_args), ("points", args.points),
                       ("dump_bfi", bool(args.dump_bfi)), ("mask", self.mask)):
            if v:
                self.params[key] = v
        self.manifest = self.fresh_manifest()
        self.resume = False     # set per stage by cmd_run: True = continuing an unfinished attempt, same settings

    def legacy_params(self):
        """The one settings block every run.json has had (version 1 compared it as a whole)."""
        a = self.args
        p = OrderedDict([("fit", os.path.abspath(a.fit)), ("analysis", os.path.abspath(a.analysis)),
                         ("fit_sha1", file_sha1(a.fit)), ("analysis_sha1", file_sha1(a.analysis)),
                         ("source_ctau", a.source_ctau), ("scan", dict(a.scan)),
                         ("signal", a.signal), ("bf_extra", self.bf_extra)])
        if self.overrides:      # only when given, as target_br below
            p["analysis_overrides"] = self.overrides
        # only when given, so a run.json from before the BR options still matches its own settings
        if self.brs != [None]:
            p["target_br"] = [list(b) for b in self.brs]
        if a.source_zrate is not None or a.source_grate is not None:
            p["source_br"] = [a.source_zrate, a.source_grate]
        if a.datasplit is not None:     # only when given; the fit config's own is in fit_sha1
            p["datasplit"] = a.datasplit
        if a.auto_source:               # only when given, as datasplit
            p["auto_source"] = True
        return p

    def fresh_manifest(self):
        # stages: finished ones; started: the settings of a stage that began but has not finished (yet), so a
        # rerun with the same settings resumes it (per-point stages skip the points already done)
        return OrderedDict([("version", MANIFEST_VERSION), ("params", self.params), ("stages", OrderedDict()),
                            ("started", OrderedDict())])

    # -- manifest ----------------------------------------------------------
    def stage_params(self, stage):
        return STAGES[stage].params(self)

    def is_current(self, stage):
        """Finished, with the settings this invocation would use for it."""
        rec = self.manifest["stages"].get(stage)
        return bool(rec) and same_json(rec.get("params"), self.stage_params(stage))

    def load(self):
        if not os.path.exists(self.mpath):
            return
        with open(self.mpath) as f:
            old = json.load(f, object_pairs_hook=OrderedDict)
        redo_all = self.args.from_stage == "datacards"
        if old.get("version") != MANIFEST_VERSION:
            # version 1: one settings block for the whole run.  Same settings -> keep its finished stages,
            # stamped with today's per-stage settings (they are the same ones); otherwise as version 1 did.
            if not same_json(old["params"], self.legacy_params()):
                if old["stages"] and not redo_all:
                    raise SettingsError(self.changed_msg("fit or analysis config path or contents, analysis "
                                                         "overrides, scan, source ctau, signal or bf.py arguments"))
                return
            for s, rec in old["stages"].items():
                if s in STAGES:
                    rec["params"] = self.stage_params(s)
                    self.manifest["stages"][s] = rec
            return
        done = old["stages"].get("datacards")
        if done and not same_json(done.get("params"), self.stage_params("datacards")) and not redo_all:
            raise SettingsError(self.changed_msg("fit or analysis config path or contents, analysis overrides, "
                                                 "scan, BR, source ctau/BR, bf.py arguments or --dump-bfi"))
        self.manifest["stages"] = old["stages"]
        self.manifest["started"] = old.get("started", OrderedDict())

    def changed_msg(self, what):
        return ("%s was made with different datacard settings (%s).\n  use another --name/--out, or add --from "
                "datacards to redo everything with the new settings" % (self.mpath, what))

    def save(self):
        if self.plan:
            return
        os.makedirs(self.root, exist_ok=True)
        self.manifest["params"] = self.params
        with open(self.mpath, "w") as f:
            json.dump(self.manifest, f, indent=2)

    def invalidate(self, stage):
        """Forget `stage` and every stage that depends on it, directly or not."""
        for s in [stage] + dependents(stage):
            self.manifest["stages"].pop(s, None)
            self.manifest["started"].pop(s, None)

    # -- datacard directories ---------------------------------------------
    def card_sets(self):
        """The datacard directories the Combine stages work on: the consolidated ..._ctauScan/ dirs of a ctau
        scan, else bf.py's own datacards_<fit>[_Z..G..]/ dirs."""
        pat = "datacards_*_ctauScan" if self.ctaus else "datacards_*"
        return sorted(d for d in glob.glob(os.path.join(self.dc, pat)) if os.path.isdir(d))

    def expected_card_sets(self):
        if self.ctaus:
            tags = [br_tag(b) if b is not None else "<Z..G..>" for b in self.brs]
            return [os.path.join(self.dc, "datacards_%s_%s_ctauScan" % (self.fitname, t)) for t in tags]
        return [os.path.join(self.dc, "datacards_%s%s" % (self.fitname, "_" + br_tag(b) if b is not None else ""))
                for b in self.brs]

    def card_sets_or_placeholder(self):
        """card_sets(); under --plan, before anything exists, the names they will have."""
        sets = self.card_sets()
        if sets:
            return sets
        if self.plan:
            return self.expected_card_sets()
        raise StageError("no datacard directories in %s (did the datacards stage run?)" % short(self.dc))


def same_json(a, b):
    return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


# ============================================================================
# Stage bodies -- each is the one adapter for one tool.  Every path is an explicit argument, so these
# are shared by `run` (its Run-managed directory) and the standalone verbs (whatever directory the
# caller names): there is exactly one implementation of what each tool needs, not two that can drift apart.
# ============================================================================

def build_datacards(fit, out_dir, jobs, plan, analysis=None, target_ctau=None, bfi=None, source_ctau=None,
                    extra_args=(), br=None, source_br=(None, None), name_extra=None, dump_bfi=None, datasplit=None,
                    auto_source=False, lumi=None):
    """bf.py: yields (from --analysis [+ --target-ctau]) or existing --bfi JSON(s) -> datacards.  Without
    target_ctau, --analysis builds the one point the samples (or the YAML's lifetimeWeights) give.
    br = (zrate, grate) to reweight the signal to (None: bf.py's default); source_br = what it was generated with.
    name_extra = bf.py -e (datacards_<fit>_<name_extra>/); dump_bfi = directory for the BFI JSON(s);
    datasplit = bf.py --datasplit (None: the fit config's); auto_source = bf.py --auto-source (each target ctau
    from the closest sample at or above it, per mass point, instead of one source_ctau); lumi = bf.py -l (--lumi:
    BFI otherwise replaces analysis.luminosity with the data years' sum)."""
    cmd = [PYTHON, SCRIPTS["bf"], "-c", fit]
    if datasplit:
        cmd += ["--datasplit", datasplit]
    if bfi:
        for j in bfi:
            cmd += ["--BFI", j]
    else:
        cmd += ["--analysis", analysis]
        if target_ctau:
            cmd += ["--target-ctau", target_ctau]
    cmd += ["-j", jobs, "-o", out_dir]
    if name_extra:
        cmd += ["-e", name_extra]
    if dump_bfi:
        cmd += ["--dump-bfi", dump_bfi]
    if source_ctau is not None:
        cmd += ["--source-ctau", source_ctau]
    if auto_source:
        cmd.append("--auto-source")
    if lumi is not None:
        cmd += ["-l", repr(float(lumi))]
    if br is not None:
        cmd += ["--target-zrate", "%g" % br[0], "--target-grate", "%g" % br[1]]
    for flag, v in zip(("--source-zrate", "--source-grate"), source_br):
        if v is not None:
            cmd += [flag, "%g" % v]
    with open(SCRIPTS["bf"]) as f:
        if "--no-postprocess" in f.read():      # the controller does the rename/consolidation itself
            cmd.append("--no-postprocess")
    sh(cmd + list(extra_args), plan)


def consolidate(dc_dir, source_ctau=None, plan=False, required=False, auto_source=False):
    """rename signal dirs source->target ctau, then move all of them into datacards_<fit>_<extra>_ctauScan/
    (what run_ctau_scan_bf.sh did after BF.x).  A plain (non-scan) build has no datacards_*_ctau<N>/ to
    find: that is a no-op unless required=True, which is what `run` uses to catch a real problem.
    auto_source: the cards are already named at the target ctau (bf.py --auto-source), so no rename."""
    if plan:
        if auto_source:
            log("# in every %s/datacards_*_ctau<N>/: signal dirs already named at ctau <N> (--auto-source)"
                % short(dc_dir))
        else:
            log("# in every %s/datacards_*_ctau<N>/: rename signal dirs from ctau %s to <N> (rename_ctau_datacards.py),"
                % (short(dc_dir), source_ctau if source_ctau is not None else "<auto-detected>"))
        log("# then move them all into %s/datacards_*_ctauScan/ and remove the emptied per-ctau dirs" % short(dc_dir))
        return
    sys.path.insert(0, HERE)
    import rename_ctau_datacards as rn
    src = ctau_tag(source_ctau) if source_ctau is not None else None
    found = 0
    for d in sorted(glob.glob(os.path.join(dc_dir, "datacards_*_ctau*"))):
        m = PER_CTAU.match(os.path.basename(d))
        if not m or not os.path.isdir(d):
            continue
        found += 1
        tgt = m.group(2)
        s = tgt if auto_source else src
        if s is None:
            det = rn.detect_source_ctau(d, tgt)
            if det is None:
                raise StageError("could not detect the source ctau in %s; pass --source-ctau" % d)
            s = str(det)
        n = 0
        if s != tgt:
            for old, new in rn.find_renames(d, s, tgt):
                if os.path.exists(new):
                    log("  skipped (target exists, native sample already present): %s" % os.path.basename(new))
                    continue
                os.rename(old, new)
                n += 1
        combined = os.path.join(dc_dir, m.group(1) + "_ctauScan")
        os.makedirs(combined, exist_ok=True)
        moved = 0
        for sig in sorted(x for x in glob.glob(os.path.join(d, "*")) if os.path.isdir(x)):
            dest = os.path.join(combined, os.path.basename(sig))
            shutil.rmtree(dest, ignore_errors=True)
            shutil.move(sig, dest)
            moved += 1
        try:
            os.rmdir(d)
        except OSError:
            pass
        log("  ctau %s: renamed %d, moved %d signal dir(s) into %s/" % (tgt, n, moved, os.path.basename(combined)))
    if not found:
        if required:
            raise StageError("no datacards_*_ctau<N>/ directories in %s (did the datacards stage run?)" % dc_dir)
        log("  no datacards_*_ctau<N>/ directories in %s: nothing to consolidate" % short(dc_dir))


def point_mass(sig_dir):
    """gogoGZ_2300_1300_1000_50 -> '2300_1300_1000_50', the -n tag RunAndCollectLimits.py uses."""
    name = os.path.basename(sig_dir)
    return name[name.find("_") + 1:]


def combine_card_sets(path):
    """`combine`'s directory argument -> the datacard directories to run in.  A run directory (or its
    datacards/) holds card sets: its datacards_*_ctauScan/ ones when there are any (a ctau scan, as
    Run.card_sets), else every datacards_*/.  Anything else is taken to be one card set itself.
    [] for a run directory without any card set."""
    run_dir = os.path.isdir(os.path.join(path, "datacards"))
    dc = os.path.join(path, "datacards") if run_dir else path
    sets = sorted(d for d in glob.glob(os.path.join(dc, "datacards_*")) if os.path.isdir(d))
    scans = [d for d in sets if d.endswith("_ctauScan")]
    return scans or sets or ([] if run_dir else [path])


def signal_dirs(dc_dir, points=None):
    """The signal dirs of one datacard directory, only those matching the --points globs when given."""
    return select_points(sorted(x for x in glob.glob(os.path.join(dc_dir, "*")) if os.path.isdir(x)), points)


def run_points(sigs, one, jobs, what):
    """one(sig_dir) -> (sig_dir, error or None) in every dir of sigs, `jobs` at a time, with [i/N] progress.
    A failed point does not stop the others.  Returns the failed dirs.  The one pool behind every per-point
    Combine method (limits, significance, FitDiagnostics)."""
    log("  %s in %d signal dir(s), %d at a time" % (what, len(sigs), jobs))
    t0, failed = time.time(), []
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        for i, fut in enumerate(as_completed([ex.submit(one, s) for s in sigs]), 1):
            d, err = fut.result()
            log("  [%d/%d] %s%s  (%.0fs)" % (i, len(sigs), os.path.basename(d),
                                            "  FAILED: " + err if err else "", time.time() - t0))
            if err:
                failed.append(d)
    return failed


def points_failed(what, failed):
    names = [os.path.basename(d) for d in failed]
    return StageError("%s failed in %d signal dir(s): %s%s" % (what, len(names), ", ".join(names[:5]),
                                                              " ..." if len(names) > 5 else ""))


def combine_point(sig_dir, pre, post, out_name, inputs=None):
    """combineTool.py <pre> -d <sig_dir>/*.txt <post> (pre = -M <method> ...) in one signal dir, its output in
    <sig_dir>/<method>.log since several run at once.  inputs: what -d gets instead of the cards (a workspace).
    Success = exit code 0 and <sig_dir>/<out_name> written (an old one is removed first, so it cannot pass for
    a new one).  Returns (sig_dir, error or None)."""
    cards = inputs or sorted(glob.glob(os.path.join(sig_dir, "*.txt")))
    if not cards:
        return sig_dir, "no datacard *.txt"
    out = os.path.join(sig_dir, out_name)
    if os.path.exists(out):
        os.remove(out)
    logf = os.path.join(sig_dir, pre[1] + ".log")
    with open(logf, "w") as f:
        rc = subprocess.call(["combineTool.py"] + list(pre) + ["-d"] + cards + list(post), stdout=f, stderr=subprocess.STDOUT)
    if rc != 0 or not os.path.exists(out):
        return sig_dir, "combineTool.py exited %d%s, see %s" % (
            rc, "" if os.path.exists(out) else " and wrote no " + out_name, short(logf))
    return sig_dir, None


def combine_one(sig_dir, method):
    """combineTool.py T2W + method inside one signal directory (as run_ctau_scan_bf.sh).
    Returns (sig_dir, error or None), for run_points."""
    cards = [os.path.basename(c) for c in sorted(glob.glob(os.path.join(sig_dir, "*.txt")))]
    if not cards:
        return sig_dir, "no datacard *.txt"
    run_step = ["-M", "Significance", "-t", "-1", "--expectSignal=1"] if method == "Significance" \
        else ["-M", "AsymptoticLimits", "-t", "-1"]
    steps = [["-M", "T2W", "-i"] + cards + ["-o", "ws.root", "--parallel", "1"],
             run_step + ["-d", "ws.root", "--parallel", "1"]]
    for step in steps:
        r = subprocess.run(["combineTool.py"] + step, cwd=sig_dir, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, universal_newlines=True)
        if r.returncode != 0:
            return sig_dir, "combineTool.py -M %s exited %d:\n%s" % (step[1], r.returncode,
                                                                    (r.stderr or r.stdout)[-1500:])
    return sig_dir, None


FITDIAG_PRE = ["-M", "FitDiagnostics", "--saveShapes", "--saveWithUncertainties"]
FITDIAG_RUN_SPLIT = ["--saveOverallShapes"]     # overall_total_covar: the Run2 x Run3 covariance, to merge runs in plots


def is_run_split_card(card):
    """True if any bin of the datacard carries the run-split suffix (_Run2/_Run3)."""
    return any(re.search(r"_Run[23]$", b) for b in card_bins(card))


def fitdiag_output(name):
    return "fitDiagnostics%s.root" % name


def combine_fitdiagnostics(dc_dir, name, jobs, plan, extra_args=(), points=None, skip_done=False):
    """FitDiagnostics in every signal dir of dc_dir (those matching the --points globs, if given), one
    combineTool.py call per dir, `jobs` at a time, as the limits: combineTool.py -M FitDiagnostics
    --saveShapes --saveWithUncertainties -d <dir>/<card>.txt -n <name> --there, log in <dir>/FitDiagnostics.log.
    No separate T2W step: FitDiagnostics text2workspaces a plain .txt datacard itself.  It fits whatever
    data_obs the card holds (no -t); extra_args (--combine-args) go on the end, e.g. -t -1.  skip_done leaves
    out dirs that already have fitDiagnostics<name>.root (resuming the same settings).  Run-split cards
    (<bin>_Run2/<bin>_Run3) also get --saveOverallShapes, so the plots can merge the runs with their covariance.
    Returns (dirs with a result, failed dirs)."""
    post = ["-n", name, "--there"] + list(extra_args)
    if plan:
        log("$ (in each signal dir of %s%s%s, %d at a time)  %s" % (
            short(dc_dir), " matching " + " or ".join(points) if points else "",
            " without a result" if skip_done else "", jobs,
            quote(["combineTool.py"] + FITDIAG_PRE + ["-d", "<dir>/*.txt"] + post)))
        log("  (+ %s for run-split cards)" % " ".join(FITDIAG_RUN_SPLIT))
        return [], []
    sigs = signal_dirs(dc_dir, points)
    if not sigs:
        raise StageError("no signal directories in %s%s" % (dc_dir, " match --points " + ",".join(points) if points else ""))
    for d in sigs:
        n = len(glob.glob(os.path.join(d, "*.txt")))
        if n != 1:      # --there + one -n: a second card in the dir would overwrite the first one's output
            raise StageError("%s has %d datacard(s); FitDiagnostics --there needs exactly one per signal dir" % (d, n))
    out = fitdiag_output(name)
    todo = [d for d in sigs if not (skip_done and os.path.exists(os.path.join(d, out)))]
    if len(todo) < len(sigs):
        log("  %d of %d signal dir(s) already have %s (same settings), skipping them" % (len(sigs) - len(todo), len(sigs), out))
    split = {d for d in todo if is_run_split_card(glob.glob(os.path.join(d, "*.txt"))[0])}
    if split:
        log("  %d of %d signal dir(s) have run-split cards: adding %s" % (
            len(split), len(todo), " ".join(FITDIAG_RUN_SPLIT)))
    split_pre = FITDIAG_PRE + [x for x in FITDIAG_RUN_SPLIT if x not in post]
    failed = run_points(todo, lambda d: combine_point(d, split_pre if d in split else FITDIAG_PRE, post, out), jobs,
                        "FitDiagnostics -n %s" % name) if todo else []
    return [d for d in sigs if d not in failed], failed


def link_fitdiagnostics(sigs, name, out_dir, plan, clear=False):
    """results/fitdiag/<card set>/<signal>_fitDiagnostics<name>.root -> the file beside each datacard
    (relative links, so the run directory can be moved).  clear: drop the links of an earlier fit first."""
    if plan:
        log("# link each %s into %s/" % (fitdiag_output(name), short(out_dir)))
        return
    if clear and os.path.isdir(out_dir):
        shutil.rmtree(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    for d in sigs:
        dst = os.path.join(out_dir, "%s_%s" % (os.path.basename(d), fitdiag_output(name)))
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(os.path.relpath(os.path.join(d, fitdiag_output(name)), out_dir), dst)
    log("  %d fitDiagnostics file(s) linked in %s/" % (len(sigs), short(out_dir)))


def run_combine(dc_dir, method, jobs, plan, name=None, extra_args=(), points=None):
    """combineTool.py in every signal dir of one top-level datacard directory, `jobs` at a time (run_points).
    Significance / AsymptoticLimits: T2W then the method, per signal dir (as run_ctau_scan_bf.sh).
    FitDiagnostics: see combine_fitdiagnostics; name/extra_args/points apply."""
    if method == "FitDiagnostics":
        ok, failed = combine_fitdiagnostics(dc_dir, name or "Test", jobs, plan, extra_args, points)
        if failed:
            raise points_failed("FitDiagnostics", failed)
        return ok
    if plan:
        log("$ (in each signal dir of %s, %d at a time)  combineTool.py -M T2W -i *.txt -o ws.root --parallel 1"
            % (short(dc_dir), jobs))
        run_step = "-M Significance -t -1 --expectSignal=1" if method == "Significance" else "-M AsymptoticLimits -t -1"
        log("$ (in each signal dir of %s)  combineTool.py %s -d ws.root --parallel 1" % (short(dc_dir), run_step))
        return []
    sigs = signal_dirs(dc_dir)
    if not sigs:
        raise StageError("no signal directories in %s" % dc_dir)
    failed = run_points(sigs, lambda s: combine_one(s, method), jobs, method)
    if failed:
        raise points_failed(method, failed)
    return sigs


def limits_output(sig_dir, tag=None):
    """The AsymptoticLimits file of one signal dir; with a mask, the name RunAndCollectLimits.py --mask-tag uses."""
    return "higgsCombine_%s%s.AsymptoticLimits.mH120.root" % (point_mass(sig_dir), "_mask" + tag if tag else "")


def mask_tag(mask):
    """The file-name label of a mask (..._mask<tag>): the classes joined (PhoMixed), or for --mask-bins
    'Bins' + 8 hex of the regex's sha1 (run.json keeps the regex itself)."""
    if not mask:
        return None
    if "classes" in mask:
        return "".join(mask["classes"])
    return "Bins" + hashlib.sha1(mask["bins"].encode()).hexdigest()[:8]


def card_bins(card):
    """The bin names of a datacard, from its first `bin` line (the observation block)."""
    with open(card) as f:
        for line in f:
            t = line.split()
            if t and t[0] == "bin":
                return t[1:]
    raise StageError("no 'bin' line in %s" % short(card))


def bin_channel(b):
    """MASK_CLASSES key of a bin: its name without the run-split suffix (_Run2/_Run3) and the trailing bin index."""
    return re.sub(r"\d+$", "", re.sub(r"_Run[23]$", "", b))


def masked_bins(bins, mask, kind, where):
    """The bins of `bins` (one datacard's, `where` names it) that `mask` masks.  --mask: every bin must be in
    MASK_CLASSES[kind], and every asked class must have a bin; --mask-bins: the regex (full match) must hit a bin.
    Masking nothing or everything is an error too."""
    if "bins" in mask:
        rx = re.compile(mask["bins"])
        hit = [b for b in bins if rx.fullmatch(b)]
        what = "--mask-bins %r" % mask["bins"]
    else:
        what = "--mask %s" % ",".join(mask["classes"])
        if kind is None:
            raise StageError("%s: cannot tell BigGuy from LittleGuy from the fit/analysis names, so MASK_CLASSES "
                             "does not apply; use --mask-bins REGEX" % what)
        cls_of = {ch: cls for cls, chans in MASK_CLASSES[kind].items() for ch in chans}
        unknown = [b for b in bins if bin_channel(b) not in cls_of]
        if unknown:
            chans = list(OrderedDict.fromkeys(bin_channel(b) for b in unknown))
            raise StageError(
                "%s: %d bin(s) of %s are in no class of MASK_CLASSES[%r] (llpcombine.py):\n    %s\n  channel(s) "
                "not listed: %s\n  add each channel to its class (SV, Pho or Mixed) under %r there -- or, if this "
                "is not a %s card, the fit/analysis names picked the wrong analysis"
                % (what, len(unknown), where, kind, " ".join(unknown), ", ".join(chans), kind, kind))
        empty = [c for c in mask["classes"] if not any(cls_of[bin_channel(b)] == c for b in bins)]
        if empty:
            raise StageError("%s: %s has no %s bin (MASK_CLASSES[%r])" % (what, where, "/".join(empty), kind))
        hit = [b for b in bins if cls_of[bin_channel(b)] in mask["classes"]]
    if not hit:
        raise StageError("%s matches no bin of %s; its bins: %s" % (what, where, " ".join(bins)))
    if len(hit) == len(bins):
        raise StageError("%s masks every bin of %s: nothing would be left to fit" % (what, where))
    return hit


def resolve_mask(run, dc_dir):
    """(tag, masked bins) for the <signal> dirs of one card set, or None without a mask.  Every dir must have one
    card, all with the same bins (the mask is one --setParameters for the whole set).  Under --plan, before the
    cards exist, the bins are None."""
    if not run.mask:
        return None
    sigs = [d for d in signal_dirs(dc_dir) if run.args.signal in os.path.basename(d)]
    if not sigs:
        if run.plan:
            return run.mask_tag, None
        raise StageError("no %s signal directories in %s" % (run.args.signal, short(dc_dir)))
    ref = None
    for d in sigs:
        cards = glob.glob(os.path.join(d, "*.txt"))
        if len(cards) != 1:
            raise StageError("%s has %d datacard(s); a masked workspace needs exactly one per signal dir"
                             % (short(d), len(cards)))
        bins = card_bins(cards[0])
        if ref is None:
            ref = (d, bins)
        elif sorted(bins) != sorted(ref[1]):
            raise StageError("%s and %s have different bins; one mask cannot cover both"
                             % (short(ref[0]), short(d)))
    kind = analysis_kind([run.args.fit, run.fitname, run.args.analysis])
    hit = masked_bins(ref[1], run.mask, kind, short(ref[0]))
    log("  mask%s: %d of %d bins masked in %s: %s" % (run.mask_tag, len(hit), len(ref[1]),
                                                     os.path.basename(dc_dir), " ".join(hit)))
    return run.mask_tag, hit


def mask_params(bins):
    """--setParameters value masking `bins` (None under --plan, before the cards exist)."""
    return ",".join("mask_%s=1" % b for b in bins) if bins is not None else "mask_<bin>=1,..."


def limits_one(sig_dir, mask=None):
    """AsymptoticLimits in one signal dir, exactly as RunAndCollectLimits.py runs it (-n _<mass> --there), so
    it finds the output and skips the dir.  Like RunAndCollectLimits.py, a failed point does not stop the
    others (RunAndCollectLimits.py then retries it once, serially).  mask (tag, bins): as its --mask-tag/
    --mask-params, on a --channel-masks workspace (MASK_WS, rebuilt when missing or older than the card)."""
    if not mask:
        return combine_point(sig_dir, ["-M", "AsymptoticLimits", "--there", "-n", "_" + point_mass(sig_dir)], [],
                             limits_output(sig_dir))
    tag, bins = mask
    card = glob.glob(os.path.join(sig_dir, "*.txt"))[0]
    ws = os.path.join(sig_dir, MASK_WS)
    if not os.path.exists(ws) or os.path.getmtime(ws) < os.path.getmtime(card):
        if os.path.exists(ws):
            os.remove(ws)
        logf = os.path.join(sig_dir, "T2W.log")
        with open(logf, "w") as f:
            rc = subprocess.call(["combineTool.py", "-M", "T2W", "-i", os.path.basename(card), "-o", MASK_WS,
                                  "--channel-masks", "--parallel", "1"], cwd=sig_dir, stdout=f, stderr=subprocess.STDOUT)
        if rc != 0 or not os.path.exists(ws):
            return sig_dir, "T2W --channel-masks exited %d%s, see %s" % (
                rc, "" if os.path.exists(ws) else " and wrote no " + MASK_WS, short(logf))
    return combine_point(sig_dir, ["-M", "AsymptoticLimits", "--there", "-n", "_%s_mask%s" % (point_mass(sig_dir), tag)],
                         ["--setParameters", mask_params(bins)], limits_output(sig_dir, tag), inputs=[ws])


def run_limits(dc_dir, signal, jobs, plan, skip_done=True, mask=None):
    """AsymptoticLimits in every <signal> dir of dc_dir (without a result yet, if skip_done), `jobs` at a time."""
    tag = mask[0] if mask else None
    if plan:
        if mask:
            log("$ (in each %s dir of %s%s, %d at a time)  combineTool.py -M T2W -i <card>.txt -o %s --channel-masks"
                % (signal, short(dc_dir), " without a result" if skip_done else "", jobs, MASK_WS))
            log("$   then  combineTool.py -M AsymptoticLimits --there -n _<mass>_mask%s -d <dir>/%s --setParameters %s"
                % (tag, MASK_WS, mask_params(mask[1])))
        else:
            log("$ (in each %s dir of %s%s, %d at a time)  combineTool.py -M AsymptoticLimits "
                "--there -n _<mass> -d <dir>/*.txt" % (signal, short(dc_dir), " without a result" if skip_done else "", jobs))
        return
    sigs = [d for d in signal_dirs(dc_dir) if signal in os.path.basename(d)
            and not (skip_done and os.path.exists(os.path.join(d, limits_output(d, tag))))]
    if not sigs:
        return
    failed = run_points(sigs, lambda d: limits_one(d, mask), jobs,
                        "AsymptoticLimits" + (" (mask%s)" % tag if tag else ""))
    if failed:
        log("  %d of %d point(s) failed; RunAndCollectLimits.py retries them once, serially" % (len(failed), len(sigs)))


def collect_limits(dc_dir, signal, out_dir, plan, jobs=1, skip_done=True, mask=None):
    """AsymptoticLimits in every signal dir (skipped where it already ran, if skip_done), `jobs` at a time, then
    RunAndCollectLimits.py collects them into <name>_<signal>_limits.json (it would run any still-missing
    point itself, serially).  RunAndCollectLimits.py names the file itself and writes it into limits/ under
    its own cwd, so the file lands in out_dir/limits/; out_dir is not a filename.  mask (tag, bins): ..._limits_mask<tag>.json, from
    the masked results only."""
    run_limits(dc_dir, signal, jobs, plan, skip_done, mask)
    if not plan:
        os.makedirs(out_dir, exist_ok=True)
    # the subprocess's cwd is about to become out_dir, so a relative dc_dir must be resolved first, or it
    # would be read relative to out_dir instead of to where this was invoked from
    dc_dir = os.path.abspath(dc_dir)
    # RunAndCollectLimits.py builds paths as "{directory}{name}", so the directory must end in '/'
    cmd = [PYTHON, SCRIPTS["limits"], "-d", dc_dir.rstrip("/") + "/", "-s", signal]
    if mask:
        cmd += ["--mask-tag", mask[0], "--mask-params", mask_params(mask[1])]
    sh(cmd, plan, cwd=out_dir)


def collect_significance(dc_dir, out_path, plan):
    """CollectSignificance_simple.py: '<mass point dir> <significance>' per line -> out_path."""
    d = os.path.dirname(out_path)
    if d and not plan:
        os.makedirs(d, exist_ok=True)
    sh([PYTHON, SCRIPTS["collect_sig"], "-d", dc_dir, "-o", out_path], plan)


def analysis_kind(names):
    """'BigGuy' or 'LittleGuy' from config/fit/JSON names, else None.  Some compressed fitnames lack 'LittleGuy'
    (Compressed_v5), and 'NonCompressed' contains 'Compressed', so the BigGuy markers are tested first."""
    names = [os.path.basename(str(n)) for n in names if n]
    if any("BigGuy" in n or "NonCompressed" in n for n in names):
        return "BigGuy"
    if any("LittleGuy" in n or "Compressed" in n for n in names):
        return "LittleGuy"
    return None


def plot_limits(json_paths, lumi, mass_points, extra, plan, ymin=None, ymax=None, xmin=None, xmax=None, kind=None):
    """PlotLimits.py: limit vs ctau (several json_paths = its own multi-BR overlay mode). The PDF(s) land
    next to the first JSON -- PlotLimits.py derives their name from the path it is given, not from cwd.
    Unset mass_points/ymin/ymax take the PLOT_DEFAULTS of `kind` (default: guessed from the JSON names)."""
    kind = kind or analysis_kind(json_paths)
    if kind:
        d = PLOT_DEFAULTS[kind]
        mass_points = mass_points or d["mass_points"]
        ymin = d["yrange"][0] if ymin is None else ymin
        ymax = d["yrange"][1] if ymax is None else ymax
    cmd = [PYTHON, SCRIPTS["plot_limits"], "-i"] + list(json_paths) + ["--lumi", str(lumi)]
    for mp in mass_points or []:
        cmd += ["--mass-point"] + [str(x) for x in mp]
    if extra:
        cmd += ["--extra", extra]
    for flag, v in (("--ymin", ymin), ("--ymax", ymax), ("--xmin", xmin), ("--xmax", xmax)):
        if v is not None:
            cmd += [flag, str(v)]
    sh(cmd, plan)


# -- `run`'s thin wrappers: pull the paths for one managed run out of the Run object ------------------

def stage_datacards(run):
    a = run.args
    write_text(run.analysis, run.analysis_text, run.plan)
    # else signal points (or whole BR/ctau points) from the previous inputs survive into this build
    stale = sorted(d for d in glob.glob(os.path.join(run.dc, "datacards_*")) if os.path.isdir(d))
    if run.bfi_dir and os.path.isdir(run.bfi_dir):
        stale.append(run.bfi_dir)
    for old in stale:
        log("  removing previous %s/" % short(old))
        if not run.plan:
            shutil.rmtree(old)
    # one bf.py call per BR point: bf.py takes a ctau list but a single BR.  In a ctau scan each call writes its
    # own datacards_<fit>_Z..G.._ctau<N>/ dirs, which consolidate into one ..._ctauScan/ per BR; without one,
    # bf.py names the dir after the fit alone, so an explicit BR point goes into its name with -e Z..G..
    for i, br in enumerate(run.brs, 1):
        if br is not None and len(run.brs) > 1:
            log("  BR point %d/%d: %s" % (i, len(run.brs), br_tag(br)))
        # --refresh-cache: the first call recomputes every yield; the later BR points then read what it wrote
        refresh = ["--refresh-cache"] if a.refresh_cache and i == 1 else []
        build_datacards(a.fit, run.dc, a.jobs, run.plan, analysis=run.analysis, target_ctau=run.ctaus,
                        source_ctau=a.source_ctau, extra_args=samples_json_args(a) + run.bf_extra + refresh, br=br,
                        source_br=(a.source_zrate, a.source_grate),
                        name_extra=br_tag(br) if br is not None and not run.ctaus else None, dump_bfi=run.bfi_dir,
                        datasplit=a.datasplit, auto_source=a.auto_source, lumi=a.lumi)


def stage_consolidate(run):
    consolidate(run.dc, source_ctau=run.args.source_ctau, plan=run.plan, required=True,
                auto_source=run.args.auto_source)


def stage_limits(run):
    sets = run.card_sets_or_placeholder()
    masks = [resolve_mask(run, c) for c in sets]      # every card set checked before any Combine runs
    for c, mask in zip(sets, masks):
        collect_limits(c, run.args.signal, run.res, run.plan, run.args.jobs, skip_done=run.resume, mask=mask)


def limits_json(run, card_set):
    """results/limits/<card set>_<signal>_limits[_mask<tag>].json, as RunAndCollectLimits.py names it (it writes
    into a limits/ subdirectory of its cwd, which collect_limits sets to results/)."""
    return os.path.join(run.res, "limits", "%s_%s_limits%s.json" % (os.path.basename(card_set)[len("datacards_"):],
                                                          run.args.signal, "_mask" + run.mask_tag if run.mask else ""))


def stage_significance(run):
    if not run.plan:
        os.makedirs(run.res, exist_ok=True)
    for c in run.card_sets_or_placeholder():
        run_combine(c, "Significance", run.args.jobs, run.plan)
        out = os.path.join(run.res, os.path.basename(c)[len("datacards_"):] + "_significance.txt")
        collect_significance(c, out, run.plan)


def stage_fitdiag(run):
    a = run.args
    failed = []
    for c in run.card_sets_or_placeholder():
        ok, bad = combine_fitdiagnostics(c, a.fitdiag_name, a.jobs, run.plan, run.combine_args, a.points,
                                         skip_done=run.resume)
        link_fitdiagnostics(ok, a.fitdiag_name, os.path.join(run.res, "fitdiag", os.path.basename(c)[len("datacards_"):]),
                            run.plan, clear=not run.resume)
        failed += bad
    if failed:     # after every card set: a failed point does not stop the others
        raise points_failed("FitDiagnostics", failed)


def stage_plot(run):
    a = run.args
    jsons = []
    for c in run.card_sets_or_placeholder():
        js = limits_json(run, c)
        if not run.plan and not os.path.exists(js):
            raise StageError("expected limits JSON not found: %s" % js)
        plot_limits([js], run.lumi, a.mass_point, a.extra, run.plan, **plot_range(run))
        jsons.append((c, js))
    if len(run.brs) > 1:
        plot_br_overlay(run, jsons)


def bfi_json_groups(bfi_dir):
    """The BFI JSONs in bfi_dir, grouped by the BR point in their names: {"Z50G50": [paths], ...} ("" without
    one).  The .signorm.json sidecars are left out (LifetimeEff.py finds each next to its JSON)."""
    groups = OrderedDict()
    for p in sorted(glob.glob(os.path.join(bfi_dir, "*.json"))):
        if p.endswith(".signorm.json"):
            continue
        m = BR_IN_NAME.search(os.path.basename(p)[:-len(".json")])
        groups.setdefault(m.group(1) if m else "", []).append(p)
    return groups


def lifetime_eff(jsons, out_dir, plan, mass_points=None, signal=None, text=None):
    """LifetimeEff.py: efficiency (and SR share) vs ctau plots of the BFI JSONs, into out_dir."""
    cmd = [PYTHON, SCRIPTS["lifetime_eff"], "--json"] + list(jsons) + ["-o", out_dir]
    for m in mass_points or []:
        cmd += ["-m"] + [str(x) for x in m]
    if signal:
        cmd += ["-s", signal]
    if text:
        cmd += ["--text", text]
    sh(cmd, plan)


def stage_efficiency(run):
    """results/lifetimeEff/<BR>/: one LifetimeEff.py call per BR point, on that point's BFI JSONs (every ctau of
    a scan, or the one JSON of the samples' own lifetimes)."""
    a = run.args
    if run.plan and not os.path.isdir(run.bfi_dir):
        groups = OrderedDict((br_tag(b) if b is not None else "", [os.path.join(run.bfi_dir, "*.json")])
                             for b in run.brs)
    else:
        groups = bfi_json_groups(run.bfi_dir)
        if not groups:
            raise StageError("no BFI JSONs in %s (the datacards stage writes them with --dump-bfi)"
                             % short(run.bfi_dir))
    base = os.path.join(run.res, "lifetimeEff")
    for br, jsons in groups.items():
        out = os.path.join(base, br or "nominal")
        if os.path.isdir(out) and not run.plan:     # plots of mass points or BR points no longer in the run
            shutil.rmtree(out)
        lifetime_eff(jsons, out, run.plan, a.mass_point, a.signal, a.extra)


def plot_range(run):
    """Axis options of `run`'s plots; the analysis kind comes from the fit/analysis names, not the JSON names."""
    a = run.args
    return dict(ymin=a.ymin, ymax=a.ymax, xmin=a.xmin, xmax=a.xmax,
                kind=analysis_kind([a.fit, run.fitname, a.analysis]))


BR_IN_NAME = re.compile(r"(?:^|_)(Z\d+G\d+)(?=_|$)")                  # the Z..G.. token anywhere in a name
BR_AT_END = re.compile(r"_(Z\d+G\d+|\d+PhoBR\d+ZBR)$")               # where limit_tools.ReadLimitsBRs reads it


def br_overlay_inputs(json_paths, odir, plan):
    """The files to hand PlotLimits.py's multi-BR mode.  It takes each curve's BR from the LAST '_' token of
    the file name (limit_tools.ReadLimitsBRs: ..._Z100G0.json) and labels anything else 50PhoBR50ZBR, so files
    without it would silently overwrite each other.  Names already ending in distinct BR tokens are used as
    they are; otherwise each file's one Z..G.. token (the run's <fit>_Z100G0_ctauScan_<signal>_limits.json)
    is moved to the end in a copy in odir, <fit>_ctauScan_<signal>_limits_Z100G0.json, and the PDFs land
    there too.  A file with no Z..G.. token, or two files with the same one, is an error."""
    stems = [os.path.splitext(os.path.basename(p))[0] for p in json_paths]
    at_end = [BR_AT_END.search(st) for st in stems]
    if all(at_end) and len({m.group(1) for m in at_end}) == len(at_end):
        return list(json_paths)
    staged, seen = [], {}
    for path, stem in zip(json_paths, stems):
        tags = BR_IN_NAME.findall(stem)
        if len(tags) != 1:
            raise StageError("cannot tell the BR of %s: expected one Z<N>G<M> token in the file name, found %s"
                             % (path, ", ".join(tags) if tags else "none"))
        tag = tags[0]
        if tag in seen:
            raise StageError("%s and %s are both %s: one file per BR point in an overlay" % (seen[tag], path, tag))
        seen[tag] = path
        base = re.sub(r"(?:^|_)%s(?=_|$)" % tag, "", stem).strip("_")
        dst = os.path.join(odir, "%s_%s.json" % (base, tag))
        if not plan:
            os.makedirs(odir, exist_ok=True)
            shutil.copyfile(path, dst)
        staged.append(dst)
    return staged


def plot_br_overlay(run, jsons):
    """PlotLimits.py's multi-BR mode on every BR's limits JSON, through copies in results/brOverlay/."""
    staged = br_overlay_inputs([js for _, js in jsons], os.path.join(run.res, "brOverlay"), run.plan)
    log("  multi-BR overlay of %d BR point(s)" % len(staged))
    plot_limits(staged, run.lumi, run.args.mass_point, run.args.extra, run.plan, **plot_range(run))


# ============================================================================
# The stages `run` knows.  One line each: adding an action to `run` is a stage_<name>(run) above plus a
# Stage(...) here; --do, --from, dependency resolution, the cmsenv check, run.json and `status` pick it up.
# ============================================================================

class Stage(object):
    """name     what --do/--from/run.json call it
    func       stage_<name>(run)
    deps       stages that must have run first (pulled in automatically; transitive)
    params     run -> the settings this stage's result depends on, beyond its deps'.  A finished stage whose
               params changed is redone (with everything depending on it); datacards needs --from instead.
    combine    runs combineTool.py (needs cmsenv)
    applies    run -> False when the stage has nothing to do in this kind of run: it is left out, and what
               depends on it goes straight to its deps (consolidate without a ctau scan)
    requires   run -> an error message when the stage was asked for but cannot work in this run, else None
    internal   pulled in as a dependency only, not offered to --do"""

    def __init__(self, name, func, deps=(), params=None, combine=False, applies=None, requires=None,
                 internal=False, help=""):
        self.name, self.func, self.deps, self.combine, self.internal, self.help = \
            name, func, list(deps), combine, internal, help
        self.params = params or (lambda run: {})
        self.applies = applies or (lambda run: True)
        self.requires = requires or (lambda run: None)


def datacard_params(run):
    p = run.legacy_params()
    p.pop("signal")         # the limits stage's setting, not the datacards'
    if run.bfi_dir:
        p["dump_bfi"] = True
    return p


STAGES = OrderedDict((s.name, s) for s in [
    Stage("datacards", stage_datacards, params=datacard_params,
          help="bf.py datacards (always)"),
    Stage("consolidate", stage_consolidate, deps=["datacards"], internal=True,
          applies=lambda run: bool(run.ctaus),
          help="rename + merge the per-ctau dirs of a ctau scan"),
    # before the Combine stages: it only needs the BFI JSONs, so its plots exist even if a fit fails later
    Stage("efficiency", stage_efficiency, deps=["datacards"],
          params=lambda run: {"signal": run.args.signal, "mass_point": run.args.mass_point, "extra": run.args.extra},
          requires=lambda run: None if run.bfi_dir else
          "efficiency reads the BFI JSONs, which the datacards stage writes with --dump-bfi, and this run was "
          "made without it: rerun its command (not --from-dir, which keeps the recorded settings) with --do "
          "efficiency --from datacards, or start a new run",
          help="signal efficiency x acceptance and SR share vs ctau per SR channel (LifetimeEff.py, from the BFI "
               "JSONs; no Combine)"),
    Stage("limits", stage_limits, deps=["consolidate"], combine=True,
          params=lambda run: dict({"signal": run.args.signal}, **({"mask": run.mask} if run.mask else {})),
          help="AsymptoticLimits + the limits JSON"),
    Stage("significance", stage_significance, deps=["consolidate"], combine=True,
          help="Significance (-t -1 --expectSignal=1) + the significance .txt"),
    Stage("fitdiag", stage_fitdiag, deps=["consolidate"], combine=True,
          params=lambda run: {"name": run.args.fitdiag_name, "combine_args": run.combine_args,
                              "points": run.args.points or []},
          help="FitDiagnostics --saveShapes --saveWithUncertainties on data_obs (+ --combine-args)"),
    Stage("plot", stage_plot, deps=["limits"],
          params=lambda run: {"signal": run.args.signal, "mass_point": run.args.mass_point, "extra": run.args.extra,
                              "range": [run.args.ymin, run.args.ymax, run.args.xmin, run.args.xmax]},
          requires=lambda run: None if run.ctaus else "plot draws the limit vs ctau: it needs --scan ctau=... "
                                                      "(for a single point, --do limits gives the limits JSON)",
          help="limit-vs-ctau plot (needs --scan ctau=)"),
])
ACTIONS = [n for n, s in STAGES.items() if not s.internal]


def dependencies(stage):
    """Every stage `stage` needs, directly or not."""
    out = []
    for d in STAGES[stage].deps:
        for x in dependencies(d) + [d]:
            if x not in out:
                out.append(x)
    return out


def dependents(stage):
    """Every stage that needs `stage`, directly or not."""
    return [s for s in STAGES if stage in dependencies(s)]


def resolve(run, wanted):
    """--do list -> the stages to go through, in STAGES order, deps included, non-applying ones left out."""
    need = set()
    for w in wanted:
        need.update([w] + dependencies(w))
    return [s for s in STAGES if s in need and STAGES[s].applies(run)]


# ============================================================================
# Verbs
# ============================================================================

def cmd_run(args, bf_extra):
    try:
        run = Run(args, bf_extra)
        todo = resolve(run, args.do)
        for s in todo:
            err = STAGES[s].requires(run)
            if err:
                raise SettingsError("--do %s: %s" % (s, err))
        run.load()
        if args.from_stage:
            run.invalidate(args.from_stage)
        run.save()      # persist the invalidation now: a failed rerun must not leave stale 'done' marks
        if not run.plan and not shutil.which("combineTool.py"):
            missing = [s for s in todo if STAGES[s].combine and not run.is_current(s)]
            if missing:
                raise StageError("combineTool.py not found (needed for %s): run inside the CMSSW + Combine "
                                 "environment (cmsenv), or leave out --do %s" % (", ".join(missing), ",".join(missing)))
        log("run directory: %s   %s   stages: %s%s" % (
            short(run.root), describe_points(run), " -> ".join(todo), "   [PLAN: nothing is executed]" if run.plan else ""))
        for i, stage in enumerate(todo, 1):
            rec = run.manifest["stages"].get(stage)
            if run.is_current(stage) and not run.plan:
                log("[%d/%d] %-12s already done (%s), skipping; --from %s to redo" % (i, len(todo), stage, rec["at"], stage))
                continue
            params = run.stage_params(stage)
            started = run.manifest["started"].get(stage)
            # resume only an unfinished attempt with these very settings; anything else starts the stage over
            run.resume = bool(started) and same_json(started["params"], params) and not run.plan
            note = ("   (resuming the unfinished attempt of %s)" % started["at"] if run.resume else
                    "   (its settings changed since %s: redoing it)" % rec["at"] if rec and not run.plan else "")
            log("[%d/%d] %s%s" % (i, len(todo), stage, note))
            run.invalidate(stage)       # it and everything depending on it are stale from here on
            now = time.strftime("%Y-%m-%d %H:%M:%S")
            run.manifest["started"][stage] = OrderedDict([("at", started["at"] if run.resume else now),
                                                          ("params", params)])
            run.save()
            STAGES[stage].func(run)
            run.manifest["started"].pop(stage)
            run.manifest["stages"][stage] = OrderedDict([("at", now), ("params", params)])
            run.save()
    except SettingsError as e:
        print("\nllpcombine: %s" % e, file=sys.stderr)
        return 1
    except StageError as e:
        print("\nllpcombine failed at the stage above\n  %s\n  fix it and rerun the same command: finished stages are skipped"
              % e, file=sys.stderr)
        return 1
    if not run.plan:
        outs = sorted(glob.glob(os.path.join(run.res, "*.json")) + glob.glob(os.path.join(run.res, "*.pdf"))
                      + glob.glob(os.path.join(run.res, "*.txt"))
                      + glob.glob(os.path.join(run.res, "limits", "*.json"))
                      + glob.glob(os.path.join(run.res, "limits", "*.pdf"))
                      + glob.glob(os.path.join(run.res, "lifetimeEff", "*", "*.pdf"))
                      + glob.glob(os.path.join(run.res, "lifetimeEff", "*", "*.root")))
        fitdiag = sorted(glob.glob(os.path.join(run.res, "fitdiag", "*", "*.root")))
        if outs or fitdiag:
            log("\ndone. results in %s/" % short(run.res))
            for o in outs:
                log("  " + os.path.relpath(o, run.res))
            if fitdiag:
                log("  fitdiag/: %d fitDiagnostics file(s)" % len(fitdiag))
        else:
            log("\ndone. datacards in %s/" % short(run.dc))
            for c in run.card_sets():
                log("  %s/  (%d signal dir(s))" % (os.path.basename(c), len([x for x in glob.glob(os.path.join(c, "*"))
                                                                           if os.path.isdir(x)])))
    return 0


def describe_points(run):
    """'ctau 1,10,50 x BR Z100G0,Z50G50' / 'single point (samples' ctau and BR)' for the run header."""
    brs = ",".join(br_tag(b) for b in run.brs) if run.brs != [None] else None
    if run.ctaus:
        return "ctau scan %s%s%s" % (run.ctaus, " (auto source)" if run.args.auto_source else "",
                                     " x BR " + brs if brs else "")
    return "BR %s at the samples' ctau" % brs if brs else "single point (the samples' ctau and BR)"


def auto_source_error(args):
    """`yields`/`datacards`: why --auto-source cannot go with these arguments, or None."""
    if not args.auto_source:
        return None
    if args.source_ctau is not None:
        return "--auto-source picks the source ctau per target: drop --source-ctau"
    if getattr(args, "bfi", None):
        return "--auto-source chooses the signal samples: it needs --analysis, not --bfi"
    if not args.target_ctau:
        return "--auto-source chooses a source sample per target ctau: it needs --target-ctau"
    return None


def bfi_command(args, analysis, out_dir):
    """bfi.py on `analysis` with the ctau/BR/luminosity options of `yields` (and `efficiency --analysis`)."""
    cmd = [PYTHON, SCRIPTS["bfi"], analysis] + samples_json_args(args)
    if args.source_ctau is not None:
        cmd += ["--source-ctau", str(args.source_ctau)]
    if args.target_ctau:
        cmd += ["--target-ctau", args.target_ctau]
    if args.auto_source:
        cmd.append("--auto-source")
    if args.lumi is not None:
        cmd += ["-l", repr(float(args.lumi))]
    for flag, v in (("--source-zrate", args.source_zrate), ("--source-grate", args.source_grate),
                    ("--target-zrate", args.target_zrate), ("--target-grate", args.target_grate)):
        if v is not None:
            cmd += [flag, str(v)]
    if out_dir:
        cmd += ["-o", out_dir]
    return cmd


def cmd_yields(args, extra):
    """bfi.py directly: one BFI JSON, no datacards."""
    if auto_source_error(args):
        print("llpcombine: %s" % auto_source_error(args), file=sys.stderr)
        return 2
    try:
        analysis, text, _, _ = effective_analysis(args.analysis, args.out_dir or ".", args, datasplit=args.datasplit)
    except SettingsError as e:
        print("llpcombine: %s" % e, file=sys.stderr)
        return 2
    write_text(analysis, text, args.plan)
    try:
        sh(bfi_command(args, analysis, args.out_dir) + extra, args.plan)
    except StageError as e:
        print("\nllpcombine failed\n  %s" % e, file=sys.stderr)
        return 1
    return 0


def cmd_datacards(args, extra):
    """bf.py alone: datacards from --analysis [+ --target-ctau] or from existing --bfi JSON(s), into -o."""
    if auto_source_error(args):
        print("llpcombine: %s" % auto_source_error(args), file=sys.stderr)
        return 2
    if args.bfi and has_overrides(args):
        print("llpcombine: --years/--signals/--lumi/--samples-json apply to --analysis; "
              "a --bfi JSON already has its yields", file=sys.stderr)
        return 2
    analysis = None
    if args.analysis:
        try:
            analysis, text, _, _ = effective_analysis(args.analysis, args.out, args,
                                                      datasplit=fit_datasplit(args.fit, args.datasplit))
        except SettingsError as e:
            print("llpcombine: %s" % e, file=sys.stderr)
            return 2
        write_text(analysis, text, args.plan)
    try:
        br = None
        if args.target_zrate is not None or args.target_grate is not None:
            if args.target_zrate is None or args.target_grate is None:
                print("llpcombine: give both --target-zrate and --target-grate (or neither)", file=sys.stderr)
                return 2
            br = (args.target_zrate, args.target_grate)
        build_datacards(args.fit, args.out, args.jobs, args.plan, analysis=analysis,
                        target_ctau=args.target_ctau, bfi=args.bfi, source_ctau=args.source_ctau,
                        extra_args=samples_json_args(args) + extra, br=br, source_br=(args.source_zrate, args.source_grate),
                        datasplit=args.datasplit, auto_source=args.auto_source, lumi=args.lumi)
        if args.consolidate:
            consolidate(args.out, source_ctau=args.source_ctau, plan=args.plan, required=True,
                        auto_source=args.auto_source)
    except StageError as e:
        print("\nllpcombine failed\n  %s" % e, file=sys.stderr)
        return 1
    return 0


def cmd_combine(args, extra):
    """combineTool.py alone, in every signal dir of an existing datacard directory."""
    if not args.plan and not shutil.which("combineTool.py"):
        print("llpcombine: combineTool.py not found: run inside the CMSSW + Combine environment (cmsenv)",
              file=sys.stderr)
        return 1
    try:
        if args.method != "FitDiagnostics" and (extra or args.combine_args or args.points):
            print("llpcombine: --combine-args, --points and `--` apply to --method FitDiagnostics only",
                  file=sys.stderr)
            return 2
        sets = combine_card_sets(args.directory)
        if not sets:
            raise StageError("no datacards_*/ card sets in %s/datacards (did the datacards stage run?)"
                             % args.directory.rstrip("/"))
        if sets == [args.directory]:        # one datacard directory: as always
            run_combine(args.directory, args.method, args.jobs, args.plan, name=args.name,
                        extra_args=extra + split_args(args.combine_args), points=args.points)
            return 0
        log("%d card set(s) in %s" % (len(sets), short(args.directory)))
        if args.points and not args.plan and not any(signal_dirs(d, args.points) for d in sets):
            raise StageError("no signal directories in any card set of %s match --points %s"
                             % (args.directory, ",".join(args.points)))
        failed = []
        for d in sets:
            if args.points and not args.plan and not signal_dirs(d, args.points):
                log("\n%s: no signal dir matches --points, skipping" % short(d))
                continue
            log("\n%s:" % short(d))
            try:
                run_combine(d, args.method, args.jobs, args.plan, name=args.name,
                            extra_args=extra + split_args(args.combine_args), points=args.points)
            except StageError as e:     # a failed card set does not stop the others
                failed.append("%s: %s" % (os.path.basename(d), e))
        if failed:
            raise StageError("\n  ".join(failed))
    except StageError as e:
        print("\nllpcombine failed\n  %s" % e, file=sys.stderr)
        return 1
    return 0


def cmd_collect(args, _):
    """RunAndCollectLimits.py or CollectSignificance_simple.py alone, on an existing datacard directory."""
    try:
        if args.goal == "limits":
            collect_limits(args.directory, args.signal, args.out or ".", args.plan, args.jobs)
        else:
            out = args.out or (os.path.basename(args.directory.rstrip("/")) + "_significance.txt")
            collect_significance(args.directory, out, args.plan)
    except StageError as e:
        print("\nllpcombine failed\n  %s" % e, file=sys.stderr)
        return 1
    return 0


def cmd_plot(args, _):
    """PlotLimits.py alone, on one or more limits JSON files (several: the multi-BR overlay, with the files
    renamed into brOverlay/ next to the first when their BR is not already at the end of the name)."""
    try:
        inputs = args.input
        if len(inputs) > 1:
            inputs = br_overlay_inputs(inputs, os.path.join(os.path.dirname(os.path.abspath(inputs[0])), "brOverlay"),
                                       args.plan)
            log("multi-BR overlay of %d BR point(s)%s" % (len(inputs), "" if inputs == args.input else
                                                          ", copies in %s/" % short(os.path.dirname(inputs[0]))))
        plot_limits(inputs, args.lumi, args.mass_point, args.extra, args.plan,
                    ymin=args.ymin, ymax=args.ymax, xmin=args.xmin, xmax=args.xmax)
    except StageError as e:
        print("\nllpcombine failed\n  %s" % e, file=sys.stderr)
        return 1
    return 0


def cmd_efficiency(args, extra):
    """LifetimeEff.py alone: on existing BFI JSON(s) (--json), or on the JSON(s) bfi.py makes first from an
    AnalysisConfig (--analysis, into <out>/bfi/; no datacards)."""
    try:
        if args.json:
            jsons = args.json
        else:
            if auto_source_error(args):
                raise SettingsError(auto_source_error(args))
            bdir = os.path.join(args.out_dir, "bfi")
            analysis, text, _, _ = effective_analysis(args.analysis, args.out_dir, args, datasplit=args.datasplit)
            write_text(analysis, text, args.plan)
            # this command's own bfi/ dir: JSONs of a previous call would be plotted with the new ones
            stale = sorted(glob.glob(os.path.join(bdir, "*.json")))
            if stale:
                log("  removing %d JSON(s) of a previous call from %s/" % (len(stale), short(bdir)))
                if not args.plan:
                    for p in stale:
                        os.remove(p)
            sh(bfi_command(args, analysis, bdir) + extra, args.plan)
            groups = bfi_json_groups(bdir) if not args.plan else {"": [os.path.join(bdir, "*.json")]}
            if not groups:
                raise StageError("bfi.py wrote no JSON into %s" % short(bdir))
            jsons = [p for g in groups.values() for p in g]
        lifetime_eff(jsons, args.out_dir, args.plan, args.mass_point, args.signal, args.text)
    except SettingsError as e:
        print("llpcombine: %s" % e, file=sys.stderr)
        return 2
    except StageError as e:
        print("\nllpcombine failed\n  %s" % e, file=sys.stderr)
        return 1
    return 0


def cmd_status(args, _):
    mpath = os.path.join(args.run_dir, "run.json")
    if not os.path.exists(mpath):
        print("no run.json in %s" % args.run_dir, file=sys.stderr)
        return 1
    with open(mpath) as f:
        m = json.load(f, object_pairs_hook=OrderedDict)
    p = m["params"]
    scan = p.get("scan") or {}
    log("run directory: %s" % short(os.path.abspath(args.run_dir)))
    log("  fit %s\n  analysis %s\n  %s   source ctau %s   signal %s" % (
        short(p["fit"]), short(p["analysis"]), "scan %s" % json.dumps(scan) if scan else "no scan (single job)",
        "auto" if p.get("auto_source") else p["source_ctau"], p["signal"]))
    if "target_br" in p:
        log("  BR point(s) %s" % " ".join(br_tag(b) for b in p["target_br"]))
    ov = p.get("analysis_overrides")
    if ov:
        log("  analysis overrides: data %s   luminosity %g fb-1   signals %s%s" % (
            "+".join(ov["data"]) if "data" in ov else "(from YAML)", ov["luminosity"],
            ",".join(ov["signals"]) if "signals" in ov else "(from YAML)",
            "   samples-json " + short(ov["samples_json"]) if "samples_json" in ov else ""))
    for key, label in (("bf_extra", "bf.py arguments"), ("combine_args", "combine arguments"), ("points", "points")):
        if p.get(key):
            log("  %s: %s" % (label, " ".join(p[key])))
    if p.get("mask"):
        log("  limits mask: %s" % ("--mask " + ",".join(p["mask"]["classes"]) if "classes" in p["mask"]
                                  else "--mask-bins %r" % p["mask"]["bins"]))
    for s in STAGES:
        if s == "consolidate" and not scan.get("ctau"):
            continue
        rec = m["stages"].get(s)
        started = (m.get("started") or {}).get(s)
        extra = {k: v for k, v in (rec or started or {}).get("params", {}).items() if v} if s != "datacards" else {}
        log("  %-12s %s%s" % (s, ("done  " + rec["at"]) if rec else ("unfinished (started %s)" % started["at"])
                              if started else "-",
                              "   " + json.dumps(extra) if extra else ""))
    return 0


# ============================================================================
# CLI
# ============================================================================

BR_TAG = re.compile(r"^Z(\d+)G(\d+)$")


def br_tag(br):
    """(1, 0) -> 'Z100G0', the token bf.py puts into the datacard directory names."""
    return "Z%dG%d" % (int(br[0] * 100 + 0.5), int(br[1] * 100 + 0.5))


def parse_br(item):
    """'Z100G0' (percent, as in the directory names) or '1:0' (fractions) -> (zrate, grate)."""
    m = BR_TAG.match(item)
    if m:
        br = (int(m.group(1)) / 100., int(m.group(2)) / 100.)
    else:
        z, sep, g = item.partition(":")
        if not sep:
            raise ValueError(item)
        br = (float(z), float(g))
    if min(br) < 0 or max(br) > 1:
        raise ValueError(item)
    return br


def parse_scan(text):
    """ctau=v1,v2,...  or  br=Z100G0,Z50G50,...  (also br=1:0,0.5:0.5,...: zrate:grate fractions)."""
    axis, _, vals = text.partition("=")
    if axis not in ("ctau", "br") or not vals:
        raise argparse.ArgumentTypeError("--scan %r: expected ctau=V1,V2,... or br=Z100G0,Z50G50,..." % text)
    items = [v.strip() for v in vals.split(",") if v.strip()]
    try:
        if axis == "ctau":
            [float(v) for v in items]
        else:
            brs = [parse_br(v) for v in items]
    except ValueError:
        raise argparse.ArgumentTypeError("--scan %r: %s" % (text, "ctau values must be numbers" if axis == "ctau" else
                                         "BR points are Z<pct>G<pct> (Z100G0) or zrate:grate (1:0), each in [0, 1]"))
    if axis == "ctau":
        return axis, vals
    if len({br_tag(b) for b in brs}) != len(brs):
        raise argparse.ArgumentTypeError("--scan %r: duplicate BR point" % text)
    return axis, brs


def br_points(args):
    """The BR point(s) of a run: --scan br=..., or --target-zrate/--target-grate, or [None] (bf.py's default)."""
    if "br" in args.scan:
        return list(args.scan["br"])
    if args.target_zrate is not None:
        return [(args.target_zrate, args.target_grate)]
    return [None]


def check_run_args(p, args, bf_extra):
    scan = OrderedDict()
    for axis, vals in args.scan:
        if axis in scan:
            p.error("--scan %s= given twice" % axis)
        scan[axis] = vals
    args.scan = scan
    if args.do and args.goal:
        p.error("--do and --goal are exclusive (--goal limits is --do limits,plot)")
    wanted = []
    for item in args.do or []:
        for a in (x.strip() for x in item.split(",")):
            if a not in ACTIONS:
                p.error("--do %r: expected one or more of %s" % (a, ", ".join(ACTIONS)))
            if a not in wanted:
                wanted.append(a)
    args.do = wanted or GOAL_ALIASES[args.goal or "datacards"]
    # the efficiency reads the BFI JSONs: a new run (or a rerun with --from datacards) writes them.  --from-dir
    # keeps the recorded datacard settings, so there the efficiency stage says what to do instead.
    if "efficiency" in args.do and not args.dump_bfi and not args.from_dir:
        args.dump_bfi = True
    if args.refresh_cache:
        if args.from_stage not in (None, "datacards"):
            p.error("--refresh-cache rebuilds the datacards: it cannot go with --from %s" % args.from_stage)
        args.from_stage = "datacards"
    if args.from_stage and args.from_stage not in resolve_names(args.do):
        p.error("--from %s: not a stage of this run (%s)" % (args.from_stage, ", ".join(resolve_names(args.do))))
    if args.auto_source and args.source_ctau is not None:
        p.error("--auto-source picks the source ctau per target: drop --source-ctau")
    if args.auto_source and "ctau" not in scan:
        p.error("--auto-source chooses a source sample per target ctau: it needs --scan ctau=...")
    if args.mask and args.mask_bins:
        p.error("--mask and --mask-bins are exclusive")
    if (args.mask or args.mask_bins) and "limits" not in resolve_names(args.do):
        p.error("--mask/--mask-bins mask the limits: give --do limits (or plot)")
    if args.mask_bins:
        try:
            re.compile(args.mask_bins)
        except re.error as e:
            p.error("--mask-bins %r: not a regex (%s)" % (args.mask_bins, e))
    if args.points and "fitdiag" not in args.do:
        p.error("--points picks the signal dirs of --do fitdiag")
    if args.combine_args and "fitdiag" not in args.do:
        p.error("--combine-args goes to the Combine stages that take it: --do fitdiag")
    passed = bf_extra + split_args(args.bf_args)
    if any(a in ("-e", "--extra") or a.startswith("--extra=") for a in passed) and "ctau" not in scan \
            and (args.target_zrate is not None or "br" in scan):
        p.error("without --scan ctau=, the BR point already names the datacard dir (bf.py -e Z..G..); "
                "drop -e/--extra from the bf.py arguments")
    for which in ("target", "source"):
        z, g = getattr(args, which + "_zrate"), getattr(args, which + "_grate")
        if (z is None) != (g is None):
            p.error("give both --%s-zrate and --%s-grate (or neither)" % (which, which))
        for v in (z, g):
            if v is not None and not 0 <= v <= 1:
                p.error("--%s-zrate/--%s-grate are fractions in [0, 1]" % (which, which))
    if "br" in scan and args.target_zrate is not None:
        p.error("--scan br=... and --target-zrate/--target-grate are exclusive (put the point in the scan)")
    if br_points(args) != [None] and any(a.split("=")[0] in ("--target-zrate", "--target-grate") for a in passed):
        p.error("the BR is set both as a run option and in the bf.py arguments; drop the one passed to bf.py")
    for flag in ("--target-ctau", "--dump-bfi", "-o", "--out-dir", "--datasplit", "--auto-source", "--refresh-cache"):
        if any(a.split("=")[0] == flag for a in passed):
            p.error("%s in the bf.py arguments: `run` sets it itself (%s)" % (
                flag, "--scan ctau=" if flag == "--target-ctau" else "--dump-bfi" if flag == "--dump-bfi" else
                "--auto-source" if flag == "--auto-source" else
                "--refresh-cache, without recording it as a datacard setting" if flag == "--refresh-cache" else
                "--datasplit, which also sets the analysis config's samples.split" if flag == "--datasplit" else
                "--out/--name"))


# run options that define the datacards: --from-dir takes them from run.json, so they cannot be given with it;
# --like takes them from run.json too, but the ones given replace the recorded ones
FROM_DIR_FIXED = [("fit", "-c/--fit"), ("analysis", "--analysis"), ("scan", "--scan"), ("source_ctau", "--source-ctau"),
                  ("auto_source", "--auto-source"), ("target_zrate", "--target-zrate"),
                  ("target_grate", "--target-grate"), ("source_zrate", "--source-zrate"),
                  ("source_grate", "--source-grate"), ("name", "--name"), ("out", "-o/--out"),
                  ("bf_args", "--bf-args"), ("dump_bfi", "--dump-bfi"), ("datasplit", "--datasplit"),
                  ("years", "--years"), ("signals", "--signals"), ("lumi", "--lumi"),
                  ("samples_json", "--samples-json")]


def read_run_manifest(p, flag, run_dir):
    mpath = os.path.join(run_dir, "run.json")
    if not os.path.exists(mpath):
        p.error("%s: no run.json in %s" % (flag, run_dir))
    with open(mpath) as f:
        return json.load(f, object_pairs_hook=OrderedDict)


def saved_settings(prm):
    """A run.json's params -> [(dests, options)]: the run options its datacard settings stand for, each group
    with the dests that replace it under --like (giving any one of them drops the whole group)."""
    out = [(("fit",), ["-c", prm["fit"]]), (("analysis",), ["--analysis", prm["analysis"]]),
           ((), ["-s", prm["signal"]])]       # -s has a default, so a later -s simply wins
    scan = prm.get("scan") or {}
    if scan.get("ctau"):
        out.append((("scan_ctau",), ["--scan=ctau=%s" % scan["ctau"]]))
    br = ("scan_br", "target_zrate", "target_grate")
    if scan.get("br"):
        out.append((br, ["--scan=br=%s" % ",".join("%r:%r" % (float(z), float(g)) for z, g in scan["br"])]))
    elif prm.get("target_br"):
        (z, g), = prm["target_br"]
        out.append((br, ["--target-zrate", repr(float(z)), "--target-grate", repr(float(g))]))
    if prm.get("source_br"):
        z, g = prm["source_br"]
        out.append((("source_zrate", "source_grate"),
                    ["--source-zrate", repr(float(z)), "--source-grate", repr(float(g))]))
    if prm.get("source_ctau") is not None:
        out.append((("source_ctau", "auto_source"), ["--source-ctau", str(prm["source_ctau"])]))
    if prm.get("auto_source"):
        out.append((("source_ctau", "auto_source"), ["--auto-source"]))
    if prm.get("datasplit"):
        out.append((("datasplit",), ["--datasplit", prm["datasplit"]]))
    if prm.get("dump_bfi"):
        out.append((("dump_bfi",), ["--dump-bfi"]))
    if prm.get("bf_extra"):
        out.append((("bf_args",), ["--bf-args=" + " ".join(shlex.quote(a) for a in prm["bf_extra"])]))
    ov = prm.get("analysis_overrides") or {}
    if "data" in ov:
        out.append((("years",), ["--years", ",".join(ov["data"])]))
    if "signals" in ov:
        out.append((("signals",), ["--signals", ",".join(ov["signals"])]))
    if "samples_json" in ov:
        out.append((("samples_json",), ["--samples-json", ov["samples_json"]]))
    # the luminosity is recorded resolved, not whether --lumi made it: give it unless the data years account for it.
    # New data years replace it too: an explicit --lumi was for the old ones
    if "luminosity" in ov and not ("data" in ov and abs(ov["luminosity"] - sum(LUMI_FB[y] for y in ov["data"])) < 1e-9):
        out.append((("lumi", "years"), ["--lumi", repr(float(ov["luminosity"]))]))
    return out


def given_dests(args, bf_extra):
    """The FROM_DIR_FIXED dests set on the command line (--scan split by axis: scan_ctau, scan_br)."""
    given = [dest for dest, _ in FROM_DIR_FIXED if dest != "scan" and getattr(args, dest) not in (None, False, [])]
    given += ["scan_" + axis for axis, _ in args.scan]
    if bf_extra:
        given.append("bf_args")
    return given


def from_dir_argv(p, args, bf_extra):
    """--from-dir RUN_DIR -> (the run options its run.json's settings stand for, its limits mask or None).
    Rebuilt from the recorded settings, so it works for any existing run; the datacards stage's own check then
    confirms they match (and stops on a fit or analysis config edited since)."""
    given = [flag for dest, flag in FROM_DIR_FIXED if getattr(args, dest) not in (None, False, [])]
    if bf_extra:
        given.append("`--` bf.py arguments")
    if given:
        p.error("--from-dir takes the datacard settings from run.json: drop %s" % ", ".join(given))
    prm = read_run_manifest(p, "--from-dir", args.from_dir)["params"]
    out = ["-o", os.path.abspath(args.from_dir)]
    for _, opts in saved_settings(prm):
        out += opts
    log("--from-dir %s: run %s" % (short(os.path.abspath(args.from_dir)), " ".join(shlex.quote(a) for a in out)))
    return out, prm.get("mask")


def like_argv(p, args, bf_extra):
    """--like RUN_DIR -> (the run options of RUN_DIR's datacard settings minus those given on the command line,
    its limits mask or None): a new run with the same settings but the ones given.  Needs --name or -o, and a
    directory other than RUN_DIR, so the source run is never touched."""
    src = os.path.abspath(args.like)
    manifest = read_run_manifest(p, "--like", args.like)
    prm = manifest["params"]
    if args.name is None and args.out is None:
        p.error("--like makes a new run: give it --name (or -o)")
    dest = os.path.abspath(args.out or os.path.join("runs", args.name))
    if dest == src:
        p.error("--like %s: that is the source run; give a new --name/-o (or use --from-dir to continue it)"
                % args.like)
    given = given_dests(args, bf_extra)
    out, replaced = [], []
    for dests, opts in saved_settings(prm):
        if set(dests) & set(given):
            replaced.append(" ".join(shlex.quote(a) for a in opts))
        else:
            out += opts
    for key, path in (("fit", args.fit or prm["fit"]), ("analysis", args.analysis or prm["analysis"])):
        if path == prm[key] and os.path.exists(path) and file_sha1(path) != prm.get(key + "_sha1"):
            log("--like: note: %s was edited since %s was made; the new run uses it as it is now"
                % (short(path), short(src)))
    log("--like %s: run %s" % (short(src), " ".join(shlex.quote(a) for a in out)))
    if replaced:
        log("  replacing %s" % "; ".join(replaced))
    done = list(manifest.get("stages") or {})
    if done:
        log("  (%s finished: %s; this run does only what --do asks for)" % (short(src), ", ".join(done)))
    return out, prm.get("mask")


def parse_mask_classes(text):
    """'Mixed,Pho' -> ['Pho', 'Mixed']: the classes of MASK_CLASSES, in its order, so the tag does not depend on
    the order they were typed in."""
    order = list(next(iter(MASK_CLASSES.values())))
    got = [x.strip() for x in text.split(",") if x.strip()]
    bad = [x for x in got if x not in order]
    if bad or not got:
        raise argparse.ArgumentTypeError("expected one or more of %s, got %r" % (",".join(order), text))
    return [c for c in order if c in got]


def resolve_names(wanted):
    """resolve() without a run: every stage --do could go through (consolidate included)."""
    need = set()
    for w in wanted:
        need.update([w] + dependencies(w))
    return [s for s in STAGES if s in need]


def add_plot_range_args(p):
    yr = ", ".join("%s %g-%g" % (k, d["yrange"][0], d["yrange"][1]) for k, d in PLOT_DEFAULTS.items())
    p.add_argument("--ymin", type=float, default=None,
                   help="y-axis lower limit (default by analysis, from the file names: %s)" % yr)
    p.add_argument("--ymax", type=float, default=None, help="y-axis upper limit (default by analysis, as --ymin)")
    p.add_argument("--xmin", type=float, default=None)
    p.add_argument("--xmax", type=float, default=None)


def build_parser():
    p = argparse.ArgumentParser(prog="llpcombine.py", formatter_class=argparse.RawDescriptionHelpFormatter,
                                description="One entry point for the LLPCombine workflow.", epilog=__doc__)
    sub = p.add_subparsers(dest="verb")
    sub.required = True
    r = sub.add_parser("run", help="datacards, then whatever --do asks for (finished stages are skipped)")
    add_unblind_sr_arg(r)
    r.add_argument("-c", "--fit", default=None, help="fit config YAML (required unless --from-dir/--like)")
    r.add_argument("--analysis", default=None, help="AnalysisConfig YAML (required unless --from-dir/--like)")
    r.add_argument("--from-dir", default=None, metavar="RUN_DIR",
                   help="continue an existing run with the datacard settings its run.json recorded (configs, "
                        "scan, BR, overrides, bf.py arguments), e.g. --from-dir runs/<name> --do fitdiag; "
                        "those options cannot be given again (limits/plot/fitdiag options and -j can)")
    r.add_argument("--like", default=None, metavar="RUN_DIR",
                   help="a new run (--name or -o) with RUN_DIR's datacard settings, except those given here, "
                        "e.g. --like runs/<name> --signals KEY --name <new>: each option given replaces the "
                        "recorded one (--years also drops a recorded --lumi; --scan replaces its own axis)")
    r.add_argument("--do", action="append", default=None, metavar="ACTION[,ACTION...]",
                   help="what to do with the datacards, repeatable: %s (default: datacards only; each pulls in "
                        "what it needs, e.g. plot runs limits first)"
                        % "; ".join("%s = %s" % (n, STAGES[n].help) for n in ACTIONS))
    r.add_argument("--goal", choices=list(GOAL_ALIASES), default=None,
                   help="older form of --do: datacards | limits (= limits,plot) | significance")
    r.add_argument("--scan", default=[], type=parse_scan, action="append", metavar="AXIS=V1,V2,...",
                   help="scan axis and values, repeatable: ctau=1,5,10 and/or br=Z100G0,Z50G50,Z0G100 (or "
                        "br=1:0,0.5:0.5,0:1, zrate:grate).  Without any: one job at the samples' own ctau and BR")
    r.add_argument("--source-ctau", default=None, help="ctau of the MC samples (default: auto-detected)")
    r.add_argument("--auto-source", action="store_true",
                   help="ctau scan over several ctau samples per mass point: each target from the sample at that "
                        "ctau, else the closest one above (reweighted down), else the longest (reweighted up)")
    r.add_argument("--target-zrate", type=float, default=None, help="single BR point: Z rate to reweight to (with --target-grate)")
    r.add_argument("--target-grate", type=float, default=None, help="single BR point: photon rate to reweight to")
    r.add_argument("--source-zrate", type=float, default=None, help="Z rate the signal was generated with (default: YAML, else 0.5)")
    r.add_argument("--source-grate", type=float, default=None, help="photon rate the signal was generated with (default: YAML, else 0.5)")
    r.add_argument("-s", "--signal", choices=["gogoGZ", "gogoHH", "gogoQQ", "sqsqG"], default="gogoGZ")
    r.add_argument("-j", "--jobs", type=int, default=1,
                   help="parallel workers (bf.py; signal points at a time for limits, significance and fitdiag)")
    r.add_argument("--name", default=None, help="run name (default: fitname); the run goes into runs/<name>")
    r.add_argument("-o", "--out", default=None, help="run directory (overrides runs/<name>)")
    r.add_argument("--bf-args", default=None, metavar='"ARGS"', help='extra bf.py arguments, e.g. "--unblind --yes"')
    r.add_argument("--dump-bfi", action="store_true", help="also write the BFI JSON(s) into <run>/bfi/")
    r.add_argument("--refresh-cache", action="store_true",
                   help="rebuild the datacards (implies --from datacards) recomputing every data, background and "
                        "signal yield instead of reading bfi's cache, e.g. after the ntuples were remade under the "
                        "same paths.  Not a setting of the run: not recorded, not replayed by --from-dir")
    add_datasplit_arg(r, "the fit config's datasplit, else none")
    mg = r.add_argument_group("limits channel mask (limits and plot only; results get a _mask<tag> suffix)")
    mg.add_argument("--mask", type=parse_mask_classes, default=None, metavar="CLASS[,CLASS...]",
                    help="mask these channel classes of MASK_CLASSES (SV, Pho, Mixed), e.g. Pho,Mixed = keep the "
                         "SV-only bins; every bin of the cards must be classified there")
    mg.add_argument("--mask-bins", default=None, metavar="REGEX",
                    help="mask the bins whose full name matches REGEX, e.g. 'DelPho_.*|Eq2Pho_.*'")
    fd = r.add_argument_group("fitdiag")
    fd.add_argument("--combine-args", default=None, metavar='"ARGS"',
                    help='extra combineTool.py arguments, e.g. "-t -1 --expectSignal 0" (default: none, so the fit '
                         'uses the data_obs the datacards hold)')
    fd.add_argument("--points", action="append", default=None, metavar="GLOB",
                    help="only the signal dirs matching this glob, e.g. 'gogoGZ_2300_1300_1000_*'; repeatable "
                         "(default: all)")
    fd.add_argument("--fitdiag-name", default="Test", help="combineTool.py -n: fitDiagnostics<name>.root (default: Test)")
    pg = r.add_argument_group("plot, efficiency")
    pg.add_argument("-m", "--mass-point", nargs=3, type=int, action="append", metavar=("mGo", "mN2", "mN1"),
                    help="mass point for the ctau plot (PlotLimits.py -m; default by analysis, PLOT_DEFAULTS) and "
                         "the efficiency plots (default: every mass point); repeatable")
    pg.add_argument("-e", "--extra", default=None, help="extra text on the plots")
    add_plot_range_args(pg)
    r.add_argument("--from", dest="from_stage", choices=list(STAGES), default=None,
                   help="redo this stage and every stage that depends on it")
    r.add_argument("--plan", action="store_true", help="print the commands, run nothing")
    add_override_args(r, "luminosity in fb-1 for the yields and the plot label, replacing analysis.luminosity "
                         "(default: the sum over the data years, as BFI computes it; the YAML's without data)")
    r.set_defaults(func=cmd_run)

    y = sub.add_parser("yields", help="one BFI JSON (bfi.py), no datacards")
    y.add_argument("--analysis", required=True, help="AnalysisConfig YAML")
    y.add_argument("--source-ctau", default=None, help="ctau the signal was generated with")
    y.add_argument("--target-ctau", default=None, metavar="V1,V2,...", help="ctau value(s) to reweight to (one JSON each)")
    y.add_argument("--auto-source", action="store_true",
                   help="with --target-ctau: pick each target's source sample per mass point (excludes --source-ctau)")
    y.add_argument("--source-zrate", default=None)
    y.add_argument("--source-grate", default=None)
    y.add_argument("--target-zrate", default=None)
    y.add_argument("--target-grate", default=None)
    y.add_argument("-o", "--out-dir", default=None, help="output directory (default: analysis.output_dir)")
    y.add_argument("--plan", action="store_true", help="print the command, run nothing")
    add_datasplit_arg(y, "the analysis config's samples.split")
    add_override_args(y, "luminosity in fb-1, replacing analysis.luminosity (default: the sum over the data years, as BFI "
                         "computes it; the YAML's without data)")
    add_unblind_sr_arg(y)
    y.set_defaults(func=cmd_yields)

    d = sub.add_parser("datacards", help="datacards only (bf.py), no Combine/collect/plot")
    add_unblind_sr_arg(d)
    d.add_argument("-c", "--fit", required=True, help="fit config YAML")
    dsrc = d.add_mutually_exclusive_group(required=True)
    dsrc.add_argument("--analysis", help="AnalysisConfig YAML")
    dsrc.add_argument("--bfi", action="append", metavar="JSON", help="existing BFI JSON(s) (repeatable)")
    d.add_argument("--target-ctau", default=None, metavar="V1,V2,...",
                   help="with --analysis: ctau point(s) to reweight to (default: the samples' own ctau)")
    d.add_argument("--source-ctau", default=None, help="ctau of the MC samples (default: auto-detected)")
    d.add_argument("--auto-source", action="store_true",
                   help="with --analysis --target-ctau: pick each target's source sample per mass point "
                        "(excludes --source-ctau)")
    d.add_argument("--target-zrate", type=float, default=None, help="with --analysis: Z rate to reweight to")
    d.add_argument("--target-grate", type=float, default=None, help="with --analysis: photon rate to reweight to")
    d.add_argument("--source-zrate", type=float, default=None)
    d.add_argument("--source-grate", type=float, default=None)
    d.add_argument("-j", "--jobs", type=int, default=1)
    d.add_argument("-o", "--out", required=True, help="directory to write datacards_.../ into")
    d.add_argument("--consolidate", action="store_true",
                   help="also rename signal dirs to the target ctau and merge into ..._ctauScan/ "
                        "(what `run` always does for a scan; off by default here since it moves/removes directories)")
    d.add_argument("--plan", action="store_true", help="print the commands, run nothing")
    add_datasplit_arg(d, "the fit config's datasplit, else none")
    add_override_args(d, "with --analysis: luminosity in fb-1, replacing analysis.luminosity "
                         "(default: the sum over the data years, as BFI computes it; the YAML's without data)")
    d.set_defaults(func=cmd_datacards)

    c = sub.add_parser("combine", help="combineTool.py in every signal dir of an existing datacard directory")
    c.add_argument("directory", help="a datacards_.../ directory (its immediate subdirs are the signal points), "
                                     "or a run directory / its datacards/: every card set in it (the "
                                     "..._ctauScan ones for a ctau scan)")
    c.add_argument("--method", choices=["Significance", "AsymptoticLimits", "FitDiagnostics"], required=True)
    c.add_argument("-j", "--jobs", type=int, default=1,
                   help="signal dirs run at a time")
    c.add_argument("-n", "--name", default=None,
                   help="FitDiagnostics only: combineTool.py -n (default: Test); ignored otherwise")
    c.add_argument("--combine-args", default=None, metavar='"ARGS"',
                   help='FitDiagnostics only: extra combineTool.py arguments, e.g. "-t -1" (same as after `--`)')
    c.add_argument("--points", action="append", default=None, metavar="GLOB",
                   help="FitDiagnostics only: the signal dirs matching this glob; repeatable (default: all)")
    c.add_argument("--plan", action="store_true", help="print the commands, run nothing")
    c.set_defaults(func=cmd_combine)

    co = sub.add_parser("collect", help="collect Combine results from an existing datacard directory")
    co.add_argument("directory", help="a datacards_.../ directory already run through `combine`")
    co.add_argument("--goal", choices=["limits", "significance"], required=True)
    co.add_argument("-s", "--signal", choices=["gogoGZ", "gogoHH", "gogoQQ", "sqsqG"], default="gogoGZ", help="--goal limits only")
    co.add_argument("-j", "--jobs", type=int, default=1,
                    help="--goal limits: signal dirs whose AsymptoticLimits run at a time")
    co.add_argument("-o", "--out", default=None,
                    help="--goal limits: the JSON lands in <out>/limits/ (default out: .); "
                         "--goal significance: output .txt path (default: <directory>_significance.txt)")
    co.add_argument("--plan", action="store_true", help="print the commands, run nothing")
    co.set_defaults(func=cmd_collect)

    pl = sub.add_parser("plot", help="PlotLimits.py on one or more limits JSON files")
    pl.add_argument("input", nargs="+", help="limits JSON; several = multi-BR overlay, one file per BR point "
                    "(the Z<N>G<M> token in each name says which)")
    pl.add_argument("--lumi", default="200")
    pl.add_argument("-m", "--mass-point", nargs=3, type=int, action="append", metavar=("mGo", "mN2", "mN1"),
                    help="repeatable (default by analysis, from the file names, PLOT_DEFAULTS)")
    pl.add_argument("-e", "--extra", default=None, help="extra text on the plot")
    add_plot_range_args(pl)
    pl.add_argument("--plan", action="store_true", help="print the command, run nothing")
    pl.set_defaults(func=cmd_plot)

    ef = sub.add_parser("efficiency", help="signal efficiency vs ctau plots (LifetimeEff.py), from BFI JSON(s) or "
                                           "from bfi.py on an AnalysisConfig; no datacards, no Combine")
    esrc = ef.add_mutually_exclusive_group(required=True)
    esrc.add_argument("--json", nargs="+", metavar="JSON",
                      help="existing BFI JSON(s): a ctau scan's files and/or one with several generated lifetimes "
                           "(each needs its bfi.py .signorm.json sidecar for the efficiency plot)")
    esrc.add_argument("--analysis", help="AnalysisConfig YAML: bfi.py makes the JSON(s) first, into <out>/bfi/")
    ef.add_argument("--target-ctau", default=None, metavar="V1,V2,...",
                    help="with --analysis: ctau point(s) to reweight to (default: the samples' own ctau)")
    ef.add_argument("--source-ctau", default=None, help="with --analysis: ctau the signal was generated with")
    ef.add_argument("--auto-source", action="store_true",
                    help="with --analysis --target-ctau: pick each target's source sample per mass point")
    ef.add_argument("--source-zrate", default=None)
    ef.add_argument("--source-grate", default=None)
    ef.add_argument("--target-zrate", default=None)
    ef.add_argument("--target-grate", default=None)
    ef.add_argument("-o", "--out-dir", default="lifetimeEff", help="output directory (default: lifetimeEff)")
    ef.add_argument("-m", "--mass-point", nargs=3, type=int, action="append", metavar=("mGo", "mN2", "mN1"),
                    help="only this mass point; repeatable (default: every mass point in the JSONs)")
    ef.add_argument("-s", "--signal", choices=["gogoGZ", "gogoHH", "gogoQQ", "sqsqG"], default=None,
                    help="only this signal process (default: all)")
    ef.add_argument("--text", default=None, help="extra text on the plots")
    ef.add_argument("--plan", action="store_true", help="print the commands, run nothing")
    add_datasplit_arg(ef, "the analysis config's samples.split")
    add_override_args(ef, "with --analysis: luminosity in fb-1, replacing analysis.luminosity (default: the sum "
                          "over the data years, as BFI computes it)")
    ef.set_defaults(func=cmd_efficiency)

    s = sub.add_parser("status", help="show which stages of a run are done")
    s.add_argument("run_dir")
    s.set_defaults(func=cmd_status)
    return p


PASSTHROUGH = ("--bf-args", "--combine-args")


def glue_passthrough(argv):
    """--combine-args "-t -1" -> --combine-args=-t -1: argparse would take a value starting with '-' for an
    option of its own (e.g. "-e foo" for run's -e) and stop with 'expected one argument'."""
    out, i = [], 0
    while i < len(argv):
        if argv[i] in PASSTHROUGH and i + 1 < len(argv):
            out.append("%s=%s" % (argv[i], argv[i + 1]))
            i += 2
        else:
            out.append(argv[i])
            i += 1
    return out


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    bf_extra = []
    if "--" in argv:
        i = argv.index("--")
        argv, bf_extra = argv[:i], argv[i + 1:]
    argv = glue_passthrough(argv)
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.verb == "run":
        saved_mask = None
        if args.from_dir and args.like:
            parser.error("--from-dir continues a run, --like starts a new one from it: give one of them")
        if args.from_dir or args.like:
            saved, saved_mask = (from_dir_argv if args.from_dir else like_argv)(parser, args, bf_extra)
            args = parser.parse_args(argv[:1] + saved + argv[1:])
        elif args.fit is None or args.analysis is None:
            parser.error("run: -c/--fit and --analysis are required (or --from-dir/--like RUN_DIR)")
        check_run_args(parser, args, bf_extra)
        # the run's limits mask, unless one is given: kept in run.json even when this invocation runs no limits
        # (set after check_run_args, which wants --mask only with --do limits)
        if saved_mask and not (args.mask or args.mask_bins):
            args.mask, args.mask_bins = saved_mask.get("classes"), saved_mask.get("bins")
    if args.verb in ("run", "yields", "datacards"):
        err = check_unblind(args, list(bf_extra) + split_args(getattr(args, "bf_args", None)))
        if err:
            print("llpcombine: %s" % err, file=sys.stderr)
            return 2
    return args.func(args, bf_extra)


if __name__ == "__main__":
    sys.exit(main())
