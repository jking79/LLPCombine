#!/usr/bin/env python3
"""
llpresults.py
-------------
Gather the results of one or more llpcombine.py run directories and look at them together.

    runs/<name>/{run.json, results/*_limits.json, results/*_significance.txt}     (what `llpcombine.py run` writes)
        -> load_runs(...)  : one Collection of Run objects, every number in one uniform, flat form
        -> views on it     : list, table, root  (each a few lines on top of the Collection)

    python3 macro/llpresults.py list  runs/*BRScan                     # what each run holds, and how the runs differ
    python3 macro/llpresults.py table runs/*BRScan -m 2300 1300 1000 --br Z50G50
    python3 macro/llpresults.py table runs/*BRScan --ratio-to BigGuy_nominal_fullsimSxy_BRScan
    python3 macro/llpresults.py table runs/*BRScan --tidy --csv limits.csv     # one row per (run, BR, mass, ctau)
    python3 macro/llpresults.py root  runs/*BRScan -o BRScan_limits.root

Which runs (every verb): run directories, globs, a directory of run directories (runs/), LABEL=DIR to name a run
yourself (default label: the directory name), or @FILE with one such argument per line.  A run directory is one
with a run.json or a results/ subdirectory; everything else in it is found by name, nothing is configured.

The ROOT file (`root`):
    <run>/run_json                         TNamed, the run's run.json (settings + finished stages)
    <run>/<BR>/c_ctau_<mGo>_<mN2>_<mN1>    limit vs ctau, median + 68%/95% bands (+ sigma_th lines in fb)
    <run>/<BR>/g_{exp0,band1,band2,obs,signif}_<mGo>_<mN2>_<mN1>   the graphs themselves, to overlay by hand
    <run>/BRoverlay/c_ctau_<masses>        median of every BR of that run (when it has more than one)
    compare/<BR>/c_ctau_<masses>           median of every run that has that BR and mass point (2+ runs)
The BR directory is <BR>_<signal> when the runs hold more than one signal.

From Python (e.g. a notebook, or a new comparison script) -- the verbs above are just clients of this:
    sys.path.insert(0, "macro"); import llpresults as lr
    runs = lr.load_runs(["runs/*BRScan"])
    rows = runs.records(br="Z50G50", mass=(2300, 1300, 1000))    # list of flat dicts, pandas.DataFrame(rows) works
    runs["BigGuy_nominal_fastsimSxy_BRScan"].curve("Z50G50", "gogoGZ", (2300, 1300, 1000))

Needs: PyYAML; `root` needs PyROOT (LPC: cmsenv).  Nothing else, and nothing in the run directories is modified.
"""

import argparse
import csv
import glob
import json
import os
import re
import sys
from collections import OrderedDict

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from llpcombine import BR_IN_NAME, analysis_kind, br_tag, short  # noqa: E402  (one place for these conventions)
from limit_tools import gluino_xsec  # noqa: E402

LIMIT_KEYS = ("exp-2", "exp-1", "exp0", "exp+1", "exp+2", "obs")
BAND_KEYS = ("exp-2", "exp-1", "exp0", "exp+1", "exp+2")      # what a limit-vs-ctau curve needs, as PlotLimits.py
QUANTITIES = LIMIT_KEYS + ("significance",)
# <fit>_Z50G50_ctauScan_<signal>_limits[<suffix>].json, what RunAndCollectLimits.py names it in llpcombine's results/
LIMITS_NAME = re.compile(r"^(?P<stem>.+?)_ctauScan_(?P<signal>.+?)_limits(?P<suffix>.*)\.json$")
SIGNIF_NAME = re.compile(r"^(?P<stem>.+?)_ctauScan_significance\.txt$")
POINT_KEY = re.compile(r"^(\d+(?:\.\d+)?)_(\d+(?:\.\d+)?)_(\d+(?:\.\d+)?)_([0-9.p]+)$")        # 2300_1300_1000_10
# center-of-mass energy of each data-taking run, keyed by the two-digit year a data sample name ends in (MET18)
RUN_OF_YEAR = {"16": "Run2", "17": "Run2", "18": "Run2", "22": "Run3", "23": "Run3", "24": "Run3", "25": "Run3", "26": "Run3"}
RUN_ENERGY = OrderedDict([("Run2", "13"), ("Run3", "13.6")])
SIGNAL_DIR = re.compile(r"^(?P<signal>.+?)_(?P<point>\d+_\d+_\d+_[0-9.p]+)$")                 # gogoGZ_2300_1300_1000_10


def num(x):
    """'10' -> 10, '0p5' -> 0.5, 2300.0 -> 2300: ints stay ints, so keys print as they were written."""
    v = float(str(x).replace("p", "."))
    return int(v) if v == int(v) else v


def parse_point(text):
    """'2300_1300_1000_10' -> ((2300, 1300, 1000), 10), or None."""
    m = POINT_KEY.match(text)
    return ((num(m.group(1)), num(m.group(2)), num(m.group(3))), num(m.group(4))) if m else None


def mass_tag(mass):
    return "_".join(str(m) for m in mass)


def xsec_fb(signal, mGo):
    """Theory cross section (fb) to turn a signal-strength limit into a cross-section one; None if unknown."""
    if signal.startswith("gogo") and mGo in gluino_xsec:
        return gluino_xsec[mGo] * 1000.
    return None


# ============================================================================
# Data layer
# ============================================================================

class Run:
    """One llpcombine.py run directory, read once.

    limits[(br, signal)][(mass, ctau)]  = {'exp-2': .., 'exp0': .., 'obs': ..}   (signal strength r)
    significance[br][(mass, ctau)]      = float
    manifest / params / stages          = run.json (empty when the directory has none)
    """

    def __init__(self, path, label=None):
        self.path = os.path.abspath(path)
        self.label = label or os.path.basename(self.path.rstrip(os.sep))
        self.manifest = {}
        mpath = os.path.join(self.path, "run.json")
        if os.path.exists(mpath):
            with open(mpath) as f:
                self.manifest = json.load(f, object_pairs_hook=OrderedDict)
        self.params = self.manifest.get("params", OrderedDict())
        self.stages = self.manifest.get("stages", OrderedDict())
        self.results_dir = os.path.join(self.path, "results")
        if not os.path.isdir(self.results_dir):
            self.results_dir = self.path            # a bare results directory
        self.limits = OrderedDict()
        self.significance = OrderedDict()
        self.files = []                             # every result file read, for `list`
        self.problems = []                          # files found but not understood
        self._read_limits()
        self._read_significance()
        self.lumi = self._lumi()
        self.data_runs = self._data_runs()
        self.kind = analysis_kind([self.params.get("fit"), self.params.get("analysis"), self.label])

    # -- reading -----------------------------------------------------------
    def _br_of(self, stem):
        tags = BR_IN_NAME.findall(stem)
        if len(tags) == 1:
            return tags[0]
        brs = self.params.get("target_br") or []
        return br_tag(brs[0]) if len(brs) == 1 else "default"

    def _read_limits(self):
        # llpcombine.py writes results/limits/ (RunAndCollectLimits.py's limits/ subdir); older runs results/
        for path in sorted(glob.glob(os.path.join(self.results_dir, "*_limits*.json")) +
                           glob.glob(os.path.join(self.results_dir, "limits", "*_limits*.json"))):
            name = os.path.basename(path)
            m = LIMITS_NAME.match(name)
            signal = (m.group("signal") + m.group("suffix")) if m else self.params.get("signal", "signal")
            br = self._br_of(m.group("stem") if m else name)
            with open(path) as f:
                data = json.load(f)
            points = OrderedDict()
            for key, val in data.items():
                pt = parse_point(key)
                if pt is None or not isinstance(val, dict):
                    self.problems.append("%s: key %r is not <mGo>_<mN2>_<mN1>_<ctau>" % (name, key))
                    continue
                points[pt] = OrderedDict((k, float(val[k])) for k in LIMIT_KEYS if k in val)
            if (br, signal) in self.limits:
                self.problems.append("%s: a second limits file for %s %s, ignored" % (name, br, signal))
                continue
            self.limits[(br, signal)] = points
            self.files.append(path)

    def _read_significance(self):
        for path in sorted(glob.glob(os.path.join(self.results_dir, "*_significance*.txt"))):
            name = os.path.basename(path)
            m = SIGNIF_NAME.match(name)
            br = self._br_of(m.group("stem") if m else name)
            points = self.significance.setdefault(br, OrderedDict())
            with open(path) as f:
                for line in f:
                    parts = line.split()
                    if len(parts) != 2:
                        continue
                    d = SIGNAL_DIR.match(parts[0])
                    pt = parse_point(d.group("point")) if d else None
                    if pt is None:
                        self.problems.append("%s: signal dir %r not understood" % (name, parts[0]))
                        continue
                    points[pt] = float(parts[1])
            self.files.append(path)

    def _analysis_value(self, *keys):
        """keys looked up in the run's effective AnalysisConfig, else the AnalysisConfig it names (None: neither)."""
        for cfg in sorted(glob.glob(os.path.join(self.path, "*_effective.yaml"))) + [self.params.get("analysis") or ""]:
            if cfg and os.path.exists(cfg):
                with open(cfg) as f:
                    v = yaml.safe_load(f.read().replace("\t", "  ")) or {}
                for k in keys:
                    v = (v or {}).get(k) if isinstance(v, dict) else None
                if v:
                    return v
        return None

    def _lumi(self):
        """fb-1: the run's override, else its effective AnalysisConfig, else the AnalysisConfig it names."""
        ov = self.params.get("analysis_overrides") or {}
        if "luminosity" in ov:
            return float(ov["luminosity"])
        lumi = self._analysis_value("analysis", "luminosity")
        return float(lumi) if lumi else None

    def _data_runs(self):
        """The runs (Run2, Run3) the data years belong to, in RUN_ENERGY order; [] when they are not known."""
        ov = self.params.get("analysis_overrides") or {}
        data = ov.get("data") or self._analysis_value("samples", "data") or []
        runs = {RUN_OF_YEAR.get(str(d)[-2:]) for d in (data if isinstance(data, list) else [data])}
        return [r for r in RUN_ENERGY if r in runs]

    def _run_lumis(self):
        """{Run2: fb-1, Run3: fb-1} summed over the data years (llpcombine.LUMI_FB), or None when not known."""
        ov = self.params.get("analysis_overrides") or {}
        data = ov.get("data") or self._analysis_value("samples", "data") or []
        try:
            from llpcombine import LUMI_FB
        except ImportError:
            return None
        out = OrderedDict((r, 0.) for r in RUN_ENERGY)
        for d in (data if isinstance(data, list) else [data]):
            run = RUN_OF_YEAR.get(str(d)[-2:])
            if run is None or str(d) not in LUMI_FB:
                return None
            out[run] += LUMI_FB[str(d)]
        return out

    def lumi_label(self):
        """'138 fb^{-1} (13 TeV)' or '307 fb^{-1} (13.6 TeV)' for one run; '138 fb^{-1} (13 TeV) + 307 fb^{-1}
        (13.6 TeV)' for both, each run's own luminosity (from its data years); 'N fb^{-1}' alone when the runs are
        unknown."""
        if not self.lumi:
            return None
        runs = self.data_runs
        per_run = self._run_lumis() if len(runs) > 1 else None
        if per_run and abs(sum(per_run.values()) - self.lumi) < 0.5:     # not when --lumi overrode the data years
            return " + ".join("%d fb^{-1} (%s TeV)" % (int(round(per_run[r])), RUN_ENERGY[r]) for r in runs)
        com = " + ".join(RUN_ENERGY[r] for r in runs)
        return "%d fb^{-1}" % int(round(self.lumi)) + (" (%s TeV)" % com if com else "")

    # -- access ------------------------------------------------------------
    def brs(self):
        return sorted({br for br, _ in self.limits} | set(self.significance))

    def signals(self):
        return sorted({s for _, s in self.limits})

    def mass_points(self, br=None, signal=None):
        return sorted({mass for (b, s), pts in self.limits.items() if br in (None, b) and signal in (None, s)
                       for mass, _ in pts})

    def curve(self, br, signal, mass, keys=BAND_KEYS):
        """[(ctau, entry)] sorted by ctau, only points with every one of `keys` (a band needs all five)."""
        pts = self.limits.get((br, signal), {})
        return sorted((ctau, e) for (m, ctau), e in pts.items() if m == tuple(mass) and all(k in e for k in keys))

    def signif_curve(self, br, mass):
        return sorted((ctau, v) for (m, ctau), v in self.significance.get(br, {}).items() if m == tuple(mass))

    def settings(self):
        """run.json params flattened to 'a.b' keys, for spotting what differs between runs."""
        out = OrderedDict()

        def walk(prefix, x):
            if isinstance(x, dict):
                for k, v in x.items():
                    walk("%s.%s" % (prefix, k) if prefix else k, v)
            else:
                out[prefix] = x
        walk("", self.params)
        out.pop("analysis_overrides.luminosity", None)
        out["luminosity"] = self.lumi           # the effective one, whether overridden or from the YAML
        return out

    def records(self, br=None, signal=None, mass=None, ctau=None):
        """One flat dict per (BR, signal, mass point, ctau): the run's label, the point, every limit quantity (r),
        the significance where there is one, and the cross section (fb) to scale r by where it is known."""
        rows = []
        seen = set()
        for (b, s), pts in self.limits.items():
            for (m, c), e in pts.items():
                seen.add((b, m, c))
                rows.append(self._row(b, s, m, c, e, self.significance.get(b, {}).get((m, c))))
        for b, pts in self.significance.items():
            for (m, c), v in pts.items():
                if (b, m, c) not in seen:
                    rows.append(self._row(b, self.params.get("signal", ""), m, c, {}, v))
        return [r for r in rows if _keep(r, br, signal, mass, ctau)]

    def _row(self, br, signal, mass, ctau, entry, signif):
        row = OrderedDict([("run", self.label), ("br", br), ("signal", signal),
                           ("mGo", mass[0]), ("mN2", mass[1]), ("mN1", mass[2]), ("ctau", ctau)])
        for k in LIMIT_KEYS:
            row[k] = entry.get(k)
        row["significance"] = signif
        row["xsec_fb"] = xsec_fb(signal, mass[0])
        row["lumi"] = self.lumi
        return row


def _keep(row, br, signal, mass, ctau):
    return ((not br or row["br"] in br) and (not signal or row["signal"] in signal)
            and (not mass or (row["mGo"], row["mN2"], row["mN1"]) in mass)
            and (not ctau or row["ctau"] in ctau))


def _as_list(x):
    """A filter value -> list of values: 'Z50G50' -> ['Z50G50'], [10, 50] stays."""
    return None if x is None else ([x] if isinstance(x, (str, int, float)) else list(x))


def _as_masses(x):
    """(2300, 1300, 1000) -> [(2300, 1300, 1000)]; a list of mass points stays (as tuples)."""
    if x is None:
        return None
    return [tuple(x)] if isinstance(x[0], (int, float)) else [tuple(m) for m in x]


class Collection(list):
    """The loaded runs, in the order given; runs['label'] or runs[0]."""

    def __getitem__(self, key):
        if isinstance(key, str):
            for r in self:
                if r.label == key:
                    return r
            raise KeyError("no run labelled %r (have: %s)" % (key, ", ".join(r.label for r in self)))
        return list.__getitem__(self, key)

    def labels(self):
        return [r.label for r in self]

    def records(self, br=None, signal=None, mass=None, ctau=None):
        """Every run's records (see Run.records) in one list.  Each filter takes one value or a list of them;
        mass is (mGo, mN2, mN1) or a list of those."""
        br, signal, mass, ctau = _as_list(br), _as_list(signal), _as_masses(mass), _as_list(ctau)
        return [row for r in self for row in r.records(br, signal, mass, ctau)]

    def differing_settings(self):
        """{setting: [value per run]} for the settings not identical in every run."""
        per = [r.settings() for r in self]
        keys = []
        for s in per:
            keys += [k for k in s if k not in keys]
        return OrderedDict((k, [s.get(k) for s in per]) for k in keys
                           if len({json.dumps(s.get(k), sort_keys=True, default=str) for s in per}) > 1)


def is_run_dir(path):
    return os.path.isfile(os.path.join(path, "run.json")) or os.path.isdir(os.path.join(path, "results"))


def expand(args):
    """Run arguments -> [(label or None, directory)]: see the module docstring."""
    out = []
    for arg in args:
        label, _, path = arg.rpartition("=") if "=" in arg and not os.path.exists(arg) else (None, "", arg)
        hits = sorted(glob.glob(path)) if glob.has_magic(path) else [path]
        if not hits:
            raise SystemExit("llpresults: %s matches nothing" % path)
        for h in hits:
            if not os.path.isdir(h):
                continue
            if is_run_dir(h):
                out.append((label, h))
                continue
            subs = sorted(d for d in glob.glob(os.path.join(h, "*")) if os.path.isdir(d) and is_run_dir(d))
            if not subs:
                raise SystemExit("llpresults: %s is not a run directory (no run.json or results/) and holds none" % h)
            if label:
                raise SystemExit("llpresults: %s=%s: a label names one run, but %s holds %d" % (label, h, h, len(subs)))
            out += [(None, d) for d in subs]
    return out


def load_runs(args):
    """Run arguments (see the module docstring) -> Collection.  Same directory twice is read once; two runs with
    the same directory name get their path relative to the cwd as label instead."""
    pairs, seen = [], set()
    for label, path in expand(args):
        key = os.path.realpath(path)
        if key not in seen:
            seen.add(key)
            pairs.append((label, path))
    runs = Collection(Run(p, lab) for lab, p in pairs)
    names = [r.label for r in runs]
    for r, (lab, p) in zip(runs, pairs):
        if lab is None and names.count(r.label) > 1:
            r.label = os.path.relpath(p).replace(os.sep, "_").strip("_.")
    dup = sorted({n for n in (r.label for r in runs) if [x.label for x in runs].count(n) > 1})
    if dup:
        raise SystemExit("llpresults: duplicate label(s) %s: give them LABEL=DIR" % ", ".join(dup))
    return runs


# ============================================================================
# Views
# ============================================================================

def fmt(v):
    if v is None:
        return "-"
    if isinstance(v, float):
        return "%.4g" % v
    if isinstance(v, (list, tuple)):
        return ",".join(fmt(x) for x in v)
    return str(v)


def print_table(header, rows, out=None):
    out = out or sys.stdout
    cells = [[fmt(c) for c in row] for row in rows]
    widths = [max([len(h)] + [len(r[i]) for r in cells]) for i, h in enumerate(header)]
    out.write("  ".join(h.ljust(w) for h, w in zip(header, widths)).rstrip() + "\n")
    for r in cells:
        out.write("  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip() + "\n")


def cmd_list(runs, args):
    for r in runs:
        print("%s   %s" % (r.label, short(r.path)))
        p = r.params
        if p:
            ov = p.get("analysis_overrides") or {}
            print("  fit %s   analysis %s" % (os.path.basename(str(p.get("fit"))), os.path.basename(str(p.get("analysis")))))
            print("  luminosity %s fb-1   signals %s   data %s" % (
                fmt(r.lumi), ",".join(ov["signals"]) if "signals" in ov else "(from YAML)",
                "+".join(ov["data"]) if "data" in ov else "(from YAML)"))
            print("  stages done: %s" % (" ".join(r.stages) or "none"))
        else:
            print("  no run.json   luminosity %s fb-1" % fmt(r.lumi))
        print("  data runs %s   plot label %s" % ("+".join(r.data_runs) or "(unknown)", r.lumi_label() or "(none)"))
        for (br, sig), pts in r.limits.items():
            masses = sorted({m for m, _ in pts})
            ctaus = sorted({c for _, c in pts})
            print("  limits       %-8s %-10s %d mass point(s) x %d ctau (%s): %s" % (
                br, sig, len(masses), len(ctaus), fmt(ctaus), " ".join(mass_tag(m) for m in masses)))
        for br, pts in r.significance.items():
            print("  significance %-8s %d point(s)" % (br, len(pts)))
        if not r.limits and not r.significance:
            print("  no limits or significance files in %s" % short(r.results_dir))
        for msg in r.problems:
            print("  ! " + msg)
        print("")
    if len(runs) > 1:
        diff = runs.differing_settings()
        if not diff:
            print("the runs have identical settings")
        else:
            print("settings that differ between the runs:")
            width = max(len(lab) for lab in runs.labels())
            for key, vals in diff.items():
                print("  %s" % key)
                for lab, v in zip(runs.labels(), readable(vals)):
                    print("    %s  %s" % (lab.ljust(width), fmt(v)))
    return 0


def readable(vals):
    """Paths as their file names when those still tell the runs apart, else relative to the repo."""
    if all(isinstance(v, str) and os.sep in v for v in vals if v is not None):
        base = [os.path.basename(v) if v else v for v in vals]
        if len(set(base)) == len(set(vals)):
            return base
        return [short(v) if v else v for v in vals]
    return vals


def cmd_table(runs, args):
    rows = runs.records(br=args.br, signal=args.signal, mass=args.mass_point, ctau=args.ctau)
    if not rows:
        print("llpresults: no result matches the selection", file=sys.stderr)
        return 1
    q = args.quantity
    if args.tidy:
        header = list(rows[0])
        table = [list(r.values()) for r in rows]
    else:
        # wide: one row per point, one column per run
        if args.ratio_to and args.ratio_to not in runs.labels():
            print("llpresults: --ratio-to %s is not one of the runs (%s)" % (args.ratio_to, ", ".join(runs.labels())),
                  file=sys.stderr)
            return 1
        grid = OrderedDict()
        for r in rows:
            v = r[q]
            if v is not None and args.unit == "fb" and q != "significance":
                v = v * r["xsec_fb"] if r["xsec_fb"] else None
            grid.setdefault((r["br"], r["signal"], r["mGo"], r["mN2"], r["mN1"], r["ctau"]), {})[r["run"]] = v
        cols = runs.labels()
        header = ["br", "signal", "mGo", "mN2", "mN1", "ctau"] + [
            (c if not args.ratio_to or c == args.ratio_to else "%s/ref" % c) for c in cols]
        table = []
        for key in sorted(grid):
            vals = grid[key]
            if all(v is None for v in vals.values()):
                continue
            ref = vals.get(args.ratio_to) if args.ratio_to else None
            line = list(key)
            for c in cols:
                v = vals.get(c)
                if args.ratio_to and c != args.ratio_to:
                    v = v / ref if v is not None and ref else None
                line.append(v)
            table.append(line)
        unit = "" if q == "significance" else (" [fb]" if args.unit == "fb" else " [r]")
        print("# %s%s%s" % (q, unit, ("   columns other than %s: ratio to it" % args.ratio_to) if args.ratio_to else ""))
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows([["" if c is None else c for c in row] for row in table])
        print("wrote %d row(s) to %s" % (len(table), args.csv))
    else:
        print_table(header, table)
    return 0


# -- ROOT ---------------------------------------------------------------------

COLORS = [1, 633, 601, 418, 617, 807, 432, 879, 861, 920]      # kBlack kRed+1 kBlue+1 kGreen+2 kMagenta+1 ...


class RootWriter:
    """Builds the canvases.  Everything ROOT is here, imported only when the `root` verb runs."""

    def __init__(self, path, ymin=None, ymax=None):
        import ROOT
        ROOT.gROOT.SetBatch(True)
        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetOptTitle(0)
        ROOT.TH1.AddDirectory(False)
        self.R = ROOT
        self.f = ROOT.TFile.Open(path, "RECREATE")
        if not self.f or self.f.IsZombie():
            raise SystemExit("llpresults: cannot write %s" % path)
        self.ymin, self.ymax = ymin, ymax
        self.keep = []          # what the current canvas draws: PyROOT would delete it before the canvas is written

    def cd(self, path):
        d = self.f
        for part in path.split("/"):
            d = d.GetDirectory(part) or d.mkdir(part)
        d.cd()
        return d

    def close(self):
        self.f.Close()

    def done(self, c):
        """Write the canvas, then close it: the next one of the same name (another run or BR) would make ROOT
        delete this one under PyROOT's feet.  What it drew is no longer needed once it is written."""
        c.Write()
        c.Close()
        self.keep = []

    # -- pieces --------------------------------------------------------------
    def graph(self, name, title, xs, ys):
        from array import array
        g = self.R.TGraph(len(xs), array("d", xs), array("d", ys))
        g.SetName(name)
        g.SetTitle(title)
        return g

    def band(self, name, title, xs, lo, mid, hi):
        from array import array
        n = len(xs)
        g = self.R.TGraphAsymmErrors(n, array("d", xs), array("d", mid), array("d", [0.] * n), array("d", [0.] * n),
                                     array("d", [m - l for m, l in zip(mid, lo)]),
                                     array("d", [h - m for h, m in zip(hi, mid)]))
        g.SetName(name)
        g.SetTitle(title)
        return g

    def canvas(self, name, title):
        c = self.R.TCanvas(name, title, 800, 700)
        c.SetLogx()
        c.SetLogy()
        c.SetLeftMargin(0.14)
        c.SetRightMargin(0.04)
        c.SetTopMargin(0.07)
        c.SetBottomMargin(0.13)
        return c

    def frame(self, c, xs, ys, ytitle):
        """An empty frame spanning every curve (log axes), so overlays never clip."""
        lo, hi = min(y for y in ys if y > 0), max(ys)
        ymin = self.ymin if self.ymin is not None else lo / 5.
        ymax = self.ymax if self.ymax is not None else hi * 1000.       # the top half is for the labels
        h = c.DrawFrame(min(xs) * 0.8, ymin, max(xs) * 1.25, ymax)
        h.GetXaxis().SetTitle("c#tau [cm]")
        h.GetXaxis().SetTitleOffset(1.15)
        h.GetYaxis().SetTitle(ytitle)
        h.GetYaxis().SetTitleOffset(1.3)
        self.keep.append(h)
        return h

    def text(self, lines, lumi_label):
        t = self.R.TLatex()
        t.SetNDC()
        # same sizes/fonts as LLPStandardPlots/src/style.py draw_cms_labels
        t.SetTextSize(0.052)
        t.SetTextFont(61)
        t.DrawLatex(0.14, 0.945, "CMS")
        t.SetTextFont(52)
        t.SetTextSize(0.04)
        t.DrawLatex(0.235, 0.945, "Preliminary")
        t.SetTextFont(42)
        if lumi_label:
            t.SetTextAlign(31)
            t.DrawLatex(0.96, 0.945, lumi_label)
        t.SetTextAlign(13)
        t.SetTextSize(0.032)
        for i, s in enumerate(lines):
            t.DrawLatex(0.18, 0.895 - 0.05 * i, s)
        self.keep.append(t)

    def legend(self, n):
        leg = self.R.TLegend(0.45, 0.78 - 0.04 * n, 0.95, 0.78)       # under the text lines
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.SetTextSize(0.03)
        self.keep.append(leg)
        return leg

    def xsec_lines(self, xs, xsec, leg, signal):
        sp = "#tilde{g}#tilde{g}" if signal.startswith("gogo") else "#tilde{q}#tilde{q}"
        for scale, color, label in ((1., 600, "%s production #sigma_{th}" % sp), (6., 632, "%s GMSB #sigma_{th}" % sp)):
            ln = self.R.TLine(min(xs) * 0.8, xsec * scale, max(xs) * 1.25, xsec * scale)
            ln.SetLineColor(color)
            ln.SetLineStyle(2)
            ln.SetLineWidth(2)
            ln.Draw()
            leg.AddEntry(ln, label, "l")
            self.keep.append(ln)

    # -- plots ---------------------------------------------------------------
    def limit(self, run, br, signal, mass):
        """Brazil plot of one run / BR / mass point, and its graphs, into the current directory."""
        pts = run.curve(br, signal, mass)
        if not pts:
            return False
        xsec = xsec_fb(signal, mass[0])
        s = xsec or 1.
        xs = [float(c) for c, _ in pts]
        v = {k: [e[k] * s for _, e in pts] for k in BAND_KEYS}
        mt = mass_tag(mass)
        title = "%s %s %s m = %s" % (run.label, br, signal, mt)
        g2 = self.band("g_band2_" + mt, title + " 95% expected", xs, v["exp-2"], v["exp0"], v["exp+2"])
        g1 = self.band("g_band1_" + mt, title + " 68% expected", xs, v["exp-1"], v["exp0"], v["exp+1"])
        g0 = self.graph("g_exp0_" + mt, title + " median expected", xs, v["exp0"])
        obs = [(float(c), e["obs"] * s) for c, e in pts if "obs" in e]
        graphs = [g2, g1, g0]
        if obs:
            graphs.append(self.graph("g_obs_" + mt, title + " observed", [o[0] for o in obs], [o[1] for o in obs]))
        sig = run.signif_curve(br, mass)
        if sig:
            graphs.append(self.graph("g_signif_" + mt, title + " significance", [float(c) for c, _ in sig],
                                     [x for _, x in sig]))
        c = self.canvas("c_ctau_" + mt, title)
        ytitle = "95% CL upper limit on #sigma [fb]" if xsec else "95% CL upper limit on #sigma/#sigma_{th}"
        self.frame(c, xs, v["exp+2"] + v["exp-2"] + ([xsec, 6 * xsec] if xsec else []), ytitle)
        # PlotLimits.py Brazil colours (#ffcc00 = kOrange, #228b22 ~ kGreen-2).  Predefined indices only: a colour made
        # with TColor (GetColor or new TColor) is not stored in the file and is white when it is reopened
        g2.SetFillColor(self.R.kOrange)
        g1.SetFillColor(self.R.kGreen - 2)
        g2.Draw("3 same")
        g1.Draw("3 same")
        g0.SetLineWidth(2)
        g0.SetMarkerStyle(20)
        g0.Draw("LP same")
        leg = self.legend(5 if xsec else 3)
        leg.AddEntry(g0, "Expected", "lp")
        leg.AddEntry(g1, "68% expected", "f")
        leg.AddEntry(g2, "95% expected", "f")
        if xsec:
            self.xsec_lines(xs, xsec, leg, signal)
        leg.Draw()
        self.text(["%s  %s" % (run.label, br), mass_label(signal, mass)], run.lumi_label())
        c.RedrawAxis()
        self.done(c)
        for g in graphs:
            g.Write()
        return True

    def overlay(self, name, curves, signal, mass, info, lumi_label, legends=None):
        """Median expected of several (label, [(ctau, entry)]) curves on one canvas; legends: {label: legend text}."""
        legends = legends or {}
        curves = [(lab, pts) for lab, pts in curves if pts]
        if len(curves) < 2:
            return False
        xsec = xsec_fb(signal, mass[0])
        s = xsec or 1.
        allx = [float(c) for _, pts in curves for c, _ in pts]
        ally = [e["exp0"] * s for _, pts in curves for _, e in pts]
        c = self.canvas(name, "%s m = %s" % (info, mass_tag(mass)))
        ytitle = "Median expected 95% CL limit on #sigma [fb]" if xsec else "Median expected 95% CL limit on #sigma/#sigma_{th}"
        self.frame(c, allx, ally + ([xsec, 6 * xsec] if xsec else []), ytitle)
        leg = self.legend(len(curves) + (2 if xsec else 0))
        for i, (lab, pts) in enumerate(curves):
            g = self.graph("g_exp0_%s_%s" % (safe(lab), mass_tag(mass)), lab,
                           [float(c) for c, _ in pts], [e["exp0"] * s for _, e in pts])
            g.SetLineColor(COLORS[i % len(COLORS)])
            g.SetMarkerColor(COLORS[i % len(COLORS)])
            g.SetLineStyle(1 + i // len(COLORS))
            g.SetLineWidth(2)
            g.SetMarkerStyle(20 + i % 4)
            g.Draw("LP same")
            leg.AddEntry(g, legends.get(lab, lab), "lp")
            self.keep.append(g)
        if xsec:
            self.xsec_lines(allx, xsec, leg, signal)
        leg.Draw()
        self.text([info, mass_label(signal, mass)], lumi_label)
        c.RedrawAxis()
        self.done(c)
        return True


def mass_label(signal, mass):
    sp = "#tilde{g}" if signal.startswith("gogo") else ("#tilde{q}" if signal.startswith("sqsq") else "#tilde{S}")
    if float(mass[1]) == 0:     # no N2 (split SUSY, gogoQQ: gluino -> q qbar N1)
        return "m_{%s} = %s, m_{#tilde{#chi}^{0}_{1}} = %s GeV" % (sp, mass[0], mass[2])
    return "m_{%s} = %s, m_{#tilde{#chi}^{0}_{2}} = %s, m_{#tilde{#chi}^{0}_{1}} = %s GeV" % ((sp,) + tuple(mass))


def safe(name):
    """A TDirectory / object name: letters, digits, '_', '-' and '.' only."""
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name)


def cmd_root(runs, args):
    br_sel = set(args.br or [])
    sig_sel = set(args.signal or [])
    masses_sel = [tuple(m) for m in args.mass_point] if args.mass_point else None
    many_signals = len({s for r in runs for s in r.signals()}) > 1

    def keys(r):
        return [(br, s) for br, s in r.limits if (not br_sel or br in br_sel) and (not sig_sel or s in sig_sel)]

    def masses(r, br, s):
        return [m for m in r.mass_points(br, s) if masses_sel is None or m in masses_sel]

    def subdir(br, s):
        return "%s_%s" % (br, safe(s)) if many_signals else br

    w = RootWriter(args.output, args.ymin, args.ymax)
    n = 0
    for r in runs:
        top = safe(r.label)
        w.cd(top)
        info = w.R.TNamed("run_json", json.dumps(r.manifest, indent=1) if r.manifest else r.path)
        info.Write()
        for br, s in keys(r):
            w.cd("%s/%s" % (top, subdir(br, s)))
            for m in masses(r, br, s):
                n += w.limit(r, br, s, m)
        # several BRs in one run: their medians on one canvas per mass point
        by_signal = OrderedDict()
        for br, s in keys(r):
            by_signal.setdefault(s, []).append(br)
        for s, brs in by_signal.items():
            if len(brs) < 2:
                continue
            w.cd("%s/BRoverlay%s" % (top, "_" + safe(s) if many_signals else ""))
            for m in sorted({m for br in brs for m in masses(r, br, s)}):
                n += w.overlay("c_ctau_" + mass_tag(m), [(br, r.curve(br, s, m)) for br in brs], s, m,
                               "%s  %s" % (r.label, s), r.lumi_label())
    # the same BR and mass point in several runs
    if len(runs) > 1 and not args.no_compare:
        groups = OrderedDict()
        for r in runs:
            for br, s in keys(r):
                for m in masses(r, br, s):
                    groups.setdefault((br, s), OrderedDict()).setdefault(m, []).append(r)
        for (br, s), per_mass in groups.items():
            for m, rs in per_mass.items():
                if len(rs) < 2:
                    continue
                w.cd("compare/%s" % subdir(br, s))
                lumis = {x.lumi_label() for x in rs}
                legends = {}
                if len(lumis) == 1:
                    top = lumis.pop()
                else:   # each run's luminosity in its legend entry, the energies of all of them on top
                    legends = {x.label: "%s (%d fb^{-1})" % (x.label, round(x.lumi)) for x in rs if x.lumi}
                    runs_seen = {d for x in rs for d in x.data_runs}
                    known = all(x.data_runs for x in rs)
                    top = "%s TeV" % " + ".join(RUN_ENERGY[d] for d in RUN_ENERGY if d in runs_seen) if known else None
                n += w.overlay("c_ctau_" + mass_tag(m), [(x.label, x.curve(br, s, m)) for x in rs], s, m,
                               "%s  %s" % (br, s), top, legends)
    w.close()
    print("wrote %d canvas(es) for %d run(s) to %s" % (n, len(runs), args.output))
    return 0 if n else 1


# ============================================================================
# CLI
# ============================================================================

def csv_list(conv):
    return lambda text: [conv(t) for t in text.split(",") if t.strip()]


def build_parser():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1], fromfile_prefix_chars="@",
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="verb", required=True)

    def with_runs(sp):
        sp.add_argument("runs", nargs="+", metavar="RUN", help="run directory, glob, LABEL=DIR, a directory of runs, "
                                                               "or @FILE listing them")
        return sp

    def with_selection(sp):
        sp.add_argument("--br", type=csv_list(str), help="BR point(s), e.g. Z50G50,Z100G0")
        sp.add_argument("--signal", type=csv_list(str), help="signal name(s) as in the limits file names")
        sp.add_argument("-m", "--mass-point", nargs=3, type=num, action="append", metavar=("mGo", "mN2", "mN1"),
                        help="mass point; repeatable (default: every one found)")
        return sp

    ls = with_runs(sub.add_parser("list", help="what each run holds, and which settings differ between runs"))
    ls.set_defaults(func=cmd_list)

    tb = with_selection(with_runs(sub.add_parser(
        "table", help="the numbers side by side: one row per point, one column per run")))
    tb.add_argument("--ctau", type=csv_list(num), help="ctau value(s)")
    tb.add_argument("-q", "--quantity", choices=QUANTITIES, default="exp0", help="default: exp0 (median expected)")
    tb.add_argument("--unit", choices=("r", "fb"), default="r",
                    help="r: signal strength (default); fb: times the theory cross section")
    tb.add_argument("--ratio-to", metavar="LABEL", help="show every other run as a ratio to this one")
    tb.add_argument("--tidy", action="store_true",
                    help="one row per (run, BR, mass, ctau) with every quantity instead (for pandas etc.)")
    tb.add_argument("--csv", metavar="FILE", help="write CSV here instead of printing")
    tb.set_defaults(func=cmd_table)

    rt = with_selection(with_runs(sub.add_parser("root", help="limit-vs-ctau TCanvases of every run in one ROOT file")))
    rt.add_argument("-o", "--output", default="llpresults.root", help="default: llpresults.root")
    rt.add_argument("--no-compare", action="store_true", help="skip the compare/ overlays across runs")
    rt.add_argument("--ymin", type=float, help="y axis (default: from the curves)")
    rt.add_argument("--ymax", type=float)
    rt.set_defaults(func=cmd_root)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    runs = load_runs(args.runs)
    if not runs:
        print("llpresults: no run directories found", file=sys.stderr)
        return 1
    return args.func(runs, args)


if __name__ == "__main__":
    sys.exit(main())
