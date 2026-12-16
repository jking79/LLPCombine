#!/usr/bin/env python3
"""
LifetimeEff.py
--------------
Signal efficiency vs ctau for each SR channel, from BFI JSON(s) (bfi.py, or bf.py --dump-bfi).

Two plots per mass point:

  ..._eff.pdf     efficiency x acceptance: the channel's signal yield / the events produced (sigma x lumi),
                  plus the sum over all SR channels.  The denominator comes from the <name>.signorm.json
                  sidecar bfi.py writes next to each JSON; without it this plot is skipped.
  ..._share.pdf   the channel's share of the summed SR signal yield (the channels add up to 1): the plot this
                  script has always made.

Generated ctau points (the sample's own lifetime) get filled markers, reweighted ones open markers (that also
comes from the sidecar; the legend explains them only when both kinds are drawn).  A point whose yield rests on
fewer than LOW_NEFF effective MC events (N_eff = (sum w)^2 / sum w^2) gets an x marker instead.  Efficiencies
below EFF_FLOOR are not drawn (nor the SR breakdown of a ctau whose total is below it): lifetime reweighting,
above all the mixture of several ctau samples, can give a channel a weight like exp(-300) from one event that
decayed far out, which says no MC covers it, not that the efficiency is 1e-130.  They stay in the .json, with
"n_eff" and "below_floor".  A ..._eff.json next to the plots holds the numbers, and ..._<masses>.root the same
plots as ROOT canvases (c_eff, c_share) plus each graph on its own (g_eff_<channel>, g_eff_total,
g_share_<channel>): written when PyROOT imports (--no-root to skip), else only a warning.

Inputs: the BFI JSONs of a ctau scan (one per ctau) and/or one JSON holding several generated lifetimes (e.g. the
T5Zg 0.1/20/300 cm samples).  The same (signal, ctau) in two files stops the script: summing them would double
count.  Sidecars (*.signorm.json) given as inputs are skipped, so a glob of the directory works.

    python3 macro/LifetimeEff.py --json runs/<name>/bfi/*.json -o plots/
    python3 macro/LifetimeEff.py --json T5Zg_Z50G50.json -m 1800 1750 1700 -o plots/

The old form still works: --mGl/--mN2/--mN1 without --json reads ../json/<Little|Big>Guy_..._Z50G50.json and its
_Ctau* scan files, as before.
"""

import argparse
import glob
import json
import math
import os
import re
import sys
from collections import OrderedDict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
from matplotlib.lines import Line2D      # noqa: E402
import mplhep as hep                     # noqa: E402

COLORS = {
    "Ch1": "purple",
    "Ch2": "purple",
    "SVonly_SR": "purple",
    "Ch3": "darkviolet",
    "Ch4": "darkviolet",
    "Ch5": "olive",
    "Ch6": "limegreen",
    "Ch7": "forestgreen",
    "Ch8": "darkgreen",
    "DelPho_NotBHLateSR": "darkgreen",
    "Ch9": "greenyellow",
    "Ch10": "greenyellow",
    "Ch11": "mediumseagreen",
    "Ch12": "mediumseagreen",
    "Eq2Pho_TightIsoSR": "mediumseagreen",
    "Ch16": "palevioletred",
    "MixDel_NotBHLateSR": "palevioletred",
    "MixPrompt_SR": "deeppink",
}
# channels not in COLORS (new bins) get these, in order, instead of stopping the script
FALLBACK_COLORS = ["tab:blue", "tab:orange", "tab:red", "tab:brown", "tab:cyan", "tab:gray", "goldenrod", "navy",
                   "teal", "salmon"]

SIGNAL_MODES = ("gogoGZ", "gogoHH", "gogoQQ", "gogoG", "gogoZ", "sqsqG", "sqsqZ", "sqsqGZ")
# bin / process suffixes of a run or year split (bfi.RUNYR_MAP)
SPLIT_TOKENS = {"Run2", "Run3", "16", "17", "18", "22", "23", "24", "25", "26"}
NORM_SUFFIX = ".signorm.json"
NORM_VERSION = 1            # bfi.SIGNAL_NORM_VERSION this script understands
RAW_CHECK_TOL = 0.02        # generated points: |weighted eff / (raw count / nTotEvts) - 1| above this is reported
EFF_FLOOR = 1e-6            # efficiencies below this are not drawn (O(1e-3) events at most: nothing for a limit)
LOW_NEFF = 3.               # points with fewer effective MC events than this get the low-statistics marker


def n_eff(w, err2):
    """Effective number of MC events (sum w)^2 / sum w^2; None when there is no yield."""
    return w * w / err2 if w > 0 and err2 > 0 else None


def low_stat(neff):
    return neff is not None and neff < LOW_NEFF


def parse_signal(proc):
    """'gogoGZ_1800_1750_1700_0p1[_22]' -> ('gogoGZ', (1800, 1750, 1700), 0.1); None for any other process.
    The ctau token is bfi.ctau_to_tag's (0p1) or BFI.x's reweighted name (7.5)."""
    t = proc.split("_")
    if len(t) not in (5, 6) or t[0] not in SIGNAL_MODES or not all(x.isdigit() for x in t[1:4]):
        return None
    if not re.match(r"^\d+([p.]\d+)?$", t[4]) or (len(t) == 6 and t[5] not in SPLIT_TOKENS):
        return None
    return t[0], tuple(int(x) for x in t[1:4]), float(t[4].replace("p", "."))


def ctau_label(ctau):
    return str(int(ctau)) if ctau == math.floor(ctau) else ("%g" % ctau)


def is_compressed(masses):
    return masses[0] - masses[1] <= 100 and masses[1] - masses[2] <= 100


def channel_of(bin_name, compressed):
    """(channel key, legend label) of an SR bin, as this script has always grouped them: the ChN prefix, else the
    name without its 2-digit RISR bin index; a run/year split suffix (_Run2, _22) is dropped first."""
    pos = bin_name.rfind("_")
    if pos != -1 and bin_name[pos + 1:] in SPLIT_TOKENS:
        bin_name = bin_name[:pos]
    m = re.match(r"Ch\d+", bin_name)
    if m:
        key = m.group(0)
        label = bin_name[len(key):-2]
    else:
        label = key = bin_name[:-2]
    if "Bin" in label:
        label = label[:label.find("Bin")]
    if not compressed and "SR" in label:
        label = label[label.find("SR") + 2:]
    return key, label or key


def norm_path(json_path):
    return (json_path[:-5] if json_path.endswith(".json") else json_path) + NORM_SUFFIX


def load_norms(json_path):
    """{(mode, masses, ctau): sidecar entry (+ 'br_reweighted')} of a BFI JSON, or None without a sidecar."""
    p = norm_path(json_path)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        d = json.load(f)
    if d.get("version", 0) > NORM_VERSION:
        print("WARNING: %s has sidecar version %s, newer than this script's %d" % (p, d.get("version"), NORM_VERSION),
              file=sys.stderr)
    out = {}
    for name, entry in d.get("signals", {}).items():
        sig = parse_signal(name)
        if sig is not None:
            entry = dict(entry, br_reweighted=bool(d.get("br_reweighted")),
                         source_method=d.get("source_method", "single"))
            out[sig] = entry
    return out


def load_points(paths, masses_wanted=None, mode_wanted=None):
    """{(mode, masses): {ctau: point}} summed over the SR bins of every input.  A point:
    {file, norm (sidecar entry or None), has_sidecar, chans: {key: {label, w, err2, n}}}."""
    data = OrderedDict()
    for path in paths:
        if path.endswith(NORM_SUFFIX):
            continue
        with open(path) as f:
            bfi = json.load(f)
        norms = load_norms(path)
        if norms is None:
            print("WARNING: no %s next to %s: no efficiency plot (re-make the JSON with the current bfi.py)"
                  % (NORM_SUFFIX, path), file=sys.stderr)
        for bin_name, procs in bfi.items():
            if "SR" not in bin_name:
                continue
            for proc, val in procs.items():
                sig = parse_signal(proc)
                if sig is None:
                    continue
                mode, masses, ctau = sig
                if (mode_wanted and mode != mode_wanted) or (masses_wanted and masses not in masses_wanted):
                    continue
                pts = data.setdefault((mode, masses), OrderedDict())
                pt = pts.get(ctau)
                if pt is None:
                    pt = pts[ctau] = {"file": path, "chans": OrderedDict(), "has_sidecar": norms is not None,
                                      "norm": norms.get(sig) if norms else None}
                elif pt["file"] != path:
                    sys.exit("ERROR: %s_%d_%d_%d at ctau %s is in both %s and %s: summing them would double count. "
                             "Give each ctau once." % ((mode,) + masses + (ctau_label(ctau), pt["file"], path)))
                key, label = channel_of(bin_name, is_compressed(masses))
                c = pt["chans"].setdefault(key, {"label": label, "w": 0., "err2": 0., "n": 0})
                c["n"] += val[0]
                c["w"] += val[1]
                c["err2"] += val[2] ** 2
    return data


RUN_OF_YEAR = {"16": "Run2", "17": "Run2", "18": "Run2", "22": "Run3", "23": "Run3", "24": "Run3", "25": "Run3",
               "26": "Run3"}
RUN_ENERGY = OrderedDict([("Run2", "13"), ("Run3", "13.6")])     # as llpresults.py / LLPStandardPlots


def lumi_label(points):
    """The header of llpresults.py and LLPStandardPlots, in ROOT notation: '138 fb^{-1} (13 TeV)', '307 fb^{-1}
    (13.6 TeV)', or '138 fb^{-1} (13 TeV) + 307 fb^{-1} (13.6 TeV)' for both runs.  Each run's luminosity is the
    sum of lumi_fb over its year keys in the .signorm.json sidecar (the same for every ctau: the first point that
    has one is used).  None without sidecars or with a year key this script does not know."""
    for pt in points.values():
        terms = (pt["norm"] or {}).get("terms")
        if not terms:
            continue
        per_run, seen = OrderedDict(), set()
        for t in terms:
            year = t.get("key", "").rsplit("_", 1)[-1]
            if year not in RUN_OF_YEAR or t.get("lumi_fb") is None:
                return None
            if t["key"] in seen:
                continue
            seen.add(t["key"])
            run = RUN_OF_YEAR[year]
            per_run[run] = per_run.get(run, 0.) + t["lumi_fb"]
        return " + ".join("%d fb^{-1} (%s TeV)" % (int(round(per_run[r])), RUN_ENERGY[r])
                          for r in RUN_ENERGY if r in per_run)
    return None


def summarize(points):
    """Per ctau: shares, efficiencies and the raw-count check.  Returns (ordered channels {key: label}, rows)."""
    chans = OrderedDict()
    for ctau in sorted(points):
        for key, c in points[ctau]["chans"].items():
            chans.setdefault(key, c["label"])
    rows = []
    for ctau in sorted(points):
        pt = points[ctau]
        norm = pt["norm"] or {}
        produced = norm.get("produced")
        tot_w = sum(c["w"] for c in pt["chans"].values())
        tot_err = math.sqrt(sum(c["err2"] for c in pt["chans"].values()))
        tot_n = sum(c["n"] for c in pt["chans"].values())
        row = OrderedDict([("ctau", ctau), ("file", pt["file"]),
                           ("generated", None if not norm else not norm.get("lifetime_reweighted")),
                           ("source_method", norm.get("source_method", "single")),
                           ("source_ctau", norm.get("source_ctau")), ("produced", produced),
                           ("sr_yield", tot_w), ("channels", OrderedDict())])
        for key in chans:
            c = pt["chans"].get(key, {"w": 0., "err2": 0., "n": 0})
            ch = OrderedDict([("label", chans[key]), ("yield", c["w"]), ("yield_err", math.sqrt(c["err2"])),
                              ("raw_count", c["n"]), ("n_eff", n_eff(c["w"], c["err2"])),
                              ("share", c["w"] / tot_w if tot_w > 0 else 0.)])
            if produced:
                ch["eff"], ch["eff_err"] = c["w"] / produced, math.sqrt(c["err2"]) / produced
                ch["below_floor"] = ch["eff"] < EFF_FLOOR
            row["channels"][key] = ch
        row["n_eff"] = n_eff(tot_w, tot_err ** 2)
        if produced:
            row["eff_total"], row["eff_total_err"] = tot_w / produced, tot_err / produced
            row["below_floor"] = row["eff_total"] < EFF_FLOOR
            ntot = norm.get("nTotEvts")
            # a generated point without BR reweighting has one weight per sample: raw count / nTotEvts must agree
            if row["generated"] and not norm.get("br_reweighted") and ntot:
                raw = tot_n / ntot
                row["raw_check"] = OrderedDict([("raw_eff", raw), ("ok", raw > 0 and abs(row["eff_total"] / raw - 1)
                                                                       <= RAW_CHECK_TOL or (raw == 0 and tot_w == 0))])
        rows.append(row)
    return chans, rows


def mass_label(mode, masses):
    parent = r"\tilde{q}" if mode.startswith("sqsq") else r"\tilde{g}"
    return (r"$m_{%s}=$%d GeV, $m_{\chi^0_2}=$%d GeV, $m_{\chi^0_1}=$%d GeV" % ((parent,) + masses))


def plot_series(chans, rows, kind):
    """What draw() and write_root() plot: [(key, label, ys, errs, lows)], key None for 'All SRs' (eff only).
    ys holds None for a point not drawn: an efficiency below EFF_FLOOR, or (share) a ctau whose total efficiency
    is below it, where the breakdown of a ~zero yield means nothing.  lows: fewer than LOW_NEFF effective events."""
    out = []
    for key, label in chans.items():
        chs = [r["channels"][key] for r in rows]
        if kind == "eff":
            ys = [c["eff"] if c["eff"] >= EFF_FLOOR else None for c in chs]
            errs = [c["eff_err"] for c in chs]
        else:
            ys = [None if r.get("below_floor") else c["share"] for r, c in zip(rows, chs)]
            errs = None
        out.append((key, label, ys, errs, [low_stat(c["n_eff"]) for c in chs]))
    if kind == "eff":
        out.append((None, "All SRs", [r["eff_total"] if r["eff_total"] >= EFF_FLOOR else None for r in rows],
                    [r["eff_total_err"] for r in rows], [low_stat(r["n_eff"]) for r in rows]))
    return out


def empty_ctaus(rows):
    """'0.1, 1' for the ctau points whose total SR efficiency is below EFF_FLOOR (nothing drawn there), or ''."""
    return ", ".join(ctau_label(r["ctau"]) for r in rows if r.get("below_floor"))


def log_range(values):
    """Whole decades around the drawn efficiencies: the legend is outside the frame, so no headroom is needed."""
    lo, hi = min(values), max(values)
    return 10 ** math.floor(math.log10(lo / 1.5)), 10 ** math.ceil(math.log10(hi * 1.5))


def header(fig, ax, lumi):
    """'CMS Simulation Preliminary' left and the luminosity (llpresults.py notation) right over the frame.  Both
    start a little smaller than the mplhep defaults and shrink together until they do not overlap."""
    size = 1.0
    while True:
        cms = ax.text(0., 1.012, "CMS", fontsize=24 * size, fontweight="bold", ha="left", va="baseline",
                      transform=ax.transAxes)
        sim = ax.annotate("Simulation Preliminary", xy=(1, 0), xycoords=cms, xytext=(6 * size, 0),
                          textcoords="offset points", fontsize=18 * size, fontstyle="italic", ha="left",
                          va="bottom")
        texts = [cms, sim]
        if lumi:
            texts.append(ax.text(1., 1.012, lumi.replace("fb^{-1}", r"fb$^{-1}$"), fontsize=17 * size, ha="right",
                                 va="baseline", transform=ax.transAxes))
        if not lumi or size < 0.6:
            return
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        gap = texts[2].get_window_extent(r).x0 - sim.get_window_extent(r).x1
        if gap > 10:            # pixels
            return
        for t in texts:
            t.remove()
        size *= 0.95


def draw(chans, rows, mode, masses, kind, out_path, extra_text=None, lumi=None):
    """kind 'eff' (log y, error bars, total) or 'share' (the original plot).  The legend and the mass point
    sit to the right of the frame, so the y range follows the data.  lumi: the header in ROOT notation
    (lumi_label), right-aligned over the frame; the CMS label is made smaller to leave it room."""
    hep.style.use("CMS")
    fig, ax = plt.subplots(figsize=(14, 8))
    fig.subplots_adjust(left=0.09, right=0.62)
    header(fig, ax, lumi)
    x = np.array([r["ctau"] for r in rows])
    gen = [r["generated"] for r in rows]
    fallback = iter(FALLBACK_COLORS * 3)
    drawn, any_low = [], False

    for key, label, ys, errs, lows in plot_series(chans, rows, kind):
        color = "black" if key is None else (COLORS.get(key) or next(fallback))
        style = "dashed" if key is None else "solid"
        y = np.array([np.nan if v is None else v for v in ys], dtype=float)
        if errs is not None:
            e = np.array([np.nan if v is None else ev for v, ev in zip(ys, errs)], dtype=float)
            ax.errorbar(x, y, yerr=e, color=color, linestyle=style, marker="", label=label, capsize=0)
        else:
            ax.plot(x, y, color=color, linestyle=style, label=label)
        for xi, yi, g, lo in zip(x, ys, gen, lows):
            if yi is None:
                continue
            if lo:          # few effective MC events: x, whatever the sample
                ax.plot([xi], [yi], marker="x", color=color, markersize=10, markeredgewidth=2, linestyle="none")
                any_low = True
            else:           # filled = generated sample (or unknown), open = reweighted
                ax.plot([xi], [yi], marker="o", color=color, markerfacecolor="white" if g is False else color,
                        linestyle="none")
            drawn.append(yi)

    handles, labels = ax.get_legend_handles_labels()
    if len({g is False for g in gen}) == 2:      # both kinds drawn: say which is which
        handles += [Line2D([], [], marker="o", color="black", linestyle="none"),
                    Line2D([], [], marker="o", color="black", markerfacecolor="white", linestyle="none")]
        labels += ["generated sample", "reweighted"]
    if any_low:
        handles.append(Line2D([], [], marker="x", color="black", markersize=10, markeredgewidth=2,
                              linestyle="none"))
        labels.append(r"$N_{\mathrm{eff}} < %g$ MC events" % LOW_NEFF)

    ax.set_xlabel(r"$c\tau$ (cm)")
    ax.set_xscale("log")
    ax.set_xlim(x.min() / 1.5, x.max() * 1.5)     # every ctau of the scan, drawn or not
    if kind == "eff":
        ax.set_ylabel(r"efficiency $\times$ acceptance")
        positive = [v for v in drawn if v > 0]
        if positive:
            ax.set_yscale("log")
            ax.set_ylim(*log_range(positive))
    else:
        ax.set_ylabel("fraction of SR signal yield")
        ax.set_ylim(-0.05, 1.05)
    # x-y grid at the major ticks (decades on the log axes), under the curves
    ax.set_axisbelow(True)
    ax.grid(True, which="major", axis="both", color="0.8", linestyle=":", linewidth=1)
    leg = ax.legend(handles, labels, ncol=1, fontsize=15, loc="upper left", bbox_to_anchor=(1.02, 1.0),
                    frameon=False, borderaxespad=0.)

    # the mass point (and what is drawn) under the legend
    fig.canvas.draw()
    bbox = leg.get_window_extent()
    tx, ty = ax.transAxes.inverted().transform((bbox.x0, bbox.y0))
    lines = mass_label(mode, masses).split(", ")
    lines.append("Signal efficiency, SR channels" if kind == "eff" else "SR Breakdown")
    if kind == "eff":
        lines.append(r"not drawn: eff $< 10^{%d}$" % round(math.log10(EFF_FLOOR)))
    gone = empty_ctaus(rows)
    if gone:
        lines.append(r"all SRs $< 10^{%d}$ at $c\tau$ = %s cm" % (round(math.log10(EFF_FLOOR)), gone))
    if extra_text:
        lines.append(extra_text)
    ax.text(tx + 0.01, ty - 0.04, "\n".join(lines), fontsize=15, va="top", linespacing=1.4,
            transform=ax.transAxes)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print("saved to", out_path)


def root_mass_label(mode, masses):
    parent = "#tilde{q}" if mode.startswith("sqsq") else "#tilde{g}"
    return ("m_{%s} = %d GeV, m_{#tilde{#chi}^{0}_{2}} = %d GeV, m_{#tilde{#chi}^{0}_{1}} = %d GeV"
            % ((parent,) + masses))


def write_root(chans, rows, mode, masses, out_path, extra_text=None, lumi=None):
    """The same plots as ROOT canvases (c_eff, c_share) plus every graph on its own (g_eff_<channel>,
    g_eff_total, g_share_<channel>), in out_path.  Needs PyROOT; without it a warning, and the PDFs are kept.
    Returns True when the file was written."""
    try:
        import ROOT
    except Exception as e:      # ImportError, or a broken ROOT install
        print("WARNING: no PyROOT (%s): %s not written; the PDFs and the .json are" % (e, out_path),
              file=sys.stderr)
        return False
    from matplotlib.colors import to_hex
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptTitle(0)
    ROOT.TH1.AddDirectory(False)
    keep = []                   # PyROOT must not delete what the canvases still draw
    x = [r["ctau"] for r in rows]
    gen = [r["generated"] for r in rows]
    has_eff = bool(rows) and all("eff_total" in r for r in rows)

    # colours: the nearest of ROOT's colour-wheel colours (kRed+2, kViolet-1, ...), which every ROOT session
    # defines.  A colour made with TColor::GetColor gets an index of its own that the canvas does not store, so
    # the file read back elsewhere would draw it black.
    wheel = {}
    for base in (ROOT.kGray, ROOT.kRed, ROOT.kPink, ROOT.kMagenta, ROOT.kViolet, ROOT.kBlue, ROOT.kAzure, ROOT.kCyan,
                 ROOT.kTeal, ROOT.kGreen, ROOT.kSpring, ROOT.kYellow, ROOT.kOrange):
        for off in range(-10, 5):
            col = ROOT.gROOT.GetColor(base + off)
            if col:
                wheel[base + off] = (col.GetRed(), col.GetGreen(), col.GetBlue())

    def color_of(key, fallback):
        h = to_hex(COLORS.get(key) or next(fallback))
        rgb = tuple(int(h[i:i + 2], 16) / 255. for i in (1, 3, 5))
        return min(wheel, key=lambda i: sum((a - b) ** 2 for a, b in zip(wheel[i], rgb)))

    def graph(name, ys, errs=None):
        """The drawn points (not None) of one series.  Built empty and resized: TGraph(0) would pick the
        TGraph(const TH1*) constructor with a null pointer, and crash."""
        pts = [(xi, yi, ei) for xi, yi, ei in zip(x, ys, errs or [0.] * len(ys)) if yi is not None]
        g = ROOT.TGraphErrors()
        g.Set(len(pts))
        for i, (xi, yi, ei) in enumerate(pts):
            g.SetPoint(i, xi, yi)
            g.SetPointError(i, 0., ei)
        g.SetName(name)
        keep.append(g)
        return g

    def markers(name, ys, col, which, lows):
        """One marker class of a series: 'generated' (filled), 'reweighted' (open) or 'lowstat' (x)."""
        def cls(g, lo):
            return "lowstat" if lo else ("reweighted" if g is False else "generated")
        pts = [(xi, yi) for xi, yi, g, lo in zip(x, ys, gen, lows) if yi is not None and cls(g, lo) == which]
        if not pts:
            return None
        g = ROOT.TGraph()
        g.Set(len(pts))
        for i, (xi, yi) in enumerate(pts):
            g.SetPoint(i, xi, yi)
        g.SetName(name + "_" + which)
        g.SetMarkerStyle({"generated": 20, "reweighted": 24, "lowstat": 5}[which])
        g.SetMarkerColor(col)
        g.SetMarkerSize(1.3 if which == "lowstat" else 1.1)
        keep.append(g)
        return g

    def canvas(kind):
        log_y = kind == "eff"
        c = ROOT.TCanvas("c_" + kind, "lifetimeEff %s" % kind, 1150, 700)
        c.SetLeftMargin(0.10)
        c.SetRightMargin(0.36)
        c.SetLogx()
        c.SetLogy(log_y)
        c.SetGridx()
        c.SetGridy()
        mg = ROOT.TMultiGraph("mg_" + kind, "")
        keep.append(mg)
        leg = ROOT.TLegend(0.655, 0.50, 0.99, 0.90)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.SetTextSize(0.030)
        keep.append(leg)
        fallback = iter(FALLBACK_COLORS * 3)
        drawn, any_low, graphs = [], False, []
        for key, label, ys, errs, lows in plot_series(chans, rows, kind):
            col = ROOT.kBlack if key is None else color_of(key, fallback)
            name = ("g_%s_" % kind) + ("total" if key is None else key)
            g = graph(name, ys, errs)
            g.SetLineColor(col)
            g.SetLineStyle(2 if key is None else 1)
            g.SetLineWidth(2)
            g.SetMarkerColor(col)
            g.SetTitle(label)
            if g.GetN():
                mg.Add(g, "L")
            for which in ("generated", "reweighted", "lowstat"):
                m = markers(name, ys, col, which, lows)
                if m is not None:
                    mg.Add(m, "P")
                    any_low = any_low or which == "lowstat"
            leg.AddEntry(g, label, "l")
            drawn.extend(v for v in ys if v is not None)
            graphs.append(g)
        extra = []
        if len({g is False for g in gen}) == 2:
            extra += [(20, "generated sample"), (24, "reweighted")]
        if any_low:
            extra.append((5, "N_{eff} < %g MC events" % LOW_NEFF))
        for style, text in extra:
            d = ROOT.TGraph()
            d.SetMarkerStyle(style)
            d.SetMarkerColor(ROOT.kBlack)
            keep.append(d)
            leg.AddEntry(d, text, "p")
        mg.Draw("A")
        mg.GetXaxis().SetTitle("c#tau [cm]")
        mg.GetXaxis().SetLimits(min(x) / 1.5, max(x) * 1.5)
        mg.GetYaxis().SetTitle("efficiency #times acceptance" if kind == "eff" else "fraction of SR signal yield")
        mg.GetYaxis().SetTitleOffset(1.2)
        positive = [v for v in drawn if v > 0]
        if log_y and positive:
            lo, hi = log_range(positive)
            mg.SetMinimum(lo)
            mg.SetMaximum(hi)
        elif not log_y:
            mg.SetMinimum(-0.05)
            mg.SetMaximum(1.05)
        leg.Draw()
        tex = ROOT.TLatex()
        tex.SetNDC()
        keep.append(tex)
        tex.SetTextFont(42)     # the style's default is bold (62)
        tex.SetTextSize(0.036)
        tex.DrawLatex(0.10, 0.915, "#font[61]{CMS} #font[52]{#scale[0.85]{Simulation Preliminary}}")
        if lumi:
            tex.SetTextSize(0.028)
            tex.SetTextAlign(31)
            tex.DrawLatex(0.64, 0.915, lumi)
        tex.SetTextAlign(11)
        tex.SetTextSize(0.030)
        lines = root_mass_label(mode, masses).split(", ")
        lines.append("Signal efficiency, SR channels" if kind == "eff" else "SR Breakdown")
        if kind == "eff":
            lines.append("not drawn: eff < 10^{%d}" % round(math.log10(EFF_FLOOR)))
        gone = empty_ctaus(rows)
        if gone:
            lines.append("all SRs < 10^{%d} at c#tau = %s cm" % (round(math.log10(EFF_FLOOR)), gone))
        if extra_text:
            lines.append(extra_text)
        for i, line in enumerate(lines):
            tex.DrawLatex(0.665, 0.45 - 0.045 * i, line)
        c.Update()
        return c, graphs

    f = ROOT.TFile.Open(out_path, "RECREATE")
    if not f or f.IsZombie():
        print("WARNING: cannot write %s" % out_path, file=sys.stderr)
        return False
    for kind in (["eff"] if has_eff else []) + ["share"]:
        c, graphs = canvas(kind)
        f.cd()
        c.Write()
        for g in graphs:
            g.Write()
        c.Close()
    f.Close()
    print("saved to", out_path)
    return True


def legacy_inputs(masses):
    """The JSONs this script read before --json existed (relative to the working directory, as then)."""
    jsonname = ("../json/LittleGuy_Compressed_FullRegions" if is_compressed(masses)
                else "../json/BigGuy_NonCompressed_FullRegions")
    return glob.glob("%s_Ctau*_Z50G50.json" % jsonname) + ["%s_Z50G50.json" % jsonname]


def build_parser():
    p = argparse.ArgumentParser(description="Signal efficiency vs ctau per SR channel, from BFI JSON(s).",
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("--json", nargs="+", default=None, metavar="JSON",
                   help="BFI JSON(s): a ctau scan's files and/or one with several generated lifetimes "
                        "(*.signorm.json sidecars among them are skipped)")
    p.add_argument("-m", "--mass-point", nargs=3, type=int, action="append", metavar=("mGl", "mN2", "mN1"),
                   help="only this mass point; repeatable (default: every mass point in the inputs)")
    p.add_argument("--mGl", help="(old form) parent sparticle mass, with --mN2 and --mN1")
    p.add_argument("--mN2", help="(old form) N2 mass")
    p.add_argument("--mN1", help="(old form) N1 mass")
    p.add_argument("-s", "--signal", default=None, choices=SIGNAL_MODES, help="only this signal process")
    p.add_argument("-o", "--outdir", default=".", help="where the plots and the numbers go (default: .)")
    p.add_argument("-e", "--extra", default=None, help="extra label in the output file names")
    p.add_argument("--text", default=None, help="extra text on the plots")
    p.add_argument("--lumi-label", default=None,
                   help="header over the frame, ROOT notation (default: from the .signorm.json sidecars, as "
                        "llpresults.py: '138 fb^{-1} (13 TeV) + 307 fb^{-1} (13.6 TeV)'); '' for none")
    p.add_argument("--no-root", action="store_true",
                   help="do not write the .root file with the canvases (written by default when PyROOT imports)")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    masses_wanted = [tuple(m) for m in args.mass_point or []]
    old = [args.mGl, args.mN2, args.mN1]
    if any(old):
        if not all(old):
            sys.exit("ERROR: give --mGl, --mN2 and --mN1 together")
        masses_wanted.append(tuple(int(float(v)) for v in old))
    paths = args.json
    if not paths:
        if len(masses_wanted) != 1:
            sys.exit("ERROR: give --json, or one mass point (--mGl/--mN2/--mN1) to read the default ../json files")
        paths = legacy_inputs(masses_wanted[0])
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        sys.exit("ERROR: no such file: %s" % ", ".join(missing))

    data = load_points(paths, masses_wanted or None, args.signal)
    if not data:
        sys.exit("ERROR: no signal process%s in the SR bins of %d file(s)"
                 % (" for the requested mass point(s)" if masses_wanted else "", len(paths)))
    os.makedirs(args.outdir, exist_ok=True)
    mismatch = False
    for (mode, masses), points in data.items():
        base = os.path.join(args.outdir, "lifetimeEff_%s_mGl-%d_mN2-%d_mN1-%d%s"
                            % ((mode,) + masses + ("_" + args.extra if args.extra else "",)))
        chans, rows = summarize(points)
        lumi = lumi_label(points) if args.lumi_label is None else args.lumi_label
        print("\n%s %d/%d/%d: %d ctau point(s)" % ((mode,) + masses + (len(rows),)))
        for r in rows:
            kind = {None: "?", True: "generated", False: "reweighted"}[r["generated"]]
            line = "  ctau %-6s %-10s" % (ctau_label(r["ctau"]), kind)
            if "eff_total" in r:
                line += "  eff(all SRs) = %.4g +- %.2g" % (r["eff_total"], r["eff_total_err"])
            chk = r.get("raw_check")
            if chk:
                line += "  raw count/nTotEvts = %.4g %s" % (chk["raw_eff"], "ok" if chk["ok"] else "MISMATCH")
                mismatch = mismatch or not chk["ok"]
            print(line)
        draw(chans, rows, mode, masses, "share", base + "_share.pdf", args.text, lumi)
        if rows and all("eff_total" in r for r in rows):
            draw(chans, rows, mode, masses, "eff", base + "_eff.pdf", args.text, lumi)
        else:
            print("  no efficiency plot: the events produced are unknown for some ctau point(s) (missing "
                  "%s or cross section)" % NORM_SUFFIX)
        with open(base + "_eff.json", "w") as f:
            json.dump(OrderedDict([("signal", mode), ("masses", list(masses)), ("points", rows)]), f, indent=2)
        print("saved to", base + "_eff.json")
        # last: a broken ROOT install can abort the process in `import ROOT`, which no except catches
        if not args.no_root:
            write_root(chans, rows, mode, masses, base + ".root", args.text, lumi)
    if mismatch:      # a warning, not a failure: the plots are made either way
        print("\nWARNING: for a generated point the weighted efficiency differs from raw count / nTotEvts by more "
              "than %g%%.  Possible causes: events with none of Evt_isZZ/GZ/GG (weight 0 in BFI, but counted), "
              "weights that are not one per sample (e.g. year keys with different files), or a wrong "
              "sCrossSection/nTotEvts in the sample" % (100 * RAW_CHECK_TOL), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
