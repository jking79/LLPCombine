#!/usr/bin/env python3
"""Scan the adjAmp BigGuy Ch14 control anchor in collision data.

Only 0.15 <= Rs < 0.30 enters the scans. All three use the compressed overlap
veto and the timing scan's conservative veto for the hadronic-SV-only SR.
Writes cumulative counts and exact first-event thresholds under results_private.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import ROOT as root
import numpy as np

from makeLateTimeInputList import config_samples, load_catalog

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config_master/adjamp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml"
TRIGGERS = ["Trigger_PFMET120_PFMHT120_IDTight", "Trigger_PFMET120_PFMHT120_IDTight_PFHT60",
            "Trigger_PFMETNoMu120_PFMHTNoMu120_IDTight", "Trigger_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60"]
SV_FLAGS = ["passNHadGe1SelectionLowDxySigValCR", "passNHadGe1SelectionMidDxySigValSR",
            "passNHadGe1SelectionHighDxySigSR"]
TIME_CUTS = [2.5, 2, 1.75, 1.5, 1.25, 1, .75, .5, .25, 0, -.5, -1, -1.5, -2, -2.5]
SV_CUTS = [800, 700, 600, 500, 450, 400, 350, 300, 250, 200, 175, 150, 125, 100, 75, 50, 25, 0]


def configured_data():
    catalog = load_catalog(ROOT / "src/SampleTool.cpp")
    files = {}
    for kind, key in config_samples(CONFIG):
        if kind != "data":
            continue
        if not re.fullmatch(r"MET\d{2}", key) or not catalog.get(key):
            raise ValueError(f"Unrecognized or empty data sample: {key}")
        files[2000 + int(key[3:])] = catalog[key]
    paths = [p for group in files.values() for p in group]
    if not paths or len(set(paths)) != len(paths):
        raise ValueError("Missing or duplicate configured data files")
    return files


def declare_anchor_functions():
    if not root.gInterpreter.Declare(r"""
        #include <algorithm>
        #include <cmath>
        #include <limits>
        #include <stdexcept>
        namespace ch14_scan {
        template<class Times>
        bool original_nonprompt(const Times& times) {
            return std::any_of(times.begin(), times.end(),
                               [](auto x){ return x < -2.5 || x >= 2.5; });
        }

        template<class Sigs, class IDs>
        double sv_peak(const Sigs& sigs, const IDs& ids, bool low, bool medium, bool high) {
            if (sigs.size() != ids.size()) throw std::runtime_error("Misaligned hadronic SV branches");
            double peak = -std::numeric_limits<double>::infinity();
            bool found = false;
            for (size_t i = 0; i < sigs.size(); ++i) {
                if (ids[i] != 1) continue;
                if (!std::isfinite(sigs[i])) throw std::runtime_error("Nonfinite hadronic SV significance");
                found = true;
                peak = std::max(peak, double(sigs[i]));
            }
            if (low != (found && peak < 200) || medium != (peak >= 200 && peak < 800)
                || high != (peak >= 800)) throw std::runtime_error("SV significance disagrees with stored flags");
            return peak;
        }

        template<class Times, class Iso, class Halo>
        double timing_peak(const Times& times, const Iso& iso, const Halo& bh, bool original_late) {
            if (times.size() != iso.size() || times.size() != bh.size())
                throw std::runtime_error("Misaligned photon branches");
            double peak = -std::numeric_limits<double>::infinity();
            // With the original photon ordering, the first early candidate blocks later candidates.
            for (size_t i = 0; i < times.size(); ++i) {
                if (!(iso[i] >= 0.91f && bh[i] <= 0.18523645f)) continue;
                if (times[i] < -2.5) break;
                peak = std::max(peak, double(times[i]));
            }
            if ((peak >= 2.5) != original_late)
                throw std::runtime_error("Timing reconstruction disagrees with the stored 2.5 flag");
            if (peak >= -2.5 && !std::isfinite(peak)) throw std::runtime_error("Nonfinite photon timing");
            return peak;
        }
        }
    """):
        raise RuntimeError("ROOT could not compile the Ch14 selection functions")


def read_anchor(path):
    """Read a local skim or root:// URL using ROOT's native file reader."""
    source = root.TFile.Open(path, "READ")
    if not source or source.IsZombie():
        raise OSError(f"ROOT could not open {path}")
    try:
        tree = source.Get("kuSkimTree")
        if not tree or not tree.InheritsFrom("TTree"):
            raise ValueError("Missing kuSkimTree")
        entries = int(tree.GetEntries())
        if entries == 0:
            return entries, np.empty((0, 3))
        frame = root.RDataFrame(tree)
        frame = frame.Filter("!rjr_Rs.empty() && rjr_Rs[0] >= 0.15f && rjr_Rs[0] < 0.30f")
        frame = frame.Filter("!rjr_Ms.empty() && rjr_Ms[0] >= 0 && std::isfinite(rjr_Ms[0])")
        frame = frame.Filter("!rjrPTS.empty() && rjrPTS[0] >= 0 && rjrPTS[0] < 200")
        frame = frame.Filter("selCMet > 150 && Flag_MetFilters == 1 && Flag_hemVeto == 0 && SV_nLeptonic == 0")
        frame = frame.Filter(" || ".join(name + " == 1" for name in TRIGGERS))
        frame = frame.Filter("!(rjrIsr_PtIsr > 300 && rjrIsr_nSVisObjects > 0 && rjrIsr_RIsr >= 0.6f)")
        frame = frame.Filter(f"!({SV_FLAGS[2]} && rjr_Ms[0] >= 2600 && !ch14_scan::original_nonprompt(baseLinePhoton_WTimeSig))")
        frame = frame.Define("anchor_mass", "double(rjr_Ms[0])")
        frame = frame.Define("anchor_sv", "ch14_scan::sv_peak(HadronicSV_dxySig, HadronicSV_passHadronicID, "
                             + ", ".join(SV_FLAGS) + ")")
        frame = frame.Define("anchor_timing", "ch14_scan::timing_peak(baseLinePhoton_WTimeSig, "
                             "baseLinePhoton_isoANNScore, baseLinePhoton_beamHaloCNNScore, passNPhoGe1SelectionLateSignal)")
        columns = ["anchor_mass", "anchor_timing", "anchor_sv"]
        data = frame.Filter("std::isfinite(anchor_sv) && anchor_timing >= -2.5").AsNumpy(columns)
        return entries, np.column_stack([data[name] for name in columns])
    finally:
        source.Close()


def summarize(group, values, counts, crossings):
    m, t, s = values.T
    def scan(axis, grid, fixed, mass_cut, time_cut, sv_cut):
        x = {"mass": m, "timing": t, "sv": s}[axis]
        # Include the nominal threshold even when a qualifying event lies above the scan start.
        passed = fixed & (x >= min(grid))
        if axis != "sv":
            passed &= s >= 800
        peak = float(np.max(x[passed])) if np.any(passed) else None
        start = min(peak, max(grid)) if peak is not None else None
        crossings.append([group, axis, mass_cut, time_cut, sv_cut, peak, start])
        for cut in sorted(set(grid) | ({start} if start is not None else set()), reverse=True):
            selected = fixed & (x >= cut)
            if axis == "sv":
                low, medium, high = "", "", int(selected.sum())
            else:
                low = int(np.count_nonzero(selected & (s < 200)))
                medium = int(np.count_nonzero(selected & (s >= 200) & (s < 800)))
                high = int(np.count_nonzero(selected & (s >= 800)))
            counts.append([group, axis, cut if axis == "mass" else mass_cut,
                           cut if axis == "timing" else time_cut, cut if axis == "sv" else sv_cut,
                           low, medium, high, int(fixed.sum()) - high if axis == "sv" else low + medium])
    scan("mass", range(0, 2001, 100), t >= 2, "", 2, 800)
    for mass_cut in [2000, 1800, 0]:
        scan("timing", TIME_CUTS, m >= mass_cut, mass_cut, "", 800)
        scan("sv", SV_CUTS, (m >= mass_cut) & (t >= 2), mass_cut, 2, "")


def joint_scan(group, values, counts, thresholds):
    """Count joint selections and find the tightest SV cut up to 800 for each yield goal."""
    mass, timing, sv = values.T
    late = timing >= 2
    for mass_cut in range(2000, -1, -50):
        selected = np.sort(sv[late & (mass >= mass_cut)])
        for sv_cut in range(800, -1, -25):
            count = len(selected) - selected.searchsorted(sv_cut, side="left")
            counts.append([group, mass_cut, 2, sv_cut, count])
        for goal in (1, 3, 5, 10):
            threshold = min(800., selected[-goal]) if len(selected) >= goal else None
            if threshold is None or threshold < 0:
                thresholds.append([group, mass_cut, 2, goal, None, None])
            else:
                count = len(selected) - selected.searchsorted(threshold, side="left")
                thresholds.append([group, mass_cut, 2, goal, threshold, count])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--years", type=int, nargs="+", help="select configured years (default: all)")
    parser.add_argument("--local-dir", type=Path, help="read the configured basenames from this directory")
    parser.add_argument("--output-dir", type=Path, help="default: results_private/ch14_anchor_scan_YEARSET")
    parser.add_argument("--joint-ms-sv", action="store_true",
                        help="scan mass and SV thresholds together at fixed photon timing >= 2")
    args = parser.parse_args()
    files = configured_data()
    years = sorted(set(args.years or files))
    if not set(years) <= set(files):
        parser.error(f"Configured years: {sorted(files)}")
    declare_anchor_functions()
    by_year = defaultdict(list)
    inventory = []
    for year in years:
        for i, url in enumerate(files[year], 1):
            path = str(args.local_dir / Path(url).name) if args.local_dir else url
            print(f"{year} [{i}/{len(files[year])}] {path}", flush=True)
            try:
                entries, values = read_anchor(path)
                by_year[year].append(values)
                inventory.append([year, path, entries])
            except Exception as exc:
                raise SystemExit(f"Scan failed on {path}: {exc}") from exc

    groups = {str(y): [y] for y in years}
    for run, members in [("Run2", [y for y in files if y <= 2018]),
                         ("Run3", [y for y in files if y >= 2022]), ("Combined", list(files))]:
        if members and set(members) <= set(years):
            groups[run] = members
    counts, crossings = [], []
    for group, members in groups.items():
        chunks = [chunk for year in members for chunk in by_year[year]]
        values = np.concatenate(chunks) if chunks else np.empty((0, 3))
        if args.joint_ms_sv:
            joint_scan(group, values, counts, crossings)
        else:
            summarize(group, values, counts, crossings)
    tag = "all_years" if set(years) == set(files) else "_".join(map(str, years))
    prefix = "ch14_anchor_joint_" if args.joint_ms_sv else "ch14_anchor_scan_"
    out = args.output_dir or ROOT / "results_private" / (prefix + tag)
    out.mkdir(parents=True, exist_ok=True)
    tables = [
        ("scan_counts", "group scan Ms_min_GeV timing_min sv_min low_lt200 medium_200_lt800 at_or_above_sv_min below_sv_min", counts),
        ("first_event", "group scan fixed_Ms_min_GeV fixed_timing_min fixed_sv_min largest_qualifying_value first_cut_in_scan", crossings),
    ]
    if args.joint_ms_sv:
        tables = [
            ("joint_counts", "group Ms_min_GeV timing_min sv_min anchor_events", counts),
            ("joint_thresholds", "group Ms_min_GeV timing_min requested_events tightest_sv_min anchor_events", crossings),
        ]
    tables.append(("input_files", "year path tree_entries", inventory))
    for name, columns, rows in tables:
        with (out / (name + ".csv")).open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(columns.split())
            writer.writerows(rows)
    if args.joint_ms_sv:
        print(f"Joint counts and threshold tables: {out}")
        return
    for group, axis, mass, timing, sv, low, medium, high, below in counts:
        if axis == "mass" and mass == 2000:
            print(f"{group:8} nominal anchor: {high} high, {medium} medium, {low} low")
    for group, axis, mass, timing, sv, peak, start in crossings:
        if axis == "mass" or mass == 2000:
            print(f"{group:8} {axis:7} first cut: {start if start is not None else 'none'}")
    print(f"Results: {out}")


if __name__ == "__main__":
    main()
