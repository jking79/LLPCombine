#!/usr/bin/env python3
"""Write per-file and aggregate reports validating late-time sidecar files.

For the reference check, generate sidecars with --late-cut 2.5 and
--include-diagnostics. This compares their recomputed counts, region flags,
and saved candidate time/phi values with the original skim branches.
"""

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import uproot

from mixed_selections import MIX_PHOTON, MIX_PHOTON_INPUTS, SV_FLAGS, array_flags, inputs
from late_time_sidecar import (BOOL_OUTPUTS, COMPARE_BRANCHES, COUNT_OUTPUTS,
                               TIME_OUTPUTS, TREE_NAME, cut_prefix, open_uproot)


def active_sources(sample_tool):
    """Check the manifest against the active analysis sample keys, including new SMS files."""
    import bfi
    import yaml

    catalog = bfi.load_sample_catalog(str(sample_tool))
    configs = sorted((Path(__file__).resolve().parents[1] / "config_adjAmp").glob("*_AnalysisConfig.yaml"))
    if len(configs) != 4:
        raise ValueError("Expected all four adjAmp analysis configs")
    sources = {}
    for path in configs:
        samples = yaml.safe_load(path.read_text())["samples"]
        for kind in ("data", "signals"):
            for key in samples[kind]:
                if not catalog.get(key):
                    raise ValueError("Missing active sample " + key)
                for source in catalog[key]:
                    if sources.setdefault(source, kind) != kind:
                        raise ValueError("Input belongs to both data and signals: " + source)
    return sources


def audit_sv(source, step_size, data=False):
    """Compare the mixed flags with independent object-level reference masks.
    Report disagreements and overlaps only, without recording SR populations.
    """
    import awkward as ak
    flags = set(SV_FLAGS)
    branches = inputs(flags | {MIX_PHOTON})
    if data:
        branches.update(["rjrIsr_PtIsr", "rjrIsr_nSVisObjects", "rjrIsr_RIsr",
                         "selCMet", "Flag_MetFilters", "Flag_hemVeto", "rjrPTS"])
        triggers = ["Trigger_PFMET120_PFMHT120_IDTight", "Trigger_PFMET120_PFMHT120_IDTight_PFHT60",
                    "Trigger_PFMETNoMu120_PFMHTNoMu120_IDTight", "Trigger_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60"]
        branches.update(triggers)
    anchor_counts = {name: [0, 0] for name in ("MixDel_AnchorCR00", "MixDel_CR00")} if data else {}
    branches.update(["passNHadGe1SelectionLowDxySigValCR", "passNHadGe1SelectionMidDxySigValSR",
                     "passNSVGe1SelectionLowDxySigValCR", "passNSVGe1SelectionMidDxySigValSR"])
    missing = branches - set(source.keys())
    if missing:
        raise ValueError("Missing SV audit inputs: " + ", ".join(sorted(missing)))
    counts = {key: 0 for key in flags}
    for key in ("Ch13_Ch14_overlap", "MixDel_overlap", "Ch14_validation_overlap", "MixDel_validation_overlap"):
        counts[key] = 0
    checked = 0
    for block in source.iterate(sorted(branches), step_size=step_size, library="ak", how=dict):
        values = {key: ak.to_numpy(val) if val.ndim == 1 else val for key, val in block.items()}
        actual = array_flags(values, flags | {MIX_PHOTON})
        if data:
            # Only the two unblinded 00 controls. Keep the RISR < 0.6 restriction
            # before applying the high-displacement selection.
            base = ((values["selCMet"] > 150) & (values["Flag_MetFilters"] == 1)
                    & (values["Flag_hemVeto"] == 0)
                    & ak.to_numpy(ak.fill_none(ak.firsts(block["rjrPTS"]) < 200, False))
                    & np.logical_or.reduce([values[t] == 1 for t in triggers])
                    & (values["rjrIsr_PtIsr"] > 300) & (values["rjrIsr_nSVisObjects"] > 0)
                    & actual[MIX_PHOTON] & (values["rjrIsr_RIsr"] < 0.6))
            below = values["rjrIsr_RIsr"] < 0.4
            for name, flag in (("MixDel_AnchorCR00", "passMixDelSVCR"), ("MixDel_CR00", "passMixDelSVSR")):
                selected = base & actual[flag]
                anchor_counts[name][0] += int(np.count_nonzero(selected & below))
                anchor_counts[name][1] += int(np.count_nonzero(selected & ~below))
        had = block["HadronicSV_passHadronicID"] == 1
        lep = (block["LeptonicSV_passElectronID"] == 1) | (block["LeptonicSV_passMuonID"] == 1)
        dh = block["HadronicSV_dxySig"]
        dl = block["LeptonicSV_dxySig"]
        had_only = ak.any(had, axis=1) & ~ak.any(lep, axis=1)
        high = ak.any(had & (dh >= 450), axis=1)
        had_mass = had & (block["HadronicSV_mass"] >= 15)
        lep_mass = lep & (block["LeptonicSV_mass"] >= 10)
        eligible = ak.any(had_mass, axis=1) | ak.any(lep_mass, axis=1)
        mixed_high = ak.any(had_mass & (dh >= 400), axis=1) | ak.any(lep_mass & (dl >= 500), axis=1)
        reference = {"passSVDelayedCR": had_only & ~high, "passSVDelayedSR": had_only & high,
                     "passMixDelSVCR": eligible & ~mixed_high, "passMixDelSVSR": mixed_high}
        for name, expected in reference.items():
            counts[name] += int(np.count_nonzero(actual[name] != ak.to_numpy(expected)))
        for label, flag, stem in (("Ch14", "passSVDelayed", "passNHadGe1Selection"),
                                  ("MixDel", "passMixDelSV", "passNSVGe1Selection")):
            low, high = actual[flag + "CR"], actual[flag + "SR"]
            counts["Ch13_Ch14_overlap" if label == "Ch14" else "MixDel_overlap"] += int(np.count_nonzero(low & high))
            vr_low = values[stem + "LowDxySigValCR"]
            vr_mid = values[stem + "MidDxySigValSR"] & ~high
            counts[label + "_validation_overlap"] += int(np.count_nonzero((vr_low & vr_mid) | ((vr_low | vr_mid) & high)))
        checked += len(dh)
    if checked != source.num_entries:
        raise ValueError("Incomplete SV audit")
    return counts, anchor_counts


def verify_pair(source_path, sidecar_path, late_cut, step_size, manifest_entries=None, audit=False, timeout=None, data=False):
    prefix = cut_prefix(late_cut)
    options = {"timeout": timeout} if timeout and str(source_path).startswith("root://") else {}
    with open_uproot(source_path, **options) as sf, uproot.open(sidecar_path) as cf:
        if TREE_NAME not in sf or TREE_NAME not in cf:
            raise ValueError("Both files must contain a %s tree" % TREE_NAME)
        source = sf[TREE_NAME]
        sidecar = cf[TREE_NAME]
        source_entries = int(source.num_entries)
        sidecar_entries = int(sidecar.num_entries)
        if source_entries != sidecar_entries:
            raise ValueError("entry-count mismatch: source=%d sidecar=%d" %
                             (source_entries, sidecar_entries))
        if manifest_entries is not None and manifest_entries != source_entries:
            raise ValueError("manifest entries=%s but source has %d: %s" %
                             (manifest_entries, source_entries, source_path))
        src_names = set(source.keys())
        side_names = set(sidecar.keys())
        expected_sidecar = COUNT_OUTPUTS + BOOL_OUTPUTS
        required_source = set(COUNT_OUTPUTS + BOOL_OUTPUTS) - {MIX_PHOTON}
        if late_cut == 2.5:
            required_source.update(MIX_PHOTON_INPUTS)
        absent_source = sorted(required_source - src_names)
        absent_sidecar = sorted(prefix + name for name in expected_sidecar
                                if prefix + name not in side_names)
        if absent_source:
            raise ValueError("source skim lacks comparison branches: " + ", ".join(absent_source))
        if absent_sidecar:
            raise ValueError("sidecar lacks expected branches: " + ", ".join(absent_sidecar))

        comparable = [name for name in COMPARE_BRANCHES
                      if name in src_names and prefix + name in side_names]
        if audit and any(prefix + name not in side_names for name in TIME_OUTPUTS):
            raise ValueError("Missing 2.5 candidate diagnostics in sidecar")
        source_fields = list(comparable)
        if late_cut == 2.5:
            source_fields.extend(name for name in MIX_PHOTON_INPUTS if name not in source_fields)
            comparable.append(MIX_PHOTON)
        side_fields = [prefix + "source_entry"] + [prefix + name for name in comparable]
        if prefix + "source_entry" not in side_names:
            raise ValueError("sidecar lacks entry-alignment branch %s" % (prefix + "source_entry"))
        mismatch_counts = {name: 0 for name in comparable}
        first_mismatches = {name: [] for name in comparable}
        max_abs_diff = {name: 0.0 for name in comparable if name in TIME_OUTPUTS}
        total = source_entries
        start = 0
        halo_difference = 0
        src_iter = source.iterate(expressions=source_fields, step_size=step_size, library="np")
        for src_arrays in src_iter:
            stop = start + len(src_arrays[source_fields[0]])
            side_arrays = sidecar.arrays(side_fields, entry_start=start, entry_stop=stop, library="np")
            if audit:
                halo_difference += int(np.count_nonzero(
                    src_arrays["passNPhoGe1SelectionEarlyBeamHaloCR"] !=
                    src_arrays["passNPhoGe1SelectionCompEarlyBeamHaloCR"]))
            size = len(side_arrays[prefix + "source_entry"])
            expected_entries = np.arange(start, start + size, dtype=np.uint64)
            actual_entries = side_arrays[prefix + "source_entry"].astype(np.uint64, copy=False)
            if not np.array_equal(actual_entries, expected_entries):
                raise ValueError("sidecar entry alignment fails at source entry %d" % start)
            for name in comparable:
                if name == MIX_PHOTON:
                    expected = ((src_arrays["nblNonpromptPhotons"] > 0)
                                & (src_arrays["nblNotBHPhotonsComp"] > 0)
                                & (src_arrays["nptightisonotbh_taggedcomp_lead_timesig"] >= 2.5))
                else:
                    expected = np.asarray(src_arrays[name])
                actual = np.asarray(side_arrays[prefix + name])
                if name in TIME_OUTPUTS:
                    different = ~np.isclose(expected, actual, rtol=0.0, atol=1e-6, equal_nan=True)
                    finite = np.isfinite(expected) & np.isfinite(actual)
                    if np.any(finite):
                        max_abs_diff[name] = max(max_abs_diff[name],
                                                 float(np.max(np.abs(expected[finite] - actual[finite]))))
                else:
                    different = expected != actual
                nbad = int(np.count_nonzero(different))
                mismatch_counts[name] += nbad
                if nbad and len(first_mismatches[name]) < 10:
                    offsets = np.flatnonzero(different)[:10 - len(first_mismatches[name])]
                    first_mismatches[name].extend(int(start + i) for i in offsets)
            start += size
        if start != total:
            raise ValueError("read %d entries, expected %d" % (start, total))

        sv_checks, anchors = audit_sv(source, step_size, data) if audit and total else ({}, {})
    passed = all(value == 0 for value in [*mismatch_counts.values(), *sv_checks.values()]) if total else None
    return {
        "source": (str(source_path) if str(source_path).startswith("root://")
                   else os.path.abspath(source_path)),
        "sidecar": (str(sidecar_path) if str(sidecar_path).startswith("root://")
                    else os.path.abspath(sidecar_path)),
        "tree": TREE_NAME,
        "late_time_cut": late_cut,
        "entries": total,
        "entry_alignment": "passed" if total else "empty",
        "compared_branches": comparable if total else [],
        "diagnostics_absent_from_skim": sorted(set(TIME_OUTPUTS) - src_names),
        "branches": {
            name: {"mismatches": mismatch_counts[name],
                   "first_mismatch_entries": first_mismatches[name]}
            for name in comparable
        },
        "max_abs_difference_for_float_branches": max_abs_diff,
        "passed": passed,
        "sv_checks": sv_checks,
        "mixdel_controls_below_0p4_and_0p4_to_0p6": anchors,
        "early_halo_generic_vs_compressed_disagreements": halo_difference,
    }


def format_report(result):
    if result["entries"] == 0:
        return "Source: %s\nSidecar: %s\nEMPTY: both trees have zero entries; schema checked." % (
            result["source"], result["sidecar"])
    lines = [
        "Source: %s" % result["source"],
        "Sidecar: %s" % result["sidecar"],
        "Entries: %d; entry alignment: PASS" % result["entries"],
        "Result: %s" % ("PASS" if result["passed"] else "FAIL"),
        "Branch mismatch counts:",
    ]
    lines.extend("  %-58s %d" % (name, detail["mismatches"])
                 for name, detail in result["branches"].items())
    lines.extend("  %-58s %d" % (name, value) for name, value in result["sv_checks"].items())
    if result["diagnostics_absent_from_skim"]:
        lines.append("Diagnostics unavailable in skim: " + ", ".join(result["diagnostics_absent_from_skim"]))
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", help="original skim ROOT file")
    parser.add_argument("sidecar", nargs="?", help="matching sidecar ROOT file")
    parser.add_argument("--manifest", help="sidecar_manifest.json from the producer; verify every pair")
    parser.add_argument("--late-cut", type=float, default=2.5,
                        help="boundary used to create sidecar; default 2.5 for baseline validation")
    parser.add_argument("--report-json", help="aggregate JSON report path")
    parser.add_argument("--report-text", help="aggregate human-readable report path")
    parser.add_argument("--step-size", type=int, default=100000,
                        help="entries per comparison chunk; both trees stay aligned")
    parser.add_argument("--audit-adjamp", action="store_true",
                        help="require complete active data and SMS coverage and check mixed SV flags at 2.5")
    parser.add_argument("--sample-tool", default="src/SampleTool.cpp")
    parser.add_argument("--xrootd-timeout", type=int, metavar="SECONDS")
    args = parser.parse_args()
    if args.audit_adjamp and (not args.manifest or args.late_cut != 2.5):
        parser.error("--audit-adjamp requires a 2.5 manifest")
    if args.xrootd_timeout is not None and args.xrootd_timeout <= 0:
        parser.error("--xrootd-timeout must be positive")

    if args.manifest:
        if args.source or args.sidecar:
            parser.error("pass either --manifest or SOURCE SIDECAR, not both")
        with open(args.manifest, encoding="utf-8") as handle:
            manifest = json.load(handle)
        if not np.isclose(float(manifest["late_time_cut"]), args.late_cut, rtol=0, atol=1e-9):
            parser.error("manifest cut %.6g differs from --late-cut %.6g" %
                         (float(manifest["late_time_cut"]), args.late_cut))
        pairs = [(item["source"], item["sidecar"], item["entries"]) for item in manifest["inputs"]]
        report_base = os.path.join(os.path.dirname(os.path.abspath(args.manifest)),
                                   "sidecar_verification_latecut_%s" %
                                   cut_prefix(args.late_cut).split("_")[1])
    else:
        if not args.source or not args.sidecar:
            parser.error("provide SOURCE SIDECAR or --manifest")
        pairs = [(args.source, args.sidecar, None)]
        report_base = os.path.splitext(args.sidecar)[0] + "_verification"

    sources = active_sources(args.sample_tool) if args.audit_adjamp else {}
    if args.audit_adjamp:
        if not {"data", "signals"}.issubset(sources.values()):
            parser.error("Both data and signal must be present in the active sample catalog")
        paths = [row[0] for row in pairs]
        if len(paths) != len(set(paths)) or set(paths) != set(sources):
            parser.error("Manifest coverage differs from SampleTool: missing %d, extra %d, duplicates %d" %
                         (len(set(sources) - set(paths)), len(set(paths) - set(sources)), len(paths) - len(set(paths))))
        if not manifest.get("compressed_mixdel"):
            parser.error("Manifest predates the compressed MixDel flag")
        if not manifest.get("diagnostic_candidate_branches"):
            parser.error("Generate the 2.5 reference with --include-diagnostics")
    results = []
    for i, (source, sidecar, entries) in enumerate(pairs, 1):
        print("[%d/%d] Checking %s" % (i, len(pairs), source), flush=True)
        result = verify_pair(source, sidecar, args.late_cut, args.step_size, entries,
                             audit=args.audit_adjamp, timeout=args.xrootd_timeout,
                             data=sources.get(source) == "data")
        result["sample"] = sources.get(source, "unspecified")
        results.append(result)

    populated = [item for item in results if item["entries"] > 0]
    passed = bool(populated) and all(item["passed"] for item in populated)
    if args.audit_adjamp:
        passed = passed and len(populated) == len(results)
    if not populated:
        interpretation = "No events available to verify."
    elif passed:
        interpretation = "All compared branches match for the populated inputs."
    else:
        interpretation = "Selection mismatches, overlaps or empty required inputs found."

    report = {
        "late_time_cut": args.late_cut,
        "entries_checked": sum(item["entries"] for item in results),
        "files_checked": len(results),
        "files_empty": len(results) - len(populated),
        "passed": passed,
        "results": results,
        "interpretation": interpretation,
    }
    if args.audit_adjamp:
        report["samples"] = {}
        for kind in ("data", "signals"):
            group = [item for item in results if item["sample"] == kind]
            summary = {"files": len(group), "entries": sum(item["entries"] for item in group),
                       "passed": bool(group) and all(item["passed"] for item in group),
                       "early_halo_differences": sum(item["early_halo_generic_vs_compressed_disagreements"] for item in group)}
            for field in ("branches", "sv_checks"):
                summary[field] = {name: sum((item[field][name]["mismatches"] if field == "branches" else item[field][name])
                                            for item in group if name in item[field])
                                  for name in sorted({key for item in group for key in item[field]})}
            summary["mixed_flags_passed"] = (
                bool(group) and all(item["entries"] for item in group)
                and summary["branches"].get(MIX_PHOTON) == 0
                and not any(summary["sv_checks"].values())
            )
            summary["other_mismatches"] = {key: value for key, value in summary["branches"].items()
                                           if value and key != MIX_PHOTON}
            if kind == "data":
                field = "mixdel_controls_below_0p4_and_0p4_to_0p6"
                summary[field] = {name: [sum(item[field][name][i] for item in group if name in item[field])
                                         for i in range(2)] for name in ("MixDel_AnchorCR00", "MixDel_CR00")}
            report["samples"][kind] = summary
            passed = passed and summary["passed"]
        report["passed"] = passed
    json_path = args.report_json or report_base + ".json"
    text_path = args.report_text or report_base + ".txt"
    os.makedirs(os.path.dirname(os.path.abspath(json_path)), exist_ok=True)
    with open(json_path, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    lines = [
        "Late-time sidecar verification report",
        "Late-time boundary: %.6g" % args.late_cut,
        "Files checked: %d; entries checked: %d" %
        (report["files_checked"], report["entries_checked"]),
        "Overall result: %s" % ("PASS" if report["passed"] else "FAIL"),
        "",
    ]
    for kind, summary in report.get("samples", {}).items():
        lines.append("%s: %d files, %d entries, %s; MixDel photon mismatches: %d; SV mismatches/overlaps: %d; "
                     "generic vs compressed early halo differences: %d" %
                     (kind, summary["files"], summary["entries"], "PASS" if summary["passed"] else "FAIL",
                      summary["branches"].get(MIX_PHOTON, 0), sum(summary["sv_checks"].values()),
                      summary["early_halo_differences"]))
        lines.append("  New mixed flags: %s; other branch mismatches: %s" %
                     ("PASS" if summary["mixed_flags_passed"] else "FAIL", summary["other_mismatches"]))
    if args.audit_adjamp:
        lines.append("MixDel data controls [RISR < 0.4, 0.4 <= RISR < 0.6]: %s" %
                     report["samples"]["data"]["mixdel_controls_below_0p4_and_0p4_to_0p6"])
    summary_lines = list(lines)
    lines.extend(format_report(item) + "\n" for item in results)
    lines.extend([report["interpretation"], "JSON report: %s" % json_path])
    with open(text_path, "w", encoding="utf-8") as handle:
        handle.write("\n\n".join(lines) + "\n")
    if args.audit_adjamp:
        print("\n".join(summary_lines))
        print("Reports:", json_path, text_path)
    else:
        print("\n".join(lines))
    return 0 if report["passed"] else 2


if __name__ == "__main__":
    sys.exit(main())
