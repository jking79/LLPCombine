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

import numpy as np
import uproot

from late_time_sidecar import (BOOL_OUTPUTS, COMPARE_BRANCHES, COUNT_OUTPUTS,
                               TIME_OUTPUTS, TREE_NAME, cut_prefix, open_uproot)


def verify_pair(source_path, sidecar_path, late_cut, step_size, manifest_entries=None):
    prefix = cut_prefix(late_cut)
    with open_uproot(source_path) as sf, uproot.open(sidecar_path) as cf:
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
        absent_source = sorted(set(COUNT_OUTPUTS + BOOL_OUTPUTS) - src_names)
        absent_sidecar = sorted(prefix + name for name in expected_sidecar
                                if prefix + name not in side_names)
        if absent_source:
            raise ValueError("source skim lacks comparison branches: " + ", ".join(absent_source))
        if absent_sidecar:
            raise ValueError("sidecar lacks expected branches: " + ", ".join(absent_sidecar))

        comparable = [name for name in COMPARE_BRANCHES
                      if name in src_names and prefix + name in side_names]
        side_fields = [prefix + "source_entry"] + [prefix + name for name in comparable]
        if prefix + "source_entry" not in side_names:
            raise ValueError("sidecar lacks entry-alignment branch %s" % (prefix + "source_entry"))
        mismatch_counts = {name: 0 for name in comparable}
        first_mismatches = {name: [] for name in comparable}
        max_abs_diff = {name: 0.0 for name in comparable if name in TIME_OUTPUTS}
        total = source_entries
        start = 0
        src_iter = source.iterate(expressions=comparable, step_size=step_size, library="np")
        side_iter = sidecar.iterate(expressions=side_fields, step_size=step_size, library="np")
        for src_arrays, side_arrays in zip(src_iter, side_iter):
            size = len(side_arrays[prefix + "source_entry"])
            expected_entries = np.arange(start, start + size, dtype=np.uint64)
            actual_entries = side_arrays[prefix + "source_entry"].astype(np.uint64, copy=False)
            if not np.array_equal(actual_entries, expected_entries):
                raise ValueError("sidecar entry alignment fails at source entry %d" % start)
            for name in comparable:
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

    passed = all(value == 0 for value in mismatch_counts.values()) if total else None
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
        "branches": {
            name: {"mismatches": mismatch_counts[name],
                   "first_mismatch_entries": first_mismatches[name]}
            for name in comparable
        },
        "max_abs_difference_for_float_branches": max_abs_diff,
        "passed": passed,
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
    args = parser.parse_args()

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

    results = []
    for i, (source, sidecar, entries) in enumerate(pairs, 1):
        print("[%d/%d] Checking %s" % (i, len(pairs), source), flush=True)
        results.append(verify_pair(source, sidecar, args.late_cut, args.step_size, entries))

    populated = [item for item in results if item["entries"] > 0]
    passed = bool(populated) and all(item["passed"] for item in populated)
    if not populated:
        interpretation = "No events available to verify."
    elif passed:
        interpretation = "All compared branches match for the populated inputs."
    else:
        interpretation = "Branch mismatches found in populated inputs."

    report = {
        "late_time_cut": args.late_cut,
        "entries_checked": sum(item["entries"] for item in results),
        "files_checked": len(results),
        "files_empty": len(results) - len(populated),
        "passed": passed,
        "results": results,
        "interpretation": interpretation,
    }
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
    lines.extend(format_report(item) + "\n" for item in results)
    lines.extend([report["interpretation"], "JSON report: %s" % json_path])
    with open(text_path, "w", encoding="utf-8") as handle:
        handle.write("\n\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if report["passed"] else 2


if __name__ == "__main__":
    sys.exit(main())
