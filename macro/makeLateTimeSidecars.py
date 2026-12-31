#!/usr/bin/env python3
"""Create small, event-aligned sidecar ROOT files with alternate photon-time flags.

Run in the LPC CMSSW environment with Uproot, Awkward, NumPy, and XRootD
Python bindings. Inputs are
explicit skim paths; wildcard expansion is intentionally left to the shell or
an input-list file. Original skims are opened read-only and never copied.
"""

import argparse
import hashlib
import json
import os
import re
import sys

try:
    import awkward as ak  # noqa: F401
    import numpy as np
    import uproot
except ImportError as exc:
    raise SystemExit("This script requires uproot, awkward, and numpy: %s" % exc)

from late_time_sidecar import (BOOL_OUTPUTS, COUNT_OUTPUTS, INPUT_BRANCHES,
                               TIME_OUTPUTS, TREE_NAME, calculate, cut_prefix,
                               open_uproot)


def read_paths(args):
    paths = list(args.inputs)
    if args.input_list:
        with open(args.input_list, encoding="utf-8") as handle:
            paths.extend(line.strip() for line in handle
                         if line.strip() and not line.lstrip().startswith("#"))
    # Preserve order while rejecting accidental duplicate work.
    unique = list(dict.fromkeys(paths))
    if not unique:
        raise ValueError("provide at least one input skim using INPUT or --input-list")
    return unique


def output_name(path, late_cut):
    basename = os.path.basename(path.rstrip("/")) or "skim"
    basename = re.sub(r"[^A-Za-z0-9_.-]+", "_", basename)
    digest = hashlib.sha1(path.encode("utf-8")).hexdigest()[:10]
    prefix = cut_prefix(late_cut).rstrip("_")
    return "%s.%s.%s.root" % (basename, prefix, digest)


def output_schema(cut, diagnostics):
    prefix = cut_prefix(cut)
    fields = {prefix + "source_entry": "uint64"}
    fields.update({prefix + name: "uint32" for name in COUNT_OUTPUTS})
    fields.update({prefix + name: "bool" for name in BOOL_OUTPUTS})
    if diagnostics:
        fields.update({prefix + name: "float32" for name in TIME_OUTPUTS})
    return fields


def resume_manifest(path, settings, sources, schema):
    with open(path, encoding="utf-8") as handle:
        saved = json.load(handle)
    for key in settings:
        if key != "inputs" and saved.get(key) != settings[key]:
            raise ValueError("Cannot resume: manifest setting differs: %s" % key)
    records = saved["inputs"]
    if [row["source"] for row in records] != sources[:len(records)]:
        raise ValueError("Cannot resume: manifest sources do not match the beginning of the input list")
    for row in records:
        expected = os.path.join(os.path.dirname(path),
                                output_name(row["source"], settings["late_time_cut"]))
        if not os.path.samefile(row["sidecar"], expected):
            raise ValueError("Cannot resume: unexpected sidecar path for %s" % row["source"])
        with uproot.open(expected) as root_file:
            tree = root_file[TREE_NAME]
            if tree.num_entries != row["entries"] or set(tree.keys()) != set(schema):
                raise ValueError("Cannot resume: sidecar entry count or branches differ: %s" % expected)
    return saved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", metavar="INPUT.root",
                        help="one or more local or root:// skim files")
    parser.add_argument("--input-list", help="text file with one skim path per line")
    parser.add_argument("--output-dir", required=True,
                        help="directory for the small sidecars and manifest")
    parser.add_argument("--late-cut", type=float, default=2.0,
                        help="late photon WTimeSig boundary; default: 2.0")
    parser.add_argument("--step-size", default="100 MB",
                        help="Uproot chunk size; default: '100 MB'")
    parser.add_argument("--include-diagnostics", action="store_true",
                        help="also store recalculated candidate times/phis for the 2.5 validation pass")
    parser.add_argument("--xrootd-timeout", type=int, metavar="SECONDS",
                        help="override the native XRootD request timeout")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-manifest", action="store_true",
                      help="check manifest completeness and local sidecar trees, then exit")
    mode.add_argument("--resume", action="store_true",
                      help="check completed sidecars in the manifest and continue with the next input")
    mode.add_argument("--overwrite", action="store_true",
                        help="replace sidecars already in the output directory")
    args = parser.parse_args()

    if not (-2.5 < args.late_cut < 20):
        parser.error("--late-cut must be finite and greater than -2.5")
    if args.xrootd_timeout is not None and args.xrootd_timeout <= 0:
        parser.error("--xrootd-timeout must be positive")
    paths = read_paths(args)
    if not args.check_manifest:
        os.makedirs(args.output_dir, exist_ok=True)
    manifest_path = os.path.join(args.output_dir, "sidecar_manifest.json")
    if os.path.exists(manifest_path) and not (args.check_manifest or args.resume or args.overwrite):
        parser.error("manifest exists; use --resume, a fresh output directory, or --overwrite")

    manifest = {
        "format_version": 1,
        "tree_name": TREE_NAME,
        "late_time_cut": args.late_cut,
        "early_time_cut": -2.5,
        "early_beam_halo_time_cut": -3.0,
        "algorithm": "KUCMSAodSkimmer_Photons timing-region logic, post-skim port",
        "diagnostic_candidate_branches": args.include_diagnostics,
        "compressed_mixdel": True,
        "inputs": [],
    }
    branch_types = output_schema(args.late_cut, args.include_diagnostics)
    if args.check_manifest:
        saved = resume_manifest(manifest_path, manifest, paths, branch_types)
        records = saved["inputs"]
        if len(records) != len(paths):
            parser.error("incomplete manifest: %d of %d inputs" % (len(records), len(paths)))
        print("Manifest OK: %d sidecars; %d total entries" %
              (len(records), sum(row["entries"] for row in records)))
        for row in records:
            if row["entries"] == 0:
                print("Empty:", row["source"])
        return 0
    if args.resume and os.path.exists(manifest_path):
        manifest = resume_manifest(manifest_path, manifest, paths, branch_types)
        print("Reusing %d completed sidecars" % len(manifest["inputs"]), flush=True)
    done = len(manifest["inputs"])
    for index, source in enumerate(paths[done:], done + 1):
        out_path = os.path.join(args.output_dir, output_name(source, args.late_cut))
        if os.path.exists(out_path) and not args.overwrite:
            raise FileExistsError("sidecar exists: %s (use --overwrite or a fresh output directory)" % out_path)
        temp_path = out_path + ".tmp"
        if os.path.exists(temp_path):
            os.remove(temp_path)
        print("[%d/%d] %s" % (index, len(paths), source), flush=True)
        try:
            options = {}
            if source.startswith("root://") and args.xrootd_timeout is not None:
                options["timeout"] = args.xrootd_timeout
            with open_uproot(source, **options) as root_file:
                if TREE_NAME not in root_file:
                    raise KeyError("%s has no %s tree" % (source, TREE_NAME))
                tree = root_file[TREE_NAME]
                available = set(tree.keys())
                missing = sorted(set(INPUT_BRANCHES) - available)
                if missing:
                    raise KeyError("%s is missing required branches: %s" %
                                   (source, ", ".join(missing)))
                entries = int(tree.num_entries)
                with uproot.recreate(temp_path, compression=uproot.ZLIB(4)) as output:
                    sidecar = output.mktree(TREE_NAME, branch_types,
                                            title="Late-time reclassification sidecar; cut=%s" % args.late_cut)
                    start = 0
                    for arrays in tree.iterate(expressions=INPUT_BRANCHES,
                                               step_size=args.step_size, library="ak"):
                        columns = calculate(arrays, start, args.late_cut)
                        keep = set(branch_types)
                        sidecar.extend({name: values for name, values in columns.items() if name in keep})
                        start += len(arrays)
                    if start != entries:
                        raise RuntimeError("processed %d entries, expected %d" % (start, entries))
            os.replace(temp_path, out_path)
        except Exception:
            if os.path.exists(temp_path):
                os.remove(temp_path)
            raise
        record = {"source": source, "sidecar": os.path.abspath(out_path), "entries": entries}
        manifest["inputs"].append(record)
        # Keep a recoverable manifest if a later file fails.
        temp_manifest = manifest_path + ".tmp"
        with open(temp_manifest, "w", encoding="utf-8") as handle:
            json.dump(manifest, handle, indent=2)
            handle.write("\n")
        os.replace(temp_manifest, manifest_path)
        print("    wrote %s (%d entries)" % (out_path, entries), flush=True)

    print("Wrote %d sidecar(s); manifest: %s" % (len(manifest["inputs"]), manifest_path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
