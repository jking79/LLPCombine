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
    parser.add_argument("--overwrite", action="store_true",
                        help="replace sidecars already in the output directory")
    args = parser.parse_args()

    if not (-2.5 < args.late_cut < 20):
        parser.error("--late-cut must be finite and greater than -2.5")
    paths = read_paths(args)
    os.makedirs(args.output_dir, exist_ok=True)
    manifest_path = os.path.join(args.output_dir, "sidecar_manifest.json")
    if os.path.exists(manifest_path) and not args.overwrite:
        parser.error("manifest exists; choose a new output directory or pass --overwrite")

    manifest = {
        "format_version": 1,
        "tree_name": TREE_NAME,
        "late_time_cut": args.late_cut,
        "early_time_cut": -2.5,
        "early_beam_halo_time_cut": -3.0,
        "algorithm": "KUCMSAodSkimmer_Photons timing-region logic, post-skim port",
        "diagnostic_candidate_branches": args.include_diagnostics,
        "inputs": [],
    }
    for index, source in enumerate(paths, 1):
        out_path = os.path.join(args.output_dir, output_name(source, args.late_cut))
        if os.path.exists(out_path) and not args.overwrite:
            raise FileExistsError("sidecar exists: %s (use --overwrite or a fresh output directory)" % out_path)
        temp_path = out_path + ".tmp"
        if os.path.exists(temp_path):
            os.remove(temp_path)
        print("[%d/%d] %s" % (index, len(paths), source), flush=True)
        try:
            with open_uproot(source) as root_file:
                if TREE_NAME not in root_file:
                    raise KeyError("%s has no %s tree" % (source, TREE_NAME))
                tree = root_file[TREE_NAME]
                available = set(tree.keys())
                missing = sorted(set(INPUT_BRANCHES) - available)
                if missing:
                    raise KeyError("%s is missing required branches: %s" %
                                   (source, ", ".join(missing)))
                entries = int(tree.num_entries)
                if entries <= 0:
                    raise RuntimeError("%s has an empty %s tree; refusing to write an empty sidecar" %
                                       (source, TREE_NAME))
                branch_types = {cut_prefix(args.late_cut) + "source_entry": "uint64",
                                cut_prefix(args.late_cut) + "nblNonpromptPhotons": "uint32",
                                cut_prefix(args.late_cut) + "nblPromptPhotons": "uint32"}
                branch_types.update({cut_prefix(args.late_cut) + name: "bool" for name in BOOL_OUTPUTS})
                if args.include_diagnostics:
                    branch_types.update({cut_prefix(args.late_cut) + name: "float32" for name in TIME_OUTPUTS})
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
