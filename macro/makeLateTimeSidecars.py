#!/usr/bin/env python3
"""Create small, event-aligned sidecar ROOT files with alternate photon-time flags.

Run in the LPC CMSSW environment with Uproot, Awkward, NumPy, and XRootD
Python bindings. Inputs are
explicit skim paths; wildcard expansion is intentionally left to the shell or
an input-list file. Original skims are opened read-only and never copied.
"""

from contextlib import ExitStack
from dataclasses import dataclass
import argparse
import hashlib
import json
import os
import re
import sys

try:
    import awkward as ak  # noqa: F401
    import numpy as np  # noqa: F401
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


@dataclass
class SidecarSet:
    cut: float
    directory: str
    schema: dict
    manifest: dict

    @property
    def manifest_path(self):
        return os.path.join(self.directory, "sidecar_manifest.json")

    def record(self, source, path, entries):
        self.manifest["inputs"].append({
            "source": source, "sidecar": os.path.abspath(path), "entries": entries,
        })
        temporary = self.manifest_path + ".tmp"
        with open(temporary, "w", encoding="utf-8") as handle:
            json.dump(self.manifest, handle, indent=2)
            handle.write("\n")
        os.replace(temporary, self.manifest_path)


def cut_directory(root, cut):
    # Match runWptsComparison.py, including the trailing decimal for 2.0.
    token = "%.6g" % cut
    if "." not in token and "e" not in token:
        token += ".0"
    return os.path.join(root, "late_time_sidecars_cut" + token.replace("-", "m").replace(".", "p"))


def prepare_set(args, parser, paths, cut, directory):
    if not args.check_manifest:
        os.makedirs(directory, exist_ok=True)
    manifest = {
        "format_version": 1,
        "tree_name": TREE_NAME,
        "late_time_cut": cut,
        "early_time_cut": -2.5,
        "early_beam_halo_time_cut": -3.0,
        "algorithm": "KUCMSAodSkimmer_Photons timing-region logic, post-skim port",
        "diagnostic_candidate_branches": args.include_diagnostics,
        "compressed_mixdel": True,
        "inputs": [],
    }
    target = SidecarSet(cut, directory, output_schema(cut, args.include_diagnostics), manifest)
    exists = os.path.exists(target.manifest_path)
    if args.check_manifest or (args.resume and exists):
        target.manifest = resume_manifest(target.manifest_path, manifest, paths, target.schema)
        records = target.manifest["inputs"]
        if args.check_manifest:
            if len(records) != len(paths):
                parser.error("incomplete manifest: %d of %d inputs" % (len(records), len(paths)))
            print("Manifest OK: %d sidecars; %d total entries" %
                  (len(records), sum(row["entries"] for row in records)))
            for row in records:
                if row["entries"] == 0:
                    print("Empty:", row["source"])
        else:
            print("WPTS %g: reusing %d completed sidecars" % (cut, len(records)), flush=True)
    elif exists and not args.overwrite:
        parser.error("manifest exists: %s; use --resume, a fresh output directory, or --overwrite"
                     % target.manifest_path)
    return target


def write_sidecars(source, targets, args):
    outputs = [(target, os.path.join(target.directory, output_name(source, target.cut)))
               for target in targets]
    for target, path in outputs:
        recovering = args.resume and os.path.isfile(target.manifest_path)
        if os.path.exists(path) and not (args.overwrite or recovering):
            raise FileExistsError("sidecar exists: %s (use --overwrite or a fresh output directory)" % path)
    options = {}
    if source.startswith("root://") and args.xrootd_timeout is not None:
        options["timeout"] = args.xrootd_timeout
    try:
        with ExitStack() as stack:
            root_file = stack.enter_context(open_uproot(source, **options))
            if TREE_NAME not in root_file:
                raise KeyError("%s has no %s tree" % (source, TREE_NAME))
            tree = root_file[TREE_NAME]
            missing = sorted(set(INPUT_BRANCHES) - set(tree.keys()))
            if missing:
                raise KeyError("%s is missing required branches: %s" % (source, ", ".join(missing)))
            entries = int(tree.num_entries)
            writers = []
            for target, path in outputs:
                output = stack.enter_context(uproot.recreate(path + ".tmp", compression=uproot.ZLIB(4)))
                sidecar = output.mktree(TREE_NAME, target.schema,
                                        title="Late-time reclassification sidecar; cut=%s" % target.cut)
                writers.append((target, sidecar))
            start = 0
            for arrays in tree.iterate(expressions=INPUT_BRANCHES, step_size=args.step_size, library="ak"):
                for target, sidecar in writers:
                    columns = calculate(arrays, start, target.cut)
                    sidecar.extend({name: columns[name] for name in target.schema})
                start += len(arrays)
            if start != entries:
                raise RuntimeError("processed %d entries, expected %d" % (start, entries))
        # Publish only closed files. A resume can rebuild a file left outside its manifest.
        for target, path in outputs:
            os.replace(path + ".tmp", path)
            target.record(source, path, entries)
            print("    wrote %s (%d entries)" % (path, entries), flush=True)
    finally:
        for _, path in outputs:
            if os.path.exists(path + ".tmp"):
                os.remove(path + ".tmp")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", metavar="INPUT.root",
                        help="one or more local or root:// skim files")
    parser.add_argument("--input-list", help="text file with one skim path per line")
    parser.add_argument("--output-dir", required=True,
                        help="directory for the small sidecars and manifest")
    timing = parser.add_mutually_exclusive_group()
    timing.add_argument("--late-cut", type=float, default=2.0,
                        help="late photon WTimeSig boundary; default: 2.0")
    timing.add_argument("--late-cuts", type=float, nargs="+", metavar="CUT",
                        help="read each skim once and write one directory per cut under --output-dir")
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

    cuts = args.late_cuts or [args.late_cut]
    if any(not (-2.5 < cut < 20) for cut in cuts):
        parser.error("each late cut must be finite and greater than -2.5 and less than 20")
    if len({cut_prefix(cut) for cut in cuts}) != len(cuts):
        parser.error("late cuts must have distinct output names")
    if args.xrootd_timeout is not None and args.xrootd_timeout <= 0:
        parser.error("--xrootd-timeout must be positive")
    paths = read_paths(args)
    targets = [prepare_set(args, parser, paths, cut,
                           cut_directory(args.output_dir, cut) if args.late_cuts else args.output_dir)
               for cut in cuts]
    if args.check_manifest:
        return 0
    for index, source in enumerate(paths):
        pending = [target for target in targets if len(target.manifest["inputs"]) == index]
        if pending:
            print("[%d/%d] %s" % (index + 1, len(paths), source), flush=True)
            write_sidecars(source, pending, args)
    for target in targets:
        print("Wrote %d sidecar(s); manifest: %s" %
              (len(target.manifest["inputs"]), target.manifest_path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
