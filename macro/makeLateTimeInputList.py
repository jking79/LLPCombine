#!/usr/bin/env python3
"""Expand AnalysisConfig sample keys through SampleTool.cpp into explicit skim paths.

The output is suitable for makeLateTimeSidecars.py --input-list. No files are
opened; this is a text-level expansion of the configured sample keys.
"""

import argparse
import os
import re
import sys

import yaml


def strip_cpp_comments(text):
    out = []
    i = 0
    in_string = False
    while i < len(text):
        char = text[i]
        if in_string:
            out.append(char)
            if char == "\\" and i + 1 < len(text):
                out.append(text[i + 1])
                i += 1
            elif char == '"':
                in_string = False
        elif char == '"':
            in_string = True
            out.append(char)
        elif text.startswith("//", i):
            while i < len(text) and text[i] != "\n":
                i += 1
            continue
        elif text.startswith("/*", i):
            end = text.find("*/", i + 2)
            i = len(text) if end < 0 else end + 2
            continue
        else:
            out.append(char)
        i += 1
    return "".join(out)


def load_catalog(path):
    with open(path, encoding="utf-8") as handle:
        text = strip_cpp_comments(handle.read())
    catalog = {}
    prefix = ""
    pattern = re.compile(r'(?:string\s+)?pathPrefix\s*=\s*"([^"]*)"\s*;'
                         r'|MasterDict\["([^"]+)"\]\s*=\s*\{(.*?)\}\s*;', re.S)
    for match in pattern.finditer(text):
        if match.group(1) is not None:
            prefix = match.group(1)
            continue
        files = []
        for item in re.finditer(r'(pathPrefix\s*\+\s*)?"([^"]*)"', match.group(3)):
            files.append((prefix if item.group(1) else "") + item.group(2))
        catalog[match.group(2)] = files
    return catalog


def config_samples(path):
    with open(path, encoding="utf-8") as handle:
        raw = yaml.safe_load(handle)
    samples = raw.get("samples", {}) or {}
    # Put data first so --max-files 1 is a useful data-file smoke check.
    keys = []
    for kind in ("data", "backgrounds", "signals"):
        values = samples.get(kind, []) or []
        if isinstance(values, str):
            values = [values]
        keys.extend((kind, str(key)) for key in values)
    return keys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", action="append", required=True,
                        help="AnalysisConfig YAML; repeat for each config in the intended run")
    parser.add_argument("--sample-tool", default="src/SampleTool.cpp")
    parser.add_argument("--output", required=True, help="output skim_files.txt path")
    parser.add_argument("--max-files", type=int, default=0,
                        help="limit output paths for a small smoke check; 0 means all configured files")
    parser.add_argument("--filename", help="select one configured skim by its exact filename")
    args = parser.parse_args()
    if args.max_files < 0:
        parser.error("--max-files must be zero or positive")

    catalog = load_catalog(args.sample_tool)
    config_keys = []
    for path in args.config:
        for kind, key in config_samples(path):
            item = (kind, key)
            if item not in config_keys:
                config_keys.append(item)

    missing = sorted({key for _, key in config_keys if key not in catalog})
    if missing:
        parser.error("sample keys absent from %s: %s" % (args.sample_tool, ", ".join(missing)))

    paths = []
    for kind, key in config_keys:
        for path in catalog[key]:
            if path not in paths:
                paths.append(path)
    if not paths:
        parser.error("the selected configs expanded to no input ROOT files")
    all_count = len(paths)
    if args.filename:
        matches = [path for path in paths if os.path.basename(path) == args.filename]
        if len(matches) != 1:
            parser.error("expected one configured match for %s, found %d" %
                         (args.filename, len(matches)))
        paths = matches
    if args.max_files:
        paths = paths[:args.max_files]

    out_dir = os.path.dirname(os.path.abspath(args.output))
    os.makedirs(out_dir, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write("# Generated from these AnalysisConfig sample keys and SampleTool.cpp:\n")
        for kind, key in config_keys:
            handle.write("# %s: %s\n" % (kind, key))
        handle.write("# Expanded paths: %d of %d\n" % (len(paths), all_count))
        for path in paths:
            handle.write(path + "\n")

    print("Configs: %s" % ", ".join(args.config))
    print("Sample keys: %d; ROOT files: %d of %d" % (len(config_keys), len(paths), all_count))
    print("Wrote: %s" % os.path.abspath(args.output))
    if len(paths) < all_count:
        print("This is a limited smoke-check list; omit --filename and --max-files for the complete set.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
