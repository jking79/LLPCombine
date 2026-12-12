"""Compare combined observed control counts in the two AdjAmp BFI productions."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import yaml


CONFIG_DIR = Path(__file__).resolve().parents[1] / "config_master" / "adjamp"
MODELS = ("BigGuy_NonCompressed", "LittleGuy_Compressed")


def control_roles(config):
    roles = {}
    shape = config["shape_transfer_fit"]
    bins = shape["bin_association"]
    for source, targets in shape["channel_association"].items():
        fixed = isinstance(targets, dict)
        for name in bins[source]:
            roles[name] = "fixed-transfer source" if fixed else "shape-template control"
        if not fixed:
            for target in targets:
                for name in bins[target]:
                    if "CR" in name and "SR" not in name:
                        roles[name] = "normalization anchor"
    abcd = config["ABCD_fit"]
    for components in abcd["channel_association"].values():
        for controls in components.values():
            for channel in controls:
                for name in abcd["bin_association"][channel]:
                    roles[name] = "ABCD control"
    return roles


def raw_count(processes):
    n = processes["data"][0]
    if type(n) not in (float, int) or not n >= 0 or int(n) != n:
        raise ValueError(f"invalid raw data count {n!r}")
    return int(n)


def compare(reference, candidate, model, selection):
    stem = f"{model}_{selection}"
    filename = stem + "_vAdjAmp_AllYears_Z50G50.json"
    paths = [directory / filename for directory in (reference, candidate)]
    if paths[0].samefile(paths[1]):
        raise ValueError(f"both paths point to the same file: {paths[0]}")
    old, new = [json.loads(path.read_text()) for path in paths]
    if old.keys() != new.keys():
        raise ValueError(f"{stem}: bin sets differ: {sorted(old.keys() ^ new.keys())}")
    config = yaml.safe_load((CONFIG_DIR / (stem + "_FitConfig.yaml")).read_text())
    roles = control_roles(config)
    controls = sorted(k for k in old if "CR" in k and "SR" not in k)
    if not controls or roles.keys() - set(controls):
        raise ValueError(f"{stem}: check FitConfig against BFI control names")
    rows = []
    for name in controls:
        a, b = raw_count(old[name]), raw_count(new[name])
        status = {(False, False): "still empty", (False, True): "recovered",
                  (True, False): "newly empty", (True, True): "populated"}[a > 0, b > 0]
        rows.append(dict(model=model.split("_")[0], selection=selection, bin=name,
                         role=roles.get(name, "other BFI control"), count_2p5=a,
                         count_2p0=b, delta=b-a, status=status))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, required=True, help="original 2.5 BFI JSON directory")
    parser.add_argument("--candidate-dir", type=Path, default=Path("json_latecut2p0"))
    parser.add_argument("--selection", choices=["FullRegions", "Validation", "both"], default="both")
    parser.add_argument("--output", type=Path, required=True, help="per-bin CSV file")
    args = parser.parse_args()
    selections = ["FullRegions", "Validation"] if args.selection == "both" else [args.selection]
    rows = []
    try:
        for selection in selections:
            for model in MODELS:
                subset = compare(args.reference_dir, args.candidate_dir, model, selection)
                print(model, selection, dict(Counter(row["status"] for row in subset)))
                for row in subset:
                    if row["status"] != "populated":
                        print("  {bin}: {count_2p5} -> {count_2p0}  ({status}, {role})".format(**row))
                rows.extend(subset)
    except (OSError, KeyError, ValueError) as exc:
        parser.exit(1, f"Comparison failed: {exc}\n")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} control-bin rows to {args.output}")


if __name__ == "__main__":
    main()
