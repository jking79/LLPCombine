#!/usr/bin/env python3
"""Plot expected/observed 95% CL limits versus proper decay length.

Input is the normalized JSON produced by macro/llpresults_local.py export.
This is deliberately separate from PlotLimits.py, which makes the mass maps.

    python3 macro/llpresults_local.py export config/llpresults_local.yaml -o results.json
    python3 macro/PlotCtauLimits.py results.json --output-dir plots/ctau_limits
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

try:
    from limit_tools import gluino_xsec, squark_xsec
except ImportError:
    gluino_xsec, squark_xsec = {}, {}


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")


def mass_filter(text: str) -> tuple[int, int, int]:
    try:
        parts = tuple(int(x.strip()) for x in text.split(","))
    except ValueError as exc:
        raise argparse.ArgumentTypeError("mass point must be mParent,mN2,mN1") from exc
    if len(parts) != 3:
        raise argparse.ArgumentTypeError("mass point must be mParent,mN2,mN1")
    return parts


def xsec_fb(signal: str, parent_mass: int | float) -> float | None:
    table = gluino_xsec if signal.startswith("gogo") else squark_xsec if signal.startswith("sqsq") else {}
    value = table.get(int(parent_mass))
    return float(value) * 1000.0 if value is not None else None


def records_from_file(path: Path) -> list[dict[str, Any]]:
    payload = json.loads(path.read_text())
    if not isinstance(payload, dict) or payload.get("schema") != "llpcombine-analysis-results" or payload.get("schema_version") != 1:
        raise ValueError(f"Unsupported results JSON schema: {path}")
    rows = []
    for run in payload.get("runs", []):
        for row in run.get("records", []):
            enriched = dict(row)
            enriched.setdefault("run", run.get("label", "run"))
            rows.append(enriched)
    return rows


def select_records(rows: list[dict[str, Any]], args: argparse.Namespace) -> list[dict[str, Any]]:
    selected = []
    for row in rows:
        if args.run and row.get("run") not in args.run:
            continue
        if args.model and row.get("model") not in args.model:
            continue
        if args.br and row.get("br") not in args.br:
            continue
        mass = tuple(int(float(x)) for x in row.get("mass", []))
        if args.mass_point and mass not in args.mass_point:
            continue
        if not row.get("limits"):
            continue
        ctau = float(row.get("ctau_cm", 0))
        if ctau <= 0:
            print(f"Skipping nonpositive cτ in {row.get('signal_point')}: {ctau}", file=sys.stderr)
            continue
        selected.append(row)
    return selected


def context_label(row: dict[str, Any]) -> str:
    pieces = [str(row.get(k)) for k in ("model", "selection", "skim_set", "years") if row.get(k) not in (None, "", "unknown")]
    return " / ".join(pieces) if pieces else str(row.get("run", "run"))


def limit_values(row: dict[str, Any], unit: str) -> dict[str, float]:
    values = {k: float(v) for k, v in row["limits"].items() if v is not None}
    if unit == "r":
        return values
    scale = xsec_fb(str(row.get("signal", "")), row.get("m_parent", row.get("mass", [0])[0]))
    if scale is None:
        raise ValueError(f"No theory cross section available for {row.get('signal')} m={row.get('m_parent')}; use --unit r")
    return {key: value * scale for key, value in values.items()}


def label_mass(row: dict[str, Any]) -> str:
    mass = row.get("mass", [row.get("m_parent"), row.get("m_n2"), row.get("m_n1")])
    return f"mParent={mass[0]} GeV, mN2={mass[1]} GeV, mN1={mass[2]} GeV"


def finish_axis(ax: Any, unit: str) -> None:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$c\tau$ [cm]")
    ax.set_ylabel("95% CL upper limit on signal strength r" if unit == "r" else r"95% CL upper limit on $\sigma$ [fb]")
    ax.grid(True, which="both", alpha=0.18)


def cms_label(ax: Any, row: dict[str, Any]) -> None:
    ax.text(0.02, 1.02, "CMS Preliminary", transform=ax.transAxes, ha="left", va="bottom", fontweight="bold")
    lumi = row.get("lumi_fb")
    if lumi is not None:
        ax.text(0.98, 1.02, f"{float(lumi):.2f} fb$^{{-1}}$", transform=ax.transAxes, ha="right", va="bottom")


def plot_brazil(rows: list[dict[str, Any]], output: Path, args: argparse.Namespace) -> None:
    rows = sorted(rows, key=lambda r: float(r["ctau_cm"]))
    ctaus = np.asarray([float(row["ctau_cm"]) for row in rows])
    values = [limit_values(row, args.unit) for row in rows]
    fig, ax = plt.subplots(figsize=(8.5, 7.2))
    ax.fill_between(
        ctaus,
        [v.get("exp-2", np.nan) for v in values],
        [v.get("exp+2", np.nan) for v in values],
        color="#f4d03f", label="Expected ±2σ",
    )
    ax.fill_between(
        ctaus,
        [v.get("exp-1", np.nan) for v in values],
        [v.get("exp+1", np.nan) for v in values],
        color="#58b368", label="Expected ±1σ",
    )
    med = [v.get("exp0", np.nan) for v in values]
    ax.plot(ctaus, med, color="black", marker="o", linewidth=1.8, label="Expected median")
    if not args.expected_only:
        obs = [v.get("obs", np.nan) for v in values]
        if any(np.isfinite(x) for x in obs):
            ax.plot(ctaus, obs, color="#d62728", marker="o", linestyle="--", linewidth=1.5, label="Observed")
    finish_axis(ax, args.unit)
    first = rows[0]
    ax.set_title(f"{first.get('signal')} {first.get('br')}\n{label_mass(first)}", pad=26)
    cms_label(ax, first)
    ax.legend(frameon=False, loc="best")
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)


def plot_median_overlay(
    rows: list[dict[str, Any]], output: Path, args: argparse.Namespace, legend_key: str, title: str
) -> None:
    fig, ax = plt.subplots(figsize=(8.5, 7.2))
    by_label: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        by_label[str(row.get(legend_key, ""))].append(row)
    ax.clear()
    for label, points in sorted(by_label.items()):
        points.sort(key=lambda r: float(r["ctau_cm"]))
        vals = [limit_values(r, args.unit).get("exp0") for r in points]
        valid = [(float(r["ctau_cm"]), v) for r, v in zip(points, vals) if v is not None and v > 0]
        if valid:
            ax.plot([p[0] for p in valid], [p[1] for p in valid], marker="o", label=label)
    finish_axis(ax, args.unit)
    ax.set_title(f"{title}\n{label_mass(rows[0])}", pad=26)
    cms_label(ax, rows[0])
    ax.legend(frameon=False, loc="best")
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)


def make_plots(rows: list[dict[str, Any]], args: argparse.Namespace) -> int:
    groups: dict[tuple[Any, ...], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        key = (
            row.get("run"), row.get("model"), row.get("selection"), row.get("skim_set"), row.get("years"),
            row.get("br"), row.get("signal"), tuple(row.get("mass", [])),
        )
        groups[key].append(row)
    count = 0
    for key, points in groups.items():
        run, model, selection, skim, years, br, signal, mass = key
        stem = "_".join(safe_name(str(x)) for x in (run, br, signal, *mass))
        plot_brazil(points, args.output_dir / f"{stem}_ctau.{args.format}", args)
        count += 1

    if args.overlay_by_br:
        overlay_groups: dict[tuple[Any, ...], list[dict[str, Any]]] = defaultdict(list)
        for row in rows:
            key = (row.get("model"), row.get("selection"), row.get("skim_set"), row.get("years"),
                   row.get("signal"), tuple(row.get("mass", [])))
            overlay_groups[key].append(row)
        for key, points in overlay_groups.items():
            if len({r.get("br") for r in points}) < 2:
                continue
            model, selection, skim, years, signal, mass = key
            stem = "BRoverlay_" + "_".join(safe_name(str(x)) for x in (model, selection, skim, signal, *mass))
            plot_median_overlay(points, args.output_dir / f"{stem}_ctau.{args.format}", args, "br",
                                f"{model} {selection} {skim}: BR comparison")
            count += 1

    if args.overlay_by_run:
        overlay_groups = defaultdict(list)
        for row in rows:
            key = (row.get("model"), row.get("selection"), row.get("br"), row.get("signal"),
                   tuple(row.get("mass", [])))
            overlay_groups[key].append(row)
        for key, points in overlay_groups.items():
            if len({r.get("run") for r in points}) < 2:
                continue
            model, selection, br, signal, mass = key
            stem = "RunOverlay_" + "_".join(safe_name(str(x)) for x in (model, selection, br, signal, *mass))
            plot_median_overlay(points, args.output_dir / f"{stem}_ctau.{args.format}", args, "run",
                                f"{model} {selection} {br} {signal}: production comparison")
            count += 1
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("results_json", type=Path, help="normalized JSON from llpresults_local.py export")
    parser.add_argument("--output-dir", type=Path, default=Path("plots/ctau_limits"))
    parser.add_argument("--format", choices=("pdf", "png"), default="pdf")
    parser.add_argument("--unit", choices=("r", "fb"), default="r")
    parser.add_argument("--expected-only", action="store_true", help="omit observed limit curve")
    parser.add_argument("--run", action="append", help="run label filter; repeatable")
    parser.add_argument("--model", action="append", help="model filter (BigGuy/LittleGuy); repeatable")
    parser.add_argument("--br", action="append", help="branching-ratio label filter; repeatable")
    parser.add_argument("--mass-point", action="append", type=mass_filter,
                        help="parent,mN2,mN1 in GeV; repeatable, e.g. 2300,1300,1000")
    parser.add_argument("--overlay-by-br", action="store_true", help="also plot median curves over BR points")
    parser.add_argument("--overlay-by-run", action="store_true", help="also compare median curves across runs")
    args = parser.parse_args()
    args.output_dir = args.output_dir.expanduser().resolve()
    try:
        rows = select_records(records_from_file(args.results_json.expanduser().resolve()), args)
        if not rows:
            raise ValueError("No limit points matched the selected filters")
        count = make_plots(rows, args)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"PlotCtauLimits: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {count} cτ limit plot(s) under {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
