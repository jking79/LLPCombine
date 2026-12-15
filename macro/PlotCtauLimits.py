#!/usr/bin/env python3
"""Plot expected/observed 95% CL limits versus proper decay length.

Input is the normalized JSON produced by macro/llpresults_local.py export.
This is deliberately separate from PlotLimits.py, which makes the mass maps.

    python3 macro/llpresults_local.py export config/llpresults_local.yaml -o results.json
    python3 macro/PlotCtauLimits.py results.json --output-dir plots/ctau_limits
    python3 macro/PlotCtauLimits.py results.json --reliability-decisions ctau_scan/reliability_decisions.json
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

Y_AXIS_MIN = 1e-2
Y_AXIS_MAX = 1e3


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
    if row.get("_reliability_include") is False:
        return {key: np.nan for key in ("exp-2", "exp-1", "exp0", "exp+1", "exp+2", "obs")}
    values = {k: float(v) for k, v in row["limits"].items() if v is not None}
    if unit == "r":
        return values
    scale = xsec_fb(str(row.get("signal", "")), row.get("m_parent", row.get("mass", [0])[0]))
    if scale is None:
        raise ValueError(f"No theory cross section available for {row.get('signal')} m={row.get('m_parent')}; use --unit r")
    return {key: value * scale for key, value in values.items()}


def label_mass(row: dict[str, Any]) -> str:
    mass = row.get("mass", [row.get("m_parent"), row.get("m_n2"), row.get("m_n1")])
    label = f"mParent={mass[0]} GeV, mN2={mass[1]} GeV, mN1={mass[2]} GeV"
    if row.get("late_time_cut") is not None:
        label += "\n%s, WPTS boundary %g" % (row.get("model", ""), float(row["late_time_cut"]))
    return label


def finish_axis(ax: Any, unit: str) -> None:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(Y_AXIS_MIN, Y_AXIS_MAX)
    ax.set_xlabel(r"$c\tau$ [cm]")
    ax.set_ylabel("95% CL upper limit on signal strength r" if unit == "r" else r"95% CL upper limit on $\sigma$ [fb]")
    ax.grid(True, which="both", alpha=0.18)


def add_theory_lines(ax: Any, row: dict[str, Any], unit: str) -> None:
    """Add the SMS production and 6x GMSB reference used by macro/llpresults.py."""
    signal = str(row.get("signal", ""))
    mass = row.get("m_parent", row.get("mass", [0])[0])
    xsec = xsec_fb(signal, mass)
    if xsec is None:
        return

    if unit == "r":
        references = ((1.0, "#1f77b4", "SMS model ($r=1$)"),
                      (6.0, "#9467bd", "GMSB model ($r=6$)"))
    else:
        sparticle = r"$\tilde{g}\tilde{g}$" if signal.startswith("gogo") else r"$\tilde{q}\tilde{q}$"
        references = ((xsec, "#1f77b4", f"{sparticle} SMS $\\sigma_{{\\rm th}}$"),
                      (6.0 * xsec, "#9467bd", f"{sparticle} GMSB $\\sigma_{{\\rm th}}$"))

    ymin, ymax = ax.get_ylim()
    for value, color, label in references:
        if value > ymax:
            ax.plot([], [], color=color, linestyle="--", linewidth=1.5,
                    label=f"{label} (above plotted range)")
            ax.annotate("", xy=(0.985, 0.995), xytext=(0.985, 0.92), xycoords="axes fraction",
                        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.5})
        elif value < ymin:
            ax.plot([], [], color=color, linestyle="--", linewidth=1.5,
                    label=f"{label} (below plotted range)")
            ax.annotate("", xy=(0.985, 0.005), xytext=(0.985, 0.08), xycoords="axes fraction",
                        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.5})
        else:
            ax.axhline(value, color=color, linestyle="--", linewidth=1.5, label=label, zorder=2)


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
    add_theory_lines(ax, rows[0], args.unit)
    first = rows[0]
    ax.set_title(f"{first.get('signal')} {first.get('br')}\n{label_mass(first)}", pad=26)
    if args.reliability_decisions:
        ax.text(0.98, 0.02, "Reliability-excluded cτ values are left as gaps",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color="#555555")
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
        if any(r.get("_reliability_include") is False for r in points):
            if any(v is not None and np.isfinite(v) and v > 0 for v in vals):
                ax.plot([float(r["ctau_cm"]) for r in points],
                        [v if v is not None and v > 0 else np.nan for v in vals], marker="o", label=label)
        else:
            valid = [(float(r["ctau_cm"]), v) for r, v in zip(points, vals) if v is not None and v > 0]
            if valid:
                ax.plot([p[0] for p in valid], [p[1] for p in valid], marker="o", label=label)
    finish_axis(ax, args.unit)
    add_theory_lines(ax, rows[0], args.unit)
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
        if args.reliability_decisions and not any(r.get("_reliability_include") is True for r in points):
            continue
        stem = "_".join(safe_name(str(x)) for x in (model, selection, skim, years, run, br, signal, *mass))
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


def ctau_key(value: Any) -> str:
    return format(float(value), ".12g")


def base_point_key(row: dict[str, Any]) -> tuple[Any, ...]:
    return (row.get("model"), row.get("signal"), tuple(int(float(x)) for x in row.get("mass", [])),
            ctau_key(row.get("ctau_cm", 0)))


def selected_by_cli(record: dict[str, Any], args: argparse.Namespace) -> bool:
    if args.model and record.get("model") not in args.model:
        return False
    if args.br and record.get("br") not in args.br:
        return False
    mass = tuple(int(float(x)) for x in record.get("mass", []))
    if args.mass_point and mass not in args.mass_point:
        return False
    return True


def apply_reliability_decisions(rows: list[dict[str, Any]], path: Path,
                                args: argparse.Namespace) -> list[dict[str, Any]]:
    """Apply the scan's point decisions and create NaN gaps for excluded ctaus.

    With a reliability file, this call produces plots for that scan scope only.
    Per-ctau labels in the llpresults manifest are collapsed to one scan group.
    """
    payload = json.loads(path.read_text())
    if (not isinstance(payload, dict)
            or payload.get("schema") != "llpcombine-ctau-reliability-decisions"
            or payload.get("schema_version") != 1):
        raise ValueError(f"Unsupported cτ reliability decision JSON: {path}")
    scope_fields = ("selection", "skim_set", "years", "br")
    records_in_file = payload.get("records", [])
    if any(not payload.get("scan_scope", {}).get(field)
           and any(not record.get(field) for record in records_in_file) for field in scope_fields):
        raise ValueError("Reliability file lacks scan scope metadata; regenerate it with the updated runCtauLimitScan.py")
    if args.run:
        raise ValueError("--run cannot be combined with --reliability-decisions; the scan combines per-ctau run entries")
    scope = payload.get("scan_scope", {})
    decisions = [dict(scope, **record) for record in records_in_file
                 if selected_by_cli(dict(scope, **record), args)]
    if not decisions:
        raise ValueError("No reliability decisions matched the selected model/BR/mass filters")

    # Index by physical point; the scope check below protects against applying
    # a decision to a different skim set, selection, year range, or BR.
    lookup: dict[tuple[Any, ...], dict[str, Any]] = {}
    for decision in decisions:
        key = base_point_key(decision)
        if key in lookup:
            raise ValueError(f"Duplicate reliability decision for {key}")
        lookup[key] = decision

    selected_rows: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    for original in rows:
        key = base_point_key(original)
        decision = lookup.get(key)
        if decision is None:
            continue
        # Check available scope metadata so a v54/Run2/other-BR result cannot
        # accidentally inherit an AdjAmp FullRegions decision.
        mismatches = [field for field in scope_fields + ("late_time_cut", "timing_tag")
                      if decision.get(field) is not None and original.get(field) != decision[field]]
        if mismatches:
            continue
        row = dict(original)
        row["_reliability_include"] = bool(decision.get("include", False))
        row["_reliability_reasons"] = decision.get("reasons", [])
        row["run"] = payload.get("scan_label", "CtauScan")
        selected_rows.append(row)
        seen.add(key)

    # A rejected point usually has no limit file by design. Add a row with
    # empty limits so matplotlib breaks the expected bands/curve at that cτ.
    for key, decision in lookup.items():
        if key in seen:
            continue
        if decision.get("include", False):
            raise ValueError("Included point has no collected limit record: %s" % (key,))
        if args.model and decision.get("model") not in args.model:
            continue
        if args.br and decision.get("br") not in args.br:
            continue
        mass = tuple(int(float(x)) for x in decision.get("mass", []))
        if args.mass_point and mass not in args.mass_point:
            continue
        template = next((candidate for candidate in rows
                         if base_point_key(candidate)[:3] == key[:3]
                         and all(candidate.get(field) == decision.get(field)
                                 for field in scope_fields + tuple(k for k in ("late_time_cut", "timing_tag") if k in decision))), {})
        row = {
            "run": payload.get("scan_label", "CtauScan"),
            "model": decision.get("model"), "selection": decision.get("selection"),
            "skim_set": decision.get("skim_set"), "years": decision.get("years"),
            "br": decision.get("br"), "signal": decision.get("signal"),
            **{k: decision[k] for k in ("late_time_cut", "timing_tag") if k in decision},
            "mass": list(mass), "m_parent": mass[0], "m_n2": mass[1], "m_n1": mass[2],
            "ctau_cm": float(decision["ctau_cm"]), "lumi_fb": template.get("lumi_fb"),
            "signal_point": decision.get("bfi_signal"), "limits": {},
            "_reliability_include": False, "_reliability_reasons": decision.get("reasons", []),
        }
        selected_rows.append(row)
    if not selected_rows:
        raise ValueError("No limit records matched the reliability decisions")
    return selected_rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("results_json", type=Path, help="normalized JSON from llpresults_local.py export")
    parser.add_argument("--reliability-decisions", type=Path,
                        help="runCtauLimitScan.py reliability_decisions.json; plots only points marked include=true")
    parser.add_argument("--output-dir", type=Path, default=Path("plots/ctau_limits"))
    parser.add_argument("--format", choices=("pdf", "png"), default="pdf")
    parser.add_argument("--unit", choices=("r", "fb"), default="r",
                        help="plot signal strength r (default) or cross section in fb; theory lines follow the unit")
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
        if args.reliability_decisions:
            rows = apply_reliability_decisions(rows, args.reliability_decisions.expanduser().resolve(), args)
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
