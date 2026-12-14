# Five-threshold WPTS comparison

Run `runWptsComparison.py` from LLPCombine in a Python environment with NumPy,
PyYAML, and PyROOT. It uses `macro/bfi.py` for the current adjAmp base signal
grid, all configured data years, luminosity, and branching fractions. EOS reads
use native ROOT/XRootD. Combine is not needed. LPC is the intended production
environment; local execution also works when PyROOT can access the EOS skims.
BFI disables its optional compiled progress bar on macOS to avoid a Cling
materialization failure in that helper. Input/batch completion messages remain.
For direct BFI runs on another platform, `--no-progress` disables it explicitly.

The defaults compare 2.75, 2.5, 2.25, 2.0, and 1.75 for BigGuy and LittleGuy.
Both FullRegions and Validation configs in `config_master/adjamp/` are read.
Sensitivity scores use FullRegions. Validation supplies an additional audit
of its active controls and nominal target predictions; target data remain blinded.

## Run

```bash
python3 runWptsComparison.py --dry-run
```

```bash
python3 runWptsComparison.py --threads 8 --batch 8
```

The 2.5 reference uses the original skim flags. No complete 2.5 sidecar set is
required. The other default manifest locations, relative to LLPCombine, are:

| Cut | Manifest |
| --- | --- |
| 2.75 | `late_time_sidecars_cut2p75/sidecar_manifest.json` |
| 2.25 | `late_time_sidecars_cut2p25/sidecar_manifest.json` |
| 2.0 | `late_time_sidecars_cut2p0/sidecar_manifest.json` |
| 1.75 | `late_time_sidecars_cut1p75/sidecar_manifest.json` |

Use `--sidecar-root /path/to/parent` if those directories are elsewhere. For
an individual override, repeat `--sidecar-manifest CUT=PATH` as needed:

```bash
python3 runWptsComparison.py --sidecar-manifest 2.25=/path/to/sidecar_manifest.json
```

An explicit `2.5=PATH` override also works if a full reference sidecar set is
available. One-file sidecar verification manifests cannot cover a full run.
If downloaded manifests retain nonexistent LPC paths, the driver locates
sidecars beside their source manifest and writes relocated manifest copies
under its own output directory. It does not modify the originals or use FUSE.

Successful BFI jobs are reused only when their analysis/sample/code/manifest
fingerprints and output checksum match. Configuration snapshots and signal
coverage checks prevent silently reusing earlier selections. A failed run can
be restarted with the same command; completed matching jobs are reused.

To regenerate just the reports after all BFI jobs finish:

```bash
python3 runWptsComparison.py --from-bfi
```

Use a new `--output-dir` after selection changes, or `--force` to replace this
comparison's BFI outputs. The driver does not consume existing production
JSONs that lack its provenance metadata. `--force` does not disable blinding.
`--from-bfi` validates the sidecars and provenance but does not read EOS skims.

Optional scope controls include `--models BigGuy`, `--selection FullRegions`,
`--cuts 2.5 2.0`, `--config-dir PATH`, and `--min-events 5`.

## Predictions and sensitivity

The nominal prefit background is evaluated from the active FitConfig topology:

- Shape transfer: high-displacement anchor times source-template-bin count,
  divided by the source-anchor count. Shared anchors remain shared dependencies.
- Fixed beam-halo transfer: source count times the configured transfer factor.
- ABCD: the first two configured control counts multiplied and divided by the
  third. All components in a target bin are summed.

These equations reproduce the nominal background model without its numerical
rate floors or Asimov integer rounding. A zero denominator produces an
undefined prediction, flagged in the reports. A zero numerator gives zero
and retains the sparse-control warning. These are not postfit predictions.

For every signal point, report `S/sqrt(S+B)` per SR, per category, and using
the summed S and B for each search separately. The summed quantity is a
heuristic, not a likelihood combination. No BigGuy-plus-LittleGuy score is
formed because this driver does not establish their event independence.
Negative weighted signal yields produce an undefined score. Zero signal and
zero background produce score zero. Signal selected counts and statistical
errors are retained alongside the score, but uncertainties are not included
in the proxy. This comparison does not implement the deferred source-template
statistical model change or replace expected-limit/closure comparisons.

## Control occupancy and blinding

Only bins connected to active shape-transfer or ABCD associations are audited.
Inactive early-photon controls are excluded. Source templates, source anchors,
high-displacement normalization anchors, fixed-transfer sources, and ABCD
controls are flagged when their raw observed count is below five. A count
of five passes. Each score lists the sparse controls on which it depends.
The threshold is not a minimum requirement on predicted SR background.

The driver never supplies `--unblind` to BFI. No data selections are booked
for bins named SR, including validation targets. Inputs containing unblinded
SR counts or weights are rejected, including per-era data and unused SR bins.
Reports never include SR observed counts. The existing signal terms in SR
bins are Monte Carlo yields and remain available for sensitivity estimation.

## Output

Everything is written under the Git-ignored directory
`results_private/wpts_comparison/` unless `--output-dir` is supplied.

| File | Content |
| --- | --- |
| `summary.md` | Method, interpretation, and control-occupancy summary by cut/search/selection |
| `control_counts.csv` | Every active observed control, its roles, and low-count flag |
| `control_counts_wide.csv` | One row per control, with the five counts side by side |
| `sparse_controls.csv` | Controls below the threshold; empty when none are sparse |
| `background_predictions.csv` | Nominal target backgrounds, dependencies and undefined-prediction flags |
| `sensitivity_by_bin.csv` | Scores, signal yields/statistics and dependencies for each SR and signal point |
| `sensitivity_by_category.csv` | Category sums for each signal point |
| `signal_point_summary.csv` | Search-wide summed proxy for each signal point |
| `signal_point_summary_wide.csv` | One row per search/signal point, with the five summed scores side by side |
| `best_cuts.csv` | Maxima with/without requiring contributing controls to meet the occupancy threshold |
| `comparison.json` | Machine-readable results with provenance |

Sensitivity tables include ratios to the 2.5 result where its score is
positive. Ties in `best_cuts.csv` follow the supplied cut order. Blank
threshold-passing maxima mean none of the tested cuts satisfy the control
occupancy requirement. BFI outputs live under `bfi/latecut*/`, with adjacent
`.job.json` provenance records. `cache/`, `logs/`, `manifests/`, and
`config_snapshots/` retain the intermediate products.
