# Late-time reclassification sidecars

These scripts recalculate the photon-time dependent region flags from the
continuous per-photon branches in the existing `kuSkimTree`. They read skims
without changing them and write compact sidecars with one row per original
entry. The default sidecar contains only the replacement counts and event
selection flags used by the current BigGuy/LittleGuy adjAmp analysis configs.
Candidate time/phi branches are optional diagnostics.

Run in the LPC CMSSW environment where `ROOT`, `uproot`, `awkward`, `numpy`,
and PyYAML are available. Remote skim reads use Uproot's native XRootD source
with the installed XRootD Python bindings; the separate `fsspec-xrootd` plugin
is not required. Generate the input lists directly from the selected
AnalysisConfig sample keys and `src/SampleTool.cpp`:

```bash
python3 macro/makeLateTimeInputList.py --config config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml --config config_adjAmp/BigGuy_NonCompressed_Validation_AnalysisConfig.yaml --config config_adjAmp/LittleGuy_Compressed_FullRegions_AnalysisConfig.yaml --config config_adjAmp/LittleGuy_Compressed_Validation_AnalysisConfig.yaml --sample-tool src/SampleTool.cpp --output skim_files_validation.txt --filename MET_Run2016B-ver2_HIPM_UL2016_MiniAODv2-v2__SVHPM100_MiniAODv2_v34__fullskim_adjampres.root
python3 macro/makeLateTimeInputList.py --config config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml --config config_adjAmp/BigGuy_NonCompressed_Validation_AnalysisConfig.yaml --config config_adjAmp/LittleGuy_Compressed_FullRegions_AnalysisConfig.yaml --config config_adjAmp/LittleGuy_Compressed_Validation_AnalysisConfig.yaml --sample-tool src/SampleTool.cpp --output skim_files.txt
```

The limited validation list uses Run2016B-ver2 (344,834 entries in the LPC check) as a one-file
smoke check. The complete list deduplicates the configured data and signal
files across configs. The current AnalysisConfigs do not specify a background
MC sample; those are therefore not included. A plain input list has one
explicit local or `root://` skim path per line; comments beginning with `#`
are ignored.

First make reference sidecars using the skimmer's current 2.5 boundary. Include
candidate diagnostics for the reproduction check:

```bash
python3 macro/makeLateTimeSidecars.py --input-list skim_files_validation.txt --output-dir late_time_sidecars_ref25_ver2 --late-cut 2.5 --include-diagnostics
```

Then make a report over every file in the manifest:

```bash
python3 macro/verifyLateTimeSidecar.py --manifest late_time_sidecars_ref25_ver2/sidecar_manifest.json --late-cut 2.5
```

The report writes JSON and readable text summaries in the reference sidecar
directory. A nonzero exit code or any mismatched count/flag means the port must
be corrected before the alternate boundary is used.

After the reference check passes, make compact sidecars at 2.0:

```bash
python3 macro/makeLateTimeSidecars.py --input-list skim_files.txt --output-dir late_time_sidecars_cut2p0 --late-cut 2.0
```

The producer writes `sidecar_manifest.json`, mapping each input skim to its
sidecar. A readable, schema-compatible empty skim (such as Run2016B-ver1) gets a
zero-row sidecar with the normal branch definitions and an ordinary manifest record
with `entries: 0`. Keep this file in the production list for BFI. Reference
verification reports empty pairs separately and requires at least one populated
pair for an overall PASS. Branches at 2.0 are named with a `latecut_2_` prefix; for example,
`latecut_2_passNPhoGe1SelectionLateNotBHTightIsoSR`. The `_source_entry`
branch records the source row number, so a consumer must preserve the exact
per-file entry ordering when joining the sidecar. Output names include a hash
of the source path to avoid collisions between identically named files.

The updated `bfi.py` accepts the manifest, attaches each sidecar to the
matching skim as a ROOT friend tree, and redirects supported timing-dependent
branches in the existing AnalysisConfig to their `latecut_<cut>_` sidecar
branches. Use a separate output directory so the existing BFI JSON is kept:

```bash
python3 macro/bfi.py --sidecar-manifest late_time_sidecars_cut2p0/sidecar_manifest.json --threads 8 --batch 8 -o json_latecut2p0 config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml
```

The manifest must cover every configured data, background, and signal skim
file. A one-file sidecar list is only for the initial sidecar reproduction
check, not for a full-config BFI run. The sidecar mode uses a separate cache
namespace based on the manifest and sidecar file state.

For the 94-input AdjAmp production, check the completed manifest on LPC, then
use the sidecar-aware workflow. Each invocation processes BigGuy and LittleGuy.

```bash
python3 macro/makeLateTimeSidecars.py --input-list skim_files.txt --output-dir late_time_sidecars_cut2p0 --late-cut 2.0 --check-manifest
python3 runLLPWorkflow.py -FullComboAdjAmp --sidecar-manifest late_time_sidecars_cut2p0/sidecar_manifest.json --bfi-only
python3 runLLPWorkflow.py -FullComboAdjAmp --sidecar-manifest late_time_sidecars_cut2p0/sidecar_manifest.json --from-bfi
```

Use `-ValidateComboAdjAmp` for the validation configs. Omit both stage flags
to run through all stages. BFI writes to `json_latecut2p0/`, BF appends
`_latecut2p0` to the datacard directory, and the full-region limit summary
inherits that tag. Add `--dry-run` to preview the workflow commands.
`--from-bfi` uses the existing JSONs in the selected output directory; rerun
BFI if the input sidecars or analysis selections have changed.

The workflow reads the timing boundary from the manifest. Each threshold uses
its own JSON directory, datacard suffix, limit-summary suffix, and workflow-log
tag. The existing 2.0 names remain `json_latecut2p0/` and `_latecut2p0`.
For example, a 2.75 manifest uses `json_latecut2p75/` and `_latecut2p75`.
The BFI JSON basename is unchanged inside that threshold-specific directory.
No YAML edits are required to select the alternate timing flags.

For a WPTS scan, read each skim once with `--late-cuts`. Each cut gets its own
directory and `sidecar_manifest.json`. Pass the parent directory to
`runWptsComparison.py --sidecar-root`. The scan uses stored flags at 2.5.

```bash
python3 macro/makeLateTimeSidecars.py --input-list skim_files.txt --output-dir late_time_sidecars_masterMix --late-cuts 2.75 2.25 2.0 1.75 --resume --xrootd-timeout 120
```

After the writers exit, repeat the command to resume each cut from its own
manifest. Replace `--resume` with `--check-manifest` to check all four sets.
For a single cut, `--late-cut` writes directly into `--output-dir`.

Preview the corresponding workflow, then run the BFI stage for both searches:

```bash
python3 runLLPWorkflow.py -FullComboAdjAmp --sidecar-manifest late_time_sidecars_masterMix/late_time_sidecars_cut2p75/sidecar_manifest.json --dry-run
python3 runLLPWorkflow.py -FullComboAdjAmp --sidecar-manifest late_time_sidecars_masterMix/late_time_sidecars_cut2p75/sidecar_manifest.json --bfi-only
```

Use `--from-bfi` to continue that same threshold through BF, FitDiagnostics,
and limits after reviewing the yields. Replace `-FullComboAdjAmp` with
`-ValidateComboAdjAmp` for validation. Substitute the other manifest directories
to process their thresholds. Omitting the stage flags runs all stages. Existing
output checks still apply independently to each timing threshold.

## Stored WPTS comparison

The data and signal AdjAmp skims were produced with WPTS 2.5. Use
`--stored-wpts-2p5` to read their stored flags without attaching sidecars.
This is a naming and provenance option, not a reclassification.
It writes `json_stored2p5/` and appends `_stored2p5` to card and limit
names. The untagged and sidecar outputs remain separate.

```bash
python3 runLLPWorkflow.py -FullComboAdjAmp --stored-wpts-2p5 --dry-run
python3 runLLPWorkflow.py -FullComboAdjAmp --stored-wpts-2p5 --threads 8 --batch 8
python3 runLLPWorkflow.py -ValidateComboAdjAmp --stored-wpts-2p5 --threads 8 --batch 8
```

The workflow uses the current AdjAmp YAMLs and stored flags for data and signal.
FullRegions signal-region observations remain blinded. No extra sidecars or
timing audit are required.

The cτ scan uses a separate default directory with the same option:

```bash
python3 runCtauLimitScan.py prepare --stored-wpts-2p5 --threads 8 --batch 8
python3 runCtauLimitScan.py limits --stored-wpts-2p5
```

Review `ctau_scan_vAdjAmp_AllYears_Z50G50_stored2p5/reliability_decisions.json`
between stages. The generated results manifest in that directory can be
exported separately from the 2.25 scan.

After validation cards are built, run the masked fits and one background-only
validation GoF per model. Use the matching tagged card sets throughout.

```bash
python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears_stored2p5 --model BigGuy --mask all_validation --robust-hesse
python3 runMaskedFitDiagnostics.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears_stored2p5 --model LittleGuy --mask all_validation
python3 runValidationGOF.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears_stored2p5 --model BigGuy --signal-point gogoGZ_2300_1300_1000_10
python3 runValidationGOF.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears_stored2p5 --model LittleGuy --signal-point gogoGZ_2300_1300_1000_10
python3 runSignificanceAndGOF.py datacards_BigGuy_NonCompressed_FullRegions_vAdjAmp_AllYears_stored2p5
python3 runSignificanceAndGOF.py datacards_LittleGuy_Compressed_FullRegions_vAdjAmp_AllYears_stored2p5
python3 macro/llpresults_local.py export config/llpresults_local_stored2p5_with_quality.yaml -o results_private/stored2p5/analysis_results.json
```

Create the parent directory for the export first. The quality manifest requires
the significance and validation GoF summaries. The simpler
`config/llpresults_local_stored2p5.yaml` omits them. Add
`--mask shape_transfer` or `--mask delayed_photon_abcd` in separate
masked-fit runs if focused fits are wanted. Use `--profile-abcd-only` with
`--mask all_validation` to produce asymmetric interval JSONs for the
profile plotting configs after the masked fits.

Mass-plane maps can be written to their own directory with
`macro/PlotLimits.py --output-dir plots/limits_stored2p5`. Use one input
JSON per map and `--ctau 10` or `--ctau 50`. The default is 10 cm.
