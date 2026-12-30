# LLP Combine 
An RDataframe interface to go from TTree skims to combine datacards and fits

### Build instructions
BFI - can work locally just update sample tool constructor prefix accordingly (to find you files)

BFI/BF - designed for el9 on LPC due to constraints from Combine

Local BFI builds just clone and `make`

LPC build
- Use el9 .. so `ssh -Y <username>@cmslpc-el9.fnal.gov`
- We will use the most up to date architectures etc, so your profile/rc should do this:
```
export SCRAM_ARCH=el9_amd64_gcc12
source /cvmfs/cms.cern.ch/cmsset_default.sh
source /cvmfs/cms.cern.ch/crab3/crab.sh
```

The combine version is v10
https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/latest/#combine-v10-recommended-version

This combine version will use CMSSW 14 and we set it up like usual:
```
cmsrel CMSSW_14_1_0_pre4
cd CMSSW_14_1_0_pre4/src
cmsenv
git -c advice.detachedHead=false clone --depth 1 --branch v10.2.1 https://github.com/cms-analysis/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
cd HiggsAnalysis/CombinedLimit
scramv1 b clean; scramv1 b # always make a clean build
```

It may complain about gcc architecture .. we will use the el9 one because it is recommended - this is fine, ignore the message

We also will use combineHarvester for it's datacard automation API,
https://cms-analysis.github.io/CombineHarvester/

Combine harvester  also needs set up in the CMSSW src
```
git clone https://github.com/cms-analysis/CombineHarvester.git CombineHarvester
git checkout v3.0.0-pre1
scram b
```

The RDataframe framework is here,
https://github.com/Jphsx/LLPCombine
Also clone this into the CMSSW src
`git clone git@github.com:Jphsx/LLPCombine.git`


When everything is cloned and scram b'd go into the LLPCombine directory

to make the BFI executables do `make`; this builds `BFI.x` for AdjAmp and
`BFI_v54.x` from the preserved v54 SampleTool. To make the BF step do `make cmssw`.

## Optional Python workflow

The `macro/bfi.py`, `macro/bf.py`, `macro/llpcombine.py`, and `macro/llpresults.py` tools were
imported from `anazario/LLPCombine` master at `bee1e9a`. They provide a cached Python implementation
of BFI/BF, an optional runner for datacards, limits, significance, and FitDiagnostics, and tools to
compare results across runs. The existing `BFI.x`, `BF.x`, and `runLLPWorkflow.py` workflow remains
available.

On LPC, inspect the planned commands first:

```bash
python3 macro/llpcombine.py run \
  -c config_adjAmp/BigGuy_NonCompressed_FullRegions_FitConfig.yaml \
  --analysis config_adjAmp/BigGuy_NonCompressed_FullRegions_AnalysisConfig.yaml \
  --plan
```

The runner supports ctau and branching-ratio scans, Run 2/Run 3 splits, resumable stages, and result
collection. `--do fitdiag` runs FitDiagnostics on the generated cards; channel masks currently apply
to limits, not masked closure FitDiagnostics. Combine stages require the active CMSSW/Combine
environment. The Python BFI reads sample keys and file paths from this checkout's
`src/SampleTool.cpp`.

EOS skim inputs in the SampleTool use explicit `root://cmseos.fnal.gov//store/...`
URLs and are read by ROOT over XRootD; this repository does not enumerate skim
wildcards or use the `/eos` FUSE mount. Failed remote opens or missing trees now
stop BFI with the affected URL in the error. On LPC, use the CMSSW environment
that provides ROOT's XRootD support (and `xrdfs` for the wildcard-based readers
in LLPStandardPlots).

Older `LifetimeEff.py`, `RunAndCollectLimits.py`, and `limit_tools.py` versions are retained as
`*_legacy.py`. The coworker's `SampleTool.cpp` is not part of this config update. The three
config sets are kept separate: `config_master/` is the Jphsx upstream snapshot,
`config_v54/` preserves our v54 configs, and `config_adjAmp/` holds our AdjAmp
configs and closure masks. The existing v54 and AdjAmp workflow modes point to
their preserved config directories; upstream master YAMLs require a separate
review before production use.

The fit-card binary is `BF.x`.

### Combined Run 2 + Run 3 workflows

`runLLPWorkflow.py` keeps the v54 and AdjAmp products separate:

```bash
python3 runLLPWorkflow.py -FullCombo --dry-run
python3 runLLPWorkflow.py -ValidateCombo --dry-run
python3 runLLPWorkflow.py -FullComboAdjAmp --dry-run
python3 runLLPWorkflow.py -ValidateComboAdjAmp --dry-run
```

`-FullCombo` continues to use `BFI_v54.x`, `BF.x`, and the existing v54 configs.
`-ValidateCombo` uses Python `macro/bfi.py`/`macro/bf.py` with the preserved
`src/SampleTool_v54.cpp`, so validation data follow the same corrected policy as
AdjAmp. The AdjAmp flags use the parity-checked Python
`macro/bfi.py` and `macro/bf.py` with `src/SampleTool.cpp` and
`config_adjAmp/` configs. They retain separate `vAdjAmp_AllYears` JSON,
datacard, and limit names. Both paths then use the same FitDiagnostics and
limit tools. Python BFI defaults to 8 ROOT threads and batches of 8 inputs;
override them with `--threads` and `--batch`. Fast1 samples remain under
separate `gogoGZFAST*` SampleTool keys and are not selected by these workflows.

The workflow accepts `--robust-hesse` as an opt-in **FitDiagnostics** setting
for both searches. It forwards strategy 2, tolerance 0.01 and robust Hesse to
the normal `runFitDiagnostics.py` stage. `--fitdiag-shape-toys N` and
`--fitdiag-seed S` forward its resampling count and seed. These options do not
change BFI, BF or the AsymptoticLimits command. For example, preview future
FullRegions production with the current sidecars:

```bash
python3 runLLPWorkflow.py -FullComboAdjAmp --sidecar-manifest late_time_sidecars_cut2p25/sidecar_manifest.json --robust-hesse --dry-run
```

`runFitDiagnostics.py` now verifies **both** `fit_b` and `fit_s` by default:
fit status, covariance quality, finite positive-definite covariance,
floating-parameter retention, covariance warnings, and saved background-error
arrays. Fixed source bins may have zero error, but missing/nonfinite errors or
an all-zero saved band fail validation. A failed S+B fit is reported separately
from a usable background-only fit; either failure returns nonzero and stops the
workflow before limits. This is a numerical check, not a statistical-coverage
validation. The inspection requires PyROOT and NumPy in the active environment.
Robust Hesse remains off unless requested; externally supplied `covQual=-1`
matrices are accepted only with that option and the other checks passing.

To update **only FitDiagnostics on existing cards**, use the direct runner:

```bash
python3 runFitDiagnostics.py datacards_BigGuy_NonCompressed_FullRegions_vAdjAmp_AllYears_latecut2p25 --robust-hesse --force
python3 runFitDiagnostics.py datacards_LittleGuy_Compressed_FullRegions_vAdjAmp_AllYears_latecut2p25 --robust-hesse --force
```

The direct runner also accepts `--num-toys-for-shapes N` and `--seed S`.
It preserves the `fitDiagnostics_yield.root` name and writes
`fitDiagnostics_yield.checks.json` with per-fit results. New executions also
write `fitDiagnostics_yield.settings.json` with numerical settings and hashes
of the card, ROOT file and log. Existing outputs are rechecked, rather than
accepted just because a file exists. Legacy settings are marked unrecorded;
requesting new options or encountering mismatched provenance requires `--force`.

Use the direct runner for the diagnostic-only refresh above: the full
workflow's `--force` also rebuilds cards and replaces their prior per-point
outputs, including masked-fit and GoF files. A future complete production uses
the workflow option; it is not necessary to rebuild BFI/cards to update an
existing FitDiagnostics result.

### Validation closure fits with held-out channels

The four master Validation analysis YAMLs explicitly set
`analysis.data_blinding: validation`. Python BFI counts the real data in their
20 BigGuy / 12 LittleGuy target bins. It checks that every accepting selection
path requires a positive `ValCR`/`ValSR` flag and that no full-SR flag is required.
This works with the timing-sidecar aliases. FullRegions configs retain the
default SR blinding; **do not use `--unblind` for validation production**.

Python BFI writes provenance under `blinding_metadata/` beside its output JSONs.
The validation workflow checks this metadata before BF, including with
`--from-bfi`, and rejects old blinded or changed JSONs. Keep that subdirectory
when copying BFI results. Cached actual counts remain usable; previously blinded
VR targets are newly scheduled for counting. `--continue` will not certify an
old validation JSON without the matching provenance.

After updating code/configs, regenerate the validation BFI JSONs, cards and
simultaneous FitDiagnostics. Then rerun validation masks and background-only
Validation GoF. Existing FullRegions products do not need regeneration for this
fix. Legacy `BFI.x`/`BFI_v54.x` still use the old name-based blinding; use the
Python validation workflow. See the sibling LLPStandardPlots
`docs/latecut2p25.md` for the 2.25 rerun commands.


`config_adjAmp/closure_masks.json` records the validation target
channels to mask for BigGuy and LittleGuy. Its `shape_transfer` and
`delayed_photon_abcd` masks can be run separately; `all_validation` masks both
sets together for the primary independent closure prediction. The manifest
also records the normalization anchors and control-channel prefixes that must
remain in each card. The runner checks these names against every datacard
before invoking Combine.

Run it on the validation datacards, for example:

```bash
python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears --model BigGuy --mask all_validation --dry-run
python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears --model BigGuy --mask all_validation
python3 runMaskedFitDiagnostics.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears --model LittleGuy --mask all_validation --dry-run
python3 runMaskedFitDiagnostics.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears --model LittleGuy --mask all_validation
```

The runner builds/reuses `workspace_with_channel_masks.root`, runs the
background-only `FitDiagnostics` fit (`--skipSBFit`), and writes
`fitDiagnostics_masked_<mask>.root` plus a matching log in each signal-point
directory. Existing unmasked `fitDiagnostics_yield.root` files are not
overwritten. Use `--force` to rebuild and rerun; `--dry-run` checks each card
and prints commands without creating outputs.

Robust Hesse is an explicit production option in **this same runner**. For
BigGuy `all_validation`, opt into the tested minimizer strategy 2, tolerance
0.01 and `--robustHesse 1` combination:

```bash
python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears_latecut2p25 --model BigGuy --mask all_validation --robust-hesse --force
```

Without `--robust-hesse`, the original fitting settings are retained. The
option is available for other models/masks when explicitly requested; the
numerical comparison so far was for the representative BigGuy all-validation
fit. Opt-in fits check the saved `fit_b`, positive-definite covariance, floating
parameter retention, logged mask assignments and nonzero target errors. An
externally supplied robust covariance (`covQual=-1`) is accepted only with the
option enabled and the other checks passing. A dropped parameter or covariance
warning makes the run fail even when Combine exits zero. Settings, input hashes
and the inspection are saved beside the production ROOT file in
`fitDiagnostics_masked_<mask>.settings.json`. Existing outputs without matching
settings cannot silently satisfy a new option; use `--force` to regenerate them.

The optional ABCD band-stability check also runs through the primary script:

```bash
python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears_latecut2p25/gogoGZ_2300_1300_1000_10 --model BigGuy --mask all_validation --robust-hesse --band-check-only
```

This runs three seeds (`12345 23456 34567`) at each of two covariance-resampling
counts (`2000 10000`). It compares all delayed-photon ABCD targets, including the
sparse bins, and leaves the production FitDiagnostics file alone. From a whole
card set it checks just `gogoGZ_2300_1300_1000_10`; select another point with
`--band-check-point`. Use `--check-abcd-bands` to run production fits plus that
one representative stability check. The selected mask must hold out every ABCD
target (`all_validation` or `delayed_photon_abcd`). These resampling draws
evaluate covariance-derived prediction errors and are separate from GoF toys.

### Asymmetric masked ABCD intervals

Sparse ABCD ratios can have unstable Gaussian-resampling RMS errors even with
a sound covariance. The primary runner can instead profile their positive
Poisson control rates and existing BH nuisance terms. Every ABCD target must
remain masked (`all_validation` or `delayed_photon_abcd`). The card is checked
for likelihood factorization; unsupported shared parameters, shape templates,
additional constraints or boundary-limited control maxima fail explicitly.
Target observations never enter this calculation, and no priors or template
counting uncertainties are added.

For copied cards, run locally or on LPC without rerunning the existing fits:

```bash
python3 runMaskedFitDiagnostics.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears_latecut2p25 --model BigGuy --mask all_validation --profile-abcd-only
python3 runMaskedFitDiagnostics.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears_latecut2p25 --model LittleGuy --mask all_validation --profile-abcd-only
```

This writes `abcd_profile_intervals_all_validation.json` and `.csv` next to the
representative card `gogoGZ_2300_1300_1000_10`, preserving all FitDiagnostics and
workspace files. Use `--profile-point` or pass a point directory to select
another card. For focused closure, repeat with `--mask delayed_photon_abcd`;
the filenames include the mask. `--profile-abcd` adds the same representative
interval step to normal production. `--profile-channels` optionally restricts
the targets. Matching existing JSONs are reused; `--force` replaces them.

The default interval uses the one-parameter asymptotic likelihood-ratio cutoff
`DeltaNLL=0.5` (68.27%); `--profile-cl` changes the confidence level. This is not
an exact sparse-count coverage construction. JSON records the card and manifest
hashes, masks, controls, likelihood cutoff and conditional endpoint solutions.
The separate LLPStandardPlots `*_latecut2p25_profile.yaml` configs read these
JSONs, verify their provenance and masked-fit central values, and draw different
lower/upper errors in both the ABCD yield and ratio panels. The existing plotting
configs retain their covariance-error display.

| Option | Purpose |
|---|---|
| `--num-toys-for-shapes N` | Production resampling count, mapped to Combine's `--numToysForShapes`; default remains 200 |
| `--seed N` | Production seed; default remains Combine's 123456 |
| `--band-toys 2000 10000` | Resampling counts used only by the stability check; at least two distinct positive counts |
| `--band-seeds 12345 23456 34567` | Seeds used only by the check; at least two distinct positive seeds |
| `--band-relative-tolerance 0.10` | Configurable diagnostic threshold for largest-count seed spread and changes of median error between counts |
| `--band-central-tolerance 0.0001` | Maximum relative change of the fitted central predictions across check runs |

Check outputs are under the representative point's
`band_stability_<mask>/toys_<N>/seed_<S>/`, with separate ROOT files, logs and
input/command metadata. `band_stability_summary.json`, `.csv` and `.md` at the
top of that directory give the per-target results. `band_stability_trials.csv`
also lists each seed/count/target separately. Matching completed check runs can
be reused; mismatched/partial outputs require `--force`. An invalid fit,
missing grid point, unstable band or changing central prediction returns a
nonzero exit status. The default 10% error-spread threshold is a configurable
diagnostic choice, not a physics-validated acceptance criterion. A stable result
does not establish Gaussian coverage of a sparse nonlinear ABCD ratio. Review
that case before choosing the production resampling count or final intervals.

### Optional expected significance and goodness of fit

Run these as additional products after datacard generation. The script accepts
one signal-point directory or a whole BigGuy/LittleGuy datacard set:

```bash
python3 runSignificanceAndGOF.py datacards_BigGuy_NonCompressed_FullRegions_vAdjAmp_AllYears --dry-run
python3 runSignificanceAndGOF.py datacards_BigGuy_NonCompressed_FullRegions_vAdjAmp_AllYears --n-toys 1000
python3 runSignificanceAndGOF.py datacards_LittleGuy_Compressed_FullRegions_vAdjAmp_AllYears --products significance
```

By default it runs expected significance (`Significance -t -1
--expectSignal=1`) only. The saturated per-point GOF remains available as an
explicit diagnostic with `--products significance,gof` or `--products gof`.
That GOF uses frequentist toys, compares the observed saturated statistic with
the toy right tail, and reports the finite-toy estimate `(N_tail + 1) /
(N_toys + 1)`. It leaves signal strength floating, following Combine's
default. Use `runValidationGOF.py` below for the model-level background-only
validation GoF.

Each requested product receives a uniquely named ROOT output and log. When
per-point GOF is requested, the script also writes `gof_saturated.pdf`. The
set-level `significance_gof_summary.json` and `.csv` record whichever products
were selected. The JSON includes a schema version and optional provenance;
pass `--analysis-label`, `--analysis-config`, `--fit-config`, and `--skim-set`
to record those values. Existing ROOT outputs are reused; pass `--force` to
rerun them. Choose either or both products with `--products significance,gof`;
use `--seed` to change the optional per-point GOF toy seed.

### One background-only validation GoF per model

For the validation-region goodness-of-fit result, run one test for BigGuy and
one for LittleGuy. `runValidationGOF.py` selects one explicit signal-point card
as a carrier for the shared validation likelihood, checks that the observations
and background model match across every card in that model's grid, and fixes
the signal strength to `r=0` for both the observed statistic and frequentist
toys. It uses the ordinary unmasked validation cards; the `all_validation`
mask belongs to the held-out closure fits and is not used here.

From LLPCombine in the LPC CMSSW/Combine environment:

```bash
python3 runValidationGOF.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears --model BigGuy --signal-point gogoGZ_2300_1300_1000_10 --dry-run
python3 runValidationGOF.py datacards_BigGuy_NonCompressed_Validation_vAdjAmp_AllYears --model BigGuy --signal-point gogoGZ_2300_1300_1000_10
python3 runValidationGOF.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears --model LittleGuy --signal-point gogoGZ_2300_1300_1000_10 --dry-run
python3 runValidationGOF.py datacards_LittleGuy_Compressed_Validation_vAdjAmp_AllYears --model LittleGuy --signal-point gogoGZ_2300_1300_1000_10
```

Each invocation runs one observed test and one toy ensemble (1000 toys by
default). Use `--n-toys` and `--seed` to configure the ensemble. The script
writes its ROOT files and logs beside the representative card, and a model-level
PDF, JSON, and CSV summary in the validation card-set directory. The background
equivalence audit is required by default; `--skip-background-check` is an
explicit override. These two tests provide the model-level validation GoF
result. Continue to use `runSignificanceAndGOF.py --products significance` if
expected significance is wanted for every signal point.

### Local result collection and cτ limit curves

`macro/llpresults_local.py` leaves the imported `macro/llpresults.py` intact.
It reads current `RunAndCollectLimits.py` JSON and optional
`runSignificanceAndGOF.py` summaries, joins those records by signal point, and
can also include the model-level validation GoF summaries from
`runValidationGOF.py`. Set `validation_gof` on each Validation run in the YAML
manifest after the corresponding summary exists; it remains separate from the
SMS point rows. The example manifest shows the current vAdjAmp BigGuy/LittleGuy
full and validation sets:

```bash
cp config/llpresults_local.example.yaml config/llpresults_local.yaml
python3 macro/llpresults_local.py list config/llpresults_local.yaml
python3 macro/llpresults_local.py table config/llpresults_local.yaml --csv results_private/results.csv
python3 macro/llpresults_local.py export config/llpresults_local.yaml -o results_private/analysis_results.json
```

Add each GOF summary and BFI JSON path to the manifest after those files are
available. For the sparse-bin audit:

```bash
python3 macro/llpresults_local.py audit config/llpresults_local.yaml --output-dir sparse_bin_audit
```

The audit reports zero/negative nominal card background rates, available
prefit/postfit `total_background` predictions, empty or low-effective-count
MC support from BFI JSON, and low-count control bins. It distinguishes a zero
observation from a zero prediction, uses a configurable effective-count cutoff
(default 10) and control-count cutoff (default 5), and never removes bins.
BFI MC support checks are unavailable for sets without background-MC entries
in their BFI JSON; data-driven control counts and fit predictions are still
reported separately.

`macro/PlotCtauLimits.py` is separate from `PlotLimits.py` and consumes the
normalized export to make one expected-only Brazil curve per signal mass
point. It can also make median expected overlays across BR points or runs:

```bash
python3 macro/PlotCtauLimits.py results_private/analysis_results.json --output-dir plots/ctau_limits
python3 macro/PlotCtauLimits.py results_private/analysis_results.json --br Z50G50 --unit fb --overlay-by-run
python3 macro/PlotCtauLimits.py results_private/analysis_results.json --overlay-by-br
```

For the lifetime scan, pass its reliability decisions file. The plotter joins
decisions to points using model, signal, mass, cτ, BR, skim set, selection,
and years. It combines the scan's per-cτ limit summaries into one curve, omits
points with `include: false`, and leaves gaps at those lifetimes rather than
connecting across them:

```bash
python3 macro/PlotCtauLimits.py results_private/analysis_results.json \
  --reliability-decisions ../LLPCombine/ctau_scan_vAdjAmp_AllYears_Z50G50/reliability_decisions.json \
  --output-dir plots/ctau_limits_vAdjAmp
```

When this option is used, plots are restricted to the scan scope in the
reliability file. If an included point has no collected limit record, the
plotter stops with an error instead of silently drawing an incomplete curve.

It plots the cτ points present in the inputs; it does not extrapolate between
them. The `fb` unit uses the cross sections in `macro/limit_tools.py` and
requires a supported signal mass. Matplotlib and NumPy are required for the
plotter.

### Cτ limit scan with reliability review

`runCtauLimitScan.py` prepares lifetime-reweighted BFI JSONs with the Python
`macro/bfi.py`, measures the SR efficiency and effective statistics with
`macro/LifetimeEff.py`, and writes a review file before making cards or running
limits. The default target set is 0.1, 1, 5, 10, 20, 30, 40, 50, 100, 150, and
300 cm. The 0.1 cm target is automatically included only for mass points with
a generated 0.1 cm sample and only if it passes the usual reliability checks;
the decision file records missing native sources. Other target lifetimes retain
the existing pointwise reliability policy. The default `--source-method mixed`
combines the available generated lifetime samples for each mass point and year.
Use `--source-method single` to
reproduce the previous nearest-source scan. Mixed runs use a `_mixed` output
suffix and record every contributing source in each BFI `.signorm.json` file.
Its initial decision policy excludes a point if aggregate SR
`N_eff < 3` or aggregate SR efficiency `< 1e-6`; the named `default` profile
keeps those thresholds configurable in one place in the script.

Run the stages from the LLPCombine checkout on LPC, first in the active
CMSSW/Combine environment:

```bash
python3 runCtauLimitScan.py prepare --dry-run
python3 runCtauLimitScan.py prepare --threads 8 --batch 8
```

Review `ctau_scan_vAdjAmp_AllYears_Z50G50_mixed/reliability_decisions.csv` and
`reliability_decisions.json`. The JSON's `auto_include` records the threshold
decision; edit `include` to set the final point-by-point choice. Then build
cards and run Combine limits only for included points:

```bash
python3 runCtauLimitScan.py limits --dry-run
python3 runCtauLimitScan.py limits
```

The scan stores BFI JSONs, efficiency summaries, datacards, logs, and collected
limits below `ctau_scan_vAdjAmp_AllYears_Z50G50_mixed/`, separate from the standard
production outputs. Combine and ROOT are needed for the `limits` stage. The
reliability checks are aggregate SR checks; individual channel statistics and
large upward lifetime-reweighting warnings are recorded for review but do not
automatically exclude a point.

For the **adjAmp WPTS 2.25** scan, supply the timing sidecar manifest as an
option. Run from `LLPCombine` on LPC:

```bash
python3 runCtauLimitScan.py prepare --sidecar-manifest late_time_sidecars_cut2p25/sidecar_manifest.json --threads 8 --batch 8 --dry-run
```

```bash
python3 runCtauLimitScan.py prepare --sidecar-manifest late_time_sidecars_cut2p25/sidecar_manifest.json --threads 8 --batch 8
```

The manifest's threshold determines the default directory name,
`ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25_mixed/`. The driver forwards the
manifest to Python BFI for both current adjAmp FullRegions analysis configs.
The default lifetime grid and mixed source weighting also apply to this production.
Review that directory's `reliability_decisions.csv` and edit the JSON `include`
choices if needed. Then run:

```bash
python3 runCtauLimitScan.py limits --sidecar-manifest late_time_sidecars_cut2p25/sidecar_manifest.json
```

For the stored WPTS 2.5 comparison, use `--stored-wpts-2p5` with `prepare`.
Its default scan directory is `ctau_scan_vAdjAmp_AllYears_Z50G50_stored2p5_mixed/`.
After reviewing decisions, run `limits` with the same flag. Earlier scans remain
available under their existing directories.

An explicit `--output-dir` can be used on both stages. The limits stage also
accepts just that directory and inherits the saved timing selection. It does
not reread skims or require access to the sidecar ROOT files. It verifies the
prepared timing identity and config hashes before building the cards. Passing
a different timing manifest for an existing scan is rejected. `prepare --force`
recomputes the BFI JSONs and refreshes decisions; it does not retain manual
`include` edits. BFI's selection cache remains available. Rerunning `limits`
rebuilds the selected cards and their limit results.

Successful limits production writes `llpresults_local_ctau_scan.yaml` **inside
the scan directory**, with paths relative to it. Export and plot from
`LLPCombine` either on LPC or after copying the scan directory locally:

```bash
python3 macro/llpresults_local.py export ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25_mixed/llpresults_local_ctau_scan.yaml -o ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25_mixed/analysis_results.json
```

```bash
python3 macro/PlotCtauLimits.py ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25_mixed/analysis_results.json --reliability-decisions ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25_mixed/reliability_decisions.json --output-dir ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25_mixed/plots
```

This produces one curve per search and mass point with at least one included
result. WPTS 2.25 is retained in the result metadata and plot context. Timing
metadata must match the reliability file, and excluded lifetimes leave gaps.
Observed curves are omitted; use `--unit fb` to plot cross-section limits. The
shared y-axis range remains 0.01 to 1000, with the existing
SMS and GMSB reference lines. Copy the whole scan directory back for review,
including BFI and efficiency summaries, decisions, cards, limit ROOT files and
JSONs, the generated results YAML, logs and any plots. No Validation fits or
GoF products are required for this scan. Without `--sidecar-manifest`, the
original default scan and timing selections stored in the skims are used.

For an expected mass-plane map at a particular lifetime, `macro/PlotLimits.py`
accepts `--ctau` in cm and defaults to 10. For example, add `--ctau 50` to make
the map at 50 cm. Rerun the command once per lifetime; each map is labeled and
named with its selected cτ.

### Workflow TLDR;
- main.cpp is where BFI's are set up
  - load all the necessary bkgs and signals from sample tool
  - define strings to create (cut) your signal bin
  - `BFI->ReportRegions(0)` launches the event loop
  - Write the results to a json
- JSON is the intermediate BFI format
  - the JSON mapping is dictionary-like BINNAME[ PROCESS[ YIELDS]]
  - the process are background or signal by name
  - the yields are a vector of 3 quantities, {base_events, weighted_events, statistical_error}
- BFmain.cpp is what sets up datacards
  - define your input json and datacard output directory here
  - additional systematics can be constructed in BuildFit.cpp
  - This BF design avoids shapes templates and ROOT histograms -- we do everything by hand, which is way faster
- running combine macro
  - examples to run/collect limits and significance is in macros folder

### Implementation details and expected conventions

**Expected file formats**
Each file in sample tool will have it's own dataframe, do not combine them. If it has a different cross-section (e.g. HT slice) then it needs it's own data frame because I chose to use a constant weight when propagating statistical error. Typically you might sumW2 object with a histogram but we are avoiding ROOT for the sake of performace, thus the statistical errors are calculated by hand.

**Run2/Run3 split fits (BF fit config)**
A fit config can build one simultaneous likelihood with separate Run2 and Run3 categories:
```yaml
datasplit: run        # or omit / "none" for the unsplit fit
```
- The BFI JSON must be run-split (`samples: split: runSplit` in the analysis config), i.e. every bin exists as `<bin>_Run2` and `<bin>_Run3`. BF stops before building anything if a required bin is missing, and says when the JSON looks unsplit (or split for an unsplit fit config).
- Keep writing unsuffixed bin/channel names in the fit config; BF expands every configured bin to its `_Run2`/`_Run3` categories.
- Shape-transfer norms (`<buoy>Norm_Run2`), ABCD rateParams (`scale_<bin>_Run2`, SR formulas) and template scales are built per run from that run's yields only.
- The signal keeps one process name in both runs, so a single signal strength `r` governs both.
- Configured systematics take `split_correlation`:
  - `uncorrelated` (default when omitted): one nuisance per run, `<name>_Run2` and `<name>_Run3`
  - `correlated`: one nuisance `<name>` shared by the matching Run2 and Run3 bins
  
  In an unsplit fit the field has no effect and the nuisance keeps exactly `<name>`.
  A name containing `$BIN` already resolves per split bin, so `correlated` with `$BIN` in a run-split fit is rejected as a configuration error.

**ABCD template processes (BF fit config)**
A process in an ABCD control channel can be templated bin-by-bin from another ABCD channel:
```yaml
ABCD_fit:
  template_processes:
    - source_channel: "DelPho_TightIsoEarlyCR"
      target_channel: "DelPho_NotBHEarlyCR"
      process: "bkgprompt"
      transfer_factor: auto    # or a number, e.g. 0.8
```
Each target bin `i` gets `process` with rate = data yield of source bin `i`, scaled by the rateParam `scale_<target_channel>_<process>` (with a `_Run2`/`_Run3` suffix in a run-split fit) initialized to the transfer factor. Each target bin's data is decomposed before any ABCD rateParam is created:

    template = TF * source,   residual = target - template,   template + residual = target

and the target channel's ABCD process (and every SR prediction that uses it) is initialized from the residual, with exactly one `scale_<target bin>` rateParam per bin. The transfer factor is computed separately for each run. `auto` is the smallest target/source data-yield ratio over the target bins, ignoring bins with zero source yield (it fails if every source bin is empty), so no residual is negative. A numeric transfer factor that makes any residual negative is rejected with the split, bins and yields. In a data-driven asimov fit the target observation stays the original data (template + residual) and each ABCD SR observation is the sum of its background predictions.

At most one entry may target a given `target_channel` (the data-driven model supports one template per target channel); different target channels may each have their own template. The target channel must be a control region of exactly one ABCD process, and each target bin needs a source bin with the same index.

**Signal file format and naming conventions**
Both BFI and BF expect signals to be 1 file per grid point with the signal name (process name) and mass information in the file name. These get parsed and passed into JSON/datacards with the common tool header `BuildFitTools.h`.

**Event loop design philosophy**
The way we calculate the amount of weighted events in  a bin is by creating the event weight branch in the dataframe and then summing the event weights in that bin. In principle SFs and corrections can be applied in the same way: just add a new branch that creates a new SF weight, multiply evtWt and SFevtwt into a new branch newEvtWt. Now the number of events in the bin will be the sum over newEvtWt branch.

**Obey RDataFrame lazy execution**
The Filters book operations (bin creation) on the dataframe but the result of that operation isn't acquired until an action on the dataframe is executed. Action happens when you dereference a result, triggering the event loop. After the event loop  the result ptrs that hold what you want to filter (or count or sum etc.) will be populated. Don't trigger multiple event loops, the run time will blow up

