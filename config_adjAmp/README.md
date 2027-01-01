# AdjAmp combined and single-era fits

The masterMix revision uses the v54 photon-only bins and the adjAmp mixed
SV selections. Use Python BFI and BF through runLLPWorkflow.py. The
--stored-wpts-2p5 option reads the stored candidate and writes separate
stored2p5_masterMix results. Mixed flags are defined in macro/mixed_selections.py.
The validation YAMLs retain positive validation flags for observed VR data.

## Independent Run 2 and Run 3 fits at WPTS 2.5

Use `--years run2` or `--years run3` to select the corresponding `Run2Only`
or `Run3Only` directory. Each uses the same masterMix selections and unsplit
gogoGZ grid, scaled to the period's data luminosity. This assumes the same
signal acceptance in the two periods. FullRegions uses the stored 2.5 flags.
Validation requires the 2.5 sidecars to correct the original gogoGZ validation
flags. The signal-region observations stay blinded in FullRegions.

    python3 runLLPWorkflow.py -FullComboAdjAmp --years run2 --stored-wpts-2p5 --bfi-only
    python3 macro/llpresults_local.py audit config_adjAmp/Run2Only/audit_full.yaml --output-dir results_private/adjAmp_Run2Only_stored2p5_masterMix/sparse_bin_audit
    python3 runLLPWorkflow.py -ValidateComboAdjAmp --years run2 --sidecar-manifest late_time_sidecars_ref25_masterMix/sidecar_manifest.json --bfi-only

Repeat with `run3` and `Run3Only`. After reviewing the BFI counts, replace
`--bfi-only` with `--from-bfi --robust-hesse --continue-on-fit-failure` to
produce the cards and fits. FullRegions also collects limits. The JSON filenames
include the era, and the card and limit names also include the timing tag.

With the current skims, Run 2 BigGuy FullRegions stops at card building.
Ch8 bin 11 has Ch16, Ch17 and Ch15 counts of 10, 0 and 0, so the ABCD
Asimov prediction is undefined. Run the Run 2 FullRegions BFI and audit for
both searches, then use `--model LittleGuy` with `--from-bfi` to build the
LittleGuy cards independently. Resolve the BigGuy binning or background
model before producing Run 2 BigGuy limits. For Run 2 and Run 3 Validation,
use the period-specific mask manifest and GoF settings below.

For masks and validation GoF, use `--manifest config_adjAmp/Run2Only/closure_masks.json`
or the corresponding Run3Only manifest. Set `--years Run2Only` or `--years Run3Only`
on runValidationGOF.py to record the period in its summary.

Before production, run the reference audit from LLPCombine in CMSSW:

    python3 macro/makeLateTimeSidecars.py --input-list skim_files.txt --output-dir late_time_sidecars_ref25_masterMix --late-cut 2.5 --include-diagnostics --resume --xrootd-timeout 300
    python3 macro/verifyLateTimeSidecar.py --manifest late_time_sidecars_ref25_masterMix/sidecar_manifest.json --late-cut 2.5 --audit-adjamp --xrootd-timeout 300

The audit checks all SampleTool entries, alignment, the compressed no-veto
photon flag against the v54 expression, and the mixed SV classifications.
Review the separate data and signal summaries. An overall failure can include
pre-existing timing flag mismatches even if the new mixed flags pass.
The 2.5 reference is an audit product. A later alternate timing run needs
fresh sidecars containing the new flag.

The upstream Jphsx configs live separately in config_master/.
