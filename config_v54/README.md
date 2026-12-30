# v54 configurations

The selections and fit settings follow Jphsx master at 2b14132. The combined
configs use MET16, MET17, MET18 and MET22 through MET26, 444.6691074 fb⁻¹
and the v54_AllYears output names. The single-run variants keep their own
samples and luminosities. The pre-update set is in commit c6d712d.

Use runLLPWorkflow.py -FullCombo for FullRegions and -ValidateCombo for
Validation. Both use the stored v54 timing at 2.5. FullRegions blinds SR data.
The combined Validation configs use data_blinding: validation to count the
actual VR targets. The top-level BigGuy Run2Only and Run3Only YAMLs are legacy direct-cut files.
The independent era workflows use the Run2Only/ and Run3Only/ subdirectories.
Each mirrors the combined selections and fit definitions, with era-specific
data, luminosity and output names. Use --years run2 or --years run3 for
either v54 workflow. The default --years all selects the combined configs.

For a BFI-only audit from the repository root, run:

    python3 runLLPWorkflow.py -FullCombo --years run2 --bfi-only
    python3 macro/llpresults_local.py audit config_v54/Run2Only/audit_full.yaml --output-dir results_private/v54_Run2Only/sparse_bin_audit

For Run 3 use run3 and Run3Only. Each audit reads the two FullRegions BFI
JSONs and checks active controls, including normalization anchors. To run
validation masks or GoF, pass the corresponding subdirectory's closure_masks.json.

LittleGuy FullRegions and Validation use two delayed-photon bins, with
RISR in [0.4, 0.75) and [0.75, infinity). The validation fit retains the
validation photon flags and actual VR observations. Both use a 0.3 halo
transfer. The unused BHEarlyCR10 control follows the same upper bin edge
as the other delayed-photon cells, correcting the stale b10 alias in master.
Pass --manifest config_v54/closure_masks.json to runMaskedFitDiagnostics.py
and runValidationGOF.py for v54 validation cards.

BigGuy Validation carries the upstream ratio_denom entry. The current Python
builder uses the ordered channel association, predicting the prompt yield as
Ch16 × Ch17 / Ch15. The C++ builder reads ratio_denom but does not use it.
