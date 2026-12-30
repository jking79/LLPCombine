# v54 configurations

The selections and fit settings follow Jphsx master at 2b14132. The combined
configs use MET16, MET17, MET18 and MET22 through MET26, 444.6691074 fb⁻¹
and the v54_AllYears output names. The single-run variants keep their own
samples and luminosities. The pre-update set is in commit c6d712d.

Use runLLPWorkflow.py -FullCombo for FullRegions and -ValidateCombo for
Validation. Both use the stored v54 timing at 2.5. FullRegions blinds SR data.
The combined Validation configs use data_blinding: validation to count the
actual VR targets. The standalone Run2Only and Run3Only files use older
direct cuts and are separate from the combined validation workflow.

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
