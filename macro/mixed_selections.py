"""Derived event flags for the adjAmp mixed channels.

The original skims supply the candidate at WPTS 2.5. At other thresholds
the aligned photon sidecar supplies the same logical flag. SVs are independent
of the timing choice. Keep the original validation flags in the YAMLs.
"""

MIX_PHOTON = "passNPhoGe1SelectionCompLateSignal"
MIX_PHOTON_INPUTS = ("nblNonpromptPhotons", "nblNotBHPhotonsComp",
                     "nptightisonotbh_taggedcomp_lead_timesig")
STORED_PHOTON = "(nblNonpromptPhotons > 0) && (nblNotBHPhotonsComp > 0) && (nptightisonotbh_taggedcomp_lead_timesig >= 2.5)"

HAD_450 = "ROOT::VecOps::Any((HadronicSV_passHadronicID == 1) && (HadronicSV_dxySig >= 450))"
MIX_HIGH = (
    "ROOT::VecOps::Any((HadronicSV_passHadronicID == 1) && (HadronicSV_mass >= 15) && (HadronicSV_dxySig >= 400))"
    " || ROOT::VecOps::Any(((LeptonicSV_passElectronID == 1) || (LeptonicSV_passMuonID == 1))"
    " && (LeptonicSV_mass >= 10) && (LeptonicSV_dxySig >= 500))"
)
HAD_ELIGIBLE = "(passNHadGe1SelectionLowDxySigCR || passNHadGe1SelectionHighDxySigSR)"
MIX_ELIGIBLE = "(passNSVGe1SelectionLowDxySigCR || passNSVGe1SelectionHighDxySigSR)"
SV_FLAGS = {
    "passSVDelayedCR": HAD_ELIGIBLE + " && !(" + HAD_450 + ")",
    "passSVDelayedSR": HAD_ELIGIBLE + " && (" + HAD_450 + ")",
    "passMixDelSVCR": MIX_ELIGIBLE + " && !(" + MIX_HIGH + ")",
    "passMixDelSVSR": MIX_HIGH,
}
STORED_FLAGS = {**SV_FLAGS, MIX_PHOTON: STORED_PHOTON}


def inputs(names):
    """Dependencies for the stored event flags, including the skim eligibility flags."""
    result = set()
    if MIX_PHOTON in names:
        result.update(MIX_PHOTON_INPUTS)
    if names.intersection(SV_FLAGS):
        result.update(("HadronicSV_passHadronicID", "HadronicSV_dxySig"))
    if names.intersection(("passSVDelayedCR", "passSVDelayedSR")):
        result.update(("passNHadGe1SelectionLowDxySigCR", "passNHadGe1SelectionHighDxySigSR"))
    if names.intersection(("passMixDelSVCR", "passMixDelSVSR")):
        result.update(("HadronicSV_mass", "LeptonicSV_passElectronID", "LeptonicSV_passMuonID",
                       "LeptonicSV_mass", "LeptonicSV_dxySig"))
    if "passMixDelSVCR" in names:
        result.update(("passNSVGe1SelectionLowDxySigCR", "passNSVGe1SelectionHighDxySigSR"))
    return result


def define_rdf(df, names):
    """Define only the flags requested by this set of cuts."""
    for name, expression in STORED_FLAGS.items():
        if name in names:
            df = df.Define(name, expression)
    return df


def array_flags(arrays, names):
    """Equivalent event masks for the array plotter and reference audit."""
    import awkward as ak
    import numpy as np

    def vertices(name):
        values = arrays[name]
        if isinstance(values, np.ndarray) and values.dtype == object:
            return ak.Array(values.tolist())
        return ak.Array(values)

    out = {}
    if MIX_PHOTON in names:
        out[MIX_PHOTON] = ((arrays["nblNonpromptPhotons"] > 0)
                           & (arrays["nblNotBHPhotonsComp"] > 0)
                           & (arrays["nptightisonotbh_taggedcomp_lead_timesig"] >= 2.5))
    if names.intersection(SV_FLAGS):
        had = vertices("HadronicSV_passHadronicID") == 1
        dxy = vertices("HadronicSV_dxySig")
        if names.intersection(("passSVDelayedCR", "passSVDelayedSR")):
            high = ak.to_numpy(ak.any(had & (dxy >= 450), axis=1))
            eligible = np.logical_or(arrays["passNHadGe1SelectionLowDxySigCR"], arrays["passNHadGe1SelectionHighDxySigSR"])
            out["passSVDelayedCR"] = eligible & ~high
            out["passSVDelayedSR"] = eligible & high
        if names.intersection(("passMixDelSVCR", "passMixDelSVSR")):
            lep = (vertices("LeptonicSV_passElectronID") == 1) | (vertices("LeptonicSV_passMuonID") == 1)
            high_had = had & (vertices("HadronicSV_mass") >= 15) & (dxy >= 400)
            high_lep = lep & (vertices("LeptonicSV_mass") >= 10) & (vertices("LeptonicSV_dxySig") >= 500)
            high = ak.to_numpy(ak.any(high_had, axis=1) | ak.any(high_lep, axis=1))
            out["passMixDelSVSR"] = high
            if "passMixDelSVCR" in names:
                eligible = np.logical_or(arrays["passNSVGe1SelectionLowDxySigCR"], arrays["passNSVGe1SelectionHighDxySigSR"])
                out["passMixDelSVCR"] = eligible & ~high
    return {name: np.asarray(out[name], dtype=bool) for name in names}
