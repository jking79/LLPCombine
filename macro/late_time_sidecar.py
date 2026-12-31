#!/usr/bin/env python3
"""Recompute photon timing region flags from the continuous per-photon skim branches.

This is a post-skim calculation. It deliberately writes only event-level
selection results and a source-entry index; it never copies the original skim.
The implementation follows the timing-dependent logic in
KUCMSAodSkimmer_Photons.cc. The ordinary photon-ID and prompt-isolation counts
are read from the source tree because they do not depend on lateTimeCut.
"""

from __future__ import annotations

import math
from typing import Dict

import awkward as ak
import numpy as np


TREE_NAME = "kuSkimTree"
EARLY_TIME_CUT = -2.5
EARLY_BH_TIME_CUT = -3.0
SPIKE_TIME_VETO = -10.0

INPUT_BRANCHES = [
    "baseLinePhoton_WTimeSig",
    "baseLinePhoton_Phi",
    "baseLinePhoton_isoANNScore",
    "baseLinePhoton_beamHaloCNNScore",
    "nBaseLinePhotons",
    "nblEq1MedIsoPhotons", "nblEq1TightIsoPhotons",
    "nblEq2MedIsoPhotons", "nblEq2TightIsoPhotons",
    "nblValEq1MedIsoPhotons", "nblValEq1TightIsoPhotons",
    "nblValEq2MedIsoPhotons", "nblValEq2TightIsoPhotons",
]

# This flag has no original skim branch. The verifier uses the explicit
# v54 expression on stored counts and the compressed candidate as reference.
MIX_PHOTON = "passNPhoGe1SelectionCompLateSignal"
BOOL_OUTPUTS = [
    MIX_PHOTON,
    "passNPhoGe1SelectionEarlyBeamHaloCR",
    "passNPhoGe1SelectionLateBeamHaloCR",
    "passNPhoGe1SelectionEarlyNotBHCR",
    "passNPhoGe1SelectionEarlyMedIsoCR",
    "passNPhoGe1SelectionLateMedIsoCR",
    "passNPhoGe1SelectionEarlyTightIsoCR",
    "passNPhoGe1SelectionLateNotBHTightIsoSR",
    "passNPhoGe1SelectionCompEarlyBeamHaloCR",
    "passNPhoGe1SelectionCompLateBeamHaloCR",
    "passNPhoGe1SelectionCompEarlyNotBHCR",
    "passNPhoGe1SelectionCompEarlyMedIsoCR",
    "passNPhoGe1SelectionCompLateMedIsoCR",
    "passNPhoGe1SelectionCompEarlyTightIsoCR",
    "passNPhoGe1SelectionCompLateNotBHTightIsoSR",
    "passNPhoGe1SelectionLateSignal",
    "passNPhoGe1SelectionEarlyBeamHaloValCR",
    "passNPhoGe1SelectionLateBeamHaloValCR",
    "passNPhoGe1SelectionEarlyNotBHValCR",
    "passNPhoGe1SelectionEarlyMedIsoValCR",
    "passNPhoGe1SelectionLateMedIsoValCR",
    "passNPhoGe1SelectionEarlyTightIsoValCR",
    "passNPhoGe1SelectionLateNotBHTightIsoValSR",
    "passNPhoEq1SelectionPromptMedIsoCR",
    "passNPhoEq2SelectionPromptMedIsoCR",
    "passNPhoEq2SelectionCompPromptMedIsoCR",
    "passNPhoEq1SelectionPromptTightIsoSR",
    "passNPhoEq2SelectionPromptTightIsoSR",
    "passNPhoEq2SelectionCompPromptTightIsoSR",
    "passNPhoEq1SelectionPromptMedIsoValCR",
    "passNPhoEq2SelectionPromptMedIsoValCR",
    "passNPhoEq2SelectionCompPromptMedIsoValCR",
    "passNPhoEq1SelectionPromptTightIsoValSR",
    "passNPhoEq2SelectionPromptTightIsoValSR",
    "passNPhoEq2SelectionCompPromptTightIsoValSR",
]

COUNT_OUTPUTS = ["nblNonpromptPhotons", "nblPromptPhotons"]
TIME_OUTPUTS = [
    "bh_tagged_lead_timesig", "bh_tagged_lead_phi",
    "nptightisonotbh_tagged_lead_timesig", "nptightisonotbh_tagged_lead_phi",
    "npmedisonotbh_tagged_lead_timesig",
    "bh_taggedcomp_lead_timesig", "bh_taggedcomp_lead_phi",
    "nptightisonotbh_taggedcomp_lead_timesig", "nptightisonotbh_taggedcomp_lead_phi",
    "npmedisonotbh_taggedcomp_lead_timesig",
    "val_bh_tagged_lead_timesig", "val_nptightisonotbh_tagged_lead_timesig",
    "val_npmedisonotbh_tagged_lead_timesig",
]

COMPARE_BRANCHES = COUNT_OUTPUTS + [name for name in BOOL_OUTPUTS if name != MIX_PHOTON] + TIME_OUTPUTS


def open_uproot(path, **options):
    """Open a ROOT file with Uproot's native XRootD source for root:// URLs.

    Uproot's default handler routes root:// through fsspec and therefore needs
    the separate fsspec-xrootd plugin. LPC has the XRootD Python bindings, so
    select Uproot's direct XRootD source explicitly instead.
    """
    import uproot

    path = str(path)
    if path.startswith("root://"):
        try:
            from uproot.source.xrootd import XRootDSource
        except ImportError as exc:
            raise RuntimeError(
                "Cannot read %s: this Uproot installation lacks its native "
                "XRootD source. Use the LPC CMSSW Python environment with the "
                "XRootD Python bindings; fsspec-xrootd is not used." % path
            ) from exc
        options["handler"] = XRootDSource
    return uproot.open(path, **options)


def _numpy(x, dtype=None):
    values = ak.to_numpy(ak.fill_none(x, 0)) if isinstance(x, ak.Array) else np.asarray(x)
    return values.astype(dtype, copy=False) if dtype is not None else values


def _count(mask):
    return ak.sum(ak.values_astype(mask, np.int32), axis=1)


def _candidate(times, phis, select, late_cut):
    """Skimmer's first-candidate rule: use first selected; replace with first delayed
    candidate only when the current choice is prompt. Input photon order is preserved.
    """
    selected_t = times[select]
    selected_p = phis[select]
    delayed = (selected_t < EARLY_TIME_CUT) | (selected_t >= late_cut)
    first_t = ak.firsts(selected_t, axis=1)
    first_p = ak.firsts(selected_p, axis=1)
    delayed_t = ak.firsts(selected_t[delayed], axis=1)
    delayed_p = ak.firsts(selected_p[delayed], axis=1)
    has_delayed = ak.num(selected_t[delayed], axis=1) > 0
    first_is_prompt = ak.fill_none((first_t >= EARLY_TIME_CUT) & (first_t < late_cut), False)
    replace = first_is_prompt & has_delayed
    chosen_t = ak.where(replace, delayed_t, first_t)
    chosen_p = ak.where(replace, delayed_p, first_p)
    return (ak.fill_none(chosen_t, -999.0), ak.fill_none(chosen_p, -999.0))


def _phi_window(phi):
    return ((phi < 0.1) & (phi > -0.1)) | ((math.pi - 0.1) < phi) | (phi < (-math.pi + 0.1))


def cut_prefix(late_cut: float) -> str:
    token = ("%.6g" % late_cut).replace("-", "m").replace(".", "p")
    return "latecut_" + token + "_"


def calculate(arrays, entry_start: int, late_cut: float) -> Dict[str, np.ndarray]:
    times = arrays["baseLinePhoton_WTimeSig"]
    phis = arrays["baseLinePhoton_Phi"]
    iso = arrays["baseLinePhoton_isoANNScore"]
    bh_score = arrays["baseLinePhoton_beamHaloCNNScore"]
    bh = bh_score > 0.917252
    not_bh = bh_score <= 0.18523645

    # Fail loudly if the skim has inconsistent jagged-array lengths.
    for name in ("baseLinePhoton_Phi", "baseLinePhoton_isoANNScore",
                 "baseLinePhoton_beamHaloCNNScore"):
        if not bool(ak.all(ak.num(arrays[name], axis=1) == ak.num(times, axis=1))):
            raise ValueError("Photon-array lengths disagree for " + name)
    if not bool(ak.all(ak.num(times, axis=1) == arrays["nBaseLinePhotons"])):
        raise ValueError("baseLinePhoton_WTimeSig length does not match nBaseLinePhotons")

    np_mask = (times < EARLY_TIME_CUT) | (times >= late_cut)
    prompt_mask = ~np_mask
    n_nonprompt = _count(np_mask)
    n_prompt = _count(prompt_mask)
    has_nonprompt = n_nonprompt > 0

    tight = iso >= 0.91
    med = iso < 0.91
    tight_comp = iso >= 0.98
    med_comp = iso < 0.98
    val_tight = (iso >= 0.4) & (iso < 0.7)
    val_med = iso < 0.4

    n_bh = _count(bh & tight)
    n_notbh_tight = _count(not_bh & tight)
    n_notbh_med = _count(not_bh & med)
    n_bh_comp = _count(bh & tight_comp)
    n_notbh_tight_comp = _count(not_bh & tight_comp)
    n_notbh_med_comp = _count(not_bh & med_comp)
    n_val_bh = _count(bh & val_tight)
    n_val_notbh_tight = _count(not_bh & val_tight)
    n_val_notbh_med = _count(not_bh & val_med)

    bh_t, bh_p = _candidate(times, phis, bh & tight, late_cut)
    notbh_t, notbh_p = _candidate(times, phis, not_bh & tight, late_cut)
    notbh_med_t, _ = _candidate(times, phis, not_bh & med, late_cut)
    bh_comp_t, bh_comp_p = _candidate(times, phis, bh & tight_comp, late_cut)
    notbh_comp_t, notbh_comp_p = _candidate(times, phis, not_bh & tight_comp, late_cut)
    notbh_med_comp_t, _ = _candidate(times, phis, not_bh & med_comp, late_cut)
    val_bh_t, _ = _candidate(times, phis, bh & val_tight, late_cut)
    val_notbh_t, _ = _candidate(times, phis, not_bh & val_tight, late_cut)
    val_notbh_med_t, _ = _candidate(times, phis, not_bh & val_med, late_cut)

    in_bh_phi = _phi_window(bh_p)
    in_notbh_phi = _phi_window(notbh_p)
    in_bh_comp_phi = _phi_window(bh_comp_p)
    in_notbh_comp_phi = _phi_window(notbh_comp_p)

    # Counts used by prompt selections are invariant under lateTimeCut.
    nbase = arrays["nBaseLinePhotons"]
    n_eq1_med = arrays["nblEq1MedIsoPhotons"]
    n_eq1_tight = arrays["nblEq1TightIsoPhotons"]
    n_eq2_med = arrays["nblEq2MedIsoPhotons"]
    n_eq2_tight = arrays["nblEq2TightIsoPhotons"]
    n_eq2_med_comp = _count(iso < 0.96)
    n_eq2_tight_comp = _count(iso >= 0.96)
    n_val_eq1_med = arrays["nblValEq1MedIsoPhotons"]
    n_val_eq1_tight = arrays["nblValEq1TightIsoPhotons"]
    n_val_eq2_med = arrays["nblValEq2MedIsoPhotons"]
    n_val_eq2_tight = arrays["nblValEq2TightIsoPhotons"]
    n_val_eq2_med_comp = _count(iso < 0.5)
    n_val_eq2_tight_comp = _count((iso >= 0.5) & (iso < 0.96))

    conditions = {
        "passNPhoGe1SelectionEarlyBeamHaloCR": (n_bh > 0) & has_nonprompt & (bh_t < EARLY_BH_TIME_CUT) & (bh_t >= SPIKE_TIME_VETO) & (bh_p != -999) & in_bh_phi,
        "passNPhoGe1SelectionLateBeamHaloCR": (n_bh > 0) & has_nonprompt & (bh_t >= late_cut),
        "passNPhoGe1SelectionEarlyNotBHCR": has_nonprompt & (n_bh == 0) & (n_notbh_tight > 0) & (notbh_t < EARLY_BH_TIME_CUT) & (notbh_t >= SPIKE_TIME_VETO) & (notbh_p != -999) & ~in_notbh_phi,
    }
    conditions.update({
        "passNPhoGe1SelectionEarlyMedIsoCR": has_nonprompt & (n_bh == 0) & (n_notbh_tight == 0) & (n_notbh_med > 0) & (notbh_med_t >= EARLY_BH_TIME_CUT) & (notbh_med_t < EARLY_TIME_CUT),
        "passNPhoGe1SelectionLateMedIsoCR": has_nonprompt & (n_bh == 0) & (n_notbh_tight == 0) & (n_notbh_med > 0) & (notbh_med_t >= late_cut),
        "passNPhoGe1SelectionEarlyTightIsoCR": has_nonprompt & (n_bh == 0) & (n_notbh_tight > 0) & (notbh_t >= EARLY_BH_TIME_CUT) & (notbh_t < EARLY_TIME_CUT) & (notbh_p != -999) & ~in_notbh_phi,
        "passNPhoGe1SelectionLateNotBHTightIsoSR": has_nonprompt & (n_bh == 0) & (n_notbh_tight > 0) & (notbh_t >= late_cut),
        "passNPhoGe1SelectionCompEarlyBeamHaloCR": (n_bh_comp > 0) & has_nonprompt & (bh_comp_t < EARLY_BH_TIME_CUT) & (bh_comp_t >= SPIKE_TIME_VETO) & (bh_comp_p != -999) & in_bh_comp_phi,
        "passNPhoGe1SelectionCompLateBeamHaloCR": (n_bh_comp > 0) & has_nonprompt & (bh_comp_t >= late_cut),
        "passNPhoGe1SelectionCompEarlyNotBHCR": has_nonprompt & (n_bh_comp == 0) & (n_notbh_tight_comp > 0) & (notbh_comp_t < EARLY_BH_TIME_CUT) & (notbh_comp_t >= SPIKE_TIME_VETO) & (notbh_comp_p != -999) & ~in_notbh_comp_phi,
        "passNPhoGe1SelectionCompEarlyMedIsoCR": has_nonprompt & (n_bh_comp == 0) & (n_notbh_tight_comp == 0) & (n_notbh_med_comp > 0) & (notbh_med_comp_t >= EARLY_BH_TIME_CUT) & (notbh_med_comp_t < EARLY_TIME_CUT),
        "passNPhoGe1SelectionCompLateMedIsoCR": has_nonprompt & (n_bh_comp == 0) & (n_notbh_tight_comp == 0) & (n_notbh_med_comp > 0) & (notbh_med_comp_t >= late_cut),
        "passNPhoGe1SelectionCompEarlyTightIsoCR": has_nonprompt & (n_bh_comp == 0) & (n_notbh_tight_comp > 0) & (notbh_comp_t >= EARLY_BH_TIME_CUT) & (notbh_comp_t < EARLY_TIME_CUT) & (notbh_comp_p != -999) & ~in_notbh_comp_phi,
        "passNPhoGe1SelectionCompLateNotBHTightIsoSR": has_nonprompt & (n_bh_comp == 0) & (n_notbh_tight_comp > 0) & (notbh_comp_t >= late_cut),
        MIX_PHOTON: has_nonprompt & (n_notbh_tight_comp > 0) & (notbh_comp_t >= late_cut),
        "passNPhoGe1SelectionLateSignal": has_nonprompt & (n_notbh_tight > 0) & (notbh_t >= late_cut),
        "passNPhoGe1SelectionEarlyBeamHaloValCR": (n_val_bh > 0) & has_nonprompt & (val_bh_t < EARLY_BH_TIME_CUT) & (val_bh_t != -999),
        "passNPhoGe1SelectionLateBeamHaloValCR": (n_val_bh > 0) & has_nonprompt & (val_bh_t >= late_cut),
        "passNPhoGe1SelectionEarlyNotBHValCR": has_nonprompt & (n_val_bh == 0) & (n_val_notbh_tight > 0) & (val_notbh_t < EARLY_BH_TIME_CUT) & (val_notbh_t >= SPIKE_TIME_VETO),
        "passNPhoGe1SelectionEarlyMedIsoValCR": has_nonprompt & (n_val_bh == 0) & (n_val_notbh_tight == 0) & (n_val_notbh_med > 0) & (val_notbh_med_t >= EARLY_BH_TIME_CUT) & (val_notbh_med_t < EARLY_TIME_CUT),
        "passNPhoGe1SelectionLateMedIsoValCR": has_nonprompt & (n_val_bh == 0) & (n_val_notbh_tight == 0) & (n_val_notbh_med > 0) & (val_notbh_med_t >= late_cut),
        "passNPhoGe1SelectionEarlyTightIsoValCR": has_nonprompt & (n_val_bh == 0) & (n_val_notbh_tight > 0) & (val_notbh_t >= EARLY_BH_TIME_CUT) & (val_notbh_t < EARLY_TIME_CUT),
        "passNPhoGe1SelectionLateNotBHTightIsoValSR": has_nonprompt & (n_val_bh == 0) & (n_val_notbh_tight > 0) & (val_notbh_t >= late_cut),
        "passNPhoEq1SelectionPromptMedIsoCR": (n_nonprompt == 0) & (n_bh == 0) & (nbase == 1) & (n_eq1_med == 1),
        "passNPhoEq2SelectionPromptMedIsoCR": (n_nonprompt == 0) & (n_bh == 0) & (nbase == 2) & (n_eq2_med >= 1),
        "passNPhoEq2SelectionCompPromptMedIsoCR": (n_nonprompt == 0) & (n_bh == 0) & (nbase == 2) & (n_eq2_med_comp >= 1),
        "passNPhoEq1SelectionPromptTightIsoSR": (n_nonprompt == 0) & (n_bh == 0) & (nbase == 1) & (n_eq1_med == 0) & (n_eq1_tight == 1),
        "passNPhoEq2SelectionPromptTightIsoSR": (n_nonprompt == 0) & (n_bh == 0) & (nbase == 2) & (n_eq2_med == 0) & (n_eq2_tight >= 1),
        "passNPhoEq2SelectionCompPromptTightIsoSR": (n_nonprompt == 0) & (n_bh == 0) & (nbase == 2) & (n_eq2_med_comp == 0) & (n_eq2_tight_comp >= 1),
        "passNPhoEq1SelectionPromptMedIsoValCR": (n_nonprompt == 0) & (n_val_bh == 0) & (nbase == 1) & (n_val_eq1_med == 1),
        "passNPhoEq2SelectionPromptMedIsoValCR": (n_nonprompt == 0) & (n_val_bh == 0) & (nbase == 2) & (n_val_eq2_med >= 1),
        "passNPhoEq2SelectionCompPromptMedIsoValCR": (n_nonprompt == 0) & (n_val_bh == 0) & (nbase == 2) & (n_val_eq2_med_comp >= 1),
        "passNPhoEq1SelectionPromptTightIsoValSR": (n_nonprompt == 0) & (n_val_bh == 0) & (nbase == 1) & (n_val_eq1_med == 0) & (n_val_eq1_tight == 1),
        "passNPhoEq2SelectionPromptTightIsoValSR": (n_nonprompt == 0) & (n_val_bh == 0) & (nbase == 2) & (n_val_eq2_med == 0) & (n_val_eq2_tight >= 1),
        "passNPhoEq2SelectionCompPromptTightIsoValSR": (n_nonprompt == 0) & (n_val_bh == 0) & (nbase == 2) & (n_val_eq2_med_comp == 0) & (n_val_eq2_tight_comp >= 1),
    })

    selected = {
        "bh_tagged_lead_timesig": bh_t,
        "bh_tagged_lead_phi": bh_p,
        "nptightisonotbh_tagged_lead_timesig": notbh_t,
        "nptightisonotbh_tagged_lead_phi": notbh_p,
        "npmedisonotbh_tagged_lead_timesig": notbh_med_t,
        "bh_taggedcomp_lead_timesig": bh_comp_t,
        "bh_taggedcomp_lead_phi": bh_comp_p,
        "nptightisonotbh_taggedcomp_lead_timesig": notbh_comp_t,
        "nptightisonotbh_taggedcomp_lead_phi": notbh_comp_p,
        "npmedisonotbh_taggedcomp_lead_timesig": notbh_med_comp_t,
        "val_bh_tagged_lead_timesig": val_bh_t,
        "val_nptightisonotbh_tagged_lead_timesig": val_notbh_t,
        "val_npmedisonotbh_tagged_lead_timesig": val_notbh_med_t,
    }

    prefix = cut_prefix(late_cut)
    out = {prefix + "source_entry": np.arange(entry_start, entry_start + len(times), dtype=np.uint64)}
    out[prefix + "nblNonpromptPhotons"] = _numpy(n_nonprompt, np.uint32)
    out[prefix + "nblPromptPhotons"] = _numpy(n_prompt, np.uint32)
    for name in BOOL_OUTPUTS:
        value = conditions[name]
        out[prefix + name] = _numpy(value, np.bool_)
    for name, value in selected.items():
        out[prefix + name] = _numpy(value, np.float32)
    return out
