# AdjAmp combined Run 2 + Run 3

The masterMix revision uses the v54 photon-only bins and the adjAmp mixed
SV selections. Use Python BFI and BF through runLLPWorkflow.py. The
--stored-wpts-2p5 option reads the stored candidate and writes separate
stored2p5_masterMix results. Mixed flags are defined in macro/mixed_selections.py.
The validation YAMLs retain positive validation flags for observed VR data.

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
