"""Output isolation and CLI checks that do not require ROOT, EOS, or Combine."""

import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from dataclasses import replace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import runLLPWorkflow as workflow


class SidecarWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.manifest = Path(self.directory.name) / "sidecar_manifest.json"

    def write_manifest(self, cut):
        self.manifest.write_text(json.dumps({
            "format_version": 1, "tree_name": "kuSkimTree", "late_time_cut": cut,
        }))

    def invoke(self, *args):
        output = io.StringIO()
        with patch.object(sys, "argv", ["runLLPWorkflow.py", *map(str, args)]):
            with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
                result = workflow.main()
        return result, output.getvalue()

    def test_threshold_outputs_and_stages(self):
        paths = set()
        for cut, tag in ((2.0, "latecut2p0"), (2.75, "latecut2p75"),
                         (2.25, "latecut2p25"), (1.75, "latecut1p75")):
            self.write_manifest(cut)
            for mode in ("-FullComboAdjAmp", "-ValidateComboAdjAmp"):
                for stage in (None, "--bfi-only", "--from-bfi"):
                    with self.subTest(cut=cut, mode=mode, stage=stage):
                        args = [mode, "--sidecar-manifest", self.manifest, "--dry-run"]
                        if stage:
                            args.append(stage)
                        result, text = self.invoke(*args)
                        self.assertEqual(result, 0, text)
                        self.assertEqual(text.count("BFI JSON: json_" + tag + "/"), 2)
                        self.assertEqual("macro/bfi.py" in text, stage != "--from-bfi")
                        self.assertEqual("--extra " + tag in text, stage != "--bfi-only")
                        self.assertEqual("runFitDiagnostics.py" in text, stage != "--bfi-only")
                        self.assertEqual("RunAndCollectLimits.py" in text,
                                         mode == "-FullComboAdjAmp" and stage != "--bfi-only")
                        if mode == "-FullComboAdjAmp" and stage != "--bfi-only":
                            self.assertEqual(sum(line.strip().startswith("limits JSON:")
                                                 and line.endswith("_" + tag + "_gogoGZ_limits.json")
                                                 for line in text.splitlines()), 2)
            for analysis in workflow.ADJAMP_ANALYSES["full"]:
                selected = replace(analysis, manifest=self.manifest, late_time_cut=cut)
                self.assertEqual(workflow.timing_tag(selected), tag)
                for path in (workflow.output_json_path(selected), workflow.card_root(selected),
                             workflow.limits_json(selected)):
                    self.assertNotIn(path, paths)
                    paths.add(path)

    def test_adjamp_single_era_routes_both_searches_to_distinct_outputs(self):
        self.write_manifest(2.5)
        for year, era in (("run2", "Run2Only"), ("run3", "Run3Only")):
            for mode, timing, tag in (
                ("-FullComboAdjAmp", ["--stored-wpts-2p5"], "stored2p5_masterMix"),
                ("-ValidateComboAdjAmp", ["--sidecar-manifest", self.manifest], "latecut2p5"),
            ):
                with self.subTest(year=year, mode=mode):
                    result, text = self.invoke(mode, "--years", year, *timing, "--dry-run")
                    self.assertEqual(result, 0, text)
                    self.assertEqual(text.count("config_adjAmp/" + era + "/"), 4)
                    self.assertEqual(text.count("BFI JSON: json_" + tag + "/"), 2)
                    self.assertEqual(text.count("_vAdjAmp_" + era + "_Z50G50.json"), 4)
                    self.assertEqual(text.count("_vAdjAmp_" + era + "_" + tag + "_gogoGZ_limits.json"),
                                     2 if mode == "-FullComboAdjAmp" else 0)
                    self.assertEqual(text.count("runFitDiagnostics.py datacards_"), 2)
                    self.assertNotIn("AllYears", text)
                    self.assertNotIn("--unblind", text)
                    self.assertEqual("RunAndCollectLimits.py" in text, mode == "-FullComboAdjAmp")

    def test_adjamp_single_era_requires_the_correct_timing_inputs(self):
        self.write_manifest(2.25)
        for mode, timing in (
            ("-FullComboAdjAmp", []),
            ("-ValidateComboAdjAmp", ["--stored-wpts-2p5"]),
            ("-ValidateComboAdjAmp", ["--sidecar-manifest", self.manifest]),
        ):
            result, text = self.invoke(mode, "--years", "run2", *timing, "--dry-run")
            self.assertEqual(result, 1, text)
            self.assertIn("Single-era AdjAmp", text)

    def test_invalid_cut_rejected(self):
        for cut in (None, True, "2.25", float("nan"), float("inf"), -2.5, 20):
            with self.subTest(cut=cut):
                self.write_manifest(cut)
                with self.assertRaises(workflow.WorkflowError):
                    workflow.read_sidecar_cut(self.manifest)

    def test_manifest_schema_rejected(self):
        for value in ([], {}, {"format_version": 2, "tree_name": "kuSkimTree", "late_time_cut": 2.25}):
            self.manifest.write_text(json.dumps(value))
            with self.assertRaises(workflow.WorkflowError):
                workflow.read_sidecar_cut(self.manifest)

    def test_v54_rejects_sidecars(self):
        self.write_manifest(2.25)
        result, text = self.invoke("-FullCombo", "--sidecar-manifest", self.manifest, "--dry-run")
        self.assertEqual(result, 1)
        self.assertIn("Sidecars require an AdjAmp workflow", text)

    def test_without_sidecar_keeps_original_paths(self):
        for mode in ("-FullCombo", "-ValidateCombo", "-FullComboAdjAmp", "-ValidateComboAdjAmp"):
            result, text = self.invoke(mode, "--dry-run")
            self.assertEqual(result, 0, text)
            self.assertNotIn("latecut", text)

    def test_stored_timing_is_separate_and_does_not_use_sidecars(self):
        for mode in ("-FullComboAdjAmp", "-ValidateComboAdjAmp"):
            for stage in (None, "--bfi-only", "--from-bfi"):
                args = [mode, "--stored-wpts-2p5", "--dry-run"]
                if stage:
                    args.append(stage)
                result, text = self.invoke(*args)
                self.assertEqual(result, 0, text)
                self.assertEqual(text.count("BFI JSON: json_stored2p5_masterMix/"), 2)
                self.assertNotIn("--sidecar-manifest", text)
                self.assertEqual("--extra stored2p5_masterMix" in text, stage != "--bfi-only")
                self.assertEqual("macro/bfi.py" in text, stage != "--from-bfi")
        result, text = self.invoke("-FullCombo", "--stored-wpts-2p5", "--dry-run")
        self.assertEqual(result, 1, text)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.invoke("-FullComboAdjAmp", "--stored-wpts-2p5", "--sidecar-manifest", self.manifest)


if __name__ == "__main__":
    unittest.main()
