import contextlib
import copy
import io
import json
import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import runWptsComparison as scan

SIGNAL = "gogoGZ_2300_1300_1000_10"


def toy():
    source = ["LowCR00", "LowCR10", "LowCR20"]
    target = ["HighCR00", "HighSR10", "HighSR20"]
    fit = SimpleNamespace(datadriven=True, datasplit="none", templates=[],
                          shape_bin_ass={"LowCR": source, "HighSR": target},
                          shape_ch_ass={"LowCR": ["HighSR"]}, shape_tf_ass={},
                          abcd_bin_ass={}, abcd_ch_ass={}, bins=set(source + target))
    counts = dict(zip(source + target, [100, 20, 30, 5, 0, 0]))
    data = {n: {"data": [c, c, 0], SIGNAL: [2, 2, .5]} for n, c in counts.items()}
    for n in target[1:]:
        data[n]["data"] = [0, 8e-12, 8e-12]
    return fit, data


class ComparisonTests(unittest.TestCase):
    def test_shared_anchor_and_threshold(self):
        fit, data = toy()
        data["UnusedCR"] = {"data": [0, 0, 0], SIGNAL: [0, 0, 0]}
        controls, background, scores = scan.analyze(data, fit, "LittleGuy", "FullRegions", 2, 5)
        self.assertEqual({r["bin"] for r in controls}, {"LowCR00", "LowCR10", "LowCR20", "HighCR00"})
        self.assertEqual([r["B"] for r in background], [1, 1.5])
        first = next(r for r in scores if r["scope"] == "bin" and r["bin_or_category"] == "HighSR10")
        self.assertAlmostEqual(first["s_over_sqrt_s_plus_b"], 2 / math.sqrt(3))
        self.assertTrue(first["controls_meet_minimum"])
        data["HighCR00"]["data"] = [4, 4, 0]
        controls, _, scores = scan.analyze(data, fit, "LittleGuy", "FullRegions", 2, 5)
        self.assertEqual([r["bin"] for r in controls if r["below_minimum"]], ["HighCR00"])
        self.assertTrue(all(not r["controls_meet_minimum"] for r in scores))

    def test_zero_denominator_and_validation(self):
        fit, data = toy()
        data["LowCR00"]["data"] = [0, 0, 0]
        _, background, scores = scan.analyze(data, fit, "LittleGuy", "FullRegions", 2, 5)
        self.assertTrue(all(r["B"] is None for r in background))
        self.assertTrue(all(r["s_over_sqrt_s_plus_b"] is None for r in scores))
        self.assertEqual(scan.analyze(data, fit, "LittleGuy", "Validation", 2, 5)[2], [])

    def test_blinding_including_era_and_unused_bins(self):
        _, data = toy()
        scan.check_blinding(data)
        for process, values in (("data", [1, 1, 0]), ("MET18", [0, 3, 0])):
            invalid = copy.deepcopy(data)
            invalid["UnusedSR"] = {process: values}
            with self.assertRaisesRegex(ValueError, "unblinded"):
                scan.check_blinding(invalid)

    def test_real_fit_backgrounds_match_builder_at_nominal_parameters(self):
        for model in scan.MODELS.values():
            for selection in ("FullRegions", "Validation"):
                fit = scan.bf.FitConfig(str(scan.ROOT / f"config_master/adjamp/{model}_{selection}_FitConfig.yaml"))
                data = {n: {"data": [25, 25, 0], SIGNAL: [2, 2, .5]} for n in fit.bins}
                for n in data:
                    if "SR" in n:
                        data[n]["data"] = [0, 1e-12, 1e-12]
                _, expected = scan.background_predictions(fit, data)
                card = scan.bf.FitBuilder(fit).build(copy.deepcopy(data), SIGNAL)
                found = {}
                for proc in card.procs:
                    if proc["signal"]:
                        continue
                    value = proc["rate"]
                    for entry in card.entries:
                        if entry["type"] != "rateParam" or (entry["bin"], entry["process"]) != (proc["bin"], proc["process"]):
                            continue
                        if entry["formula"] is None:
                            value *= card.params[entry["name"]]
                        else:
                            self.assertEqual(entry["formula"], "(@0*@1/@2)")
                            x, y, z = [card.params[n] for n in entry["args"].split(",")]
                            value *= x*y/z
                    found[proc["bin"]] = found.get(proc["bin"], 0) + value
                for name in expected:
                    self.assertAlmostEqual(expected[name]["B"], found[name], places=5)

    def test_portable_manifest_preserves_original(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "sidecar_manifest.json"
            sidecar = root / "input.root"
            sidecar.write_bytes(b"fixture")
            original = {"inputs": [{"sidecar": "/lpc/missing/input.root"}]}
            source.write_text(json.dumps(original))
            destination = root / "private/view.json"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(scan.portable_manifest(source, destination, True), destination)
                self.assertFalse(destination.exists())
                scan.portable_manifest(source, destination)
            self.assertEqual(json.loads(source.read_text()), original)
            self.assertEqual(json.loads(destination.read_text())["inputs"][0]["sidecar"], str(sidecar.resolve()))

    def test_end_to_end_resume_and_config_provenance_without_eos(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config = root / "config"
            config.mkdir()
            fit, data = toy()
            prefix = scan.MODELS["BigGuy"] + "_FullRegions"
            analysis_path = config / (prefix + "_AnalysisConfig.yaml")
            analysis = {"analysis": {"name": "toy", "luminosity": 36.31375334, "output_json": "Toy.json"},
                        "samples": {"data": ["MET16"], "signals": ["gogoGZ"]},
                        "bins": {n: {"cuts": ["true"]} for n in fit.bins}}
            analysis_path.write_text(yaml.safe_dump(analysis))
            (config / (prefix + "_FitConfig.yaml")).write_text(yaml.safe_dump({
                "fitname": "toy", "datadriven": True, "asimov": True,
                "shape_transfer_fit": {"bin_association": fit.shape_bin_ass, "channel_association": fit.shape_ch_ass}}))
            sample = root / "SampleTool.cpp"
            sample.write_text('MasterDict["MET16"] = {"data.root"};\nMasterDict["gogoGZ"] = {"gogoGZ_mGl-2300_mN2-1300_mN1-1000_ct0p1__SVHPM100_FullMini_v38__fullskim_adjamp.root"};\n')
            out = root / "results"
            args = ["--models", "BigGuy", "--selection", "FullRegions", "--cuts", "2.5",
                    "--config-dir", str(config), "--sample-tool", str(sample), "--output-dir", str(out)]

            def fake_bfi(command, **kwargs):
                self.assertNotIn("--unblind", command)
                output = Path(command[command.index("-o")+1]) / "Toy_Z50G50.json"
                scan.write_json(output, data)
                return SimpleNamespace(stdout=iter(["fixture BFI completed\n"]), wait=lambda: 0)

            with patch.object(scan.subprocess, "Popen", side_effect=fake_bfi) as runner:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(scan.main(args), 0)
                    self.assertEqual(scan.main(args + ["--from-bfi"]), 0)
                self.assertEqual(runner.call_count, 1)
                self.assertTrue((out / "summary.md").is_file())
                result = json.loads((out / "comparison.json").read_text())
                self.assertTrue(result["sr_data_blinded"])
                self.assertEqual(len(result["sensitivity"]), 4)
                analysis["bins"]["HighCR00"]["cuts"] = ["false"]
                analysis_path.write_text(yaml.safe_dump(analysis))
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(scan.main(args + ["--from-bfi"]), 1)


if __name__ == "__main__":
    unittest.main()
