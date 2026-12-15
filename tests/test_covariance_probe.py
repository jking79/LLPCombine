"""Check trial isolation and CLI generation without requiring Combine."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / 'macro/probeMaskedFitCovariance.py'


class CovarianceProbeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name).resolve()
        self.point = self.base / 'point'
        self.point.mkdir()
        (self.point / 'card.txt').write_text('shapes * control FAKE\nshapes * target FAKE\n')
        self.workspace = self.point / 'workspace_with_channel_masks.root'
        self.workspace.write_bytes(b'original workspace')
        self.production = self.point / 'fitDiagnostics_masked_all_validation.root'
        self.production.write_bytes(b'original fit')
        self.manifest = self.base / 'masks.json'
        self.manifest.write_text(json.dumps({'models': {'BigGuy': {
            'masks': {'all_validation': ['target']}}}}))
        self.command = [sys.executable, str(SCRIPT), str(self.point),
                        '--manifest', str(self.manifest)]

    def test_dry_run_preserves_inputs_and_creates_no_trial_directory(self):
        result = subprocess.run(self.command + ['--dry-run'], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse((self.point / 'covariance_trials').exists())
        self.assertEqual(result.stdout.count('working directory:'), 3)
        self.assertIn('mask_control=0,mask_target=1', result.stdout)
        self.assertIn('--robustHesse 1', result.stdout)

    def test_trials_run_separately_and_refuse_overwrite(self):
        binary = self.base / 'combine'
        binary.write_text('#!' + sys.executable + '\n'
                          'import json,sys\nfrom pathlib import Path\n'
                          'Path("command.json").write_text(json.dumps(sys.argv[1:]))\n')
        binary.chmod(0o755)
        env = dict(os.environ, PATH=str(self.base) + os.pathsep + os.environ['PATH'])
        result = subprocess.run(self.command, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        for label in ['baseline', 'strategy2', 'robustHesse']:
            output = self.point / 'covariance_trials' / label
            command = json.loads((output / 'command.json').read_text())
            self.assertEqual(command[command.index('-d') + 1], str(self.workspace))
            self.assertEqual(command[command.index('-n') + 1], '_masked_all_validation_' + label)
            self.assertTrue((output / 'combine.log').exists())
        self.assertEqual(self.workspace.read_bytes(), b'original workspace')
        self.assertEqual(self.production.read_bytes(), b'original fit')
        repeat = subprocess.run(self.command, env=env, capture_output=True, text=True)
        self.assertNotEqual(repeat.returncode, 0)
        self.assertIn('Refusing to overwrite', repeat.stderr)


if __name__ == '__main__':
    unittest.main()
