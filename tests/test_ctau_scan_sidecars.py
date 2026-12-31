"""Check optional timing sidecars through the scan, export and plotting handoff."""
import contextlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import runCtauLimitScan as scan


class CtauSidecarTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.output = self.base / 'scan'
        self.manifest = self.base / 'sidecar_manifest.json'
        self.manifest.write_text(json.dumps({
            'format_version': 1, 'tree_name': 'kuSkimTree', 'late_time_cut': 2.25,
            'inputs': [{'source': 'root://host//store/test.root',
                        'sidecar': '/lpc/sidecars/test.latecut_2p25.root', 'entries': 20}],
        }))
        self.commands = []

    def invoke(self, *args):
        log = io.StringIO()
        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            status = scan.main(list(map(str, args)))
        return status, log.getvalue()

    def test_stored_timing_uses_separate_scan_without_sidecars(self):
        status, log = self.invoke('prepare', '--stored-wpts-2p5', '--dry-run')
        self.assertEqual(status, 0, log)
        self.assertIn('ctau_scan_vAdjAmp_AllYears_Z50G50_stored2p5_masterMix', log)
        self.assertIn('--stored-wpts-2p5', log)
        self.assertNotIn('--sidecar-manifest', log)

    def test_fractional_target_requires_native_source_and_reaches_bfi_as_a_number(self):
        self.assertEqual(scan.DEFAULT_TARGETS[0], 0.1)
        with patch.object(scan, 'run_logged') as runner:
            status, log = self.invoke('prepare', '--targets', '0.1,1', '--dry-run',
                                      '--output-dir', self.output)
        self.assertEqual(status, 0, log)
        command = runner.call_args_list[0].args[0]
        self.assertEqual(command[command.index('--target-ctau') + 1], '0.1,1.0')
        bfi = subprocess.run([sys.executable, str(scan.ROOT / 'macro/bfi.py'), '--auto-source',
                              '--mix-sources', '--target-ctau', '0.1', '--dry-run',
                              '--stored-wpts-2p5', '-o', str(self.base / 'bfi'),
                              str(scan.MODELS['LittleGuy']['analysis'])],
                             capture_output=True, text=True)
        self.assertEqual(bfi.returncode, 0, bfi.stderr)

        point = {'n_eff': 10, 'eff_total': 0.001, 'source_ctau': [0.1, 20, 300]}
        selected = scan.make_decision('LittleGuy', 'gogoGZ', (1800, 1750, 1700),
                                      0.1, point, 'default', 'mixed')
        self.assertTrue(selected['auto_include'])
        self.assertTrue(selected['native_source_available'])
        point['source_ctau'] = [10, 50]
        excluded = scan.make_decision('LittleGuy', 'gogoGZ', (2300, 2250, 2150),
                                      0.1, point, 'default', 'mixed')
        self.assertFalse(excluded['auto_include'])
        self.assertFalse(excluded['native_source_available'])
        self.assertIn('generated sample', excluded['reasons'][0])
        other_tau = scan.make_decision('LittleGuy', 'gogoGZ', (2300, 2250, 2150),
                                       1, point, 'default', 'mixed')
        self.assertTrue(other_tau['auto_include'])

    def test_fractional_scan_only_runs_native_mass_at_point_one(self):
        def fake_fractional_tools(command, cwd, log, dry_run):
            tool = Path(command[1]).name
            if tool not in ('bfi.py', 'LifetimeEff.py'):
                self.fake_tools(command, cwd, log, dry_run)
                return
            self.commands.append((command, Path(cwd)))
            if tool == 'bfi.py':
                dest = Path(command[command.index('-o') + 1])
                dest.mkdir(parents=True, exist_ok=True)
                for tau in ('0p1', '1'):
                    name = f'{dest.parent.name}_ctau{tau}_Z50G50.json'
                    (dest / name).write_text('{}')
                    (dest / name.replace('.json', '.signorm.json')).write_text('{}')
            else:
                dest = Path(command[command.index('--outdir') + 1])
                dest.mkdir(parents=True, exist_ok=True)
                for mass, sources in [([1800, 1750, 1700], [0.1, 20, 300]),
                                      ([2300, 2250, 2150], [10, 50])]:
                    (dest / ('point_%d_eff.json' % mass[0])).write_text(json.dumps({
                        'signal': 'gogoGZ', 'masses': mass,
                        'points': [{'ctau': tau, 'n_eff': 10, 'eff_total': 0.001,
                                    'source_method': 'mixed', 'source_ctau': sources}
                                   for tau in (0.1, 1)],
                    }))

        with patch.object(scan, 'run_logged', side_effect=fake_fractional_tools):
            status, log = self.invoke('prepare', '--output-dir', self.output,
                                      '--targets', '0.1,1')
            self.assertEqual(status, 0, log)
            decisions = json.loads((self.output / 'reliability_decisions.json').read_text())
            included = [r for r in decisions['records'] if r['include']]
            self.assertEqual(len(included), 6)
            self.assertEqual({tuple(r['mass']) for r in included if r['ctau_cm'] == 0.1},
                             {(1800, 1750, 1700)})
            status, log = self.invoke('limits', '--output-dir', self.output)
            self.assertEqual(status, 0, log)
        manifest = json.loads((self.output / 'scan_manifest.json').read_text())
        self.assertEqual(len(manifest['limits_outputs']), 4)
        cards = list(self.output.glob('*/datacards_*/*/*.txt'))
        self.assertEqual(len(cards), 6)
        self.assertTrue(any('ctau-0p1.json' in path for path in manifest['limits_outputs']))

    def fake_tools(self, command, cwd, log, dry_run):
        self.commands.append((command, Path(cwd)))
        if dry_run:
            return
        tool = Path(command[1]).name
        def option(name):
            return command[command.index(name) + 1]
        if tool == 'bfi.py':
            dest = Path(option('-o'))
            dest.mkdir(parents=True, exist_ok=True)
            model = dest.parent.name
            for tau in [1, 5, 10]:
                name = f'{model}_ctau{tau}_Z50G50.json'
                (dest / name).write_text('{}')
                (dest / name.replace('.json', '.signorm.json')).write_text('{}')
        elif tool == 'LifetimeEff.py':
            dest = Path(option('--outdir'))
            dest.mkdir(parents=True, exist_ok=True)
            (dest / 'point_eff.json').write_text(json.dumps({
                'signal': 'gogoGZ', 'masses': [2300, 1300, 1000],
                'points': [{'ctau': tau, 'n_eff': 10 if tau != 5 else 2,
                            'eff_total': 0.01, 'generated': tau in [1, 10],
                            'source_method': 'mixed' if any('--mix-sources' in cmd
                                                            for cmd, _ in self.commands) else 'single',
                            'source_ctau': [tau if tau != 5 else 10]}
                           for tau in [1, 5, 10]],
            }))
        elif tool == 'bf.py':
            fit = Path(option('--fit')).read_text()
            fitname = __import__('re').search(r'fitname:\s*"([^"]+)"', fit)[1]
            dest = Path(option('--out-dir')) / f'datacards_{fitname}_{option("--extra")}'
            for i, arg in enumerate(command):
                if arg == '--signal':
                    point = command[i + 1]
                    path = dest / point / (point + '.txt')
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text('synthetic card')
        elif tool == 'RunAndCollectLimits.py':
            cardroot = option('--directory').rstrip('/')
            values = {p.name[len('gogoGZ_'):]: {
                'exp-2': .1, 'exp-1': .2, 'exp0': .3, 'exp+1': .4, 'exp+2': .5, 'obs': .25,
            } for p in (Path(cwd) / cardroot).iterdir()}
            dest = Path(cwd) / 'limits' / f'{cardroot[len("datacards_"):]}_gogoGZ_limits_ctau-{option("--ctau")}.json'
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(json.dumps(values))
        else:
            raise AssertionError(tool)

    def prepare(self):
        with patch.object(scan, 'run_logged', side_effect=self.fake_tools):
            status, log = self.invoke('prepare', '--sidecar-manifest', self.manifest,
                                      '--output-dir', self.output, '--targets', '1,5,10')
        self.assertEqual(status, 0, log)

    def test_default_and_sidecar_dry_runs(self):
        # Avoid files in the real checkout even when checking default naming.
        with patch.object(scan, 'run_logged') as runner:
            status, log = self.invoke('prepare', '--dry-run')
            self.assertEqual(status, 0, log)
            self.assertNotIn('--sidecar-manifest', runner.call_args_list[0].args[0])
            self.assertEqual(Path(runner.call_args_list[0].args[0][runner.call_args_list[0].args[0].index('-o') + 1]).parents[1].name,
                             'ctau_scan_vAdjAmp_AllYears_Z50G50_mixed')
        with patch.object(scan, 'run_logged') as runner:
            status, log = self.invoke('prepare', '--dry-run', '--sidecar-manifest', self.manifest)
            self.assertEqual(status, 0, log)
            self.assertIn('ctau_scan_vAdjAmp_AllYears_Z50G50_latecut2p25', log)
            self.assertEqual(runner.call_count, 2)
            for call in runner.call_args_list:
                self.assertIn(str(self.manifest.resolve()), call.args[0])
                self.assertNotIn('--unblind', call.args[0])

    def test_timing_identity_survives_relocation_and_precision(self):
        first = scan.read_timing(self.manifest)
        meta = json.loads(self.manifest.read_text())
        meta['inputs'][0]['sidecar'] = '/mac/downloads/test.latecut_2p25.root'
        self.manifest.write_text(json.dumps(meta))
        self.assertTrue(scan.same_timing(first, scan.read_timing(self.manifest)))
        for cut, tag in [(2., 'latecut2p0'), (2.25, 'latecut2p25'), (2.75, 'latecut2p75')]:
            meta['late_time_cut'] = cut
            self.manifest.write_text(json.dumps(meta))
            self.assertEqual(scan.read_timing(self.manifest)['timing_tag'], tag)
        meta['late_time_cut'] = float('nan')
        self.manifest.write_text(json.dumps(meta))
        with self.assertRaises(ValueError):
            scan.read_timing(self.manifest)

    def test_prepared_scan_rejects_different_sidecars_and_preserves_data(self):
        self.prepare()
        old = (self.output / 'scan_manifest.json').read_bytes()
        meta = json.loads(self.manifest.read_text())
        meta['late_time_cut'] = 2.0
        self.manifest.write_text(json.dumps(meta))
        for stage in ['prepare', 'limits']:
            status, log = self.invoke(stage, '--sidecar-manifest', self.manifest,
                                      '--output-dir', self.output, '--force')
            self.assertEqual(status, 1, log)
        self.assertEqual((self.output / 'scan_manifest.json').read_bytes(), old)

    def test_legacy_scan_keeps_original_card_names(self):
        with patch.object(scan, 'run_logged', side_effect=self.fake_tools):
            status, log = self.invoke('prepare', '--source-method', 'single',
                                      '--output-dir', self.output, '--targets', '1,5,10')
            self.assertEqual(status, 0, log)
            status, log = self.invoke('limits', '--source-method', 'single', '--output-dir', self.output)
            self.assertEqual(status, 0, log)
        bfi = [cmd for cmd, _ in self.commands if Path(cmd[1]).name == 'bfi.py']
        self.assertTrue(all('--sidecar-manifest' not in cmd for cmd in bfi))
        manifest = yaml.safe_load((self.output / 'llpresults_local_ctau_scan.yaml').read_text())
        self.assertEqual(len(manifest['runs']), 4)
        self.assertTrue(all('late_time_cut' not in row for row in manifest['runs']))
        self.assertTrue(all('latecut' not in row['limits'] for row in manifest['runs']))

    def test_scan_export_and_plotting_with_relocation(self):
        self.prepare()
        decisions = json.loads((self.output / 'reliability_decisions.json').read_text())
        self.assertEqual(decisions['scan_scope']['late_time_cut'], 2.25)
        self.assertEqual(sum(r['include'] for r in decisions['records']), 4)
        self.assertTrue(all(r['timing_tag'] == 'latecut2p25' for r in decisions['records']))
        with patch.object(scan, 'run_logged', side_effect=self.fake_tools):
            # Saved timing is used when only the output directory is supplied.
            status, log = self.invoke('limits', '--output-dir', self.output)
        self.assertEqual(status, 0, log)
        bf = [cmd for cmd, _ in self.commands if Path(cmd[1]).name == 'bf.py']
        self.assertEqual(len(bf), 4)
        self.assertTrue(all('latecut2p25' in cmd[cmd.index('--extra') + 1] for cmd in bf))
        self.assertTrue(all(not any(s.endswith('_5') for s in cmd) for cmd in bf))
        moved = self.base / 'downloaded'
        shutil.move(self.output, moved)
        output = moved / 'analysis_results.json'
        result = subprocess.run([sys.executable, str(scan.ROOT / 'macro/llpresults_local.py'), 'export',
                                 str(moved / 'llpresults_local_ctau_scan.yaml'), '-o', str(output)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [r for run in json.loads(output.read_text())['runs'] for r in run['records']]
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(r['late_time_cut'] == 2.25 for r in rows))
        plot_cmd = [sys.executable, str(scan.ROOT / 'macro/PlotCtauLimits.py'), str(output),
                    '--reliability-decisions', str(moved / 'reliability_decisions.json'),
                    '--output-dir', str(moved / 'plots'), '--expected-only']
        result = subprocess.run(plot_cmd, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(list((moved / 'plots').glob('*.pdf'))), 2)
        for row in rows:
            self.assertEqual(row['limits']['exp0'], .3)
        # Wrong-cut results must not inherit the scan's reliability decisions.
        payload = json.loads(output.read_text())
        for run in payload['runs']:
            for row in run['records']:
                row['late_time_cut'] = 2.0
        output.write_text(json.dumps(payload))
        result = subprocess.run(plot_cmd, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Included point has no collected limit record', result.stderr)


if __name__ == '__main__':
    unittest.main()
