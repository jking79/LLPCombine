"""Exercise primary masked-fit options, output isolation and unstable-band detection."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import runMaskedFitDiagnostics as runner
from macro.masked_fit_tools import assess_band_stability, fit_command, inspect_fit_output


def inspection(value=10., error=2.):
    return {'quality_ok': True, 'issues': [], 'status': 0, 'covQual': -1,
            'parameters': {'norm': {'value': 1., 'error': .1}},
            'targets': {'target': {'value': value, 'error': error}}}


def trial_grid():
    return [{'shape_toys': count, 'seed': seed, 'inspection': inspection()}
            for count in [2000, 10000] for seed in [11, 22, 33]]


class BandAssessmentTests(unittest.TestCase):
    def assess(self, trials):
        return assess_band_stability(trials, ['target'], [2000, 10000], [11, 22, 33])

    def test_stable_grid_is_not_a_coverage_claim(self):
        report = self.assess(trial_grid())
        self.assertEqual(report['status'], 'stable_with_tested_samples')
        self.assertFalse(report['statistical_coverage_validated'])

    def test_single_seed_tail_flags_instability(self):
        trials = trial_grid()
        trials[-1]['inspection']['targets']['target']['error'] = 30.
        self.assertEqual(self.assess(trials)['status'], 'unstable')

    def test_median_change_flags_instability_even_when_seeds_agree(self):
        trials = trial_grid()
        for trial in trials:
            if trial['shape_toys'] == 10000:
                trial['inspection']['targets']['target']['error'] = 4.
        self.assertEqual(self.assess(trials)['status'], 'unstable')

    def test_changed_central_prediction_is_flagged(self):
        trials = trial_grid()
        trials[-1]['inspection']['targets']['target']['value'] = 10.1
        self.assertEqual(self.assess(trials)['status'], 'unstable')

    def test_missing_or_invalid_fit_cannot_pass(self):
        self.assertEqual(self.assess(trial_grid()[:-1])['status'], 'incomplete_or_invalid')
        trials = trial_grid()
        trials[-1]['inspection']['quality_ok'] = False
        self.assertEqual(self.assess(trials)['status'], 'incomplete_or_invalid')


class PrimaryRunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.point = Path(self.temp.name).resolve()
        (self.point / 'card.txt').write_text('shapes * control FAKE\nshapes * target FAKE\n')
        self.workspace = self.point / runner.WORKSPACE_NAME
        self.workspace.write_bytes(b'original workspace')
        self.manifest = self.point / 'manifest.json'
        self.manifest.write_text(json.dumps({'models': {'BigGuy': {
            'anchors_kept': ['control'], 'controls_kept': ['control'],
            'masks': {'all_validation': ['target'], 'delayed_photon_abcd': ['target'],
                      'shape_transfer': ['control']}}}}))
        self.args = [str(self.point), '--model', 'BigGuy', '--mask', 'all_validation',
                     '--manifest', str(self.manifest)]
        self.calls = []

    def run_main(self, *args):
        with contextlib.redirect_stdout(io.StringIO()):
            return runner.main(self.args + list(args))

    def fake_combine(self, command, cwd, log):
        self.calls.append((command, cwd))
        log.write_text('fake combine output')
        if command[0] == 'text2workspace.py':
            (cwd / command[command.index('-o') + 1]).write_bytes(b'workspace')
        else:
            name = command[command.index('-n') + 1]
            (cwd / f'fitDiagnostics{name}.root').write_bytes(b'fit')
        return 0

    def test_default_command_has_no_robust_or_extra_resampling_options(self):
        command = fit_command('w.root', ['control', 'target'], ['target'], '_masked_all_validation')
        self.assertNotIn('--robustHesse', command)
        self.assertNotIn('--numToysForShapes', command)
        self.assertNotIn('-s', command)
        self.assertIn('--skipSBFit', command)
        self.assertIn('mask_control=0,mask_target=1', command)

    def test_primary_production_uses_requested_settings(self):
        with patch.object(runner, 'run_logged', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_fit_output', return_value=inspection()):
            self.assertEqual(self.run_main('--robust-hesse', '--num-toys-for-shapes', '5000', '--seed', '123'), 0)
        command = self.calls[-1][0]
        for option, expected in [('--robustHesse', '1'), ('--cminDefaultMinimizerStrategy', '2'),
                                 ('--cminDefaultMinimizerTolerance', '0.01'),
                                 ('--numToysForShapes', '5000'), ('-s', '123')]:
            self.assertEqual(command[command.index(option) + 1], expected)
        self.assertTrue((self.point / 'fitDiagnostics_masked_all_validation.root').is_file())

    def test_tolerance_override_is_recorded_and_checked_on_reuse(self):
        with patch.object(runner, 'run_logged', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_fit_output', return_value=inspection()):
            self.assertEqual(self.run_main('--robust-hesse', '--minimizer-tolerance', '0.001'), 0)
            self.assertEqual(self.run_main('--robust-hesse'), 1)
        self.assertEqual(len(self.calls), 1)
        command = self.calls[0][0]
        option = '--cminDefaultMinimizerTolerance'
        self.assertEqual(command.count(option), 1)
        self.assertEqual(command[command.index(option) + 1], '0.001')
        record = json.loads((self.point / 'fitDiagnostics_masked_all_validation.settings.json').read_text())
        self.assertEqual(record['settings']['minimizer_tolerance'], 0.001)

    def test_invalid_minimizer_tolerances_are_rejected(self):
        for value in ('0', '-1', 'nan', 'inf'):
            with self.subTest(value=value), contextlib.redirect_stderr(io.StringIO()), \
                 self.assertRaises(SystemExit) as error:
                self.run_main('--minimizer-tolerance', value)
            self.assertEqual(error.exception.code, 2)

    def test_failed_covariance_returns_failure_even_when_combine_exits_zero(self):
        bad = {'quality_ok': False, 'issues': ['parameters were dropped']}
        with patch.object(runner, 'run_logged', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_fit_output', return_value=bad):
            self.assertEqual(self.run_main('--robust-hesse'), 1)

    def test_existing_unrecorded_fit_cannot_silently_satisfy_new_options(self):
        (self.point / 'fitDiagnostics_masked_all_validation.root').write_bytes(b'original fit')
        with patch.object(runner, 'run_logged') as run:
            self.assertEqual(self.run_main('--robust-hesse'), 1)
            run.assert_not_called()

    def test_band_only_runs_six_isolated_jobs_and_preserves_production(self):
        production = self.point / 'fitDiagnostics_masked_all_validation.root'
        production.write_bytes(b'original fit')
        with patch.object(runner, 'run_logged', side_effect=self.fake_combine), \
             patch('macro.masked_fit_tools.inspect_fit_output', return_value=inspection()):
            self.assertEqual(self.run_main('--robust-hesse', '--band-check-only'), 0)
        self.assertEqual(len(self.calls), 6)
        self.assertEqual(production.read_bytes(), b'original fit')
        self.assertEqual(self.workspace.read_bytes(), b'original workspace')
        self.assertEqual({tuple(cmd[cmd.index('--numToysForShapes') + 1:cmd.index('--numToysForShapes') + 2])
                          for cmd, _ in self.calls}, {('2000',), ('10000',)})
        for command, cwd in self.calls:
            self.assertIn('band_stability_all_validation', cwd.parts)
            self.assertEqual(command[command.index('--robustHesse') + 1], '1')
        report = self.point / 'band_stability_all_validation/band_stability_summary.json'
        self.assertEqual(json.loads(report.read_text())['status'], 'stable_with_tested_samples')
        # A matching check can reuse its isolated outputs, without rerunning Combine.
        self.calls.clear()
        with patch.object(runner, 'run_logged', side_effect=self.fake_combine), \
             patch('macro.masked_fit_tools.inspect_fit_output', return_value=inspection()):
            self.assertEqual(self.run_main('--robust-hesse', '--band-check-only'), 0)
        self.assertEqual(self.calls, [])

    def test_check_rejects_mask_that_does_not_hold_out_abcd(self):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            code = runner.main(self.args + ['--mask', 'shape_transfer', '--band-check-only'])
        self.assertEqual(code, 2)

    def test_whole_set_production_checks_only_one_representative(self):
        card_set = self.point / 'cards'
        for name in [runner.DEFAULT_BAND_POINT, 'another_point']:
            point = card_set / name
            point.mkdir(parents=True)
            (point / 'card.txt').write_text('shapes * control FAKE\nshapes * target FAKE\n')
            (point / runner.WORKSPACE_NAME).write_bytes(b'workspace')
        args = [str(card_set), *self.args[1:], '--robust-hesse', '--check-abcd-bands',
                '--minimizer-tolerance', '0.001']
        with contextlib.redirect_stdout(io.StringIO()), \
             patch.object(runner, 'run_logged', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_fit_output', return_value=inspection()), \
             patch('macro.masked_fit_tools.inspect_fit_output', return_value=inspection()):
            self.assertEqual(runner.main(args), 0)
        self.assertEqual(len(self.calls), 8)  # two production fits, six check fits
        for command, _ in self.calls:
            self.assertEqual(command[command.index('--cminDefaultMinimizerTolerance') + 1], '0.001')
        checks = [cwd for _, cwd in self.calls if 'band_stability_all_validation' in cwd.parts]
        self.assertEqual(len(checks), 6)
        self.assertTrue(all(runner.DEFAULT_BAND_POINT in cwd.parts for cwd in checks))

    def test_dry_run_needs_no_root_and_writes_no_output(self):
        with patch.object(runner, 'run_logged') as run:
            self.assertEqual(self.run_main('--robust-hesse', '--band-check-only', '--dry-run'), 0)
        run.assert_not_called()
        self.assertFalse((self.point / 'band_stability_all_validation').exists())


class SavedCovarianceTests(unittest.TestCase):
    def setUp(self):
        try:
            import ROOT
        except ImportError:
            self.skipTest('PyROOT unavailable')
        self.ROOT = ROOT
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.path = self.base / 'fit.root'
        self.log = self.base / 'combine.log'
        self.log.write_text('Set Default Value of Parameter mask_control To : 0\n'
                            'Set Default Value of Parameter mask_target To : 1\n')

    def save_fit(self, off_diagonal=0.):
        R = self.ROOT
        a, b = R.RooRealVar('a', 'a', 1.), R.RooRealVar('b', 'b', 1.)
        a.setError(.5)
        b.setError(.5)
        pars = R.RooArgList(a, b)
        fit = R.RooFitResult('fit_b', 'test')
        fit.setInitParList(pars)
        fit.setFinalParList(pars)
        fit.setStatus(0)
        covariance = R.TMatrixDSym(2)
        covariance[0][0] = covariance[1][1] = .25
        covariance[0][1] = covariance[1][0] = off_diagonal
        fit.setCovarianceMatrix(covariance)
        with R.TFile(str(self.path), 'RECREATE') as output:
            fit.Write()
            output.mkdir('shapes_fit_b').mkdir('target').cd()
            hist = R.TH1D('total_background', '', 1, 0, 1)
            hist.SetBinContent(1, 10.)
            hist.SetBinError(1, 2.)
            hist.Write()

    def test_external_covariance_is_accepted_only_when_opted_in(self):
        self.save_fit()
        self.assertTrue(inspect_fit_output(self.path, ['target'], self.log, True)['quality_ok'])
        self.assertFalse(inspect_fit_output(self.path, ['target'], self.log, False)['quality_ok'])

    def test_dropped_parameters_are_rejected(self):
        self.save_fit()
        with self.log.open('a') as stream:
            stream.write('>> Dropping a from the hessian\n')
        self.assertFalse(inspect_fit_output(self.path, ['target'], self.log, True)['quality_ok'])

    def test_positive_diagonal_is_not_enough_for_a_covariance(self):
        self.save_fit(off_diagonal=.3)
        report = inspect_fit_output(self.path, ['target'], self.log, True)
        self.assertFalse(report['quality_ok'])
        self.assertIn('covariance is not positive definite', report['issues'])


if __name__ == '__main__':
    unittest.main()
