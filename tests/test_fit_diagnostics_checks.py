"""Unmasked covariance gates and end-to-end workflow option propagation."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import runFitDiagnostics as runner
import runLLPWorkflow as workflow


def good_checks():
    return {'quality_ok': True, 'fits': {
        kind: {'quality_ok': True, 'issues': []} for kind in ['fit_b', 'fit_s']}}


class FitRunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.point = Path(self.temp.name).resolve()
        self.card = self.point / 'card.txt'
        self.card.write_text('shapes * control FAKE\nshapes * target FAKE\n')
        self.calls = []

    def invoke(self, *args):
        with contextlib.redirect_stdout(io.StringIO()):
            return runner.main([str(self.point), *args])

    def fake_combine(self, command, **kwargs):
        self.calls.append(command)
        (kwargs['cwd'] / 'fitDiagnostics_yield.root').write_bytes(b'fit')
        kwargs['stdout'].write('Combine completed\n')
        return SimpleNamespace(returncode=0)

    def test_default_run_always_checks_both_fits(self):
        with patch.object(runner.subprocess, 'run', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_diagnostics', return_value=good_checks()) as inspect:
            self.assertEqual(self.invoke(), 0)
        inspect.assert_called_once()
        self.assertNotIn('--robustHesse', self.calls[0])
        self.assertNotIn('--skipSBFit', self.calls[0])
        self.assertTrue((self.point / 'fitDiagnostics_yield.checks.json').is_file())

    def test_opt_in_passes_all_requested_numerical_settings(self):
        with patch.object(runner.subprocess, 'run', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_diagnostics', return_value=good_checks()):
            self.assertEqual(self.invoke('--robust-hesse', '--num-toys-for-shapes', '5000', '--seed', '99'), 0)
        command = self.calls[0]
        for key, value in [('--robustHesse', '1'), ('--cminDefaultMinimizerStrategy', '2'),
                           ('--cminDefaultMinimizerTolerance', '0.01'),
                           ('--numToysForShapes', '5000'), ('-s', '99')]:
            self.assertEqual(command[command.index(key) + 1], value)
        record = json.loads((self.point / 'fitDiagnostics_yield.settings.json').read_text())
        self.assertTrue(record['settings']['robust_hesse'])

    def test_tolerance_and_fallbacks_are_recorded_and_checked_on_reuse(self):
        fallback = 'Minuit2,Migrad,1:0.001'
        args = ('--robust-hesse', '--minimizer-tolerance', '0.001', '--fallback-minimizer', fallback)
        with patch.object(runner.subprocess, 'run', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_diagnostics', return_value=good_checks()):
            self.assertEqual(self.invoke(*args), 0)
            self.assertEqual(self.invoke(*args), 0)
            self.assertEqual(self.invoke(*args[:-2]), 1)
            self.assertEqual(self.invoke('--robust-hesse', '--fallback-minimizer', fallback), 1)
        self.assertEqual(len(self.calls), 1)
        command = self.calls[0]
        self.assertEqual(command.count('--cminDefaultMinimizerTolerance'), 1)
        self.assertEqual(command[command.index('--cminDefaultMinimizerTolerance') + 1], '0.001')
        self.assertEqual(command[command.index('--cminFallbackAlgo') + 1], fallback)
        settings = json.loads((self.point / 'fitDiagnostics_yield.settings.json').read_text())['settings']
        self.assertEqual(settings['minimizer_tolerance'], 0.001)
        self.assertEqual(settings['fallback_minimizers'], [fallback])

    def test_invalid_minimizer_options_are_rejected(self):
        for args in [('--minimizer-tolerance', '0'), ('--minimizer-tolerance', 'nan'),
                     ('--minimizer-tolerance', 'inf'), ('--fallback-minimizer', ' ')]:
            with self.subTest(args=args), contextlib.redirect_stderr(io.StringIO()), \
                 self.assertRaises(SystemExit) as error:
                self.invoke(*args)
            self.assertEqual(error.exception.code, 2)

    def test_zero_exit_with_failed_covariance_is_a_failure(self):
        checks = good_checks()
        checks['quality_ok'] = False
        checks['fits']['fit_s'] = {'quality_ok': False, 'issues': ['covariance quality 2']}
        with patch.object(runner.subprocess, 'run', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_diagnostics', return_value=checks):
            self.assertEqual(self.invoke(), 1)
        saved = json.loads((self.point / 'fitDiagnostics_yield.checks.json').read_text())
        self.assertFalse(saved['quality_ok'])
        self.assertTrue(saved['fits']['fit_b']['quality_ok'])

    def test_legacy_output_is_verified_without_rerunning_or_claiming_known_settings(self):
        (self.point / 'fitDiagnostics_yield.root').write_bytes(b'legacy fit')
        with patch.object(runner.subprocess, 'run') as run, \
             patch.object(runner, 'inspect_diagnostics', return_value=good_checks()):
            self.assertEqual(self.invoke(), 0)
        run.assert_not_called()
        saved = json.loads((self.point / 'fitDiagnostics_yield.checks.json').read_text())
        self.assertIsNone(saved['recorded_fit_settings'])

    def test_robust_option_cannot_silently_reuse_an_unrecorded_legacy_fit(self):
        output = self.point / 'fitDiagnostics_yield.root'
        output.write_bytes(b'legacy fit')
        with patch.object(runner.subprocess, 'run') as run:
            self.assertEqual(self.invoke('--robust-hesse'), 1)
        run.assert_not_called()
        self.assertEqual(output.read_bytes(), b'legacy fit')

    def test_matching_fit_is_rechecked_and_changed_request_requires_force(self):
        with patch.object(runner.subprocess, 'run', side_effect=self.fake_combine), \
             patch.object(runner, 'inspect_diagnostics', return_value=good_checks()):
            self.assertEqual(self.invoke('--robust-hesse'), 0)
            self.assertEqual(self.invoke('--robust-hesse'), 0)
            self.assertEqual(len(self.calls), 1)
            self.assertEqual(self.invoke('--robust-hesse', '--seed', '99'), 1)
            self.assertEqual(len(self.calls), 1)

    def test_dry_run_does_not_require_root_or_write_files(self):
        with patch.object(runner, 'inspect_diagnostics') as inspect, \
             patch.object(runner.subprocess, 'run') as run:
            self.assertEqual(self.invoke('--robust-hesse', '--dry-run'), 0)
        inspect.assert_not_called()
        run.assert_not_called()
        self.assertEqual(sorted(p.name for p in self.point.iterdir()), ['card.txt'])


class UnmaskedRootChecks(unittest.TestCase):
    def setUp(self):
        try:
            import ROOT
        except ImportError:
            self.skipTest('PyROOT unavailable')
        self.R = ROOT
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.point = Path(self.temp.name)
        self.card = self.point / 'card.txt'
        self.card.write_text('bin control target\nobservation 10 20\n')
        self.log = self.point / 'fit.log'
        self.log.write_text('Combine completed\n')
        self.path = self.point / 'fit.root'

    def test_signal_strength_drop_only_flags_signal_fit(self):
        self.save(b_quality=-1, s_quality=-1)
        self.log.write_text(
            ' Fit B-only, status = 0, numBadNLL = 0, covariance quality = -1\n'
            '>> Parameter r does not have a valid stencil and will be dropped\n'
            '>> Note: the following parameters were dropped as their ranges are too narrow:\n'
            '     - r\n'
            'Fit S+B, status = 0, numBadNLL = 0, covariance quality = -1\n'
        )
        report = runner.inspect_diagnostics(self.path, self.card, self.log, True)
        self.assertTrue(report['fits']['fit_b']['quality_ok'])
        self.assertEqual(report['fits']['fit_b']['dropped_parameter_messages'], [])
        self.assertFalse(report['fits']['fit_s']['quality_ok'])
        self.assertIn('parameters were dropped from the Hessian', report['fits']['fit_s']['issues'])
        self.assertFalse(report['quality_ok'])

    def save(self, b_quality=3, s_quality=3, s_status=0, target_error=2.):
        R = self.R
        with R.TFile(str(self.path), 'RECREATE') as output:
            for kind, quality, status in [('fit_b', b_quality, 0), ('fit_s', s_quality, s_status)]:
                par = R.RooRealVar('norm', 'norm', 1.)
                par.setError(.1)
                pars = R.RooArgList(par)
                fit = R.RooFitResult(kind, kind)
                fit.setInitParList(pars)
                fit.setFinalParList(pars)
                covariance = R.TMatrixDSym(1)
                covariance[0][0] = .01
                fit.setCovarianceMatrix(covariance)
                fit.setCovQual(quality)
                fit.setStatus(status)
                output.cd()
                fit.Write()
                directory = output.mkdir('shapes_' + kind)
                for channel, error in [('control', 0.), ('target', target_error)]:
                    directory.mkdir(channel).cd()
                    hist = R.TH1D('total_background', '', 1, 0., 1.)
                    hist.SetBinContent(1, 10.)
                    hist.SetBinError(1, error)
                    hist.Write()

    def test_valid_both_with_fixed_control_zero_error(self):
        self.save()
        result = runner.inspect_diagnostics(self.path, self.card, self.log, False)
        self.assertTrue(result['quality_ok'])
        self.assertEqual(set(result['fits']), {'fit_b', 'fit_s'})

    def test_bad_sb_is_reported_separately_from_valid_background_fit(self):
        self.save(s_quality=2)
        self.log.write_text('[WARNING]: Unable to determine uncertainties on all fit parameters in s+b fit.\n')
        result = runner.inspect_diagnostics(self.path, self.card, self.log, False)
        self.assertTrue(result['fits']['fit_b']['quality_ok'])
        self.assertFalse(result['fits']['fit_s']['quality_ok'])
        self.assertFalse(result['quality_ok'])

    def test_nonzero_minimizer_status_is_rejected_even_with_good_covariance(self):
        self.save(s_status=1)
        self.assertFalse(runner.inspect_diagnostics(self.path, self.card, self.log, False)['quality_ok'])

    def test_external_hesse_requires_opt_in_and_zero_bands_never_pass(self):
        self.save(b_quality=-1, s_quality=-1)
        self.assertTrue(runner.inspect_diagnostics(self.path, self.card, self.log, True)['quality_ok'])
        self.assertFalse(runner.inspect_diagnostics(self.path, self.card, self.log, False)['quality_ok'])
        self.save(b_quality=-1, s_quality=-1, target_error=0.)
        self.assertFalse(runner.inspect_diagnostics(self.path, self.card, self.log, True)['quality_ok'])


class WorkflowPropagationTests(unittest.TestCase):
    def test_dry_run_forwards_options_only_to_both_fitdiagnostics_commands(self):
        for mode in ['-FullCombo', '-FullComboAdjAmp', '-ValidateCombo', '-ValidateComboAdjAmp']:
            with self.subTest(mode=mode), contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(workflow.main([mode, '--dry-run', '--robust-hesse',
                    '--fitdiag-shape-toys', '5000', '--fitdiag-seed', '99']), 0)
            fit_lines = [line for line in out.getvalue().splitlines() if 'runFitDiagnostics.py' in line]
            self.assertEqual(len(fit_lines), 2)
            for line in fit_lines:
                self.assertIn('--robust-hesse', line)
                self.assertIn('--num-toys-for-shapes 5000', line)
                self.assertIn('--seed 99', line)
            for line in out.getvalue().splitlines():
                if any(stage in line for stage in ['macro/bfi.py', 'macro/bf.py', 'RunAndCollectLimits.py']):
                    self.assertNotIn('--robust-hesse', line)
                    self.assertNotIn('--seed', line)

    def test_default_workflow_does_not_enable_robust_hesse(self):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(workflow.main(['-FullComboAdjAmp', '--dry-run']), 0)
        self.assertNotIn('--robust-hesse', out.getvalue())

    def test_real_analysis_forwards_options_and_stops_before_limits_on_fit_failure(self):
        flow = workflow.WORKFLOWS['full_adjamp']
        analysis = flow.analyses[0]
        with tempfile.TemporaryDirectory() as folder:
            data = Path(folder) / 'yields.json'
            data.write_text('{}')
            calls = []
            def run(label, command, log):
                calls.append(command)
                if 'runFitDiagnostics.py' in command:
                    raise workflow.WorkflowError('FitDiagnostics covariance check failed')
            with patch.object(workflow, 'output_json_path', return_value=data), \
                 patch.object(workflow, 'signal_card_dirs', return_value=[Path('point')]), \
                 patch.object(workflow, 'run_logged', side_effect=run), \
                 contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(workflow.WorkflowError):
                    workflow.run_analysis(analysis, flow, Path(folder), False, 8, 8,
                        False, True, False, robust_hesse=True, fitdiag_shape_toys=5000, fitdiag_seed=99)
        fit = next(cmd for cmd in calls if 'runFitDiagnostics.py' in cmd)
        self.assertIn('--robust-hesse', fit)
        self.assertEqual(fit[fit.index('--num-toys-for-shapes') + 1], '5000')
        self.assertFalse(any('macro/RunAndCollectLimits.py' in cmd for cmd in calls))


if __name__ == '__main__':
    unittest.main()
