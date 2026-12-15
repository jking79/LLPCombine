"""Masked-data exclusion, likelihood factorization and asymmetric profile crossings."""
import contextlib
import io
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from macro.abcd_profile import (Control, ABCDModel, UnsupportedProfileModel,
                                extract_model, profile_interval, profile_prompt)
import runMaskedFitDiagnostics as runner


def card_text(observed_target=26, nuisance_on_control=False):
    return f'''imax 4
jmax 1
kmax *
shapes * C FAKE
shapes * B FAKE
shapes * A FAKE
shapes * T FAKE
bin C B A T
observation 19 7 8 {observed_target}
bin C B A T T
process prompt prompt prompt halo prompt
process 1 1 1 2 1
rate 1 1 1 0.6 1
haloTF lnN {'1.05' if nuisance_on_control else '-'} - - 1.05 -
c rateParam C prompt 19 [1e-6,1e6]
b rateParam B prompt 7 [1e-6,1e6]
a rateParam A prompt 8 [1e-6,1e6]
pred rateParam T prompt (@0*@1/@2) c,b,a
'''


class ABCDProfileTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.point = Path(self.temp.name)
        self.card = self.point/'card.txt'
        self.card.write_text(card_text())

    def test_profile_crossings_are_asymmetric_and_reproduce_the_mle(self):
        model = extract_model(self.card, 'T', ['T'])
        result = profile_interval(model)
        self.assertAlmostEqual(result['prediction'], 17.225)
        self.assertAlmostEqual(result['lower'], 9.98021, places=4)
        self.assertAlmostEqual(result['upper'], 29.83487, places=4)
        self.assertGreater(result['error_hi'], result['error_lo'])
        for endpoint in result['conditional_endpoints'].values():
            self.assertAlmostEqual(endpoint['delta_nll'], .5, places=6)

    def test_heldout_observation_cannot_change_the_profile(self):
        first = profile_interval(extract_model(self.card, 'T', ['T']))
        self.card.write_text(card_text(observed_target=1000000))
        second = profile_interval(extract_model(self.card, 'T', ['T']))
        self.assertEqual(first, second)

    def test_unmasked_target_and_unmodeled_couplings_are_rejected(self):
        with self.assertRaises(UnsupportedProfileModel):
            extract_model(self.card, 'T', [])
        self.card.write_text(card_text(nuisance_on_control=True))
        with self.assertRaises(UnsupportedProfileModel):
            extract_model(self.card, 'T', ['T'])

    def test_shared_control_and_extra_constraint_are_rejected(self):
        with self.card.open('a') as stream:
            stream.write('c rateParam B prompt 19 [1e-6,1e6]\n')
        with self.assertRaises(UnsupportedProfileModel):
            extract_model(self.card, 'T', ['T'])
        self.card.write_text(card_text()+'a param 8 1\n')
        with self.assertRaises(UnsupportedProfileModel):
            extract_model(self.card, 'T', ['T'])

    def test_shape_templates_cannot_be_silently_treated_as_counting_channels(self):
        self.card.write_text(card_text().replace('shapes * C FAKE', 'shapes * C shapes.root hist_$PROCESS'))
        with self.assertRaisesRegex(UnsupportedProfileModel, 'shape templates'):
            extract_model(self.card, 'T', ['T'])

    def test_unresolved_patterns_and_control_gaussian_constraints_are_rejected(self):
        self.card.write_text(card_text()+'other rateParam C* prompt 1 [1e-6,1e6]\n')
        with self.assertRaisesRegex(UnsupportedProfileModel, 'patterns'):
            extract_model(self.card, 'T', ['T'])
        self.card.write_text(card_text().replace('haloTF lnN', 'c lnN'))
        with self.assertRaisesRegex(UnsupportedProfileModel, 'Gaussian nuisance'):
            extract_model(self.card, 'T', ['T'])

    def test_control_boundary_is_not_silently_turned_into_a_profile_interval(self):
        self.card.write_text(card_text().replace('observation 19 7 8', 'observation 19 7 0'))
        with self.assertRaisesRegex(UnsupportedProfileModel, 'boundary'):
            extract_model(self.card, 'T', ['T'])

    def test_fixed_halo_shifts_both_endpoints_without_changing_errors(self):
        model = extract_model(self.card, 'T', ['T'])
        model.bh_nuisances = {}
        first = profile_interval(model)
        model.bh_nominal += 5
        second = profile_interval(model)
        self.assertAlmostEqual(second['lower']-first['lower'], 5, places=6)
        self.assertAlmostEqual(second['upper']-first['upper'], 5, places=6)

    def test_constrained_poisson_solution_matches_closed_form(self):
        model = extract_model(self.card, 'T', ['T'])
        for prediction in [8., 16.625, 35.]:
            nll, means = profile_prompt(model, prediction)
            total = 19+7+prediction
            eta = 2*(19*7-prediction*8)/(total+math.sqrt(total*total-4*(19*7-prediction*8)))
            expected = [19-eta, 7-eta, 8+eta]
            for a,b in zip(means,expected):
                self.assertAlmostEqual(a,b,places=8)
            self.assertGreaterEqual(nll,0)

    def test_primary_profile_only_preserves_production_and_needs_no_combine(self):
        manifest = self.point/'manifest.json'
        manifest.write_text(json.dumps({'models':{'BigGuy':{
            'anchors_kept':['A'], 'controls_kept':['A','B','C'],
            'masks':{'all_validation':['T'],'delayed_photon_abcd':['T']}}}}))
        production = self.point/'fitDiagnostics_masked_all_validation.root'
        production.write_bytes(b'original fit')
        args=[str(self.point),'--model','BigGuy','--mask','all_validation',
              '--manifest',str(manifest),'--profile-abcd-only']
        with patch.object(runner,'run_logged') as run, contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(runner.main(args+['--dry-run']),0)
            self.assertFalse((self.point/'abcd_profile_intervals_all_validation.json').exists())
            self.assertEqual(runner.main(args),0)
        run.assert_not_called()
        doc=json.loads((self.point/'abcd_profile_intervals_all_validation.json').read_text())
        self.assertFalse(doc['target_observations_used'])
        self.assertEqual(doc['request']['masked_channels'],['T'])
        self.assertEqual(production.read_bytes(),b'original fit')
        self.assertFalse((self.point/runner.WORKSPACE_NAME).exists())

    def test_poisson_profile_agrees_with_independent_native_minuit(self):
        try:
            import ROOT
        except ImportError:
            self.skipTest('PyROOT unavailable')
        model=extract_model(self.card,'T',['T'])
        interval=profile_interval(model)
        for prediction in [interval['lower'], interval['upper']]:
            def nll(x):
                c,b=math.exp(x[0]),math.exp(x[1])
                halo=.6*math.exp(math.log(1.05)*x[2])
                if prediction<=halo:return 1e12
                a=c*b/(prediction-halo)
                if not 1e-6<=a<=1e6:return 1e12
                return sum(mu-n+n*math.log(n/mu) for n,mu in zip([19.,7.,8.],[c,b,a]))+.5*x[2]**2
            minimizer=ROOT.Math.Factory.CreateMinimizer('Minuit2','Migrad')
            minimizer.SetPrintLevel(-1)
            minimizer.SetStrategy(2)
            minimizer.SetTolerance(1e-7)
            functor=ROOT.Math.Functor(nll,3)
            minimizer.SetFunction(functor)
            minimizer.SetLimitedVariable(0,'logC',math.log(19),.02,math.log(1e-6),math.log(1e6))
            minimizer.SetLimitedVariable(1,'logB',math.log(7),.02,math.log(1e-6),math.log(1e6))
            minimizer.SetLimitedVariable(2,'theta',0.,.02,-4.,4.)
            self.assertTrue(minimizer.Minimize())
            self.assertAlmostEqual(minimizer.MinValue(),.5,places=5)


if __name__=='__main__':
    unittest.main()
