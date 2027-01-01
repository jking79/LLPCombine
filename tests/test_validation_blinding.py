"""VR data are counted without enabling FullRegions SR unblinding."""
import contextlib
import copy
import io
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'macro'))
sys.path.insert(0, str(ROOT))
import bfi
import bf
import runLLPWorkflow as workflow


def load(path):
    with contextlib.redirect_stdout(io.StringIO()):
        return bfi.load_config(str(path))


class ValidationBlindingTests(unittest.TestCase):
    def test_all_current_validation_targets_and_fullregions(self):
        for folder in ('config_v54','config_adjAmp'):
            masks=json.loads((ROOT/folder/'closure_masks.json').read_text())['models']
            for model, stem in [('BigGuy','BigGuy_NonCompressed'),('LittleGuy','LittleGuy_Compressed')]:
                cfg=load(ROOT/folder/(stem+'_Validation_AnalysisConfig.yaml'))
                self.assertEqual(cfg.validation_data_bins,set(masks[model]['masks']['all_validation']))
                bfi.apply_sidecar_cuts(cfg,{'records':[]})
                self.assertEqual(bfi.validation_data_bins(cfg),set(masks[model]['masks']['all_validation']))
                inputs=bfi.Inputs(cfg,{key:[key+'.root'] for key in cfg.data},cfg.luminosity,False)
                for unit in inputs.data_units:
                    self.assertTrue({b.hash for b in cfg.bins if b.name in cfg.validation_data_bins}<=unit.hashes)
                full=load(ROOT/folder/(stem+'_FullRegions_AnalysisConfig.yaml'))
                self.assertEqual(full.validation_data_bins,set())
                full_inputs=bfi.Inputs(full,{key:[key+'.root'] for key in full.data},full.luminosity,False)
                for b in full.bins:
                    if 'SR' in b.name:
                        self.assertTrue(bfi.data_bin_is_blinded(full,b.name))
                        self.assertTrue(all(b.hash not in unit.hashes for unit in full_inputs.data_units))

    def test_adjamp_era_configs_preserve_combined_cuts_and_signal_grid(self):
        base = ROOT / 'config_adjAmp'
        catalog = bfi.load_sample_catalog(str(ROOT / 'src/SampleTool.cpp'))
        for era in ('Run2Only', 'Run3Only'):
            years = bfi.RUNYR_MAP[era[:4]]
            folder = base / era
            masks = json.loads((folder / 'closure_masks.json').read_text())['models']
            for path in base.glob('*_AnalysisConfig.yaml'):
                with self.subTest(era=era, config=path.name):
                    combined = load(path)
                    cfg = load(folder / path.name)
                    self.assertEqual(cfg.data, sorted('MET' + year for year in years))
                    self.assertEqual(cfg.luminosity, bfi._sum_lumi(years))
                    self.assertEqual(cfg.signals, combined.signals)
                    self.assertEqual(cfg.sample_split, 'none')
                    self.assertEqual(cfg.data_blinding, combined.data_blinding)
                    self.assertEqual(cfg.validation_data_bins, combined.validation_data_bins)
                    self.assertEqual([(b.name, b.combined) for b in cfg.bins],
                                     [(b.name, b.combined) for b in combined.bins])
                    fit_name = path.name.replace('_AnalysisConfig', '_FitConfig')
                    fit = bf.FitConfig(str(folder / fit_name))
                    self.assertEqual(fit.fitname, Path(cfg.output_json).stem)
                    expected_fit = yaml.safe_load((base / fit_name).read_text())
                    expected_fit['fitname'] = expected_fit['fitname'].replace('AllYears', era)
                    self.assertEqual(yaml.safe_load((folder / fit_name).read_text()), expected_fit)
                    inputs = bfi.Inputs(cfg, catalog, cfg.luminosity, False)
                    self.assertEqual(len(inputs.sig_units), 35)
                    self.assertEqual({lumi for unit, lumi in inputs.sig_units.values()}, {cfg.luminosity})
                    if cfg.data_blinding == 'validation':
                        model = path.name.split('_')[0]
                        self.assertEqual(cfg.validation_data_bins, set(masks[model]['masks']['all_validation']))
                    else:
                        for b in cfg.bins:
                            if 'SR' in b.name:
                                self.assertTrue(all(b.hash not in unit.hashes for unit in inputs.data_units))

    def test_policy_refuses_unsafe_selections(self):
        unsafe=['passNPhoEq1SelectionPromptTightIsoSR == 1',
                '(passXValSR == 1) || (selCMet > 150)',
                '(passXValSR == 0)',
                '(passXValSR == 1) && (passXHighSR == 1)',
                '!(!passXHighSR) && passXValSR',
                '(passXValSR == 1) || true']
        for cut in unsafe:
            with self.subTest(cut=cut):
                cfg=bfi.AnalysisConfig();cfg.name='Toy_Validation';cfg.data_blinding='validation'
                cfg.bins=[bfi.BinConfig('TargetSR',[cut])]
                with self.assertRaises(ValueError): bfi.Inputs(cfg,{},1,False)
        cfg.name='Toy_FullRegions';cfg.bins=[bfi.BinConfig('TargetSR',['passXValSR'])]
        with self.assertRaises(ValueError): bfi.Inputs(cfg,{},1,False)
        cfg.name='Toy_Validation';cfg.data_blinding='unblind'
        with self.assertRaises(ValueError): bfi.Inputs(cfg,{},1,False)

    def test_current_mixed_validation_targets_veto_the_full_high_side(self):
        for stem,alias,channel in [('BigGuy_NonCompressed','SVDelayed_SR','Ch14'),
                                    ('LittleGuy_Compressed','mixDelSV_SR','MixDel')]:
            folder=ROOT/'config_adjAmp'
            full=yaml.safe_load((folder/(stem+'_FullRegions_AnalysisConfig.yaml')).read_text())
            # The validation veto must use the same high-side flag as FullRegions.
            expected=bfi._strip_cut_parens(full[alias][-1]).split(' == ')[0]
            cfg=load(folder/(stem+'_Validation_AnalysisConfig.yaml'))
            for target in cfg.bins:
                if target.name.startswith(channel) and 'MidDxySigValSR' in target.combined:
                    cut=''.join(target.combined.split())
                    self.assertIn('(!'+expected+')',cut,target.name)

    def test_adjamp_mixdel_uses_compressed_no_veto_photons_and_open_anchor(self):
        for selection in ('FullRegions', 'Validation'):
            cfg = load(ROOT / 'config_adjAmp' / f'LittleGuy_Compressed_{selection}_AnalysisConfig.yaml')
            mixed = [b for b in cfg.bins if b.name.startswith('MixDel_')]
            self.assertEqual(len(mixed), 6)
            for b in mixed:
                self.assertIn('passNPhoGe1SelectionCompLateSignal', b.combined)
                if b.name.endswith('00'):
                    self.assertIn('rjrIsr_RIsr < 0.6', b.combined)
                    self.assertNotIn('rjrIsr_RIsr >= 0.4', b.combined)
            with self.assertRaisesRegex(ValueError, 'compressed MixDel'):
                bfi.apply_sidecar_cuts(cfg, {'records': [{}]})

    def test_boolean_proof_and_sidecar_aliases(self):
        safe=['passXValSR == 1','bfiLate_passXValSR != 0',
              '(passXValCR && x > 0) || (passYValSR && y > 0)',
              '!(passXValSR == 0)', 'passXValSR && !passXHighSR']
        for cut in safe:
            self.assertEqual(bfi.validation_cut_facts(cut),(True,False),cut)

    def test_new_validation_data_are_missing_in_old_cache_and_assembled_as_counts(self):
        cfg=bfi.AnalysisConfig();cfg.name='Toy_Validation';cfg.data=['MET16'];cfg.data_blinding='validation'
        cfg.bins=[bfi.BinConfig('ControlCR',['passXValCR']),bfi.BinConfig('TargetSR',['passXValSR'])]
        cfg.validation_data_bins=bfi.validation_data_bins(cfg)
        new=bfi.Inputs(cfg,{'MET16':['source.root']},1,False)
        old=copy.deepcopy(cfg);old.data_blinding='signal_regions'
        previous=bfi.Inputs(old,{'MET16':['source.root']},1,False)
        with tempfile.TemporaryDirectory() as directory:
            cache=bfi.YieldCache(directory)
            unit=previous.data_units[0];control,target=cfg.bins
            cache.put(unit.id,unit.desc,control.hash,(7,7,7));cache.flush()
            self.assertEqual(new.missing_yields(cache)[0][1],[target.hash])
            cache.put(unit.id,unit.desc,target.hash,(3,3,3))
            point=bfi.plan_points(cfg,bfi.build_parser().parse_args(['unused.yaml']),directory)[0]
            out=bfi.assemble(new,point,cache,bfi.SignalCache(directory))
            self.assertEqual(out['TargetSR']['data'],[3,3,0.0])
            self.assertEqual(out['TargetSR']['MET16'],[3,3,0.0])
            blinded=bfi.assemble(previous,point,cache,bfi.SignalCache(directory))
            self.assertEqual(blinded['TargetSR']['data'],[0,bfi.BLIND_YIELD,bfi.BLIND_YIELD])

    def test_provenance_rejects_old_json_and_modified_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            directory=Path(directory);config=directory/'config.yaml';output=directory/'yields.json'
            config.write_text(yaml.safe_dump({'analysis':{'name':'Toy_Validation','data_blinding':'validation'},
                'bins':{'TargetSR':{'cuts':['passXValSR == 1']}}}))
            cfg=load(config);inputs=bfi.Inputs(cfg,{},1,False)
            bfi.write_json({'TargetSR':{'data':[0,0,0]}},str(output))  # real zero is valid data
            with self.assertRaises(ValueError): bfi.validate_blinding_provenance(output,config)
            bfi.write_blinding_provenance(output,config,inputs,2.25)
            bfi.validate_blinding_provenance(output,config,2.25)
            with self.assertRaises(ValueError): bfi.validate_blinding_provenance(output,config,2.5)
            output.write_text('{}')
            with self.assertRaises(ValueError): bfi.validate_blinding_provenance(output,config,2.25)

    def test_comparison_allows_verified_vr_counts_but_rejects_full_sr(self):
        import runWptsComparison as comparison
        data={'TargetSR':{'data':[3,3,0],'MET16':[3,3,0]}}
        comparison.check_blinding(data,{'TargetSR'})
        with self.assertRaises(ValueError): comparison.check_blinding(data)
        data['OtherSR']={'data':[2,2,0]}
        with self.assertRaises(ValueError): comparison.check_blinding(data,{'TargetSR'})

    def test_validation_observations_flow_through_bf(self):
        for stem in ('BigGuy_NonCompressed','LittleGuy_Compressed'):
            fit=bf.FitConfig(str(ROOT/'config_adjAmp'/(stem+'_Validation_FitConfig.yaml')))
            self.assertFalse(fit.asimov)
            signal='gogoGZ_2300_1300_1000_10'
            yields={name:{'data':[9,9,0],signal:[1,1,1]} for name in fit.bins}
            with contextlib.redirect_stdout(io.StringIO()):card=bf.FitBuilder(fit).build(yields,signal)
            for name in fit.bins:self.assertEqual(card.obs[name],9)

    def test_v54_validation_uses_python_without_enabling_sidecars(self):
        flow=workflow.WORKFLOWS['validation_v54']
        self.assertEqual(flow.sample_tool,'src/SampleTool_v54.cpp')
        with patch.object(sys,'argv',['runLLPWorkflow.py','-ValidateCombo','--dry-run']):
            with contextlib.redirect_stdout(io.StringIO()) as output:self.assertEqual(workflow.main(),0)
        self.assertIn('macro/bfi.py',output.getvalue())
        self.assertNotIn('--unblind',output.getvalue())

    def test_from_bfi_rejects_legacy_validation_json_before_bf(self):
        flow=workflow.WORKFLOWS['validation_adjamp'];analysis=flow.analyses[0]
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'old.json';path.write_text('{}')
            with patch.object(workflow,'output_json_path',return_value=path),patch.object(workflow,'run_logged') as runner:
                with self.assertRaisesRegex(workflow.WorkflowError,'provenance'):
                    workflow.run_analysis(analysis,flow,Path(directory),False,1,1,False,True,False)
            runner.assert_not_called()

    @unittest.skipUnless(importlib.util.find_spec("ROOT"), "PyROOT not installed")
    def test_native_rdf_bfi_vr_counts_and_full_sr_remain_blinded(self):
        code=r'''
import sys,tempfile,json
from pathlib import Path
sys.path.insert(0,'macro')
import bfi,ROOT,yaml
ROOT.gROOT.SetBatch(True)
with tempfile.TemporaryDirectory() as directory:
 d=Path(directory);source=d/'events.root'
 ROOT.RDataFrame(6).Define('evtFillWgt','1.0').Define('passXValSR','rdfentry_ < 3').Define('passXHighSR','rdfentry_ >= 3').Snapshot('kuSkimTree',str(source))
 samples=d/'samples.json';samples.write_text(json.dumps({'MET16':[str(source)]}))
 base={'analysis':{'name':'Toy_Validation','data_blinding':'validation'},'samples':{'data':['MET16']},'bins':{'TargetSR':{'cuts':['passXValSR == 1']}}}
 config=d/'validation.yaml';config.write_text(yaml.safe_dump(base))
 args=bfi.build_parser().parse_args([str(config),'--samples-json',str(samples),'-o',str(d/'vr'),'--cache-dir',str(d/'cache'),'--threads','1','--no-progress'])
 assert bfi.run_config(str(config),args)==0
 out=d/'vr/output_Z50G50.json'
 result=json.loads(out.read_text());assert result['TargetSR']['data']==[3,3,0.0],result
 bfi.validate_blinding_provenance(out,config)
 # FullRegions follows the original name-based SR blinding even if a raw VR flag is present.
 base['analysis']={'name':'Toy_FullRegions'};base['bins']['TargetSR']['cuts']=['passXHighSR == 1']
 config2=d/'full.yaml';config2.write_text(yaml.safe_dump(base))
 args.configs=[str(config2)];args.output_dir=str(d/'full')
 assert bfi.run_config(str(config2),args)==0
 result=json.loads((d/'full/output_Z50G50.json').read_text())
 assert result['TargetSR']['data']==[0,bfi.BLIND_YIELD,bfi.BLIND_YIELD],result
'''
        result=subprocess.run([sys.executable,'-B','-c',code],cwd=ROOT,capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)

if __name__=='__main__':unittest.main()
