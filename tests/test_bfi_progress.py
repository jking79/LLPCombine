"""Keep the optional progress helper out of macOS Cling sessions."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "macro"))
import bfi


class ProgressTests(unittest.TestCase):
    def test_macos_never_declares_optional_helper(self):
        root = MagicMock()
        with patch.dict(sys.modules, {"ROOT": root}), patch.object(sys, "platform", "darwin"):
            backend = bfi.RDFBackend(8)
        root.gInterpreter.Declare.assert_not_called()
        self.assertFalse(backend._progress)

    def test_explicit_disable_on_linux(self):
        root = MagicMock()
        with patch.dict(sys.modules, {"ROOT": root}), patch.object(sys, "platform", "linux"):
            backend = bfi.RDFBackend(8, progress=False)
        root.gInterpreter.Declare.assert_not_called()
        self.assertFalse(backend._progress)

    def test_linux_retains_helper(self):
        root = MagicMock()
        root.gInterpreter.Declare.return_value = True
        with patch.dict(sys.modules, {"ROOT": root}), patch.object(sys, "platform", "linux"):
            backend = bfi.RDFBackend(8)
        root.gInterpreter.Declare.assert_called_once_with(bfi._PROGRESS_CPP)
        self.assertTrue(backend._progress)

    @unittest.skipUnless(importlib.util.find_spec("ROOT"), "PyROOT not installed")
    def test_native_sidecar_counts_in_fresh_root_process(self):
        code = '''
from pathlib import Path
import tempfile,sys
sys.path.insert(0,'macro')
import bfi,ROOT
ROOT.gROOT.SetBatch(True)
with tempfile.TemporaryDirectory() as d:
 d=Path(d);source=d/'skim.root';friend=d/'sidecar.root'
 ROOT.RDataFrame(6).Define('evtFillWgt','double(rdfentry_+1)').Snapshot('kuSkimTree',str(source))
 ROOT.RDataFrame(6).Define('latecut_2p75_keep','rdfentry_ % 2 == 0').Snapshot('kuSkimTree',str(friend))
 side={'prefix':'latecut_2p75_','files':{str(source):str(friend)},'manifest_path':'local-smoke'}
 engine=bfi.RDFBackend(threads=8,sidecar=side,sidecar_fields=['keep'],progress=False)
 book=engine.book_yields([str(source)],{'selected':['bfiLate_keep']},True)
 engine.run([book])
 assert book.result()['selected']==(3,9.0,35.0),book.result()
'''
        result = subprocess.run([sys.executable, "-B", "-c", code],
                                cwd=Path(__file__).resolve().parents[1], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
