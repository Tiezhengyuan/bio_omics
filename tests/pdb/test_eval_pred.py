'''
- pytest -s tests/PDB/test_eval_pred.py
'''
import os
import sys
from pathlib import Path
from unittest import skipUnless

from ..helper import *
from src.bioomics import EvalPred

# MM-align++ binary compiled from zhanggroup.org source (see tests/simulation)
MMALIGN_DIR = Path(src_dir, 'bioomics', 'tools', 'external')

@ddt
class TestEvalPred(TestCase):

    def setUp(self):
        # ensure the console scripts of the active python environment
        # (e.g. .venv/bin/prodigy) are reachable without shell activation
        bin_dir = os.path.dirname(sys.executable)
        if bin_dir not in os.environ.get('PATH', ''):
            os.environ['PATH'] = os.pathsep.join([bin_dir, os.environ.get('PATH', '')])

    @skipUnless((MMALIGN_DIR / 'MMalign').exists(), 'MMalign not available')
    @data(
        # identical chain seq but different experimental data
        ['103M_0_A_0.pdb', '8F9I_0_A_0.pdb'],
    )
    @unpack
    def test_tmalign(self, pdb1, pdb2):
        pdb1 = os.path.join(DATA_DIR, 'PDB',  pdb1)
        pdb2 = os.path.join(DATA_DIR, 'PDB',  pdb2)
        res = EvalPred(MMALIGN_DIR).TMalign(pdb1, pdb2)
        assert res['TM1'] == res['TM2']

    @data(
        # contacts exist
        ['1RZI.pdb', -98.5, 5.8e-73, True,],
        # no contact due to single chain
        ['6BSX_0_A_0.pdb', None, None, False],
    )
    @unpack
    def test_prodigy(self, pdb, expect_affinity, expect_dc, expect_contacts):
        pdb_file = os.path.join(DATA_DIR, 'PDB',  pdb)
        res = EvalPred().prodigy(pdb_file)
        assert res.get('binding_affinity') == expect_affinity
        assert res.get('dissociation_constant') == expect_dc
        assert res['contacts'] == expect_contacts

