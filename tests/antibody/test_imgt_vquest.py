'''
pytest -s tests/antibody/test_imgt_vquest.py
'''
import tempfile
from pathlib import Path
from unittest import TestCase

from Bio import SeqIO

from src.bioomics.antibody import ImgtVquest


class TestImgtVquest(TestCase):

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix='vquest_'))
        self.obj = ImgtVquest(self.root)
        # V-QUEST reference layout: <data_dir>/V-QUEST/<specie>/<type>/*_V.fasta
        vdir = self.root / 'V-QUEST' / 'Homo_sapiens' / 'TRBV'
        vdir.mkdir(parents=True)
        (vdir / 'TRBV1_V.fasta').write_text('>TRBV1*01\nATG.AAATTT\n')
        (vdir / 'TRBV2_V.fasta').write_text('>TRBV2*01\nTTTCCCGGG\n')
        # a repeated id must not be exported twice
        (vdir / 'TRBV1_dup_V.fasta').write_text('>TRBV1*01\nATGAAATTT\n')

    def test_pro_ref(self):
        outdir = self.root / 'ref'
        outdir.mkdir()
        outfile = self.obj.pro_ref(outdir, 'V')
        assert outfile == outdir / 'IMGT_V.fasta'
        records = list(SeqIO.parse(outfile, 'fasta'))
        # gaps removed, dna translated, ids deduplicated
        assert sorted(r.id for r in records) == ['TRBV1*01', 'TRBV2*01']
        assert sorted(str(r.seq) for r in records) == ['FPG', 'MKF']
