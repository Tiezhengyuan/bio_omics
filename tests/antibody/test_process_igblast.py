'''
pytest -s tests/antibody/test_process_igblast.py
'''
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from src.bioomics.antibody.process_igblast import ProcessIgblast


class TestProcessIgblast(TestCase):

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix='igblast_'))
        self.bin_dir = self.root / 'bin'
        self.bin_dir.mkdir()
        self.obj = ProcessIgblast(str(self.bin_dir))
        self.fa = self.root / 'queries.fasta'
        self.fa.write_text('>r1\nEVQL\n')

    def test_bin_dir_registered(self):
        assert str(self.bin_dir) in sys.path

    @patch('src.bioomics.antibody.process_igblast.subprocess.run')
    def test_build_pro_db_default_outdir(self, mock_run):
        outprefix = str(self.fa.parent / 'queries')
        assert self.obj.build_pro_db(self.fa) == outprefix
        assert mock_run.call_args[0][0] == [
            str(self.bin_dir / 'makeblastdb'), '-parse_seqids', '-dbtype', 'prot',
            '-in', str(self.fa), '-out', outprefix,
        ]

    @patch('src.bioomics.antibody.process_igblast.subprocess.run')
    def test_build_pro_db_custom_outdir(self, mock_run):
        outdir = self.root / 'db'
        assert self.obj.build_pro_db(self.fa, outdir) == str(outdir / 'queries')
        assert outdir.is_dir()

    @patch('src.bioomics.antibody.process_igblast.subprocess.run')
    def test_build_pro_db_fail(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(1, 'makeblastdb')
        assert self.obj.build_pro_db(self.fa) is None

    @patch('src.bioomics.antibody.process_igblast.subprocess.run')
    def test_igblastp_default_outfmt(self, mock_run):
        outfile = self.root / 'out.xml'
        assert self.obj.igblastp(self.fa, '/db/v', outfile) == 'succeed'
        assert mock_run.call_args[0][0] == [
            str(self.bin_dir / 'igblastp'), '-query', str(self.fa),
            '-outfmt', '5', '-out', str(outfile), '-germline_db_V', '/db/v',
        ]

    @patch('src.bioomics.antibody.process_igblast.subprocess.run')
    def test_igblastp_outfmt_19(self, mock_run):
        self.obj.igblastp(self.fa, '/db/v', self.root / 'o.tsv', outfmt=19)
        assert '19' in mock_run.call_args[0][0]

    @patch('src.bioomics.antibody.process_igblast.subprocess.run')
    def test_igblastp_fail(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(1, 'igblastp')
        assert self.obj.igblastp(self.fa, '/db/v', self.root / 'o.xml') == 'fail'
