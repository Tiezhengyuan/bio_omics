'''
pytest -s tests/antibody/test_sabdab.py
'''
import tempfile
from collections import defaultdict
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from src.bioomics.antibody import Sabdab


class TestSabdab(TestCase):

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix='sabdab_'))
        self.obj = Sabdab(str(self.root))
        self.summary_dir = self.root / 'SAbDab' / 'summary'

    def test_init_dirs(self):
        assert self.obj.outdir == str(self.root / 'SAbDab')
        assert self.obj.summary_dir == str(self.summary_dir)
        assert Path(self.obj.outdir).is_dir()
        assert Path(self.obj.summary_dir).is_dir()

    @patch('src.bioomics.antibody.sabdab.requests.get')
    def test_retrieve_pdb_ids(self, mock_get):
        mock_get.return_value.text = '1HZH\n1AQD\n'
        res = self.obj.retrieve_sabdab_pdb_ids()
        assert '1HZH' in res and '1AQD' in res
        assert mock_get.call_args[0][0] == f'{Sabdab.url}/sabdab_pdbs_list.txt'

    @patch('src.bioomics.antibody.sabdab.requests.get', side_effect=OSError('down'))
    def test_retrieve_pdb_ids_fail(self, _mock_get):
        assert self.obj.retrieve_sabdab_pdb_ids() == []

    def test_download_summary_empty(self):
        meta = defaultdict(int)
        assert list(self.obj.download_summary([], meta)) == []

    @patch('src.bioomics.antibody.sabdab.subprocess.run')
    def test_download_summary_download(self, mock_run):
        # wget is mocked, so the tsv never lands on disk
        assert list(self.obj.download_summary(['1HZH'])) == [('1HZH', None)]
        endpoint = f'{Sabdab.url}/1HZH/summary/1HZH.tsv'
        assert mock_run.call_args[0][0] == [
            'wget', '-c', endpoint, '-P', self.obj.summary_dir,
        ]

    def test_download_summary_skip_existing(self):
        # the pre-check looks up the raw (lower case) pdb id on disk,
        # so the fixture file must be lower case to skip the download
        outfile = self.summary_dir / '1aqd.tsv'
        outfile.write_text('summary')
        meta = defaultdict(int)
        # the yielded record upper cases the pdb id
        assert list(self.obj.download_summary(['1aqd'], meta)) == [
            ('1AQD', str(outfile)),
        ]
        assert meta['skip'] == 1

    @patch('src.bioomics.antibody.sabdab.subprocess.run', side_effect=OSError('wget missing'))
    def test_download_summary_fail(self, _mock_run):
        meta = defaultdict(int)
        assert list(self.obj.download_summary(['1HZH'], meta)) == [('1HZH', None)]
        assert meta['fail'] == 1
        err_file = Path(self.obj.outdir) / 'error_summary.txt'
        assert '1HZH' in err_file.read_text()
