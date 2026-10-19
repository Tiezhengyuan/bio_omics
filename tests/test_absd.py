'''
pytest -s tests/test_absd.py
'''
import tempfile
from datetime import datetime
from pathlib import Path
from unittest import TestCase

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.abomics import Absd


class TestAbsd(TestCase):

    def setUp(self):
        # minimal on-disk layout instead of the real ABSD data dump
        self.data_dir = Path(tempfile.mkdtemp(prefix='absd_'))
        specie_dir = self.data_dir / '2024-01-01' / 'Mus_musculus'
        specie_dir.mkdir(parents=True)
        self.infile = specie_dir / 'igh.fasta'
        rec = SeqRecord(
            Seq('EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYLMTWVRQAPGKGLEWVANIKQDGSEKYYVDSVKGRFTISRD'),
            id='ABSD_TEST_1', description='')
        with open(self.infile, 'w') as f:
            SeqIO.write([rec], f, 'fasta')
        self.obj = Absd(self.data_dir)

    def test_scan_fasta(self):
        res = self.obj.scan_fasta()
        assert len(res) == 1
        assert isinstance(res[0][0], datetime)
        assert res[0][2] == self.infile

    def test_scan_data(self):
        records = list(self.obj.scan_data(self.infile))
        assert len(records) == 1
        assert records[0].id == 'ABSD_TEST_1'

    def test_parse_id(self):
        record = next(self.obj.scan_data(self.infile))
        assert self.obj.parse_id(record) == 'ABSD_TEST_1'

    def _stub_scan_files(self, specie):
        # Absd.get_records/df_specie rely on scan_files, which is not
        # implemented yet; stub it to test the record lookup logic
        self.obj.scan_files = lambda postfix: iter([(specie, self.infile)])

    def test_get_records_match(self):
        # regression: loop variable used to be compared to 'specie_name'
        self._stub_scan_files('Mus_musculus')
        res = self.obj.get_records('Mus_musculus', 'ABSD_TEST_1')
        assert len(res) == 1
        assert res[0].id == 'ABSD_TEST_1'

    def test_get_records_specie_mismatch(self):
        self._stub_scan_files('Mus_musculus')
        assert self.obj.get_records('Homo_sapiens', 'ABSD_TEST_1') == []

    def test_df_specie_not_found(self):
        self.obj.scan_files = lambda postfix: iter([])
        assert self.obj.df_specie('no_such_specie') is None

