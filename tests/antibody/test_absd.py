'''
pytest -s tests/antibody/test_absd.py
'''
import tempfile
from datetime import datetime
from pathlib import Path
from unittest import TestCase

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.bioomics.antibody import Absd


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

    def test_df_specie(self):
        label_file = self.data_dir / '2024-01-01' / 'Mus_musculus' / 'igh_V_labels.csv'
        pd.DataFrame({
            'seq': ['AAA', 'CCCCC', 'GG'],
            'chain_type': ['H', 'K', 'L'],
            'cdr': [123, 123, 12],
        }).to_csv(label_file, index=False)
        self.obj.scan_files = lambda postfix: iter([('Mus_musculus', label_file)])
        res = self.obj.df_specie('Mus_musculus')
        # chain types mapped and sorted: Heavy < Kappa < Lambda
        assert list(res['chain_type']) == ['Heavy', 'Kappa', 'Lambda']
        assert list(res['seq_len']) == [3, 5, 2]

    def test_df_specie_other_specie(self):
        self.obj.scan_files = lambda postfix: iter([('Mus_musculus', 'unused')])
        assert self.obj.df_specie('Homo_sapiens') is None

    def test_scan_fasta_sorted_by_date(self):
        older = self.data_dir / '2023-01-01' / 'Homo_sapiens'
        older.mkdir(parents=True)
        (older / 'igh.fasta').write_text('>ABSD_OLD_1\nEVQL\n')
        res = self.obj.scan_fasta()
        # oldest release first
        assert res[0][2] == older / 'igh.fasta'
        assert res[0][0] == datetime(2023, 1, 1)
        assert res[0][0] < res[1][0]

