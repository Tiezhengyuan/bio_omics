'''
pytest -s tests/antibody/test_parse_absd.py
'''
from unittest import TestCase

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.bioomics.antibody.parse_absd import ParseAbsd


def instance(id_str, desc):
    record = SeqRecord(Seq('EVQLVESGG'), id=id_str, description=desc)
    return ParseAbsd(record)


class TestParseAbsd(TestCase):

    def test_absd_id(self):
        assert instance('ABSD_1|||x', 'ABSD_1|||x').absd_id() == 'ABSD_1'

    def test_absd_id_plain(self):
        assert instance('ABSD_2', 'ABSD_2').absd_id() == 'ABSD_2'

    def test_db_source(self):
        rec = instance('ABSD_1',
            'ABSD_1|||IMGT;IGHV1;Human;src1|||PDB;1HZH;Mouse;src2')
        assert rec.db_source() == [
            {'header': 'IMGT', 'dxref_id': 'IGHV1', 'vgene_family': 'Human', 'source': 'src1'},
            {'header': 'PDB', 'dxref_id': '1HZH', 'vgene_family': 'Mouse', 'source': 'src2'},
        ]

    def test_db_source_short_fields(self):
        # zip stops at the shortest side, missing fields are dropped
        rec = instance('ABSD_1', 'ABSD_1|||IMGT;IGHV1')
        assert rec.db_source() == [{'header': 'IMGT', 'dxref_id': 'IGHV1'}]

    def test_db_source_no_crossref(self):
        rec = instance('ABSD_1', 'ABSD_1')
        assert rec.db_source() == []
