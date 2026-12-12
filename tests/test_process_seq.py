'''
pytest -s tests/test_process_seq.py
'''
import tempfile
from pathlib import Path
from unittest import TestCase

from src.bioomics.abomics.process_seq import ProcessSeq


class TestProcessSeq(TestCase):

    def test_insert_chr(self):
        assert ProcessSeq.insert_chr('ABCD', {2: '['}) == 'AB[CD'

    def test_insert_chr_offset(self):
        # later indices are shifted by the already inserted characters
        assert ProcessSeq.insert_chr('ABCD', {1: 'x', 3: 'y'}) == 'AxBCyD'

    def test_insert_chr_empty(self):
        assert ProcessSeq.insert_chr('ABCD', {}) == 'ABCD'

    def test_encompass(self):
        assert ProcessSeq.encompass('ABCDEFG', [(1, 3), (5, 6)], '[', ']') == 'A[BC]DE[F]G'

    def test_encompass_empty(self):
        assert ProcessSeq.encompass('ABC', [], '[', ']') == 'ABC'

    def test_encompass_substr(self):
        assert ProcessSeq.encompass_substr('AxxByyC', ['xx', 'yy'], '<', '>') == 'A<xx>B<yy>C'

    def test_encompass_substr_missing(self):
        # substrings without a match are skipped, sequence unchanged
        assert ProcessSeq.encompass_substr('AxxByyC', ['zz'], '[', ']') == 'AxxByyC'

    def test_to_fasta(self):
        outfile = Path(tempfile.mkdtemp(prefix='seq_')) / 'out.fasta'
        data = [
            {'id': 'r1', 'seq': 'ACDE', 'description': 'demo'},
            {'id': 'r2', 'seq': 'FG'},
        ]
        assert ProcessSeq.to_fasta(data, str(outfile)) is True
        lines = outfile.read_text().splitlines()
        assert lines == ['>r1 demo', 'ACDE', '>r2', 'FG']

    def test_to_fasta_invalid(self):
        # a record without an id prints the error and reports failure
        assert ProcessSeq.to_fasta([{'seq': 'AC'}]) is False

    def test_mask_seq_default(self):
        assert ProcessSeq.mask_seq('AA[xy]BB[zw]CC') == 'AA<CDR1>BB<CDR2>CC'

    def test_mask_seq_custom_labels(self):
        assert ProcessSeq.mask_seq('AA[xy]BB[zw]CC', labels=['p', 'q']) == 'AApBBqCC'

    def test_mask_seq_no_match(self):
        assert ProcessSeq.mask_seq('AABBCC') is None

    def test_digit_cdr_mask(self):
        assert ProcessSeq.digit_cdr_mask('AA<CDR1>BB<CDR2>CC') == 'AA1BB2CC'
        assert ProcessSeq.digit_cdr_mask('A<CDR1>B<CDR2>C<CDR3>') == 'A1B2C'

    def test_digit_cdr_mask_empty(self):
        assert ProcessSeq.digit_cdr_mask('') == ''
        assert ProcessSeq.digit_cdr_mask(None) is None

    def test_trim_cdr3(self):
        # keep everything up to the third bracketed region (CDR3)
        assert ProcessSeq.trim_cdr3('A[1]B[2]C[3]D') == 'A[1]B[2]C'

    def test_trim_cdr3_no_cdr3(self):
        assert ProcessSeq.trim_cdr3('A[1]B') == 'A[1]B'

    def test_trim_cdr3_empty(self):
        assert ProcessSeq.trim_cdr3('') == ''
        assert ProcessSeq.trim_cdr3(None) is None
