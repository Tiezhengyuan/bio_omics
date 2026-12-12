'''
Test src/bioomics/ncbi/parse_id.py (ParseID)
example: pytest -s tests/ncbi/test_parse_id.py
'''
from tests.helper import *
from src.bioomics import ParseID

from unittest import skipUnless

# the collab mapping dump must be downloaded from NCBI FTP (multi-GB set) -
# only run when the file is already available locally
COLLAB_FILE = os.path.join(DIR_DATA, 'NCBI', 'gene', 'DATA',
    'gene_refseq_uniprotkb_collab.gz')

@ddt
class TestParseID(TestCase):

    def setUp(self) -> None:
        self.c = ParseID(nrows=10)

    @skipUnless(os.path.isfile(COLLAB_FILE),
        'gene_refseq_uniprotkb_collab.gz not available locally')
    @data(
        # accessions present in the first nrows=10 rows of the local
        # collab dump (file versioned: fetched 2026-12, starts at AP_000002.1)
        ['#NCBI_protein_accession', "AP_000002.1"],
        ["UniProtKB_protein_accession", "A0A9W3HR54"],
    )
    @unpack
    def test_gene_mapp(self, index_key, expect):
        res = self.c.gene_map(COLLAB_FILE, index_key)
        # gene_map yields worker pools -> chunks -> (accession, group) tuples
        accs = {acc for pool in res for chunk in pool for acc, _ in chunk}
        assert expect in accs

