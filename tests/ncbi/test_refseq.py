'''
Test src/bioomics/ncbi/refseq.py (Refseq)
example: pytest -s tests/ncbi/test_refseq.py
'''
from tests.helper import *
from src.bioomics import Refseq

@ddt
class TestRefseq(TestCase):

    # fixture: tests/data/NCBI/refseq/mRNA_Prot/human.10.protein.gpff.gz
    # (NCBI RefSeq human subset, 3.8 MB - fetched once, not downloaded at runtime)
    def test_parse_epitope(self):
        infile = '/home/yuan/bio/bio_omics/tests/data/NCBI/refseq/mRNA_Prot/human.10.protein.gpff.gz'
        Refseq(DIR_DATA).parse_epitope(infile)


    def test_process_epitope(self):
        entity_path = os.path.join(DIR_DATA, 'epitope')
        Refseq(DIR_DATA).process_epitope(entity_path)

