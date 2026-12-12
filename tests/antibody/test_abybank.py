'''
pytest -s tests/antibody/test_abybank.py
'''
from unittest import TestCase
from unittest.mock import patch

from src.bioomics.antibody import Abybank


HTML = '''
<html><body>
<a href="/LH_Combined_Kabat/1HZH_0.pdb">1HZH_0.pdb</a>
<a href="/LH_Combined_Kabat/12E8_1.pdb">12E8_1.pdb</a>
<a href="/LH_Combined_Kabat/index.html">index</a>
</body></html>
'''


class FakeResponse:
    text = HTML


class TestAbybank(TestCase):

    def test_parse_pdb_id(self):
        res = Abybank().parse_pdb_id(FakeResponse())
        assert res == ['1HZH', '12E8']

    @patch('src.bioomics.antibody.abybank.requests.get', return_value=FakeResponse())
    def test_pull_pdb_records(self, mock_get):
        res = Abybank(verbose=True).pull_pdb_records()
        # 3 chain setups x 3 numberings x 2 pdb ids, deduplicated via set()
        assert len(res) == 18
        assert ('1HZH', 'LH', 'Kabat') in res
        assert ('12E8', 'H', 'Martin') in res
        assert mock_get.call_count == 9
