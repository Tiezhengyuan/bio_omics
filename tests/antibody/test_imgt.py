'''
pytest -s tests/antibody/test_imgt.py
'''
from unittest import TestCase

from src.bioomics.antibody import Imgt


def instance():
    # bypass __init__ so no local IMGT data dump is required
    return Imgt.__new__(Imgt)


class TestImgt(TestCase):

    def test_parse_inn(self):
        text = '<tr><td>INN Number</td><td>9447</td></tr>'
        res = instance().parse_inn(text)
        assert res['inn']['inn_number'] == ['9447']

    def test_parse_inn_id(self):
        text = '<tr><td>INN</td><td>narnatumab</td></tr>'
        res = instance().parse_inn(text)
        assert res['inn']['id'] == ['narnatumab']

    def test_parse_inn_prop_list(self):
        text = '<tr><td>INN Prop. List</td>' + \
            '<td><a href="/list/L105">L105</a> (2011)</td></tr>'
        res = instance().parse_inn(text)
        assert res['inn']['prop_list'] == ['L105']
        assert res['inn']['prop_list_year'] == ['2011']

    def test_parse_inn_empty(self):
        # always returns the 'inn' level even without matches
        assert instance().parse_inn('nothing') == {'inn': {}}

    def test_parse_name(self):
        text = '<tr><td>Common name</td><td>RON8</td></tr>' + \
            '<tr><td>Species</td><td>Homo sapiens (human)</td></tr>'
        res = instance().parse_name(text)
        assert res['common_name'] == ['RON8']
        assert res['species'] == ['Homo sapiens (human)']

    def test_parse_name_empty(self):
        assert instance().parse_name('') == {}

    def test_parse_product(self):
        text = '<tr><td>Development status</td><td>Approved</td></tr>'
        res = instance().parse_product(text)
        assert res['development_status'] == ['Approved']

    def test_parse_product_company(self):
        text = '<tr><td>Company</td>' + \
            '<td><a href="https://example.com">ACME</a></td></tr>'
        res = instance().parse_product(text)
        assert res['company'][0]['value'] == 'ACME'
        assert res['company'][0]['url'] == 'https://example.com'
        assert 'text' in res['company'][0]

    def test_parse_product_empty(self):
        assert instance().parse_product('no table here') == {}

    def test_parse_clinical(self):
        text = '<tr><td>Clinical trials</td>' + \
            '<td><ul><li>NCT0001</li><li>NCT0002</li></ul></td></tr>'
        res = instance().parse_clinical(text)
        assert res['clinical_trials'] == [{'text': 'NCT0001'}, {'text': 'NCT0002'}]

    def test_parse_clinical_links(self):
        text = '<tr><td>Authority decisions</td>' + \
            '<td><ul><li><a href="/x/EMA">EMA</a></li></ul></td></tr>'
        res = instance().parse_clinical(text)
        rec = res['authority_decisions'][0]
        assert rec['value'] == 'EMA'
        assert rec['url'] == '/x/EMA'

    def test_parse_clinical_empty(self):
        assert instance().parse_clinical('nothing') == {}
