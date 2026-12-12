'''
pytest -s tests/antibody/test_parse_xml.py
'''
from unittest import TestCase

from src.bioomics.antibody.parse_xml import ParseXml


class TestParseXml(TestCase):

    def test_href_text(self):
        # 'text' is the root level text, shared by all anchors
        xml = '<r>HEAD<a href="/u1">v1</a><a href="/u2">v2</a></r>'
        assert ParseXml.href_text(xml) == [
            {'text': 'HEAD', 'value': 'v1', 'url': '/u1'},
            {'text': 'HEAD', 'value': 'v2', 'url': '/u2'},
        ]

    def test_href_text_no_anchor(self):
        assert ParseXml.href_text('<r>text only</r>') == []

    def test_ul_li_plain(self):
        xml = '<r><ul><li>NCT0001</li><li>NCT0002</li></ul></r>'
        assert ParseXml.ul_li(xml) == [{'text': 'NCT0001'}, {'text': 'NCT0002'}]

    def test_ul_li_links(self):
        # li text is None when the li only contains an anchor
        xml = '<r><ul><li><a href="/x">EMA</a></li></ul></r>'
        assert ParseXml.ul_li(xml) == [{'text': None, 'value': 'EMA', 'url': '/x'}]

    def test_ul_li_strips_tags_and_entities(self):
        xml = '<r><ul><li>A<br>B\u00ae<i>C</i></li></ul></r>'
        assert ParseXml.ul_li(xml) == [{'text': 'ABC'}]

    def test_ul_li_invalid_xml(self):
        assert ParseXml.ul_li('garbage <xml') == []

    def test_tag_substr(self):
        # result runs from the head marker to the end tag (newline stripped)
        text = 'xx<head>foo\nbar</end>zz'
        assert ParseXml.tag_substr(text, '<head>', '</end>') == 'foobar</end>'

    def test_tag_substr_missing_head(self):
        assert ParseXml.tag_substr('body only', '<head>', '</end>') is None

    def test_tag_substr_missing_end(self):
        assert ParseXml.tag_substr('<head>body', '<head>', '</end>') is None
