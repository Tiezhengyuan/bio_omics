'''
pytest -s tests/test_process_data.py
'''
import json
import tempfile
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

import pandas as pd

from src.bioomics.abomics.process_data import ProcessData


class TestProcessData(TestCase):

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix='pdata_'))
        self.obj = ProcessData(self.root)

    def test_init_dir_creates_nested(self):
        target = self.root / 'a' / 'b' / 'c'
        assert ProcessData.init_dir(target) is True
        assert target.is_dir()

    def test_init_dir_existing(self):
        assert ProcessData.init_dir(self.root) is True

    def test_recursive_files_hides_dotfiles(self):
        (self.root / 'keep.txt').write_text('a')
        (self.root / 'sub').mkdir()
        (self.root / 'sub' / 'keep2.txt').write_text('b')
        (self.root / '.hidden').write_text('c')
        files = sorted(str(p) for p in ProcessData.recursive_files(self.root))
        assert files == sorted([
            str(self.root / 'keep.txt'),
            str(self.root / 'sub' / 'keep2.txt'),
        ])

    def test_to_label_csv(self):
        df = pd.DataFrame({'text': ['a', 'b', 'c'], 'label': ['x', 'y', 'z']})
        outfile = self.root / 'labels.csv'
        ProcessData.to_label_csv(df, outfile)
        lines = outfile.read_text().splitlines()
        # no header, no index, all rows kept
        assert set(lines) == {'a,x', 'b,y', 'c,z'}

    def test_load_json(self):
        infile = self.root / 'data.json'
        infile.write_text(json.dumps({'a': 1}))
        assert ProcessData.load_json(infile) == {'a': 1}

    def test_load_json_missing(self):
        assert ProcessData.load_json(self.root / 'nope.json') == {}

    def test_load_json_invalid(self):
        infile = self.root / 'bad.json'
        infile.write_text('{not json')
        assert ProcessData.load_json(infile) == {}

    def test_save_json(self):
        outfile = self.root / 'out.json'
        assert ProcessData.save_json({'b': 2, 'a': 1}, outfile) is True
        assert json.loads(outfile.read_text()) == {'a': 1, 'b': 2}

    def test_save_json_failure(self):
        subdir = self.root / 'sub'
        subdir.mkdir()
        # target is a directory -> open fails -> False
        assert ProcessData.save_json({'a': 1}, subdir) is False

    def test_load_data_existing(self):
        infile = self.root / 'data.json'
        infile.write_text(json.dumps({'k': 'v'}))
        assert self.obj.load_data(infile, default_data={'d': 0}) == {'k': 'v'}
        assert self.obj.data == {'k': 'v'}

    def test_load_data_missing(self):
        sentinel = {'d': 0}
        assert self.obj.load_data(self.root / 'nope.json', default_data=sentinel) is sentinel
        assert self.obj.data is sentinel

    def test_retrieve_data(self):
        self.obj.data = {}
        texts = [('A', 'acgt'), ('B', ''), ('A', 'acgt')]
        func = lambda t: {'len': len(t)} if t else None
        self.obj.retrieve_data(iter(texts), func)
        assert self.obj.data == {'A': {'len': 4}, 'B': {}}

    def test_scan_text(self):
        (self.root / 'f1.txt').write_text('one')
        (self.root / '.dot.txt').write_text('hidden')
        res = {acc: text for acc, text in self.obj.scan_text()}
        assert res == {'f1.txt': 'one'}
