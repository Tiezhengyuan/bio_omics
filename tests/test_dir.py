'''
pytest -s tests/test_dir.py
'''
import gzip
import os
import tempfile
from pathlib import Path
from unittest import TestCase

from src.common.dir import Dir


class TestDir(TestCase):

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix='dir_test_'))
        self.obj = Dir(str(self.root))
        # tree:
        #   root/sub1/f1.txt, root/sub1/f2.fasta
        #   root/sub2/deep/f3.txt
        #   root/.hidden
        self.sub1 = self.root / 'sub1'
        self.deep = self.root / 'sub2' / 'deep'
        self.sub1.mkdir()
        self.deep.mkdir(parents=True)
        (self.sub1 / 'f1.txt').write_text('one')
        (self.sub1 / 'f2.fasta').write_text('>r1\nAC\n')
        (self.deep / 'f3.txt').write_text('three')
        (self.root / '.hidden').write_text('hidden')

    def test_init_dir_exists(self):
        assert Dir(str(self.sub1)).init_dir() is True

    def test_init_dir_creates_nested(self):
        target = self.sub1 / 'a' / 'b'
        assert Dir(str(target)).init_dir() is True
        assert target.is_dir()

    def test_recursive_files(self):
        files = sorted(str(p) for p in self.obj.recursive_files())
        assert files == sorted([
            str(self.sub1 / 'f1.txt'),
            str(self.sub1 / 'f2.fasta'),
            str(self.deep / 'f3.txt'),
        ])

    def test_recursive_files_hides_dotfiles(self):
        names = [os.path.basename(p) for p in self.obj.recursive_files()]
        assert '.hidden' not in names

    def test_filter_recursive_files(self):
        files = [str(p) for p in self.obj.filter_recursive_files('.fasta')]
        assert files == [str(self.sub1 / 'f2.fasta')]

    def test_recursive_dirs_leaf_only(self):
        dirs = sorted(str(p) for p in self.obj.recursive_dirs())
        assert dirs == sorted([str(self.sub1), str(self.deep)])

    def test_clear_dir(self):
        self.obj.clear_dir()
        assert not (self.sub1 / 'f1.txt').exists()
        assert not (self.deep / 'f3.txt').exists()
        # hidden files are skipped by recursive_files and survive the cleanup
        assert (self.root / '.hidden').exists()

    def test_format_dir_absolute(self):
        target = self.root / 'new_abs'
        res = Dir(str(target)).format_dir()
        assert res == str(target) + '/'
        assert target.is_dir()

    def test_format_dir_relative(self):
        cwd = os.getcwd()
        self.addCleanup(os.chdir, cwd)
        os.chdir(self.root)
        res = Dir('rel_dir').format_dir()
        assert res == os.path.join(self.root, 'rel_dir') + '/'
        assert (self.root / 'rel_dir').is_dir()

    def test_format_dir_tilde(self):
        home = os.getenv('HOME')
        dirname = 'abomics_fmt_test_tmp'
        target = Path(home) / dirname
        self.addCleanup(lambda: target.is_dir() and target.rmdir())
        res = Dir('~/' + dirname).format_dir()
        assert res == f'{home}/{dirname}/'
        assert target.is_dir()

    def test_cascade_dir(self):
        assert Dir.cascade_dir('/base', 'ab', 3) == '/base'
        assert Dir.cascade_dir('/base', 'abcdefgh', 3) == '/base/abc/def'

    def test_compress_files(self):
        # compress_files only scans the top level of indir
        top1 = self.root / 'x.txt'
        top2 = self.root / 'y.txt'
        top3 = self.root / 'z.csv'
        top1.write_text('one')
        top2.write_text('two')
        top3.write_text('csv')
        info = self.obj.compress_files('.txt')
        assert sorted(info.keys()) == sorted([str(top1), str(top2)])
        assert not top1.exists() and not top2.exists()
        assert top3.exists()
        for path in info:
            with gzip.open(path + '.gz', 'rt') as f:
                assert f.read() in ('one', 'two')
