'''
pytest -s tests/antigen/test_epitope_mapping.py
'''
import tempfile
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from src.bioomics.antigen import EpitopeMapping


class TestEpitopeMapping(TestCase):

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix='epi_'))
        self.json_file = self.root / 'input.json'
        self.params = {
            'epi_ann_dir': self.root / 'ann',
            'epi_rnn_dir': self.root / 'rnn',
            'epi_esm_dir': self.root / 'esm',
        }

    def _predict(self, predictor):
        self.params['predictor'] = predictor
        obj = EpitopeMapping(self.params)
        with patch('src.bioomics.antigen.epitope_mapping.subprocess.run') as mock_run:
            mock_run.return_value.returncode = 0
            res = obj.predict(self.json_file)
        call = mock_run.call_args
        return res, call[0][0], call[1]

    def test_predict_ann(self):
        res, cmd, kwargs = self._predict('ANN')
        assert res == 0
        assert cmd == [
            'uv', 'run', '--project', str(self.params['epi_ann_dir']),
            'python', 'app.py', str(self.json_file),
        ]
        assert kwargs['cwd'] == str(self.params['epi_ann_dir'])
        assert kwargs['check'] is True

    def test_predict_rnn(self):
        _, cmd, kwargs = self._predict('RNN')
        assert cmd[3] == str(self.params['epi_rnn_dir'])
        assert kwargs['cwd'] == str(self.params['epi_rnn_dir'])

    def test_predict_esm(self):
        _, cmd, kwargs = self._predict('ESM')
        assert cmd[3] == str(self.params['epi_esm_dir'])
        assert kwargs['cwd'] == str(self.params['epi_esm_dir'])

    def test_predict_unknown_predictor(self):
        # unknown predictor: project dir stays None
        res, cmd, kwargs = self._predict('XYZ')
        assert res == 0
        assert cmd[3] == 'None'

    def test_predict_failure(self):
        self.params['predictor'] = 'ANN'
        obj = EpitopeMapping(self.params)
        with patch('src.bioomics.antigen.epitope_mapping.subprocess.run',
                side_effect=OSError('boom')):
            assert obj.predict(self.json_file) == 1
