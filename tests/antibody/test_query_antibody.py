'''
pytest -s tests/antibody/test_query_antibody.py

The MySQL connection is bypassed: instances are created without __init__
and list_data is stubbed with canned rows, so the chain-combination
logic can be tested offline.
'''
import re
from unittest import TestCase

from src.bioomics.antibody import QueryAntibody


def ab_row(group, pdb_id, chain_id, chain_no, chain_type):
    return {
        '_group': group,
        'pdb_id': pdb_id, 'model_no': 0, 'chain_id': chain_id,
        'first_chain_id': chain_id, 'chain_no': chain_no, 'chain_type': chain_type,
        'relative_faa': f'{pdb_id}_{chain_id}.fa', 'relative_pdb': f'{pdb_id}_{chain_id}.pdb',
    }


def target_row(group, pdb_id, chain_id, chain_no):
    return {
        '_group': group,
        'pdb_id': pdb_id, 'model_no': 0, 'chain_id': chain_id,
        'chain_no': chain_no, 'relative_faa': f'{chain_id}.fa', 'relative_pdb': f'{chain_id}.pdb',
    }


SEQ_ROWS = [
    {'chain_id': 'H', 'pdb_id': '1HZH', 'uniprot_acc': 'P01857',
        'allele_name': 'IGHV1-2*01', 'pro_seq': 'EVQL'},
]

ANTIBODY_ROWS = [
    # group 1: 1HZH with one heavy and one kappa chain
    ab_row(1, '1HZH', 'H', 1, 'H'),
    ab_row(1, '1HZH', 'L', 2, 'K'),
    # group 2: heavy chain only, no light chain
    ab_row(2, '1AQD', 'H', 1, 'H'),
    # group 3: two heavy + two kappa chains (full Fv pair)
    ab_row(3, '1IGT', 'H1', 1, 'H'),
    ab_row(3, '1IGT', 'H2', 2, 'H'),
    ab_row(3, '1IGT', 'L1', 3, 'K'),
    ab_row(3, '1IGT', 'L2', 4, 'K'),
]

TARGET_ROWS = [
    target_row(1, '1HZH', 'T', 5),
    target_row(3, '1IGT', 'T', 5),
]


def stub_query_antibody():
    obj = QueryAntibody.__new__(QueryAntibody)  # bypass the MySQL connection
    obj.queries = []

    def list_data(query, is_df=False):
        flat = ' '.join(query.split())
        obj.queries.append(flat)
        match = re.search(r'pdb_group = (\d+)', flat)
        group = int(match.group(1)) if match else None
        if 'FROM view_pdb_chain' in flat:
            return [r for r in TARGET_ROWS if r['_group'] == group]
        if 'FROM view_antibody_imgt' in flat:
            return list(SEQ_ROWS)
        if 'FROM view_antibody' in flat:
            # the fixture carries no chain_seq column
            if 'chain_seq' in flat:
                return []
            if group is None:
                return list(ANTIBODY_ROWS)
            return [r for r in ANTIBODY_ROWS if r['_group'] == group]
        return []

    obj.list_data = list_data
    return obj


class TestQueryAntibody(TestCase):

    def setUp(self):
        self.obj = stub_query_antibody()

    # -- row to dict mapping ------------------------------------------

    def test_map_chains(self):
        assert self.obj.map_chains() == {
            '1HZH': {1: 'H', 2: 'K'},
            '1AQD': {1: 'H'},
            '1IGT': {1: 'H', 2: 'H', 3: 'K', 4: 'K'},
        }

    # -- chain selection ----------------------------------------------

    def test_antibody_chains_columns(self):
        df = self.obj.antibody_chains(1)
        assert list(df.columns) == [
            'pdb_id', 'model_no', 'chain_id', 'first_chain_id', 'chain_no',
            'chain_type', 'relative_faa', 'relative_pdb',
        ]
        assert sorted(df['chain_id']) == ['H', 'L']
        assert 'view_antibody' in self.obj.queries[-1]
        assert 'pdb_group = 1' in self.obj.queries[-1]

    def test_antibody_chains_groupby(self):
        g = self.obj.antibody_chains(1, groupby=['pdb_id', 'model_no'])
        assert list(g.groups.keys()) == [('1HZH', 0)]

    def test_heavy_light_chains(self):
        assert list(self.obj.heavy_chains(1)['chain_type']) == ['H']
        assert list(self.obj.light_chains(1)['chain_type']) == ['K']

    def test_target_chains(self):
        df = self.obj.target_chains(1)
        assert list(df['chain_id']) == ['T']
        assert 'view_pdb_chain' in self.obj.queries[-1]

    def test_target_chains_out_of_scope(self):
        assert self.obj.target_chains(2).empty

    def test_group_to_dict(self):
        res = self.obj.group_to_dict(self.obj.target_chains(1))
        assert list(res.keys()) == [('1HZH', 0)]
        assert len(res[('1HZH', 0)]) == 1

    # -- chain combinations -------------------------------------------

    def test_dimer_heavy_light(self):
        assert self.obj.dimer_heavy_light(1) == [{
            'pdb_id': '1HZH', 'model_no': 0,
            'chain_combo': [1, 2], 'chain_label': ['H', 'K'], 'chain_ids': ['H', 'L'],
        }]

    def test_dimer_heavy_light_no_light(self):
        assert self.obj.dimer_heavy_light(2) == []

    def test_dimer_heavy_light_empty_group(self):
        assert self.obj.dimer_heavy_light(999) == []

    def test_dimer_antibody_target(self):
        # every antibody chain (heavy and light) pairs with the target
        assert self.obj.dimer_antibody_target(1) == [
            {'pdb_id': '1HZH', 'model_no': 0, 'chain_combo': [1, 5],
                'chain_label': ['H', 'target'], 'chain_ids': ['H', 'T']},
            {'pdb_id': '1HZH', 'model_no': 0, 'chain_combo': [2, 5],
                'chain_label': ['K', 'target'], 'chain_ids': ['L', 'T']},
        ]

    def test_dimer_antibody_target_no_target(self):
        assert self.obj.dimer_antibody_target(2) == []

    def test_trimer_heavy_light_target(self):
        assert self.obj.trimer_heavy_light_target(1) == [{
            'pdb_id': '1HZH', 'model_no': 0,
            'chain_combo': [1, 2, 5], 'chain_label': ['H', 'K', 'target'],
            'chain_ids': ['H', 'L', 'T'],
        }]

    def test_trimer_no_light(self):
        assert self.obj.trimer_heavy_light_target(2) == []

    def test_tetramer_antibody(self):
        res = self.obj.tetramer_antibody(3)
        assert len(res) == 1
        rec = res[0]
        assert rec['pdb_id'] == '1IGT' and rec['model_no'] == 0
        assert list(rec['chain_combo']) == [1, 2, 3, 4]
        assert list(rec['chain_label']) == ['H', 'H', 'K', 'K']
        assert list(rec['chain_ids']) == ['H1', 'H2', 'L1', 'L2']

    def test_tetramer_needs_pair(self):
        # a single heavy/light chain is not a tetramer candidate
        assert self.obj.tetramer_antibody(1) == []

    def test_pentamer_antibody_target(self):
        res = self.obj.pentamer_antibody_target(3)
        assert len(res) == 1
        rec = res[0]
        assert rec['pdb_id'] == '1IGT' and rec['model_no'] == 0
        assert rec['chain_combo'] == [1, 2, 3, 4, 5]
        assert rec['chain_label'] == ['H', 'H', 'K', 'K', 'target']
        assert rec['chain_ids'] == ['H1', 'H2', 'L1', 'L2', 'T']

    def test_pentamer_needs_pair(self):
        assert self.obj.pentamer_antibody_target(1) == []

    # -- sequence / uniprot passthrough -------------------------------

    def test_ab_heavy_seq(self):
        assert self.obj.ab_heavy_seq() == SEQ_ROWS
        assert 'view_antibody_imgt' in self.obj.queries[-1]
        assert "chain_type = 'H'" in self.obj.queries[-1]

    def test_ab_light_seq(self):
        assert self.obj.ab_light_seq() == SEQ_ROWS
        assert "chain_type IN ('L', 'K')" in self.obj.queries[-1]

    def test_ab_seq(self):
        assert self.obj.ab_seq("('H',)") == []
        assert 'chain_seq IS NOT NULL' in self.obj.queries[-1]

    def test_ab_uniprot(self):
        assert self.obj.ab_uniprot() == []
        assert 'view_pdb_uniprot' in self.obj.queries[-1]

    def test_ab_complex(self):
        assert self.obj.ab_complex() == []
        assert 'view_pdb_uniprot' in self.obj.queries[-1]

