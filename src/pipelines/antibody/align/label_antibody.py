#!/usr/bin/python
'''
requirements:
    - view_antibody
example:
    - parallel -j8 bomics label_antibody ::: {0..241}
    - bomics label_antibody 0
function:
    - identify protein and insert data into table label_chain
    - identify complex and insert data into table label_complex
'''
from src.common.ab_helper import *
import sys
import pandas as pd
from bioomics.antibody import QueryAntibody

def ab_chain(params, meta):
    pdb_group = params['group_no']
    table_name = params['table_name']
    query = f"""
        SELECT pdb_id, chain_id, first_chain_id, chain_type
        FROM view_antibody
        WHERE pdb_group = {pdb_group}
            AND chain_id NOT IN (
                SELECT chain_id from {table_name}
            )
    """
    rows = QueryComplex(params['verbose']).list_data(query)
    meta['ab_chain'] += len(rows)
    for row in rows:
        rec = (row['pdb_id'], row['chain_id'], row['first_chain_id'],
            row['chain_type'], 'Ab',)
        yield rec

def sort_ids(item:dict):
    df = pd.DataFrame({
        'no': item['chain_combo'],
        'label': item['chain_label'],
        'ids': item['chain_ids'],
    }).sort_values('no')
    pdb_id = item['pdb_id']
    model_no = int(item['model_no'])
    chain_combo = df['no'].str.cat(sep='-')
    chain_label = df['label'].str.cat(sep='-')
    combo_id = f"{pdb_id}_{item['model_no']}_{chain_combo}"
    combo = len(df)
    chain_ids = df['ids'].str.cat(sep=',')
    return pdb_id, model_no, combo_id, chain_combo, chain_label, combo, chain_ids


def heav_light(params, meta):
    category = 'AbAb'
    qc = QueryComplex(params['verbose'])
    combo_ids = qc.combo_ids(params['group_no'], category)

    qa = QueryAntibody(params['verbose'])
    res = qa.dimer_heavy_light(params['group_no'])
    for item in res:
        rec = sort_ids(item) + (category,)
        if rec[2] not in combo_ids:
            meta['heavy-light'] += 1
            yield rec

def chain_target(params, meta):
    category = 'AbAg'
    qc = QueryComplex(params['verbose'])
    combo_ids = qc.combo_ids(params['group_no'], category)

    qa = QueryAntibody(params['verbose'])
    res = qa.dimer_antibody_target(params['group_no'])
    for item in res:
        rec = sort_ids(item)+ (category,)
        if rec[2] not in combo_ids:
            meta['chain-target'] += 1
            yield rec

def heavy_light_target(params, meta):
    category = 'Ab2Ag'
    qc = QueryComplex(params['verbose'])
    combo_ids = qc.combo_ids(params['group_no'], category)

    qa = QueryAntibody(params['verbose'])
    res = qa.trimer_heavy_light_target(params['group_no'])
    for item in res:
        rec = sort_ids(item) + (category,)
        if rec[2] not in combo_ids:
            meta['heavy-light-target'] += 1
            yield rec

def heavy2_light2(params, meta):
    category = 'Ab2Ab2'
    qc = QueryComplex(params['verbose'])
    combo_ids = qc.combo_ids(params['group_no'], category)

    qa = QueryAntibody(params['verbose'])
    res = qa.tetramer_antibody(params['group_no'])
    for item in res:
        rec = sort_ids(item) + (category,)
        if rec[2] not in combo_ids:
            meta['antibody'] += 1
            yield rec

def antibody_target(params, meta):
    category = 'Ab2Ab2Ag'
    qc = QueryComplex(params['verbose'])
    combo_ids = qc.combo_ids(params['group_no'], category)

    qa = QueryAntibody(params['verbose'])
    res = qa.pentamer_antibody_target(params['group_no'])
    for item in res:
        rec = sort_ids(item) + (category,)
        if rec[2] not in combo_ids:
            meta['antibody-target'] += 1
            yield rec

if __name__ == "__main__":
    params.update({
        'chunk_size': 5,
    })

    # skip when the integer is out of the scope of pdb_group in meta_pdb
    group_no = params['group_no']
    try:
        group_no = int(group_no)
        params.update({'group_no': group_no})
    except (TypeError, ValueError):
        sys.exit(f'Error: pdb_group must be an integer, got {group_no!r}')
    rows = QueryComplex(params['verbose']).list_data(f"""
        SELECT COUNT(*) AS n FROM meta_pdb
        WHERE pdb_group = {group_no}
    """)
    if not rows or rows[0]['n'] == 0:
        print(f'Skip: pdb_group {group_no} is out of scope of meta_pdb')
        sys.exit(0)

    # label chain
    pool = [
        ab_chain,
    ]
    for func in pool:
        params.update({
            'table_name': 'label_chain',
            'table_cols': ['pdb_id', 'chain_id', 'first_chain_id',
                'chain_label', 'category'],
        })
        record_iter = func(params, meta)
        bc = BuildComplex(params['verbose'], params['chunk_size'])
        bc.insert_batch_records(record_iter, params['table_name'], params['table_cols'])

    # label complex
    pool = [
        heav_light, 
        chain_target,
        heavy_light_target,
        heavy2_light2,
        antibody_target,
    ]
    for func in pool:
        params.update({
            'table_name': 'label_complex',
            'table_cols': ['pdb_id', 'model_no', 'combo_id', 'chain_combo',
                'chain_label', 'combo', 'chain_ids', 'category'],
        })
        record_iter = func(params, meta)
        bc = BuildComplex(params['verbose'], params['chunk_size'])
        bc.insert_batch_records(record_iter, params['table_name'], params['table_cols'])

    footer(meta)