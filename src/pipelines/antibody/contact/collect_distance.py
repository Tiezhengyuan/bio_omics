#!/usr/bin/python
'''
requirements:
    - table combo2_distance (relative_pkl of Ca distance, from complex_contacts)
    - view_antibody
example:
    - uv run bomics collect_distance
function:
    - collect distance meta of antibody in antibody-antigen complex
    - count contacts of Ca at cutoff pool
'''
from src.common.ab_helper import *
import pandas as pd

from contacts.common import ProcessPickle
from contacts.distance.distance_process import DistanceProcess


def get_meta(table_name):
    query = f"""
        select D.pdb_id, D.combo_id, S.chain_combo, D.relative_pkl
        from {table_name} D
        left join combo2 S on D.combo_id = S.combo_id
        where D.pdb_id in (
            select distinct pdb_id from view_antibody
        )
        AND D.relative_pkl is not null
    ;"""
    rows = QueryComplex(params['verbose']).list_data(query)
    df = pd.DataFrame(rows)
    info = {
        'table_name': table_name,
        'pdb': df['pdb_id'].nunique(),
        'combo': df['combo_id'].nunique(),
        'regions': len(rows),
    }
    print(info)
    return rows


if __name__ == "__main__":
    args = {
        'verbose': params['verbose'],
        'overwrite': False,
        'data_dir': params['simulate_dir'],
    }
    outdir = params['output_dir'] / 'collect' / 'distance'
    outdir.mkdir(parents=True, exist_ok=True)
    tables = ['combo2_distance']

    for table_name in tables:
        dist_meta = get_meta(table_name)

        # count contacts
        cutoff_pool = [1, 3, 5, 10, 15, 20, 30, 50]
        outfile = outdir / f"count_contacts_{table_name}.pkl"
        res = {}
        if args['overwrite'] or not outfile.is_file():
            print(f"Try to count contacts of Ca: {table_name}...")
            res = DistanceProcess(args).count_contacts(dist_meta, cutoff_pool)
            if res:
                print(f"Save {outfile}")
                ProcessPickle(outfile).save_pickle(res)

    # # contacts seq
    # spans = [10, 5, 1,]
    # cutoffs = [10, 5,]
    # combinations = list(itertools.product(tables, spans, cutoffs))
    # for (table_name, span, cutoff) in combinations:
    #     dist_meta = get_meta(table_name)
    #     args['max_span'] = span
    #     args['dist_cutoff'] = cutoff
    #     outfile = outdir / f"{table_name}_cutoff{cutoff}_span{span}.csv"
    #     if args['overwrite'] or not outfile.is_file():
    #         df = DistanceProcess(args).retrieve_interface_seq(dist_meta)
    #         df.to_csv(outfile, index=None)
    #         info = {
    #             'table_name': table_name,
    #             'span': span,
    #             'cutoff': cutoff,
    #             'pdb': df['pdb_id'].nunique(),
    #             'combo': df['combo_id'].nunique(),
    #             'out_csv': outfile,
    #         }
    #         print(info)
    #     else:
    #         pass