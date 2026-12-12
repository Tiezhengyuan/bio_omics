from pathlib import Path
import re
import requests
import pandas as pd

from bioomics.abomics.parse_xml import ParseXml
from bioomics.abomics.process_data import ProcessData
from bioomics.abomics.process_seq import ProcessSeq

__all__ = ['Imgt']


class Imgt:
    url = 'https://www.imgt.org/'

    def __init__(self, imgt_dir:Path, verbose:bool=False):
        self.imgt_dir = imgt_dir
        self.verbose = verbose
    
    '''
    3D-DB: INN
    '''
    def retrieve_inn(self):
        data = []
        for inn_data in self.get_inn_data():
            if inn_data:
                data.append(inn_data)
        outfile = self.imgt_dir / 'imgt_inn.json'
        self.save_json(data, outfile)
        if self.verbose:
            print(f"Save INN data to {outfile}")
    
    def build_inn_sequence(self, outprefix:str):
        res = {'chain':[],}
        seq_names = ['seq', 'seq_cdr', 'seq_cdr_mask', 'seq_align', \
            'seq_align_cdr','seq_align_cdr_mask',]
        for name in seq_names:
            key = f'vdomain_{name}'
            res[key] = []
    
        infile = self.imgt_dir / 'imgt_inn.json'
        data = self.load_data(infile, [])
        for rec in data:
            inn_number = rec['inn_number'][0]
            for chain in rec.get('chains', []):
                    chain_id = chain['chain_id']
                    if chain.get('chain_seq'):
                        desc = chain.get('chain_description')
                        res['chain'].append({
                            'inn': inn_number,
                            'id': chain_id,
                            'description': desc if desc else '',
                            'seq': chain['chain_seq'],
                        })
                    for domain in chain.get('v_domain', []):
                        domain_desc = domain.get('IMGT domain description', '')
                        for name in seq_names:
                            key = f"vdomain_{name}"
                            res[key].append({
                                'inn': inn_number,
                                'id': chain_id,
                                'description': domain_desc,
                                'seq': domain.get(name, '') ,
                            })

        for k,v in res.items():
            df = pd.DataFrame(v)
            df = df[['inn', 'id', 'description', 'seq']]
            outfile = f"{outprefix}_{k}.csv"
            df.to_csv(outfile, index=None)
            print(outfile)
        #save chain sequences to fasta
        fa_files = []
        for key in ('vdomain_seq',):
            outfile = f"{outprefix}_{key}.faa"
            ProcessSeq.to_fasta(res[key], outfile)
            fa_files.append(outfile.absolute())
        return fa_files


    '''
    download mAbDB
    '''
    def pull_mabdb(self, start:int=None, end:int=None):
        if start is None:
            start = 1 
        if end is None:
            end = 2000
        outdir = self.imgt_dir / 'mAb-DB'
        outdir.mkdir(parents=True, exist_ok=True)

        s, f, k = 0 ,0, 0
        for abid in range(start, end):
            outfile = outdir / str(abid)
            if outfile.is_file():
                k += 1
            else:
                text = self.pull_mabdb_page(abid)
                if text and 'IMGT/mAb-DB ID' in text:
                    with open(outfile, 'w') as f:
                        f.write(text)
                    s += 1
                else:
                    f += 1
        print(f"Pull web page from IMGT/mAb-DB: succeed={s}, skipped={k}, failed={f}")

    def pull_mabdb_page(self, abid:str):
        try:
            endpoint = f"{self.url}/mAb-DB/mAbcard?AbId={abid}"
            response = requests.get(endpoint)
            if int(response.status_code) == 200:
                return response.text
        except Exception as e:
            pass
    '''
    retrieve mAbDB data
    '''
    def retrieve_mabdb(self, json_file):
        self.data = self.load_json(json_file)
        indir = self.imgt_dir / 'mAb-DB'
        text_iter = self.scan_text(indir)
        for abid, text in text_iter:
            if not self.data.get(abid):
                self.data[abid] = {}
            for parser in (self.parse_inn, self.parse_name,
                           self.parse_product, self.parse_clinical):
                res = parser(text)
                if res:
                    self.data[abid].update(res)
        self.save_json(self.data, json_file)

    def parse_clinical(self, text) -> dict:
        res = {}
        pool = [
            ('clinical_trials', 'Clinical trials</td>'), 
            ('authority_decisions', 'Authority decisions</td>'),
            ('external_links', 'External links</td>'),
            ('imgt_notes', 'IMGT notes</td>'),
            ('biosimilars', 'Biosimilars</td>'),
        ]
        for key, tag in pool:
            substr = ParseXml.tag_substr(text, tag, '</td>')
            if  substr:
                res[key] = ParseXml.ul_li(substr)
        return res

    def parse_product(self, text) -> dict:
        res = {}
        pool = [
            ('expression_system', 'Expression system</td>'), 
            ('application', 'Application</td>'),
            ('clinical_domain', 'Clinical domain</td>'),
            ('mechanism_action', 'Mechanism of action</td>'),
            ('clinical_indication', 'Clinical indication</td>'),
            ('development_status', 'Development status</td>'),
        ]
        for key, tag in pool:
            substr = ParseXml.tag_substr(text, tag, '</td>')
            if  substr:
                dd = re.findall(r'<td.*>(.+)</td>', substr)
                if dd:
                    res[key] = dd

        substr = ParseXml.tag_substr(text, 'Company</td>', '</td>')
        if substr:
            res['company'] = ParseXml.href_text(substr)
        substr = ParseXml.tag_substr(text, 'Regulatory agency status and year</td>', '</td>')
        if substr:
            res['regulatory_status'] = ParseXml.ul_li(substr)
        return res

    def parse_imgt(self, text) -> dict:
        res = {}
        pool = [
            ('IMGT/mAb-DB ID</td>', 'imgt_mabdb'),
            ('IMGT/2Dstructure-DB</td>', 'imgt_2dstructure'),
            ('IMGT/3Dstructure-DB</td>', 'imgt_3dstructure'),
        ]
        for tag, key in pool:
            res[key] = {}
            substr = ParseXml.tag_substr(text, tag, '</td>')
            if  substr:
                _id = re.findall(r'<a.*>(.*)</a>', substr)
                if _id:
                    res[key]['id'] = _id[0]
                id_url = re.findall(r"href=\"(.*)\"", substr)
                if id_url:
                    res[key]['url'] =  f"{self.url}{id_url[0]}"
        
        res['engineered_variant'] = {}
        substr = ParseXml.tag_substr(text, 'IMGT engineered variant</td>', '</td>')
        if  substr:
            dd = re.findall(r'<td.*>(.+)</td>', substr)
            if dd:
                res['engineered_variant']['value'] = dd

        substr = ParseXml.tag_substr(text, 'IMGT engineered variant references</td>', '</td>')
        if  substr:
            res['engineered_variant']['references'] = ParseXml.ul_li(substr)
        return res

    def parse_name(self, text) -> dict:
        res = {}
        pool = [
            ('common_name', 'Common name</td>'), 
            ('proprietary_name', 'Proprietary name</td>'),
            ('species', 'Species</td>'),
            ('imgt_receptor_type', 'IMGT receptor type</td>'),
            ('receptor_identification', 'Receptor identification</td>'),
            ('conjugation','Radiolabelled / Conjugated / Fused</td>'),
        ]
        for key, tag in pool:
            substr = ParseXml.tag_substr(text, tag, '</td>')
            if  substr:
                dd = re.findall(r'<td.*>(.+)</td>', substr)
                if dd:
                    res[key] = dd
        return res

    def parse_inn(self, text) -> dict:
        key = 'inn'
        res = {key:{}}
        substr = ParseXml.tag_substr(text, 'INN</td>', '</td>')
        if  substr:
            dd = re.findall(r'<td.*>(.+)</td>', substr)
            if dd:
                res[key]['id'] = dd
        substr = ParseXml.tag_substr(text, 'INN Number</td>', '</td>')
        if  substr:
            dd = re.findall(r'<td.*>(.+)</td>', substr)
            if dd:
                res[key]['inn_number'] = dd
        substr = ParseXml.tag_substr(text, 'INN Prop. List</td>', '</td>')
        if  substr:
            dd = re.findall(r'<a.*>(.+)</a>', substr)
            if dd:
                res[key]['prop_list'] = dd
            dt = re.findall(r'\((\d+)\)', substr)
            if dt:
                res[key]['prop_list_year'] = dt
        substr = ParseXml.tag_substr(text, 'INN Rec. List</td>', '</td>')
        if  substr:
            dd = re.findall(r'<a.*>(.+)</a>', substr)
            if dd:
                res[key]['rec_list'] = dd
            dt = re.findall(r'\((\d+)\)', substr)
            if dt:
                res[key]['rec_list_year'] = dt
        return res
