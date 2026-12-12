import json
import os
from pathlib import Path
import re
import requests
import subprocess

__all__ = ['ProcessData']


class ProcessData:
    def __init__(self, data_dir:Path, verbose:bool=False):
        self.data_dir = data_dir
        self.verbose = verbose
        self.data = None

    # def download(self, file_name:str=None, overwrite:bool=False):
    #     local_file = self.data_dir / file_name
    #     if overwrite or not local_file.is_file():
    #         cmd = [
    #             'wget', f'{url}/{file_name}',
    #             '-P', self.data_dir,
    #         ]
    #         try:
    #             result= subprocess.run(cmd, check=True, capture_output=True, text=True)
    #         except Exception as e:
    #             print(e)
    #     if local_file.is_file():
    #         return local_file
    #     return None    
    
    @staticmethod
    def init_dir(indir):
        '''
        create the directory if that doesn't exists
        '''
        pool = [indir,]
        while pool:
            curr_dir = pool.pop(0)
            if not curr_dir.is_dir():
                parent_dir = curr_dir.parent
                if parent_dir.is_dir():
                    try:
                        curr_dir.mkdir(parents=True, exist_ok=True)
                    except Exception as e:
                        print(e)
                        return False
                else:
                    pool = [parent_dir, curr_dir] + pool
        return True

    @staticmethod
    def recursive_files(indir:Path): 
        '''
        list all files with a given directory and sub directories
        get all files
        '''
        for root, dirs, files in os.walk(indir):
            for filename in list(files):
                out_file = Path(root) / filename
                if out_file.is_file() and str(out_file).find('/.') == -1:
                    yield out_file

    @staticmethod
    def to_label_csv(df, outfile:Path):
        df = df.sample(frac=1, replace=False, random_state=1)
        df.to_csv(outfile, index=False, header=False)
        print(df.shape, outfile)
        
    @staticmethod
    def load_json(infile):
        try:
            with open(infile, 'r') as f:
                return json.load(f)
        except Exception as e:
            pass
        return {}

    @staticmethod
    def save_json(data, outfile):
        try:
            with open(outfile, 'w') as f:
                json.dump(data, f, indent=4, sort_keys=True)
            return True
        except Exception as e:
            print(e)
        return False

    def load_data(self, json_file:Path, default_data=None):
        # load data
        if json_file.is_file():
            self.data = ProcessData.load_json(json_file)
        else:
            self.data = default_data
        return self.data
    
    def retrieve_data(self, text_iter, func):
        n, s, k = 0, 0, 0
        for acc, text in text_iter:
            n += 1
            if acc not in self.data:
                self.data[acc] = {}
            # update
            val = func(text)
            if val:
                self.data[acc].update(val)
                s += 1
            else:
                k += 1
        print(f"Update data: {func}, succeed={s}, skipped={k}")

    def scan_text(self, indir:Path=None):
        if indir is None:
            indir = self.data_dir
        file_iter = self.recursive_files(indir)
        for infile in file_iter:
            acc = infile.name
            with open(infile, 'r') as f:
                text = f.read()
                yield acc, text

    def pull_list(self, url):
        response = requests.get(url)
        names = re.findall(r'<a.*>(.+)</a>', response.text)
   
