from copy import deepcopy
from datetime import datetime
import json
import os
import pandas as pd
import shutil
import sys
from pprint import pprint
from ddt import ddt, data, unpack
from unittest import TestCase, mock, skip

# store example data for unit and local testing
TESTS_DIR = os.path.dirname(__file__)
DATA_DIR = os.path.join(TESTS_DIR, 'data')
RESULTS_DIR = os.path.join(TESTS_DIR, 'results')
# legacy alias still referenced by several test modules
DIR_DATA = DATA_DIR

#
omics_dir = os.path.dirname(TESTS_DIR)
src_dir = os.path.join(omics_dir, 'src')


from dotenv import load_dotenv
# legacy layout kept the env file in src/; it now lives at the repo root
env_file = os.path.join(omics_dir, '.env')
if not os.path.isfile(env_file):
    env_file = os.path.join(src_dir, '.env')
load_dotenv(env_file)
# default matching the deployed .env so local raw-data tests resolve
RAWDATA_DIR = os.environ.get('rawdata_dir', '/home/yuan/omics/rawdata')



