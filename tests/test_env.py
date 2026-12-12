#!/usr/bin/python
# python tests/test_env.py        or:  uv run test-env
'''
Environment sanity check for the bio-omics runtime, one section per topic:
    1. environmental variables loaded from .env (+ external tool executables)
    2. dependencies declared in pyproject.toml
    3. CUDA and GPU-related packages (driver, nvcc, torch, jax, OpenMM, PyRosetta)
    4. database connections (MySQL tables, Redis)
each section reports its own results, a failure does not abort the rest;
the exit code is 1 when any FAIL is recorded, SKIP never fails the check.
run:
    uv run test-env          (entry point in pyproject.toml)
    python tests/test_env.py

standalone script, not part of the pytest suite: the checks are named
check_* on purpose so pytest does not collect them from tests/.
merged from the former scripts/test_env.py and scripts/test_env_ab.py
'''
import importlib
import importlib.metadata
import os
import shutil
import socket
import subprocess
import sys
from pathlib import Path

# this script lives in tests/, whose sibling packages (pdb, ncbi, rna, ...)
# would shadow stdlib modules (e.g. pdb) when run directly;
# drop the script directory from sys.path, nothing here imports from tests/
if Path(__file__).resolve().parent == Path(sys.path[0] if sys.path else '').resolve():
    del sys.path[0]

# load env
# the repo root .env, same convention as src/bioomics/database/db.py
from dotenv import load_dotenv

REPO_ROOT = Path(__file__).resolve().parents[1]
load_dotenv(REPO_ROOT / '.env')
load_dotenv()

# section separators, keep the original style
SEPARATOR = '#############'

# accumulated results: (section, name, status, detail)
RESULTS = []
PASS, FAIL, SKIP = 'PASS', 'FAIL', 'SKIP'


def record(section: str, name: str, status: str, detail: str = ''):
    RESULTS.append((section, name, status, detail))
    print(f'[{status:>4}] {name}' + (f' - {detail}' if detail else ''))


def summary() -> int:
    '''print the summary and return the exit code (0 ok, 1 any FAIL)'''
    failed = [r for r in RESULTS if r[2] == FAIL]
    skipped = [r for r in RESULTS if r[2] == SKIP]
    passed = [r for r in RESULTS if r[2] == PASS]
    print(f'\n{SEPARATOR} summary {SEPARATOR}')
    print(f'pass: {len(passed)}  fail: {len(failed)}  skip: {len(skipped)}')
    for section, name, status, detail in failed:
        print(f'  FAIL {section} :: {name}' + (f' - {detail}' if detail else ''))
    return 1 if failed else 0


def section(title: str):
    print(f'\n\n{SEPARATOR} {title} {SEPARATOR}')


#############
# 1. test environmental variables
#############
# key: (required, is_path)
ENV_KEYS = {
    # server
    'DATA_HOST_IP': (False, False),
    'DATA_HOSTNAME': (False, False),
    'DATA_HOST_USER': (False, False),
    'DATA_DIR': (False, True),
    # input data
    'rawdata_dir': (True, True),
    'db_vregion': (False, True),
    'db_dregion': (False, True),
    'db_jregion': (False, True),
    'absd_dir': (False, True),
    'absd_version': (False, False),
    'sabdab_dir': (False, True),
    'db_uniprot': (False, False),
    'db_pdb_antibody': (False, False),
    # output data
    'output_dir': (True, True),
    'alphafold_dir': (False, True),
    'tmp_dir': (False, True),
    'colabfold_bin_dir': (False, True),
    'colabfold_db': (False, True),
    # external tools
    'tools_dir': (True, True),
    'igblast_dir': (False, True),
    'igblast_bin': (False, True),
    'muscle_bin': (False, True),
    'mmalign_dir': (False, True),
    # epitope
    'epi_ann_dir': (False, True),
    'epi_rnn_dir': (False, True),
    'epi_esm_dir': (False, True),
    # mysql database
    'MYSQL_HOST': (True, False),
    'MYSQL_PORT': (True, False),
    'MYSQL_DATABASE': (True, False),
    'MYSQL_USER': (True, False),
    'MYSQL_PASSWORD': (True, False),
    'MYSQL_ROOT_PASSWORD': (False, False),
    'MYSQL_DATA_DIR': (False, True),
    # other
    'verbose': (False, False),
}
# values are masked in the report
SECRET_KEYS = {'MYSQL_PASSWORD', 'MYSQL_ROOT_PASSWORD'}

# executable looked up in each external tool directory of .env
TOOL_BINARIES = {
    'igblast_bin': 'igblastn',
    'muscle_bin': 'muscle',
    'mmalign_dir': 'TMalign',
}


def check_env_variables():
    section('1. environmental variables')
    env_file = REPO_ROOT / '.env'
    if env_file.is_file():
        record('env', '.env', PASS, str(env_file))
    else:
        record('env', '.env', FAIL, f'{env_file} not found')
    # note when the data server is not this machine
    hostname = socket.gethostname()
    data_hostname = os.getenv('DATA_HOSTNAME')
    if data_hostname and data_hostname != hostname:
        record('env', 'DATA_HOSTNAME', SKIP,
               f'data server is {data_hostname}, running on {hostname}')
    for key, (required, is_path) in ENV_KEYS.items():
        value = os.getenv(key)
        if value is None or value == '':
            status = FAIL if required else SKIP
            detail = 'required' if required else 'optional, not set'
            record('env', key, status, detail)
            continue
        # strip quotes often left in .env files
        value = value.strip().strip('\'"')
        # do not print passwords
        shown = '***' if key in SECRET_KEYS else value
        if is_path:
            exists = Path(value).exists()
            detail = value if exists else f'{shown} (not found)'
            record('env', key, PASS if exists else FAIL, detail)
        else:
            record('env', key, PASS, shown)
    # external tool executables, searched in the .env directory + PATH
    for key, binary in TOOL_BINARIES.items():
        path = shutil.which(binary, path=os.pathsep.join(
            [os.getenv(key, ''), os.environ.get('PATH', '')]))
        if path:
            record('env', binary, PASS, path)
        else:
            record('env', binary, SKIP, f'not found in {os.getenv(key, "")}')

#############
# 2. test dependencies
#############
# pyproject.toml dependencies -> import names (None = meta package, no import)
DEPENDENCIES = {
    'anarci': 'anarci',
    'bio': 'biorun',        # the 'bio' distribution ships the biorun module
    'biopython': 'Bio',     # not declared in pyproject.toml, needed by the pipelines
    'bs4': 'bs4',
    'freesasa': 'freesasa',
    'hmmer': 'hmmer',
    'jax': 'jax',
    'jupyter': None,
    'lxml': 'lxml',
    'matplotlib': 'matplotlib',
    'matplotlib-venn': 'matplotlib_venn',
    'mdanalysis': 'MDAnalysis',
    'mysql-connector-python': 'mysql.connector',
    'netcdf4': 'netCDF4',
    'notebook': None,
    'numpy': 'numpy',
    'openmm': 'openmm',
    'pandas': 'pandas',
    'pdbfixer': 'pdbfixer',
    'plotly': 'plotly',
    'prodigy-prot': 'prodigy_prot',
    'py3dmol': 'py3Dmol',
    'python-dotenv': 'dotenv',
    'redis': 'redis',
    'requests': 'requests',
    'scikit-learn': 'sklearn',
    'scipy': 'scipy',
    'seaborn': 'seaborn',
    'sh': 'sh',
    'torch': 'torch',
    'torchaudio': 'torchaudio',
    'torchvision': 'torchvision',
    'urllib3': 'urllib3',
    'venny4py': 'venny4py',
}
DEV_DEPENDENCIES = {
    'ipython': 'IPython',
    'mypy': 'mypy',
    'pytest': 'pytest',
    'ruff': None,
    'ddt': 'ddt',
}


def check_dependencies(deps: dict, group: str = 'deps'):
    section(f'2. dependencies ({group})')
    for dist_name, import_name in deps.items():
        try:
            version = importlib.metadata.version(dist_name)
        except importlib.metadata.PackageNotFoundError:
            record(group, dist_name, FAIL, 'not installed')
            continue
        if import_name is None:
            record(group, dist_name, PASS, f'{version} (meta package)')
            continue
        try:
            module = importlib.import_module(import_name)
            module_version = getattr(module, '__version__', version)
            record(group, dist_name, PASS, f'{module_version}')
        except Exception as e:
            record(group, dist_name, FAIL, f'{version} installed but import failed: {e}')

#############
# 3. test cuda and related packages
#############
def run_cmd(cmd):
    # return (returncode, trimmed stdout/stderr)
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)
        return res.returncode, (res.stdout or res.stderr).strip()
    except Exception as e:
        return 1, str(e)


def check_driver():
    # NVIDIA driver and GPUs
    code, out = run_cmd(['nvidia-smi',
        '--query-gpu=index,name,driver_version,memory.total',
        '--format=csv,noheader'])
    if code == 0:
        for line in out.splitlines():
            record('cuda', 'nvidia-smi', PASS, line)
    else:
        record('cuda', 'nvidia-smi', SKIP, 'not available')
    record('cuda', 'CUDA_VISIBLE_DEVICES', PASS,
           os.getenv('CUDA_VISIBLE_DEVICES') or 'not set (all GPUs)')
    # CUDA toolkit, only needed to compile CUDA code
    code, out = run_cmd(['nvcc', '--version'])
    if code == 0:
        record('cuda', 'nvcc', PASS, out.splitlines()[-1])
    else:
        record('cuda', 'nvcc', SKIP, 'not found')


def check_torch():
    import torch
    record('cuda', 'torch', PASS, torch.__version__)
    record('cuda', 'torch.version.cuda', PASS, torch.version.cuda or 'none (cpu build)')

    if not torch.cuda.is_available():
        record('cuda', 'torch.cuda', SKIP, 'CUDA not available')
        return

    count = torch.cuda.device_count()
    record('cuda', 'torch.cuda.device_count', PASS, str(count))
    for i in range(count):
        props = torch.cuda.get_device_properties(i)
        memory = props.total_memory / 1024**3
        record('cuda', f'torch.cuda[{i}]', PASS,
               f'{props.name}, {memory:.1f} GB, capability {props.major}.{props.minor}')

    # use CUDA if there is
    try:
        device = torch.device('cuda')
        a = torch.randn(1024, 1024, device=device)
        b = torch.randn(1024, 1024, device=device)
        c = a @ b
        torch.cuda.synchronize()
        record('cuda', 'torch matmul on GPU', PASS, f'{c.shape}, device={c.device}')
    except Exception as e:
        record('cuda', 'torch matmul on GPU', FAIL, str(e))


def check_jax():
    # avoid preallocating 75% of GPU memory (conflicts with torch and other jobs)
    os.environ.setdefault('XLA_PYTHON_CLIENT_PREALLOCATE', 'false')
    try:
        import jax
    except Exception as e:
        record('cuda', 'jax', FAIL, f'import failed: {e}')
        return
    record('cuda', 'jax', PASS, jax.__version__)
    try:
        devices = jax.devices()
        record('cuda', 'jax.devices', PASS,
               ', '.join(f'{d.device_kind} [{d.platform}]' for d in devices))
        if any(d.platform == 'gpu' for d in devices):
            # use CUDA if there is
            x = jax.numpy.ones((1024, 1024))
            y = (x @ x).block_until_ready()
            record('cuda', 'jax matmul on GPU', PASS, f'{y.shape}')
        else:
            record('cuda', 'jax matmul on GPU', SKIP, 'no gpu device')
    except Exception as e:
        record('cuda', 'jax runtime', FAIL, str(e))


def check_openmm():
    # OpenMM CUDA platform, used by the simulation pipelines
    try:
        import openmm
        from openmm import Platform, System, VerletIntegrator
    except ImportError:
        record('cuda', 'openmm', SKIP, 'not installed')
        return
    names = [Platform.getPlatform(i).getName()
             for i in range(Platform.getNumPlatforms())]
    record('cuda', 'openmm', PASS,
           f"{openmm.version.version} platforms: {', '.join(names)}")
    try:
        platform = Platform.getPlatformByName('CUDA')
        system = System()
        system.addParticle(1.0)
        integrator = VerletIntegrator(0.001)
        context = openmm.Context(system, integrator, platform)
        record('cuda', 'openmm CUDA platform', PASS, platform.getName())
        del context, integrator
    except Exception as e:
        record('cuda', 'openmm CUDA platform', FAIL, str(e))


def check_cuda_packages():
    section('3. cuda and related packages')
    check_driver()
    check_torch()

    # torchvision / torchaudio must match the installed torch
    try:
        import torchvision
        record('cuda', 'torchvision', PASS, torchvision.__version__)
    except Exception as e:
        record('cuda', 'torchvision', FAIL, str(e))
    try:
        import torchaudio
        record('cuda', 'torchaudio', PASS, torchaudio.__version__)
    except Exception as e:
        record('cuda', 'torchaudio', FAIL, str(e))

    check_jax()
    check_openmm()

    # PyRosetta is optional (not in pyproject.toml)
    try:
        import pyrosetta
        pyrosetta.init('-mute all')
        record('cuda', 'pyrosetta', PASS, pyrosetta.version())
    except ImportError:
        record('cuda', 'pyrosetta', SKIP, 'not installed (optional)')
    except Exception as e:
        record('cuda', 'pyrosetta', FAIL, str(e))

#############
# 4. test database connections
#############
# tables/views expected by the pipelines of this repo
CORE_TABLES = ['meta_pdb', 'meta_execute', 'view_antibody', 'view_pdb_chain',
               'view_pdb_uniprot']
# view used by ab_heavy_seq/ab_light_seq only
OPTIONAL_TABLES = ['view_antibody_imgt']


def check_mysql():
    import mysql.connector
    # same configuration as src/bioomics/database/db.py
    config = {
        'host': os.getenv('MYSQL_HOST'),
        'user': os.getenv('MYSQL_USER'),
        'password': os.getenv('MYSQL_PASSWORD'),
        'port': int(os.getenv('MYSQL_PORT', '3306')),
        'use_pure': True,
        'buffered': True,
        'autocommit': True,
        'connection_timeout': 10,
        'pool_size': 1,
    }
    database = os.getenv('MYSQL_DB') or os.getenv('MYSQL_DATABASE')
    if database:
        config['database'] = database

    connection = None
    cursor = None
    try:
        connection = mysql.connector.connect(**config)
        cursor = connection.cursor(dictionary=True)
        cursor.execute('SELECT VERSION() AS version, CURRENT_USER() AS user')
        row = cursor.fetchone()
        record('db', 'mysql connect', PASS,
               f"{config['host']}:{config['port']} as {row['user']}")
        record('db', 'mysql server', PASS, f"server {row['version']}")
        if not database:
            record('db', 'mysql database', SKIP, 'not selected')
            return
        cursor.execute(
            'SELECT table_name AS name FROM information_schema.tables '
            'WHERE table_schema = %s ORDER BY table_name', (database,))
        tables = [row['name'] for row in cursor.fetchall()]
        record('db', 'mysql database', PASS,
               f'{database} holds {len(tables)} tables/views')
        for table in CORE_TABLES:
            record('db', f'table {table}', PASS if table in tables else FAIL,
                   '' if table in tables else 'missing (run the create pipelines)')
        for table in OPTIONAL_TABLES:
            record('db', f'table {table}',
                   PASS if table in tables else SKIP, 'optional')
    except Exception as e:
        record('db', 'mysql connect', FAIL, f"{config['host']}:{config['port']} {e}")
    finally:
        if cursor is not None:
            cursor.close()
        if connection is not None and connection.is_connected():
            connection.close()


def check_redis():
    import redis
    host = 'localhost'
    port = 6379
    # redis is an optional local service, same as tests/connector/test_conn_redis.py
    try:
        with socket.create_connection((host, port), timeout=2):
            pass
    except OSError:
        record('db', 'redis', SKIP, f'not running on {host}:{port}')
        return
    try:
        conn = redis.StrictRedis(host=host, port=port, db=0, decode_responses=True)
        assert conn.ping()
        record('db', 'redis', PASS, f'{host}:{port} ping ok')
    except Exception as e:
        record('db', 'redis', FAIL, f'{host}:{port} {e}')


def check_database_connections():
    section('4. database connections')
    check_mysql()
    check_redis()


def main():
    print(f'test-env on {socket.gethostname()}, python {sys.version.split()[0]}')
    check_env_variables()
    check_dependencies(DEPENDENCIES)
    check_dependencies(DEV_DEPENDENCIES, group='deps-dev')
    check_cuda_packages()
    check_database_connections()
    sys.exit(summary())


if __name__ == '__main__':
    main()