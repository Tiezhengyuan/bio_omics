#!/usr/bin/python
# python scripts/test_env.py
'''
verify the runtime environment, one independent section per topic:
1. dependencies   - import every package of pyproject.toml [project.dependencies]
2. .env           - required keys, path availability and external tools
3. cuda           - nvidia driver, nvcc, torch CUDA, OpenMM CUDA platform
4. mysql database - connect with the .env credentials, verify database and tables
each section reports its own errors, a failure does not abort the rest;
exit code 1 when any error is found, warnings do not affect the exit code
run:
    uv run test-env
'''
import os
import shutil
import socket
import subprocess
import sys
import traceback
from pathlib import Path

from dotenv import load_dotenv

# .env of the repo root, same convention as bio_omics bioomics/database/db.py
load_dotenv(Path(__file__).resolve().parents[2] / '.env')
load_dotenv()

errors = 0
warnings = 0


def ok(msg):
    print(f"  ✓ {msg}")


def note(msg):
    # informational line, no counter
    print(f"    - {msg}")


def warn(msg):
    global warnings
    warnings += 1
    print(f"  ✗ [warn] {msg}")


def err(msg):
    global errors
    errors += 1
    print(f"  ✗ [error] {msg}")


def header(title):
    print(f"\n\n#############\n# {title}\n#############")


def module_version(module, dist):
    # installed distribution version, fall back to the module attribute
    try:
        import importlib.metadata
        return importlib.metadata.version(dist)
    except Exception:
        return getattr(module, '__version__', 'unknown')


#############
# 1. dependencies
#############

# (distribution name of pyproject.toml, import name)
DEPENDENCIES = [
    ('anarci', 'anarci'),
    ('bio', 'biorun'),
    ('biopython', 'Bio'),
    ('bs4', 'bs4'),
    ('freesasa', 'freesasa'),
    ('hmmer', 'hmmer'),
    ('lxml', 'lxml'),
    ('matplotlib', 'matplotlib'),
    ('matplotlib-venn', 'matplotlib_venn'),
    ('mdanalysis', 'MDAnalysis'),
    ('mysql-connector-python', 'mysql.connector'),
    ('netcdf4', 'netCDF4'),
    ('numpy', 'numpy'),
    ('openmm', 'openmm'),
    ('pandas', 'pandas'),
    ('pdbfixer', 'pdbfixer'),
    ('plotly', 'plotly'),
    ('prodigy-prot', 'prodigy_prot'),
    ('py3dmol', 'py3Dmol'),
    ('python-dotenv', 'dotenv'),
    ('redis', 'redis'),
    ('requests', 'requests'),
    ('scikit-learn', 'sklearn'),
    ('scipy', 'scipy'),
    ('seaborn', 'seaborn'),
    ('sh', 'sh'),
    ('torch', 'torch'),
    ('torchaudio', 'torchaudio'),
    ('torchvision', 'torchvision'),
    ('urllib3', 'urllib3'),
    ('venny4py', 'venny4py'),
]

# installed manually after uv sync (see README.md)
OPTIONAL_DEPENDENCIES = [
    ('pyrosetta', 'pyrosetta'),
]

# dev group of pyproject.toml, informational only
DEV_DEPENDENCIES = [
    ('ipython', 'IPython'),
    ('pytest', 'pytest'),
    ('ddt', 'ddt'),
    ('ruff', 'ruff'),
    ('mypy', 'mypy'),
    ('jupyter', 'jupyter'),
    ('notebook', 'notebook'),
]


def test_dependencies():
    header('1. dependencies')
    import importlib
    for dist, name in DEPENDENCIES:
        try:
            module = importlib.import_module(name)
            ok(f"{name:20s} {module_version(module, dist)}")
        except Exception as e:
            err(f"{name:20s} not importable: {e}")
    for dist, name in OPTIONAL_DEPENDENCIES:
        try:
            module = importlib.import_module(name)
            ok(f"{name:20s} {module_version(module, dist)} (optional)")
        except Exception as e:
            warn(f"{name:20s} not importable: {e} (optional, see README.md)")
    for dist, name in DEV_DEPENDENCIES:
        try:
            module = importlib.import_module(name)
            ok(f"{name:20s} {module_version(module, dist)} (dev)")
        except Exception as e:
            warn(f"{name:20s} not importable: {e} (dev, uv sync --group dev)")


#############
# 2. .env
#############

# keys of .env grouped as in the file
ENV_KEYS = {
    'server': ['DATA_HOST_IP', 'DATA_HOSTNAME', 'DATA_HOST_USER', 'DATA_DIR'],
    'input data': ['rawdata_dir', 'db_vregion', 'db_dregion', 'db_jregion',
        'absd_dir', 'absd_version', 'sabdab_dir', 'db_uniprot', 'db_pdb_antibody'],
    'output data': ['output_dir', 'alphafold_dir', 'tmp_dir'],
    'external tools': ['igblast_dir', 'igblast_bin', 'muscle_bin', 'mmalign_dir'],
    'epitope': ['epi_ann_dir', 'epi_rnn_dir', 'epi_esm_dir'],
    'mysql': ['MYSQL_HOST', 'MYSQL_PORT', 'MYSQL_ROOT_PASSWORD', 'MYSQL_DATABASE',
        'MYSQL_USER', 'MYSQL_PASSWORD', 'MYSQL_DATA_DIR'],
    'other': ['verbose'],
}
SECRET_KEYS = {'MYSQL_ROOT_PASSWORD', 'MYSQL_PASSWORD'}

# executable of each external tool directory
TOOL_BINARIES = {
    'igblast_bin': 'igblastn',
    'muscle_bin': 'muscle',
    'mmalign_dir': 'TMalign',
}


def test_env():
    header('2. .env')
    env_file = Path(__file__).resolve().parents[2] / '.env'
    if env_file.is_file():
        ok(f"{env_file}")
    else:
        err(f"{env_file} not found")
    # warn when the data server is not this machine
    hostname = socket.gethostname()
    data_hostname = os.getenv('DATA_HOSTNAME')
    if data_hostname and data_hostname != hostname:
        warn(f"data server is {data_hostname}, running on {hostname}")
    for group, keys in ENV_KEYS.items():
        print(f"  [{group}]")
        for key in keys:
            value = os.getenv(key)
            if value is None or value == '':
                err(f"{key} is not set")
            elif key in SECRET_KEYS:
                ok(f"{key} = ******")
            else:
                ok(f"{key} = {value}")
    # path availability, some rawdata paths are provisioned by other pipelines
    print("  [paths]")
    for keys in ENV_KEYS.values():
        for key in keys:
            value = os.getenv(key)
            if value and value.startswith('/'):
                if Path(value).exists():
                    ok(f"{key}: {value}")
                else:
                    warn(f"{key}: {value} does not exist")
    # external tool executables
    print("  [external tools]")
    for key, binary in TOOL_BINARIES.items():
        path = shutil.which(binary, path=os.pathsep.join(
            [os.getenv(key, ''), os.environ.get('PATH', '')]))
        if path:
            ok(f"{binary}: {path}")
        else:
            warn(f"{binary} not found in {os.getenv(key)}")


#############
# 3. cuda and related software
#############


def run_cmd(cmd):
    # return (returncode, trimmed stdout/stderr)
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)
        return res.returncode, (res.stdout or res.stderr).strip()
    except Exception as e:
        return 1, str(e)


def test_cuda():
    header('3. cuda and related software')
    # NVIDIA driver and GPUs
    code, out = run_cmd(['nvidia-smi',
        '--query-gpu=index,name,driver_version,memory.total',
        '--format=csv,noheader'])
    if code == 0:
        for line in out.splitlines():
            ok(f"GPU {line}")
    else:
        err(f"nvidia-smi failed: {out}")
    note(f"CUDA_VISIBLE_DEVICES = {os.getenv('CUDA_VISIBLE_DEVICES') or 'not set (all GPUs)'}")
    # CUDA toolkit
    code, out = run_cmd(['nvcc', '--version'])
    if code == 0:
        ok(f"nvcc: {out.splitlines()[-1]}")
    else:
        warn('nvcc not found (only needed to compile CUDA code)')
    # torch CUDA runtime
    try:
        import torch
        ok(f"torch {torch.__version__}, cuda {torch.version.cuda}, "
            f"built for CUDA: {torch.backends.cuda.is_built()}")
        if torch.cuda.is_available():
            ok(f"devices: {torch.cuda.device_count()}, {torch.cuda.get_device_name(0)}, "
                f"capability {torch.cuda.get_device_capability(0)}, "
                f"cuDNN {torch.backends.cudnn.version()}")
            total = torch.arange(8, device='cuda').sum().item()
            ok(f"GPU compute: sum(arange(8)) = {total}")
        else:
            err('torch.cuda is not available')
    except Exception as e:
        err(f"torch not available: {e}")
    # OpenMM CUDA platform
    try:
        import openmm
        from openmm import Platform, System, VerletIntegrator
        names = [Platform.getPlatform(i).getName()
            for i in range(Platform.getNumPlatforms())]
        ok(f"openmm {openmm.version.version} platforms: {', '.join(names)}")
        try:
            platform = Platform.getPlatformByName('CUDA')
            system = System()
            system.addParticle(1.0)
            integrator = VerletIntegrator(0.001)
            context = openmm.Context(system, integrator, platform)
            ok(f"CUDA platform works: {platform.getName()}")
            del context, integrator
        except Exception as e:
            err(f"CUDA platform failed: {e}")
    except Exception as e:
        err(f"openmm not available: {e}")


#############
# 4. mysql database
#############

# tables/views expected by the pipelines of this repo
CORE_TABLES = ['meta_pdb', 'meta_execute', 'view_antibody', 'view_pdb_chain',
    'view_pdb_uniprot']
# view used by ab_heavy_seq/ab_light_seq only
OPTIONAL_TABLES = ['view_antibody_imgt']


def test_mysql():
    header('4. mysql database')
    # same configuration conventions as bio_omics bioomics/database/db.py
    config = {
        'host': os.getenv('MYSQL_HOST'),
        'user': os.getenv('MYSQL_USER'),
        'password': os.getenv('MYSQL_PASSWORD'),
        'port': int(os.getenv('MYSQL_PORT', '3306')),
        'connection_timeout': 10,
    }
    database = os.getenv('MYSQL_DB') or os.getenv('MYSQL_DATABASE')
    if not (config['host'] and config['user'] and config['password'] and database):
        err('set MYSQL_HOST, MYSQL_USER, MYSQL_PASSWORD and MYSQL_DATABASE in .env first')
        return
    try:
        import mysql.connector
    except Exception as e:
        err(f"mysql.connector not available: {e}")
        return
    print(f"  connecting {config['user']}@{config['host']}:{config['port']} database {database}")
    try:
        connection = mysql.connector.connect(**config)
        cursor = connection.cursor(dictionary=True)
        cursor.execute('SELECT VERSION() AS version, CURRENT_USER() AS user')
        row = cursor.fetchone()
        ok(f"server {row['version']}, connected as {row['user']}")
        cursor.execute(
            'SELECT COUNT(*) AS count FROM information_schema.tables '
            'WHERE table_schema = %s', (database,))
        ok(f"database {database} holds {cursor.fetchone()['count']} tables/views")
        cursor.execute(
            'SELECT table_name AS name FROM information_schema.tables '
            'WHERE table_schema = %s ORDER BY table_name', (database,))
        tables = [row['name'] for row in cursor.fetchall()]
        note(f"tables preview: {', '.join(tables[:8])}, ...")
        for table in CORE_TABLES:
            (ok if table in tables else err)(f"table {table}")
        for table in OPTIONAL_TABLES:
            (ok if table in tables else warn)(f"table {table} (optional)")
        cursor.close()
        connection.close()
    except Exception as e:
        err(f"MySQL connection failed: {e}")


def main():
    print(f"test-env on {socket.gethostname()}, python {sys.version.split()[0]}")
    for test in (test_dependencies, test_env, test_cuda, test_mysql):
        try:
            test()
        except Exception:
            err(f"{test.__name__} crashed")
            traceback.print_exc()
    print(f"\n\n#############\n# summary: {errors} errors, {warnings} warnings\n#############")
    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()