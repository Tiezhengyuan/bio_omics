#!/usr/bin/python
'''`uv run test-env` entry point (pyproject.toml).

Thin forwarder: the environment check lives in tool/test_env.py at the repo
root, outside the installed package. Packaged shim so the entry point can
resolve it; requires the repo checkout (editable install).
'''
import runpy
from pathlib import Path


def main():
    check = Path(__file__).resolve().parents[2] / 'tool' / 'test_env.py'
    runpy.run_path(str(check), run_name='__main__')


if __name__ == '__main__':
    main()