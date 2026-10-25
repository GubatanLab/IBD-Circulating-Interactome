"""Stage original code in a NEW directory. Does not execute analyses or copy data."""
from pathlib import Path
import argparse, shutil
p=argparse.ArgumentParser(description=__doc__);p.add_argument('destination');args=p.parse_args()
root=Path(__file__).resolve().parents[1];dest=Path(args.destination).resolve()
if dest.exists():p.error('Destination must not already exist. Existing analyses will not be overwritten.')
shutil.copytree(root/'analysis/original_workspace',dest)
print('Code staged at',dest)
print('Supply authorized inputs and frozen resources before running. Consult docs/REPRODUCTION.md.')
