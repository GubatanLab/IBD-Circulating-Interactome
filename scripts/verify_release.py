"""Verify frozen files, inventory, source syntax, and prohibited data extensions."""
from pathlib import Path
import ast, csv, hashlib, json, re, sys
R=Path(__file__).resolve().parents[1]
errors=[]
manifest=json.loads((R/'provenance/asset_manifest.json').read_text(encoding='utf8'))
for row in manifest:
 p=R/row['file']
 if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=row['sha256']:errors.append('Hash mismatch: '+row['file'])
for folder,expected in [('main',6),('supplementary',11)]:
 if len(list((R/'figures'/folder).glob('*.pdf')))!=expected:errors.append('Figure inventory: '+folder)
for i in range(1,15):
 p=R/'tables/supplementary'/f'Table_S{i}.csv'
 if not p.exists():errors.append('Missing table '+str(i))
 legend=R/'tables/supplementary'/f'Table_S{i}_legend.txt'
 if not legend.exists() or not legend.read_text(encoding='utf8').startswith(f'Supplementary Table S{i} '):errors.append('Legend mismatch '+str(i))
for p in R.rglob('*'):
 if not p.is_file() or '.git' in p.parts:continue
 if p.suffix.lower() in ['.rds','.npz','.h5ad','.h5','.bam','.cram','.loom']:errors.append('Restricted data file: '+str(p.relative_to(R)))
 if p.suffix=='.py':
  try:ast.parse(p.read_text(encoding='utf-8-sig'))
  except SyntaxError as e:errors.append('Python syntax: '+str(p.relative_to(R))+': '+str(e))
 if p.stat().st_size>90*1024**2:errors.append('Oversized Git file: '+str(p.relative_to(R)))
for p in (R/'results/aggregate').rglob('*.csv'):
 with p.open(encoding='utf-8-sig',newline='') as f:fields=next(csv.reader(f))
 if any(re.fullmatch(r'patient(_id)?|sample_id|barcode|donor_id',x,re.I) for x in fields):errors.append('Participant column: '+p.name)
if errors:
 print('\n'.join(errors));sys.exit(1)
print(f'PASS: {len(manifest)} source hashes, 17 figures, 14 tables, Python syntax and data-file checks. No models were refitted.')
