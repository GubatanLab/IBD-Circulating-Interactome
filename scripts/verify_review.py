"""Verify the dated review package using Python 3.10+ and the standard library."""
from pathlib import Path
import csv, json, hashlib, re, ast
R = Path(__file__).resolve().parents[1]
D = R / 'review/mechanistic-figures-2026-12-15'
manifest = json.loads((D / 'SHA256.json').read_text(encoding='utf8'))
assert all((D / k).is_file() and hashlib.sha256((D / k).read_bytes()).hexdigest() == v for k, v in manifest.items()), 'Review asset mismatch'
allowed = {'.pdf','.png','.svg','.tif','.html','.md','.txt','.py','.csv'}
for name in manifest:
    p = Path(name)
    assert p.suffix in allowed and not p.is_absolute() and '..' not in p.parts
    if p.suffix=='.py':
        ast.parse((D/p).read_text(encoding='utf-8-sig'))
ids = ['GA'] + [str(j) for j in range(1,7)] + ['S'+str(j) for j in range(1,12)]
for folder,ext in [('preview','png'),('figures','pdf')]:
    assert {s for s in manifest if s.startswith(folder+'/')} == {f'{folder}/{k}.{ext}' for k in ids}
for leg, nums in [('main',ids[1:7]),('supplementary',ids[7:])]:
    headings=(D/'legends'/f'{leg}.txt').read_text(encoding='utf8')
    assert re.findall(r'^Figure (S?\d+)\.',headings,re.M)==nums
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as handle:
        return list(csv.reader(handle))
a=rows(D/'Checked_families.csv')
assert a[0]==['comparison','space','eligible','discoveries','higher','lower','paired']
assert len(a)==17
comparisons=['UC diagnosis','CD diagnosis','Active UC','Active CD','Anti-TNF','Vedolizumab','Ustekinumab','Pooled']
for n,space in [(3,'cell_cell'),(4,'ligand_receptor')]:
    t=rows(R/'tables/supplementary'/f'Table_S{n}.csv')[1:]
    u=[r for r in a[1:] if r[1]==space]
    assert [r[0] for r in u]==comparisons and len(t)==len(u)==8
    for r,v in zip(u,t):
        assert v[0].replace('UC inflammation','Active UC').replace('CD inflammation','Active CD').replace('Pooled biologics','Pooled')==r[0]
        assert [r[j] for j in [2,3,6,4]]==[i.replace(',','') for i in v[1:]], r[0]
        assert int(r[4])+int(r[5])==int(r[3])
assert [k for k in manifest if k.endswith('.csv')]==['Checked_families.csv']
print(f'PASS: {len(manifest)} review assets, 18 PDFs and previews, 17 legend titles and 16 complete families matched to Tables S3 and S4.')
