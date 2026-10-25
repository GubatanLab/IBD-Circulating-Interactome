from pathlib import Path
import re, xml.etree.ElementTree as ET
R=Path(__file__).resolve().parent
def genes(p):
    out={}; active=False
    for line in p.read_text().splitlines():
        if line.startswith('GENE '): active=True
        elif line[:12].strip(): active=False
        if active:
            m=re.match(r'\s*(\d+)\s+(\S+?);',line[12:])
            if m: out[m[1]]=m[2]
    return out
ibd=genes(R/'external_sources/hsa05321_entry.txt')
allg=genes(R/'external_sources/hsa04060_entry.txt')|ibd
root=ET.parse(R/'external_sources/hsa04060.kgml').getroot()
entries={e.attrib['id']:e for e in root.findall('entry')}
def expand(i):
    e=entries[i]
    if e.attrib['type']=='group':
        return sorted(set(g for c in e.findall('component') for g in expand(c.attrib['id'])))
    return [n.split(':')[1] for n in e.attrib['name'].split() if n.startswith('hsa:')]
print('IBD genes',len(ibd),'cytokine map genes',len(allg))
rows=[]
for r in root.findall('relation'):
    if r.attrib['type']!='PPrel' or not any(s.attrib['name']=='activation' for s in r.findall('subtype')):continue
    a,b=expand(r.attrib['entry1']),expand(r.attrib['entry2'])
    anchors=[g for g in a if g in ibd]
    if anchors and b:
        row=([allg.get(g,g) for g in anchors],[allg.get(g,g) for g in b],r.attrib['entry1'],r.attrib['entry2'])
        if row not in rows:rows.append(row)
for x in rows:print(x)
