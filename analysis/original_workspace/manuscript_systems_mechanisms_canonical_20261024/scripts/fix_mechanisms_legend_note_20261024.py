from pathlib import Path
import hashlib,json,zipfile
from lxml import etree
from docx import Document
W=Path(__file__).resolve().parent
R=W/'manuscript_systems_mechanisms_canonical_20261024'
p=R/'IBD_Interactome_Supplement_Mechanisms_Canonical_2026-10-24.docx'
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with zipfile.ZipFile(p) as z:
    root=etree.fromstring(z.read('word/document.xml'))
    body=root.find('w:body',ns)
    paras=body.findall('w:p',ns)
    txt=lambda q:''.join(q.xpath('.//w:t/text()',namespaces=ns))
    hits=[q for q in paras if txt(q)=='Graphical overview conventions']
    assert len(hits)==2
    idx=body.index(hits[0]); note=body[idx+1]
    assert txt(note).startswith('The graphical overviews summarize existing counts')
    body.remove(note);body.remove(hits[0])
    xml=etree.tostring(root,encoding='UTF-8',xml_declaration=True,standalone=True)
    out=p.with_suffix('.temp.docx')
    with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as dest:
        for item in z.infolist():dest.writestr(item,xml if item.filename=='word/document.xml' else z.read(item.filename))
out.replace(p)
d=Document(p);texts=[q.text for q in d.paragraphs]
assert texts.count('Graphical overview conventions')==1
note=texts[texts.index('Graphical overview conventions')+1]
legend=R/'legends/Eleven_supplementary_figure_legends.txt'
t=legend.read_text(encoding='utf-8').split('\n\nGraphical overview conventions',1)[0]
legend.write_text(t+'\n\nGraphical overview conventions\n\n'+note+'\n',encoding='utf-8')
v=R/'validation/Integration_checks.json';a=json.loads(v.read_text(encoding='utf-8'))
a['documents'][1]['output_sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
a['duplicate_supplementary_legend_note_removed']=True
v.write_text(json.dumps(a,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
(R/'qa/supplement_text.txt').write_text('\n\n'.join(f'[{i}] {s}' for i,s in enumerate(texts)),encoding='utf-8')
(R/'scripts'/Path(__file__).name).write_bytes(Path(__file__).read_bytes())
print('Removed duplicate note. All figures and tables retained.')
