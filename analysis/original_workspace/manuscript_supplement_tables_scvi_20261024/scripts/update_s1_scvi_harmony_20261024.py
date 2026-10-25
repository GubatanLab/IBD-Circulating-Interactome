from pathlib import Path
from datetime import datetime
from copy import deepcopy
import sys,json,hashlib,shutil,zipfile,re,subprocess,html
W=Path(__file__).resolve().parent
sys.path.append(r'C:\Users\johng\AppData\Local\Temp\codex_interactome_graphics_20261024')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pymupdf as fitz
from lxml import etree
from docx import Document
R=W/'manuscript_supplement_tables_scvi_20261024'
assert (R/'analysis/UMAP_complete.txt').exists()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
M,F,S=[read(R/'preserved_versions'/n) for n in ['CURRENT_MANUSCRIPT.json','CURRENT_MAIN_FIGURES.json','CURRENT_SUPPLEMENTARY_FIGURES.json']]
guard=read(R/'validation/Preserved_source_hashes.json')
for p,h in guard.items():assert sha(p)==h
d=pd.read_csv(R/'source_data/SCVI_Harmony_Analysis_Cohort_UMAP.csv.gz')
old=pd.read_csv(W/'manuscript_cohort_umap_20261022/source_data/UMAP_cell_membership.csv.gz')
assert len(d)==634360 and d.cell_key.is_unique and d.PatientID.nunique()==244
assert d.cell_key.equals(old.cell_key) and d.cell_type.equals(old.cell_type)
assert np.isfinite(d[['UMAP1','UMAP2']]).all().all()
settings=pd.read_csv(R/'source_data/SCVI_Harmony_UMAP_settings.csv').set_index('parameter').value.to_dict()
assert str(settings['UMAP_fit_cells'])=='634360' and str(settings['source_scvi_refitted'])=='FALSE'
for sub in ['supplementary_figures','preview','legends']:(R/sub).mkdir(exist_ok=True)
prior=R/'preserved_versions/S1_before_SCVI_Harmony';prior.mkdir(exist_ok=True)
for ext,v in S['figures'][0]['files'].items():shutil.copy2(v['path'],prior/f'Figure_S1.{ext}')
shutil.copy2(W/'manuscript_cohort_umap_20261022/source_data/UMAP_population_palette.csv',R/'source_data/UMAP_population_palette.csv')
for item in S['figures']:
    for ext,v in item['files'].items():shutil.copy2(v['path'],R/'supplementary_figures'/f'Figure_S{item["figure"]}.{ext}')
palette=pd.read_csv(W/'manuscript_cohort_umap_20261022/source_data/UMAP_population_palette.csv').set_index('cell_type')
counts=d.cell_type.value_counts()
for ct in counts.index:assert counts[ct]==palette.loc[ct,'cells']
INK,MUT='#203640','#617580'
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'pdf.fonttype':42,'svg.fonttype':'none','text.color':INK,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':MUT,'axes.linewidth':.45})
PW,PH=183*72/25.4,175
fig=plt.figure(figsize=(PW/72,PH/72),dpi=300)
frame=fig.add_axes([0,0,1,1]);frame.set_xlim(0,PW);frame.set_ylim(PH,0);frame.axis('off')
frame.text(39.2,14.4,'b',fontsize=9.4,fontweight='bold',va='baseline')
frame.text(51.4,14.4,'SCVI–Harmony UMAP of the analysis cohort',fontsize=7.5,fontweight='bold',va='baseline')
ax=fig.add_axes([.095,.08,.56,.77])
for ct in counts.index:
    z=d[d.cell_type==ct]
    ax.scatter(z.UMAP1,z.UMAP2,s=.10,alpha=.62,linewidths=0,c=palette.loc[ct,'color'],rasterized=True)
ax.set_xlabel('UMAP 1',fontsize=6.3,labelpad=1)
ax.set_ylabel('UMAP 2',fontsize=6.3,labelpad=2)
ax.set_xticks([]);ax.set_yticks([])
ax.spines[['top','right']].set_visible(False)
ax.spines[['bottom','left']].set_color('#9AADB7')
ax.set_aspect('equal',adjustable='box');ax.margins(.025)
frame.text(352,28,'Analysis populations',fontsize=6.7,fontweight='bold')
frame.text(484,28,'Cells',fontsize=6.1,color=MUT,ha='right')
for j,ct in enumerate(counts.index):
    y=40+j*9.6
    frame.scatter([354],[y-1.8],s=11,c=palette.loc[ct,'color'],edgecolors='none')
    frame.text(361,y,palette.loc[ct,'display_label'],fontsize=6.1,va='baseline')
    frame.text(484,y,f'{counts[ct]:,}',fontsize=6.1,ha='right',color=MUT)
panel=R/'analysis/S1b_SCVI_Harmony_panel.pdf';fig.savefig(panel,dpi=600,facecolor='white');plt.close(fig)
src=fitz.open(S['figures'][0]['files']['pdf']['path']);pg=src[0]
doc=fitz.open();p=doc.new_page(width=pg.rect.width,height=pg.rect.height)
p.show_pdf_page(fitz.Rect(0,0,pg.rect.width,119),src,0,clip=fitz.Rect(0,0,pg.rect.width,119))
part=fitz.open(panel);p.show_pdf_page(fitz.Rect(0,119,pg.rect.width,294),part,0)
p.show_pdf_page(fitz.Rect(0,294,pg.rect.width,pg.rect.height),src,0,clip=fitz.Rect(0,294,pg.rect.width,pg.rect.height))
pdf=R/'supplementary_figures/Figure_S1.pdf';doc.save(pdf,garbage=4,deflate=True)
p.get_pixmap(dpi=300,alpha=False).save(R/'supplementary_figures/Figure_S1.png')
(R/'supplementary_figures/Figure_S1.svg').write_text(p.get_svg_image(text_as_path=False),encoding='utf-8')
pop=Path('C:/Users/johng/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin/pdftoppm.exe')
subprocess.run([str(pop),'-f','1','-singlefile','-scale-to-x','1297','-scale-to-y','-1','-png',str(pdf),str(R/'preview/Figure_S1')],check=True,stdout=subprocess.DEVNULL)
for reg in [fitz.Rect(0,0,pg.rect.width,118),fitz.Rect(0,295,pg.rect.width,pg.rect.height)]:
    a=pg.get_pixmap(dpi=144,clip=reg,alpha=False);b=p.get_pixmap(dpi=144,clip=reg,alpha=False)
    assert a.width==b.width and a.height==b.height
    aa=np.frombuffer(a.samples,np.uint8).astype(int);bb=np.frombuffer(b.samples,np.uint8).astype(int)
    assert np.mean(np.abs(aa-bb))<.02
combined=fitz.open()
for n in range(1,12):combined.insert_pdf(fitz.open(R/'supplementary_figures'/f'Figure_S{n}.pdf'))
combined.save(R/'Eleven_supplementary_figures.pdf',garbage=4,deflate=True)

legend='b, SCVI–Harmony UMAP of all 634,360 single-cell peripheral blood transcriptomes from 244 participants, colored by the 13 existing annotation groups used as interaction inputs. The key gives exact cell counts. The supplied SCVI_50 reduction was matched by physical capture, donor and barcode identity. Repeated records had identical latent coordinates and were collapsed before fitting. Harmony 2.0.5 adjusted all 50 latent dimensions by the 20 pooled capture Batches, with theta=2, sigma=0.1, automatic lambda, 100 clusters and up to 20 iterations with early stopping. UMAP was fitted jointly to all analysis cells using uwot 0.2.4, Euclidean distance, 30 neighbors, min_dist=0.3, spread=1, spectral initialization and 300 epochs. Both fits used seed 20261024. Clinical labels and cell annotations were not used in the new fits. The supplied SCVI model was not retrained, and its upstream training settings were unavailable. This visualization uses the supplied latent representation rather than a new model of the current ambient-corrected counts. Broad-family labels retain their uncertainty. The embedding does not redefine annotations, patient clusters, interaction features or clinical analyses. Distances and islands do not measure cell contact or establish patient endotypes. Coordinates, mapping checks, settings and code accompany the Source Data 9 SCVI–Harmony addendum.'
method='For Supplementary Figure S1b, we matched the supplied 50-dimensional SCVI_50 reduction to the 634,360 single-cell peripheral blood transcriptomes using physical capture, donor and barcode identity. All cells were represented. The 132,768 cells with repeated source records had identical latent coordinates across copies and were collapsed before fitting. We applied Harmony 2.0.5 to all 50 dimensions using the 20 pooled capture Batches as the adjustment variable, with theta=2, sigma=0.1, automatic lambda, 100 clusters, a maximum of 20 iterations and early stopping. We then fitted UMAP jointly to all analysis cells with uwot 0.2.4, Euclidean distance, 30 neighbors, min_dist=0.3, spread=1, spectral initialization and 300 epochs. Harmony used six cores. UMAP used six neighbor-search and six optimization threads. Both fits used seed 20261024. Neither clinical labels nor cell annotations entered these new fits. The supplied SCVI model was not retrained and its upstream training settings were unavailable. The plot therefore represents the supplied latent embedding after capture adjustment, rather than a new latent model fitted to current ambient-corrected counts. Existing annotations, clinical tests, interaction measurements and patient-level models were unchanged.'
(R/'legends/S1b_SCVI_Harmony_legend.txt').write_text(legend+'\n',encoding='utf-8')
suppleg=R/'legends/Eleven_supplementary_figure_legends.txt'
t=suppleg.read_text(encoding='utf-8');start=t.index('b, Descriptive RNA UMAP');end=t.index('\nc, Registry-level',start)
t=t[:start]+legend+t[end:];suppleg.write_text(t,encoding='utf-8')
mainleg=R/'legends/Six_main_figure_legends.txt';t=mainleg.read_text(encoding='utf-8').replace('in a descriptive RNA UMAP','in a descriptive SCVI–Harmony UMAP');mainleg.write_text(t,encoding='utf-8')

ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
q=lambda n:'{'+ns['w']+'}'+n
txt=lambda e:''.join(e.xpath('.//w:t/text()',namespaces=ns))
def put(p,s):
    first=p.find('w:r',ns);rp=first.find('w:rPr',ns) if first is not None else None;rp=deepcopy(rp) if rp is not None else None
    for c in list(p):
        if c.tag!=q('pPr'):p.remove(c)
    rr=etree.SubElement(p,q('r'))
    if rp is not None:rr.append(rp)
    tt=etree.SubElement(rr,q('t'));tt.set('{http://www.w3.org/XML/1998/namespace}space','preserve');tt.text=s

audit=read(R/'validation/Table_migration.json');edits=read(R/'validation/Prepared_text_changes.json') if (R/'validation/Prepared_text_changes.json').exists() else []
for kind in ['main','supplement']:
    path=Path(audit[kind])
    with zipfile.ZipFile(path) as z:
        entries={i.filename:(i,z.read(i.filename)) for i in z.infolist()}
    xml=etree.fromstring(entries['word/document.xml'][1]);replacement={}
    for p in xml.findall('.//w:p',ns):
        oldtxt=txt(p);new=oldtxt
        if kind=='main' and oldtxt=='RNA UMAP of the analysis cohort':new='SCVI–Harmony UMAP of the analysis cohort'
        elif kind=='main' and oldtxt.startswith('The RNA UMAP used ambient-corrected expression'):new=method
        elif kind=='supplement' and oldtxt.startswith('b, Descriptive RNA UMAP'):new=legend
        else:
            new=new.replace('in a descriptive RNA UMAP','in a descriptive SCVI–Harmony UMAP').replace('shows a descriptive RNA UMAP','shows a descriptive SCVI–Harmony UMAP')
            new=new.replace('The UMAP addendum records analysis-cell membership, coordinates, annotation counts, variable genes, embedding settings and visualization code.','The original RNA UMAP and the SCVI–Harmony UMAP addenda record analysis-cell membership, coordinates, annotation counts, embedding settings and visualization code. The SCVI–Harmony addendum additionally provides latent-coordinate matching and duplicate-record checks.')
        if new!=oldtxt:put(p,new);edits.append({'document':kind,'before':oldtxt,'after':new})
    if kind=='supplement':
        relroot=etree.fromstring(entries['word/_rels/document.xml.rels'][1]);rels={e.get('Id'):e.get('Target') for e in relroot}
        blips=xml.xpath('.//w:drawing//a:blip',namespaces=ns);assert len(blips)==11
        target='word/'+rels[blips[0].get('{'+ns['r']+'}embed')]
        replacement[target]=(R/'supplementary_figures/Figure_S1.png').read_bytes()
        # Retain original resource entries, and add explicit software provenance for the new visualization.
        tables=xml.findall('.//w:tbl',ns)
        table=next(t for t in tables if 'Reagent or resource' in txt(t))
        row=deepcopy(table.findall('w:tr',ns)[-1]);cells=row.findall('w:tc',ns)
        for c,s in zip(cells,['SCVI–Harmony cohort visualization','Supplied SCVI_50 reduction, harmony and uwot','Harmony 2.0.5 and uwot 0.2.4. Fifty latent dimensions, Batch adjustment and seed 20261024. Source Data 9 SCVI–Harmony addendum.']):
            ps=c.findall('w:p',ns);put(ps[0],s)
            for p in ps[1:]:c.remove(p)
        if 'SCVI–Harmony cohort visualization' not in txt(table):table.append(row)
    replacement['word/document.xml']=etree.tostring(xml,encoding='UTF-8',xml_declaration=True,standalone=True)
    tmp=path.with_suffix('.new.docx')
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for name,(info,blob) in entries.items():z.writestr(info,replacement.get(name,blob))
    tmp.replace(path)
    with zipfile.ZipFile(path) as z:assert z.testzip() is None

main=Document(audit['main']);supp=Document(audit['supplement'])
assert len(main.tables)==0 and len(supp.tables)==14
oldmain=Document(M['local_document'])
assert main.paragraphs[0].text==oldmain.paragraphs[0].text
assert main.paragraphs[9].text==oldmain.paragraphs[9].text
assert len(main.inline_shapes)==6 and len(supp.inline_shapes)==11
assert ';' not in '\n'.join(p.text for p in main.paragraphs)
assert all(sha(R/'supplementary_figures'/f'Figure_S{n}.pdf')==sha(S['figures'][n-1]['files']['pdf']['path']) for n in range(2,12))
with zipfile.ZipFile(R/'Source_Data_9_SCVI_Harmony_UMAP_2026-10-24.zip','w',zipfile.ZIP_DEFLATED) as z:
    for folder in ['source_data','validation']:
        for pp in (R/folder).glob('*'):
            if pp.is_file():z.write(pp,pp.relative_to(R))
    z.write(W/'run_scvi_harmony_umap_20261024.R','scripts/run_scvi_harmony_umap_20261024.R')
shutil.copy2(__file__,R/'scripts'/Path(__file__).name)
shutil.copy2(W/'inspect_scvi_harmony_20261024.R',R/'scripts/inspect_scvi_harmony_20261024.R')
(R/'Revised_Abstract.txt').write_text(main.paragraphs[9].text+'\n',encoding='utf-8')
write(R/'validation/S1_integration.json',{'created':datetime.now().astimezone().isoformat(),'cells':len(d),'patients':d.PatientID.nunique(),'populations':d.cell_type.nunique(),'new_embedding':'SCVI_50 followed by Harmony on Batch followed by UMAP','all_cells_fitted_jointly':True,'all_original_counts_and_analyses_preserved':True,'original_annotations_preserved':True,'other_S1_panels_preserved':True,'S2_to_S11_preserved':True,'six_main_figures_preserved':True,'tables_moved_to_supplement':True,'source_reduction_refitted':False,'source_embedding_precedes_current_ambient_correction':True,'text_changes':edits,'main_sha256':sha(audit['main']),'supplement_sha256':sha(audit['supplement']),'visual_review_complete':False})
print(json.dumps({'S1_updated':True,'cells':len(d),'main_tables':0,'supplementary_tables':14,'document_changes':len(edits)},indent=2))
