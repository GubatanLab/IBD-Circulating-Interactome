"""Presentation-only preview. Preserve every quantitative panel and original BH family."""
from pathlib import Path
from datetime import datetime
from collections import Counter
import os, sys, json, hashlib, shutil, re, subprocess, html
import xml.etree.ElementTree as ET
W = Path(__file__).resolve().parent
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k] = '2'
sys.path.extend([str(W/'communication_programs_20261016/runtime/Lib/site-packages'), str(W/'figure_revision_runtime'), str(W/'figure_cleanup_runtime')])
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle, FancyArrowPatch
from matplotlib.text import Text
import pymupdf as fitz
from PIL import Image, ImageDraw, ImageFont

O = W/'systems_story_figure_previews_20261024'
B = W/'manuscript_figures_integrated_20261024'
PW, PH = 183*72/25.4, 260*72/25.4
INK, MUT, TEAL, PURP = '#203640', '#617580', '#087F85', '#76509E'
BLUE, RED, LINE, PALE = '#317FA6', '#C95F48', '#D7E0E5', '#F4F7F8'
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'pdf.fonttype':42,'svg.fonttype':'none','text.color':INK})
POP = Path('C:/Users/johng/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin/pdftoppm.exe')
for sub in ['main_figures','supplementary_figures','preview','legends','scripts','validation','preserved_versions','qa/overlays']:
    (O/sub).mkdir(parents=True, exist_ok=True)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v): Path(p).write_text(json.dumps(v,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
MF = json.loads((W/'CURRENT_MAIN_FIGURES.json').read_text(encoding='utf-8-sig'))
SF = json.loads((W/'CURRENT_SUPPLEMENTARY_FIGURES.json').read_text(encoding='utf-8-sig'))
M = json.loads((W/'CURRENT_MANUSCRIPT.json').read_text(encoding='utf-8-sig'))
guards = {str(W/n):sha(W/n) for n in ['CURRENT_MANUSCRIPT.json','CURRENT_MAIN_FIGURES.json','CURRENT_SUPPLEMENTARY_FIGURES.json']}
for path in [M['local_document'], M['local_supplement']]: guards[path] = sha(path)
for manifest in [MF,SF]:
    for item in manifest['figures']:
        for rec in item['files'].values():
            assert sha(rec['path']) == rec['sha256']
            guards[rec['path']] = rec['sha256']
    guards[manifest['active_legends']] = sha(manifest['active_legends'])
for name in ['CURRENT_MANUSCRIPT.json','CURRENT_MAIN_FIGURES.json','CURRENT_SUPPLEMENTARY_FIGURES.json']:
    dest=O/'preserved_versions'/name
    if dest.exists(): assert dest.read_bytes() == (W/name).read_bytes()
    else: shutil.copy2(W/name,dest)
dump(O/'validation/Preserved_source_hashes.json',guards)

def canvas():
    fig=plt.figure(figsize=(PW/72,PH/72),facecolor='none')
    a=fig.add_axes([0,0,1,1]);a.set(xlim=(0,PW),ylim=(PH,0));a.axis('off');a.patch.set_visible(False)
    return fig,a
def tx(a,x,y,s,fs=6.5,c=INK,b=False,ha='left',**kw):
    return a.text(x,y,s,fontsize=fs,color=c,weight='bold' if b else 'normal',ha=ha,va='center',linespacing=1.18,**kw)
def ln(a,x1,y1,x2,y2,c=LINE,lw=.7,ls='-'):
    a.plot([x1,x2],[y1,y2],color=c,lw=lw,ls=ls,solid_capstyle='round')
def cell(a,x,y,name,c,r=7):
    if 'family' in name:
        for dx,dy in [(-4,3),(4,3),(0,-4)]:
            a.add_patch(Circle((x+dx,y+dy),r*.64,fc='white',ec=c,lw=.8))
            a.add_patch(Circle((x+dx,y+dy),r*.3,fc=c,ec='none',alpha=.23))
    else:
        a.add_patch(Circle((x,y),r,fc='white',ec=c,lw=1))
        a.add_patch(Ellipse((x-1,y),r*.9,r*1.3,angle=-20,fc=c,alpha=.25,ec='none'))
        if name=='Mono':a.add_patch(Ellipse((x+1.5,y-1),r*.7,r*.8,fc='white',ec='none'))
        if name=='NK':
            for dx,dy in [(3,3),(3,-1),(-1,4)]:a.add_patch(Circle((x+dx,y+dy),.7,fc=c,ec='none'))
        if name=='B':
            for dx in [-5,5]:
                ln(a,x+dx,y-5,x+dx,y-10,c,.6)
                a.plot([x+dx-2,x+dx,x+dx+2],[y-12,y-10,y-12],c=c,lw=.6)
    tx(a,x,y+r+7,name.replace(' family','\nfamily'),5.8,c,ha='center')
def link(a,x1,y,x2,c,directed=False,dashed=False):
    a.add_patch(FancyArrowPatch((x1,y),(x2,y),arrowstyle='-|>' if directed else '-',mutation_scale=7,lw=1.1,color=c,linestyle='--' if dashed else '-'))
def panel(a,letter,title,y,c,x=23,size=7.5):
    tx(a,x,y,letter,10,c,True);tx(a,x+16,y,title,size,INK,True)
def motif(a,x,y,kind,c):
    if kind=='glycan':
        for dx,dy in [(-6,5),(6,-5),(7,5)]:ln(a,x,y,x+dx,y+dy,c,.8)
        for dx,dy in [(0,0),(-6,5),(6,-5),(7,5)]:a.add_patch(Circle((x+dx,y+dy),1.7,fc=c,ec='white',lw=.3))
    elif kind=='adhesion':
        for dx in [-3,3]:ln(a,x+dx,y-6,x+dx,y+6,c,.9)
        for dy in [-3,0,3]:ln(a,x-3,y+dy,x+3,y+dy,c,.8)
    elif kind=='shield':
        a.plot([x-5,x-5,x,x+5,x+5],[y-5,y+2,y+7,y+2,y-5],c=c,lw=1)
        ln(a,x-5,y-5,x+5,y-5,c,1)
    else:
        for dx,dy in [(-4,2),(0,-2),(4,2)]:a.add_patch(Circle((x+dx,y+dy),1.5,fc=c,ec='white',lw=.35))
def metric(a,x,y,w,number,head,sub,c):
    ln(a,x,y,x+w,y,c,1.15)
    tx(a,x+w/2,y+14,number,12,c,True,'center')
    tx(a,x+w/2,y+30,head,6.2,INK,True,'center')
    tx(a,x+w/2,y+43,sub,5.8,MUT,ha='center')
def molecular(a,x,y,w,heading,pair,sender,receiver,sign,theme,qual,kind='ligand'):
    col=RED if sign>0 else BLUE if sign<0 else PURP
    ln(a,x,y,x+w,y,PURP,1.2)
    tx(a,x+w/2,y+10,heading,6.7,INK,True,'center')
    tx(a,x+w/2,y+23,pair,7,col,True,'center')
    cell(a,x+22,y+41,sender,PURP,6.5);cell(a,x+w-22,y+41,receiver,PURP,6.5)
    link(a,x+31,y+41,x+w-31,col,dashed=True);motif(a,x+w/2,y+41,kind,col)
    tx(a,x+w/2,y+66,theme,6.0,PURP,True,'center')
    tx(a,x+w/2,y+77,qual,5.35,MUT,ha='center')

MAIN_CUT={1:(39,153),2:(39,153),3:(39,153),4:(39,150),5:(148,247),6:(39,128)}
SCUT={1:120,2:125,3:130,4:137,5:118,6:130,7:130,8:130,9:128,10:130,11:150}
TITLE={
1:'Diagnosis: selective cellular relationships',2:'Diagnosis: molecular recognition and recruitment',
3:'Inflammation: myeloid-linked cellular relationships',4:'Inflammation: S100 sensing and cytokine contexts',
5:'Biologic exposure: molecular inflammation profiles',6:'Biologic exposure: receiver associations and model support'}
SUPTITLE={1:'Cohort and comparison-specific evidence',2:'Complete cellular interaction space',3:'Cellular scores and receiver programs',4:'Molecular scores and distinct receiver readouts',5:'Molecular themes across clinical contexts',6:'Cellular patient structure and prediction',7:'Molecular patient structure and prediction',8:'Molecular overlap across biologic strata',9:'Targeted cellular panel: secondary BH',10:'Targeted molecular panel: secondary BH',11:'Cellular profiles during biologic exposure'}

def main_overview(a,n):
    if n==1:
        panel(a,'a','Diagnosis | selective innate-adaptive relationships',56,TEAL)
        for x,w,head,s,r,col,cap in [(23,225,'Lower myeloid-linked scores','Mono','NK',BLUE,'Total discoveries: UC 18/36 | CD 13/49 routes'),(270,225,'Higher B-to-T scores','B','T',RED,'Selected adaptive relationships in both diagnoses')]:
            ln(a,x,68,x+w,68,TEAL,1.15);tx(a,x+w/2,79,head,7.1,col,True,'center')
            cell(a,x+39,105,s,TEAL,8);cell(a,x+w-39,105,r,TEAL,8)
            link(a,x+51,105,x+w-51,col,True)
            if s=='Mono':a.add_patch(FancyArrowPatch((x+32,96),(x+46,96),connectionstyle='arc3,rad=-1.5',arrowstyle='-|>',mutation_scale=6,color=col,lw=.9))
            tx(a,x+w/2,142,cap,6,TEAL,ha='center')
    elif n==2:
        panel(a,'a','Diagnosis | recognition, recruitment and adhesion hypotheses',56,PURP)
        molecular(a,23,67,149,'Glycan-associated recognition','ST6GAL1-CD22','Mono','B',1,'Higher in UC and CD','Enzyme-glycan prior','glycan')
        molecular(a,185,67,149,'Recruitment-associated context','CCL5-CCR3','T/NK family','Mono',-1,'Lower in UC and CD','Transcriptome-based association')
        molecular(a,347,67,149,'Adhesion-associated context','ICAM / integrin components','Mono','Myeloid family',0,'Context-dependent directions','Intact complex not measured','adhesion')
    elif n==3:
        panel(a,'a','Active CD | two myeloid-linked relationships retain support',56,TEAL)
        for x,s,r,head in [(23,'B','Myeloid family','B-to-myeloid'),(211,'Myeloid family','T/NK family','Myeloid-to-lymphocyte')]:
            ln(a,x,68,x+176,68,TEAL,1.15);tx(a,x+88,80,head,7,INK,True,'center')
            cell(a,x+30,106,s,TEAL,7.5);cell(a,x+146,106,r,TEAL,7.5);link(a,x+42,106,x+134,RED,True)
            tx(a,x+88,143,'Higher in active CD | both RNA layers',5.8,TEAL,ha='center')
        ln(a,402,68,496,68,TEAL,1.15)
        tx(a,449,80,'Full-family BH',6.2,INK,True,'center')
        tx(a,449,99,'CD 2/49',11,TEAL,True,'center');tx(a,449,117,'UC 0/36',9,MUT,True,'center')
        tx(a,449,140,'Routes / tested',5.8,MUT,ha='center')
    elif n==4:
        panel(a,'a','Inflammation | monocyte sensing and distinct CD contexts',56,PURP)
        molecular(a,23,66,149,'UC | 3/5,246 contexts','S100A8-TLR4','Mono','Mono',1,'Three higher S100 contexts','All three retain paired-layer BH')
        molecular(a,185,66,149,'CD | 768/7,516 contexts','IL15-IL2RB','Mono','NK',-1,'Lower NK-support context','Trans-presentation not established')
        molecular(a,347,66,149,'CD | selected higher context','HMGB1-CXCR4','Mono','T',1,'Recruitment-associated context','CXCL12 context required')
    elif n==5:
        panel(a,'b','Biologic exposure | distinct candidate mechanisms',155,PURP)
        cards=[('Anti-TNF','TNF blockade','HMGB1-CXCR4','Recruitment','CXCL12-dependent prior',RED,'ligand'),('Vedolizumab','α4β7 blockade','TGFB1-TGFBR1','Regulation / uptake','Also lower A2M-LRP1',BLUE,'shield'),('Ustekinumab','IL-12/23 p40 blockade','ICAM3-ITGAL','Adhesion / recognition','Also higher CD52-SIGLEC10',RED,'adhesion'),('Pooled exposure','Three biologic classes','HMGB1-CXCR4','Recruitment / regulation','Mixed molecular directions',RED,'ligand')]
        for j,(drug,target,pair,theme,qual,col,kind) in enumerate(cards):
            x=23+j*121;ww=110;ln(a,x,167,x+ww,167,PURP,1.1)
            tx(a,x+ww/2,177,drug,6.8,INK,True,'center');tx(a,x+ww/2,188,target,5.4,MUT,ha='center')
            tx(a,x+ww/2,200,pair,6.5,col,True,'center')
            cell(a,x+12,218,'T',PURP,5.5);cell(a,x+98,218,'T',PURP,5.5)
            link(a,x+21,218,x+89,col,dashed=True);motif(a,x+55,218,kind,col)
            tx(a,x+55,235,theme,5.9,PURP,True,'center');tx(a,x+55,244,qual,5.2,MUT,ha='center')
    else:
        panel(a,'a','Receiver associations | distinct evidence across biologic strata',48,PURP)
        for j,(drug,theme,outcome,level) in enumerate([
            ('Anti-TNF','Recruitment / metabolism','HIF1A footprint','Primary + secondary'),
            ('Vedolizumab','Regulatory association','Inverse SMAD3','Secondary only'),
            ('Ustekinumab','Adhesion / recognition','Receiver-gene differences','Clinical gene evidence'),
            ('Pooled exposure','Recruitment / regulation','FOXO3 / FOXO4 / TXNIP','Selected links in both models')]):
            x=23+j*121.5;ln(a,x,62,x+106,62,PURP,1.2)
            tx(a,x,73,drug,7.8,INK,True);tx(a,x,87,theme,6.3,PURP,True)
            tx(a,x,101,outcome,6.1);tx(a,x,116,level,5.8,MUT)

def supp_overview(a,n):
    c=TEAL if n in [2,3,6,9,11] else PURP if n!=1 else INK
    tx(a,23,24,f'Figure S{n}',12,c,True)
    if n==1:
        panel(a,'a','Single-cell peripheral blood transcriptomes and two interaction spaces',53,INK,size=7.0)
        ln(a,23,64,258,64,INK,1.1);tx(a,23,77,'634,360',14,INK,True)
        tx(a,23,92,'244 participants | 87 UC | 127 CD | 30 controls',6.3)
        tx(a,23,106,'Single-cell peripheral blood transcriptomes',6.3,MUT)
        for x,color,label,sub in [(278,TEAL,'Cell-cell','Population relationships'),(391,PURP,'Ligand-receptor','Molecular contexts')]:
            ln(a,x,64,x+104,64,color,1.1);cell(a,x+12,80,'',color,5.7);cell(a,x+41,80,'',color,5.7)
            link(a,x+20,80,x+34,color,dashed=(color==PURP));tx(a,x+52,94,label,6.4,color,True,'center');tx(a,x+52,107,sub,5.65,MUT,ha='center')
    elif n==2:
        panel(a,'a','Cellular space | all eligible tests retain original full-family BH',55,c)
        for x,num,head,sub in [(23,'49','Sender-receiver routes','Union across comparisons'),(185,'294','Eligible clinical tests','Unavailable tests stay gray'),(347,'8','Clinical comparisons','Diagnosis, inflammation, exposure')]:metric(a,x,69,149,num,head,sub,c)
    elif n in [3,4]:
        title='Native cellular follow-up | distinct evidence classes' if n==3 else 'Native molecular follow-up | distinct evidence classes'
        panel(a,'a',title,55,c)
        vals=[('33','Stringent route-TF associations','E2F4, SP1, MYC and others'),('5','Shared receiver genes','RNA-processing foreground'),('4','Overlapping pathway terms','Overlapping gene membership')] if n==3 else [('11','Stringent context-TF associations','HMGB1-CXCR4 / T-cell TFs'),('5','Ligand-derived programs','Prior-derived target sets'),('10','Context-gene associations','HLA-DRA-CD53 / B-to-NK')]
        for x,(num,head,sub) in zip([23,185,347],vals):metric(a,x,69,149,num,head,sub,c)
        tx(a,259,123,'Separate evidence classes do not establish a complete causal cascade',5.7,MUT,ha='center')
        if n==4:
            a.scatter([345,375],[133,133],s=13,facecolors=['white',PURP],edgecolors=PURP,linewidths=.7)
            tx(a,350,133,'Raw',5.3,MUT);tx(a,380,133,'Corrected | lines join estimates',5.3,MUT)
    elif n==5:
        panel(a,'a','Descriptive molecular themes | not additional enrichment tests',53,c,size=7.2)
        themes=[('Glycan','glycan','#9CA66E'),('Recruitment','ligand',PURP),('Adhesion','adhesion','#487E9C'),('Innate / damage','ligand',RED),('Cytokine','ligand','#CD9C48'),('Protein state','shield','#648B83')]
        for j,(title,kind,col) in enumerate(themes):
            x=23+j*80;ln(a,x,66,x+72,66,col,1.2);motif(a,x+36,82,kind,col);tx(a,x+36,103,title,6.0,col,True,'center')
    elif n in [6,7]:
        panel(a,'a','Patient structure and clinical prediction are separate questions',55,c)
        vals=[('16 routes' if n==6 else '512 contexts','Label-independent structure','244 participants | k=2' if n==6 else '244 participants | k=3'),('ARI 0.317' if n==6 else 'ARI 0.301','Raw-corrected agreement','Clinical endotypes not established'),('Nested CV','Supervised discrimination','Clinical + composition benchmark')]
        for x,(num,head,sub) in zip([23,185,347],vals):metric(a,x,69,149,num,head,sub,c)
    elif n==8:
        panel(a,'a','Individual and pooled molecular profiles share participants',55,c)
        for x,num,head,sub in [(23,'470','Distinct discovered contexts','Union of four exposure strata'),(185,'20 / 39 / 174','Individual-stratum discoveries','Anti-TNF / vedolizumab / ustekinumab'),(347,'293','Pooled discoveries','Overlap is not independent replication')]:metric(a,x,69,149,num,head,sub,c)
    elif n==9:
        panel(a,'a','Secondary targeted panel | full-family BH remains primary',55,c)
        for x,num,head,sub in [(23,'12','Fixed APC-lymphocyte routes','Original p values unchanged'),(185,'11 / 11','Primary panel findings retained','Same eligible tests compared'),(347,'0','Added corrected discoveries','No expanded primary claims')]:metric(a,x,69,149,num,head,sub,c)
    elif n==10:
        panel(a,'a','Secondary targeted panel | eligibility precedes inference',55,c)
        for x,num,head,sub in [(23,'42 → 20 → 9','Candidates, prior, tested','Coverage is not biological absence'),(185,'33 / 34','Primary panel findings retained','Narrower BH can increase q'),(347,'0','Added corrected discoveries','Full-family BH stays primary')]:metric(a,x,69,149,num,head,sub,c)
    else:
        panel(a,'a','Biologic exposure | cellular findings concentrate in ustekinumab',55,c)
        for j,(drug,num,sub) in enumerate([('Anti-TNF','0 / 36','No route passes BH'),('Vedolizumab','0 / 16','No route passes BH'),('Ustekinumab','13 / 36','All higher when inflamed'),('Pooled exposure','0 / 36','No route passes BH')]):
            x=23+j*121;metric(a,x,70,110,num,drug,sub,c if j==2 else MUT)
            if j==2:tx(a,x+55,129,'11/13 in both RNA layers',6.2,TEAL,True,'center')
        tx(a,259,144,'Cellular routes and molecular contexts are different statistical units',5.6,MUT,ha='center')

RENAMES={
'Figure_1':{'Clinical differences across cellular routes':'Diagnosis reshapes selected cellular relationships','Native NK E2F4 associations':'Native cellular scores and NK TF footprints','Information beyond composition':'Diagnostic gain beyond composition'},
'Figure_2':{'Clinical contexts grouped by biological theme':'Diagnosis-associated molecular themes','Separate native NK program and genes':'Native molecular score, NK program and genes','Information beyond composition':'Diagnostic gain beyond composition'},
'Figure_3':{'Clinical cellular differences in inflammation':'Inflammation-associated cellular relationships','Native NK and T-cell TF associations':'Native cellular scores and receiver TFs','Inflammatory prediction':'Inflammation discrimination'},
'Figure_4':{'S100 sensing and cytokine-associated contexts':'S100 sensing and cytokine-support contexts','Separate native CD receiver associations':'Native molecular scores and receiver programs','Inflammatory prediction':'Inflammation discrimination'},
'Figure_5':{'Molecular differences accompany inflammation in all four strata':'Biologic exposure | molecular inflammation profiles','Molecular prediction and overlap provide complementary context':'Nested prediction and pooled overlap are distinct evidence'},
'Figure_6':{'Pooled HMGB1–CXCR4 contexts retain distinct receiver associations':'Pooled molecular scores covary with distinct receiver readouts','Direction and BH support across models and RNA layers':'Primary versus secondary support across RNA layers'},
'Figure_S1':{'RNA UMAP of the 634,360-cell analysis cohort':'RNA UMAP of the analyzed peripheral blood transcriptomes'},
'Figure_S3':{'33 stringent route–TF associations':'33 stringent native route-TF associations'},
'Figure_S6':{'Post-fitting clinical association':'Clinical association after clustering','Increment over benchmark':'Gain beyond clinical + composition'},
'Figure_S7':{'Post-fitting clinical association':'Clinical association after clustering','Increment over benchmark':'Gain beyond clinical + composition'},
'Figure_S11':{'Pooled native scores and RNA processing':'Separate pooled native scores and RNA processing'},
}

notes={
'Figure_1':'The diagnostic cellular overview now pairs lower myeloid-linked and higher B-to-T relationships with the original discovery counts. Receiver regulation and diagnostic model gain are explicitly labeled as distinct supporting analyses.',
'Figure_2':'The molecular diagnostic overview separates glycan-associated recognition, recruitment and adhesion hypotheses. Exact context heatmaps, patient distributions, native NK follow-up and diagnostic model gains are retained.',
'Figure_3':'The cellular inflammation overview emphasizes the two supported CD relationships and the UC null result. The diagrams preserve broad-family annotation scope and raw/corrected support.',
'Figure_4':'The molecular inflammation overview gives UC S100 sensing and CD cytokine/recruitment contexts equal visibility, with complete-family discovery denominators. The native receiver analyses and prediction remain separate.',
'Figure_5':'The therapy theme panel now uses consistent molecular schematics for recruitment, regulation/uptake, adhesion/recognition and pooled regulation. All discovery counts, context identities, patient distributions, effects and overlap/model panels are unchanged.',
'Figure_6':'The receiver overview distinguishes primary-plus-secondary anti-TNF support, secondary-only vedolizumab support, separate ustekinumab clinical gene evidence and selected pooled links. No continuous causal signaling chain is claimed.',
'Figure_S1':'The cohort overview now uses 634,360 single-cell peripheral blood transcriptomes and includes 244 participants with the 87 UC, 127 CD and 30 control breakdown. Separate cellular and molecular analysis units remain explicit. The existing UMAP and eligibility panels are preserved.',
'Figure_S2':'The overview states 49 routes, 294 eligible tests and eight comparisons, emphasizing complete coverage and unavailable tests.',
'Figure_S3':'The overview distinguishes stringent native route-TF links, shared RNA-processing genes and overlapping pathway terms. These are separate evidence classes.',
'Figure_S4':'The overview separates native molecular TF, ligand-derived program and exact-context gene evidence, without implying a complete TF-target chain.',
'Figure_S5':'The biological-theme key is harmonized and explicitly descriptive. All 36 selected contexts, available effects and original full-family q values remain unchanged.',
'Figure_S6':'The cellular overview now foregrounds label-independent structure, raw/corrected ARI and nested prediction controls. Stable clinical endotypes are not claimed.',
'Figure_S7':'The molecular overview uses the same structure as S6 with space-specific feature count and ARI. Prediction gains and correction-sensitive cluster alignment remain different evidence.',
'Figure_S8':'The overview distinguishes the 470-context union, individual-stratum yields and pooled yield. It explicitly identifies shared participants and descriptive overlap.',
'Figure_S9':'The cellular targeted-panel overview states the 12-route scope, 11/11 retained findings and zero additions. Secondary BH does not replace full-family primary inference.',
'Figure_S10':'The molecular targeted-panel overview foregrounds eligibility, 33/34 retained primary panel findings and zero additions. Full-family primary support is retained.',
'Figure_S11':'The cellular therapy overview is harmonized with the molecular therapy figures while retaining a separate space. Ustekinumab clinical differences remain distinct from pooled native RNA-processing associations.'}

def prefix_ids(root,prefix):
    ids={e.get('id'):prefix+e.get('id') for e in root.iter() if e.get('id')}
    for e in root.iter():
        for k,v in list(e.attrib.items()):
            if k=='id': e.set(k,ids[v])
            elif v.startswith('#') and v[1:] in ids:e.set(k,'#'+ids[v[1:]])
            else:e.set(k,re.sub(r'url\(#([^)]*)\)',lambda m:'url(#'+ids.get(m[1],m[1])+')',v))
    return root

reports=[]
selected=set(os.environ.get('PREVIEW_ONLY_FIGURES','').split(','))-{''}
previous={r['figure']:r for r in json.loads((O/'Preview_verification.json').read_text(encoding='utf-8'))['figures']} if selected else {}
for is_s,count,folder in [(False,6,'main_figures'),(True,11,'supplementary_figures')]:
 for n in range(1,count+1):
    stem=f'Figure_{"S" if is_s else ""}{n}';source=B/folder/(stem+'.pdf')
    if selected and stem not in selected:
        assert sha(previous[stem]['output'])==previous[stem]['output_sha256']
        reports.append(previous[stem]);continue
    doc=fitz.open(source);page=doc[0]
    lo,hi=(0,SCUT[n]) if is_s else MAIN_CUT[n]
    old_spans=[s for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']]
    fig,a=canvas();mask=fitz.Rect(0,lo,PW,hi)
    page.add_redact_annot(mask,fill=(1,1,1),cross_out=False)
    a.add_patch(Rectangle((0,lo),PW,hi-lo,fc='white',ec='none'))
    if is_s:supp_overview(a,n)
    else:main_overview(a,n)
    edits=[];masks=[list(mask)];all_renames=RENAMES.get(stem,{})
    for old,new in all_renames.items():
        spans=[s for s in old_spans if s['text']==old and not fitz.Rect(s['bbox']).intersects(mask)]
        if not spans:
            raise ValueError((stem,'Heading not found outside overview',old))
        assert len(spans)==1,(stem,old,len(spans))
        s=spans[0];rect=fitz.Rect(s['bbox'])+(-.2,-.2,.2,.2)
        page.add_redact_annot(rect,fill=(1,1,1),cross_out=False);a.add_patch(Rectangle((rect.x0,rect.y0),rect.width,rect.height,fc='white',ec='none'))
        size=min(s['size'],7.5)
        artist=tx(a,rect.x0+.2,(rect.y0+rect.y1)/2,new,size,INK,True)
        limit=PW-23
        if rect.x0>280:limit=PW-23
        elif rect.y0>590 and not is_s and n<=4:limit=312
        elif is_s and n in [6,7] and rect.x0<260:limit=260
        elif not is_s and n in [1,3] and rect.y0<200:limit=365
        edits.append({'old':old,'new':new,'rect':list(rect),'artist':artist,'right_limit':limit});masks.append(list(rect))
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for e in edits:
        t=e['artist']
        while t.get_window_extent(renderer).x1*72/fig.dpi>e['right_limit'] and t.get_fontsize()>5.7:
            t.set_fontsize(t.get_fontsize()-.1);fig.canvas.draw();renderer=fig.canvas.get_renderer()
        b=t.get_window_extent(renderer);bb=[b.x0*72/fig.dpi,PH-b.y1*72/fig.dpi,b.x1*72/fig.dpi,PH-b.y0*72/fig.dpi]
        assert bb[2]<=e['right_limit']+.1,(stem,e['new'],bb)
        masks.append(bb);e['new_rect']=bb;e['font_size']=t.get_fontsize()
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text():continue
        b=t.get_window_extent(renderer)
        assert b.x0>=0 and b.x1<=PW*fig.dpi/72+1 and b.y0>=0 and b.y1<=PH*fig.dpi/72+1,(stem,t.get_text())
    over=O/'qa/overlays'/stem
    fig.savefig(over.with_suffix('.pdf'),transparent=True);fig.savefig(over.with_suffix('.svg'),transparent=True);plt.close(fig)
    # Use the embedded PDF font metrics for exact heading bounds as well as the display renderer.
    for block in fitz.open(over.with_suffix('.pdf'))[0].get_text('dict')['blocks']:
        for row in block.get('lines',[]):
            for span in row['spans']:
                if not fitz.Rect(span['bbox']).intersects(mask):masks.append(list(span['bbox']))
    if stem=='Figure_6':
        # Preserve original transparency groups in the patient scatterplots.
        # The opaque overlay covers superseded headings without rewriting those groups.
        for annot in list(page.annots() or []):page.delete_annot(annot)
    else:
        page.apply_redactions(images=0,graphics=0,text=0)
    page.show_pdf_page(page.rect,fitz.open(over.with_suffix('.pdf')),0)
    dest=O/folder/(stem+'.pdf');doc.save(dest,garbage=4,deflate=True);doc.close()
    orig=fitz.open(source)[0];out=fitz.open(dest)[0]
    def unedited_words(p):
        rects=[fitz.Rect(x)+(-.3,-.3,.3,.3) for x in masks]
        return Counter(w[4] for w in p.get_text('words') if not any(fitz.Rect(w[:4]).intersects(r) for r in rects))
    assert unedited_words(orig)==unedited_words(out),(stem,'Unedited data text changed',unedited_words(orig)-unedited_words(out),unedited_words(out)-unedited_words(orig))
    # Pixel identity outside revised overview/heading rectangles verifies all plotted data marks.
    ap=np.asarray(Image.open(__import__('io').BytesIO(orig.get_pixmap(matrix=fitz.Matrix(2,2)).tobytes('png'))).convert('RGB'))
    bp=np.asarray(Image.open(__import__('io').BytesIO(out.get_pixmap(matrix=fitz.Matrix(2,2)).tobytes('png'))).convert('RGB'))
    m=np.zeros(ap.shape[:2],dtype=bool)
    for x0,y0,x1,y1 in masks:
        m[max(0,int(y0*2)-4):min(len(m),int(y1*2)+5),max(0,int(x0*2)-4):min(m.shape[1],int(x1*2)+5)]=True
    delta=np.max(np.abs(ap.astype(int)-bp.astype(int)),axis=2)
    bad=int(((delta>2)&~m).sum())
    if bad:
        yy,xx=np.where((delta>2)&~m)
        dump(O/'qa'/f'{stem}_unexpected_pixels.json',{'masks':masks,'pixels':[[float(x/2),float(y/2),int(delta[y,x])] for y,x in zip(yy,xx)]})
    assert bad==0,(stem,'Data artwork changed outside edit masks',bad)
    ns='http://www.w3.org/2000/svg';ET.register_namespace('',ns);ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
    svg=ET.Element('{'+ns+'}svg',{'width':'183mm','height':'260mm','viewBox':f'0 0 {PW} {PH}'})
    ET.SubElement(svg,'{'+ns+'}title').text=SUPTITLE[n] if is_s else TITLE[n]
    ET.SubElement(svg,'{'+ns+'}desc').text='Presentation-only preview. Original data panels and full-family BH preserved. Cellular and molecular spaces are separate. Simpler downstream model remains secondary.'
    for path,pref in [(B/folder/(stem+'.svg'),'base_'),(over.with_suffix('.svg'),'new_')]:
        root=prefix_ids(ET.parse(path).getroot(),pref)
        for e in list(root):svg.append(e)
    ET.ElementTree(svg).write(O/folder/(stem+'.svg'),encoding='utf-8',xml_declaration=True)
    for target,dpi in [(O/folder,300),(O/'preview',170)]:
        subprocess.run([str(POP),'-png','-singlefile','-r',str(dpi),str(dest),str(target/stem)],check=True,capture_output=True)
    for e in edits:e.pop('artist')
    report={'figure':stem,'title':SUPTITLE[n] if is_s else TITLE[n],'space':('cell_cell' if n in [2,3,6,9,11] else 'both' if n==1 else 'ligand_receptor') if is_s else ('cell_cell' if n in [1,3] else 'ligand_receptor'), 'source':str(source),'source_sha256':sha(source),'output':str(dest),'output_sha256':sha(dest),'overview_region':[lo,hi],'heading_edits':edits,'outside_edit_pixels_changed':bad,'quantitative_panels_pixel_preserved':True,'all_unedited_text_preserved':True,'notes':notes[stem]}
    reports.append(report);print(stem+' complete',flush=True)

for folder,count,pref,name in [('main_figures',6,'','Six_main_figures_preview.pdf'),('supplementary_figures',11,'S','Eleven_supplementary_figures_preview.pdf')]:
    merged=fitz.open()
    for n in range(1,count+1):merged.insert_pdf(fitz.open(O/folder/f'Figure_{pref}{n}.pdf'))
    merged.save(O/name,garbage=4,deflate=True);merged.close()

for manifest,name in [(MF,'Six_main_figure_legends_preview.txt'),(SF,'Eleven_supplementary_figure_legends_preview.txt')]:
    original=Path(manifest['active_legends']).read_text(encoding='utf-8')
    text='PREVIEW LEGENDS ADDENDUM\n\nFull-family BH remains primary. The original downstream model remains primary and the simpler three-population-ratio model remains secondary. No analyses, p values, q values, effect sizes, patient eligibility or quantitative panels were changed. Biological schematics are interpretations of transcriptome-based associations, not demonstrated signaling mechanisms.\n\n'
    selected=[r for r in reports if ('Figure_S' in r['figure']) == (manifest is SF)]
    text+='\n\n'.join(r['figure'].replace('_',' ')+' overview revision\n'+r['notes'] for r in selected)
    text+='\n\nRETAINED QUANTITATIVE PANEL LEGENDS\n\n'+original
    (O/'legends'/name).write_text(text,encoding='utf-8')

font=ImageFont.truetype('C:/Windows/Fonts/arial.ttf',24)
for pref,count,label in [('',6,'Main'),('S',11,'Supplementary')]:
    for start in range(1,count+1,4):
        end=min(count,start+3);rows=(end-start+2)//2
        sheet=Image.new('RGB',(1280,rows*960),'#e7edf0');draw=ImageDraw.Draw(sheet)
        for k,n in enumerate(range(start,end+1)):
            im=Image.open(O/'preview'/f'Figure_{pref}{n}.png').convert('RGB');im.thumbnail((620,902))
            x=10+(k%2)*640;y=42+(k//2)*960
            sheet.paste(im,(x,y));draw.text((x,y-32),f'Figure {pref}{n}',font=font,fill=INK)
        sheet.save(O/'preview'/f'{label}_overview_{start}_{end}.jpg',quality=94)

sections=[]
for group,items in [('Main figures',[r for r in reports if not r['figure'].startswith('Figure_S')]),('Supplementary figures',[r for r in reports if r['figure'].startswith('Figure_S')])]:
    blocks=[]
    for r in items:
        name=r['figure'];folder='supplementary_figures' if name.startswith('Figure_S') else 'main_figures'
        blocks.append(f'<article id="{name}"><h3>{html.escape(name.replace("_"," "))} | {html.escape(r["title"])}</h3><p>{html.escape(r["notes"])}</p><a href="{folder}/{name}.pdf">Vector PDF</a> · <a href="{folder}/{name}.svg">Editable SVG</a><a href="preview/{name}.png"><img src="preview/{name}.png" alt="{name}"></a></article>')
    sections.append('<section><h2>'+group+'</h2>'+''.join(blocks)+'</section>')
gallery='<!doctype html><html><head><meta charset="utf-8"><title>Systems immunology figure preview</title><style>body{font:16px Arial;color:#203640;margin:36px auto;max-width:1160px;background:#f0f4f5}h1,h2{line-height:1.2}p{line-height:1.55}article{background:white;padding:22px;margin:28px 0;border-top:3px solid #76509e}img{display:block;width:100%;height:auto;margin-top:20px}a{color:#087f85}nav a{margin-right:18px}</style></head><body><h1>Systems immunology figure preview</h1><p>Six main and eleven supplementary figures. Current canonical figures and manuscript remain unchanged. Full-family BH is primary. Cellular and molecular spaces remain separate. Simpler downstream models are secondary. Every quantitative data panel is preserved.</p><nav><a href="Six_main_figures_preview.pdf">Six main figures</a><a href="Eleven_supplementary_figures_preview.pdf">Eleven supplementary figures</a></nav>'+''.join(sections)+'</body></html>'
(O/'Figure_gallery.html').write_text(gallery,encoding='utf-8')
(O/'Revision_notes.txt').write_text('SYSTEMS IMMUNOLOGY PRESENTATION PREVIEW\n\nPreview only. Existing canonical manuscript, figures, legends and pointers are unchanged. No analyses rerun. Full-family BH primary. Simpler downstream model secondary.\n\n'+'\n\n'.join(r['figure']+': '+r['notes'] for r in reports),encoding='utf-8')
for p,h in guards.items():assert sha(p)==h,p
dump(O/'Preview_verification.json',{'created':datetime.now().astimezone().isoformat(),'preview_only':True,'canonical_files_and_pointers_unchanged':True,'analyses_refitted':False,'p_values_or_q_values_recomputed':False,'all_quantitative_panels_pixel_preserved':True,'figure_count':17,'dimensions_mm':[183,260],'full_family_BH_primary':True,'simpler_model_secondary':True,'cell_cell_and_ligand_receptor_separate':True,'visual_review_complete':False,'figures':reports})
shutil.copy2(__file__,O/'scripts'/Path(__file__).name)
print('All 17 figures generated with quantitative panels preserved.',flush=True)
