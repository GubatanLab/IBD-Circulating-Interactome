"""Preview-only figure revisions. Clinical inference and canonical assets frozen."""
from pathlib import Path
import sys, os, json, hashlib, shutil, re, html, ast
from datetime import datetime
W=Path(__file__).resolve().parent
sys.path.append(r'C:\Users\johng\AppData\Local\Temp\codex_interactome_graphics_20261024')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle, FancyArrowPatch, FancyBboxPatch
from matplotlib.text import Text
import pymupdf as fitz
from PIL import Image, ImageDraw, ImageFont
O=W/'systems_mechanisms_figure_previews_20261024'
for sub in ['main_figures','supplementary_figures','preview','source_data','legends','validation','scripts','qa','preserved_versions']:(O/sub).mkdir(parents=True,exist_ok=True)
PW,PH=183*72/25.4,260*72/25.4
INK,MUT,TEAL,PURP='#203640','#617580','#087F85','#76509E'
BLUE,RED,LINE,PALE='#317FA6','#C95F48','#D7E0E5','#F4F7F8'
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'pdf.fonttype':42,'svg.fonttype':'none','text.color':INK,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':MUT,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.5})
# Reuse drawing primitives, without executing the old renderer or changing its assets.
tree=ast.parse((W/'systems_story_figure_previews_20261024/scripts/build_systems_story_preview_20261024.py').read_text(encoding='utf-8'))
keep={'canvas','tx','ln','cell','link','panel','motif','metric'}
for node in tree.body:
    if isinstance(node,ast.FunctionDef) and node.name in keep:exec(compile(ast.Module(body=[node],type_ignores=[]),'<drawing primitive>','exec'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
MF,SF=[read(W/f'CURRENT_{x}_FIGURES.json') for x in ['MAIN','SUPPLEMENTARY']]
guardfile=O/'validation/Baseline_hashes.json'
if guardfile.exists():guards=read(guardfile)
else:
    guards={str(p):sha(p) for p in W.glob('CURRENT_*.json')}
    for m in [MF,SF]:
        guards[m['active_legends']]=sha(m['active_legends'])
        for f in m['figures']:
            for v in f['files'].values():guards[v['path']]=sha(v['path'])
    mm=read(W/'CURRENT_MANUSCRIPT.json')
    for key in ['local_document','local_supplement']:
        if key in mm:guards[mm[key]]=sha(mm[key])
    dump(guardfile,guards)
    for p in W.glob('CURRENT_*.json'):shutil.copy2(p,O/'preserved_versions'/p.name)
for p,h in guards.items():assert sha(p)==h,p
met=pd.read_csv(W/'direct_interactome_ml_20261021/tables/Supervised_metrics.csv')
emb=pd.read_csv(W/'direct_interactome_ml_20261021/tables/Patient_embeddings.csv')
cc=pd.read_csv(W/'manuscript_direct_patient_results_20261021/source_data/cell_cell_all_eight_comparisons.csv.gz')
cc=cc[cc.layer.eq('corrected')]
ther=pd.read_csv(W/'therapy_mechanisms_revision_20261024/source_data/Figure_5_patient_effects.csv')
mlrows=[];cctables=[];reports=[]
def ax(fig,x,y,w,h):return fig.add_axes([x/PW,(PH-y-h)/PH,w/PW,h/PH])
def box(a,x,y,w,h,c=PURP,fill='white',lw=.7):
    a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=2.5',fc=fill,ec=c,lw=lw))
def tag(a,x,y,s,c=PURP):
    a.add_patch(Circle((x,y),5.2,fc=c,ec='none'));tx(a,x,y,s,5.5,'white',True,'center')
def cleanaxis(a):
    a.spines[['top','right']].set_visible(False);a.tick_params(labelsize=5.3,length=2,pad=2)
def white(a,x,y,w,h):a.add_patch(Rectangle((x,y),w,h,fc='white',ec='none',zorder=-10))

def gain(fig,a,n):
    # Replot frozen nested-CV estimates, rather than adding a new statistical analysis.
    space='cell_cell' if n in [1,3] else 'ligand_receptor'
    eps=['UC_vs_Control','CD_vs_Control'] if n in [1,2] else ['UC_Inflamed_vs_Noninflamed','CD_Inflamed_vs_Noninflamed']
    z=met[(met.space==space)&(met.layer=='corrected')&(met.model=='ridge_combined')].set_index('endpoint').loc[eps]
    color=TEAL if space=='cell_cell' else PURP
    panel(a,'e','Prediction beyond composition',610,color,x=324,size=7.0)
    for xx,marker,label,co in [(341,'o','Ridge',color),(384,'s','SVM',INK),(425,'D','Benchmark','#A5B7BE')]:
        a.scatter([xx],[628],s=12,marker=marker,facecolors=co if marker!='s' else 'white',edgecolors=co,linewidths=.7)
        tx(a,xx+6,628,label,5.5,MUT)
    p=ax(fig,362,639,117,30);p.axvline(.5,c=MUT,lw=.55,ls=':')
    for i,(ep,r) in enumerate(z.iterrows()):
        svm=met[(met.space==space)&(met.layer=='corrected')&(met.model=='svm_combined')&(met.endpoint==ep)]
        if svm.empty:svm=met[(met.space==space)&(met.layer=='corrected')&met.model.str.contains('svm',case=False)&(met.endpoint==ep)]
        p.plot([r.AUC_low,r.AUC_high],[i,i],c=color,lw=.7,alpha=.7)
        p.scatter(r.AUROC,i,s=17,fc=color if r.q_BH<=.05 else 'white',ec=color,zorder=4)
        p.scatter(r.baseline_AUROC,i,s=13,c='#A5B7BE',marker='D',zorder=3)
        if len(svm):p.scatter(svm.iloc[0].AUROC,i+.12,s=12,fc='white',ec=INK,marker='s',zorder=5)
        tx(a,495,644+i*15,f'{r.AUROC:.3f}',5.4,INK,ha='right')
        mlrows.append({'figure':n,'endpoint':ep,'space':space,**r.to_dict()})
    p.set(xlim=(.35,1.01),ylim=(1.6,-.6),yticks=[0,1],yticklabels=['UC','CD'],xticks=[.5,.75,1]);cleanaxis(p)
    tx(a,340,690,'Gain over clinical + composition',6.1,color,True)
    p=ax(fig,362,697,117,23);p.axvline(0,c=MUT,lw=.6,ls=':')
    for i,r in enumerate(z.itertuples()):
        p.plot([r.delta_low,r.delta_high],[i,i],c=color,lw=1.0)
        p.scatter(r.delta_AUROC,i,s=18,fc=color if r.delta_low>0 else 'white',ec=color,zorder=3)
    p.set(ylim=(1.6,-.6),yticks=[0,1],yticklabels=['UC','CD'],xlim=(-.11,.19),xticks=[-.1,0,.1]);cleanaxis(p)
    tx(a,420,731,'ΔAUROC | conditional 95% interval',5.3,MUT,ha='center')

def main_top(fig,a,n):
    if n==1:
        panel(a,'a','Diagnosis | selective redistribution of cellular relationships',53,TEAL)
        for j,(s,r,label,co) in enumerate([('Mono','Mono','Monocyte → monocyte',BLUE),('Mono','NK','Monocyte → NK',BLUE),('B','T','B → T',RED)]):
            x=23+j*162;ln(a,x,65,x+148,65,TEAL,1)
            tx(a,x+74,77,label,7,INK,True,'center')
            cell(a,x+25,102,s,TEAL,7);cell(a,x+123,102,r,TEAL,7)
            link(a,x+37,102,x+111,co,True)
            tx(a,x+74,130,'Lower in UC and CD' if co==BLUE else 'Higher in UC and CD',6.2,co,True,'center')
        tx(a,259,146,'Complete corrected BH families: UC 18/36 routes | CD 13/49 routes',6.0,TEAL,ha='center')
    elif n==2:
        panel(a,'a','Diagnosis | molecular composition of cellular relationships',53,PURP)
        for j,head in enumerate(['Glycan-associated recognition','Recruitment-associated context','Adhesion-associated contexts']):
            x=23+j*162;ln(a,x,65,x+148,65,PURP,1);tx(a,x+74,76,head,6.2,INK,True,'center')
        tx(a,97,90,'ST6GAL1–CD22 | Mono → B',6.5,RED,True,'center')
        cell(a,44,110,'Mono',PURP,7);cell(a,149,110,'B',PURP,7)
        motif(a,117,109,'glycan',RED);ln(a,128,109,140,109,PURP,.8,':')
        tx(a,84,107,'ST6GAL1',5.6,RED,True,'center');ln(a,100,109,109,109,RED,.8,'--')
        tx(a,98,135,'Glycan context around CD22',6,PURP,True,'center')
        tx(a,98,146,'Enzyme prior, not a binding assay',5.6,MUT,ha='center')
        tx(a,259,90,'CCL5–CCR3 | T/NK family → Mono',6.1,BLUE,True,'center')
        cell(a,207,110,'T/NK family',PURP,6.5);cell(a,311,110,'Mono',PURP,6.5)
        link(a,220,110,298,BLUE,dashed=True);motif(a,259,110,'ligand',BLUE)
        tx(a,259,136,'Lower scores in both diagnoses',6,BLUE,True,'center')
        tx(a,259,146,'Cell recruitment was not measured',5.6,MUT,ha='center')
        tx(a,421,91,'ICAM / integrin components',6.5,PURP,True,'center')
        cell(a,370,110,'Mono',PURP,6.5);cell(a,473,110,'Myeloid family',PURP,6.5)
        link(a,383,110,460,PURP,dashed=True);motif(a,421,110,'adhesion',PURP)
        tx(a,421,136,'Context-dependent directions',6,PURP,True,'center')
        tx(a,421,146,'Intact complexes not measured',5.6,MUT,ha='center')
    elif n==3:
        panel(a,'a','Inflammation | two distinct cellular relationships in CD',53,TEAL)
        selected=[]
        for j,(sid,label,s,r) in enumerate([('B|Mononuclear_myeloid','B → myeloid family','B','Myeloid family'),('Mononuclear_myeloid|T_NK_lymphocyte','Myeloid → T/NK family','Myeloid family','T/NK family')]):
            x=23+j*240;ln(a,x,65,x+231,65,TEAL,1)
            tx(a,x+116,77,label,7,INK,True,'center')
            cell(a,x+18,105,s,TEAL,6);cell(a,x+79,105,r,TEAL,6);link(a,x+30,105,x+67,RED,True)
            d=cc[(cc.feature_id==sid)&cc.comparison.str.contains('Inflamed')].copy()
            assert len(d)==2,(sid,cc.feature_id.unique())
            p=ax(fig,x+139,91,76,35);p.axvline(0,c=MUT,lw=.5,ls=':')
            for i,disease in enumerate(['UC','CD']):
                row=d[d.comparison.str.startswith(disease)].iloc[0];selected.append(row)
                p.plot([row.display_CI95_low,row.display_CI95_high],[i,i],c=TEAL if disease=='CD' else MUT,lw=1)
                p.scatter(row.display_effect,i,s=19,fc=TEAL if row.q_BH<=.05 else 'white',ec=TEAL if disease=='CD' else MUT,zorder=3)
            p.set(xlim=(-1.1,1.4),ylim=(1.6,-.6),yticks=[0,1],yticklabels=['UC','CD'],xticks=[-1,0,1]);cleanaxis(p)
            tx(a,x+175,139,'Effect | 95% CI',5.5,MUT,ha='center')
        pd.DataFrame(selected).to_csv(O/'source_data/Figure_3_route_effects.csv',index=False)
        tx(a,259,151,'CD 2/49 | UC 0/36 full-family BH discoveries. CD routes retain raw + corrected support.',5.8,TEAL,ha='center')
    elif n==4:
        panel(a,'a','Inflammation | innate sensing, cytokine support and recruitment',53,PURP)
        for j,head in enumerate(['UC | 3/5,246 contexts','CD | 768/7,516 contexts','CD | recruitment context']):
            x=23+j*162;ln(a,x,65,x+148,65,PURP,1);tx(a,x+74,77,head,6.7,INK,True,'center')
        tx(a,97,90,'S100 | Mono → Mono',6.8,RED,True,'center')
        for i,pair in enumerate(['S100A8–TLR4','S100A8–CD36','S100A12–CD36']):
            tx(a,97,103+i*12,pair,6.5,RED,ha='center');a.scatter([38],[103+i*12],s=8,c=RED)
        tx(a,97,142,'All three higher | both RNA layers',5.8,PURP,True,'center')
        tx(a,259,91,'IL15–IL2RB | Mono → NK',6.5,BLUE,True,'center')
        cell(a,205,110,'Mono',PURP,6);cell(a,313,110,'NK',PURP,6);link(a,216,110,302,BLUE,dashed=True)
        tx(a,259,110,'Lower score',5.8,BLUE,True,'center',bbox=dict(fc='white',ec='none',pad=1))
        tx(a,259,139,'Trans-presentation machinery',5.6,MUT,ha='center');tx(a,259,147,'required but not demonstrated',5.6,MUT,ha='center')
        tx(a,421,91,'HMGB1–CXCR4 | Mono → T',6.4,RED,True,'center')
        cell(a,367,110,'Mono',PURP,6);cell(a,475,110,'T',PURP,6);link(a,379,110,463,RED,dashed=True)
        box(a,402,103,38,13,LINE,PALE,.6);tx(a,421,109.5,'CXCL12',5.7,MUT,True,'center')
        tx(a,421,137,'Higher score | recruitment prior',5.7,RED,True,'center')
        tx(a,421,147,'CXCL12 dependence unmeasured',5.5,MUT,ha='center')
    elif n==5:
        panel(a,'b','Biologic exposure | distinct molecular themes and cell contexts',155,PURP)
        vals=[('Anti-TNF','Recruitment', [('HMGB1–CXCR4','T → T',RED),('HMGB1–CXCR4','Mono → T',RED)]),('Vedolizumab','Regulation / protein handling',[('TGFB1–TGFBR1','T → T',BLUE),('A2M–LRP1','T → Mono',BLUE)]),('Ustekinumab','Adhesion / recognition',[('ICAM3–ITGAL','T → T',RED),('CD52–SIGLEC10','T → Mono',RED)]),('Pooled exposure','Recruitment / regulation',[('HMGB1–CXCR4','T → T',RED),('HMGB1–CXCR4','B → T',RED)])]
        for j,(drug,theme,rows) in enumerate(vals):
            x=23+j*121;ln(a,x,167,x+110,167,PURP,1);tx(a,x+55,177,drug,6.8,INK,True,'center')
            tx(a,x+55,188,theme,5.6,PURP,True,'center')
            for k,(pair,ctx,col) in enumerate(rows):
                yy=201+k*24
                tx(a,x+55,yy,pair,6.3,col,True,'center');tx(a,x+55,yy+10,ctx,6,MUT,ha='center')
                ln(a,x+12,yy+10,x+25,yy+10,col,.8);ln(a,x+85,yy+10,x+98,yy+10,col,.8)
        tx(a,259,246,'Exact contexts match patient distributions below and receiver follow-up in Figure 6',5.5,MUT,ha='center')
    else:
        panel(a,'a','Receiver associations | distinguish evidence by model and context',48,PURP)
        for j,(drug,body,status) in enumerate([
            ('Anti-TNF','HIF1A footprint\nOne TF resource','Primary + secondary'),
            ('Vedolizumab','Inverse SMAD3\nOriginal primary not supported','Secondary only'),
            ('Ustekinumab','46 receiver-gene differences\nSeparate clinical contrasts','No paired TF coupling'),
            ('Pooled exposure','FOXO3 / FOXO4 / TXNIP\nGADD45A: primary only','Selected links in both models')]):
            x=23+j*121;ln(a,x,61,x+110,61,PURP,1);tx(a,x,73,drug,7.3,INK,True)
            tx(a,x,94,body,5.9,INK);tx(a,x,117,status,5.6,PURP if j!=1 else MUT,True)

def supplement_top(fig,a,n):
    color=TEAL if n in [2,3,6,9,11] else INK if n==1 else PURP
    tx(a,23,23,f'Figure S{n}',12,color,True)
    if n==1:
        panel(a,'a','Circulating immunity | cohort and separate interaction spaces',48,INK)
        tx(a,23,66,'634,360 transcriptomes',9,INK,True)
        tx(a,23,79,'244 participants | 87 UC · 127 CD · 30 controls',6.5,MUT)
        tx(a,300,66,'Cell–cell',7.1,TEAL,True);tx(a,409,66,'Ligand–receptor',7.1,PURP,True)
        tx(a,300,79,'Population routes',5.9,MUT);tx(a,409,79,'Molecular contexts',5.9,MUT)
    elif n==2:
        panel(a,'a','Complete cellular space | all 294 eligible clinical tests',49,TEAL)
        tx(a,39,69,'49 routes across eight comparisons | original full-family BH and untested entries retained',6.3,MUT)
    elif n==3:
        panel(a,'a','Cellular receiver regulation | one overlapping RNA-processing theme',49,TEAL)
        box(a,23,66,115,32,TEAL,PALE);tx(a,80,77,'Pooled Mono → T',7,TEAL,True,'center');tx(a,80,90,'Native cellular score',6,MUT,ha='center')
        ln(a,138,82,183,82,TEAL,1);box(a,183,66,104,32,TEAL,PALE)
        tx(a,235,77,'MYC footprint',7,TEAL,True,'center');tx(a,235,90,'ρ −0.375 | q 0.00414',6,INK,ha='center')
        ln(a,287,82,320,82,MUT,.9,'--');tx(a,414,75,'Five receiver genes',7,TEAL,True,'center')
        tx(a,414,88,'Four overlapping pathway terms',6.2,INK,ha='center')
        tx(a,259,110,'Solid: score association | Dashed: curated prior | gene associations shown separately below',5.6,MUT,ha='center')
    elif n==4:
        panel(a,'a','Molecular receiver readouts | three distinct evidence classes',49,PURP)
        for j,(head,body) in enumerate([('11 TF associations','HMGB1–CXCR4 / T cells'),('5 target programs','Ligand-derived prior sets'),('10 gene associations','HLA-DRA–CD53 / B → NK')]):
            x=23+j*162;ln(a,x,63,x+148,63,PURP,1);tx(a,x+74,76,head,7,PURP,True,'center');tx(a,x+74,89,body,6,INK,ha='center')
        tx(a,259,105,'These readouts do not establish a ligand–receptor–TF–gene causal chain',5.8,MUT,ha='center')
        for xx,label,fill in [(347,'Raw','white'),(384,'Corrected',PURP)]:
            a.scatter([xx],[117],s=11,fc=fill,ec=PURP,lw=.7);tx(a,xx+5,117,label,5.5,MUT)
        tx(a,433,117,'Lines join estimates',5.5,MUT)
    elif n==5:
        panel(a,'a','Molecular themes | exact contexts across eight clinical comparisons',49,PURP)
        themes=[('Glycan','#9CA66E'),('Recruitment',PURP),('Adhesion','#487E9C'),('Innate / damage',RED),('Cytokine','#CD9C48'),('Protein state','#648B83')]
        for j,(lab,col) in enumerate(themes):
            x=23+j*80;ln(a,x,65,x+72,65,col,2);tx(a,x+36,77,lab,6,col,True,'center')
        tx(a,259,92,'Themes organize measured contexts. They are not new enrichment tests.',5.9,MUT,ha='center')
    elif n in [6,7]:
        space='cell_cell' if n==6 else 'ligand_receptor';features='16 routes' if n==6 else '512 contexts'
        panel(a,'a','Patient structure | cluster membership across RNA layers',49,color)
        z=emb[emb.space==space].pivot(index='sample_id',columns='layer',values='cluster')
        tab=pd.crosstab(z.raw,z.corrected);tab.to_csv(O/f'source_data/Figure_S{n}_cluster_membership.csv')
        assert tab.to_numpy().sum()==244
        tx(a,23,70,f'{features} | 244 participants',7,color,True)
        counts=tab.sum(axis=0);tx(a,23,86,'Corrected: '+' · '.join(f'C{k} n={v}' for k,v in counts.items()),6.2,INK)
        tx(a,23,101,'Raw–corrected ARI '+('0.317' if n==6 else '0.301'),7,color,True)
        tx(a,23,116,'Cluster numbers are arbitrary within each fit',5.8,MUT)
        x0,y0,cw,ch=362,76,33,20
        tx(a,413,64,'Corrected cluster',6,INK,True,'center')
        for j,col in enumerate(tab.columns):tx(a,x0+j*cw+cw/2,73,f'C{col}',5.5,MUT,ha='center')
        for i,row in enumerate(tab.index):
            tx(a,x0-7,y0+i*ch+ch/2,f'Raw C{row}',5.7,MUT,ha='right')
            for j,col in enumerate(tab.columns):
                val=int(tab.loc[row,col]);a.add_patch(Rectangle((x0+j*cw,y0+i*ch),cw-1,ch-1,fc=color,alpha=.10+.7*val/tab.to_numpy().max(),ec='white',lw=.4))
                tx(a,x0+j*cw+cw/2,y0+i*ch+ch/2,str(val),6.5,'white' if val>tab.to_numpy().max()*.6 else INK,True,'center')
    elif n==8:
        panel(a,'a','Therapy overlap | shared contexts, not independent replication',49,PURP)
        tx(a,23,70,'470',13,PURP,True);tx(a,65,70,'distinct discovered contexts',6.5,INK)
        raw=pd.read_csv(W/'therapy_mechanisms_revision_20261024/source_data/Complete_direct_contexts.csv.gz');sel=[]
        for j,(comp,title,fid,label,ctx) in enumerate([('AntiTNF','Anti-TNF + pooled','T|T|HMGB1|CXCR4','HMGB1–CXCR4','T → T'),('Vedolizumab','Vedolizumab + pooled','T|Monocyte|A2M|LRP1','A2M–LRP1','T → Mono'),('Ustekinumab','Ustekinumab + pooled','B|T|CD58|CD2','CD58–CD2','B → T')]):
            z=raw[raw.feature_id.eq(fid)&(raw.comparison.str.startswith(comp)|raw.comparison.str.startswith('Pooled'))]
            assert len(z)==2 and (z.q_BH<=.05).all() and z.display_effect.apply(np.sign).nunique()==1
            sel.append(z);x=23+j*162;ln(a,x,81,x+148,81,PURP,.8)
            tx(a,x+74,90,title,6,INK,True,'center');tx(a,x+74,102,label,6.5,PURP,True,'center');tx(a,x+74,113,ctx,6,MUT,ha='center')
        pd.concat(sel).to_csv(O/'source_data/Figure_S8_shared_context_examples.csv',index=False)
        tx(a,259,128,'Illustrated shared contexts | complete overlap below | pooled tests reuse participants',5.8,MUT,ha='center')
    elif n==9:
        panel(a,'a','Targeted cellular panel | full-family BH remains primary',49,TEAL)
        tx(a,23,72,'12 fixed routes',8,TEAL,True);tx(a,192,72,'11/11 primary findings retained',7.5,TEAL,True);tx(a,423,72,'0 added',8,TEAL,True)
        tx(a,259,90,'Same eligible tests and original p values. The narrower family remains secondary.',6.1,MUT,ha='center')
    elif n==10:
        panel(a,'a','Targeted molecular panel | eligibility and original support',49,PURP)
        tx(a,23,71,'33/34 primary findings retained',8,PURP,True);tx(a,341,71,'0 added discoveries',8,PURP,True)
        tx(a,23,89,'IL1B–IL1RAP | Mono → B | CD inflammation',6.2,INK,True)
        tx(a,23,104,'Primary q 0.0254 → secondary q 0.0816. Original primary significance is retained.',6,MUT)
    else:
        panel(a,'a','Biologic exposure | cellular remodeling concentrated in ustekinumab',49,TEAL,size=7.0)
        for j,(drug,val,sub) in enumerate([('Anti-TNF','0/36',''),('Vedolizumab','0/16',''),('Ustekinumab','13/36','11 in both RNA layers'),('Pooled','0/36','')]):
            x=23+j*121;ln(a,x,63,x+110,63,TEAL if j==2 else LINE,1)
            tx(a,x+55,74,drug,6.5,INK,True,'center');tx(a,x+55,89,val,11,TEAL if j==2 else MUT,True,'center');tx(a,x+55,103,sub,5.4,TEAL,ha='center')

def render_umap(fig,a):
    R=W/'manuscript_supplement_tables_scvi_20261024';d=pd.read_csv(R/'source_data/SCVI_Harmony_Analysis_Cohort_UMAP.csv.gz')
    pal=pd.read_csv(R/'source_data/UMAP_population_palette.csv').set_index('cell_type');counts=d.cell_type.value_counts()
    assert len(d)==634360 and d.cell_key.is_unique
    panel(a,'b','SCVI–Harmony | analysis populations',102,INK)
    p=ax(fig,40,116,296,171)
    for ct in counts.index:
        z=d[d.cell_type==ct];p.scatter(z.UMAP1,z.UMAP2,s=.10,alpha=.62,linewidths=0,c=pal.loc[ct,'color'],rasterized=True)
    p.set_aspect('equal',adjustable='box');p.set_xticks([]);p.set_yticks([]);p.set_xlabel('UMAP 1',fontsize=6);p.set_ylabel('UMAP 2',fontsize=6);p.margins(.025);cleanaxis(p)
    tx(a,351,120,'Annotation',6.5,INK,True);tx(a,495,120,'Cells',6.5,INK,True,'right')
    for j,ct in enumerate(counts.index):
        yy=134+j*12;a.scatter([351],[yy],s=12,c=pal.loc[ct,'color']);tx(a,359,yy,pal.loc[ct,'display_label'],6.1);tx(a,495,yy,f'{counts[ct]:,}',6.1,MUT,ha='right')
    tx(a,259,303,'Descriptive cell embedding | annotations and patient-level clinical models unchanged',6.0,MUT,ha='center')

def replace_rects(n):
    rr=[(0,39,PW,154)] if n<=4 else [(0,148,PW,249)] if n==5 else [(0,34,PW,128)]
    if n<=4:rr.append((322,600 if n!=4 else 594,PW,PH))
    if n==6:rr.extend([(22,180,171,264),(184,180,333,264),(346,180,497,255)])
    return [fitz.Rect(r) for r in rr]

def f6_score_diagrams(a):
    for x,pair,ctx,tf,secondary in [(23,'HMGB1–CXCR4','T → T','HIF1A',False),(185,'TGFB1–TGFBR1','T → T','SMAD3',True)]:
        co=BLUE if secondary else RED
        box(a,x+5,184,137,24,PURP,PALE);tx(a,x+73.5,192,pair,7,co,True,'center');tx(a,x+73.5,201,ctx+' molecular score',5.8,MUT,ha='center')
        ln(a,x+73.5,208,x+73.5,221,PURP,1)
        a.add_patch(Ellipse((x+73.5,233),101,24,fc='#F7F3FA',ec=PURP,lw=.8));tx(a,x+73.5,229,tf,7.2,PURP,True,'center');tx(a,x+73.5,239,'T-cell TF footprint',5.8,MUT,ha='center')
        tx(a,x+73.5,252,'Secondary model' if secondary else 'Primary model | one TF resource',5.8,MUT,ha='center')
    box(a,351,184,141,26,LINE,PALE);tx(a,421,192,'ICAM3–ITGAL | T → T',6.5,RED,True,'center');tx(a,421,202,'CD52–SIGLEC10 | T → Mono',6.2,RED,True,'center')
    tx(a,421,224,'Separate receiver-gene differences',6.5,INK,True,'center');tx(a,421,240,'8 displayed / 46 paired-BH genes',6.2,PURP,True,'center')

NOTES={
'Figure_1':'Three explicit diagnostic cellular routes replace the generic overview. Nested-CV benchmark gains now have graphical confidence intervals.',
'Figure_2':'The glycan illustration distinguishes ST6GAL1 enzyme context around B-cell CD22 from a ligand-binding claim. Recruitment and adhesion remain separate. Prediction gains now use interval plots.',
'Figure_3':'A matched UC/CD effect-and-interval strip accompanies each of the two separate cellular relationships. Full-family inference and all patient plots remain unchanged.',
'Figure_4':'All three UC S100 contexts are named. IL15 machinery and the unmeasured CXCL12 requirement are explicit. Prediction gains are plotted with intervals.',
'Figure_5':'Every therapy illustration now carries both exact molecular identities and sender–receiver populations, matching the patient plots and Figure 6.',
'Figure_6':'Measured score–TF associations are drawn as separate boxes connected by undirected lines. Anti-TNF one-resource support, secondary-only vedolizumab support and separate ustekinumab gene contrasts are explicit. The original 28-value numeric support matrix is retained.',
'Figure_S1':'The current all-cell SCVI–Harmony UMAP is given more area with all thirteen annotation counts. No embedding was refitted.',
'Figure_S2':'A compact header gives more space to the complete cellular comparison matrix, with diagnosis, inflammation and exposure groups marked.',
'Figure_S3':'The pooled cellular MYC association and overlapping RNA-processing theme are foregrounded. Measured associations and prior-based links remain distinct.',
'Figure_S4':'The three native molecular evidence classes are separated in a compact overview and larger quantitative panels.',
'Figure_S5':'Theme keys are compressed and eight comparisons are grouped by diagnosis, inflammation and biologic exposure. All 36 exact contexts remain.',
'Figure_S6':'Actual raw-to-corrected patient cluster counts are added. All 244 patients, original prediction controls and clinical BH results are retained.',
'Figure_S7':'Actual raw-to-corrected membership counts show the change from two raw clusters to three corrected clusters. Molecular prediction remains separate from cluster interpretation.',
'Figure_S8':'Three exact shared molecular contexts connect the complete overlap plot to biological examples. Their original BH support and effect directions were verified in both individual and pooled strata. Shared participants and the descriptive meaning of overlap remain explicit.',
'Figure_S9':'Repeated yield summaries are compacted, enlarging the route matrix and primary-versus-secondary q comparison. No extra discovery is introduced.',
'Figure_S10':'The IL1B–IL1RAP example is foregrounded to show why narrower BH can lose secondary support while original primary support remains. Eligibility and complete q comparison remain.',
'Figure_S11':'The ustekinumab cellular discovery count and paired-layer support receive a compact highlight, enlarging the route heatmap. The pooled native RNA-processing analysis remains separate.'}

SELECT=set(os.getenv('ONLY_FIGURES','').split(','))-{''}
for supp,manifest,folder in [(False,MF,'main_figures'),(True,SF,'supplementary_figures')]:
 for item in manifest['figures']:
    n=item['figure'];stem=f'Figure_{"S" if supp else ""}{n}';source=Path(item['files']['pdf']['path'])
    if SELECT and stem not in SELECT:continue
    src=fitz.open(source);pg=src[0];out=fitz.open();p=out.new_page(width=PW,height=PH)
    fig,a=canvas();segments=[]
    if not supp:
        # Full page is retained, then changed regions covered by opaque vector overlays.
        p.show_pdf_page(p.rect,src,0)
        for r in replace_rects(n):white(a,r.x0,r.y0,r.width,r.height)
        main_top(fig,a,n)
        if n<=4:gain(fig,a,n)
        if n==6:f6_score_diagrams(a)
    else:
        oldcut={1:294,2:125,3:130,4:137,5:118,6:130,7:130,8:130,9:128,10:130,11:150}[n]
        newcut={1:316,2:88,3:121,4:125,5:104,6:130,7:130,8:137,9:106,10:116,11:114}[n]
        # Stretch only the plot canvas. Axis/data coordinates remain in the same affine mapping.
        source_rect=fitz.Rect(0,oldcut,PW,PH);dest_rect=fitz.Rect(0,newcut,PW,PH)
        p.show_pdf_page(dest_rect,src,0,clip=source_rect,keep_proportion=False)
        segments.append({'source':list(source_rect),'destination':list(dest_rect)})
        supplement_top(fig,a,n)
        if n==1:render_umap(fig,a)
        if n in [2,5]:
            # Place aligned group headers just above the matrix using existing axis positions.
            top=141 if n==2 else 136
            mapped=newcut+(top-oldcut)*(PH-newcut)/(PH-oldcut)
            if n==2:white(a,184,mapped-19,314,19)
            xx=[(190,259,'Diagnosis'),(262,331,'Inflammation'),(334,478,'Biologic exposure')] if n==2 else [(279,326,'Diagnosis'),(327,373,'Inflammation'),(374,469,'Biologic exposure')]
            for x0,x1,lab in xx:ln(a,x0,mapped,x1,mapped,PURP if n==5 else TEAL,.7);tx(a,(x0+x1)/2,mapped-5,lab,5.4,MUT,ha='center')
    fig.canvas.draw();ren=fig.canvas.get_renderer();bad=[]
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text():continue
        bb=t.get_window_extent(ren)
        if bb.x0<-.5 or bb.y0<-.5 or bb.x1>fig.bbox.width+.5 or bb.y1>fig.bbox.height+.5:bad.append(t.get_text())
    assert not bad,(stem,bad)
    over=O/'qa'/f'{stem}_overlay.pdf';fig.savefig(over,transparent=True,dpi=400);plt.close(fig)
    p.show_pdf_page(p.rect,fitz.open(over),0)
    dest=O/folder/(stem+'.pdf');out.save(dest,garbage=4,deflate=True)
    p.get_pixmap(dpi=300,alpha=False).save(dest.with_suffix('.png'))
    p.get_pixmap(dpi=170,alpha=False).save(O/'preview'/(stem+'.png'))
    dest.with_suffix('.svg').write_text(p.get_svg_image(text_as_path=False),encoding='utf-8')
    reports.append({'figure':stem,'source':str(source),'source_sha256':sha(source),'output':str(dest),'output_sha256':sha(dest),'title':item['title'],'revision':NOTES[stem],'affine_plot_regions':segments,'text_bounds_check':True})
    print(stem+' completed',flush=True)
if SELECT:
    old=read(O/'Preview_verification.json');reports=[r for r in old['figures'] if r['figure'] not in SELECT]+reports
    reports.sort(key=lambda r:(r['figure'].startswith('Figure_S'),int(re.sub(r'\D','',r['figure']))))
if mlrows:pd.DataFrame(mlrows).to_csv(O/'source_data/Displayed_nested_CV_estimates.csv',index=False)
for folder,count,pref,name in [('main_figures',6,'','Six_main_figures_preview.pdf'),('supplementary_figures',11,'S','Eleven_supplementary_figures_preview.pdf')]:
    doc=fitz.open()
    for n in range(1,count+1):doc.insert_pdf(fitz.open(O/folder/f'Figure_{pref}{n}.pdf'))
    doc.save(O/name,garbage=4,deflate=True)
for m,supp,name in [(MF,False,'Six_main_figure_legends_preview.txt'),(SF,True,'Eleven_supplementary_figure_legends_preview.txt')]:
    text=Path(m['active_legends']).read_text(encoding='utf-8')
    for r in reports:
        if r['figure'].startswith('Figure_S')!=supp:continue
        key=r['figure'].replace('_',' ');n=int(re.sub(r'\D','',r['figure']))
        letter='b' if not supp and n==5 else 'a'
        extra=' Full-family BH remains primary. No p values or q values were recomputed.'
        if not supp and n==3:extra+=' Matched UC and CD standardized effect estimates and their original pointwise HC3 95% confidence intervals are shown for each route. Filled markers indicate original corrected full-family BH support. The plot does not test a disease-by-inflammation interaction.'
        if supp and n in [6,7]:extra+=' The membership matrix cross-tabulates all 244 patients between separately fitted raw and corrected clusters. Numbers are patient counts. Cluster labels are arbitrary and neither the diagonal nor a shared cluster number establishes matched biological endotypes. No clustering or model selection was rerun.'
        if supp and n==8:extra+=' The three illustrative contexts are T-to-T HMGB1–CXCR4 in anti-TNF and pooled exposure, T-to-monocyte A2M–LRP1 in vedolizumab and pooled exposure, and B-to-T CD58–CD2 in ustekinumab and pooled exposure. All retain original corrected full-family BH and matching directions in the two indicated strata. Selection is descriptive and does not establish drug specificity or independent replication.'
        if supp and n==3:extra+=' The MYC footprint association is with the native pooled monocyte-to-T score, with corrected adjusted rank correlation -0.375 and original q=0.00414. The dashed link denotes curated prior membership, not a fitted MYC-to-gene effect. Gene-score associations and the overlapping pathway memberships remain separate evidence.'
        pattern=r'('+re.escape(key)+r' [^\n]+\n\n[\s\S]*?\n?)' if letter!='a' else None
        start=text.index(key+' ');end=text.find('\nFigure ',start+1);end=len(text) if end<0 else end
        chunk=text[start:end]
        chunk,ct=re.subn(r'(?m)^'+letter+r', [\s\S]*?(?=\n\n)',letter+', '+r['revision']+extra,chunk,count=1)
        assert ct==1,(key,letter)
        if not supp and n<=4:
            chunk+='\nPrediction preview: circles show saved corrected ridge estimates, squares SVM estimates and diamonds the clinical/composition benchmark. The lower plot shows the saved ridge ΔAUROC and conditional 95% intervals. Filled gain markers indicate intervals entirely above zero, not a new BH test. Intervals condition on fitted predictions and do not include model-refitting uncertainty.\n'
        text=text[:start]+chunk+text[end:]
    text='PREVIEW ONLY. Canonical assets unchanged. Full-family BH primary. Simpler downstream models secondary. No inference rerun.\n\n'+text
    (O/'legends'/name).write_text(text,encoding='utf-8')
sections=[]
for supp,head in [(False,'Six main figures'),(True,'Eleven supplementary figures')]:
    items=[]
    for r in reports:
        if r['figure'].startswith('Figure_S')!=supp:continue
        stem=r['figure'];folder='supplementary_figures' if supp else 'main_figures'
        items.append(f'<article id="{stem}"><h3>{stem.replace("_"," ")} · {html.escape(r["title"])}</h3><p>{html.escape(r["revision"])}</p><p><a href="{folder}/{stem}.pdf">Vector PDF</a> · <a href="{folder}/{stem}.svg">SVG</a> · <a href="{folder}/{stem}.png">Full-resolution PNG</a></p><img src="preview/{stem}.png" alt="{stem}"></article>')
    sections.append('<h2>'+head+'</h2>'+''.join(items))
(O/'Figure_gallery.html').write_text('<!doctype html><html><head><meta charset="utf-8"><title>Systems mechanisms figure previews</title><style>body{font:16px Arial;color:#203640;max-width:1100px;margin:35px auto;background:#f1f5f6}article{background:white;padding:24px;margin:30px 0;border-top:3px solid #76509e}img{width:100%;height:auto}p{line-height:1.5}a{color:#087f85}</style></head><body><h1>Systems immunology and IBD mechanisms</h1><p>Preview only. Canonical manuscript and figures preserved. Cell–cell and ligand–receptor spaces remain separate. Full-family BH is primary. Simpler downstream models remain secondary.</p><p><a href="Six_main_figures_preview.pdf">Main figure booklet</a> · <a href="Eleven_supplementary_figures_preview.pdf">Supplementary booklet</a></p>'+''.join(sections)+'</body></html>',encoding='utf-8')
(O/'Revision_notes.txt').write_text('\n\n'.join(k+'\n'+v for k,v in NOTES.items()),encoding='utf-8')
for p,h in guards.items():assert sha(p)==h,p
dump(O/'Preview_verification.json',{'created':datetime.now().astimezone().isoformat(),'preview_only':True,'canonical_hashes_unchanged':True,'analyses_rerun':False,'full_family_BH_primary':True,'simpler_model_secondary':True,'dimensions_mm':[183,260],'figures':reports,'visual_review_complete':False})
shutil.copy2(__file__,O/'scripts'/Path(__file__).name)
# Review sheets, retaining individual full-resolution outputs.
font=ImageFont.truetype('C:/Windows/Fonts/arial.ttf',21)
for pref,count in [('',6),('S',11)]:
    for start in range(1,count+1,3):
        last=min(count,start+2);im=Image.new('RGB',(690*(last-start+1),1030),'#eaf0f2');dr=ImageDraw.Draw(im)
        for j,n in enumerate(range(start,last+1)):
            pic=Image.open(O/'preview'/f'Figure_{pref}{n}.png');pic.thumbnail((670,980));im.paste(pic,(j*690+10,40));dr.text((j*690+10,8),f'Figure {pref}{n}',font=font,fill=INK)
        im.save(O/'qa'/f'Review_{pref or "Main"}_{start}_{last}.jpg',quality=96)
print('All preview files generated. Baseline hashes unchanged.',flush=True)
