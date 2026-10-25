from pathlib import Path
import sys, json, hashlib, re
from collections import Counter
from datetime import datetime
sys.path.append(r'C:\Users\johng\AppData\Local\Temp\codex_interactome_graphics_20261024')
import pymupdf as fitz
import numpy as np
import pandas as pd
W=Path(__file__).resolve().parent;O=W/'systems_mechanisms_figure_previews_20261024'
read=lambda p:json.loads(Path(p).read_text(encoding='utf-8-sig'))
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
v=read(O/'Preview_verification.json');guards=read(O/'validation/Baseline_hashes.json')
assert len(v['figures'])==17
for path,h in guards.items():assert sha(path)==h,path
PW,PH=183*72/25.4,260*72/25.4
rows=[]
for r in v['figures']:
    stem=r['figure'];n=int(re.sub(r'\D','',stem));supp=stem.startswith('Figure_S');source=fitz.open(r['source']);out=fitz.open(r['output']);p=out[0]
    assert len(out)==1 and abs(p.rect.width-PW)<.01 and abs(p.rect.height-PH)<.01
    if not supp:
        masks=[(0,39,PW,154)] if n<=4 else [(0,148,PW,249)] if n==5 else [(0,34,PW,128)]
        if n<=4:masks.append((322,600 if n!=4 else 594,PW,PH))
        if n==6:masks.extend([(22,180,171,264),(184,180,333,264),(346,180,497,255)])
        m=np.zeros((int(np.ceil(PH*2)),int(np.ceil(PW*2))),bool)
        for x0,y0,x1,y1 in masks:m[max(0,int(y0*2)-3):int(y1*2)+4,max(0,int(x0*2)-3):int(x1*2)+4]=True
        a=source[0].get_pixmap(matrix=fitz.Matrix(2,2),alpha=False);b=p.get_pixmap(matrix=fitz.Matrix(2,2),alpha=False)
        aa=np.frombuffer(a.samples,np.uint8).reshape(a.height,a.width,3);bb=np.frombuffer(b.samples,np.uint8).reshape(b.height,b.width,3)
        assert aa.shape==bb.shape,(stem,aa.shape,bb.shape)
        d=np.abs(aa.astype(int)-bb.astype(int)).max(2)
        unexpected=((d>4)&~m)
        assert unexpected.sum()==0,(stem,int(unexpected.sum()),int(d[~m].max()))
        unchanged='All pixels outside explicit revised regions verified'
    else:
        cut=r['affine_plot_regions'][0]['source'][1]
        orig=Counter(w[4] for w in source[0].get_text('words') if w[1]>=cut and re.search(r'\d',w[4]))
        dest=Counter(w[4] for w in p.get_text('words') if re.search(r'\d',w[4]))
        assert not orig-dest,(stem,orig-dest)
        unchanged='All original numeric text in preserved quantitative panels verified'
    files={}
    for ext in ['pdf','svg','png']:
        path=Path(r['output']).with_suffix('.'+ext);assert path.exists() and path.stat().st_size>1000
        files[ext]={'path':str(path),'sha256':sha(path),'bytes':path.stat().st_size}
    rows.append({'figure':stem,'data_check':unchanged,'files':files})
for name,k in [('Six_main_figures_preview.pdf',6),('Eleven_supplementary_figures_preview.pdf',11)]:assert len(fitz.open(O/name))==k
# Verify additional panels exactly reproduce saved estimates and patient assignments.
met=pd.read_csv(W/'direct_interactome_ml_20261021/tables/Supervised_metrics.csv')
ml=pd.read_csv(O/'source_data/Displayed_nested_CV_estimates.csv');assert len(ml)==8
for r in ml.itertuples():
    orig=met[(met.endpoint==r.endpoint)&(met.space==r.space)&(met.layer=='corrected')&(met.model=='ridge_combined')].iloc[0]
    for col in ['AUROC','AUC_low','AUC_high','delta_AUROC','delta_low','delta_high','q_BH']:assert np.isclose(getattr(r,col),orig[col],rtol=1e-12,atol=1e-12)
emb=pd.read_csv(W/'direct_interactome_ml_20261021/tables/Patient_embeddings.csv')
for n,sp in [(6,'cell_cell'),(7,'ligand_receptor')]:
    z=emb[emb.space==sp].pivot(index='sample_id',columns='layer',values='cluster');expected=pd.crosstab(z.raw,z.corrected)
    observed=pd.read_csv(O/f'source_data/Figure_S{n}_cluster_membership.csv',index_col=0)
    assert np.array_equal(expected.to_numpy(),observed.to_numpy()) and observed.to_numpy().sum()==244
sr=pd.read_csv(O/'source_data/Figure_S8_shared_context_examples.csv');assert len(sr)==6 and (sr.q_BH<=.05).all()
for fid,g in sr.groupby('feature_id'):assert g.display_effect.apply(np.sign).nunique()==1
cc=pd.read_csv(O/'source_data/Figure_3_route_effects.csv');assert len(cc)==4 and cc.layer.eq('corrected').all() and (cc.q_BH<=.05).sum()==2
v.update(data_validation_complete=True,baseline_hashes_unchanged=True,verification_details=rows,visual_review_complete=False)
(O/'Preview_verification.json').write_text(json.dumps(v,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps({'figures':17,'baseline_files_unchanged':len(guards),'data_checks':'passed','new_graphs_use_saved_results':True,'visual_review':'pending final check'},indent=2))
