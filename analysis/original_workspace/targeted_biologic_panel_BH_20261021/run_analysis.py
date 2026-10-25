from pathlib import Path
import hashlib,json,shutil,datetime,html
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R=Path(__file__).resolve().parent;W=R.parent
S=W/'manuscript_direct_patient_results_20261021/source_data'
RUNS=['UC_vs_Control','CD_vs_Control','UC_Inflamed_vs_Noninflamed','CD_Inflamed_vs_Noninflamed','AntiTNF_Nonresponder_vs_Responder','Vedolizumab_Nonresponder_vs_Responder','Ustekinumab_Responder_vs_Nonresponder','Pooled_Biologic_Nonresponder_vs_Responder']
LABELS=['UC diagnosis','CD diagnosis','UC inflammation','CD inflammation','Anti-TNF proxy','Vedolizumab proxy','Ustekinumab proxy','Pooled biologic proxy']
SHORT=dict(zip(RUNS,LABELS))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
checks=[]
def check(name,ok):
    checks.append(dict(check=name,passed=bool(ok)))
    assert ok,name
def bh_manual(x):
    p=np.asarray(x,float);o=np.argsort(p);q=np.empty(len(p))
    q[o]=np.clip(np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1],0,1)
    return q
def save(d,p):d.to_csv(p,index=False,float_format='%.17g')

for name in ['inputs','cell_cell','ligand_receptor','tables','figures','validation']:(R/name).mkdir(exist_ok=True)
freeze=json.loads((R/'frozen_panel/Freeze_manifest.json').read_text())
for item in freeze['files']:check('frozen '+item['path'],sha(R/item['path'])==item['sha256'])
baseline=[S/'cell_cell_all_eight_comparisons.csv.gz',S/'ligand_receptor_all_eight_comparisons.csv.gz',S/'All_eight_summary.csv',S/'Clinical_comparison_registry.csv']
for folder in ['manuscript_cohesive_main_figures_20261021','cohesive_biology_ml_main_figures_20261021']:
    baseline += [p for p in (W/folder).rglob('*') if p.is_file() and p.suffix.lower() in ['.docx','.png','.pdf','.svg','.txt','.json']]
manifest=[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in baseline]
(R/'validation/Baseline_hashes_before.json').write_text(json.dumps(manifest,indent=2))
for p in baseline[:4]:shutil.copy2(p,R/'inputs'/p.name)
ccpanel=pd.read_csv(R/'frozen_panel/Cell_cell_routes.csv')
lrpanel=pd.read_csv(R/'frozen_panel/Ligand_receptor_candidates.csv')
ccset=set(zip(ccpanel.sender,ccpanel.receiver));lrset=set(zip(lrpanel.ligand,lrpanel.receptor))
summaries=[];allout={};coverages=[]
for space,panel,cols,allowed in [('cell_cell',ccpanel,['sender','receiver'],ccset),('ligand_receptor',lrpanel,['ligand','receptor'],lrset)]:
    d=pd.read_csv(R/'inputs'/f'{space}_all_eight_comparisons.csv.gz')
    check(space+' unique tests',not d.duplicated(['comparison','layer','feature_id']).any())
    check(space+' comparison coverage',set(d.comparison)==set(RUNS))
    check(space+' layer coverage',set(d.layer)=={'raw','corrected'})
    check(space+' finite valid p',np.isfinite(d.p).all() and d.p.between(0,1).all())
    check(space+' constant tests retained',d.loc[d.constant_score,'p'].eq(1).all())
    d['selected_biologic_panel']=[tuple(v) in allowed for v in d[cols].to_numpy()]
    d['q_BH_full']=d.q_BH
    for (comparison,layer),g in d.groupby(['comparison','layer']):
        q=false_discovery_control(g.p.to_numpy(),method='bh')
        check(f'{space}/{comparison}/{layer} reproduce full BH',np.allclose(q,g.q_BH,rtol=1e-9,atol=1e-13))
        check(f'{space}/{comparison}/{layer} family size',g.family_size.eq(len(g)).all())
        check(f'{space}/{comparison}/{layer} baseline significance',np.array_equal(g.q_BH.le(.05),g.BH_significant))
    t=d[d.selected_biologic_panel].copy()
    t['q_BH_targeted']=np.nan;t['targeted_family_size']=0
    for (comparison,layer),g in t.groupby(['comparison','layer']):
        q=false_discovery_control(g.p.to_numpy(),method='bh')
        check(f'{space}/{comparison}/{layer} independent targeted BH',np.allclose(q,bh_manual(g.p),rtol=1e-13,atol=1e-15))
        t.loc[g.index,'q_BH_targeted']=q;t.loc[g.index,'targeted_family_size']=len(g)
    t['targeted_BH_significant']=t.q_BH_targeted.le(.05)
    t['newly_significant']=t.targeted_BH_significant & ~t.BH_significant
    t['no_longer_significant']=~t.targeted_BH_significant & t.BH_significant
    t['significance_transition']=np.select([t.newly_significant,t.no_longer_significant,t.targeted_BH_significant],['gained','lost','retained'],default='neither')
    if space=='ligand_receptor':
        t=t.merge(lrpanel,on=['ligand','receptor'],how='left',validate='many_to_one')
    else:
        t=t.merge(ccpanel,on=['sender','receiver'],how='left',validate='many_to_one')
    idx=['comparison','feature_id']
    raw=t[t.layer.eq('raw')].set_index(idx)
    cor=t[t.layer.eq('corrected')].set_index(idx)
    check(space+' raw corrected same tests',set(raw.index)==set(cor.index))
    for lay,g in [('raw',raw),('corrected',cor)]:
        m=pd.MultiIndex.from_frame(t[idx]);t[f'{lay}_q_BH_targeted']=g.q_BH_targeted.reindex(m).to_numpy()
    t['both_layers_targeted_BH_same_direction']=t.raw_q_BH_targeted.le(.05)&t.corrected_q_BH_targeted.le(.05)&t.same_direction_raw_corrected
    # Keep influence evidence for both layers, not only the displayed layer.
    t['both_layers_loo_direction_stable']=raw.leave_one_out_direction_stable.reindex(pd.MultiIndex.from_frame(t[idx])).to_numpy() & cor.leave_one_out_direction_stable.reindex(pd.MultiIndex.from_frame(t[idx])).to_numpy()
    t['targeted_ambient_and_influence_stable']=t.both_layers_targeted_BH_same_direction & t.both_layers_loo_direction_stable
    check(space+' retained every original field',set(d.columns)-{'q_BH_full','selected_biologic_panel'} <= set(t.columns))
    original=d.set_index(['comparison','layer','feature_id']).loc[pd.MultiIndex.from_frame(t[['comparison','layer','feature_id']])]
    for c in ['p','beta','n','n_numerator','n_denominator','q_BH','native_same_direction','leave_one_out_direction_stable']:
        check(space+' unchanged '+c,np.array_equal(original[c].to_numpy(),t[c].to_numpy()))
    save(t,R/space/'All_targeted_tests.csv.gz')
    primary=t[t.layer.eq('corrected')].copy()
    save(primary,R/space/'Corrected_targeted_tests.csv')
    save(primary[primary.targeted_BH_significant].sort_values(['comparison','q_BH_targeted']),R/space/'Significant_corrected.csv')
    save(primary[primary.newly_significant].sort_values(['comparison','q_BH_targeted']),R/space/'Newly_significant_corrected.csv')
    save(primary[primary.no_longer_significant],R/space/'No_longer_significant_corrected.csv')
    save(primary[primary.targeted_ambient_and_influence_stable].sort_values(['comparison','q_BH_targeted']),R/space/'Ambient_and_influence_stable.csv')
    allout[space]=t
    for comp in RUNS:
        for layer in ['corrected','raw']:
            full=d[d.comparison.eq(comp)&d.layer.eq(layer)];g=t[t.comparison.eq(comp)&t.layer.eq(layer)]
            sig=g[g.targeted_BH_significant]
            row=dict(comparison=comp,comparison_label=SHORT[comp],space=space,layer=layer,
              full_family_tested=len(full),full_family_significant=int(full.BH_significant.sum()),panel_tested=len(g),
              panel_significant_full_BH=int(g.BH_significant.sum()),panel_significant_targeted_BH=len(sig),
              newly_significant=int(g.newly_significant.sum()),no_longer_significant=int(g.no_longer_significant.sum()),
              net_change=int(g.targeted_BH_significant.sum()-g.BH_significant.sum()),
              full_family_significant_outside_panel=int(full.loc[~full.selected_biologic_panel,'BH_significant'].sum()),
              targeted_ambient_same_direction=int(g.both_layers_targeted_BH_same_direction.sum()),
              targeted_ambient_and_influence_stable=int(g.targeted_ambient_and_influence_stable.sum()),
              targeted_native_same_direction=int(sig.native_same_direction.sum()),
              targeted_broad_annotation=int(sig.broad_residual_annotation.sum()),
              min_targeted_q=g.q_BH_targeted.min(),n_patients_min=int(g.n.min()) if len(g) else None,n_patients_max=int(g.n.max()) if len(g) else None)
            if space=='ligand_receptor':
                row.update(panel_unique_LR_tested=len(g[['ligand','receptor']].drop_duplicates()),targeted_unique_LR_significant=len(sig[['ligand','receptor']].drop_duplicates()))
            summaries.append(row)
        for candidate in panel.to_dict('records'):
            g=primary[primary.comparison.eq(comp)]
            for col in cols:g=g[g[col].eq(candidate[col])]
            coverages.append(dict(space=space,comparison=comp,**{col:candidate[col] for col in cols},eligible_test_contexts=len(g),coverage_status='tested' if len(g) else 'not present in eligible baseline tests'))
summary=pd.DataFrame(summaries)
save(summary,R/'tables/Yield_comparison_all_layers.csv')
save(pd.DataFrame(coverages),R/'tables/Panel_coverage.csv')
for space in allout:
    save(summary[summary.space.eq(space)&summary.layer.eq('corrected')],R/space/'Yield_comparison_corrected.csv')

# Two separate-space figures. No feature selection or testing is performed by plotting.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
colors={'cell_cell':'#167D9A','ligand_receptor':'#AF537B'}
for space,t in allout.items():
    g=summary[summary.space.eq(space)&summary.layer.eq('corrected')].set_index('comparison').loc[RUNS]
    fig=plt.figure(figsize=(10,8.2),layout='constrained');gs=fig.add_gridspec(2,1,height_ratios=[1,1.3])
    ax=fig.add_subplot(gs[0]);y=np.arange(8)
    ax.barh(y-.18,g.panel_significant_full_BH,.32,label='Full-family BH, panel members only',color='#B9C3CC')
    ax.barh(y+.18,g.panel_significant_targeted_BH,.32,label='Targeted-panel BH',color=colors[space])
    xmax=max(1,g.panel_significant_targeted_BH.max(),g.panel_significant_full_BH.max())
    for i,(_,r) in enumerate(g.iterrows()):
        ax.text(r.panel_significant_full_BH+xmax*.018,i-.18,str(int(r.panel_significant_full_BH)),va='center',fontsize=8)
        ax.text(r.panel_significant_targeted_BH+xmax*.018,i+.18,str(int(r.panel_significant_targeted_BH)),va='center',fontsize=8)
    ax.set_yticks(y,[f'{SHORT[c]}  (tested {int(g.loc[c,"panel_tested"])})' for c in RUNS]);ax.invert_yaxis();ax.set_xlim(0,xmax*1.27)
    ax.set_xlabel('Significant directed routes' if space=='cell_cell' else 'Significant sender–receiver–ligand–receptor contexts')
    ax.set_title('a  Same panel members, two BH testing families',loc='left',fontweight='bold');ax.legend(loc='lower right',frameon=False,fontsize=7)
    ax2=fig.add_subplot(gs[1]);primary=t[t.layer.eq('corrected')].copy()
    if space=='cell_cell':
        primary['plot_identity']=primary.sender+' → '+primary.receiver
        ids=[s+' → '+r for s,r in zip(ccpanel.sender,ccpanel.receiver)]
    else:
        primary['plot_identity']=primary.ligand+' → '+primary.receptor
        ids=sorted(primary.plot_identity.unique())
    matrix=np.full((len(ids),8),np.nan);annotations={}
    for (ident,comp),grp in primary.groupby(['plot_identity','comparison']):
        i,j=ids.index(ident),RUNS.index(comp)
        if space=='cell_cell':
            row=grp.iloc[0];matrix[i,j]=row.display_effect
            annotations[i,j]=('*' if row.targeted_BH_significant else '')+('+' if row.newly_significant else '')
        else:
            sig=grp[grp.targeted_BH_significant];matrix[i,j]=len(sig)/len(grp)
            annotations[i,j]=f'{len(sig)}/{len(grp)}'
    if space=='cell_cell':
        vmax=max(.1,np.nanmax(np.abs(matrix)));im=ax2.imshow(matrix,aspect='auto',cmap='RdBu_r',vmin=-vmax,vmax=vmax)
        cb=fig.colorbar(im,ax=ax2,shrink=.6,pad=.02);cb.set_label('Standardized score difference')
        title='b  Targeted routes: effect direction and significance'
    else:
        im=ax2.imshow(matrix,aspect='auto',cmap='PuRd',vmin=0,vmax=1);cb=fig.colorbar(im,ax=ax2,shrink=.6,pad=.02);cb.set_label('Fraction of tested contexts significant')
        title='b  Cytokine axes: significant / eligible contexts'
    for (i,j),label in annotations.items():
        val=matrix[i,j];white=(abs(val)>.65*vmax) if space=='cell_cell' else val>.6
        ax2.text(j,i,label,ha='center',va='center',color='white' if white else '#142632',fontsize=7)
    ax2.set_yticks(range(len(ids)),ids,fontsize=7);ax2.set_xticks(range(8),LABELS,rotation=30,ha='right',fontsize=7)
    ax2.set_title(title,loc='left',fontweight='bold');ax2.set_facecolor('#E8EDF1')
    title='Cell–cell APC–lymphocyte panel' if space=='cell_cell' else 'Ligand–receptor IBD cytokine panel'
    fig.suptitle(title+' | targeted secondary analysis',fontsize=14,fontweight='bold',x=.02,ha='left')
    foot='Ambient-corrected expression; BH ≤ 0.05 separately per comparison and space. Gray cells: not eligible. '
    foot+=('* significant; + newly significant. Effects: disease or inflamed minus reference.' if space=='cell_cell' else 'Contexts retain sender and receiver; identity counts are descriptive.')
    fig.supxlabel(foot+'\nTherapy labels are cross-sectional inflammation-based proxies. Externally defined post hoc panel.',fontsize=7)
    for ext in ['png','pdf','svg']:fig.savefig(R/'figures'/f'{space}_targeted_BH.{ext}',dpi=300)
    plt.close(fig)

for item in manifest:check('baseline unchanged '+str(Path(item['path']).relative_to(W)),sha(Path(item['path']))==item['sha256'])
for item in freeze['files']:check('panel remained frozen '+item['path'],sha(R/item['path'])==item['sha256'])
save(pd.DataFrame(checks),R/'validation/Analysis_checks.csv')
metadata=dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),frozen_utc=freeze['frozen_utc'],checks=len(checks),all_passed=all(x['passed'] for x in checks),baseline_files_verified=len(manifest))
(R/'validation/Analysis_status.json').write_text(json.dumps(metadata,indent=2))
print(summary[summary.layer.eq('corrected')][['comparison_label','space','full_family_tested','full_family_significant','panel_tested','panel_significant_full_BH','panel_significant_targeted_BH','newly_significant','no_longer_significant','targeted_ambient_same_direction','targeted_ambient_and_influence_stable','targeted_native_same_direction','min_targeted_q']].to_string(index=False))
print(json.dumps(metadata,indent=2))
