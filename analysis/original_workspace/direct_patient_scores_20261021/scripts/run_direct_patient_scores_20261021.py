from pathlib import Path
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
import json, hashlib, shutil, sys
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

W=Path(os.environ.get('IBD_PROJECT_ROOT',Path(__file__).resolve().parent))
if W.name=='scripts' and (W.parents[1]/'native_updated_annotations_20261019').is_dir():
    W=W.parents[1]
R=W/'direct_patient_scores_20261021'
S=W/'native_updated_annotations_20261019'
E=W/'updated_downstream_BH_20261020/inputs'
RUNS=['UC_Inflamed_vs_Noninflamed','AntiTNF_Nonresponder_vs_Responder','Vedolizumab_Nonresponder_vs_Responder']
SHORT=dict(zip(RUNS,['UC inflammation','Anti-TNF','Vedolizumab']))

def digest(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def bh(p):
    p=np.asarray(p,float); ix=np.argsort(p); q=np.empty(len(p))
    q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q

def fit(Y,X):
    pinv=np.linalg.pinv(X); b=pinv@Y; resid=Y-X@b
    h=np.sum(X*pinv.T,axis=1); df=len(X)-X.shape[1]
    assert h.max()<1-1e-8
    adjusted=resid/(1-h[:,None])
    se=np.sqrt((pinv[1]**2)@(adjusted**2))
    t=np.divide(b[1],se,out=np.zeros_like(se),where=se>1e-14)
    p=2*stats.t.sf(np.abs(t),df)
    p[se<=1e-14]=1
    ci=stats.t.ppf(.975,df)*se
    loo=b[1][None,:]-pinv[1][:,None]*adjusted
    sd=Y.std(axis=0,ddof=1)
    return pd.DataFrame(dict(beta=b[1],HC3_SE=se,t=t,p=p,CI95_low=b[1]-ci,CI95_high=b[1]+ci,
        standardized_effect=np.divide(b[1],sd,out=np.zeros_like(sd),where=sd>1e-12),
        residual_df=df,max_leverage=h.max(),constant_score=sd<=1e-12,
        leave_one_out_beta_min=loo.min(0),leave_one_out_beta_max=loo.max(0),
        leave_one_out_direction_stable=(np.sign(loo)==np.sign(b[1])[None,:]).all(0)))

def run():
    R.mkdir(exist_ok=False)
    for d in ['inputs','cell_cell','ligand_receptor','tables','figures','validation','scripts']:(R/d).mkdir()
    shutil.copy2(__file__,R/'scripts'/Path(__file__).name)
    protocol='''DIRECT PATIENT-LEVEL INTERACTOME SCORE COMPARISONS
Frozen before inspecting score-test results, 2026-10-21. This is a new exploratory estimand prompted by prior zero-yield results; it does not replace native MultiNicheNet baseline or its evidence requirements.
Primary data: existing matched-cell DecontX-corrected expression for the current granulocyte-excluded RNA-only annotations. Raw counts-derived expression is a matched sensitivity analysis, not an independent replication. No count corrections or annotations are changed. TCR/BCR data are not used.
Cohorts: UC inflammation within UC; anti-TNF and vedolizumab within the respective exposed CD/UC patients. Positive coefficient means higher in inflamed patients (the user-defined nonresponse proxy); negative means higher in noninflamed patients. These are cross-sectional associations, not longitudinal drug-response or treatment-effect estimates.
All 13 supplied populations considered. A patient contributes to a directed route when both populations have >=10 cells and age/sex are complete. Each route requires >=20 patients, >=5 per arm, full-rank design and >=5 residual degrees of freedom. Constant nuisance covariates are omitted and recorded. No capture covariate, per user instruction.
Frozen molecular prior: all 2264 measured eligible ligand-receptor identities, independent of previous DE, activity, priority or clinical BH results. Label-blind expression filter per route/cohort: ligand and receptor must each be detected in >=5% of cells in their population, jointly in >=50% of eligible patients pooled over the two arms. Raw expression fractions define the same panel for both layers. Population absence is missing, not zero. All excluded routes and counts are retained.
Patient molecular score: natural log(1 + mean normalized ligand in sender * mean normalized receptor in receiver). Mean expression was computed from per-cell library-size normalization to 10000 across all genes. Molecular tests retain sender and receiver context. A cell-cell route score averages the frozen eligible molecular scores with equal weights. No same-outcome DE selection or native target/activity requirement is applied.
Model: score ~ intercept + inflamed + centered age + sex (+ diagnosis for drug cohorts). Ordinary least squares, HC3 heteroskedasticity-robust standard errors, two-sided t reference with n-rank residual df. Coefficient is a difference in the transformed score, not gene log2FC. Standardized coefficient divides by pooled patient score SD. 95% intervals are pointwise, not simultaneous. Leave-one-patient-out coefficient ranges and direction stability are descriptive influence checks, not extra discovery tests. No arbitrary minimum score effect is imposed.
Primary BH families: six total, one for each comparison x space in the corrected layer. The cell-cell family includes every eligible directed route. The molecular family includes ALL eligible ligand-receptor contexts across ALL routes, not a separate family per route, ligand or direction. Two-sided tests avoid duplicating reverse contrasts. Constant scores remain in the family with p=1. BH <=0.05 defines score association. Raw sensitivity uses six analogous separate BH families; no selecting the more favorable layer. No global FDR guarantee across the six primary families or arbitrary dependence is asserted.
Evidence interpretation: a significant route is an aggregate score association. A significant molecular context is an expression-product association, not proof of physical contact, receptor activation, ligand activity or downstream signaling. Strict native MultiNicheNet yield stays zero for these comparisons. Same-gene/same-population and broad residual annotation flags are retained. Source data and previous figures/manuscripts are read only.
Statistical references: https://www.statsmodels.org/dev/generated/statsmodels.regression.linear_model.OLSResults.get_robustcov_results.html ; https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html
'''
    (R/'Protocol.txt').write_text(protocol,encoding='utf8')
    with np.load(E/'RNA_expression_layers.npz',allow_pickle=True) as archive:
        z={k:archive[k] for k in archive.files}
    ids=z['patients'].astype(str); types=z['populations'].astype(str); genes=z['genes'].astype(str)
    assert len(set(ids))==244 and 'Granulocyte' not in types
    md=pd.read_csv(S/'inputs/patient_metadata.csv',keep_default_na=False).set_index('sample_id').loc[ids]
    counts=pd.read_csv(S/'inputs/Patient_state_cell_counts.csv').pivot(index='sample_id',columns='state',values='n_cells').reindex(index=ids,columns=types).fillna(0)
    assert counts.to_numpy().sum()==634360
    prior=pd.read_csv(S/'inputs/LR_measured_prior.csv');prior=prior[prior.eligible].drop_duplicates(['ligand','receptor']).reset_index(drop=True)
    assert len(prior)==2264
    gi={g:i for i,g in enumerate(genes)};li=np.array([gi[g] for g in prior.ligand]);ri=np.array([gi[g] for g in prior.receptor])
    sources=[E/'RNA_expression_layers.npz',S/'inputs/patient_metadata.csv',S/'inputs/Patient_state_cell_counts.csv',S/'inputs/LR_measured_prior.csv',S/'inputs/Requested_comparisons.csv']
    sources += list((W/'manuscript_cell_systems_story_20261020').glob('*.docx'))
    sources += list((W/'cell_systems_figures_20261020').rglob('Figure_*.png'))
    baseline=json.loads((W/'zero_yield_resolution_20261020/validation/Baseline_hashes.json').read_text())
    sources+= [Path(v['path']) for v in baseline]
    sources+= [E/f'patient_expression/{pid}_raw.csv.gz' for pid in ids]
    source_hashes=[dict(path=str(p),sha256=digest(p),bytes=p.stat().st_size) for p in sorted(set(sources))]
    (R/'validation/Source_hashes_before.json').write_text(json.dumps(source_hashes,indent=2))
    for p in sources[:5]:shutil.copy2(p,R/'inputs'/p.name)
    md.to_csv(R/'inputs/Aligned_patient_metadata.csv'); counts.to_csv(R/'inputs/Cell_counts.csv')
    fractions=np.zeros_like(z['raw'])
    for i,pid in enumerate(ids):
        d=pd.read_csv(E/f'patient_expression/{pid}_raw.csv.gz')
        assert d.sample_id.eq(pid).all() and not d.duplicated(['broad','gene']).any()
        for ct,g in d.groupby('broad'):
            v=g.set_index('gene').reindex(genes)
            assert v.fraction.notna().all()
            j=list(types).index(ct);fractions[i,j]=v.fraction
            assert np.allclose(v.mean_normalized,z['raw'][i,j],rtol=1e-10,atol=1e-12)
    np.savez_compressed(R/'inputs/Raw_detection_fractions.npz',fractions=fractions,patients=ids,populations=types,genes=genes)
    specs=pd.read_csv(S/'inputs/Requested_comparisons.csv',keep_default_na=False).set_index('run_id')
    annotation=pd.read_csv(S/'inputs/State_mapping.csv').set_index('broad')
    results=[]; audit=[]; cohort=[]; dictrows=[];checks=[]
    for run in RUNS:
        spec=specs.loc[run]; use=md.Inflammation1.isin(['Inflamed','Noninflamed']).to_numpy(copy=True)
        if spec.diagnosis:use &= md.Diagnosis1.eq(spec.diagnosis).to_numpy()
        if spec.drug:use &= (md.Biologic.eq(spec.drug)&md.Diagnosis1.isin(['CD','UC'])).to_numpy()
        y=md.Inflammation1.eq('Inflamed').to_numpy(float);age=pd.to_numeric(md.Age,errors='coerce').to_numpy(float)
        complete=np.isfinite(age)&md.Sex.isin(['M','F']).to_numpy()
        for i in np.flatnonzero(use):cohort.append(dict(comparison=run,sample_id=ids[i],group=md.Inflammation1.iloc[i],complete_covariates=bool(complete[i]),diagnosis=md.Diagnosis1.iloc[i],drug=md.Biologic.iloc[i]))
        matrices={}
        for si,s in enumerate(types):
            for ti,t in enumerate(types):
                ok=use&complete&(counts[s].to_numpy()>=10)&(counts[t].to_numpy()>=10)
                n=int(ok.sum());na=int(y[ok].sum());nb=n-na
                row=dict(comparison=run,sender=s,receiver=t,n=n,n_inflamed=na,n_noninflamed=nb)
                if n<20 or min(na,nb)<5:
                    audit.append(row|dict(eligible=False,reason='minimum_patients',components=0));continue
                covs=[np.ones(n),y[ok],age[ok]-age[ok].mean()]; names=['intercept','inflamed','age_centered']
                for name,arr in [('male',md.Sex.eq('M').to_numpy(float))]+([('CD',md.Diagnosis1.eq('CD').to_numpy(float))] if spec.drug else []):
                    if np.ptp(arr[ok])>0: covs.append(arr[ok]);names.append(name)
                if np.ptp(covs[2])==0:covs.pop(2);names.pop(2)
                X=np.column_stack(covs);rank=np.linalg.matrix_rank(X)
                row.update(design=';'.join(names),rank=rank,residual_df=n-rank)
                if rank<X.shape[1] or n-rank<5:
                    audit.append(row|dict(eligible=False,reason='design',components=0));continue
                present=(fractions[ok,si][:,li]>=.05)&(fractions[ok,ti][:,ri]>=.05)
                freq=present.mean(0); chosen=freq>=.5
                if not chosen.any():
                    audit.append(row|dict(eligible=False,reason='no_expressed_prior',components=0));continue
                panel=prior[chosen].copy();panel['pooled_joint_detection']=freq[chosen]
                context=[f'{s}|{t}|{l}|{r}' for l,r in zip(panel.ligand,panel.receptor)]
                panel['feature_id']=context;panel['sender']=s;panel['receiver']=t;panel['comparison']=run
                panel['same_gene']=panel.ligand.eq(panel.receptor);panel['same_population']=s==t
                panel['broad_residual_annotation']=bool(annotation.loc[s,'generic_residual'] or annotation.loc[t,'generic_residual'])
                dictrows.append(panel)
                audit.append(row|dict(eligible=True,reason='',components=int(chosen.sum())))
                for layer in ['corrected','raw']:
                    a=z[layer]; Y=np.log1p(a[ok,si][:,li[chosen]]*a[ok,ti][:,ri[chosen]])
                    assert np.isfinite(Y).all()
                    for space,M,features in [('ligand_receptor',Y,context),('cell_cell',Y.mean(1,keepdims=True),[f'{s}|{t}'])]:
                        out=fit(M,X)
                        out['comparison']=run;out['space']=space;out['layer']=layer;out['sender']=s;out['receiver']=t
                        out['feature_id']=features;out['n']=n;out['n_inflamed']=na;out['n_noninflamed']=nb
                        out['mean_inflamed']=M[y[ok]==1].mean(0);out['mean_noninflamed']=M[y[ok]==0].mean(0)
                        out['components']=1 if space=='ligand_receptor' else int(chosen.sum())
                        out['broad_residual_annotation']=bool(annotation.loc[s,'generic_residual'] or annotation.loc[t,'generic_residual'])
                        if space=='ligand_receptor':
                            out['ligand']=panel.ligand.to_numpy();out['receptor']=panel.receptor.to_numpy()
                            out['same_gene']=panel.same_gene.to_numpy();out['same_population']=s==t
                        results.append(out)
                        full=np.full((len(ids),M.shape[1]),np.nan);full[ok]=M
                        matrices.setdefault((space,layer),[]).append(pd.DataFrame(full,index=ids,columns=features).loc[ids[use]])
                        for j in set([0,int(out.p.argmin())]):
                            independent=sm.OLS(M[:,j],X).fit(cov_type='HC3',use_t=True)
                            passed=np.allclose([independent.params[1],independent.bse[1],independent.pvalues[1]],[out.beta.iloc[j],out.HC3_SE.iloc[j],out.p.iloc[j]],rtol=1e-7,atol=1e-10)
                            checks.append(dict(check='statsmodels_HC3',comparison=run,space=space,layer=layer,feature=features[j],passed=bool(passed)))
                            assert passed
                print('ROUTE',SHORT[run],s,'->',t,n,'patients',int(chosen.sum()),'pairs',flush=True)
        for (space,layer),pieces in matrices.items():
            pd.concat(pieces,axis=1).to_csv(R/space/f'{run}_{layer}_patient_scores.csv.gz',index_label='sample_id')
    df=pd.concat(results,ignore_index=True);df['q_BH']=np.nan;df['family_size']=0
    for key,ix in df.groupby(['comparison','space','layer']).groups.items():
        p=df.loc[ix,'p'].to_numpy();q=bh(p)
        assert np.allclose(q,stats.false_discovery_control(p,method='bh'))
        df.loc[ix,'q_BH']=q;df.loc[ix,'family_size']=len(ix)
    df['BH_significant']=df.q_BH<=.05;df['direction']=np.where(df.beta>0,'higher_inflamed','higher_noninflamed')
    df['native_strict_supported']=False
    # Join the matched raw-layer evidence without merging the BH families.
    keys=['comparison','space','feature_id']
    raw=df[df.layer.eq('raw')][keys+['beta','q_BH','BH_significant']].rename(columns={'beta':'raw_beta','q_BH':'raw_q_BH','BH_significant':'raw_BH_significant'})
    df=df.merge(raw,on=keys,validate='many_to_one')
    corrected=df[df.layer.eq('corrected')][keys+['beta','q_BH','BH_significant']].rename(columns={'beta':'corrected_beta','q_BH':'corrected_q_BH','BH_significant':'corrected_BH_significant'})
    df=df.merge(corrected,on=keys,validate='many_to_one')
    df['same_direction_raw_corrected']=np.sign(df.corrected_beta)==np.sign(df.raw_beta)
    df['both_layers_BH_same_direction']=df.corrected_BH_significant&df.raw_BH_significant&df.same_direction_raw_corrected
    for space in ['cell_cell','ligand_receptor']:
        d=df[df.space.eq(space)].sort_values(['comparison','layer','q_BH','p'])
        d.to_csv(R/space/'All_direct_score_tests.csv.gz',index=False)
        d[d.layer.eq('corrected')&d.BH_significant].to_csv(R/space/'Corrected_BH_significant.csv',index=False)
    dictionary=pd.concat(dictrows,ignore_index=True);dictionary.to_csv(R/'inputs/Frozen_molecular_contexts.csv.gz',index=False)
    pd.DataFrame(audit).to_csv(R/'tables/Route_eligibility.csv',index=False)
    pd.DataFrame(cohort).to_csv(R/'inputs/Comparison_patient_registry.csv',index=False)
    pd.DataFrame(checks).to_csv(R/'validation/Independent_HC3_checks.csv',index=False)
    summaries=[]
    for (run,space,layer),d in df.groupby(['comparison','space','layer']):
        sig=d[d.BH_significant]
        summaries.append(dict(comparison=run,space=space,layer=layer,tests=len(d),BH_significant=len(sig),
            higher_inflamed=int((sig.beta>0).sum()),higher_noninflamed=int((sig.beta<0).sum()),
            minimum_q=d.q_BH.min(),patient_min=int(d.n.min()),patient_max=int(d.n.max()),
            distinct_significant_LR_identities=len(sig[['ligand','receptor']].drop_duplicates()) if space=='ligand_receptor' else 0,
            both_layers_BH_same_direction=int(sig.both_layers_BH_same_direction.sum()) if layer=='corrected' else None,
            significant_LOO_direction_stable=int(sig.leave_one_out_direction_stable.sum())))
    summary=pd.DataFrame(summaries);summary.to_csv(R/'tables/Yield_summary.csv',index=False)
    preserved=[dict(path=v['path'],unchanged=digest(v['path'])==v['sha256']) for v in source_hashes]
    assert all(v['unchanged'] for v in preserved)
    (R/'validation/Baseline_and_sources_preserved.json').write_text(json.dumps(preserved,indent=2))
    (R/'validation/Checks.json').write_text(json.dumps(dict(passed=True,unique_patients=len(ids),cells=int(counts.to_numpy().sum()),
        independent_HC3_tests=len(checks),independent_BH_families=12,primary_BH_families=6,
        all_sources_unchanged=len(preserved),source_raw_means_reconstructed=True),indent=2))
    make_report(df,summary)
    print(summary.to_string(index=False),flush=True)

def make_report(df,summary):
    text=['Direct patient-level score comparisons — results','',
      'Primary: corrected expression; six separate BH families (three comparisons x two spaces), two-sided HC3 regression. Raw results are matched sensitivity evidence. All earlier native analyses and manuscript versions are unchanged.','',
      'CELL-CELL SPACE']
    for space in ['cell_cell','ligand_receptor']:
        if space=='ligand_receptor':text+=['','LIGAND-RECEPTOR SPACE (sender/receiver contexts)']
        for run in RUNS:
            row=summary[(summary.comparison==run)&(summary.space==space)&(summary.layer=='corrected')].iloc[0]
            text.append(f"{SHORT[run]}: {row.BH_significant}/{row.tests} tests at BH <=0.05; {row.higher_inflamed} higher in inflamed, {row.higher_noninflamed} higher in noninflamed; minimum q={row.minimum_q:.6g}. {row.both_layers_BH_same_direction:g} remain BH significant with the same direction in raw expression.")
            top=df[(df.comparison==run)&(df.space==space)&(df.layer=='corrected')].sort_values(['q_BH','p']).head(5)
            for v in top.itertuples():
                name=f'{v.sender} -> {v.receiver}'
                if space=='ligand_receptor':name+=f': {v.ligand} - {v.receptor}'
                text.append(f'  {name}: beta={v.beta:.4g}, q={v.q_BH:.5g}, n={v.n}, raw q={v.raw_q_BH:.5g}; '+('BH supported' if v.BH_significant else 'not BH supported'))
    text+=['','INTERPRETATION',
      'These tests address differences in patient expression-product scores, without requiring both endpoint genes to be differentially expressed or a sufficient receiver target set. They do not rescue native ligand activity or alter the strict MultiNicheNet result (zero for all three comparisons).',
      'Cell-cell aggregate associations and molecular-context associations must be reported separately. Distinct LR identity counts are descriptive deduplications of context discoveries, not identity-level FDR tests.',
      'Both-layer agreement uses the same patients and cells and is not independent validation. Leave-one-patient-out direction checks assess influence only. Corrected-only results should not be described as ambient-robust.',
      'All comparisons and the new estimand were selected after earlier zero-yield analyses, so discoveries remain exploratory. Drug contrasts compare contemporaneous inflammation within exposed patients; they do not estimate drug effects or validated treatment response. Capture is unadjusted as requested. Biological mechanisms require downstream or experimental support.',
      '', 'Methods and all eligibility rules: Protocol.txt. Full tests and significant lists are in the two separate space folders. Reusable patient matrices, frozen panels, source hashes and independent numerical checks are included.']
    (R/'Findings.txt').write_text('\n'.join(text),encoding='utf8')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    for space in ['cell_cell','ligand_receptor']:
        fig,axes=plt.subplots(1,3,figsize=(10.8,3.5),constrained_layout=True)
        for ax,run in zip(axes,RUNS):
            d=df[(df.space==space)&(df.comparison==run)&(df.layer=='corrected')]
            colors=np.where(d.BH_significant,np.where(d.both_layers_BH_same_direction,'#00897B','#B65C28'),'#BAC3CB')
            ax.scatter(d.standardized_effect,-np.log10(np.maximum(d.q_BH,1e-100)),c=colors,s=16 if space=='cell_cell' else 7,alpha=.8,edgecolors='none')
            ax.axhline(-np.log10(.05),color='#666666',lw=.8,ls='--');ax.axvline(0,color='#CCCCCC',lw=.7)
            ax.set_title(f'{SHORT[run]}\n{d.BH_significant.sum()} / {len(d)} BH discoveries')
            ax.set_xlabel('Adjusted difference / patient score SD')
        axes[0].set_ylabel('-log10(BH q)')
        fig.suptitle(('Cell-cell route scores' if space=='cell_cell' else 'Ligand-receptor context scores')+' | corrected expression',fontsize=12)
        for ext in ['png','pdf']:fig.savefig(R/'figures'/f'{space}_direct_comparisons.{ext}',dpi=300)
        plt.close(fig)
    (R/'figures/Legends.txt').write_text('Each point is one tested route (cell-cell) or sender/receiver-specific molecular pair (ligand-receptor). X: covariate-adjusted score difference divided by patient score SD; positive favors inflamed. Y: -log10 BH q within the comparison and space. Dashed line: BH 0.05. Gray: not significant in corrected expression. Orange: significant corrected but not same-direction BH supported in raw. Teal: BH supported in both layers in the same direction. No activity or causal claims follow from these score tests.\n',encoding='utf8')

def deliver():
    assert json.loads((R/'validation/Checks.json').read_text())['passed']
    dest=Path('D:/IBD_Interactome_Direct_Patient_Scores_2026-10-21')
    if dest.exists():raise RuntimeError('Refusing to overwrite existing delivery')
    manifest=[dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=digest(p)) for p in R.rglob('*') if p.is_file()]
    (R/'Delivery_manifest.json').write_text(json.dumps(manifest,indent=2))
    shutil.copytree(R,dest)
    checks=[dict(path=v['path'],verified=digest(dest/v['path'])==v['sha256']) for v in manifest]
    assert all(v['verified'] for v in checks)
    result=dict(destination=str(dest),files_verified=len(checks),bytes=sum(v['bytes'] for v in manifest),all_verified=True)
    for root in [R,dest]:(root/'Drive_verification.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)

if __name__=='__main__':
    deliver() if '--deliver' in sys.argv else run()
