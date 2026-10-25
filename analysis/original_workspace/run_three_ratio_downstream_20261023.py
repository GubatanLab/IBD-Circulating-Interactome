from run_therapy_downstream_20261023 import *
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
T=W/'therapy_three_ratio_downstream_20261023'

def simple_design(use,comp,activation):
 m=MD.loc[use];columns=[np.ones(use.sum()),m.Age.to_numpy(float)];names=['intercept','Age']
 for field in ['Sex','Diagnosis1','Inflammation1']+(['Biologic'] if comp==RUNS[3] else []):
  dd=pd.get_dummies(m[field],prefix=field,drop_first=True,dtype=float)
  for name in dd:columns.append(dd[name].to_numpy());names.append(name)
 for pop in ['B','T','NK']:
  columns.append(np.log((COUNTS.loc[use,pop].to_numpy()+.5)/(COUNTS.loc[use,'Monocyte'].to_numpy()+.5)));names.append(pop+'_to_Monocyte')
 columns.append(activation[use]);names.append('receiver_activation')
 return np.column_stack(columns),names

def main():
 assert not T.exists(),'Preserve prior completed or partial runs. Choose a new output directory.'
 for p in ['tables/model_fits','scripts','validation','figures','source_data','preserved_records']:(T/p).mkdir(parents=True)
 protocol={
 'frozen_at':time.strftime('%Y-%m-%d %H:%M:%S'),
 'status':'Secondary model requested after diagnostic review. Existing primary analysis remains unchanged.',
 'comparisons':RUNS,'layers':['raw','corrected'],
 'scores':'Unchanged log1p(sender ligand RNA times receiver receptor RNA), then ranked and standardized in each eligible cohort.',
 'outcomes':'Existing receiver-specific CollecTRI/DoRothEA TF footprints, top-100 NicheNet target genes, ligand target programs, and coexpression modules. Original endpoint/annotation/activation gene exclusions and outcome coverage preserved.',
 'model':'Ranked, standardized score and outcome. OLS with HC3 standard errors and t reference. Adjust age, sex, diagnosis, inflammation group, receiver activation and log((B+0.5)/(Monocyte+0.5)), log((T+0.5)/(Monocyte+0.5)), log((NK+0.5)/(Monocyte+0.5)). Pooled also adjusts biologic drug. No capture covariate. No additional quality-model adjustment in this run.',
 'eligibility':'Exactly the original patient and hypothesis universe. At least 10 cells in both populations, 20 patients, 5 per inflammation group and 5 residual df. Original valid-outcome and complete-clinical/quality eligibility retained. Nonconstant score and outcome required for estimation.',
 'BH':'Full original comparison x outcome-class x RNA-layer families. Both TF resources in a single TF family. Nonestimable planned tests contribute p=1 but retain missing reported q. No direct-significance screen before BH. q<=0.05.',
 'paired_support':'Raw and corrected q<=0.05 with the same coefficient sign in the same resource. TF context-outcome counts collapse resources only after this rule. Dual-resource agreement reported separately, not equivalent to the old quality-adjusted stringent tier.',
 'reporting':'Report all tested contexts and the subset of original corrected direct LR discoveries separately. Report primary-versus-secondary gains/losses and processing concordance. No union of primary/secondary models claimed as one FDR-controlled discovery procedure.',
 'scope':'Molecular downstream coupling only. Direct cell-cell and ligand-receptor comparisons, clinical receiver-outcome contrasts, primary manuscript and figures are unchanged. No new inference of drug efficacy, causal activation or independent validation.'}
 dump(T/'Protocol.json',protocol)
 for src in [Path(__file__),W/'run_therapy_downstream_20261023.py']:shutil.copy2(src,T/'scripts'/src.name)
 for name in ['CURRENT_MANUSCRIPT.json','CURRENT_MAIN_FIGURES.json','CURRENT_SUPPLEMENTARY_FIGURES.json','CURRENT_THERAPY_DOWNSTREAM.json']:shutil.copy2(W/name,T/'preserved_records'/name)
 primary=list((O/'tables/parts').glob('LR_*_coupling__*.csv.gz'))
 primary+=list((O/'main_figures').glob('*'))+list((O/'supplementary_figures').glob('*'))
 primary+=[W/n for n in ['CURRENT_MANUSCRIPT.json','CURRENT_MAIN_FIGURES.json','CURRENT_SUPPLEMENTARY_FIGURES.json','CURRENT_THERAPY_DOWNSTREAM.json']]
 md=json.loads((W/'CURRENT_MANUSCRIPT.json').read_text());primary+=[Path(md['local_document']),Path(md['local_supplement'])]
 baseline=[{'path':str(p),'bytes':p.stat().st_size,'sha256':digest(p)} for p in sorted(set(primary)) if p.is_file()]
 dump(T/'validation/Primary_before.json',baseline)
 direct=pd.read_csv(O/'inputs/Complete_direct_contexts.csv.gz');direct.to_csv(T/'source_data/Original_direct_contexts.csv.gz',index=False)
 rmap=pd.read_csv(O/'resources/Receptor_TF_hypotheses.csv').groupby('receptor').regulator.apply(set).to_dict()
 prior=pd.read_csv(B/'resources/NicheNet_top250_targets.csv');tmap=prior[prior.prior_rank.le(100)].groupby('ligand').target.apply(set).to_dict()
 with np.load(E/'RNA_expression_layers.npz',allow_pickle=True) as z:rna={k:z[k] for k in z.files}
 assert list(rna['patients'])==list(IDS)
 ti={v:i for i,v in enumerate(rna['populations'])};gi={v:i for i,v in enumerate(rna['genes'])};qc=pd.read_csv(E/'Pseudobulk_QC.csv')
 source_paths=[O/'inputs/Complete_direct_contexts.csv.gz',O/'resources/Receptor_TF_hypotheses.csv',B/'resources/NicheNet_top250_targets.csv',E/'RNA_expression_layers.npz',E/'Pseudobulk_QC.csv',S/'inputs/patient_metadata.csv',S/'inputs/Patient_state_cell_counts.csv',S/'inputs/Requested_comparisons.csv']
 source_paths+=list(E.glob('expression_*.npz'))+list(E.glob('TF_*.csv.gz'))+list(E.glob('target_program_*.csv.gz'))+list(E.glob('modules_*.csv.gz'))
 dump(T/'validation/Input_hashes.json',[dict(path=str(p),sha256=digest(p)) for p in sorted(set(source_paths))])
 coverage=[];designs=[];numerical=[];families=[];patients=[]
 for comp in RUNS:
  sub=direct[direct.comparison.eq(comp)]
  for layer in ['corrected','raw']:
   stores={c:[] for c in ['TF','gene','program','module']};independent_checked=False
   print('START',SHORT[comp],layer,flush=True)
   for ct in sorted(sub.receiver.unique()):
    a=np.load(E/f'expression_{layer}_{ct}.npz');act=a['activation'];valid=a['valid']
    q=qc[qc.receiver.eq(ct)&qc.layer.eq(layer)].set_index('sample_id').reindex(IDS);quality=np.log1p(q[['n_cells','library_size']].to_numpy())
    tfs={res:read(E/f'TF_{res}_{layer}_{ct}.csv.gz') for res in ['CollecTRI','DoRothEA']};pro=read(E/f'target_program_{layer}_{ct}.csv.gz');mod=read(E/f'modules_{layer}_{ct}.csv.gz')
    outcomes=[('TF',r,y.to_numpy(),list(y.columns)) for r,y in tfs.items()]+[('gene','NicheNet',a['X'],list(a['genes'])),('program','NicheNet',pro.to_numpy(),list(pro.columns)),('module','coexpression',mod.to_numpy(),list(mod.columns))]
    for sender,dd in sub[sub.receiver.eq(ct)].groupby('sender'):
     dd=dd.reset_index(drop=True);scores=np.column_stack([np.log1p(rna[layer][:,ti[sender],gi[r.ligand]]*rna[layer][:,ti[ct],gi[r.receptor]]) for r in dd.itertuples()])
     use=cohort(comp)&valid&(COUNTS[sender].to_numpy()>=10)&(COUNTS[ct].to_numpy()>=10)&np.isfinite(act)&np.isfinite(quality).all(1)&np.isfinite(scores).all(1)
     n=int(use.sum());n0=int(MD.loc[use].Inflammation1.eq('Noninflamed').sum());n1=n-n0;N,names=simple_design(use,comp,act);Q=linalg.orth(N)
     designs.append(dict(comparison=comp,layer=layer,sender=sender,receiver=ct,n=n,n_inflamed=n1,n_noninflamed=n0,nuisance_rank=Q.shape[1],nuisance_columns=len(names),df=n-Q.shape[1]-1,base_max_leverage=np.max(np.sum(Q**2,axis=1)),covariates='|'.join(names)))
     patients.append(dict(comparison=comp,layer=layer,sender=sender,receiver=ct,n=n,patient_ids='|'.join(IDS[use])))
     for cls,res,Y,features in outcomes:
      if not features:continue
      yidx={g:i for i,g in enumerate(features)};available=set(features);selections=[]
      for r in dd.itertuples():
       selected=sorted(rmap.get(r.receptor,set())&available) if cls=='TF' else sorted(tmap.get(r.ligand,set())&available) if cls=='gene' else [r.ligand] if cls=='program' and r.ligand in yidx else features if cls=='module' else []
       selections.append(selected);coverage.append(dict(comparison=comp,layer=layer,candidate_id=r.candidate_id,analysis=cls,resource=res,eligible_outcomes=len(selected),n=n))
      ff=sorted(set().union(*map(set,selections)))
      if not ff:continue
      yy=Y[:,[yidx[g] for g in ff]];fi={g:i for i,g in enumerate(ff)}
      if n>=20 and min(n0,n1)>=5:out,df,rank=fit_many(yy[use],scores[use],N)
      else:out={k:np.full((len(dd),len(ff)),np.nan) for k in ['beta','SE','p','rho','max_leverage']};df=n-Q.shape[1]-1
      if cls=='TF' and not independent_checked and np.isfinite(out['p']).any():
       j,k=np.argwhere(np.isfinite(out['p']))[0];xx=stats.rankdata(scores[use,j]);xx=(xx-xx.mean())/xx.std(ddof=1);y=stats.rankdata(yy[use,k]);y=(y-y.mean())/y.std(ddof=1)
       fitted=sm.OLS(y,np.column_stack([N,xx])).fit(cov_type='HC3',use_t=True)
       for metric,expected in [('beta',fitted.params[-1]),('SE',fitted.bse[-1]),('p',fitted.pvalues[-1])]:
        err=abs(out[metric][j,k]-expected);assert err<1e-8;numerical.append(dict(comparison=comp,layer=layer,method='independent_statsmodels_HC3',metric=metric,error=err,candidate_id=dd.iloc[j].candidate_id,feature=ff[k]))
       independent_checked=True
      for j,r in enumerate(dd.itertuples()):
       if not selections[j]:continue
       ii=[fi[g] for g in selections[j]];tab=pd.DataFrame({k:v[j,ii] for k,v in out.items()});tab['feature']=selections[j];tab['candidate_id']=r.candidate_id;tab['resource']=res;tab['n']=n;tab['n_inflamed']=n1;tab['n_noninflamed']=n0;tab['df']=df;stores[cls].append(tab)
   for cls,parts in stores.items():
    tab=pd.concat(parts,ignore_index=True);tab['comparison']=comp;tab['layer']=layer;tab['family_size']=len(tab);tab['q_BH']=bh(tab.p);tab['estimable']=tab.p.notna()
    k=['candidate_id','feature','resource'];old=pd.read_csv(O/f'tables/parts/LR_{cls}_coupling__{RUNS.index(comp)}__{layer}.csv.gz')
    check=tab.merge(old[k+['n','n_inflamed','n_noninflamed']],on=k,validate='one_to_one',suffixes=('_new','_old'));assert len(check)==len(tab)==len(old)
    for nm in ['n','n_inflamed','n_noninflamed']:assert (check[nm+'_new']==check[nm+'_old']).all()
    expected=multipletests(tab.p.fillna(1).to_numpy(),method='fdr_bh')[1];assert np.allclose(tab.loc[tab.estimable,'q_BH'],expected[tab.estimable],atol=1e-12)
    families.append(dict(comparison=comp,layer=layer,analysis=cls,family_size=len(tab),original_family_size=len(old),estimable=int(tab.estimable.sum()),BH_rows=int(tab.q_BH.le(.05).sum()),patient_counts_match_primary=True,BH_independently_verified=True))
    if comp in RUNS[1:3]:
     diag=W/'therapy_downstream_diagnostics_20261023';path=(diag/'raw_checks' if layer=='raw' else diag)/f'tables/Diagnostic_{cls}_{SHORT[comp]}.csv.gz'
     prev=pd.concat([x[x.model.eq('major_composition_activation')] for x in pd.read_csv(path,chunksize=200000)],ignore_index=True)
     check=tab.merge(prev,on=k,validate='one_to_one',suffixes=('_new','_old'));assert len(check)==len(tab)==len(prev)
     for metric in ['beta','SE','p','rho']:
      err=float(np.nanmax(abs(check[metric+'_new']-check[metric+'_old'])));assert np.allclose(check[metric+'_new'],check[metric+'_old'],atol=1e-8,equal_nan=True);numerical.append(dict(comparison=comp,layer=layer,method='prior_diagnostic_reproduction',metric=metric,error=err,analysis=cls))
     assert np.allclose(check.q_BH,check.q_BH_diagnostic,equal_nan=True,atol=1e-10)
    tab=tab.merge(sub[['candidate_id','feature_id','sender','receiver','ligand','receptor','q_BH']].rename(columns={'q_BH':'direct_q_BH'}),on='candidate_id',validate='many_to_one')
    tab.to_csv(T/f'tables/model_fits/{SHORT[comp]}_{cls}_{layer}.csv.gz',index=False)
    print('SAVED',SHORT[comp],layer,cls,'family',len(tab),'BH rows',int(tab.q_BH.le(.05).sum()),flush=True)
   del stores
 pd.DataFrame(coverage).to_csv(T/'validation/Outcome_coverage.csv.gz',index=False);pd.DataFrame(designs).to_csv(T/'validation/Model_designs.csv',index=False);pd.DataFrame(patients).to_csv(T/'validation/Eligible_patients.csv',index=False);pd.DataFrame(numerical).to_csv(T/'validation/Numerical_checks.csv',index=False);pd.DataFrame(families).to_csv(T/'validation/BH_family_audit.csv',index=False)
 assert all(digest(Path(r['path']))==r['sha256'] for r in baseline)
 dump(T/'validation/Primary_after.json',{'all_unchanged':True,'files_checked':len(baseline)})
 dump(T/'fit_complete.json',{'complete':True,'comparisons':4,'layers':2,'outcome_classes':4,'full_BH_families':32,'primary_preserved':True,'time':time.strftime('%Y-%m-%d %H:%M:%S')})
 print('ALL MODEL FITS COMPLETE',flush=True)

if __name__=='__main__':main()
