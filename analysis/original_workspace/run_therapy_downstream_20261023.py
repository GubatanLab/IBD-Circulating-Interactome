from pathlib import Path
import os,sys,json,hashlib,shutil,time
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='2'
W=Path(os.environ.get('IBD_PROJECT_ROOT',Path(__file__).resolve().parent))
if W.name=='scripts' and (W.parents[1]/'updated_downstream_BH_20261020').is_dir():W=W.parents[1]
sys.path.extend([str(W/'communication_programs_20261016/runtime/Lib/site-packages'),str(W/'figure_revision_runtime'),str(W/'figure_cleanup_runtime')])
import numpy as np,pandas as pd
from scipy import stats,linalg
import networkx as nx
O=W/'therapy_direct_downstream_20261023';B=W/'updated_downstream_BH_20261020';E=B/'inputs';S=W/'native_updated_annotations_20261019'
RUNS=['AntiTNF_Nonresponder_vs_Responder','Vedolizumab_Nonresponder_vs_Responder','Ustekinumab_Responder_vs_Nonresponder','Pooled_Biologic_Nonresponder_vs_Responder']
SHORT=dict(zip(RUNS,['Anti-TNF','Vedolizumab','Ustekinumab','Pooled']))
IDS=pd.read_csv(S/'inputs/patient_metadata.csv',keep_default_na=False).sample_id.to_numpy()
MD=pd.read_csv(S/'inputs/patient_metadata.csv',keep_default_na=False).set_index('sample_id').loc[IDS]
COUNTS=pd.read_csv(S/'inputs/Patient_state_cell_counts.csv').pivot(index='sample_id',columns='state',values='n_cells').reindex(IDS).fillna(0)
CP=np.log((COUNTS.drop(columns='Monocyte').to_numpy()+.5)/(COUNTS.Monocyte.to_numpy()[:,None]+.5))
SPEC=pd.read_csv(S/'inputs/Requested_comparisons.csv',keep_default_na=False).set_index('run_id')
def digest(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def dump(p,o):Path(p).write_text(json.dumps(o,indent=2,default=str)+'\n',encoding='utf8')
def bh(p):
 a=np.asarray(p,float);v=np.where(np.isfinite(a),a,1);ix=np.argsort(v);q=np.empty(len(v));q[ix]=np.minimum(1,np.minimum.accumulate((v[ix]*len(v)/np.arange(1,len(v)+1))[::-1])[::-1]);q[~np.isfinite(a)]=np.nan;return q
def read(p):return pd.read_csv(p).set_index('sample_id').reindex(IDS)
def cohort(comp):
 s=SPEC.loc[comp];m=MD[s.field].isin([s.numerator,s.denominator])&MD.Biologic.isin(['AntiTNF','Vedolizumab','Ustekinumab'] if s.drug=='POOLED' else [s.drug])&MD.Diagnosis1.isin(['CD','UC'])
 return m.to_numpy()&pd.to_numeric(MD.Age,errors='coerce').notna().to_numpy()&MD.Sex.isin(['M','F']).to_numpy()
def design(use,comp,coupling,activation=None,quality=None):
 m=MD.loc[use];arr=[np.ones((len(m),1)),m[['Age']].to_numpy(float),CP[use]]
 fields=['Sex','Diagnosis1']+(['Inflammation1'] if coupling else [])+(['Biologic'] if 'Pooled' in comp else [])
 for f in fields:arr.append(pd.get_dummies(m[f],drop_first=True,dtype=float).to_numpy())
 if activation is not None:arr.append(activation[use,None])
 if quality is not None:arr.append(quality[use])
 return np.column_stack(arr)
def fit_many(Y,X,N,rank=True):
 # Columns of X are separate exposures, not simultaneous covariates.
 Y=np.asarray(Y,float);X=np.asarray(X,float)
 if rank:Y=stats.rankdata(Y,axis=0);X=stats.rankdata(X,axis=0)
 ys=Y.std(0,ddof=1);xs=X.std(0,ddof=1)
 Y=(Y-Y.mean(0))/np.where(ys>1e-12,ys,1)
 if rank:X=(X-X.mean(0))/np.where(xs>1e-12,xs,1)
 Q=linalg.orth(N);g=X-Q@(Q.T@X);v=Y-Q@(Q.T@Y);gg=(g*g).sum(0);df=len(Y)-Q.shape[1]-1
 shape=(X.shape[1],Y.shape[1]);out={k:np.full(shape,np.nan) for k in ['beta','SE','p','rho','max_leverage']}
 if df<5:return out,df,Q.shape[1]
 b=(g.T@v)/np.maximum(gg[:,None],1e-30);h0=(Q*Q).sum(1)
 h=h0[:,None]+g*g/np.maximum(gg[None,:],1e-30)
 weights=(g/np.maximum(1-h,1e-12))**2
 var=(weights.T@(v*v)-2*b*((weights*g).T@v)+b*b*(weights*g*g).sum(0)[:,None])/np.maximum(gg[:,None]**2,1e-30)
 se=np.sqrt(np.maximum(var,0));good=(gg[:,None]>1e-10)&(h.max(0)[:,None]<1-1e-8)&(ys[None,:]>1e-10)&((v*v).sum(0)[None,:]>1e-20)&(se>1e-15)
 out['beta'][good]=b[good];out['SE'][good]=se[good]
 out['p'][good]=2*stats.t.sf(abs(b[good]/se[good]),df)
 rr=(g.T@v)/np.sqrt(np.maximum(gg[:,None]*(v*v).sum(0)[None,:],1e-30));out['rho'][good]=rr[good]
 out['max_leverage'][:]=h.max(0)[:,None]
 return out,df,Q.shape[1]

def main():
 assert not (O/'analysis_complete.json').exists(),'Preserve completed versions by using a fresh output folder'
 for f in ['scripts','tables/parts','inputs','resources','validation','logs','figures','preview','source_data','preserved_versions','legends','qa']:(O/f).mkdir(parents=True,exist_ok=True)
 shutil.copy2(__file__,O/'scripts'/Path(__file__).name)
 protocol={
 'frozen_at':time.strftime('%Y-%m-%d %H:%M:%S'),'scope':'New exploratory downstream follow-up of the complete direct patient-level molecular universe. No native priority, DE, activity or clinical BH entry screen.',
 'cohort':'634360 granulocyte-excluded RNA-supported cells, 244 participants. Existing annotations, raw and DecontX-corrected inputs unchanged. No TCR/BCR data or capture covariate.',
 'candidate_universe':'Every eligible exact sender/receiver/ligand/receptor context in each of the four existing full-family direct therapy comparisons, regardless of clinical p or q. Uncovered outcomes and nonestimability recorded. No effect-dependent redefinition.',
 'TF_universe':'All eligible CollecTRI and DoRothEA AB regulons reachable from each receptor within three directed edges of the frozen signed network. Gene-level expression support retained separately. Includes both resources in the same comparison/layer TF family.',
 'outcomes':'Existing label-blind receiver-specific TF footprints, ligand target programs, eligible top-100 NicheNet target genes and all existing receiver coexpression modules. Existing expression and target thresholds preserved. All measured LR endpoints, annotation markers, activation genes and receptor cofactors were removed from these outcomes before scoring.',
 'clinical_outcomes':'All receiver TFs, eligible genes, ligand target programs and modules tested in each therapy cohort. No selection by significant interaction.',
 'model':'Patient OLS with HC3 errors and t reference. Coupling uses ranked, standardized interaction and outcome, adjusts age, sex, diagnosis, inflammation group, 12 population composition log ratios and receiver activation. Pooled also adjusts drug. Quality models add log receiver cell number and log pseudobulk library size. Clinical outcome models use nonranked standardized outcome with inflamed predictor and age/sex/diagnosis/composition plus drug when pooled.',
 'eligibility':'>=10 sender and receiver cells, complete clinical covariates, >=20 patients and >=5 per inflammation arm, >=5 residual df. Outcome and score must be nonconstant. No reduced covariate model substituted after failure.',
 'orientation':'All NEW clinical coefficients are inflamed minus noninflamed including ustekinumab. Original direct statistics remain unchanged, display sign conversion retained.',
 'BH':'Primary direct BH families unchanged. New downstream BH families are separate by comparison x analysis class x layer, over all planned contexts/outcomes and both TF resources together. Primary corrected, raw stability only. Quality models are separate families. Nonestimable planned tests contribute p=1 to family size but report missing q. No figure-subset adjustment. No manuscript-wide FDR claim.',
 'evidence':'Corrected q<=.05 is downstream association. Paired requires raw/corrected q<=.05 with same sign. Stringent TF additionally requires paired quality models and both resources with concordant direction. Clinical-change flags are separate. Network displays selected after all-family adjustment and are descriptive same-cohort follow-up, not causal mediation or independent validation.',
 'network':'Prior receptor/TF paths and TF/target edges explicitly distinguished from measured score/outcome associations. No forced cascade when target overlap is absent. Intracellular PPI and complex/glycan associations flagged. All prior source versions preserved.',
 'gene_enrichment':'Only BH, full planned eligible Reactome terms (5-500 tested background genes) and both association directions. No-zero-overlap omission. Enrichment of supported target genes is exploratory and uses the actual tested targets as background.',
 }
 dump(O/'Protocol.json',protocol)
 directpath=W/'therapy_molecular_refinement_20261022/source_data/ligand_receptor_all_eight_comparisons.csv.gz'
 d=pd.read_csv(directpath);d=d[d.layer.eq('corrected')&d.comparison.isin(RUNS)].copy();assert not d.duplicated(['comparison','feature_id']).any()
 d['candidate_id']=['D'+str(i+1).zfill(5) for i in range(len(d))];d.to_csv(O/'inputs/Complete_direct_contexts.csv.gz',index=False)
 assert d.groupby('comparison').size().to_dict()==dict(zip(RUNS,[5074,2958,5048,5147]))
 sources=[directpath,E/'RNA_expression_layers.npz',E/'Pseudobulk_QC.csv',E/'Downstream_excluded_genes.csv',B/'resources/signed_network_used.csv.gz',B/'resources/Filtered_regulons.csv',B/'resources/NicheNet_top250_targets.csv',B/'resources/ReactomePathways.gmt.zip']
 sources+=list((W/'manuscript_three_clinical_contexts_20261023/main_figures').glob('*'))
 for name in ['CURRENT_MANUSCRIPT.json','CURRENT_MAIN_FIGURES.json','CURRENT_SUPPLEMENTARY_FIGURES.json']:
  shutil.copy2(W/name,O/'preserved_versions'/name)
 m=json.loads((W/'CURRENT_MANUSCRIPT.json').read_text());sources +=[Path(m['local_document']),Path(m['local_supplement'])]
 for p in [Path(m['local_document']),Path(m['local_supplement'])]:shutil.copy2(p,O/'preserved_versions'/p.name)
 for ct in sorted(d.receiver.unique()):
  for layer in ['raw','corrected']:
   sources += [E/f'expression_{layer}_{ct}.npz',E/f'TF_CollecTRI_{layer}_{ct}.csv.gz',E/f'TF_DoRothEA_{layer}_{ct}.csv.gz',E/f'target_program_{layer}_{ct}.csv.gz',E/f'modules_{layer}_{ct}.csv.gz']
 dump(O/'validation/Source_hashes.json',[{'path':str(p),'sha256':digest(p)} for p in sources])
 with np.load(E/'RNA_expression_layers.npz',allow_pickle=True) as archive:rna={k:archive[k] for k in archive.files}
 assert list(rna['patients'])==list(IDS)
 ti={t:i for i,t in enumerate(rna['populations'])};gi={g:i for i,g in enumerate(rna['genes'])}
 assert len(IDS)==244 and COUNTS.to_numpy().sum()==634360 and 'Granulocyte' not in COUNTS
 reg=pd.read_csv(B/'resources/Filtered_regulons.csv');sn=pd.read_csv(B/'resources/signed_network_used.csv.gz');G=nx.DiGraph();G.add_edges_from(zip(sn.source_genesymbol,sn.target_genesymbol))
 regs=set(reg.regulator);pan=[]
 for rec in sorted(d.receptor.unique()):
  for tf,dist in (nx.single_source_shortest_path_length(G,rec,cutoff=3).items() if rec in G else []):
   if tf in regs and dist>0:pan.append(dict(receptor=rec,regulator=tf,prior_shortest_distance=dist))
 panel=pd.DataFrame(pan);panel.to_csv(O/'resources/Receptor_TF_hypotheses.csv',index=False)
 rmap=panel.groupby('receptor').regulator.apply(set).to_dict();pr=pd.read_csv(B/'resources/NicheNet_top250_targets.csv');pr=pr[pr.prior_rank.le(100)]
 tmap=pr.groupby('ligand').target.apply(set).to_dict();qc=pd.read_csv(E/'Pseudobulk_QC.csv');audit=[];fit_audit=[];keys={};checks=[]
 # Outcomes are re-used unchanged and scored before any new clinical results are inspected.
 for comp in RUNS:
  sub=d[d.comparison.eq(comp)]
  for layer in ['raw','corrected']:
   store={}
   def add(name,df):
    if len(df):store.setdefault(name,[]).append(df)
   for ct in sorted(sub.receiver.unique()):
    print('START',SHORT[comp],layer,ct,flush=True)
    a=np.load(E/f'expression_{layer}_{ct}.npz');X=a['X'];genes=a['genes'];act=a['activation'];valid=a['valid'];ix={g:i for i,g in enumerate(genes)}
    programs=read(E/f'target_program_{layer}_{ct}.csv.gz');mods=read(E/f'modules_{layer}_{ct}.csv.gz');tfs={res:read(E/f'TF_{res}_{layer}_{ct}.csv.gz') for res in ['CollecTRI','DoRothEA']}
    q=qc[qc.receiver.eq(ct)&qc.layer.eq(layer)].set_index('sample_id').reindex(IDS);quality=np.log1p(q[['n_cells','library_size']].to_numpy())
    outcomes=[('TF',res,tf.to_numpy(),list(tf.columns)) for res,tf in tfs.items()]+[('gene','NicheNet',X,list(genes)),('program','NicheNet',programs.to_numpy(),list(programs.columns)),('module','coexpression',mods.to_numpy(),list(mods.columns))]
    # Clinical outcome tests are not conditioned on interaction significance.
    use=cohort(comp)&valid;group=MD.Inflammation1.eq('Inflamed').to_numpy(float)
    # Metadata codes are read from the requested comparison rather than guessed.
    group=(MD.Inflammation1==('Inflamed' if 'Inflamed' in set(MD.Inflammation1) else 'Inflamed')).to_numpy(float)
    s=SPEC.loc[comp];group=(MD[s.field]==(s.denominator if 'Ustekinumab' in comp else s.numerator)).to_numpy(float)
    for cls,res,Y,features in outcomes:
     if not features:continue
     n=int(use.sum());n1=int(group[use].sum());n0=n-n1;N=design(use,comp,False)
     if n>=20 and min(n0,n1)>=5:out,df,nuis=fit_many(Y[use],group[use,None],N,False)
     else:out={k:np.full((1,len(features)),np.nan) for k in ['beta','SE','p','rho','max_leverage']};df=n-np.linalg.matrix_rank(N)-1;nuis=np.linalg.matrix_rank(N)
     tab=pd.DataFrame({k:v[0] for k,v in out.items()});tab['feature']=features;tab['resource']=res;tab['receiver']=ct;tab['n']=n;tab['n_inflamed']=n1;tab['n_noninflamed']=n0;tab['df']=df;add('Receiver_'+cls+'_clinical',tab)
    print('CLINICAL DONE',SHORT[comp],layer,ct,flush=True)
    for sender,ds in sub[sub.receiver.eq(ct)].groupby('sender'):
     ds=ds.reset_index(drop=True);scores=np.column_stack([np.log1p(rna[layer][:,ti[sender],gi[r.ligand]]*rna[layer][:,ti[ct],gi[r.receptor]]) for r in ds.itertuples()])
     use=cohort(comp)&valid&(COUNTS[sender].to_numpy()>=10)&(COUNTS[ct].to_numpy()>=10)&np.isfinite(act)&np.isfinite(quality).all(1)&np.isfinite(scores).all(1)
     n=int(use.sum());n1=int(group[use].sum());n0=n-n1
     base=dict(sender=sender,receiver=ct,n=n,n_inflamed=n1,n_noninflamed=n0)
     for cls,res,Y,features in outcomes:
      if not features:continue
      yidx={g:i for i,g in enumerate(features)}
      selections=[]
      for r in ds.itertuples():
       selected=sorted(rmap.get(r.receptor,set())&set(features)) if cls=='TF' else sorted(tmap.get(r.ligand,set())&set(features)) if cls=='gene' else [r.ligand] if cls=='program' and r.ligand in yidx else features if cls=='module' else []
       selections.append(selected)
       audit.append(dict(comparison=comp,layer=layer,candidate_id=r.candidate_id,feature_id=r.feature_id,analysis=cls,resource=res,eligible_outcomes=len(selected),**base))
      allf=sorted(set().union(*map(set,selections)))
      if not allf:continue
      yy=Y[:,[yidx[g] for g in allf]];fi={g:i for i,g in enumerate(allf)}
      for qlabel,qual in [('coupling',None),('quality',quality)] if cls=='TF' else [('coupling',None)]:
       N=design(use,comp,True,act,qual)
       if n>=20 and min(n0,n1)>=5:out,df,nuis=fit_many(yy[use],scores[use],N)
       else:out={k:np.full((len(ds),len(allf)),np.nan) for k in ['beta','SE','p','rho','max_leverage']};df=n-np.linalg.matrix_rank(N)-1;nuis=np.linalg.matrix_rank(N)
       fit_audit.append(dict(comparison=comp,layer=layer,analysis=cls,model=qlabel,resource=res,nuisance_rank=nuis,df=df,**base))
       for j,r in enumerate(ds.itertuples()):
        ff=selections[j]
        if not ff:continue
        jj=[fi[f] for f in ff];tab=pd.DataFrame({k:v[j,jj] for k,v in out.items()});tab['feature']=ff;tab['candidate_id']=r.candidate_id;tab['feature_id']=r.feature_id;tab['ligand']=r.ligand;tab['receptor']=r.receptor;tab['resource']=res;tab['df']=df
        for k,v in base.items():tab[k]=v
        add('LR_'+cls+'_'+qlabel,tab)
     # Verify recreated scores against original direct means without refitting primary results.
     for j,r in enumerate(ds.itertuples()):
      uv=cohort(comp)&(COUNTS[sender].to_numpy()>=10)&(COUNTS[ct].to_numpy()>=10)&np.isfinite(scores[:,j]);sg=(MD[SPEC.loc[comp].field]==SPEC.loc[comp].numerator).to_numpy()
      if layer=='corrected':checks.append(dict(candidate_id=r.candidate_id,n=int(uv.sum()),original_n=r.n,mean_numerator=float(scores[uv&sg,j].mean()),original_mean_numerator=r.mean_numerator,mean_denominator=float(scores[uv&~sg,j].mean()),original_mean_denominator=r.mean_denominator))
     print('ROUTE DONE',SHORT[comp],layer,sender,ct,flush=True)
    print('TESTED',SHORT[comp],layer,ct,flush=True)
   for name,parts in store.items():
    tab=pd.concat(parts,ignore_index=True);tab['comparison']=comp;tab['layer']=layer;tab['family_size']=len(tab);tab['q_BH']=bh(tab.p);tab['estimable']=np.isfinite(tab.p);tab.to_csv(O/f'tables/parts/{name}__{RUNS.index(comp)}__{layer}.csv.gz',index=False)
    print('FAMILY',SHORT[comp],layer,name,len(tab),'hits',int(tab.q_BH.le(.05).sum()),flush=True)
   del store
 pd.DataFrame(audit).to_csv(O/'validation/Outcome_coverage.csv.gz',index=False);pd.DataFrame(fit_audit).drop_duplicates().to_csv(O/'validation/Model_eligibility.csv',index=False)
 chk=pd.DataFrame(checks);chk.to_csv(O/'validation/Direct_score_reproduction.csv.gz',index=False)
 assert (chk.n==chk.original_n).all();assert np.allclose(chk.mean_numerator,chk.original_mean_numerator,rtol=1e-9,atol=1e-10);assert np.allclose(chk.mean_denominator,chk.original_mean_denominator,rtol=1e-9,atol=1e-10)
 names=sorted(set(p.name.split('__')[0] for p in (O/'tables/parts').glob('*.csv.gz')))
 summaries=[]
 for name in names:
  frames=[pd.read_csv(p) for p in sorted((O/'tables/parts').glob(name+'__*.csv.gz'))];tab=pd.concat(frames,ignore_index=True);tab.to_csv(O/f'tables/{name}.csv.gz',index=False)
  key=['comparison','receiver','resource','feature']+(['candidate_id','feature_id','sender','ligand','receptor'] if name.startswith('LR_') else [])
  paired=tab[tab.layer.eq('raw')].drop(columns='layer').merge(tab[tab.layer.eq('corrected')].drop(columns='layer'),on=key,suffixes=('_raw','_corrected'),validate='one_to_one');paired['paired_BH']=paired.q_BH_raw.le(.05)&paired.q_BH_corrected.le(.05)&(paired.beta_raw*paired.beta_corrected>0);paired.to_csv(O/f'tables/{name}_paired.csv.gz',index=False)
  for comp,g in paired.groupby('comparison'):summaries.append(dict(comparison=comp,analysis=name,hypotheses=len(g),corrected_estimable=int(g.estimable_corrected.sum()),corrected_BH=int(g.q_BH_corrected.le(.05).sum()),paired_BH=int(g.paired_BH.sum())))
 pd.DataFrame(summaries).to_csv(O/'tables/Downstream_summary.csv',index=False)
 dump(O/'analysis_complete.json',{'complete':True,'time':time.strftime('%Y-%m-%d %H:%M:%S'),'contexts':len(d),'primary_results_unchanged':True,'scores_reproduced':True})
 print('ANALYSIS COMPLETE',flush=True)
if __name__=='__main__':main()
