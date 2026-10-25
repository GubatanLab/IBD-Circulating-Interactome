from run_therapy_downstream_20261023 import *
T=W/'therapy_three_ratio_downstream_20261023'
assert (T/'fit_complete.json').exists(),'Complete the fits before integration'
summary=[];top=[];scope_counts=[];dual=[];special=[]
classes=['TF','gene','program','module'];key=['candidate_id','feature','resource']
nums=['beta','SE','p','rho','max_leverage','n','n_inflamed','n_noninflamed','df','family_size','q_BH','estimable']
direct_flags=pd.read_csv(O/'inputs/Complete_direct_contexts.csv.gz')[['candidate_id','raw_q_BH','both_layers_BH_same_direction','broad_residual_annotation','same_gene','same_population']].rename(columns={'raw_q_BH':'direct_raw_q_BH','both_layers_BH_same_direction':'direct_paired_BH'})
for comp in RUNS:
 for cls in classes:
  c=pd.read_csv(T/f'tables/model_fits/{SHORT[comp]}_{cls}_corrected.csv.gz');r=pd.read_csv(T/f'tables/model_fits/{SHORT[comp]}_{cls}_raw.csv.gz')
  z=c.drop(columns='layer').rename(columns={v:v+'_corrected' for v in nums}).merge(r[key+nums].rename(columns={v:v+'_raw' for v in nums}),on=key,validate='one_to_one')
  assert len(z)==len(c)==len(r)
  z=z.merge(direct_flags,on='candidate_id',validate='many_to_one')
  for layer in ['raw','corrected']:
   old=pd.read_csv(O/f'tables/parts/LR_{cls}_coupling__{RUNS.index(comp)}__{layer}.csv.gz')
   fields=['beta','SE','q_BH','rho','df','max_leverage','estimable'];z=z.merge(old[key+fields].rename(columns={f:'primary_'+f+'_'+layer for f in fields}),on=key,validate='one_to_one')
  z['corrected_BH']=z.q_BH_corrected.le(.05);z['raw_BH']=z.q_BH_raw.le(.05);z['same_sign']=z.beta_raw*z.beta_corrected>0
  z['paired_BH']=z.corrected_BH&z.raw_BH&z.same_sign
  z['primary_corrected_BH']=z.primary_q_BH_corrected.le(.05);z['primary_raw_BH']=z.primary_q_BH_raw.le(.05)
  z['primary_paired_BH']=z.primary_corrected_BH&z.primary_raw_BH&(z.primary_beta_raw*z.primary_beta_corrected>0)
  z['direct_BH']=z.direct_q_BH.le(.05);z['new_paired_not_primary']=z.paired_BH&~z.primary_paired_BH;z['lost_primary_paired']=z.primary_paired_BH&~z.paired_BH
  z['paired_both_models_same_sign']=z.paired_BH&z.primary_paired_BH&(z.beta_corrected*z.primary_beta_corrected>0)
  z['model']='three_major_population_ratios';z.to_csv(T/f'tables/{SHORT[comp]}_{cls}_paired_and_primary.csv.gz',index=False)
  for scope,g in [('all_contexts',z),('direct_BH_contexts',z[z.direct_BH])]:
   ids=['candidate_id','feature'];count=lambda flag:len(g[g[flag]].drop_duplicates(ids));keys_for=lambda flag:set(map(tuple,g.loc[g[flag],ids].drop_duplicates().to_numpy()))
   newset=keys_for('paired_BH');oldset=keys_for('primary_paired_BH')
   summary.append(dict(comparison=comp,analysis=cls,scope=scope,full_family_size=len(z),tested_rows=len(g),covered_contexts=g.candidate_id.nunique(),corrected_estimable_rows=int(g.estimable_corrected.sum()),raw_estimable_rows=int(g.estimable_raw.sum()),corrected_BH_links=count('corrected_BH'),raw_BH_links=count('raw_BH'),paired_BH_links=count('paired_BH'),paired_contexts=g[g.paired_BH].candidate_id.nunique(),primary_corrected_BH_links=count('primary_corrected_BH'),primary_raw_BH_links=count('primary_raw_BH'),primary_paired_BH_links=count('primary_paired_BH'),retained_paired_links=len(newset&oldset),gained_paired_links=len(newset-oldset),lost_paired_links=len(oldset-newset),paired_same_resource_same_direction_both_models=count('paired_both_models_same_sign'),paired_sign_discordant_rows=int((g.corrected_BH&g.raw_BH&~g.same_sign).sum()),median_n=g.n_corrected.median(),min_n=g.n_corrected.min(),max_n=g.n_corrected.max(),median_df=g.df_corrected.median(),primary_median_df=g.primary_df_corrected.median(),median_max_leverage=g.max_leverage_corrected.median(),primary_median_max_leverage=g.primary_max_leverage_corrected.median()))
  d=z[z.direct_BH].copy();d.to_csv(T/f'source_data/{SHORT[comp]}_{cls}_direct_discovery_contexts.csv.gz',index=False)
  stable=d[d.paired_BH].copy();stable['worst_layer_q']=stable[['q_BH_corrected','q_BH_raw']].max(axis=1);stable['minimum_abs_rho']=stable[['rho_corrected','rho_raw']].abs().min(axis=1)
  stable.sort_values(['worst_layer_q','minimum_abs_rho'],ascending=[True,False]).to_csv(T/f'source_data/{SHORT[comp]}_{cls}_paired_links.csv.gz',index=False)
  display=stable.sort_values(['worst_layer_q','minimum_abs_rho'],ascending=[True,False]).drop_duplicates(['candidate_id','feature']).head(12).copy();display['analysis']=cls;top.append(display)
  if cls=='TF':
   for scope,h in [('all_contexts',z),('direct_BH_contexts',d)]:
    g=h[h.paired_BH].copy();g['sgn']=np.sign(g.beta_corrected)
    ag=g.groupby(['candidate_id','feature']).agg(n_resources=('resource','nunique'),signs=('sgn','nunique'))
    dual.append(dict(comparison=comp,scope=scope,dual_resource_paired_TF_links=int(((ag.n_resources==2)&(ag.signs==1)).sum()),definition='Both TF resources pass raw/corrected BH with concordant signs. No additional quality-adjusted model required, unlike the primary stringent tier.'))
   special.append(d[d.feature_id.isin(['T|T|TGFB1|TGFBR1','T|T|HMGB1|CXCR4','B|T|HMGB1|CXCR4','B|NK|CD22|PTPRC'])&d.feature.isin(['SMAD3','HIF1A','FOXO1','FOXO3','FOXO4'])])
  print('INTEGRATED',SHORT[comp],cls,flush=True)
ss=pd.DataFrame(summary);ss.to_csv(T/'tables/Support_summary.csv',index=False)
pd.DataFrame(dual).to_csv(T/'tables/TF_dual_resource_summary.csv',index=False)
pd.concat(top,ignore_index=True).to_csv(T/'tables/Top_paired_links_by_stratum.csv',index=False)
pd.concat(special,ignore_index=True).to_csv(T/'tables/Selected_mechanism_comparisons.csv',index=False)
direct=ss[ss.scope.eq('direct_BH_contexts')]
expected={'TF':[1,0,0,806],'gene':[1,0,0,669],'program':[0,0,0,14],'module':[0,0,0,233]}
for cls,values in expected.items():assert direct[direct.analysis.eq(cls)].set_index('comparison').loc[RUNS].primary_paired_BH_links.tolist()==values
for comp,tf,gene in [(RUNS[1],210,191),(RUNS[2],0,2)]:
 s=direct[direct.comparison.eq(comp)].set_index('analysis');assert s.loc['TF','paired_BH_links']==tf and s.loc['gene','paired_BH_links']==gene
compact=[]
for comp in RUNS:
 g=direct[direct.comparison.eq(comp)].set_index('analysis');row={'stratum':SHORT[comp]}
 for cls in classes:
  for key in ['primary_paired_BH_links','corrected_BH_links','raw_BH_links','paired_BH_links','retained_paired_links','gained_paired_links','lost_paired_links']:row[cls+'_'+key]=int(g.loc[cls,key])
 compact.append(row)
pd.DataFrame(compact).to_csv(T/'tables/Manuscript_context_support_summary.csv',index=False)
shutil.copy2(__file__,T/'scripts'/Path(__file__).name)
dump(T/'integration_complete.json',{'complete':True,'primary_counts_reproduced':True,'diagnostic_counts_reproduced':True})
print(direct[['comparison','analysis','primary_paired_BH_links','corrected_BH_links','raw_BH_links','paired_BH_links','retained_paired_links','gained_paired_links','lost_paired_links']].to_string(index=False))
