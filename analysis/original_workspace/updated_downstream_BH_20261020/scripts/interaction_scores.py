from common import *
lr=ED.drop_duplicates(['ligand','receptor']).reset_index(drop=True)
genes=sorted(set(lr.ligand)|set(lr.receptor));types=COUNTS.columns.tolist()
gi={g:i for i,g in enumerate(genes)};ti={t:i for i,t in enumerate(types)}
li=np.array([gi[g] for g in lr.ligand]);ri=np.array([gi[g] for g in lr.receptor])
means={};fr={}
for layer in ['raw','corrected']:
 a=np.zeros((len(IDS),len(types),len(genes)));f=np.zeros_like(a)
 for i,pid in enumerate(IDS):
  d=pd.read_csv(R/f'inputs/patient_expression/{pid}_{layer}.csv.gz')
  for ct,g in d.groupby('broad'):
   g=g.set_index('gene').reindex(genes)
   assert g.mean_normalized.notna().all()
   a[i,ti[ct]]=g.mean_normalized
   f[i,ti[ct]]=g.fraction
 means[layer]=a;fr[layer]=f
np.savez_compressed(R/'inputs/RNA_expression_layers.npz',raw=means['raw'],corrected=means['corrected'],genes=np.array(genes),populations=np.array(types),patients=np.array(IDS))
definitions=[]
for comp in CC.comparison.unique():
 use=cohort(comp);y=MD[SPEC.loc[comp].field].eq(SPEC.loc[comp].numerator).to_numpy()
 candidates=CC[CC.comparison.eq(comp)]
 scores={l:{} for l in means}
 for c in candidates.itertuples():
  s,t=ti[c.sender],ti[c.receiver];ok=use&(COUNTS[c.sender].to_numpy()>=10)&(COUNTS[c.receiver].to_numpy()>=10)
  present=(fr['raw'][:,s,li]>=.05)&(fr['raw'][:,t,ri]>=.05)
  eligible=(present[ok&y].mean(0)>=.5)|(present[ok&~y].mean(0)>=.5)
  definitions.append(dict(candidate_id=c.candidate_id,comparison=comp,feature=c.feature,components=int(eligible.sum()),patients=int(ok.sum()),eligible_LR_identities=';'.join((lr.ligand+'|||'+lr.receptor)[eligible])))
  for layer,a in means.items():
   score=np.full(len(IDS),np.nan)
   if eligible.any():score[ok]=np.log1p(a[ok,s][:,li[eligible]]*a[ok,t][:,ri[eligible]]).mean(1)
   scores[layer][c.feature]=score
 for layer,score in scores.items():pd.DataFrame(score,index=IDS).to_csv(R/f'inputs/{comp}_cell_cell_{layer}.csv.gz',index_label='sample_id')
pd.DataFrame(definitions).to_csv(R/'inputs/Cell_cell_score_definitions.csv',index=False)
print('Rebuilt endpoint expression and frozen cellular scores for',len(CC),'routes',flush=True)
