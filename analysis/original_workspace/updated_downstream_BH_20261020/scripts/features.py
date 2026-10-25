from common import *
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA
import networkx as nx
assert (R/'inputs/expression_complete.txt').exists()
net=regulons();net.to_csv(R/'resources/Filtered_regulons.csv',index=False)
pr=pd.read_csv(R/'resources/NicheNet_top250_targets.csv');pr=pr[pr.prior_rank.le(100)&~pr.target.isin(EXCLUDE)]
pd.DataFrame({'gene':sorted(EXCLUDE)}).to_csv(R/'inputs/Downstream_excluded_genes.csv',index=False)
# Receptor-to-TF hypothesis panel is fixed from the frozen signaling prior, without downstream outcomes.
sn=pd.read_csv(R/'resources/signed_network_used.csv.gz');G=nx.DiGraph();G.add_edges_from(zip(sn.source_genesymbol,sn.target_genesymbol));regs=set(net.regulator);pan=[]
for rec in sorted(LR.receptor.unique()):
 reachable=nx.single_source_shortest_path_length(G,rec,cutoff=3) if rec in G else {}
 for tf,depth in sorted(reachable.items()):
  if tf in regs and depth>0:pan.append({'receptor':rec,'regulator':tf,'prior_shortest_distance':depth})
pd.DataFrame(pan,columns=['receptor','regulator','prior_shortest_distance']).to_csv(R/'inputs/Prior_TF_hypothesis_panel.csv',index=False)
coverage=[];members=[];stability=[];targetdict=[];exprchecks=[];rng=np.random.default_rng(20261019)
for ct in TYPES:
 raw=read(R/f'inputs/logCPM_raw_{ct}.csv.gz');cor=read(R/f'inputs/logCPM_corrected_{ct}.csv.gz');valid=(COUNTS[ct].to_numpy()>=10)&np.isfinite(raw).all(1)&np.isfinite(cor).all(1)
 eligible=((raw.loc[valid]>1).mean(0)>=.2)&((cor.loc[valid]>1).mean(0)>=.2)&(raw.loc[valid].std()>1e-6)&(cor.loc[valid].std()>1e-6)&~raw.columns.isin(EXCLUDE);genes=raw.columns[eligible].to_numpy();ix={g:i for i,g in enumerate(genes)}
 exprchecks.append(dict(receiver=ct,patients_ge10=int(valid.sum()),eligible_genes=len(genes),excluded_genes_in_outcomes=len(set(genes)&EXCLUDE)))
 t=pr[pr.target.isin(genes)];ng=t.groupby('ligand').target.nunique();ligands=sorted(ng[ng>=10].index);weights=np.zeros((len(genes),len(ligands)))
 for j,l in enumerate(ligands):
  a=t[t.ligand.eq(l)];weights[[ix[g] for g in a.target],j]=a.weight/a.weight.sum();targetdict.extend([dict(receiver=ct,ligand=l,target=q.target,weight=q.weight,prior_rank=q.prior_rank) for q in a.itertuples()])
 data={}
 for layer,full in [('raw',raw),('corrected',cor)]:
  X=full[genes].to_numpy();act=np.full(len(IDS),np.nan);act[valid]=zscore(full.loc[valid,ACT].to_numpy()).mean(1);prog=np.full((len(IDS),len(ligands)),np.nan);prog[valid]=zscore(X[valid])@weights
  np.savez_compressed(R/f'inputs/expression_{layer}_{ct}.npz',X=X,genes=genes.astype(str),valid=valid,activation=act)
  write_matrix(prog,ligands,R/f'inputs/target_program_{layer}_{ct}.csv.gz')
  for res in ['CollecTRI','DoRothEA']:
   sc,rr,cov,w=ulm(X[valid],genes,net[net.resource.eq(res)]);a=np.full((len(IDS),len(rr)),np.nan);a[valid]=sc;write_matrix(a,rr,R/f'inputs/TF_{res}_{layer}_{ct}.csv.gz');coverage.extend([dict(receiver=ct,layer=layer,resource=res,regulator=r,targets=int(cov[r]),eligible=cov[r]>=10) for r in cov.index])
  data[layer]=X
 # Modules share a fixed corrected-layer membership; uncertainty does not imply full reclustering stability.
 ii=np.argsort(np.var(data['corrected'][valid],axis=0))[-min(1500,len(genes)):];gs=genes[ii];zc=zscore(data['corrected'][valid][:,ii]);zr=zscore(data['raw'][valid][:,ii]);corr=np.clip(np.corrcoef(zc,rowvar=False),-1,1);dist=np.maximum(0,1-corr);np.fill_diagonal(dist,0);labs=fcluster(linkage(squareform(dist,checks=False),method='average'),20,criterion='maxclust');scores={'raw':{},'corrected':{}}
 for lab in sorted(set(labs)):
  jj=np.flatnonzero(labs==lab)
  if len(jj)<20:continue
  mod=f'{ct}_M{lab:02d}';x=zc[:,jj];pc=PCA(n_components=1,svd_solver='full').fit(x);w=pc.components_[0];v=x@w
  if np.corrcoef(v,x.mean(1))[0,1]<0:w=-w;v=-v
  vr=zr[:,jj]@w;adj=((1+corr[np.ix_(jj,jj)])/2)**6;np.fill_diagonal(adj,0);conn=adj.sum(1);km=np.corrcoef(np.column_stack([x,v]),rowvar=False)[:-1,-1];freq=np.zeros(len(jj));boot=[]
  for b in range(100):
   ids=rng.integers(0,len(x),len(x));rr=zscore(x[ids]).T@zscore(v[ids])/(len(ids)-1);freq[np.argsort(abs(rr))[-min(10,len(jj)):]]+=1;boot.append(np.median(rr))
  for j,g in enumerate(gs[jj]):members.append(dict(receiver=ct,module=mod,gene=g,PC_loading=w[j],signed_connectivity=conn[j],module_membership_r=km[j],hub_top10_bootstrap_frequency=freq[j]/100))
  tr=np.triu_indices(len(jj),1);rc=np.corrcoef(zr[:,jj],rowvar=False);stability.append(dict(receiver=ct,module=mod,genes=len(jj),patients=len(x),variance_explained=float(pc.explained_variance_ratio_[0]),ambient_score_rho=stats.spearmanr(v,vr).statistic,ambient_adjacency_rho=stats.spearmanr(corr[np.ix_(jj,jj)][tr],rc[tr]).statistic,bootstrap_median_membership_low=np.quantile(boot,.025),bootstrap_median_membership_high=np.quantile(boot,.975)))
  for layer,sc in [('raw',vr),('corrected',v)]:a=np.full(len(IDS),np.nan);a[valid]=sc;scores[layer][mod]=a
 for layer in scores:write_matrix(pd.DataFrame(scores[layer]).to_numpy(),list(scores[layer]),R/f'inputs/modules_{layer}_{ct}.csv.gz')
 print('FEATURES',ct,'patients',valid.sum(),'genes',len(genes),'programs',len(ligands),'modules',len(scores['raw']),flush=True)
pd.DataFrame(coverage).to_csv(R/'validation/TF_coverage.csv',index=False);pd.DataFrame(exprchecks).to_csv(R/'validation/Expression_eligibility.csv',index=False)
pd.DataFrame(targetdict).to_csv(R/'inputs/Target_program_dictionary.csv',index=False);pd.DataFrame(members).to_csv(R/'tables/Gene_module_membership_and_hubs.csv',index=False);pd.DataFrame(stability).to_csv(R/'tables/Gene_module_stability.csv',index=False)
(R/'logs/features_complete.txt').write_text('Complete')
