from run_therapy_downstream_20261023 import *
import zipfile
assert (O/'analysis_complete.json').exists()
def tab(n):return pd.read_csv(O/f'tables/{n}_paired.csv.gz')
d=pd.read_csv(O/'inputs/Complete_direct_contexts.csv.gz');direct=d[['candidate_id','comparison','q_BH','both_layers_BH_same_direction','display_effect','display_CI95_low','display_CI95_high','same_gene','same_population','broad_residual_annotation']].rename(columns={'q_BH':'direct_q_BH','both_layers_BH_same_direction':'direct_paired_BH'})
tf=tab('LR_TF_coupling');qual=tab('LR_TF_quality');keys=['candidate_id','comparison','resource','feature']
qcols=keys+['paired_BH','q_BH_raw','q_BH_corrected','beta_raw','beta_corrected'];tf=tf.merge(qual[qcols],on=keys,suffixes=('','_quality'),validate='one_to_one')
tf['quality_paired_support']=tf.paired_BH&tf.paired_BH_quality&(tf.beta_raw*tf.beta_raw_quality>0)&(tf.beta_corrected*tf.beta_corrected_quality>0)
ag=tf[tf.quality_paired_support].groupby(['candidate_id','comparison','feature']).agg(resources=('resource','nunique'),low=('beta_corrected','min'),high=('beta_corrected','max')).reset_index();ag['strict_TF']=ag.resources.eq(2)&((ag.low>0)|(ag.high<0))
tf=tf.merge(ag[['candidate_id','comparison','feature','strict_TF']],on=['candidate_id','comparison','feature'],how='left');tf['strict_TF']=tf.strict_TF.fillna(False).astype(bool)
clinical=tab('Receiver_TF_clinical');clcols=['comparison','receiver','resource','feature','q_BH_raw','q_BH_corrected','paired_BH','beta_raw','beta_corrected']
tf=tf.merge(clinical[clcols].rename(columns={k:'clinical_'+k for k in clcols[4:]}),on=clcols[:4],how='left',validate='many_to_one')
tf=tf.merge(direct,on=['candidate_id','comparison'],validate='many_to_one');tf['direct_and_paired_coupling']=tf.direct_q_BH.le(.05)&tf.paired_BH
tf.to_csv(O/'tables/TF_evidence_flags.csv.gz',index=False)
reg=pd.read_csv(B/'resources/Filtered_regulons.csv');gc=tab('LR_gene_coupling');gcl=tab('Receiver_gene_clinical');gs=['comparison','receiver','feature'];gc=gc.merge(gcl[gs+['q_BH_raw','q_BH_corrected','paired_BH','beta_raw','beta_corrected']].rename(columns={k:'clinical_'+k for k in ['q_BH_raw','q_BH_corrected','paired_BH','beta_raw','beta_corrected']}),on=gs,how='left',validate='many_to_one').merge(direct,on=['candidate_id','comparison']);gc.to_csv(O/'tables/Gene_evidence_flags.csv.gz',index=False)
for cls in ['program','module']:
 x=tab('LR_'+cls+'_coupling');xc=tab('Receiver_'+cls+'_clinical');k=['comparison','receiver','feature'];x=x.merge(xc[k+['q_BH_raw','q_BH_corrected','paired_BH','beta_raw','beta_corrected']].rename(columns={v:'clinical_'+v for v in ['q_BH_raw','q_BH_corrected','paired_BH','beta_raw','beta_corrected']}),on=k,how='left',validate='many_to_one').merge(direct,on=['candidate_id','comparison']);x.to_csv(O/f'tables/{cls.capitalize()}_evidence_flags.csv.gz',index=False)
# Supported TF-target intersections are not represented as measured TF -> gene effects.
drivers=[]
gby={cid:g for cid,g in gc[gc.q_BH_corrected.le(.05)].groupby('candidate_id')}
rby={(tfname,res):g for (tfname,res),g in reg.groupby(['regulator','resource'])}
for (cid,comp,res,tfn),tt in tf[tf.q_BH_corrected.le(.05)].groupby(keys):
 a=tt.iloc[0]
 if cid not in gby or (tfn,res) not in rby:continue
 gg=gby[cid];rg=rby[tfn,res];g=gg.merge(rg,left_on='feature',right_on='gene')
 for r in g.itertuples():drivers.append(dict(candidate_id=cid,comparison=comp,resource=res,TF=tfn,gene=r.gene,regulon_sign=r.weight,TF_rho=a.rho_corrected,TF_q=a.q_BH_corrected,TF_paired=a.paired_BH,TF_strict=a.strict_TF,gene_rho=r.rho_corrected,gene_q=r.q_BH_corrected,gene_paired=r.paired_BH,gene_clinical_beta=r.clinical_beta_corrected,gene_clinical_q=r.clinical_q_BH_corrected,sign_consistent=r.weight*np.sign(a.rho_corrected)*np.sign(r.rho_corrected)>0,direct_q=a.direct_q_BH,direct_paired=a.direct_paired_BH,ligand=a.ligand,receptor=a.receptor,sender=a.sender,receiver=a.receiver,evidence='curated TF-target edge plus separate interaction-TF and interaction-gene associations'))
dr=pd.DataFrame(drivers);dr.to_csv(O/'tables/TF_target_supported_intersections.csv.gz',index=False)
# Receptor-to-TF paths are reconstructed in expressed receiver genes, only for corrected-supported links.
sn=pd.read_csv(B/'resources/signed_network_used.csv.gz');paths=[];pathaudit=[]
for ct in sorted(tf.receiver.unique()):
 raw=read(E/f'logCPM_raw_{ct}.csv.gz');cor=read(E/f'logCPM_corrected_{ct}.csv.gz');use=COUNTS[ct].to_numpy()>=10;expressed=set(raw.columns[((raw.loc[use]>1).mean(0)>=.2)&((cor.loc[use]>1).mean(0)>=.2)])
 nn=sn[sn.source_genesymbol.isin(expressed)&sn.target_genesymbol.isin(expressed)];G=nx.DiGraph()
 for a in nn.sort_values(['source_genesymbol','target_genesymbol']).itertuples():G.add_edge(a.source_genesymbol,a.target_genesymbol,sign=int(a.sign),references=str(a.references))
 cache={}
 select=tf[tf.receiver.eq(ct)&tf.direct_q_BH.le(.05)&tf.q_BH_corrected.le(.05)].sort_values(['strict_TF','paired_BH','q_BH_corrected'],ascending=[False,False,True]).drop_duplicates(['candidate_id','feature'])
 for a in select.itertuples():
  key=(a.receptor,a.feature)
  if key not in cache:
   pp=[]
   if a.receptor in G and a.feature in G:
    for p in nx.all_simple_paths(G,a.receptor,a.feature,cutoff=3):
     pp.append(p)
     if len(pp)>=200:break
   cache[key]=sorted(pp,key=lambda p:(len(p),'|'.join(p)))
  pp=cache[key];pathaudit.append(dict(candidate_id=a.candidate_id,comparison=a.comparison,TF=a.feature,receiver=ct,paths=len(pp),cap_hit=len(pp)>=200))
  for p in pp:
   paths.append(dict(candidate_id=a.candidate_id,comparison=a.comparison,TF=a.feature,receiver=ct,path='|'.join(p),prior_sign=int(np.prod([G[u][v]['sign'] for u,v in zip(p[:-1],p[1:])])),references='|'.join(G[u][v]['references'] for u,v in zip(p[:-1],p[1:])),edge_type='prior only; no measured signaling'))
pd.DataFrame(paths).to_csv(O/'tables/Expressed_receptor_TF_paths.csv.gz',index=False);pd.DataFrame(pathaudit).to_csv(O/'validation/Expressed_path_coverage.csv',index=False)
# Full Reactome families include all eligible terms, zero overlaps and both signs.
with zipfile.ZipFile(B/'resources/ReactomePathways.gmt.zip') as z:txt=z.read(next(n for n in z.namelist() if n.endswith('.gmt'))).decode()
sets={}
for line in txt.splitlines():a=line.split('\t');sets[a[0]]=(a[1],set(a[2:]))
cache={};es=[]
for (comp,cid),g in gc.groupby(['comparison','candidate_id'],sort=False):
 bg=frozenset(g.loc[g.estimable_raw&g.estimable_corrected,'feature']);a=g.iloc[0]
 if bg not in cache:cache[bg]=[(name,pid,ss&bg) for name,(pid,ss) in sets.items() if 5<=len(ss&bg)<=500]
 terms=cache[bg]
 for sign in [1,-1]:
  fg=set(g.loc[g.paired_BH&(g.rho_corrected*sign>0),'feature']);over=np.array([len(fg&s) for _,_,s in terms]);size=np.array([len(s) for _,_,s in terms]);p=stats.hypergeom.sf(over-1,len(bg),size,len(fg)) if terms else []
  for j,(term,pid,ss) in enumerate(terms):es.append(dict(comparison=comp,candidate_id=cid,receiver=a.receiver,ligand=a.ligand,receptor=a.receptor,sender=a.sender,direction=sign,term=term,pathway_id=pid,overlap=int(over[j]),foreground_genes=len(fg),background_genes=len(bg),set_genes=len(ss),p=p[j],genes='|'.join(sorted(fg&ss))))
en=pd.DataFrame(es)
if len(en):
 en['q_BH']=en.groupby('comparison').p.transform(lambda p:bh(p.to_numpy()));en['family_size']=en.groupby('comparison').p.transform('size')
en.to_csv(O/'tables/Target_Reactome_enrichment.csv.gz',index=False)
summary=[]
for comp in RUNS:
 z=tf[tf.comparison.eq(comp)&tf.direct_q_BH.le(.05)];c=gc[gc.comparison.eq(comp)&gc.direct_q_BH.le(.05)]
 row=dict(comparison=comp,direct_contexts=int(d[d.comparison.eq(comp)].q_BH.le(.05).sum()),TF_covered_contexts=z.candidate_id.nunique(),TF_corrected_context_links=len(z[z.q_BH_corrected.le(.05)].drop_duplicates(['candidate_id','feature'])),TF_paired_context_links=len(z[z.paired_BH].drop_duplicates(['candidate_id','feature'])),TF_strict_context_links=len(z[z.strict_TF].drop_duplicates(['candidate_id','feature'])),paired_gene_links=int(c.paired_BH.sum()),paired_gene_contexts=c[c.paired_BH].candidate_id.nunique(),strict_TFs='|'.join(sorted(z.loc[z.strict_TF,'feature'].unique())))
 for cls in ['Program','Module']:
  x=pd.read_csv(O/f'tables/{cls}_evidence_flags.csv.gz');x=x[x.comparison.eq(comp)&x.direct_q_BH.le(.05)];row[cls.lower()+'_paired_links']=int(x.paired_BH.sum())
 if len(dr):
  v=dr[dr.comparison.eq(comp)&dr.direct_q.le(.05)&dr.TF_paired&dr.gene_paired&dr.sign_consistent];row['paired_TF_gene_intersections']=len(v.drop_duplicates(['candidate_id','TF','gene']))
 summary.append(row)
pd.DataFrame(summary).to_csv(O/'tables/Direct_discovery_downstream_summary.csv',index=False)
for name in ['TF_evidence_flags','Gene_evidence_flags','Program_evidence_flags','Module_evidence_flags']:
 x=pd.read_csv(O/f'tables/{name}.csv.gz');x=x[x.direct_q_BH.le(.05)&x.q_BH_corrected.le(.05)];x.sort_values(['comparison','q_BH_corrected']).to_csv(O/f'source_data/Significant_{name}.csv',index=False)
for h in json.loads((O/'validation/Source_hashes.json').read_text()):assert digest(h['path'])==h['sha256'],h['path']
dump(O/'evidence_complete.json',{'complete':True,'source_hashes_unchanged':True,'summary':summary})
print(pd.DataFrame(summary).to_string(index=False));print('EVIDENCE COMPLETE')
