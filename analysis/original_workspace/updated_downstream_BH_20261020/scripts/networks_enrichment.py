from common import *
import networkx as nx,zipfile
assert (R/'logs/analysis_complete.txt').exists()
def table(n):return pd.read_csv(R/'tables'/f'{n}.csv.gz')
for prefix,space in [('CCI','cell_cell'),('LR','ligand_receptor')]:
 a=table(prefix+'_TF_coupling_paired');b=table(prefix+'_TF_quality_paired');k=['candidate_id','comparison','resource','feature'];b=b[k+['robust_BH','beta_SD_raw','beta_SD_corrected','q_BH_raw','q_BH_corrected']]
 d=a.merge(b,on=k,suffixes=('','_quality'),validate='one_to_one');d['primary_quality_robust']=d.robust_BH&d.robust_BH_quality&(d.beta_SD_raw*d.beta_SD_raw_quality>0)&(d.beta_SD_corrected*d.beta_SD_corrected_quality>0)
 kk=['candidate_id','comparison','feature'];ag=d[d.primary_quality_robust].groupby(kk).agg(resources=('resource','nunique'),minimum_beta=('beta_SD_corrected','min'),maximum_beta=('beta_SD_corrected','max')).reset_index();ag['both_resources_quality_concordant']=ag.resources.eq(2)&((ag.minimum_beta>0)|(ag.maximum_beta<0))
 d=d.merge(ag[kk+['both_resources_quality_concordant']],on=kk,how='left');d['both_resources_quality_concordant']=d.both_resources_quality_concordant.fillna(False).astype(bool);d.to_csv(R/space/'TF_evidence_flags.csv.gz',index=False)
 print('TF FLAGS',space,len(d),'paired',d.robust_BH.sum(),'both resources+quality',ag.both_resources_quality_concordant.sum(),flush=True)
# Every network row distinguishes inferred statistical coupling and curated path support.
tf=pd.read_csv(R/'ligand_receptor/TF_evidence_flags.csv.gz');net=pd.read_csv(R/'resources/signed_network_used.csv.gz');reg=pd.read_csv(R/'resources/Filtered_regulons.csv');gc=table('LR_gene_coupling_paired');pg=table('LR_program_coupling_paired');paths=[];edges=[];drivers=[];reviews=[];audit=[]
for ct in TYPES:
 raw=read(R/f'inputs/logCPM_raw_{ct}.csv.gz');cor=read(R/f'inputs/logCPM_corrected_{ct}.csv.gz');v=COUNTS[ct]>=10;expressed=set(raw.columns[((raw.loc[v]>1).mean(0)>=.2)&((cor.loc[v]>1).mean(0)>=.2)])
 nn=net[net.source_genesymbol.isin(expressed)&net.target_genesymbol.isin(expressed)];G=nx.DiGraph()
 for a in nn.sort_values(['source_genesymbol','target_genesymbol']).itertuples():G.add_edge(a.source_genesymbol,a.target_genesymbol,sign=int(a.sign),sources=str(a.sources),references=str(a.references))
 cache={}
 for (cid,comp,tfname),d in tf[tf.receiver_raw.eq(ct)&tf.robust_BH].groupby(['candidate_id','comparison','feature']):
  best=d.sort_values(['both_resources_quality_concordant','primary_quality_robust','q_BH_corrected'],ascending=[False,False,True]).iloc[0];rec=best.receptor_raw;lig=best.ligand_raw;sgn=int(np.sign(best.beta_SD_corrected));key=(rec,tfname)
  if key not in cache:
   pp=[]
   if rec in G and tfname in G:
    for p in nx.all_simple_paths(G,rec,tfname,cutoff=3):
     sign=int(np.prod([G[u][v]['sign'] for u,v in zip(p[:-1],p[1:])]));pp.append((p,sign))
     if len(pp)>=200:break
   cache[key]=pp
  pp=cache[key];audit.append(dict(candidate_id=cid,comparison=comp,receptor=rec,regulator=tfname,paths=len(pp),cap_hit=len(pp)>=200))
  common=dict(candidate_id=cid,comparison=comp,ligand=lig,receptor=rec,sender=best.sender_raw,receiver=ct,regulator=tfname,strict_TF=bool(best.both_resources_quality_concordant),patient_robust=bool(best.patient_robust_raw),native_strict=bool(best.native_strict_raw))
  for p,sign in pp:paths.append(dict(**common,path='|'.join(p),length=len(p)-1,path_sign=sign,coupling_sign=sgn,compatible_positive_input=sign==sgn,compatible_negative_input=-sign==sgn))
  for inp in [1,-1]:
   compatible=sorted([(p,s) for p,s in pp if s*inp==sgn],key=lambda q:(len(q[0]),'|'.join(q[0])))
   if compatible:
    p,sign=compatible[0]
    for u,v in zip(p[:-1],p[1:]):edges.append(dict(**common,receptor_input_scenario=inp,source=u,target=v,sign=G[u][v]['sign'],sources=G[u][v]['sources'],references=G[u][v]['references'],evidence='curated prior; not measured signaling'))
  gg=gc[gc.candidate_id.eq(cid)&gc.robust_BH];rg=reg[reg.regulator.eq(tfname)&reg.resource.eq(best.resource)];dd=gg.merge(rg,left_on='feature',right_on='gene')
  for a in dd.itertuples():drivers.append(dict(**common,target=a.gene,resource=best.resource,TF_target_sign=a.weight,target_rho_raw=a.partial_rho_raw,target_rho_corrected=a.partial_rho_corrected,target_q_raw=a.q_BH_raw,target_q_corrected=a.q_BH_corrected,sign_consistent_with_TF=a.weight*sgn*np.sign(a.partial_rho_corrected)>0))
  prg=pg[pg.candidate_id.eq(cid)];reviews.append(dict(**common,resource=best.resource,raw_rho=best.partial_rho_raw,corrected_rho=best.partial_rho_corrected,raw_q=best.q_BH_raw,corrected_q=best.q_BH_corrected,prior_paths=len(pp),shared_supported_target_genes=len(dd),target_program_robust=bool(len(prg) and prg.robust_BH.any())))
 print('NETWORKS',ct,flush=True)
for rows,name in [(paths,'Receptor_TF_paths'),(edges,'Representative_network_edges'),(drivers,'TF_target_drivers'),(reviews,'Mechanistic_evidence')]:
 pd.DataFrame(rows,columns=None if rows else ['candidate_id','comparison','receiver','regulator']).to_csv(R/'ligand_receptor'/f'{name}.csv.gz',index=False)
pd.DataFrame(audit,columns=None if audit else ['candidate_id','comparison','paths','cap_hit']).to_csv(R/'validation/Network_path_enumeration.csv',index=False)
H=nx.MultiDiGraph()
for a in edges:H.add_edge(a['source'],a['target'],**{k:str(v) for k,v in a.items() if k not in ['source','target']})
nx.write_graphml(H,R/'ligand_receptor/Receptor_TF_network.graphml')
# Reactome enrichment uses the actual tested-gene background for every candidate.
with zipfile.ZipFile(R/'resources/ReactomePathways.gmt.zip') as z:txt=z.read(next(n for n in z.namelist() if n.endswith('.gmt'))).decode()
sets={};ids={}
for line in txt.splitlines():a=line.split('\t');sets[a[0]]=set(a[2:]);ids[a[0]]=a[1]
enrichment_cache={}
def enrich(fg,bg,info,source_sets=sets,resource='Reactome'):
 rows=[];key=(resource,info.get('receiver',''),frozenset(bg))
 if key not in enrichment_cache:enrichment_cache[key]=[(term,ss&bg) for term,ss in source_sets.items() if 5<=len(ss&bg)<=500]
 for term,s in enrichment_cache[key]:
  a=len(fg&s);b=len(fg-s);c=len(s-fg);d=len(bg-(fg|s))
  if a==0:od=float('nan') if b*c==0 else 0.;p=1.
  else:od,p=stats.fisher_exact([[a,b],[c,d]],alternative='greater')
  rows.append(dict(**info,resource=resource,term=term,pathway_id=ids.get(term,''),overlap=a,foreground_genes=len(fg),background_genes=len(bg),set_genes=len(s),odds_ratio=od,p=p,genes=';'.join(sorted(fg&s))))
 return rows
for prefix,space in [('CCI','cell_cell'),('LR','ligand_receptor')]:
 g=table(prefix+'_gene_coupling_paired');out=[]
 for (cid,comp),d in g.groupby(['candidate_id','comparison']):
  bg=set(d.loc[d.estimable_raw&d.estimable_corrected,'feature'])
  for sign in [1,-1]:
   fg=set(d.loc[d.robust_BH&(d.beta_SD_corrected*sign>0),'feature']);out.extend(enrich(fg,bg,dict(candidate_id=cid,comparison=comp,receiver=d.receiver_raw.iloc[0],direction=sign)))
 df=pd.DataFrame(out)
 if len(df):df['q_BH']=bh(df.p)
 else:df=pd.DataFrame(columns=['candidate_id','comparison','term','p','q_BH'])
 df.to_csv(R/space/'Downstream_Reactome_enrichment.csv.gz',index=False);print('ENRICHMENT',space,len(df),flush=True)
members=pd.read_csv(R/'tables/Gene_module_membership_and_hubs.csv');out=[];target=pd.read_csv(R/'inputs/Target_program_dictionary.csv')
for ct in TYPES:
 a=np.load(R/f'inputs/expression_corrected_{ct}.npz');ii=np.argsort(np.var(a['X'][a['valid']],axis=0))[-min(1500,len(a['genes'])):];bg=set(a['genes'][ii])
 for mod,d in members[members.receiver.eq(ct)].groupby('module'):
  info=dict(receiver=ct,module=mod);out.extend(enrich(set(d.gene),bg,info))
  for res,ss in [('NicheNet',target[target.receiver.eq(ct)].groupby('ligand').target.apply(set).to_dict()),('CollecTRI',reg[reg.resource.eq('CollecTRI')].groupby('regulator').gene.apply(set).to_dict())]:out.extend(enrich(set(d.gene),bg,info,ss,res))
d=pd.DataFrame(out);d['q_BH']=bh(d.p);d.to_csv(R/'tables/Module_enrichment.csv.gz',index=False)
# Cellular networks connect route-score associations to receiver TFs and genes without assigning a ligand.
ccflags=pd.read_csv(R/'cell_cell/TF_evidence_flags.csv.gz');ccgenes=table('CCI_gene_coupling_paired');cedges=[];cdr=[];cg=nx.MultiDiGraph()
for a in ccflags[ccflags.both_resources_quality_concordant].sort_values('q_BH_corrected').drop_duplicates(['candidate_id','comparison','feature']).itertuples():
 info=dict(candidate_id=a.candidate_id,comparison=a.comparison,route=a.parent_interaction_raw,receiver=a.receiver_raw,regulator=a.feature,resource=a.resource,patient_robust=bool(a.patient_robust_raw),native_strict=bool(a.native_strict_raw))
 route_node=a.candidate_id+'|'+a.parent_interaction_raw;tf_node=a.comparison+'|'+a.receiver_raw+'|TF:'+a.feature
 edge=dict(**info,source=route_node,target=tf_node,edge_type='adjusted route-score to inferred TF association',weight=a.partial_rho_corrected,q_raw=a.q_BH_raw,q_corrected=a.q_BH_corrected);cedges.append(edge)
 gd=ccgenes[ccgenes.candidate_id.eq(a.candidate_id)&ccgenes.robust_BH];rg=reg[reg.regulator.eq(a.feature)&reg.resource.eq(a.resource)];gd=gd.merge(rg,left_on='feature',right_on='gene')
 for z in gd.itertuples():
  row=dict(**info,gene=z.gene,prior_TF_target_sign=z.weight,gene_rho_raw=z.partial_rho_raw,gene_rho_corrected=z.partial_rho_corrected,gene_q_raw=z.q_BH_raw,gene_q_corrected=z.q_BH_corrected,sign_consistent=z.weight*np.sign(a.partial_rho_corrected)*np.sign(z.partial_rho_corrected)>0);cdr.append(row)
  cedges.append(dict(**info,source=tf_node,target=a.comparison+'|'+a.receiver_raw+'|gene:'+z.gene,edge_type='signed regulon prior with route-gene association',weight=z.weight,q_raw=z.q_BH_raw,q_corrected=z.q_BH_corrected))
for e in cedges:cg.add_edge(e['source'],e['target'],**{k:str(v) for k,v in e.items() if k not in ['source','target']})
pd.DataFrame(cedges,columns=None if cedges else ['candidate_id','comparison','source','target','edge_type']).to_csv(R/'cell_cell/Receiver_network_edges.csv.gz',index=False)
pd.DataFrame(cdr,columns=None if cdr else ['candidate_id','comparison','regulator','gene']).to_csv(R/'cell_cell/TF_target_drivers.csv.gz',index=False);nx.write_graphml(cg,R/'cell_cell/Receiver_network.graphml')
# Annotation and receptor-completeness limitations travel with the new outputs.
ann=[]
for space,frame in [('cell_cell',CC),('ligand_receptor',LR)]:
 for a in frame.itertuples():ann.append(dict(space=space,candidate_id=a.candidate_id,comparison=a.comparison,patient_robust=bool(a.patient_robust),native_strict=bool(a.native_strict),broad_family_context=bool(set([a.sender,a.receiver])&{'T_NK_lymphocyte','Mononuclear_myeloid','B_lineage'}),dendritic_reference_discordance=('Dendritic_like' in [a.sender,a.receiver]),PBMC_preparation_associated_population=bool(set([a.sender,a.receiver])&{'Granulocyte','Platelet','Erythroid'}),molecular_binding_and_complex_completeness='not established by endpoint RNA products' if space=='ligand_receptor' else 'no transmitting ligand assigned',downstream_post_selection=True,independent_validation=False))
pd.DataFrame(ann).to_csv(R/'tables/Candidate_evidence_and_scope_flags.csv',index=False)
(R/'logs/networks_complete.txt').write_text('Complete')
