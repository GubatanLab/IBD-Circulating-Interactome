from common import *
assert (R/'logs/features_complete.txt').exists()
pr=pd.read_csv(R/'resources/NicheNet_top250_targets.csv');pr=pr[pr.prior_rank.le(100)&~pr.target.isin(EXCLUDE)]
panel=pd.read_csv(R/'inputs/Prior_TF_hypothesis_panel.csv');qc=pd.read_csv(R/'inputs/Pseudobulk_QC.csv');rna=np.load(R/'inputs/RNA_expression_layers.npz',allow_pickle=True);assert list(rna['patients'])==list(IDS);gi={g:i for i,g in enumerate(rna['genes'])};ti={t:i for i,t in enumerate(rna['populations'])}
ccscores={(comp,layer):read(R/f'inputs/{comp}_cell_cell_{layer}.csv.gz') for comp in CC.comparison.unique() for layer in ['raw','corrected']}
keys={};audit=[]
for ct in TYPES:
 for layer in ['raw','corrected']:
  tag=f'{ct}_{layer}';parts={};a=np.load(R/f'inputs/expression_{layer}_{ct}.npz');X=a['X'];genes=a['genes'];ix={g:i for i,g in enumerate(genes)};act=a['activation'];program=read(R/f'inputs/target_program_{layer}_{ct}.csv.gz');modules=read(R/f'inputs/modules_{layer}_{ct}.csv.gz');tfs={res:read(R/f'inputs/TF_{res}_{layer}_{ct}.csv.gz') for res in ['CollecTRI','DoRothEA']}
  z=qc[qc.receiver.eq(ct)&qc.layer.eq(layer)].set_index('sample_id').reindex(IDS);quality=np.log1p(z[['n_cells','library_size']].to_numpy());rr=rna[layer];tg=sorted(set(pr.target)&set(genes))
  def add(name,df,k):
   keys[name]=k;parts.setdefault(name,[]).append(df)
  # Receiver outcomes have their own shared clinical families; not counted twice as cellular and molecular discoveries.
  for comp in SPEC.index:
   info=dict(layer=layer,receiver=ct)
   for res,tf in tfs.items():add('Receiver_TF_clinical',test(tf.to_numpy(),tf.columns,comp,dict(**info,resource=res)),['comparison','receiver','resource','feature'])
   add('Receiver_gene_clinical',test(X,genes,comp,info),['comparison','receiver','feature'])
   add('Receiver_program_clinical',test(program.to_numpy(),program.columns,comp,info),['comparison','receiver','feature'])
   add('Receiver_module_clinical',test(modules.to_numpy(),modules.columns,comp,info),['comparison','receiver','feature'])
  for space,candidates,prefix in [('cell_cell',CC,'CCI'),('ligand_receptor',LR,'LR')]:
   sub=candidates[candidates.receiver.eq(ct)]
   for j,c in enumerate(sub.itertuples()):
    info=dict(space=space,layer=layer,candidate_id=c.candidate_id,parent_interaction=c.feature,sender=c.sender,receiver=ct,patient_robust=c.patient_robust,native_strict=c.native_strict)
    if space=='cell_cell':
     mat=ccscores[c.comparison,layer];score=mat[c.feature].to_numpy() if c.feature in mat else np.full(len(IDS),np.nan);targetgenes=list(genes);regs=None
    else:
     info.update(ligand=c.ligand,receptor=c.receptor);score=np.log1p(rr[:,ti[c.sender],gi[c.ligand]]*rr[:,ti[ct],gi[c.receptor]]);score[(COUNTS[c.sender].to_numpy()<10)|(COUNTS[ct].to_numpy()<10)]=np.nan
     targetgenes=pr.loc[pr.ligand.eq(c.ligand)&pr.target.isin(ix),'target'].tolist();regs=set(panel.loc[panel.receptor.eq(c.receptor),'regulator'])
    for res,tf in tfs.items():
     cols=tf.columns.tolist() if regs is None else sorted(set(tf.columns)&regs)
     audit.append(dict(candidate_id=c.candidate_id,comparison=c.comparison,space=space,receiver=ct,layer=layer,resource=res,eligible_TFs=len(cols),covered_target_genes=len(targetgenes),target_program_eligible=(space=='ligand_receptor' and c.ligand in program.columns)))
     inf=dict(**info,resource=res);k=['candidate_id','comparison','resource','feature']
     add(prefix+'_TF_coupling',test(tf[cols].to_numpy(),cols,c.comparison,inf,score,act),k)
     add(prefix+'_TF_quality',test(tf[cols].to_numpy(),cols,c.comparison,inf,score,act,quality),k)
    add(prefix+'_gene_coupling',test(X[:,[ix[g] for g in targetgenes]],targetgenes,c.comparison,info,score,act),['candidate_id','comparison','feature'])
    add(prefix+'_module_coupling',test(modules.to_numpy(),modules.columns,c.comparison,info,score,act),['candidate_id','comparison','feature'])
    if space=='ligand_receptor' and c.ligand in program:
     add('LR_program_coupling',test(program[[c.ligand]].to_numpy(),[c.ligand],c.comparison,info,score,act),['candidate_id','comparison','feature'])
    if (j+1)%200==0:print('TEST',ct,layer,space,j+1,'/',len(sub),flush=True)
   print('TESTED',ct,layer,space,len(sub),flush=True)
  for name,dfs in parts.items():savepart(dfs,name,tag)
  del parts
  (R/'logs'/f'tests_{tag}_complete.txt').write_text('Complete')
pd.DataFrame(audit).to_csv(R/'validation/Candidate_downstream_coverage.csv',index=False)
(R/'inputs/Family_keys.json').write_text(json.dumps(keys,indent=2))
for name,k in keys.items():
 d=finalize_family(name,k);print('BH FAMILY',name,0 if d is None else len(d),flush=True);del d
(R/'logs/analysis_complete.txt').write_text('Complete')
