from common import *
from statsmodels.stats.multitest import multipletests
checks=[]
def check(n,v):checks.append(dict(check=n,passed=bool(v)))
native=pd.read_csv(R/'inputs/Frozen_native_strict_contexts.csv.gz',low_memory=False)
check('All selected native contexts meet strict joint flags',native.joint_gene_target_activity_support.all())
check('No granulocyte candidates',not any(x.eq('Granulocyte').any() for x in [CC.sender,CC.receiver,LR.sender,LR.receiver]))
check('No inherited patient-robust selection',not CC.patient_robust.any() and not LR.patient_robust.any())
check('Frozen native context dictionary',set(map(tuple,LR[['comparison','sender','receiver','ligand','receptor']].to_numpy()))==set(map(tuple,native[['run_id','sender_broad','receiver_broad','ligand','receptor']].to_numpy())))
qc=pd.read_csv(R/'inputs/Pseudobulk_QC.csv')
counts=COUNTS.stack().rename('expected').reset_index().rename(columns={'state':'receiver'})
z=qc.merge(counts,on=['sample_id','receiver'],validate='many_to_one')
check('Per-patient state counts match native inputs in both layers',len(z)==len(qc) and z.n_cells.eq(z.expected).all())
check('634360 cells per count layer',qc.groupby('layer').n_cells.sum().eq(634360).all())
check('No duplicated pseudobulk records',not qc.duplicated(['sample_id','receiver','layer']).any())
check('Thirteen count categories exclude granulocytes','Granulocyte' not in set(qc.receiver) and qc.receiver.nunique()==13)
rna=np.load(R/'inputs/RNA_expression_layers.npz',allow_pickle=True)
check('Endpoint matrices preserve patient and annotation order',list(rna['patients'])==list(IDS) and list(rna['populations'])==list(COUNTS.columns))
for space,prefix in [('cell_cell','CCI'),('ligand_receptor','LR')]:
 d=pd.read_csv(R/space/'TF_evidence_flags.csv.gz')
 g=d[d.primary_quality_robust].groupby(['candidate_id','comparison','feature']).agg(n=('resource','nunique'),lo=('beta_SD_corrected','min'),hi=('beta_SD_corrected','max'))
 expected=set(g.index[(g.n==2)&((g.lo>0)|(g.hi<0))])
 actual=set(map(tuple,d.loc[d.both_resources_quality_concordant,['candidate_id','comparison','feature']].drop_duplicates().to_numpy()))
 check('Strict two-resource flag recomputation '+space,actual==expected)
 check('Candidate annotation flags '+space,len(pd.read_csv(R/'tables/Candidate_evidence_and_scope_flags.csv').query('space==@space'))==len(CC if space=='cell_cell' else LR))
 for cls in ['TF','gene','module']+(['program'] if prefix=='LR' else []):
  d=pd.read_csv(R/'tables'/f'{prefix}_{cls}_coupling_paired.csv.gz')
  ok=d.estimable_raw&d.estimable_corrected
  check('Eligibility '+space+' '+cls,((d.loc[ok,'n_raw']>=20)&(d.loc[ok,'n_numerator_raw']>=5)&(d.loc[ok,'n_denominator_raw']>=5)&(d.loc[ok,'df_raw']>=5)).all())
  check('Paired patient sets '+space+' '+cls,d.n_raw.eq(d.n_corrected).all())
module=pd.read_csv(R/'tables/Module_enrichment.csv.gz')
check('Independent module enrichment BH',np.allclose(multipletests(module.p.fillna(1),method='fdr_bh')[1],module.q_BH))
pd.DataFrame(checks).to_csv(R/'validation/Updated_annotation_evidence_checks.csv',index=False)
assert all(a['passed'] for a in checks),[a for a in checks if not a['passed']]
print(len(checks),'additional updated-annotation checks passed',flush=True)
