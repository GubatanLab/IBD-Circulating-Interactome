from common import *
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import scipy,sklearn,platform
assert (R/'logs/networks_complete.txt').exists()
checks=[]
def check(name,ok,detail=''):checks.append(dict(check=name,passed=bool(ok),detail=str(detail)))
check('244 unique authoritative patients',len(IDS)==244 and len(set(IDS))==244)
check('Only populated composition categories',len(COUNTS.columns)==13 and CP.shape[1]==12 and 'Granulocyte' not in COUNTS.columns)
for name,s in SPEC.iterrows():check('Clinical cohort '+name,int(cohort(name).sum())==int(s.n_patients))
pc=pd.read_csv(R/'validation/Pseudobulk_source_checks.csv');check('634360 matched cells',pc.cells.sum()==634360);check('Original count-source hashes verified',pc.source_hashes_verified.all());check('Common assay 14296 genes',pc.genes.eq(14296).all())
for p in (R/'tables').glob('*.csv.gz'):
 d=pd.read_csv(p)
 if {'p','q_BH'}<=set(d):
  q=multipletests(d.p.fillna(1),method='fdr_bh')[1];check('Independent BH '+p.name,np.allclose(q[d.p.notna()],d.loc[d.p.notna(),'q_BH'],rtol=1e-8,atol=1e-12))
 if 'n' in d:check('Patient n bounds '+p.name,d.n.le(244).all())
 if 'robust_BH' in d:
  expected=d.beta_SD_raw*d.beta_SD_corrected>0;expected&=d.q_BH_raw.le(.05)&d.q_BH_corrected.le(.05);check('Paired flags '+p.name,(d.robust_BH==expected).all())
for space in ['cell_cell','ligand_receptor']:
 d=pd.read_csv(R/space/'Downstream_Reactome_enrichment.csv.gz')
 if len(d):check('Independent enrichment BH '+space,np.allclose(multipletests(d.p.fillna(1),method='fdr_bh')[1],d.q_BH))
cov=pd.read_csv(R/'validation/Expression_eligibility.csv');check('No endpoint/marker leakage',cov.excluded_genes_in_outcomes.eq(0).all())
reg=pd.read_csv(R/'resources/Filtered_regulons.csv');check('No excluded regulon targets',not(set(reg.gene)&EXCLUDE));mem=pd.read_csv(R/'tables/Gene_module_membership_and_hubs.csv');check('No excluded module genes',not(set(mem.gene)&EXCLUDE))
# Independent HC3 implementation checks, including rank-deficient nuisance columns.
rng=np.random.default_rng(1991);q=np.column_stack([np.ones(80),rng.normal(size=(80,3))]);q=np.column_stack([q,q[:,2]]);x=rng.normal(size=80);Y=rng.normal(size=(80,4));v=fit(Y,x,q)
for j in range(4):
 m=sm.OLS(Y[:,j],np.column_stack([q,x])).fit(cov_type='HC3',use_t=True);check('HC3 rank-deficient comparison '+str(j),np.allclose([v[0][j],v[1][j],v[2][j]],[m.params[-1],m.bse[-1],m.pvalues[-1]],rtol=1e-8))
# Independent check on a real recovered clinical fit and the ULM score equation.
a=np.load(R/'inputs/expression_corrected_T.npz');tf=read(R/'inputs/TF_CollecTRI_corrected_T.csv.gz');comp='Ustekinumab_Responder_vs_Nonresponder';use=cohort(comp)&np.isfinite(tf).all(1);y=zscore(tf.loc[use].iloc[:,0].to_numpy());x=(MD.loc[use,SPEC.loc[comp].field]==SPEC.loc[comp].numerator).to_numpy(float);q=nuisance(use,comp);m=sm.OLS(y,np.column_stack([q,x])).fit(cov_type='HC3',use_t=True);full=pd.read_csv(R/'tables/Receiver_TF_clinical.csv.gz');r=full[full.receiver.eq('T')&full.layer.eq('corrected')&full.resource.eq('CollecTRI')&full.comparison.eq(comp)&full.feature.eq(tf.columns[0])].iloc[0];check('Real recovered clinical HC3',np.allclose([r.beta_SD,r.SE_HC3,r.p],[m.params[-1],m.bse[-1],m.pvalues[-1]],rtol=1e-7,atol=1e-10))
sc,rr,ng,w=ulm(a['X'][a['valid']],a['genes'],reg[reg.resource.eq('CollecTRI')]);zz=zscore(a['X'][a['valid']])
for i in range(3):check('Real ULM equation '+str(i),np.isclose(sc[i,0],sm.OLS(zz[i],sm.add_constant(w[:,0])).fit().tvalues[1]))
manifest=pd.read_csv(R/'provenance/Preserved_input_hashes.csv')
for a in manifest.itertuples():check('Input preserved '+Path(a.path).name,hashlib.sha256(Path(a.path).read_bytes()).hexdigest()==a.sha256)
pd.DataFrame(checks).to_csv(R/'validation/Numerical_and_preservation_checks.csv',index=False);assert all(c['passed'] for c in checks),[c for c in checks if not c['passed']]
summary={'cells':634360,'patients':244,'candidate_cellular_comparison_routes':len(CC),'candidate_molecular_comparison_contexts':len(LR),'checks_passed':len(checks),'spaces':{},'receiver_clinical':{}}
for prefix,space in [('CCI','cell_cell'),('LR','ligand_receptor')]:
 out={};flags=pd.read_csv(R/space/'TF_evidence_flags.csv.gz');strict=flags[flags.both_resources_quality_concordant].drop_duplicates(['candidate_id','comparison','feature'])
 out.update(TF_resource_specific_hypotheses_per_layer=len(flags),TF_paired_BH=int(flags.robust_BH.sum()),TF_primary_and_quality_paired=int(flags.primary_quality_robust.sum()),TF_contexts_both_resources_quality=len(strict),strict_TF_unique_candidates=strict.candidate_id.nunique(),strict_TF_unique_regulators=strict.feature.nunique())
 sf=flags[flags.robust_BH].sort_values('q_BH_corrected');sf.to_csv(R/space/'Supported_TF_associations.csv.gz',index=False);strict.to_csv(R/space/'Strict_TF_associations.csv',index=False)
 for cls in ['gene','module']+(['program'] if prefix=='LR' else []):
  d=pd.read_csv(R/'tables'/f'{prefix}_{cls}_coupling_paired.csv.gz');out[cls+'_hypotheses_per_layer']=len(d);out[cls+'_paired_BH']=int(d.robust_BH.sum());d[d.robust_BH].to_csv(R/space/f'Supported_{cls}_associations.csv.gz',index=False)
  if cls=='module':d[d.robust_BH].sort_values('q_BH_corrected').head(100).to_csv(R/space/'Top_module_associations.csv',index=False)
 enr=pd.read_csv(R/space/'Downstream_Reactome_enrichment.csv.gz');out['Reactome_BH']=int(enr.q_BH.le(.05).sum());summary['spaces'][space]=out
for cls in ['TF','gene','program','module']:
 d=pd.read_csv(R/'tables'/f'Receiver_{cls}_clinical_paired.csv.gz');summary['receiver_clinical'][cls]={'hypotheses_per_layer':len(d),'paired_BH':int(d.robust_BH.sum())}
st=pd.read_csv(R/'tables/Gene_module_stability.csv');summary['modules']={'total':len(st),'ambient_score_rho_ge_0_8':int(st.ambient_score_rho.ge(.8).sum())}
mech=pd.read_csv(R/'ligand_receptor/Mechanistic_evidence.csv.gz');summary['networks']={'TF_contexts_with_paired_support':len(mech),'with_prior_path':int(mech.prior_paths.gt(0).sum()) if len(mech) else 0,'strict_with_prior_path':int((mech.strict_TF&mech.prior_paths.gt(0)).sum()) if len(mech) else 0}
(R/'Results_summary.json').write_text(json.dumps(summary,indent=2));(R/'provenance/Runtime_versions.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__),indent=2));print(json.dumps(summary,indent=2))
