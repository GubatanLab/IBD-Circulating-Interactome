from common import *
import shutil
src=W/'mechanism_extension_20261017/inputs/LIANA_consensus_resource.csv';dst=R/'resources/LIANA_consensus_resource.csv';shutil.copy2(src,dst);d=pd.read_csv(dst);exact=set(zip(d.ligand,d.receptor));component={}
for a in d.itertuples():
 for l in a.ligand.split('_'):
  for r in a.receptor.split('_'):component.setdefault((l,r),[]).append(a.ligand+' -> '+a.receptor)
native=pd.read_csv(R/'inputs/Frozen_native_strict_contexts.csv.gz');review=native.groupby(['ligand','receptor']).prior_mechanistic_review.apply(lambda s:';'.join(sorted(set(s.dropna())))).to_dict();rows=[]
for p in (S/'ligand_receptor').glob('*_strict_candidates_final_evidence.csv.gz'):
 a=pd.read_csv(p)
 if len(a) and 'mechanistic_review_flag' in a:
  review.update(a.groupby(['ligand','receptor']).mechanistic_review_flag.apply(lambda s:';'.join(sorted(set(s.dropna())))).to_dict())
for a in LR.itertuples():
 k=(a.ligand,a.receptor);rows.append(dict(candidate_id=a.candidate_id,comparison=a.comparison,ligand=a.ligand,receptor=a.receptor,exact_frozen_consensus_pair=k in exact,component_of_frozen_consensus_pair=k in component,matching_consensus_entries=';'.join(sorted(set(component.get(k,[])))),native_review_flag=review.get(k,'not_systematically_reviewed'),binding_and_subcellular_status='prior-assigned endpoints; not established by RNA association',complete_complex_assayed_in_this_run=False))
o=pd.DataFrame(rows);o['mechanistic_dependency_review']=np.where(o.ligand.eq('HMGB1') & o.receptor.eq('CXCR4'),'HMGB1-CXCL12 heterocomplex and HMGB1 redox state are not established by endpoint RNA scores; DOI 10.1084/jem.20111739; PMCID PMC3428943','See native_review_flag and complete_complex_assayed_in_this_run');o.to_csv(R/'ligand_receptor/Prior_and_complex_evidence_flags.csv',index=False)
f=R/'ligand_receptor/Mechanistic_evidence.csv.gz';m=pd.read_csv(f)
if len(m):m=m.merge(o.drop(columns=['comparison','ligand','receptor']),on='candidate_id',validate='many_to_one')
m.to_csv(R/'ligand_receptor/Mechanistic_evidence_with_prior_flags.csv.gz',index=False)
(R/'provenance/Consensus_resource_hash.json').write_text(json.dumps({'source':str(src),'sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'statistical_filter':False,'note':'Descriptive frozen-prior matching only; not functional or external cohort validation.'},indent=2))
print('Prior flags annotated for',len(o),'molecular comparison/contexts')
