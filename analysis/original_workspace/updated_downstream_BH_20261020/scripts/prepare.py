from pathlib import Path
import json,hashlib,shutil
import pandas as pd
R=Path(__file__).resolve().parents[1];W=R.parent;S=W/'native_updated_annotations_20261019';OLD=W/'recovered_downstream_BH_20261019'
for f in ['inputs','resources','tables','cell_cell','ligand_receptor','validation','provenance','logs','figures','preserved_baseline_reference']:(R/f).mkdir(parents=True,exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
files=[]
for folder in [OLD/'scripts',OLD/'tables',OLD/'resources',S/'tables']:
 for p in folder.glob('*'):
  if p.is_file():files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
for name in ['Native_cell_metadata_with_evidence.csv.gz','patient_metadata.csv','Patient_state_cell_counts.csv','LR_measured_prior.csv','Requested_comparisons.csv','Excluded_program_genes.csv','State_mapping.csv']:
 p=S/'inputs'/name;files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
pd.DataFrame(files).to_csv(R/'provenance/Preserved_input_hashes.csv',index=False)
for name in ['CollecTRI.tsv','ReactomePathways.gmt.zip','DoRothEA_AB.tsv','signed_network_used.csv.gz']:
 shutil.copy2(OLD/'resources'/name,R/'resources'/name)
for name in ['Protocol.json','Results_summary.json','Biological_findings.txt']:
 shutil.copy2(OLD/name,R/'preserved_baseline_reference'/name)
parts=[]
for p in (S/'ligand_receptor').glob('*_strict_joint_contexts.csv.gz'):
 d=pd.read_csv(p,low_memory=False)
 if len(d):parts.append(d)
native=pd.concat(parts,ignore_index=True)
assert native.joint_gene_target_activity_support.all()
assert not native.sender_broad.eq('Granulocyte').any() and not native.receiver_broad.eq('Granulocyte').any()
native.to_csv(R/'inputs/Frozen_native_strict_contexts.csv.gz',index=False)
for space,keys in [('Cell_cell',['run_id','sender_broad','receiver_broad']),('Ligand_receptor',['run_id','sender_broad','receiver_broad','ligand','receptor'])]:
 d=native[keys].drop_duplicates().rename(columns={'run_id':'comparison','sender_broad':'sender','receiver_broad':'receiver'}).sort_values(keys if False else ['comparison','receiver','sender']+(['ligand','receptor'] if space=='Ligand_receptor' else [])).reset_index(drop=True)
 d['feature']=d.sender+' -> '+d.receiver if space=='Cell_cell' else d.ligand+'|||'+d.receptor
 d['patient_robust']=False;d['native_strict']=True
 d.insert(0,'candidate_id',[('CC' if space=='Cell_cell' else 'LR')+f'{i:05d}' for i in range(len(d))])
 d['broad_family_context']=d.sender.isin(['T_NK_lymphocyte','Mononuclear_myeloid','B_lineage'])|d.receiver.isin(['T_NK_lymphocyte','Mononuclear_myeloid','B_lineage'])
 d.to_csv(R/'inputs'/f'{space}_candidates.csv',index=False)
 print(space,len(d),flush=True)
p=json.loads((OLD/'Protocol.json').read_text())
p.update(date='2026-10-20',cohort='634360 analysis-eligible cells; 244 patients; granulocytes excluded; updated RNA-only annotations',
 candidate_scope='Current updated-annotation native strict contexts in either direction, deduplicated by comparison and context. Cell-cell candidates are the corresponding directed routes. No prior patient-robust candidates or previous downstream significance transferred. Zero-native-signal comparisons retain shared receiver clinical tests, but have no candidate coupling screen.',
 change_from_baseline='Updated granulocyte-excluded annotations and strict-native-only candidate screen. Earlier downstream candidates were a union of native and patient-robust evidence; yields are not a controlled performance comparison.',
 interaction_scores='Recomputed from the identical raw and corrected cells: mean per-cell library-normalized (10000) ligand times receptor expression, log1p. Cell-cell score averages the frozen measured-prior LR identities expressed in >=5% raw cells in >=50% eligible patients in either arm. Same components in both layers. Molecular scores retain exact sender/receiver context.',
 composition='All 13 populated updated annotation categories; monocyte reference. Broad-family categories retained separately; 12 composition log ratios. Capture/batch omitted.',
 eligibility='Comparison-specific patient cohorts; >=10 sender and receiver cells, >=20 paired patients, >=5 per arm and >=5 residual degrees of freedom; nonestimable rows retained.',
 genetic_analysis='Not rerun; current request covers downstream TF and gene networks.')
p['composition_audit']='All 13 populated annotations; Monocyte reference; 12 log ratios; granulocytes excluded.'
p['baseline_targeted_retest']='Exact-hypothesis crosswalk only; old targeted branch not imported; untested prior claims remain baseline-specific.'
(R/'Protocol.json').write_text(json.dumps(p,indent=2))
(R/'provenance/Source_locations.json').write_text(json.dumps({'native':str(S),'baseline_downstream':str(OLD),'output':str(R)},indent=2))
