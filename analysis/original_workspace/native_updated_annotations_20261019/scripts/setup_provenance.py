from pathlib import Path
import shutil, json, hashlib

root=Path('native_updated_annotations_20261019')
assert not root.exists(), 'Do not overwrite an existing run'
base=Path('broad_recovery_20261019')
for d in ['scripts','inputs','resources','audit','validation','provenance','tables','diagnostics','cell_cell','ligand_receptor','ligand_activity','logs']:
    (root/d).mkdir(parents=True)
for p in (base/'resources').iterdir():
    if p.is_file(): shutil.copy2(p,root/'resources'/p.name)
for n in ['patient_metadata.csv','Requested_comparisons.csv','LR_measured_prior.csv','Excluded_program_genes.csv']:
    shutil.copy2(base/'inputs'/n,root/'inputs'/n)
for n in ['native_helpers.R','native_model_function.R','summarize_native.R','validate_native_outputs.R','validate_native_equivalence.R']:
    s=(base/'scripts'/n).read_text()
    s=s.replace('broad_recovery_20261019',root.name).replace('Recovered_broad_pooled_BH','Updated_annotations_pooled_BH').replace('RecoveredBroad','UpdatedAnnotations')
    if n.startswith('validate_'): s=".libPaths(c('corrected_analysis/R_library',.libPaths()))\n"+s
    if n=='summarize_native.R': s=s.replace('Native_MultiNicheNet_refined_states_result.rds','Native_MultiNicheNet_updated_annotations_result.rds')
    (root/'scripts'/n).write_text(s)
s=(base/'scripts/run_isolated_frozen.R').read_text().replace('broad_recovery_20261019',root.name).replace('Recovered_broad_pooled_BH','Updated_annotations_pooled_BH').replace('RecoveredBroad','UpdatedAnnotations').replace('Recovered_broad_corrected_SCE.rds','Updated_annotations_corrected_SCE.rds').replace('n.cores=6L','n.cores=3L')
s=".libPaths(c('corrected_analysis/R_library',.libPaths()))\n"+s
(root/'scripts/run_native.R').write_text(s)
preserved=[]
for n in ['tables/Native_run_summary.csv','tables/Native_yields_by_direction.csv','inputs/State_mapping.csv']:
    p=base/n
    preserved.append({'path':str(p.resolve()),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
shutil.copy2(base/'tables/Native_yields_by_direction.csv',root/'inputs/Baseline_native_yields.csv')
shutil.copy2(base/'tables/Native_run_summary.csv',root/'inputs/Baseline_native_run_summary.csv')
(root/'provenance/Preserved_baseline.json').write_text(json.dumps(preserved,indent=2))
print(root.resolve())
