from pathlib import Path
import json, hashlib
import pandas as pd
import numpy as np

root=Path(__file__).resolve().parents[1]
baseline=root.parent/'broad_recovery_20261019'
profile='Updated_annotations_pooled_BH'
checks=pd.read_csv(root/'validation/Native_output_checks.csv')
assert len(checks)==8 and checks.drop(columns='comparison').eq(True).all().all()
equivalence=pd.read_csv(root/'validation/Native_expansion_equivalence.csv')
assert len(equivalence)>0 and equivalence.maximum_absolute_difference.le(1e-10).all()
warnings=pd.read_csv(root/'validation/Stage_warnings.csv')
warnings['interpretation']=np.select([warnings.warning.str.contains('many-to-many relationship',regex=False),warnings.warning.str.contains('argument of `element_rect()` is deprecated',regex=False)],['sender_receiver_sample_join_expansion; canonical_uniqueness_and_native_equivalence_checked','plotting_API_deprecation; abundance_tables_retained_without_plots'],default='requires_review')
assert not warnings.interpretation.eq('requires_review').any()
warnings.to_csv(root/'validation/Stage_warnings_reviewed.csv',index=False)
spec=pd.read_csv(root/'inputs/Requested_comparisons.csv').fillna('')
state_map=pd.read_csv(root/'inputs/State_mapping.csv')
summaries=[]; yields=[]; elig=[]; cc=[]; lr=[]; top=[]; overlap=[]; changes=[]; patient_elig=[]; targets=[]; annotation_yields=[]
def keys(frame,columns):
    return set(map(tuple,frame[columns].itertuples(index=False,name=None)))
for row in spec.itertuples(index=False):
    run=row.run_id; out=root/'results'/profile/run
    assert (out/'complete.txt').exists(),run
    summaries.append(pd.read_csv(out/'Summary.csv'))
    y=pd.read_csv(out/'Evidence_yields_by_direction.csv'); yields.append(y)
    ta=pd.read_csv(out/'Target_set_audit.csv')
    ta['target_class']=np.select([ta.n_up.eq(0),ta.proportion_up.lt(.005),ta.proportion_up.gt(.1)],['no_up_targets','sparse_target_set','large_target_set'],default='recommended_target_ratio')
    ta.insert(0,'comparison',run);targets.append(ta)
    e=pd.read_csv(root/'shared/UpdatedAnnotations'/run/'State_eligibility.csv')
    missing=set(state_map.fine_id)-set(e.celltype)
    if missing:
        e=pd.concat([e,pd.DataFrame([dict(celltype=t,n_samples=0,min_samples_per_group=0,samples_per_group='GroupA=0;GroupB=0',estimable=False,eligible=False,reason='absent_in_comparison_cohort') for t in sorted(missing)])],ignore_index=True)
    def eligibility_reason(r):
        if r.eligible:return 'eligible'
        reasons=[]
        if isinstance(r.reason,str) and r.reason:reasons.append(r.reason)
        if r.n_samples<20:reasons.append('fewer_than_20_eligible_patients')
        if r.min_samples_per_group<5:reasons.append('fewer_than_5_eligible_patients_in_an_arm')
        if pd.isna(r.residual_df) or r.residual_df<5:reasons.append('fewer_than_5_or_undefined_residual_degrees_of_freedom')
        return ';'.join(reasons)
    e['analysis_eligibility_reason']=e.apply(eligibility_reason,axis=1)
    e.insert(0,'comparison',run);elig.append(e)
    pe=pd.read_csv(root/'shared/UpdatedAnnotations'/run/'Patient_state_cell_counts.csv')
    registry=pd.read_csv(out/'Patient_registry.csv')
    pe=pe.merge(registry[['sample_id','group','PatientID']],on='sample_id',validate='many_to_one')
    pe['model_eligible']=pe.n_cells.ge(10)
    pe.insert(0,'comparison',run);patient_elig.append(pe)
    p=pd.read_csv(out/'Canonical_priorities_with_evidence.csv.gz',low_memory=False)
    assert not p.sender_state.str.contains('Granul|Unassigned|Uncertain',case=False).any()
    assert not p.receiver_state.str.contains('Granul|Unassigned|Uncertain',case=False).any()
    assert p.capture_adjusted.eq(False).all() and p.interaction_FDR_available.eq(False).all()
    old=pd.read_csv(baseline/'results/Recovered_broad_pooled_BH'/run/'Canonical_priorities_with_evidence.csv.gz',low_memory=False)
    new_tested=set(pd.read_csv(out/'Design_audit.csv').celltype)
    old_tested=set(pd.read_csv(baseline/'results/Recovered_broad_pooled_BH'/run/'Design_audit.csv').celltype)
    for g in ['GroupA','GroupB']:
        q=p[(p.group==g)&p.joint_gene_target_activity_support.eq(True)].copy()
        b=old[(old.group==g)&old.joint_gene_target_activity_support.eq(True)].copy()
        native_yield=y[y.group.eq(g)].iloc[0]
        assert len(q)==native_yield.strict_joint_rows
        assert len(keys(q,['sender','receiver']))==native_yield.strict_cell_pairs
        assert len(keys(q,['ligand','receptor']))==native_yield.strict_LR
        family=q.sender_generic.eq(True)|q.receiver_generic.eq(True)
        for label,v in [('specific_cell_types_only',q[~family]),('broad_family_involved',q[family])]:
            annotation_yields.append(dict(comparison=run,group=g,annotation_scope=label,contexts=len(v),cell_cell_pairs=len(keys(v,['sender','receiver'])),ligand_receptor_pairs=len(keys(v,['ligand','receptor']))))
        for tier,flag in [('strict_joint','joint_gene_target_activity_support'),('relaxed10_joint','joint_relaxed_10'),('either_relaxed10','either_relaxed_10')]:
            v=p[(p.group==g)&p[flag].eq(True)]
            counts=dict(comparison=run,group=g,clinical_group=row.numerator if g=='GroupA' else row.denominator,evidence_tier=tier,contexts=len(v),cell_cell_pairs=len(keys(v,['sender_state','receiver_state'])),ligand_receptor_pairs=len(keys(v,['ligand','receptor'])))
            changes.append(counts)
        if len(q):
            route=q.groupby(['sender_state','receiver_state'],as_index=False).agg(contexts=('ligand','size'),unique_ligands=('ligand','nunique'),max_priority=('prioritization_score','max'))
            route['comparison']=run;route['group']=g;cc.append(route)
            molecule=q.groupby(['ligand','receptor'],as_index=False).agg(contexts=('sender','size'),max_priority=('prioritization_score','max'),max_receiver_targets=('receiver_up_target_n','max'))
            molecule['comparison']=run;molecule['group']=g;lr.append(molecule)
            top.append(q.sort_values('prioritization_score',ascending=False).head(20))
        for space,cols in [('cell_cell',['sender','receiver']),('ligand_receptor',['ligand','receptor']),('context',['sender','receiver','ligand','receptor'])]:
            akeys=keys(q,cols);bkeys=keys(b,cols)
            # Baseline granulocyte rows shown in all-baseline denominator; common-state comparison is separate.
            common=new_tested&old_tested
            common_b=b[b.sender.isin(common)&b.receiver.isin(common)]
            common_a=q[q.sender.isin(common)&q.receiver.isin(common)]
            ca=keys(common_a,cols);cb=keys(common_b,cols)
            overlap.append(dict(comparison=run,group=g,space=space,baseline=len(bkeys),updated=len(akeys),shared=len(akeys&bkeys),newly_supported=len(akeys-bkeys),baseline_only=len(bkeys-akeys),jaccard=len(akeys&bkeys)/len(akeys|bkeys) if akeys|bkeys else np.nan,common_state_baseline=len(cb),common_state_updated=len(ca),common_state_shared=len(ca&cb),common_state_jaccard=len(ca&cb)/len(ca|cb) if ca|cb else np.nan))

def write(frames,name):
    df=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    df.to_csv(root/'tables'/name,index=False);return df
s=write(summaries,'Native_run_summary.csv');y=write(yields,'Native_yields_by_direction.csv')
elig_all=write(elig,'Comparison_state_eligibility.csv')
write(targets,'Receiver_target_evidence_diagnostics.csv')
pd.DataFrame(annotation_yields).to_csv(root/'tables/Strict_yields_by_annotation_scope.csv',index=False)
pe=write(patient_elig,'Comparison_patient_state_eligibility.csv')
pec=pe[pe.model_eligible].groupby(['comparison','celltype','group'],as_index=False).agg(patients=('PatientID','nunique'),cells=('n_cells','sum'))
pec.to_csv(root/'tables/Modeled_patients_cells_by_state_group.csv',index=False)
write(cc,'Strict_cell_cell_routes.csv');write(lr,'Strict_ligand_receptor_identities.csv');write(top,'Top_strict_contexts.csv')
pd.DataFrame(overlap).to_csv(root/'tables/Baseline_overlap_by_space.csv',index=False)
change=pd.DataFrame(changes);change.to_csv(root/'tables/Evidence_yields_separate_spaces.csv',index=False)
by=pd.read_csv(root/'inputs/Baseline_native_yields.csv')
compare=y.merge(by,on=['run_id','group'],suffixes=('_updated','_baseline'))
for n in ['strict_cell_pairs','strict_LR','strict_joint_rows','finite_cell_pairs','finite_LR','finite_activity_rows']:
    compare[n+'_delta']=compare[n+'_updated']-compare[n+'_baseline']
compare.to_csv(root/'tables/Baseline_yield_comparison.csv',index=False)

baseline_manifest=json.loads((root/'provenance/Preserved_baseline.json').read_text())
for item in baseline_manifest:
    assert hashlib.sha256(Path(item['path']).read_bytes()).hexdigest()==item['sha256']
(root/'validation/Baseline_preservation_verified.json').write_text(json.dumps(baseline_manifest,indent=2))

lines=['UPDATED-ANNOTATION NATIVE MULTINICHENET RESULTS','',
 'All eight native analyses completed. Source cohort: 634,360 ambient-corrected cells from 244 patients; 13 annotation categories before population-specific eligibility. No granulocytes or unassigned cells enter the count analysis.',
 'Frozen settings: all-tested-state BH per directional contrast <=0.05; log2FC threshold 0.25; >=10 cells per patient/state; >=20 eligible patients/state, >=5 per arm and >=5 residual degrees of freedom. Age/Sex adjustment, plus Diagnosis for drug contrasts and drug identity for pooled biologics. No capture adjustment.',
 'Native ligand activities and group prioritization were recomputed. Interaction predictions are not individually FDR-controlled. Strict evidence combines gene-level BH for both endpoints, positive corrected activity, and receiver target ratio 0.005-0.1. Relaxed receiver-target evidence is separately flagged.',
 '', 'CELL-CELL SPACE',
 'Directed cell-population routes are summarized separately from their molecular ligand-receptor contexts. Counts below refer to routes with >=1 strict joint-evidence molecular context, not independently significant cell-cell tests.']
never=set(state_map.fine_id)-set(elig_all.loc[elig_all.eligible.eq(True),'celltype'])
lines.insert(4,'Annotation categories retained in the input but never meeting the frozen comparison-specific patient requirements: '+', '.join(state_map.loc[state_map.fine_id.isin(never),'fine_state'])+'. Full inclusion/exclusion reasons are in tables/Comparison_state_eligibility.csv.')
for r in s.itertuples(index=False):
    z=y[y.run_id==r.run_id].set_index('group')
    lines.append(f'{r.run_id}: {r.patients} cohort patients, {r.cells:,} cells in {r.tested_states} admitted states; strict routes numerator/denominator = {z.loc["GroupA","strict_cell_pairs"]}/{z.loc["GroupB","strict_cell_pairs"]}.')
lines+=['','LIGAND-RECEPTOR SPACE','Counts below are distinct molecular identities after collapsing sender/receiver contexts within each direction.']
for r in s.itertuples(index=False):
    z=y[y.run_id==r.run_id].set_index('group')
    lines.append(f'{r.run_id}: strict ligand-receptor identities numerator/denominator = {z.loc["GroupA","strict_LR"]}/{z.loc["GroupB","strict_LR"]}; contexts = {z.loc["GroupA","strict_joint_rows"]}/{z.loc["GroupB","strict_joint_rows"]}; qualifying DE genes per direction = {r.DE_BH_FC_per_direction}.')
lines+=['','INTERPRETATION AND BASELINE COMPARISON',
 'See tables/Baseline_yield_comparison.csv and Baseline_overlap_by_space.csv. Removal of granulocytes, cell recovery, changed assignments and a different BH hypothesis universe occur together; changes cannot be attributed to one component alone. Broad-family populations are not newly established subtypes.',
 'Both contrast directions are exported. Inflammation-defined biologic response is a proxy, not a demonstrated longitudinal clinical treatment endpoint. Zero strict support is absence of evidence under these settings, not evidence of absent signaling. Relaxed target filters do not create gene-level significance.',
 'Strict target screening excludes both sparse and excessively large receiver gene sets. Thus a low strict yield can coexist with extensive differential expression. Receiver_target_evidence_diagnostics.csv distinguishes these situations. Strict_yields_by_annotation_scope.csv separates contexts involving broad-family annotations from contexts restricted to specific cell types; these are descriptive strata, not additional model fits.',
 'HLA-DMA-CD74 edges retain an explicit mechanistic-review flag: antigen-loading association does not establish extracellular trans signaling. Same-gene pair flags, same-population route flags, generic-family flags and annotation evidence remain attached to native contexts. Same-population routes do not by themselves establish autocrine signaling.',
 'The original annotation objects, baseline interactions, downstream analyses and manuscript are preserved. Downstream network/TF analyses and manuscripts were not rerun or updated by this native-analysis task.',
 'Validation: all eight independent BH/design/output checks passed. A selected two-state comparison of bounded versus full native scoring and patient measurements passed. The saved-stage warning audit found only join-expansion and plotting-deprecation warnings; no differential-expression or ligand-activity stage warnings were recorded. See validation/ for the exact checks and warning records.',
 '', 'OUTPUTS', 'cell_cell/: directed route summaries.', 'ligand_receptor/: molecular summaries plus strict/relaxed context files.', 'ligand_activity/: native corrected activity scores.', 'results/: full native objects, target links, evidence flags, native top50/100/250/1000 and patient expression exports.', 'validation/: input, independent BH/design checks and selected full-native equivalence check.']
(root/'Results_summary.txt').write_text('\n'.join(lines)+'\n')
(root/'analysis_complete.txt').write_text('All eight native analyses and report generation complete.\n')
print(s[['run_id','patients','cells','tested_states','DE_BH_FC_per_direction']].to_string(index=False))
print(y[['run_id','group','strict_cell_pairs','strict_LR','strict_joint_rows']].to_string(index=False))
