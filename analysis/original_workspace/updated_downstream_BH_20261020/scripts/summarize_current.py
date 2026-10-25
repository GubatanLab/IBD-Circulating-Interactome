from common import *
summary=json.loads((R/'Results_summary.json').read_text())
old=W/'recovered_downstream_BH_20261019'
lines=['UPDATED GRANULOCYTE-EXCLUDED DOWNSTREAM ANALYSES — 20 OCTOBER 2026','',
 '634,360 analysis-eligible cells from 244 patients. The current native strict panel contains 110 comparison-specific cellular routes and 631 molecular contexts. Both native directions were merged only for defining candidates; clinical contrast directions remain unchanged.',
 'Downstream association tests measure covariation with receiver programs within each clinical cohort. They do not independently establish differential communication or causal signaling.','']
comparison=[];cross=[];networkcounts=[]
for space,prefix in [('cell_cell','CCI'),('ligand_receptor','LR')]:
 d=pd.read_csv(R/space/'Strict_TF_associations.csv')
 gene=pd.read_csv(R/space/'Supported_gene_associations.csv.gz')
 enr=pd.read_csv(R/space/'Downstream_Reactome_enrichment.csv.gz')
 lines += [space.upper().replace('_',' '),json.dumps(summary['spaces'][space],indent=2)]
 by=d.groupby(['comparison','receiver_raw','feature']).agg(contexts=('candidate_id','nunique'),min_rho=('partial_rho_corrected','min'),max_rho=('partial_rho_corrected','max'),max_q=('q_BH_corrected','max')).reset_index().sort_values(['contexts','max_q'],ascending=[False,True])
 by.to_csv(R/space/'Strict_TF_biological_themes.csv',index=False)
 lines += ['Recurrent stringent TF associations:',by.head(15).to_string(index=False)]
 hit=enr[enr.q_BH.le(.05)].sort_values('q_BH');hit.to_csv(R/space/'Supported_Reactome_themes.csv.gz',index=False)
 lines += ['Selected enriched downstream gene sets:',hit[['comparison','receiver','term','direction','overlap','q_BH']].drop_duplicates(['comparison','receiver','term','direction']).head(12).to_string(index=False) if len(hit) else 'No Reactome enrichment passes the complete BH family.','']
 candidates=CC if space=='cell_cell' else LR
 flags=pd.read_csv(R/space/'TF_evidence_flags.csv.gz')
 paired=pd.read_csv(R/'tables'/f'{prefix}_gene_coupling_paired.csv.gz')
 for comp in SPEC.index:
  a=d[d.comparison.eq(comp)];n=int(candidates.comparison.eq(comp).sum());f=flags[flags.comparison.eq(comp)];g=paired[paired.comparison.eq(comp)]
  fam=a.sender_raw.isin(['T_NK_lymphocyte','Mononuclear_myeloid','B_lineage'])|a.receiver_raw.isin(['T_NK_lymphocyte','Mononuclear_myeloid','B_lineage'])
  comparison.append(dict(space=space,comparison=comp,candidates=n,TF_resource_specific_tested=len(f),TF_resource_specific_estimable=int((f.estimable_raw&f.estimable_corrected).sum()),strict_TF=len(a),strict_TF_specific_types=int((~fam).sum()),strict_TF_family_contexts=int(fam.sum()),strict_regulators=a.feature.nunique(),paired_gene_associations=int(g.robust_BH.sum()),status='candidate follow-up' if n else 'No native strict candidates; receiver clinical tests only'))
 # Compare identical hypothesis names; candidate dictionaries and BH denominators differ.
 prior=pd.read_csv(old/space/'Strict_TF_associations.csv')
 keys=['comparison','sender_raw','receiver_raw','feature']+(['ligand_raw','receptor_raw'] if space=='ligand_receptor' else [])
 tested=set(map(tuple,flags[keys].to_numpy()));current=set(map(tuple,d[keys].to_numpy()))
 for a in prior.drop_duplicates(keys).to_dict('records'):
  key=tuple(a[k] for k in keys)
  cross.append(dict(space=space,**{k:a[k] for k in keys},tested_current=key in tested,strict_current=key in current,interpretation='retained stringent support' if key in current else ('tested; no longer stringent' if key in tested else 'outside updated strict-native candidate panel')))
 drv=pd.read_csv(R/space/'TF_target_drivers.csv.gz')
 networkcounts.append(dict(space=space,supported_TF_gene_edges=len(drv),unique_target_genes=drv['gene' if space=='cell_cell' else 'target'].nunique() if len(drv) else 0))
pd.DataFrame(comparison).to_csv(R/'tables/Downstream_yields_by_comparison_and_space.csv',index=False)
pd.DataFrame(cross).to_csv(R/'tables/Prior_downstream_claim_status.csv',index=False)
pd.DataFrame(networkcounts).to_csv(R/'tables/Network_driver_summary.csv',index=False)
strictdrivers=pd.read_csv(R/'ligand_receptor/TF_target_drivers.csv.gz')
nstrictdrivers=int(strictdrivers.strict_TF.sum()) if len(strictdrivers) else 0
clinical_overlap=pd.read_csv(R/'tables/Stringent_TF_clinical_overlap.csv')
summary['networks']['strict_LR_TF_supported_target_edges']=nstrictdrivers
summary['clinical_overlap_of_stringent_TF']=clinical_overlap.groupby('space').also_clinically_changed.sum().astype(int).to_dict()
summary['additional_updated_annotation_checks']=len(pd.read_csv(R/'validation/Updated_annotation_evidence_checks.csv'))
(R/'Results_summary.json').write_text(json.dumps(summary,indent=2))
lines += ['MECHANISTIC EVIDENCE TIERS',f'{nstrictdrivers} overlapping BH-supported TF-target gene links were found for the stringent molecular TF panel. Its inferred receptor-to-TF paths alone do not establish a complete ligand-to-TF-to-gene cascade.',
 'Five paired-BH ligand target-program associations involve TIMP1-CD63 (monocyte to NK and T in CD inflammation), EZR-SLC9A1 (B to T in CD inflammation), LGALS1-CD69 (T to T in CD inflammation), and HLA-DRA-CD53 (B to NK in CD diagnosis). These retain their native-prior and complex-completeness flags; they are separate from the stringent TF panel.',
 'Clinical-change support requires paired raw/corrected BH in both TF resources with concordant direction. It is separate from within-cohort interaction-TF coupling:',clinical_overlap.to_string(index=False),'']
clinical_rows=[]
for cls in ['TF','gene','program','module']:
 d=pd.read_csv(R/'tables'/f'Receiver_{cls}_clinical_paired.csv.gz')
 for comp,g in d.groupby('comparison'):
  clinical_rows.append(dict(comparison=comp,outcome_class=cls,planned_hypotheses=len(g),paired_BH=int(g.robust_BH.sum())))
pd.DataFrame(clinical_rows).to_csv(R/'tables/Shared_receiver_clinical_yields.csv',index=False)
lines += ['CELLULAR GENE-SET INTERPRETATION', 'The leading enriched gene sets concern RNA splicing and mRNA processing. Enrichment of infection-named gene sets reflects shared genes and does not diagnose infection or establish a pathogen mechanism.', '']
lines += ['COMPARISON-SPECIFIC YIELDS',pd.DataFrame(comparison).to_string(index=False),'',
 'BASELINE COMPARISON','The preserved recovered-cell baseline used 593,693 cells including granulocytes and a union of native and patient-robust interaction candidates. This run uses the current 634,360-cell, granulocyte-excluded annotations and only current native strict contexts. Different populations and hypothesis families prevent treating yield differences as improved performance. Unretained old findings remain baseline-specific; untested findings are not refuted.','',
 'EVIDENCE LIMITS','Only BH FDR is used. Full declared families include all tested comparisons and both count layers; clinical, coupling, quality and enrichment families are separate. Strict TF support requires concordant raw/corrected BH, quality adjustment and both CollecTRI and DoRothEA resources. These are related measurements, not independent validation. Native candidate selection and follow-up share patients. Capture is not adjusted. Broad T/NK and mononuclear-myeloid annotations retain lineage uncertainty. Therapy response is an inflammation-defined proxy. Gene networks and receptor-to-TF paths are inferred; they do not prove receptor engagement, causal regulation or treatment effects.']
lines += ['', 'HMGB1-CXCR4 MECHANISTIC SCOPE', 'The native pair label denotes an RNA-based prior association. Experimental work describes CXCR4-dependent recruitment through an HMGB1-CXCL12 complex and distinct HMGB1 redox functions. This run does not measure secreted HMGB1, the CXCL12 heterocomplex, redox state or receptor engagement. Therefore HMGB1-CXCR4-to-FOXO/TP53 results are mechanistic hypotheses, not a demonstrated direct signaling cascade. Primary sources: https://pmc.ncbi.nlm.nih.gov/articles/PMC3302219/ and https://pmc.ncbi.nlm.nih.gov/articles/PMC3428943/.']
(R/'Biological_findings.txt').write_text('\n'.join(lines),encoding='utf-8')
print('\n'.join(lines[:4]),flush=True)
