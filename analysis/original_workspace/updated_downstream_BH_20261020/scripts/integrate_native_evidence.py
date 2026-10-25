from common import *
native=pd.read_csv(R/'inputs/Frozen_native_strict_contexts.csv.gz',low_memory=False)
clinical=pd.read_csv(R/'tables/Receiver_TF_clinical_paired.csv.gz')
clinical_consensus=clinical[clinical.robust_BH].groupby(['comparison','receiver','feature']).agg(resources=('resource','nunique'),minimum_beta=('beta_SD_corrected','min'),maximum_beta=('beta_SD_corrected','max')).reset_index()
clinical_consensus['clinical_change_supported']=clinical_consensus.resources.eq(2)&((clinical_consensus.minimum_beta>0)|(clinical_consensus.maximum_beta<0))
clinical_consensus=clinical_consensus.rename(columns={'receiver':'receiver_raw'})[['comparison','receiver_raw','feature','clinical_change_supported']]
mapping=pd.read_csv(S/'inputs/State_mapping.csv').set_index('fine_id').broad.to_dict()
for space in ['cell_cell','ligand_receptor']:
 d=pd.read_csv(R/space/'Strict_TF_associations.csv')
 k=['comparison','receiver_raw','resource','feature']
 cl=clinical.rename(columns={'receiver':'receiver_raw'})
 cl=cl[k+['robust_BH','beta_SD_raw','beta_SD_corrected','q_BH_raw','q_BH_corrected']]
 cl=cl.rename(columns={x:'clinical_'+x for x in cl if x not in k})
 d=d.merge(cl,on=k,how='left',validate='many_to_one')
 d['clinical_selected_resource_paired_BH']=d.clinical_robust_BH.fillna(False)
 d=d.merge(clinical_consensus,on=['comparison','receiver_raw','feature'],how='left',validate='many_to_one')
 d['clinical_change_supported']=d.clinical_change_supported.fillna(False).astype(bool)
 d['broad_family_context']=d.sender_raw.isin(['Mononuclear_myeloid','T_NK_lymphocyte','B_lineage'])|d.receiver_raw.isin(['Mononuclear_myeloid','T_NK_lymphocyte','B_lineage'])
 d.to_csv(R/space/'Strict_TF_with_clinical_and_annotation_evidence.csv',index=False)
drivers=pd.read_csv(R/'ligand_receptor/TF_target_drivers.csv.gz')
allrows=[]
for comp,rows in drivers.groupby('comparison'):
 folder=S/'results/Updated_annotations_pooled_BH'/comp
 links=pd.read_csv(folder/'Ligand_target_links_with_DE.csv.gz')
 links['receiver']=links.receiver.map(mapping)
 strict=native[native.run_id.eq(comp)]
 for a in rows.to_dict('records'):
  contexts=strict[strict.sender_broad.eq(a['sender'])&strict.receiver_broad.eq(a['receiver'])&strict.ligand.eq(a['ligand'])&strict.receptor.eq(a['receptor'])]
  # Preserve native direction independently of the within-cohort coupling sign.
  for contrast in contexts.contrast.unique():
   hit=links[links.receiver.eq(a['receiver'])&links.ligand.eq(a['ligand'])&links.target.eq(a['target'])&links.contrast.eq(contrast)]
   b=dict(a,native_contrast=contrast,native_ligand_activity_target_supported=len(hit)>0)
   if len(hit):
    h=hit.sort_values('ligand_target_weight',ascending=False).iloc[0]
    b.update(native_target_logFC=h.logFC,native_target_BH=h.p_val_adj,native_target_weight=h.ligand_target_weight,native_target_direction=h.direction_regulation)
   allrows.append(b)
out=pd.DataFrame(allrows)
out.to_csv(R/'ligand_receptor/TF_target_drivers_with_native_evidence.csv.gz',index=False)
rows=[]
for comp in SPEC.index:
 for space in ['cell_cell','ligand_receptor']:
  d=pd.read_csv(R/space/'Strict_TF_with_clinical_and_annotation_evidence.csv');d=d[d.comparison.eq(comp)]
  rows.append(dict(comparison=comp,space=space,stringent_TF_associations=len(d),also_clinically_changed=int(d.clinical_change_supported.sum()),family_contexts=int(d.broad_family_context.sum())))
pd.DataFrame(rows).to_csv(R/'tables/Stringent_TF_clinical_overlap.csv',index=False)
print('Native target links and separate clinical TF support attached',flush=True)
