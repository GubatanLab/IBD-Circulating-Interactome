summarize_native <- function(p,expr,grouping_tbl,out,sp,profile,activities,priorities,de,design) {
 finite<-p[finite_activity==TRUE]
 summarize<-function(x,keys) {
  z<-x[,.(ranked_contexts=.N,unique_LR=uniqueN(paste(ligand,receptor)),unique_routes=uniqueN(paste(sender,receiver)),maximum_priority=max(prioritization_score),mean_priority=mean(prioritization_score),positive_activity_contexts=sum(positive_corrected_AUPR%in%TRUE),both_endpoints_up_BH_contexts=sum(both_endpoints_up_BH%in%TRUE),strict_joint_contexts=sum(joint_gene_target_activity_support%in%TRUE),relaxed10_joint_contexts=sum(joint_relaxed_10%in%TRUE),exploratory5_joint_contexts=sum(joint_exploratory_5%in%TRUE),either_relaxed10_contexts=sum(either_relaxed_10%in%TRUE),program_marker_contexts=sum(ligand_program_marker|receptor_program_marker,na.rm=TRUE)),by=keys]
  z[,`:=`(run_id=sp$run_id,profile=profile,interaction_FDR_available=FALSE)]
  setorderv(z,c('group','maximum_priority'),c(1,-1));z
 }
 cci<-summarize(finite,c('contrast','group','clinical_group','sender','receiver','sender_state','receiver_state','sender_broad','receiver_broad','sender_generic','receiver_generic','sender_annotation_evidence','receiver_annotation_evidence'))
 lrs<-summarize(finite,c('contrast','group','clinical_group','ligand','receptor'))
 fwrite(cci,file.path(out,'Cell_cell_priority_summary.csv'));fwrite(lrs,file.path(out,'Ligand_receptor_priority_summary.csv'))
 fwrite(cci,file.path(root,'cell_cell',paste0(sp$run_id,'_priorities.csv')));fwrite(lrs,file.path(root,'ligand_receptor',paste0(sp$run_id,'_priorities.csv')))
 for(entry in c('strict_joint','relaxed10_joint','either_relaxed10')) {
  flag<-switch(entry,strict_joint='joint_gene_target_activity_support',relaxed10_joint='joint_relaxed_10',either_relaxed10='either_relaxed_10')
  fwrite(p[get(flag)%in%TRUE],file.path(root,'ligand_receptor',paste0(sp$run_id,'_',entry,'_contexts.csv.gz')))
 }
 selected<-fread(file.path(out,'Native_top1000_with_evidence.csv.gz'))
 if(nrow(selected)) {
  keys<-as_tibble(unique(selected[,.(sender,receiver,ligand,receptor)]));info<-expr;info$sender_receiver_info<-.mnn_selected_sample_info(expr,keys)
  samples<-as.data.table(.mnn_expression_samples(info,grouping_tbl,10));samples[,`:=`(sender_state=map$fine_state[match(sender,map$fine_id)],receiver_state=map$fine_state[match(receiver,map$fine_id)],clinical_group=ifelse(group=='GroupA',sp$numerator,sp$denominator))]
  fwrite(samples,file.path(out,'Patient_measurements_top1000.csv.gz'))
 } else fwrite(data.table(sample=character(),sender=character(),receiver=character(),ligand=character(),receptor=character(),avg_ligand=numeric(),avg_receptor=numeric()),file.path(out,'Patient_measurements_top1000.csv.gz'))
 av<-as.data.table(activities$ligand_activities);av<-unique(av[,setdiff(names(av),c('target','ligand_target_weight')),with=FALSE]);av[,receiver_state:=map$fine_state[match(receiver,map$fine_id)]]
 fwrite(av,file.path(root,'ligand_activity',paste0(sp$run_id,'_activities.csv.gz')))
 yield<-rbindlist(lapply(c('GroupA','GroupB'),function(g){
  x<-p[group==g];data.table(group=g,clinical_group=if(g=='GroupA')sp$numerator else sp$denominator,native_context_rows=nrow(x),finite_activity_rows=sum(x$finite_activity%in%TRUE),positive_activity_rows=sum(x$finite_activity&x$positive_corrected_AUPR,na.rm=TRUE),finite_cell_pairs=uniqueN(paste(x$sender[x$finite_activity%in%TRUE],x$receiver[x$finite_activity%in%TRUE])),finite_LR=uniqueN(paste(x$ligand[x$finite_activity%in%TRUE],x$receptor[x$finite_activity%in%TRUE])),strict_joint_rows=sum(x$joint_gene_target_activity_support%in%TRUE),relaxed10_joint_rows=sum(x$joint_relaxed_10%in%TRUE),either_relaxed10_rows=sum(x$either_relaxed_10%in%TRUE),strict_cell_pairs=uniqueN(paste(x$sender[x$joint_gene_target_activity_support%in%TRUE],x$receiver[x$joint_gene_target_activity_support%in%TRUE])),strict_LR=uniqueN(paste(x$ligand[x$joint_gene_target_activity_support%in%TRUE],x$receptor[x$joint_gene_target_activity_support%in%TRUE])))
 }));yield[,`:=`(run_id=sp$run_id,profile=profile)];fwrite(yield,file.path(out,'Evidence_yields_by_direction.csv'))
 saveRDS(list(settings=settings,comparison=sp,annotation_dictionary=map,design_audit=design$audit,celltype_DE=de,ligand_activities=activities,group_prioritization_tbl=priorities$group_prioritization_tbl,group_prioritization_source=priorities$group_prioritization_table_source,ligand_target_links_with_DE=priorities$ligand_activities_target_de_tbl,cell_cell_summary=cci,ligand_receptor_summary=lrs,counts_layer='DecontX_rounded',BH_scope='all_tested_states_per_contrast',interaction_FDR_available=FALSE,native_score_function_sha256=native_score_hash,package_version=as.character(packageVersion('multinichenetr')),sample_measurements='Patient_measurements_top1000.csv.gz; expression measurements, not native patient priority scores'),file.path(out,'Native_MultiNicheNet_updated_annotations_result.rds'),compress=FALSE)
}
