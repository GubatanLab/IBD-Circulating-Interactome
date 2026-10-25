.libPaths(c('corrected_analysis/R_library',.libPaths()))
options(warn=1)
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
root<-'native_updated_annotations_20261019';spec<-fread(file.path(root,'inputs/Requested_comparisons.csv'));results<-list()
partial<-'--completed-only'%in%commandArgs(trailingOnly=TRUE)
if(partial)spec<-spec[vapply(run_id,function(run)file.exists(file.path(root,'results/Updated_annotations_pooled_BH',run,'complete.txt')),logical(1))]
for(run in spec$run_id){
 out<-file.path(root,'results/Updated_annotations_pooled_BH',run);stopifnot(file.exists(file.path(out,'complete.txt')))
 de<-fread(file.path(out,'Differential_expression_BH.csv.gz'));de[,BH_recomputed:=p.adjust(p_val,'BH'),by=contrast]
 p<-fread(file.path(out,'Canonical_priorities_with_evidence.csv.gz'));md<-fread(file.path(out,'Patient_registry.csv'));design<-fread(file.path(out,'Design_audit.csv'))
 valid<-p$finite_activity & p$both_endpoints_up_BH & p$up_in_recommended_range & p$positive_corrected_AUPR
 check<-data.table(comparison=run,gene_BH_recomputed_identically=isTRUE(all.equal(de$p_adj,de$BH_recomputed,check.attributes=FALSE)),no_duplicated_DE=!anyDuplicated(de[,.(cluster_id,contrast,gene)]),no_duplicated_native_contexts=!anyDuplicated(p[,.(contrast,group,sender,receiver,ligand,receptor)]),unique_patients=!anyDuplicated(md$PatientID),joint_screen_recomputed=identical(p$joint_gene_target_activity_support,valid),designs_estimable=all(design$estimable),minimum_patients=all(design$n_samples>=20),minimum_arm_patients=all(design$min_samples_per_group>=5),minimum_residual_df=all(design$residual_df>=5),interaction_FDR_not_claimed=all(p$interaction_FDR_available%in%FALSE))
 stopifnot(all(unlist(check[,-1])));results[[run]]<-check;cat('CHECKED',run,'\n');flush.console()
}
fwrite(rbindlist(results),file.path(root,'validation',if(partial)'Native_output_checks_partial.csv' else 'Native_output_checks.csv'));cat('Native independent output checks passed',nrow(spec),'comparisons\n')
