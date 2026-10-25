.libPaths(c('corrected_analysis/R_library',.libPaths()))
suppressPackageStartupMessages({library(multinichenetr);library(dplyr);library(data.table);library(digest)})
root<-'native_updated_annotations_20261019';source(file.path(root,'scripts/native_helpers.R'))
runid<-'Ustekinumab_Responder_vs_Nonresponder';out<-file.path(root,'results/Updated_annotations_pooled_BH',runid);shared<-file.path(root,'shared/UpdatedAnnotations',runid)
p<-fread(file.path(out,'Canonical_priorities_with_evidence.csv.gz'))
stopifnot(any(p$finite_activity))
chosen<-p[finite_activity==TRUE][order(-prioritization_score)][1]
types<-unique(c(chosen$sender,chosen$receiver));if(length(types)<2)types<-c(types,setdiff(unique(p$sender),types)[1]);stopifnot(length(types)==2,!anyNA(types))
expr<-readRDS(file.path(shared,'checkpoints/03_expression.rds'))$value
de<-fread(file.path(out,'Differential_expression_BH.csv.gz'));act<-readRDS(file.path(out,'checkpoints/06_ligand_activity.rds'))$value
if(is.logical(act$ligand_activities$target))act$ligand_activities$target<-as.character(act$ligand_activities$target)
lr<-as.data.frame(fread(file.path(root,'inputs/LR_measured_prior.csv'))[eligible==TRUE,.(ligand,receptor)])
srde<-multinichenetr::combine_sender_receiver_de(as_tibble(de),as_tibble(de),senders_oi=types,receivers_oi=types,lr_network=lr)
co<-fread(file.path(out,'Patient_registry.csv'));grouping<-tibble(sample=co$sample_id,group=co$group)
fullinfo<-multinichenetr::combine_sender_receiver_info_ic(expr$sender_info_ic,expr$receiver_info_ic,senders_oi=types,receivers_oi=types,lr_network=lr)
keys<-distinct(fullinfo$frq_df_group[,c('sender','receiver','ligand','receptor')]);memoryinfo<-expr$sender_receiver_info
for(n in c('avg_df_group','frq_df_group','pb_df_group'))memoryinfo[[n]]<-memoryinfo[[n]]%>%filter(sender%in%types,receiver%in%types)
helperinfo<-.mnn_selected_sample_info(expr,keys);memoryinfo$frq_df<-helperinfo$frq_df
seed<-keys[keys$sender==keys$receiver,,drop=FALSE][1,,drop=FALSE];si<-.mnn_selected_sample_info(expr,seed);memoryinfo$avg_df<-si$avg_df;memoryinfo$pb_df<-si$pb_df
score<-function(info)multinichenetr::generate_prioritization_tables(sender_receiver_info=info,sender_receiver_de=srde,ligand_activities_targets_DEgenes=act,contrast_tbl=data.frame(contrast=c('GroupA-GroupB','GroupB-GroupA'),group=c('GroupA','GroupB')),sender_receiver_tbl=distinct(srde[,c('sender','receiver')]),grouping_tbl=grouping,scenario='regular',fraction_cutoff=.05,abundance_data_receiver=expr$abundance_data_receiver,abundance_data_sender=expr$abundance_data_sender,ligand_activity_down=FALSE)
a<-as.data.table(score(memoryinfo)$group_prioritization_tbl);full<-score(fullinfo);b<-as.data.table(full$group_prioritization_tbl)
key<-c('contrast','group','sender','receiver','ligand','receptor','top_group');setorderv(a,key);setorderv(b,key);stopifnot(nrow(a)>0,identical(a[,..key],b[,..key]))
nums<-names(a)[vapply(a,is.numeric,logical(1))]
delta<-vapply(nums,function(n){stopifnot(identical(is.na(a[[n]]),is.na(b[[n]])));v<-abs(a[[n]]-b[[n]]);if(all(is.na(v)))0 else max(v,na.rm=TRUE)},numeric(1));stopifnot(all(delta<1e-12))
info<-expr;info$sender_receiver_info<-helperinfo;export<-as.data.table(.mnn_expression_samples(info,grouping,10));native<-as.data.table(full$sample_prioritization_tbl)
sk<-c('sample','sender','receiver','ligand','receptor');joined<-merge(export,native,by=sk,suffixes=c('_export','_native'));stopifnot(nrow(joined)==nrow(export))
measurements<-c('avg_ligand','avg_receptor','ligand_receptor_prod','fraction_ligand','fraction_receptor','ligand_receptor_fraction_prod','pb_ligand','pb_receptor','ligand_receptor_pb_prod','scaled_LR_prod','scaled_LR_frac','scaled_LR_pb_prod')
diagnostic<-rbindlist(lapply(measurements,function(n){x<-joined[[paste0(n,'_export')]];y<-joined[[paste0(n,'_native')]];v<-abs(x-y);data.table(measurement=n,missing_disagreement=sum(is.na(x)!=is.na(y)),maximum_difference=if(all(is.na(v)))0 else max(v,na.rm=TRUE))}))
fwrite(diagnostic,file.path(root,'validation/Patient_measurement_diagnostic.csv'))
for(n in measurements){bad<-which(is.na(joined[[paste0(n,'_export')]])!=is.na(joined[[paste0(n,'_native')]]));if(length(bad))fwrite(joined[bad,c(sk,paste0(n,c('_export','_native'))),with=FALSE],file.path(root,'validation',paste0('Mismatch_',n,'.csv')))}
sdiff<-diagnostic$maximum_difference;names(sdiff)<-diagnostic$measurement;stopifnot(all(diagnostic$missing_disagreement==0),all(sdiff<1e-10))
fwrite(rbindlist(list(data.table(check=paste0('group_',nums),maximum_absolute_difference=delta),data.table(check=paste0('patient_measurement_',measurements),maximum_absolute_difference=sdiff))),file.path(root,'validation/Native_expansion_equivalence.csv'))
writeLines(c(paste('Comparison:',runid),paste('Two-state audit:',paste(types,collapse=', ')),paste('Group rows:',nrow(a)),paste('Patient rows:',nrow(joined)),'The bounded and full native expansions match for this selected two-state test. Global production group scores retain the full context universe; this validation does not replace them.'),file.path(root,'validation/Native_expansion_equivalence.txt'))
cat('NATIVE EQUIVALENCE PASSED',nrow(a),nrow(joined),'\n')
