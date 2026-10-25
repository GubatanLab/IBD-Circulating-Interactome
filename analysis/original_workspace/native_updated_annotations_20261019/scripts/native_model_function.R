run_model <- function(sp,profile,prepared=NULL) {
 out <- file.path(root,'results',profile,sp$run_id);dir.create(out,recursive=TRUE,showWarnings=FALSE)
 if(file.exists(file.path(out,'complete.txt')))return(fread(file.path(out,'Summary.csv')))
 model_lock<-file.path(out,'model.lock');lock_started<-Sys.time()
 while(!dir.create(model_lock,showWarnings=FALSE)){
  if(as.numeric(difftime(Sys.time(),lock_started,units='mins'))>60)stop('Native model lock timeout')
  Sys.sleep(2)
 }
 model_lock_absolute<-normalizePath(model_lock,winslash='/',mustWork=TRUE)
 stopifnot(startsWith(tolower(model_lock_absolute),paste0(tolower(root),'/results/')))
 on.exit(unlink(model_lock_absolute,recursive=TRUE),add=TRUE)
 if(file.exists(file.path(out,'complete.txt')))return(fread(file.path(out,'Summary.csv')))
 stage <- function(name,expression)checkpoint(file.path(out,'checkpoints'),name,expression)
 fine <- TRUE;within <- grepl('within_state',profile)
 src <- file.path(root,'shared',prepared$resolution,sp$run_id)
 de <- copy(prepared$de);design <- prepared$design;co <- prepared$cohort;admitted <- prepared$admitted;cells <- prepared$cells
 expr <- readRDS(file.path(src,'checkpoints/03_expression.rds'))$value
 names_by_id <- if(fine)setNames(map$fine_state,map$fine_id) else setNames(names(broad_ids),broad_ids)
 broad_by_id <- if(fine)setNames(map$broad,map$fine_id) else names_by_id

 de[,BH_pooled:=p.adjust(p_val,method='BH'),by=contrast]
 de[,BH_within_state:=p.adjust(p_val,method='BH'),by=.(contrast,cluster_id)]
 de[,p_adj:=if(within)BH_within_state else BH_pooled]
 de[,BH_family_size:=if(within).N else NA_integer_,by=.(contrast,cluster_id)]
 if(!within)de[,BH_family_size:=.N,by=contrast]
 de[,BH_scope:=if(within)'within_state_per_contrast' else 'all_tested_states_per_contrast']
 fwrite(de,file.path(out,'Differential_expression_BH.csv.gz'))
 fwrite(co,file.path(out,'Patient_registry.csv'));fwrite(as.data.table(design$audit),file.path(out,'Design_audit.csv'))
 target <- de[gene%in%rownames(ltm),.(background_genes=.N,n_up=sum(p_adj<=.05&logFC>=.25,na.rm=TRUE),n_down=sum(p_adj<=.05&logFC<=-.25,na.rm=TRUE)),by=.(cluster_id,contrast)]
 target[,proportion_up:=n_up/background_genes];target[,up_in_recommended_range:=proportion_up>=.005&proportion_up<=.1]
 target[,receiver_state:=names_by_id[cluster_id]];fwrite(target,file.path(out,'Target_set_audit.csv'))
 activities <- stage('06_ligand_activity',multinichenetr::get_ligand_activities_targets_DEgenes(as_tibble(de),receivers_oi=admitted,ligand_target_matrix=ltm,logFC_threshold=.25,p_val_threshold=.05,p_val_adj=TRUE,top_n_target=250,verbose=TRUE,n.cores=settings$n.cores))
 if(is.logical(activities$ligand_activities$target)) {stopifnot(all(is.na(activities$ligand_activities$target)));activities$ligand_activities$target <- as.character(activities$ligand_activities$target)}
 act <- as.data.table(activities$ligand_activities)
 av <- unique(act[,setdiff(names(act),c('target','ligand_target_weight')),with=FALSE])
 fwrite(av,file.path(out,'Ligand_activities.csv.gz'));fwrite(act,file.path(out,'Ligand_activity_target_links.csv.gz'))
 srde <- multinichenetr::combine_sender_receiver_de(as_tibble(de),as_tibble(de),senders_oi=admitted,receivers_oi=admitted,lr_network=as.data.frame(lr))
 grouping_tbl <- tibble(sample=co$sample_id,group=co$group)
 priorities <- stage('07_native_prioritization',{
  keys <- distinct(expr$sender_receiver_info$frq_df_group[,c('sender','receiver','ligand','receptor')])
  fullfrq <- inner_join(keys,expr$sender_info_ic$frq_df[,c('sample','sender','ligand','fraction_ligand')],by=c('sender','ligand'))
  fullfrq <- inner_join(fullfrq,expr$receiver_info_ic$frq_df[,c('sample','receiver','receptor','fraction_receptor')],by=c('sample','receiver','receptor'))
  fullfrq$ligand_receptor_fraction_prod <- fullfrq$fraction_ligand*fullfrq$fraction_receptor
  nativeinfo <- expr$sender_receiver_info;nativeinfo$frq_df <- distinct(fullfrq)
  seedkey <- keys[keys$sender==keys$receiver,,drop=FALSE][1,,drop=FALSE]
  seedinfo <- .mnn_selected_sample_info(expr,seedkey);nativeinfo$avg_df <- seedinfo$avg_df;nativeinfo$pb_df <- seedinfo$pb_df
  stopifnot(nrow(inner_join(seedinfo$avg_df,seedinfo$pb_df))>=2)
  ans <- multinichenetr::generate_prioritization_tables(sender_receiver_info=nativeinfo,sender_receiver_de=srde,ligand_activities_targets_DEgenes=activities,contrast_tbl=contrast_tbl,sender_receiver_tbl=distinct(srde[,c('sender','receiver')]),grouping_tbl=grouping_tbl,scenario='regular',fraction_cutoff=.05,abundance_data_receiver=expr$abundance_data_receiver,abundance_data_sender=expr$abundance_data_sender,ligand_activity_down=FALSE)
  stopifnot(digest(body(multinichenetr::generate_prioritization_tables),algo='sha256')==native_score_hash);ans
 })
 raw <- as.data.table(priorities$group_prioritization_tbl)
 fwrite(raw,file.path(out,'Native_group_priorities.csv.gz'))
 fwrite(as.data.table(priorities$ligand_activities_target_de_tbl),file.path(out,'Ligand_target_links_with_DE.csv.gz'))
 p <- unique(raw[,setdiff(names(raw),'top_group'),with=FALSE])
 stopifnot(!anyDuplicated(p[,.(contrast,group,sender,receiver,ligand,receptor)]))
 a <- av[direction_regulation=='up',.(contrast,receiver,ligand,native_corrected_AUPR=activity,native_activity_scaled=activity_scaled)]
 p <- merge(p,a,by=c('contrast','receiver','ligand'),all.x=TRUE)
 p <- merge(p,de[,.(contrast,sender=cluster_id,ligand=gene,ligand_logFC=logFC,ligand_BH=p_adj,ligand_BH_pooled=BH_pooled,ligand_BH_within_state=BH_within_state)],by=c('contrast','sender','ligand'),all.x=TRUE)
 p <- merge(p,de[,.(contrast,receiver=cluster_id,receptor=gene,receptor_logFC=logFC,receptor_BH=p_adj,receptor_BH_pooled=BH_pooled,receptor_BH_within_state=BH_within_state)],by=c('contrast','receiver','receptor'),all.x=TRUE)
 p <- merge(p,target[,.(receiver=cluster_id,contrast,receiver_up_target_n=n_up,receiver_background_genes=background_genes,proportion_up,up_in_recommended_range)],by=c('receiver','contrast'),all.x=TRUE)
 p[,`:=`(sender_state=names_by_id[sender],receiver_state=names_by_id[receiver],sender_broad=broad_by_id[sender],receiver_broad=broad_by_id[receiver],profile=profile,run_id=sp$run_id,BH_scope=if(within)'within_state_per_contrast' else 'all_tested_states_per_contrast')]
 p[,clinical_group:=ifelse(group=='GroupA',sp$numerator,sp$denominator)]
 p[,`:=`(finite_activity=is.finite(native_corrected_AUPR)&is.finite(native_activity_scaled)&is.finite(prioritization_score),positive_corrected_AUPR=native_corrected_AUPR>0,ligand_up_BH=ligand_BH<=.05&ligand_logFC>=.25,receptor_up_BH=receptor_BH<=.05&receptor_logFC>=.25)]
 p[,`:=`(either_endpoint_up_BH=ligand_up_BH|receptor_up_BH,both_endpoints_up_BH=ligand_up_BH&receptor_up_BH,both_endpoints_BH=ligand_BH<=.05&receptor_BH<=.05&abs(ligand_logFC)>=.25&abs(receptor_logFC)>=.25)]
 p[,target_evidence_grade:=ifelse(receiver_up_target_n==0,'no_up_targets',ifelse(proportion_up<.005,'sparse_target_set',ifelse(proportion_up>.1,'large_target_set','recommended_target_ratio')))]
 p[,joint_gene_target_activity_support:=finite_activity&both_endpoints_up_BH&up_in_recommended_range&positive_corrected_AUPR]
 p[,either_endpoint_positive_activity:=finite_activity&either_endpoint_up_BH&positive_corrected_AUPR]
 p[,either_endpoint_joint_support:=either_endpoint_positive_activity&up_in_recommended_range]
 p[,`:=`(receiver_relaxed_10=receiver_up_target_n>=10 & proportion_up<=.20,receiver_exploratory_5=receiver_up_target_n>=5 & proportion_up<=.20,same_gene_LR_identity=ligand==receptor,same_state_route=sender==receiver)]
 p[,`:=`(joint_relaxed_10=finite_activity&positive_corrected_AUPR&both_endpoints_up_BH&receiver_relaxed_10,joint_exploratory_5=finite_activity&positive_corrected_AUPR&both_endpoints_up_BH&receiver_exploratory_5,either_relaxed_10=either_endpoint_positive_activity&receiver_relaxed_10,either_exploratory_5=either_endpoint_positive_activity&receiver_exploratory_5)]
 p[,`:=`(sender_annotation_evidence=map$annotation_evidence_flag[match(sender,map$fine_id)],receiver_annotation_evidence=map$annotation_evidence_flag[match(receiver,map$fine_id)],sender_generic=map$generic_residual[match(sender,map$fine_id)],receiver_generic=map$generic_residual[match(receiver,map$fine_id)],ligand_program_marker=ligand%in%program_genes,receptor_program_marker=receptor%in%program_genes)]
 p[,prior_mechanistic_review:=ifelse(ligand=='HLA-DMA'&receptor=='CD74','antigen_loading_association_trans_signaling_not_established','not_systematically_reviewed')]
 p[,`:=`(capture_adjusted=FALSE,ambient_count_layer='DecontX_rounded',interaction_FDR_available=FALSE)]
 setorderv(p,c('group','prioritization_score'),c(1,-1));fwrite(p,file.path(out,'Canonical_priorities_with_evidence.csv.gz'))
 fwrite(p[finite_activity==TRUE],file.path(out,'Finite_activity_priorities.csv.gz'))
 fwrite(p[joint_gene_target_activity_support==TRUE],file.path(out,'Strict_joint_evidence_candidates.csv.gz'))
 fwrite(p[joint_relaxed_10==TRUE|joint_exploratory_5==TRUE|either_exploratory_5==TRUE],file.path(out,'Relaxed_target_candidates_with_flags.csv.gz'))
 valid <- p[finite_activity==TRUE,.(contrast,group,sender,receiver,ligand,receptor)]
 supported <- as.data.table(semi_join(as_tibble(raw),as_tibble(valid),by=c('contrast','group','sender','receiver','ligand','receptor')))
 supported <- unique(supported[,setdiff(names(supported),'top_group'),with=FALSE])
 if(nrow(supported)) {
  topgroups <- supported[,.(top_group=group[prioritization_score==max(prioritization_score)]),by=id]
  supported <- merge(supported,unique(topgroups),by='id',allow.cartesian=TRUE)
 } else supported[,top_group:=character()]
 for(n in c(50,100,250,1000)) {
  top <- if(nrow(supported))multinichenetr::get_top_n_lr_pairs(list(group_prioritization_tbl=supported),top_n=n,rank_per_group=TRUE) else supported
  top <- unique(as.data.table(top)[,.(group,sender,receiver,ligand,receptor)])
  top <- merge(top,p,by=c('group','sender','receiver','ligand','receptor'),all.x=TRUE)
  fwrite(top,file.path(out,paste0('Native_top',n,'_with_evidence.csv.gz')))
 }
 summarize_native(p,expr,grouping_tbl,out,sp,profile,activities,priorities,de,design)
 summary <- data.table(ligand_activity_workers=min(settings$n.cores,length(admitted)),profile=profile,run_id=sp$run_id,status='complete',patients=nrow(co),cells=cells,tested_states=length(admitted),BH_scope=if(within)'within_state_per_contrast' else 'all_tested_states_per_contrast',DE_hypotheses_per_direction=nrow(de)/2,DE_BH_FC_per_direction=sum(de$p_adj<=.05&abs(de$logFC)>=.25,na.rm=TRUE)/2)
 fwrite(summary,file.path(out,'Summary.csv'))
 writeLines(format(Sys.time(),tz='UTC',usetz=TRUE),file.path(out,'complete.txt'))
 cat('COMPLETE',profile,sp$run_id,'\n');flush.console()
 summary
}
