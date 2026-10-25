.libPaths(c('corrected_analysis/R_library',.libPaths()))
options(warn=1)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(Matrix);library(data.table);library(SingleCellExperiment);library(multinichenetr);library(dplyr);library(digest)})
setDTthreads(2)
root <- normalizePath('native_updated_annotations_20261019',winslash='/',mustWork=TRUE)
source(file.path(root,'scripts/native_helpers.R'))
# Explicitly create valid compressed header-only exports when no rows qualify.
fwrite <- function(x,file,...) {
 if(nrow(x)==0L && grepl('\\.gz$',file)) {con<-gzfile(file,'wt');on.exit(close(con));write.table(as.data.frame(x),con,sep=',',row.names=FALSE,col.names=TRUE,na='');invisible(NULL)}
 else data.table::fwrite(x,file,...)
}
md <- fread(file.path(root,'inputs/patient_metadata.csv'))
program_genes <- unique(fread(file.path(root,'inputs/Excluded_program_genes.csv'))$gene)
map <- fread(file.path(root,'inputs/State_mapping.csv'))
broad_ids <- c(B='BR_B',T='BR_T',NK='BR_NK',Monocyte='BR_Monocyte')
settings <- list(min_cells=10,fraction_cutoff=.05,min_sample_prop=.5,logFC_threshold=.25,p_val_threshold=.05,p_val_adj=TRUE,top_n_target=250,n.cores=3L,seed=20261018)
set.seed(settings$seed)
lr <- fread(file.path(root,'inputs/LR_measured_prior.csv'))[eligible==TRUE,.(ligand,receptor)]
resource_manifest<-fread(file.path(root,'resources/Resource_manifest.csv'))
actual_hash<-vapply(resource_manifest$filename,function(p)digest(file=file.path(root,'resources',p),algo='sha256'),character(1))
stopifnot(identical(tolower(unname(actual_hash)),tolower(resource_manifest$sha256)))
fwrite(data.table(filename=resource_manifest$filename,sha256=actual_hash,verified=TRUE),file.path(root,'validation/Prior_hashes.csv'))
ltm <- readRDS(file.path(root,'resources/ligand_target_matrix_nsga2r_final.rds'))
native_score_hash <- digest(body(multinichenetr::generate_prioritization_tables),algo='sha256')
stopifnot(nrow(lr)==2264L,nrow(md)==244L,!anyDuplicated(md$sample_id),!anyDuplicated(md$PatientID))
contrast_tbl <- data.frame(contrast=c('GroupA-GroupB','GroupB-GroupA'),group=c('GroupA','GroupB'))
contrasts_oi <- "'GroupA-GroupB','GroupB-GroupA'"
specs <- fread(file.path(root,'inputs/Requested_comparisons.csv'),na.strings=NULL)
fwrite(specs,file.path(root,'inputs/Requested_comparisons.csv'))
fwrite(data.table(setting=names(settings),value=vapply(settings,as.character,character(1))),file.path(root,'inputs/Settings.csv'))

checkpoint <- function(folder,name,expression) {
 dir.create(folder,recursive=TRUE,showWarnings=FALSE);p <- file.path(folder,paste0(name,'.rds'))
 if(file.exists(p))return(readRDS(p)$value)
 cat(format(Sys.time(),tz='UTC'),'STAGE',basename(dirname(folder)),name,'\n');flush.console()
 warns<-character();t<-proc.time()[3]
 value<-withCallingHandlers(force(expression),warning=function(w){warns<<-unique(c(warns,conditionMessage(w)));invokeRestart('muffleWarning')})
 saveRDS(list(value=value,warnings=warns,seconds=proc.time()[3]-t),paste0(p,'.writing'),compress=FALSE)
 stopifnot(file.rename(paste0(p,'.writing'),p));value
}
cohort_for <- function(sp) {
 scope <- md[[sp$field]]%in%c(sp$numerator,sp$denominator)
 if(nzchar(sp$diagnosis))scope<-scope&md$Diagnosis1==sp$diagnosis
 if(nzchar(sp$drug))scope<-scope&md$Biologic%in%(if(sp$drug=='POOLED')c('AntiTNF','Vedolizumab','Ustekinumab') else sp$drug)&md$Diagnosis1%in%c('CD','UC')
 co<-copy(md[scope]);required<-c('Age','Sex',if(nzchar(sp$drug))'Diagnosis1',if(sp$drug=='POOLED')'Biologic');bad<-!complete.cases(co[,..required]);fwrite(co[bad],file.path(root,'audit',paste0(sp$run_id,'_missing_covariate_exclusions.csv')));co<-co[!bad];co[,group:=ifelse(get(sp$field)==sp$numerator,'GroupA','GroupB')]
 stopifnot(!anyDuplicated(co$sample_id),!anyDuplicated(co$PatientID));co
}

prepare_model <- function(sp,resolution,allsce) {
 folder<-file.path(root,'shared',resolution,sp$run_id);dir.create(folder,recursive=TRUE,showWarnings=FALSE)
 if(file.exists(file.path(folder,'prepared.rds'))){saved<-readRDS(file.path(folder,'prepared.rds'));saved$folder<-folder;return(saved)}
 lock<-file.path(folder,'preparation.lock');started<-Sys.time()
 while(!dir.create(lock,showWarnings=FALSE)){
  if(as.numeric(difftime(Sys.time(),started,units='mins'))>45)stop('Preparation lock timeout')
  Sys.sleep(2)
 }
 lock_absolute<-normalizePath(lock,winslash='/',mustWork=TRUE)
 stopifnot(startsWith(tolower(lock_absolute),paste0(tolower(root),'/shared/')))
 on.exit(unlink(lock_absolute,recursive=TRUE),add=TRUE)
 if(file.exists(file.path(folder,'prepared.rds'))){saved<-readRDS(file.path(folder,'prepared.rds'));saved$folder<-folder;return(saved)}
 stage<-function(name,expression)checkpoint(file.path(folder,'checkpoints'),name,expression)
 co<-cohort_for(sp);covs<-c('Age','Sex',if(nzchar(sp$drug))'Diagnosis1',if(sp$drug=='POOLED')'Biologic')
 if(is.null(allsce))allsce<-readRDS(file.path(root,'inputs/Updated_annotations_corrected_SCE.rds'))
 sce<-allsce[,allsce$sample_id%in%co$sample_id];rm(allsce);gc(FALSE);sce$fine_state_id<-sce$celltype
 if(resolution=='Broad')sce$celltype<-unname(broad_ids[sce$broad])
 sce$group<-co$group[match(sce$sample_id,co$sample_id)]
 for(v in c('Sex','Diagnosis1','Biologic'))colData(sce)[[v]]<-droplevels(factor(colData(sce)[[v]]))
 data<-as.data.frame(colData(sce));design<-.mnn_design_audit(data,covs,10,contrast_tbl$contrast)
 audit<-as.data.table(design$audit);audit[,eligible:=estimable&n_samples>=20&min_samples_per_group>=5&residual_df>=5]
 fwrite(audit,file.path(folder,'State_eligibility.csv'));admitted<-audit[eligible==TRUE,celltype];stopifnot(length(admitted)>0)
 sce<-sce[,sce$celltype%in%admitted];data<-as.data.frame(colData(sce));design<-.mnn_design_audit(data,covs,10,contrast_tbl$contrast)
 fwrite(co,file.path(folder,'Patient_registry.csv'));fwrite(as.data.table(design$audit),file.path(folder,'Design_audit.csv'));fwrite(as.data.table(design$cell_counts),file.path(folder,'Patient_state_cell_counts.csv'))
 fwrite(co[,.N,by=.(Biologic,Diagnosis1,Inflammation1)],file.path(folder,'Cohort_balance.csv'))
 abundance<-stage('01_abundance',.mnn_abundance_tables(multinichenetr::get_abundance_info(sce,sample_id='sample_id',group_id='group',celltype_id='celltype',min_cells=10,senders_oi=admitted,receivers_oi=admitted,batches=NA)))
 fractions<-stage('02_fractions',.mnn_compact_fractions(sce,data,settings,as.data.frame(lr),stage,abundance))
 expressed<-unique(fractions$expressed_df$gene[fractions$expressed_df$expressed%in%TRUE]);sce<-sce[intersect(rownames(sce),expressed),]
 expr<-stage('03_expression',.mnn_compact_expression(sce,data,settings,as.data.frame(lr),stage,abundance,fractions,admitted))
 des<-lapply(admitted,function(ct)stage(paste0('04_DE_',ct),{
  ds<-design$designs[[ct]];oi<-sce[,sce$celltype==ct&sce$sample_id%in%ds$metadata$sample_id]
  for(v in c('Sex','Diagnosis1','Biologic'))colData(oi)[[v]]<-droplevels(factor(colData(oi)[[v]]))
  multinichenetr::perform_muscat_de_analysis(oi,sample_id='sample_id',celltype_id='celltype',group_id='group',batches=NA,covariates=if(length(ds$covariates_used))ds$covariates_used else NA,contrasts=contrasts_oi,expressed_df=fractions$expressed_df,assay_oi_pb='counts',fun_oi_pb='sum',de_method_oi='edgeR',min_cells=10)$de_output_tidy
 }))
 de<-as.data.table(bind_rows(des));stopifnot(nrow(de)>0,!anyDuplicated(de[,.(cluster_id,contrast,gene)]));fwrite(de,file.path(folder,'Unadjusted_native_DE.csv.gz'))
 tested_audit<-data.table(celltype=admitted,native_DE_returned=admitted%in%de$cluster_id)
 fwrite(tested_audit,file.path(folder,'Native_DE_state_coverage.csv'))
 stopifnot(all(tested_audit$native_DE_returned))
 payload<-list(folder=folder,de=de,design=design,cohort=co,admitted=admitted,cells=nrow(data),resolution=resolution,covariates=covs)
 saveRDS(payload,file.path(folder,'prepared.rds.writing'),compress=FALSE)
 stopifnot(file.rename(file.path(folder,'prepared.rds.writing'),file.path(folder,'prepared.rds')))
 cat('PREPARED',resolution,sp$run_id,nrow(co),'patients',nrow(data),'cells',length(admitted),'states\n');flush.console();payload
}
source(file.path(root,'scripts/native_model_function.R'))

source(file.path(root,'scripts/summarize_native.R'))
args<-commandArgs(trailingOnly=TRUE);phase<-if(length(args))args[1] else 'all'
if(length(args)>1)specs<-specs[run_id%in%args[-1]]
setorder(specs,n_patients)

status<-list()
for(i in seq_len(nrow(specs))){
 sp<-specs[i];cat('BEGIN',sp$run_id,phase,'\n');flush.console()
 status[[sp$run_id]]<-tryCatch({
  if(phase=='model'){
   ready<-file.path(root,'shared/UpdatedAnnotations',sp$run_id,'prepared.rds');start_wait<-Sys.time()
   while(!file.exists(ready)){
    err<-file.path(root,'diagnostics',paste0(sp$run_id,'_prepare_error.txt'))
    if(file.exists(err))stop(paste('Preparation failed:',readLines(err)))
    if(as.numeric(difftime(Sys.time(),start_wait,units='mins'))>90)stop('Preparation wait exceeded 90 minutes')
    Sys.sleep(5)
   }
  }
  ready<-file.path(root,'shared/UpdatedAnnotations',sp$run_id,'prepared.rds')
  if(file.exists(ready)){prepared<-readRDS(ready)} else {
   stopifnot(phase%in%c('all','prepare'));prepared<-prepare_model(sp,'UpdatedAnnotations',NULL);gc(FALSE)
  }
  gc(FALSE)
  prepared$folder<-file.path(root,'shared','UpdatedAnnotations',sp$run_id)
  if(phase!='prepare')run_model(sp,'Updated_annotations_pooled_BH',prepared) else data.table(run_id=sp$run_id,status='prepared')
 },error=function(e){dir.create(file.path(root,'diagnostics'),showWarnings=FALSE);writeLines(conditionMessage(e),file.path(root,'diagnostics',paste0(sp$run_id,'_',phase,'_error.txt')));cat('ERROR',conditionMessage(e),'\n');data.table(run_id=sp$run_id,status='error',error=conditionMessage(e))})
 fwrite(rbindlist(status,fill=TRUE),file.path(root,paste0('Run_status_',phase,'_',specs$run_id[1],'.csv')));gc(FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(root,paste0('provenance/SessionInfo_',phase,'_',specs$run_id[1],'.txt')))
print(rbindlist(status,fill=TRUE));cat('PHASE COMPLETE',phase,'\n')
if(any(vapply(status,function(x)x$status=='error',logical(1))))quit(status=1)


