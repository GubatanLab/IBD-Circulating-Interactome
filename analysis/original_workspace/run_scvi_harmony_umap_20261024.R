options(warn=1)
.libPaths(c('corrected_analysis/R_library',.libPaths()))
Sys.setenv(OMP_NUM_THREADS='6',OPENBLAS_NUM_THREADS='6',MKL_NUM_THREADS='6')
suppressPackageStartupMessages({library(Matrix);library(data.table);library(harmony);library(uwot);library(digest)})
setDTthreads(6)
root<-'manuscript_supplement_tables_scvi_20261024'
cat(format(Sys.time()),'READ AND RECONCILE EMBEDDINGS\n');flush.console()
a<-fread('manuscript_cohort_umap_20261022/source_data/UMAP_cell_membership.csv.gz')
a[,umap_landmark:=NULL]
stopifnot(nrow(a)==634360,uniqueN(a$PatientID)==244,!anyDuplicated(a$cell_key))
m<-readRDS('multinichenet_cleaned/input/source_metadata.rds')
e<-readRDS(file.path(root,'analysis/Source_embeddings_SCVI_50.rds'))
stopifnot(ncol(e)==50,!anyDuplicated(rownames(e)),all(is.finite(e)))
j<-match(rownames(e),m$cell_barcode);stopifnot(!anyNA(j))
m<-m[j]
ii<-match(m$canonical_cell_key,a$cell_key);keep<-!is.na(ii)
m<-m[keep];e<-e[keep,,drop=FALSE];ii<-ii[keep]
stopifnot(all(as.character(m$PatientID)==a$PatientID[ii]),all(as.character(m$Batch)==a$Batch[ii]))
ncopy<-tabulate(ii,nbins=nrow(a));stopifnot(all(ncopy>=1))
# Average only repeated records of the same physical capture/donor/barcode cell.
scvi<-rowsum(e,group=ii,reorder=TRUE)/ncopy
stopifnot(nrow(scvi)==nrow(a),identical(as.integer(rownames(scvi)),seq_len(nrow(a))))
rownames(scvi)<-a$cell_key
err<-sqrt(rowSums((e-scvi[ii,,drop=FALSE])^2))
dup<-data.table(cell_key=m$canonical_cell_key,source_cell=m$cell_barcode,deviation_from_physical_mean=err)
dupsummary<-dup[,.(source_records=.N,max_deviation=max(deviation_from_physical_mean)),by=cell_key]
fwrite(dupsummary,file.path(root,'source_data/Embedding_duplicate_audit.csv.gz'))
fwrite(m[,.(source_cell=cell_barcode,cell_key=canonical_cell_key,PatientID,Batch)],file.path(root,'source_data/Embedding_source_to_physical_cell_map.csv.gz'))
fwrite(data.table(check=c('included_cells','matched_cells','participants','batches','source_records','cells_with_repeated_records','repeated_cells_with_nonidentical_embeddings','maximum_within_cell_deviation'),value=c(nrow(a),sum(ncopy>0),uniqueN(a$PatientID),uniqueN(a$Batch),nrow(e),sum(ncopy>1),sum(dupsummary$max_deviation>1e-8),max(err))),file.path(root,'validation/Embedding_alignment_checks.csv'))
cat('MATCHED',nrow(a),'CELLS',uniqueN(a$PatientID),'PATIENTS',uniqueN(a$Batch),'CAPTURES',sum(ncopy>1),'DUPLICATE-COPY CELLS MAX DEVIATION',max(err),'\n');flush.console()
rm(m,e,dup,dupsummary,err,ii,j,keep);gc(FALSE)
hf<-file.path(root,'analysis/SCVI_Harmony_embeddings.rds')
if(!file.exists(hf)) {
 set.seed(20261024)
 cat(format(Sys.time()),'HARMONY ON ALL UNIQUE MANUSCRIPT CELLS\n');flush.console()
 ho<-harmony::RunHarmony(data_mat=scvi,meta_data=data.frame(Batch=a$Batch,row.names=a$cell_key),vars_use='Batch',theta=2,sigma=.1,lambda=NULL,nclust=100L,max_iter=20L,early_stop=TRUE,ncores=6L,return_object=TRUE,verbose=TRUE)
 h<-t(ho$getZcorr());rownames(h)<-a$cell_key;colnames(h)<-paste0('SCVI_Harmony_',seq_len(ncol(h)))
 stopifnot(identical(dim(h),dim(scvi)),all(is.finite(h)))
 saveRDS(h,hf,compress=FALSE)
 conv<-tryCatch(as.numeric(ho$objective_harmony),error=function(e) numeric())
 fwrite(data.table(step=seq_along(conv),objective=conv),file.path(root,'validation/Harmony_objective.csv'))
 rm(ho);gc(FALSE)
} else h<-readRDS(hf)
rm(scvi);gc(FALSE)
# Fit UMAP jointly to every manuscript cell. No landmarks or clinical labels.
uf<-file.path(root,'analysis/SCVI_Harmony_UMAP.rds')
if(!file.exists(uf)) {
 set.seed(20261024)
 cat(format(Sys.time()),'UMAP ON ALL',nrow(h),'CELLS\n');flush.console()
 uv<-uwot::umap(h,n_neighbors=30L,n_components=2L,metric='euclidean',min_dist=.3,spread=1,n_epochs=300L,init='spectral',n_threads=6L,n_sgd_threads=6L,verbose=TRUE,seed=20261024)
 rownames(uv)<-a$cell_key;colnames(uv)<-c('UMAP1','UMAP2')
 stopifnot(nrow(uv)==nrow(a),all(is.finite(uv)))
 saveRDS(uv,uf,compress=FALSE)
} else uv<-readRDS(uf)
stopifnot(identical(rownames(uv),a$cell_key))
a[,`:=`(UMAP1=uv[,1],UMAP2=uv[,2])]
fwrite(a,file.path(root,'source_data/SCVI_Harmony_Analysis_Cohort_UMAP.csv.gz'))
fwrite(a[,.(cells=.N,participants=uniqueN(PatientID)),by=cell_type],file.path(root,'source_data/UMAP_population_counts.csv'))
settings<-data.table(parameter=c('source_object','source_object_sha256','source_reduction','source_dimensions','source_scvi_refitted','source_scvi_training_details','physical_cell_rule','cells','participants','captures','harmony_version','harmony_batch_variable','harmony_theta','harmony_sigma','harmony_lambda','harmony_nclust','harmony_max_iter','harmony_early_stop','harmony_cores','UMAP_version','UMAP_fit_cells','UMAP_neighbors','UMAP_min_dist','UMAP_spread','UMAP_metric','UMAP_epochs','UMAP_init','UMAP_threads','UMAP_sgd_threads','seed','clinical_annotation_used_for_new_fitting','ambient_correction_status','role'),value=c('PBMC_metadata_cleaned.rds',digest(file='PBMC_metadata_cleaned.rds',algo='sha256'),'SCVI_50','50','FALSE','not available in supplied latent export','mean source latent vectors within identical capture/donor/barcode key before Harmony',nrow(a),uniqueN(a$PatientID),uniqueN(a$Batch),as.character(packageVersion('harmony')),'Batch','2','0.1','automatic','100','20','TRUE','6',as.character(packageVersion('uwot')),nrow(a),'30','0.3','1','euclidean','300','spectral','6','6','20261024','FALSE','source SCVI embedding predates current ambient correction; not recomputed from corrected counts','visualization only; no annotation, clinical, downstream or patient-model refit'))
fwrite(settings,file.path(root,'source_data/SCVI_Harmony_UMAP_settings.csv'))
writeLines(capture.output(sessionInfo()),file.path(root,'validation/R_SCVI_Harmony_UMAP_session.txt'))
file.copy('run_scvi_harmony_umap_20261024.R',file.path(root,'scripts/run_scvi_harmony_umap_20261024.R'),overwrite=TRUE)
writeLines('Complete',file.path(root,'analysis/UMAP_complete.txt'))
cat(format(Sys.time()),'COMPLETE\n')
