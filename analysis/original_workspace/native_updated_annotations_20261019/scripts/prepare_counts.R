options(warn=1)
.libPaths(c('corrected_analysis/R_library',.libPaths()))
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(Matrix);library(data.table);library(SeuratObject);library(SingleCellExperiment);library(digest)})
setDTthreads(2);root<-'native_updated_annotations_20261019'
source(file.path(root,'scripts/native_helpers.R'))
src<-'remaining_cell_resolution_20261019/objects/IBD_remaining_cells_resolved_no_granulocytes_Seurat.rds'
sha<-digest(file=src,algo='sha256')
stopifnot(sha=='d315de2ad64e541c363e95d26355dc170bf011004606710c84b708221e32b96b')
obj<-readRDS(src);a<-as.data.table(obj[[]],keep.rownames='cell_key')
stopifnot(nrow(obj)==14296,ncol(obj)==910873,all(a$cell_type!='Granulocyte'),sum(a$analysis_included)==634360)
fwrite(a[,.(cells=.N,patients=uniqueN(PatientID)),by=.(cell_type,resolution_tier,analysis_included)],file.path(root,'audit/Input_annotation_accounting.csv'))
keep<-a$analysis_included%in%TRUE
x<-LayerData(obj,assay='RNA',layer='counts')[,keep,drop=FALSE];a<-a[keep]
rm(obj);gc(FALSE)
.mnn_validate_counts(x)
stopifnot(identical(colnames(x),a$cell_key),!anyDuplicated(a$cell_key),!any(a$cell_type%in%c('Granulocyte','Unassigned','Uncertain')))
md<-fread(file.path(root,'inputs/patient_metadata.csv'));j<-match(a$PatientID,md$PatientID);stopifnot(!anyNA(j))
for(n in c('Age','Sex','Diagnosis1','Inflammation1','Biologic')) {
 if(n%in%names(a))stopifnot(all(as.character(a[[n]])==as.character(md[[n]][j]) | (is.na(a[[n]])&is.na(md[[n]][j]))))
 a[[n]]<-md[[n]][j]
}
a[,`:=`(sample_id=PatientID,celltype=paste0('BR_',cell_type),state=cell_type,broad=cell_type)]
family<-c('T_NK_lymphocyte','B_lineage','Mononuclear_myeloid')
map<-unique(a[,.(fine_id=celltype,fine_state=state,broad)])
map[,`:=`(annotation_evidence_flag=ifelse(broad%in%family,'RNA_supported_broad_family_specific_identity_unresolved','RNA_supported_cell_type'),generic_residual=broad%in%family)]
map[broad=='Dendritic_like',annotation_evidence_flag:='RNA_supported_DC_like_myeloid_with_atlas_discordance']
setorder(map,fine_id);fwrite(map,file.path(root,'inputs/State_mapping.csv'))
fwrite(a,file.path(root,'inputs/Native_cell_metadata_with_evidence.csv.gz'))
fwrite(a[,.(cells=.N,patients=uniqueN(PatientID)),by=.(celltype,state,resolution_tier,newly_resolved)],file.path(root,'audit/Included_annotation_evidence.csv'))
fwrite(a[,.(n_cells=.N),by=.(sample_id,celltype,state)],file.path(root,'inputs/Patient_state_cell_counts.csv'))
cd<-as.data.frame(a);rownames(cd)<-a$cell_key
sce<-SingleCellExperiment(assays=list(counts=x),colData=S4Vectors::DataFrame(cd))
metadata(sce)<-list(source=normalizePath(src,winslash='/'),source_sha256=sha,count_layer='DecontX_rounded',TCR_BCR_used=FALSE,granulocytes_excluded=TRUE)
stopifnot(ncol(sce)==634360,uniqueN(sce$sample_id)==244,uniqueN(sce$celltype)==13)
saveRDS(sce,file.path(root,'inputs/Updated_annotations_corrected_SCE.rds'),compress=FALSE)
fwrite(data.table(source=src,sha256=sha,cells=ncol(sce),patients=uniqueN(sce$sample_id),genes=nrow(sce),populations=uniqueN(sce$celltype),granulocytes=0,counts='DecontX_rounded'),file.path(root,'validation/Input_checks.csv'))
writeLines('Complete',file.path(root,'inputs/counts_complete.txt'));cat('INPUT COMPLETE',ncol(sce),'cells\n')
