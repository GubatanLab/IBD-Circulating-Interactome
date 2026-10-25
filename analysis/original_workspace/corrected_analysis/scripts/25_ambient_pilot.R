options(warn=1);mem.maxVSize(16384)
.libPaths(c('corrected_analysis/R_library',.libPaths()))
suppressPackageStartupMessages(library(data.table));suppressPackageStartupMessages(library(Matrix));suppressPackageStartupMessages(library(celda))
out<-'corrected_analysis/ambient_correction';dir.create(out,recursive=TRUE,showWarnings=FALSE)
base<-file.path(out,'baseline_annotation_map.csv.gz');if(!file.exists(base))stopifnot(file.copy('corrected_analysis/annotation/all_cell_reannotation_map.csv.gz',base))
d<-fread(base);patient<-'P37';q<-d[PatientID==patient];stopifnot(uniqueN(q$source)==1,all(q$Batch!='S6A'))
file<-file.path(out,paste0(patient,'_raw.rds'))
say<-function(...){cat(format(Sys.time()),...,'\n');flush.console()}
if(file.exists(file))x<-readRDS(file)else{
 say('READ CD SOURCE');obj<-readRDS('C:/Users/johng/OneDrive/Desktop/MultiNicheNet May 2026/CDPBMC2026.rds')
 cts<-methods::slot(methods::slot(obj,'assays')[['RNA']],'counts');stopifnot(identical(colnames(cts)[q$row_index],q$cell_barcode))
 x<-cts[,q$row_index,drop=FALSE];x<-x[Matrix::rowSums(x)>0,,drop=FALSE];rm(obj,cts);gc();saveRDS(x,file)
}
stopifnot(all(x@x>=0),all(abs(x@x-round(x@x))<1e-8))
say('DECONTX PILOT',patient,ncol(x),'cells',nrow(x),'expressed genes')
if(file.exists(file.path(out,paste0(patient,'_decontx.rds'))))result<-readRDS(file.path(out,paste0(patient,'_decontx.rds')))else{
 result<-celda::decontX(x,seed=20260927,maxIter=500,estimateDelta=TRUE,verbose=TRUE)
 saveRDS(result,file.path(out,paste0(patient,'_decontx.rds')))
}
y<-result$decontXcounts;stopifnot(identical(dimnames(x),dimnames(y)),min(y@x)>=0,max(y-x)<=1e-6)
q[,`:=`(original_total=Matrix::colSums(x),corrected_total=Matrix::colSums(y),estimated_contamination=result$contamination)]
q[,removed_fraction:=1-corrected_total/original_total]
fwrite(q,file.path(out,paste0(patient,'_cell_qc.csv.gz')))
saveRDS(list(expression=y,metadata=q),file.path(out,paste0(patient,'_corrected_query.rds')))
writeLines(capture.output(str(result,max.level=2)),file.path(out,paste0(patient,'_result_structure.txt')))
capture.output(sessionInfo(),file=file.path(out,'pilot_session_info.txt'))
say('PILOT COMPLETE');print(q[,.(cells=.N,median_contamination=median(estimated_contamination),median_removed=median(removed_fraction),zero_after=sum(corrected_total==0)),by=new_celltype])
