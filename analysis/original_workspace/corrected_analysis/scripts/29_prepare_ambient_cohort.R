options(warn=1);mem.maxVSize(24576)
suppressPackageStartupMessages(library(Matrix));suppressPackageStartupMessages(library(data.table))
out<-'corrected_analysis/ambient_correction';dir.create(file.path(out,'patients'),showWarnings=FALSE)
d<-fread(file.path(out,'baseline_annotation_map.csv.gz'))
for(src in unique(d$source)){
 q<-d[source==src];todo<-unique(q$PatientID);todo<-todo[!file.exists(file.path(out,'patients',paste0(todo,'_input.rds')))]
 if(!length(todo))next
 cat(format(Sys.time()),'READ',src,'\n');flush.console()
 obj<-readRDS(file.path('C:/Users/johng/OneDrive/Desktop/MultiNicheNet May 2026',paste0(if(src=='UCControlAllPBMC2026')'UCControlPBMC2026'else src,'.rds')))
 counts<-methods::slot(methods::slot(obj,'assays')[['RNA']],'counts');rm(obj);gc()
 for(p in todo){
  md<-q[PatientID==p];stopifnot(uniqueN(md$Batch)==1,identical(colnames(counts)[md$row_index],md$cell_barcode))
  x<-counts[,md$row_index,drop=FALSE];raw<-unique(md$Batch)!='S6A'
  if(raw)stopifnot(all(abs(x@x-round(x@x))<1e-8))else x@x<-expm1(x@x)
  x<-x[Matrix::rowSums(x)>0,,drop=FALSE]
  saveRDS(list(expression=x,metadata=md,raw_counts=raw),file.path(out,'patients',paste0(p,'_input.rds')))
  cat(format(Sys.time()),'SAVED',p,ncol(x),'raw',raw,'\n');flush.console()
 }
 rm(counts);gc()
}
cat('PREPARATION COMPLETE\n')
