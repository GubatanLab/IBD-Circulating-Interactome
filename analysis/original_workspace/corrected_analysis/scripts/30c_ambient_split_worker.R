options(warn=1);mem.maxVSize(8192)
.libPaths(c('corrected_analysis/R_library',.libPaths()))
suppressPackageStartupMessages(library(Matrix));suppressPackageStartupMessages(library(data.table));suppressPackageStartupMessages(library(celda))
args<-commandArgs(TRUE);worker<-as.integer(args[1]);workers<-as.integer(args[2])
out<-'corrected_analysis/ambient_correction';pd<-file.path(out,'patients')
d<-fread(file.path(out,'baseline_annotation_map.csv.gz'));patients<-unique(d$PatientID);patients<-patients[seq_along(patients)%%4==2];patients<-patients[seq_along(patients)%%workers==worker]
genes<-fread(file.path(out,'model_and_marker_genes.csv'))$gene
for(p in patients){
 dest<-file.path(pd,paste0(p,'_ambient.rds'));done<-file.path(pd,paste0(p,'_ambient.done'));if(file.exists(done))next
 input<-file.path(pd,paste0(p,'_input.rds'));waited<-0
 while(!file.exists(input)&&waited<3600){Sys.sleep(10);waited<-waited+10}
 stopifnot(file.exists(input));Sys.sleep(1)
 a<-tryCatch(readRDS(input),error=function(e)NULL)
 while(is.null(a)&&waited<3600){Sys.sleep(10);waited<-waited+10;a<-tryCatch(readRDS(input),error=function(e)NULL)}
 stopifnot(!is.null(a));x<-a$expression;md<-a$metadata
 cat(format(Sys.time()),'START',p,ncol(x),'\n');flush.console()
 if(a$raw_counts){
  res<-tryCatch(celda::decontX(x,seed=20260927,maxIter=500,estimateDelta=TRUE,verbose=FALSE),error=function(e)e)
  if(inherits(res,'error')){writeLines(conditionMessage(res),file.path(pd,paste0(p,'_error.txt')));next}
  y<-res$decontXcounts;stopifnot(identical(dimnames(x),dimnames(y)),all(y@x>=0),max(y-x)<1e-6)
  md[,`:=`(estimated_contamination=res$contamination,ambient_cluster=res$z,ambient_status='DecontX sensitivity')]
  estimates<-res$estimates;rm(res)
 }else{y<-x;md[,`:=`(estimated_contamination=NA_real_,ambient_cluster=NA_integer_,ambient_status='Uncorrected S6A: original counts unavailable')];estimates<-NULL}
 md[,`:=`(before_total=Matrix::colSums(x),after_total=Matrix::colSums(y),before_genes=Matrix::colSums(x>0),after_genes=Matrix::colSums(y>0))]
 md[,removed_fraction:=if(a$raw_counts)1-after_total/before_total else NA_real_]
 for(mode in c('before','after')){
  z<-if(mode=='before')x else y;tot<-Matrix::colSums(z)
  # Keep exact whole-library normalization before feature selection.
  g<-intersect(genes,rownames(z));z<-z[g,,drop=FALSE]%*%Diagonal(x=ifelse(tot>0,10000/tot,0));z@x<-log1p(z@x)
  writeMM(z,file.path(pd,paste0(p,'_',mode,'.mtx')))
  if(mode=='before')fwrite(data.table(gene=g),file.path(pd,paste0(p,'_genes.csv')))
 }
 fwrite(md,file.path(pd,paste0(p,'_metadata.csv.gz')))
 saveRDS(list(expression=y,metadata=md,estimates=estimates,raw_counts=a$raw_counts),dest)
 writeLines('Complete',done)
 cat(format(Sys.time()),'COMPLETE',p,'\n');flush.console();rm(a,x,y,md);gc()
}
capture.output(sessionInfo(),file=file.path(out,paste0('worker_',worker,'_session.txt')))

