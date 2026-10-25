options(warn=1);mem.maxVSize(24576)
suppressPackageStartupMessages(library(data.table));suppressPackageStartupMessages(library(Matrix))
out<-'corrected_analysis/ambient_correction';dir.create(out,recursive=TRUE,showWarnings=FALSE)
root<-'C:/Users/johng/OneDrive/Desktop/MultiNicheNet May 2026'
files<-c('CDControlPBMC2026.rds','ML Models/manuscript_figures/PBMC2026Ustekinumab.rds','ML Models/manuscript_figures/PBMC2026Vedolizumab.rds','ML Models/manuscript_figures/PBMC2026AntiTNF.rds')
res<-list()
for(f in files){
 cat(format(Sys.time()),'READ ALTERNATIVE',f,'\n');flush.console()
 obj<-readRDS(file.path(root,f));md<-as.data.table(methods::slot(obj,'meta.data'),keep.rownames='cell_barcode')
 x<-methods::slot(methods::slot(obj,'assays')[['RNA']],'counts');rm(obj);gc()
 jj<-which(md$Batch=='S6A');integer_column<-vapply(jj,function(j){v<-x@x[seq.int(x@p[j]+1L,x@p[j+1L])];length(v)>0&&all(is.finite(v)&v>=0&abs(v-round(v))<1e-8)},logical(1))
 res[[f]]<-data.table(file=f,cells=ncol(x),S6A_cells=length(jj),S6A_integer_columns=sum(integer_column),S6A_fractional_columns=sum(!integer_column))
 if(any(integer_column)){keep<-jj[integer_column];saveRDS(list(expression=x[,keep,drop=FALSE],metadata=md[keep],source_file=f),file.path(out,paste0(basename(f),'_S6A_integer_candidate.rds')))}
 fwrite(rbindlist(res),file.path(out,'alternative_count_audit.csv'));print(res[[f]]);rm(x,md);gc()
}
