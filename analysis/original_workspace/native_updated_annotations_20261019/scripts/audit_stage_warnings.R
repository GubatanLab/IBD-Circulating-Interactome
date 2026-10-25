.libPaths(c('corrected_analysis/R_library',.libPaths()))
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
root<-'native_updated_annotations_20261019'
spec<-fread(file.path(root,'inputs/Requested_comparisons.csv'))
stopifnot(all(file.exists(file.path(root,'results/Updated_annotations_pooled_BH',spec$run_id,'complete.txt'))))
files<-list.files(root,pattern='\\.rds$',recursive=TRUE,full.names=TRUE)
files<-files[grepl('/checkpoints/',gsub('\\\\','/',files))]
rows<-vector('list',length(files))
for(i in seq_along(files)) {
  z<-readRDS(files[i]);w<-z$warnings
  if(length(w))rows[[i]]<-data.table(checkpoint=files[i],warning=w)
  rm(z);if(i%%10==0)gc(FALSE)
}
out<-rbindlist(rows,fill=TRUE)
if(!nrow(out))out<-data.table(checkpoint=character(),warning=character())
fwrite(out,file.path(root,'validation/Stage_warnings.csv'))
fwrite(data.table(checkpoints_reviewed=length(files),warning_rows=nrow(out),unique_warnings=uniqueN(out$warning)),file.path(root,'validation/Stage_warning_audit_summary.csv'))
cat('WARNING AUDIT',length(files),'checkpoints;',nrow(out),'warning rows\n')
