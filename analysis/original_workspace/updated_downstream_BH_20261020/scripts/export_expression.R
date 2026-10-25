.libPaths(c('corrected_analysis/R_library',.libPaths()))
options(warn=1)
suppressPackageStartupMessages({library(Matrix);library(data.table);library(digest)})
setDTthreads(2)
root<-'updated_downstream_BH_20261020';src<-'native_updated_annotations_20261019'
for(f in c('inputs','inputs/patient_pseudobulk','resources','tables','cell_cell','ligand_receptor','validation','provenance','logs','figures'))dir.create(file.path(root,f),recursive=TRUE,showWarnings=FALSE)
md<-fread(file.path(src,'inputs/patient_metadata.csv'));meta<-fread(file.path(src,'inputs/Native_cell_metadata_with_evidence.csv.gz'));cc<-fread(file.path(src,'inputs/Patient_state_cell_counts.csv'));types<-sort(unique(cc$state))
stopifnot(nrow(md)==244,nrow(meta)==634360,!anyDuplicated(meta$canonical_cell_key))
stopifnot(!any(meta$broad=='Granulocyte'))
lr<-fread(file.path(src,'inputs/LR_measured_prior.csv'))[eligible==TRUE]
eg<-sort(unique(c(lr$ligand,lr$receptor)))
dir.create(file.path(root,'inputs/patient_expression'),showWarnings=FALSE)
export_endpoint<-function(x,a,layer,pid){
 z<-x[eg,,drop=FALSE]%*%Diagonal(x=10000/Matrix::colSums(x))
 rows<-lapply(types,function(ct){ii<-which(a$broad==ct);if(!length(ii))return(NULL);data.table(sample_id=pid,broad=ct,gene=eg,mean_normalized=Matrix::rowMeans(z[,ii,drop=FALSE]),fraction=Matrix::rowMeans(x[eg,ii,drop=FALSE]>0))})
 fwrite(rbindlist(rows),file.path(root,'inputs/patient_expression',paste0(pid,'_',layer,'.csv.gz')))
}
rawman<-fread('multinichenet_ambient/raw_patients/manifest.csv');corman<-fread('multinichenet_ambient/prepared/patient_files.csv')
checks<-list()
for(i in seq_len(nrow(md))){
 pid<-md$sample_id[i];a<-meta[sample_id==pid];out<-file.path(root,'inputs/patient_pseudobulk',paste0(pid,'.rds'))
 if(file.exists(out)){o<-readRDS(out);stopifnot(o$cells==nrow(a));checks[[i]]<-o$audit;next}
 rs<-rawman[PatientID==pid];cs<-corman[PatientID==pid];stopifnot(nrow(rs)==1,nrow(cs)==1)
 stopifnot(digest(file=rs$file,algo='sha256')==rs$sha256,digest(file=cs$file,algo='sha256')==cs$sha256)
 co<-readRDS(cs$file);genes<-rownames(co$counts);j<-match(a$canonical_cell_key,colnames(co$counts));stopifnot(!anyNA(j))
 x<-co$counts[,j,drop=FALSE];stopifnot(all(Matrix::colSums(x)>0));mm<-sparseMatrix(i=seq_len(nrow(a)),j=match(a$broad,types),x=1,dims=c(nrow(a),length(types)))
 pc<-as.matrix(x%*%mm);export_endpoint(x,a,'corrected',pid);rm(co,x);ro<-readRDS(rs$file);j<-match(a$canonical_cell_key,colnames(ro$counts));stopifnot(!anyNA(j),all(genes%in%rownames(ro$counts)))
 x<-ro$counts[genes,j,drop=FALSE];pr<-as.matrix(x%*%mm);export_endpoint(x,a,'raw',pid);nc<-tabulate(match(a$broad,types),nbins=length(types));stopifnot(sum(nc)==nrow(a))
 audit<-data.table(sample_id=pid,cells=nrow(a),genes=length(genes),raw_sha256=rs$sha256,corrected_sha256=cs$sha256,source_hashes_verified=TRUE)
 o<-list(raw=pr,corrected=pc,genes=genes,types=types,n_cells=nc,cells=nrow(a),audit=audit);saveRDS(o,out,compress=FALSE);checks[[i]]<-audit
 rm(ro,x,pr,pc,o);gc(FALSE)
 if(i%%5==0){cat('EXPORTED',i,'/',nrow(md),'patients\n');flush.console()}
}
fwrite(rbindlist(checks),file.path(root,'validation/Pseudobulk_source_checks.csv'))
first<-readRDS(file.path(root,'inputs/patient_pseudobulk',paste0(md$sample_id[1],'.rds')));genes<-first$genes
librows<-list()
for(ct in types){
 j<-match(ct,types)
 for(layer in c('raw','corrected')){
  pb<-matrix(0,nrow(md),length(genes));nc<-integer(nrow(md))
  for(i in seq_len(nrow(md))){o<-readRDS(file.path(root,'inputs/patient_pseudobulk',paste0(md$sample_id[i],'.rds')));stopifnot(identical(genes,o$genes),identical(types,o$types));pb[i,]<-o[[layer]][,j];nc[i]<-o$n_cells[j]}
  lib<-rowSums(pb);x<-log2(pb/pmax(lib,1)*1e6+1);x[nc<10,]<-NA_real_;colnames(x)<-genes
  fwrite(data.table(sample_id=md$sample_id,x),file.path(root,'inputs',paste0('logCPM_',layer,'_',ct,'.csv.gz')))
  librows[[paste(ct,layer)]]<-data.table(sample_id=md$sample_id,receiver=ct,layer=layer,n_cells=nc,library_size=lib)
 }
 cat('ASSEMBLED',ct,'\n');flush.console()
}
fwrite(rbindlist(librows),file.path(root,'inputs/Pseudobulk_QC.csv'))
lt<-readRDS(file.path(src,'resources/ligand_target_matrix_nsga2r_final.rds'))
lr<-fread(file.path(src,'inputs/LR_measured_prior.csv'))[eligible==TRUE];lig<-unique(lr$ligand)
targets<-rbindlist(lapply(intersect(lig,colnames(lt)),function(l){v<-lt[,l];ii<-head(order(v,decreasing=TRUE),250);data.table(ligand=l,target=rownames(lt)[ii],weight=as.numeric(v[ii]),prior_rank=seq_along(ii))}))
fwrite(targets,file.path(root,'resources/NicheNet_top250_targets.csv'))
writeLines(capture.output(sessionInfo()),file.path(root,'provenance/R_sessionInfo.txt'));writeLines('Complete',file.path(root,'inputs/expression_complete.txt'));cat('EXPRESSION EXPORT COMPLETE\n')
