from pathlib import Path
p=Path(__file__).with_name('run_native.R')
s=p.read_text()
a="sce<-allsce[,allsce$sample_id%in%co$sample_id];sce$fine_state_id<-sce$celltype"
b="if(is.null(allsce))allsce<-readRDS(file.path(root,'inputs/Updated_annotations_corrected_SCE.rds'))\n sce<-allsce[,allsce$sample_id%in%co$sample_id];rm(allsce);gc(FALSE);sce$fine_state_id<-sce$celltype"
assert s.count(a)==1
s=s.replace(a,b)
a="allsce<-readRDS(file.path(root,'inputs/Updated_annotations_corrected_SCE.rds'));prepared<-prepare_model(sp,'UpdatedAnnotations',allsce);rm(allsce);gc(FALSE)"
b="prepared<-prepare_model(sp,'UpdatedAnnotations',NULL);gc(FALSE)"
assert s.count(a)==1
s=s.replace(a,b)
p.with_name('run_memory_reduced.R').write_text(s)
print('Created separate runner: frees unused full-cohort input after selecting comparison cells; no statistical changes.')
