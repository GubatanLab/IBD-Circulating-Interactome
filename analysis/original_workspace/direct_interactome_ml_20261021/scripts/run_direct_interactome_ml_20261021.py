from pathlib import Path
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import json,hashlib,shutil,time,sys
import numpy as np,pandas as pd
from scipy import linalg,stats
from sklearn.model_selection import KFold
from sklearn.svm import SVC
from sklearn.metrics import roc_auc_score,average_precision_score,silhouette_score,adjusted_rand_score
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans

W=Path(__file__).resolve().parent;R=W/'direct_interactome_ml_20261021'
S=W/'native_updated_annotations_20261019/inputs';E=W/'updated_downstream_BH_20261020/inputs'
SEED=20261021;REPEATS=3;PERMS=1999;BOOT=100;ALPHAS=np.array([.01,.1,1.,10.]);CAP=512
SPACES=['cell_cell','ligand_receptor'];LAYERS=['corrected','raw']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def bh(p):
 p=np.nan_to_num(np.asarray(p,float),nan=1);o=np.argsort(p);q=np.empty(len(p));q[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
def auc(y,s):
 if y.ndim==1:y=y[:,None]
 if s.ndim==1:s=s[:,None]
 a=y.sum(0);b=len(y)-a
 return np.divide((stats.rankdata(s,axis=0)*y).sum(0)-a*(a+1)/2,a*b,out=np.full(s.shape[1],.5),where=a*b>0)
def write(rows,name):pd.DataFrame(rows).to_csv(R/'tables'/name,index=False)

class Data:
 def __init__(self):
  z=np.load(E/'RNA_expression_layers.npz',allow_pickle=True);self.ids=z['patients'].astype(str);self.types=z['populations'].astype(str)
  self.md=pd.read_csv(S/'patient_metadata.csv',keep_default_na=False).set_index('sample_id').loc[self.ids].reset_index()
  self.ct=pd.read_csv(S/'Patient_state_cell_counts.csv').pivot(index='sample_id',columns='state',values='n_cells').reindex(index=self.ids,columns=self.types).fillna(0)
  assert len(self.ids)==244 and len(set(self.ids))==244 and self.ct.to_numpy().sum()==634360
  assert pd.to_numeric(self.md.Age,errors='coerce').notna().all() and self.md.Sex.isin(['M','F']).all()
  prior=pd.read_csv(S/'LR_measured_prior.csv');self.prior=prior[prior.eligible].drop_duplicates(['ligand','receptor']).reset_index(drop=True)
  gi={g:i for i,g in enumerate(z['genes'])};li=np.array([gi[g] for g in self.prior.ligand]);ri=np.array([gi[g] for g in self.prior.receptor])
  f=np.load(W/'direct_patient_scores_20261021/inputs/Raw_detection_fractions.npz',allow_pickle=True)
  assert np.array_equal(f['patients'].astype(str),self.ids) and np.array_equal(f['genes'],z['genes']) and np.array_equal(f['populations'],z['populations'])
  self.routes=[];audit=[]
  for si,s in enumerate(self.types):
   for ti,t in enumerate(self.types):
    av=((self.ct[s]>=10)&(self.ct[t]>=10)).to_numpy();audit.append(dict(sender=s,receiver=t,patients=int(av.sum())))
    if av.sum()<10:continue
    d=dict(sender=s,receiver=t,available=av,detect=(f['fractions'][:,si,li]>=.05)&(f['fractions'][:,ti,ri]>=.05))
    for layer in LAYERS:
     d[layer]=np.log1p(z[layer][:,si,li]*z[layer][:,ti,ri]).astype('float32');d[layer][~av]=np.nan
    self.routes.append(d)
  self.base=np.column_stack([pd.to_numeric(self.md.Age),self.md.Sex.eq('M'),np.log((self.ct.drop(columns='Monocyte').to_numpy()+.5)/(self.ct.Monocyte.to_numpy()[:,None]+.5))]).astype(float)
  self.spec=pd.read_csv(S/'Requested_comparisons.csv',keep_default_na=False)
  write(audit,'All_population_route_coverage.csv');self.md.to_csv(R/'inputs/Patient_metadata.csv',index=False);self.ct.to_csv(R/'inputs/Cell_counts.csv',index_label='sample_id')
  print('DATA',len(self.ids),'patients',len(self.routes),'potential routes',flush=True)

 def endpoints(self):
  for sp in self.spec.to_dict('records'):
   mask=self.md[sp['field']].isin([sp['numerator'],sp['denominator']])
   if sp['diagnosis']:mask&=self.md.Diagnosis1.eq(sp['diagnosis'])
   if sp['drug']:mask&=self.md.Diagnosis1.isin(['CD','UC'])&self.md.Biologic.isin(['AntiTNF','Vedolizumab','Ustekinumab'] if sp['drug']=='POOLED' else [sp['drug']])
   ix=np.flatnonzero(mask);y=self.md[sp['field']].eq(sp['numerator']).to_numpy(float)[ix];cov=self.base.copy()
   if sp['drug']:cov=np.column_stack([cov,self.md.Diagnosis1.eq('CD')])
   if sp['drug']=='POOLED':cov=np.column_stack([cov,self.md.Biologic.eq('Vedolizumab'),self.md.Biologic.eq('Ustekinumab')])
   assert len(ix)==sp['n_patients'] and y.sum()==sp['n_numerator']
   yield sp,ix,y,cov

 def panel(self,train,space,layer):
  parts=[];raw=[];names=[];audit=[]
  for route in self.routes:
   a=route['available'][train]
   if a.mean()<.8 or len(np.unique(train[a]))<10:continue
   keep=route['detect'][train[a]].mean(0)>=.5
   if not keep.any():continue
   name=route['sender']+' -> '+route['receiver'];audit.append(dict(route=name,training_coverage=float(a.mean()),components=int(keep.sum())))
   if space=='cell_cell':
    parts.append(route[layer][:,keep].mean(1)[:,None]);raw.append(route['raw'][:,keep].mean(1)[:,None]);names.append(name)
   else:
    parts.append(route[layer][:,keep]);raw.append(route['raw'][:,keep]);names.extend(name+' | '+self.prior.loc[keep,'ligand']+' - '+self.prior.loc[keep,'receptor'])
  assert parts,'No eligible panel'
  x=np.column_stack(parts).astype(float);r=np.column_stack(raw).astype(float);names=np.array(names)
  # Raw-layer variance fixes a shared panel for raw/corrected fitting, within training only.
  var=np.nanvar(r[train],axis=0);take=np.flatnonzero(var>1e-10)
  if space=='ligand_receptor':take=take[np.argsort(-var[take],kind='stable')[:CAP]]
  return x[:,take],names[take],audit

def standardized(x,train,test):
 med=np.nanmedian(x[train],axis=0);a=np.where(np.isfinite(x[train]),x[train],med);b=np.where(np.isfinite(x[test]),x[test],med)
 mu=a.mean(0);sd=a.std(0);keep=sd>1e-10
 return (a[:,keep]-mu[keep])/sd[keep],(b[:,keep]-mu[keep])/sd[keep],keep

def design(data,train,test,space,layer,cov):
 if space=='baseline':x=np.empty((len(data.ids),0));names=[];audit=[]
 else:x,names,audit=data.panel(train,space,layer)
 if x.shape[1]:a,b,keep=standardized(x,train,test);names=np.array(names)[keep];a/=np.sqrt(len(names));b/=np.sqrt(len(names))
 else:a=np.empty((len(train),0));b=np.empty((len(test),0))
 ca,cb,_=standardized(cov,train,test)
 if ca.shape[1]:ca/=np.sqrt(ca.shape[1]);cb/=np.sqrt(cb.shape[1])
 return np.column_stack([a,ca]),np.column_stack([b,cb]),a,b,names,audit

def op(a,b):
 mu=a.mean(0);aa=a-mu;bb=b-mu;n=len(aa);H=np.eye(n)-np.ones((n,n))/n
 vals,u=linalg.eigh(aa@aa.T,check_finite=False);vals=np.maximum(vals,0)
 return np.array([((bb@aa.T@u)/(vals+alpha))@u.T@H+np.ones((len(bb),n))/n for alpha in ALPHAS])

def make_folds(data,ix,cov,space,layer):
 folds=[];records=[]
 for rep in range(REPEATS):
  for fi,(tr,te) in enumerate(KFold(5 if len(ix)>=60 else 3,shuffle=True,random_state=SEED+rep*103).split(ix)):
   hi=np.zeros((len(ALPHAS),len(tr),len(tr)));hio=hi.copy();inner=[]
   for it,iv in KFold(3,shuffle=True,random_state=SEED+rep*31+fi).split(tr):
    a,b,ao,bo,_,_=design(data,ix[tr[it]],ix[tr[iv]],space,layer,cov)
    hi[:,iv[:,None],it]=op(a,b);hio[:,iv[:,None],it]=op(ao,bo);inner.append((it,iv,a,b))
   a,b,ao,bo,names,audit=design(data,ix[tr],ix[te],space,layer,cov)
   folds.append(dict(tr=tr,te=te,hi=hi,hio=hio,ho=op(a,b),hoo=op(ao,bo),a=a,b=b,ao=ao,bo=bo,names=names,inner=inner,repeat=rep,fold=fi))
   records.append(dict(repeat=rep,fold=fi,n_train=len(tr),n_test=len(te),n_features=len(names),train_ids=';'.join(data.ids[ix[tr]]),test_ids=';'.join(data.ids[ix[te]]),features=';'.join(names),routes=json.dumps(audit)))
 return folds,records

def predict(fs,Y,only=False):
 if Y.ndim==1:Y=Y[:,None]
 pred=np.zeros_like(Y,float);reps=np.zeros((REPEATS,*Y.shape));choices=[]
 for f in fs:
  y=Y[f['tr']];p=f['hio' if only else 'hi']@y;best=((p-y[None])**2).mean(1).argmin(0);p=f['hoo' if only else 'ho']@y;v=p[best,:,np.arange(Y.shape[1])].T
  pred[f['te']]+=v/REPEATS;reps[f['repeat'],f['te']]=v;choices.append(best)
 return pred,reps,choices

def svm(fs,y):
 pred=np.zeros(len(y));rep=np.zeros((REPEATS,len(y)));cs=[.1,1,10]
 for f in fs:
  ty=y[f['tr']];inner=np.zeros((3,len(ty)))
  for it,iv,a,b in f['inner']:
   for j,c in enumerate(cs):inner[j,iv]=SVC(C=c).fit(a,ty[it]).decision_function(b) if len(np.unique(ty[it]))==2 else ty[it].mean()
  best=np.argmax([auc(ty,v)[0] for v in inner]);v=SVC(C=cs[best]).fit(f['a'],ty).decision_function(f['b']) if len(np.unique(ty))==2 else np.full(len(f['te']),ty.mean())
  pred[f['te']]+=v/REPEATS;rep[f['repeat'],f['te']]=v
 return pred,rep

def metrics(y,p,base):
 rng=np.random.default_rng(SEED);ix=rng.integers(0,len(y),(len(y),2000));valid=(y[ix].sum(0)>0)&(y[ix].sum(0)<len(y));a=auc(y[ix],p[ix])[valid];d=a-auc(y[ix],base[ix])[valid]
 return dict(AUROC=float(auc(y,p)[0]),AUC_low=np.quantile(a,.025),AUC_high=np.quantile(a,.975),AP=average_precision_score(y,p),prevalence=y.mean(),baseline_AUROC=auc(y,base)[0],delta_AUROC=auc(y,p)[0]-auc(y,base)[0],delta_low=np.quantile(d,.025),delta_high=np.quantile(d,.975))

def supervised(data):
 rows=[];preds=[];foldsout=[];coeff=[];nulls=[]
 for ei,(spec,ix,y,cov) in enumerate(data.endpoints()):
  endpoint=spec['run_id'];basefs,baseaudit=make_folds(data,ix,cov,'baseline','corrected');base=predict(basefs,y)[0][:,0]
  for space in SPACES:
   for layer in LAYERS:
    fs,audit=make_folds(data,ix,cov,space,layer);p,reps,choices=predict(fs,y);p=p[:,0];reps=reps[:,:,0]
    rng=np.random.default_rng(SEED+ei);null=[]
    for start in range(0,PERMS,100):
     yp=np.column_stack([rng.permutation(y) for _ in range(min(100,PERMS-start))]);null.extend(auc(yp,predict(fs,yp)[0]))
    pval=(1+np.sum(np.array(null)>=auc(y,p)[0]-1e-12))/(PERMS+1)
    key=dict(endpoint=endpoint,space=space,layer=layer,n=len(y),n_positive=int(y.sum()),positive=spec['numerator'],negative=spec['denominator'])
    only,oreps,_=predict(fs,y,True)
    models=[('ridge_combined',p,reps,pval),('ridge_interaction_only',only[:,0],oreps[:,:,0],np.nan)]
    if layer=='corrected':v,vr=svm(fs,y);models.append(('rbf_svm_combined',v,vr,np.nan))
    for name,v,vr,pv in models:
     rows.append(key|dict(model=name,p_permutation=pv,repeat_AUC_min=min(auc(y,q)[0] for q in vr),repeat_AUC_max=max(auc(y,q)[0] for q in vr))|metrics(y,v,base))
     for i,pid in enumerate(data.ids[ix]):preds.append(key|dict(model=name,sample_id=pid,observed=int(y[i]),score=v[i],baseline_score=base[i]))
    for row in audit:foldsout.append(key|row)
    for j,v in enumerate(null):nulls.append(key|dict(permutation=j,AUROC=v))
    if layer=='corrected':
     for f,choice in zip(fs,choices):
      a=f['a'];aa=a-a.mean(0);ty=y[f['tr']]-y[f['tr']].mean();coef=aa.T@linalg.solve(aa@aa.T+ALPHAS[choice[0]]*np.eye(len(aa)),ty,assume_a='pos');nf=len(f['names'])
      rank=np.argsort(-abs(coef[:nf]));top=set(rank[:10])
      for j,name in enumerate(f['names']):coeff.append(key|dict(repeat=f['repeat'],fold=f['fold'],feature=name,coefficient=coef[j]/np.sqrt(nf),top10=j in top,alpha=ALPHAS[choice[0]]))
    print('SUPERVISED',endpoint,space,layer,'AUC',round(auc(y,p)[0],3),'p',pval,flush=True)
    write(rows,'Supervised_metrics_partial.csv')
 df=pd.DataFrame(rows);df['q_BH']=np.nan;mask=df.model.eq('ridge_combined');df.loc[mask,'q_BH']=bh(df.loc[mask,'p_permutation'])
 write(df,'Supervised_metrics.csv');write(preds,'Patient_predictions.csv');write(foldsout,'Fold_audit.csv');write(coeff,'Feature_coefficients.csv');write(nulls,'Prediction_null_AUROC.csv')
 cf=pd.DataFrame(coeff);summ=[]
 for (end,space),g in cf.groupby(['endpoint','space']):
  fits=g[['repeat','fold']].drop_duplicates().shape[0]
  for name,z in g.groupby('feature'):summ.append(dict(endpoint=end,space=space,feature=name,selected_folds=len(z),total_folds=fits,top10_frequency=z.top10.sum()/fits,mean_coefficient=z.coefficient.mean(),sign_agreement=max((z.coefficient>0).mean(),(z.coefficient<0).mean())))
 write(summ,'Feature_stability.csv')

def cluster_fit(data,train,space,layer,seed):
 x,names,audit=data.panel(train,space,layer);allix=np.arange(len(data.ids));a,b,keep=standardized(x,train,allix);names=names[keep]
 c,d,_=standardized(data.base,train,allix);c=np.column_stack([np.ones(len(train)),c]);d=np.column_stack([np.ones(len(allix)),d]);coef=np.linalg.lstsq(c,a,rcond=None)[0];a=a-c@coef;b=b-d@coef
 sd=a.std(0);keep=sd>1e-8;a=a[:,keep]/sd[keep];b=b[:,keep]/sd[keep];names=names[keep]
 pc=PCA(n_components=min(20,a.shape[1],len(train)-1),svd_solver='full').fit(a);ncomp=min(len(pc.components_),max(2,int(np.searchsorted(pc.explained_variance_ratio_.cumsum(),.8)+1)));at=pc.transform(a)[:,:ncomp];bt=pc.transform(b)[:,:ncomp]
 candidates=[];fitted=[]
 for k in range(2,7):
  km=KMeans(n_clusters=k,n_init=20,random_state=seed+k).fit(at);cnt=np.bincount(km.labels_,minlength=k);valid=cnt.min()>=max(5,np.ceil(.05*len(train)))
  sil=silhouette_score(at,km.labels_) if len(np.unique(km.labels_))>1 else -1
  candidates.append(dict(k=k,silhouette=sil,min_cluster=int(cnt.min()),eligible=valid));fitted.append(km)
 valid=[i for i,c in enumerate(candidates) if c['eligible']]
 if not valid:raise ValueError('No eligible clustering')
 best=max(valid,key=lambda i:candidates[i]['silhouette']);km=fitted[best];labels=km.predict(bt)
 return dict(labels=labels,embedding=bt,features=b,names=names,k=km.n_clusters,ncomp=ncomp,variance=float(pc.explained_variance_ratio_[:ncomp].sum()),silhouette=candidates[best]['silhouette'],candidates=candidates,loadings=pc.components_[:ncomp],routes=audit)

def chi(labels,y):
 lab=np.asarray(labels);y=np.asarray(y,int);k=int(lab.max())+1;n=len(y);counts=np.bincount(lab,minlength=k);pos=np.bincount(lab,weights=y,minlength=k);exp=counts*y.mean();valid=(counts>0)&(exp>0)&(exp<counts)
 return float(np.sum((pos[valid]-exp[valid])**2*(1/exp[valid]+1/(counts[valid]-exp[valid]))))

def unsupervised(data):
 rows=[];emb=[];assoc=[];stability=[];candidates=[];profiles=[];loads=[];fits={};allix=np.arange(len(data.ids))
 for space in SPACES:
  for layer in LAYERS:
   f=cluster_fit(data,allix,space,layer,SEED);fits[space,layer]=f;ar=[]
   rng=np.random.default_rng(SEED)
   for boot in range(BOOT):
    tr=rng.integers(0,len(allix),len(allix));b=cluster_fit(data,tr,space,layer,SEED+boot+100)
    ari=adjusted_rand_score(f['labels'],b['labels']);ar.append(ari);stability.append(dict(space=space,layer=layer,bootstrap=boot,k=b['k'],ARI=ari))
    if (boot+1)%25==0:print('CLUSTER BOOT',space,layer,boot+1,flush=True)
   rows.append(dict(space=space,layer=layer,n=len(allix),features=len(f['names']),k=f['k'],PCs=f['ncomp'],variance=f['variance'],silhouette=f['silhouette'],bootstrap_ARI_median=np.median(ar),bootstrap_ARI_low=np.quantile(ar,.025),bootstrap_ARI_high=np.quantile(ar,.975)))
   for c in f['candidates']:candidates.append(dict(space=space,layer=layer)|c)
   for i,pid in enumerate(data.ids):emb.append(dict(space=space,layer=layer,sample_id=pid,PC1=f['embedding'][i,0],PC2=f['embedding'][i,1],cluster=int(f['labels'][i])+1,diagnosis=data.md.Diagnosis1.iloc[i],inflammation=data.md.Inflammation1.iloc[i],drug=data.md.Biologic.iloc[i]))
   for k in range(f['k']):
    idx=f['labels']==k;mu=f['features'][idx].mean(0)
    for j in np.argsort(-abs(mu))[:20]:profiles.append(dict(space=space,layer=layer,cluster=k+1,n=int(idx.sum()),feature=f['names'][j],mean_standardized_residual=mu[j]))
   for pc in range(min(2,f['ncomp'])):
    for j in np.argsort(-abs(f['loadings'][pc]))[:20]:loads.append(dict(space=space,layer=layer,PC=pc+1,feature=f['names'][j],loading=f['loadings'][pc,j]))
   for ei,(sp,ix,y,cov) in enumerate(data.endpoints()):
    lab=f['labels'][ix];stat=chi(lab,y);rng=np.random.default_rng(SEED+ei);null=[chi(lab,rng.permutation(y)) for _ in range(PERMS)];p=(1+sum(v>=stat-1e-12 for v in null))/(PERMS+1)
    assoc.append(dict(space=space,layer=layer,endpoint=sp['run_id'],n=len(y),chi_square=stat,Cramer_V=np.sqrt(stat/len(y)),p_permutation=p))
   print('UNSUPERVISED',space,layer,'k',f['k'],'sil',round(f['silhouette'],3),'ARI',round(np.median(ar),3),flush=True)
 write(rows,'Unsupervised_summary.csv');write(emb,'Patient_embeddings.csv');write(stability,'Cluster_bootstrap_stability.csv');write(candidates,'Cluster_k_selection.csv');write(profiles,'Cluster_feature_profiles.csv');write(loads,'PCA_loadings.csv')
 ad=pd.DataFrame(assoc);ad['q_BH']=bh(ad.p_permutation);write(ad,'Cluster_clinical_BH.csv')
 write([dict(space=s,raw_corrected_ARI=adjusted_rand_score(fits[s,'raw']['labels'],fits[s,'corrected']['labels'])) for s in SPACES],'Ambient_cluster_agreement.csv')
 write([dict(layer=l,cross_space_ARI=adjusted_rand_score(fits['cell_cell',l]['labels'],fits['ligand_receptor',l]['labels'])) for l in LAYERS],'Cross_space_cluster_agreement.csv')

def init():
 R.mkdir(exist_ok=False)
 for sub in ['inputs','tables','validation','scripts','figures','preview']:(R/sub).mkdir()
 sources=[E/'RNA_expression_layers.npz',W/'direct_patient_scores_20261021/inputs/Raw_detection_fractions.npz']+[S/name for name in ['patient_metadata.csv','Patient_state_cell_counts.csv','Requested_comparisons.csv','LR_measured_prior.csv']]
 sources+=list((W/'manuscript_direct_patient_results_20261021').glob('*.docx'))+list((W/'manuscript_direct_patient_results_20261021/figures').glob('*'))
 (R/'validation/Source_hashes_before.json').write_text(json.dumps([dict(path=str(p),sha256=sha(p)) for p in sources],indent=2))
 protocol={'cohort':'244 current RNA-only, granulocyte-excluded patients; comparison-specific cohorts from authoritative registry. No capture or TCR/BCR variables.',
 'features':'All 13 input populations considered. At least 10 cells in both populations per patient; route observed in at least 80% of training observations and at least 10 unique training patients. Within route, prior identities require both raw endpoint fractions >=.05 jointly in >=50% available training patients. No clinical BH or native activity selection. Molecular contexts retain sender/receiver; cellular routes average their eligible components. Molecular panel capped at 512 highest raw training-variance contexts. Raw/corrected share training-defined panels; missing entries imputed by training median. Nonvariable features removed and standardized inside every fold. Blocks scaled by sqrt(feature count).',
 'supervised':'Eight comparisons, three repeated label-independent shuffled outer 5-fold (3-fold n<60), inner 3-fold. Ridge least-squares binary classifier alpha .01,.1,1,10 selected by inner mean squared error. Primary covariate+interaction model, interaction-only reference, corrected-layer RBF SVM C .1,1,10 by inner AUC. Age, sex and all 12 population log-ratios to monocytes; diagnosis for drug strata and drug class for pooled exposure. Clinical/composition baseline fitted using same folds. Scores are discrimination scores, not calibrated probabilities.',
 'inference':'1999 patient-label permutations with full ridge tuning repeated; feature operators depend on training expression only and are reused exactly. BH across all 32 ridge combined tests (eight comparisons x two spaces x two layers). These test overall label predictability, not conditional incremental value. SVM and interaction-only results descriptive. 2000 paired patient bootstraps of averaged held-out scores for pointwise AUROC and incremental-AUROC intervals conditional on fits; no claim of full refitting uncertainty. Raw layer is stability assessment, not replication.',
 'unsupervised':'Four separate all-cohort PCA/k-means fits, without clinical outcome labels. Same train-panel rules applied to full cohort; residualize features on age/sex/composition, restandardize. PCA 80% variance, minimum2 maximum20 PCs; k2..6 by silhouette with minimum5% cohort per cluster. 100 patient-bootstrap refits of feature selection, imputation, residualization, PCA and k selection; ARI of all-patient assignments against original fit. Clusters exploratory, not validated endotypes. Clinical associations tested post hoc in each of eight cohorts with 1999 label permutations of Pearson statistic; separate BH family of32 across spaces/layers/comparisons. Association tests are unadjusted clinical-label tests after nuisance-residualized clustering, not causal or fully covariate-adjusted inference.',
 'preservation':'Original direct BH analyses, manuscripts, figures and earlier ML models read-only; new analysis not selected by their outcomes. Same donors across endpoints. Small treatment cohorts, capture unadjusted and contemporaneous inflammation response proxy retained as limitations.',
 'references':['https://scikit-learn.org/stable/common_pitfalls.html','https://scikit-learn.org/stable/auto_examples/model_selection/plot_nested_cross_validation_iris.html','https://scikit-learn.org/stable/modules/clustering.html#clustering-performance-evaluation']}
 (R/'Protocol.json').write_text(json.dumps(protocol,indent=2));shutil.copy2(__file__,R/'scripts'/Path(__file__).name)

if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='init':init()
 else:
  data=Data()
  if mode=='supervised':supervised(data)
  elif mode=='unsupervised':unsupervised(data)
  else:raise ValueError(mode)
