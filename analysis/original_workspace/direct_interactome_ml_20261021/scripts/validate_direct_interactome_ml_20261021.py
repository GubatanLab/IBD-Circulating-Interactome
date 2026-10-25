from pathlib import Path
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,json,hashlib
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score,adjusted_rand_score
from statsmodels.stats.multitest import multipletests
import run_direct_interactome_ml_20261021 as m
R=m.R;checks=[]
def check(name,ok):
 checks.append(dict(check=name,passed=bool(ok)));assert ok,name

metric=pd.read_csv(R/'tables/Supervised_metrics.csv');pred=pd.read_csv(R/'tables/Patient_predictions.csv');fold=pd.read_csv(R/'tables/Fold_audit.csv');null=pd.read_csv(R/'tables/Prediction_null_AUROC.csv');primary=metric[metric.model.eq('ridge_combined')]
check('32_primary_tests',len(primary)==32)
check('BH_supervised_independent',np.allclose(primary.q_BH,multipletests(primary.p_permutation,method='fdr_bh')[1]))
for row in metric.itertuples():
 p=pred[(pred.endpoint==row.endpoint)&(pred.space==row.space)&(pred.layer==row.layer)&(pred.model==row.model)]
 check(f'predictions_{row.endpoint}_{row.space}_{row.layer}_{row.model}',len(p)==row.n and p.sample_id.nunique()==row.n and p.observed.sum()==row.n_positive and abs(roc_auc_score(p.observed,p.score)-row.AUROC)<1e-12)
 if row.model=='ridge_combined':
  z=null[(null.endpoint==row.endpoint)&(null.space==row.space)&(null.layer==row.layer)]
  check(f'permutation_{row.endpoint}_{row.space}_{row.layer}',len(z)==1999 and abs((1+(z.AUROC>=row.AUROC-1e-12).sum())/2000-row.p_permutation)<1e-12)
for (ep,space,layer,rep),g in fold.groupby(['endpoint','space','layer','repeat']):
 ids=[]
 for row in g.itertuples():
  tr=set(row.train_ids.split(';'));te=set(row.test_ids.split(';'));check(f'no_overlap_{ep}_{space}_{layer}_{rep}_{row.fold}',not tr&te and len(tr)==row.n_train and len(te)==row.n_test);ids+=list(te)
  check(f'feature_count_{ep}_{space}_{layer}_{rep}_{row.fold}',len(row.features.split(';'))==row.n_features and (space!='ligand_receptor' or row.n_features<=512))
 check(f'one_test_prediction_per_patient_{ep}_{space}_{layer}_{rep}',len(set(ids))==len(ids))
for (ep,space,rep,fi),g in fold.groupby(['endpoint','space','repeat','fold']):
 check(f'matched_raw_corrected_folds_{ep}_{space}_{rep}_{fi}',g.train_ids.nunique()==1 and g.test_ids.nunique()==1)

# Independently reproduce complete observed outer-CV predictions through sklearn Ridge
# for the smallest cohort, including all inner alpha fits; compare with cached operators.
data=m.Data();spec,ix,y,cov=next(v for v in data.endpoints() if v[0]['run_id'].startswith('Vedolizumab'))
# The shared candidate panel may lose a different constant feature after correction.
# Verify each discrepancy is exactly explained by within-layer training variance.
for (ep,space,rep,fi),g in fold.groupby(['endpoint','space','repeat','fold']):
 if g.features.nunique()==1:continue
 tr=np.array([list(data.ids).index(pid) for pid in g.train_ids.iloc[0].split(';')]);candidates=[]
 for row in g.itertuples():
  x,names,_=data.panel(tr,space,row.layer);candidates.append(names);_,_,keep=m.standardized(x,tr,tr)
  check(f'layer_constant_removal_{ep}_{space}_{rep}_{fi}_{row.layer}',';'.join(names[keep])==row.features)
 check(f'shared_raw_candidate_panel_{ep}_{space}_{rep}_{fi}',np.array_equal(*candidates))
for space in m.SPACES:
 fs,_=m.make_folds(data,ix,cov,space,'corrected');pr=np.zeros(len(y))
 for f in fs:
  ty=y[f['tr']];inner=np.zeros((len(m.ALPHAS),len(ty)))
  for it,iv,a,b in f['inner']:
   for j,alpha in enumerate(m.ALPHAS):inner[j,iv]=Ridge(alpha=alpha,solver='svd').fit(a,ty[it]).predict(b)
  choice=np.mean((inner-ty[None])**2,axis=1).argmin();pr[f['te']]+=Ridge(alpha=m.ALPHAS[choice],solver='svd').fit(f['a'],ty).predict(f['b'])/m.REPEATS
 p=pred[(pred.endpoint==spec['run_id'])&(pred.space==space)&pred.layer.eq('corrected')&pred.model.eq('ridge_combined')].set_index('sample_id').loc[data.ids[ix]]
 check(space+'_independent_nested_sklearn_predictions',np.allclose(pr,p.score,atol=2e-10,rtol=1e-10))
 # Perturb every held-out patient's expression/detection. Training feature identities
 # and training design must remain identical; held-out data may affect only predictions.
 f=fs[0];tr=ix[f['tr']];te=ix[f['te']];before=m.design(data,tr,te,space,'corrected',cov)
 backups=[]
 for route in data.routes:
  backups.append((route['raw'][te].copy(),route['corrected'][te].copy(),route['detect'][te].copy()))
  route['raw'][te]=12345;route['corrected'][te]=12345;route['detect'][te]=~route['detect'][te]
 after=m.design(data,tr,te,space,'corrected',cov)
 check(space+'_heldout_cannot_change_training',np.array_equal(before[4],after[4]) and np.allclose(before[0],after[0]))
 for route,backup in zip(data.routes,backups):route['raw'][te],route['corrected'][te],route['detect'][te]=backup

assoc=pd.read_csv(R/'tables/Cluster_clinical_BH.csv');embedding=pd.read_csv(R/'tables/Patient_embeddings.csv');boot=pd.read_csv(R/'tables/Cluster_bootstrap_stability.csv');us=pd.read_csv(R/'tables/Unsupervised_summary.csv')
check('32_cluster_tests',len(assoc)==32);check('BH_cluster_independent',np.allclose(assoc.q_BH,multipletests(assoc.p_permutation,method='fdr_bh')[1]))
for row in us.itertuples():
 e=embedding[(embedding.space==row.space)&(embedding.layer==row.layer)];b=boot[(boot.space==row.space)&(boot.layer==row.layer)]
 check(f'cluster_{row.space}_{row.layer}',e.sample_id.nunique()==244 and len(e)==244 and e.cluster.nunique()==row.k and len(b)==100 and abs(b.ARI.median()-row.bootstrap_ARI_median)<1e-12)
for row in pd.read_csv(R/'tables/Ambient_cluster_agreement.csv').itertuples():
 a=embedding[(embedding.space==row.space)&embedding.layer.eq('raw')].set_index('sample_id').loc[data.ids];b=embedding[(embedding.space==row.space)&embedding.layer.eq('corrected')].set_index('sample_id').loc[data.ids]
 check('ambient_ARI_'+row.space,abs(adjusted_rand_score(a.cluster,b.cluster)-row.raw_corrected_ARI)<1e-12)
for x in json.loads((R/'validation/Source_hashes_before.json').read_text()):check('preserved_'+x['path'],m.sha(x['path'])==x['sha256'])
(R/'validation/Independent_checks.json').write_text(json.dumps(dict(passed=len(checks),failed=0,checks=checks),indent=2))
print(json.dumps(dict(passed=len(checks),failed=0)))
