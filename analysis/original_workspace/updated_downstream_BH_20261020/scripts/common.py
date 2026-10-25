from pathlib import Path
import os,json,hashlib
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2';os.environ['MKL_NUM_THREADS']='2'
import numpy as np,pandas as pd
from scipy import stats,linalg
R=Path(__file__).resolve().parents[1];W=R.parent;S=W/'native_updated_annotations_20261019'
MD=pd.read_csv(S/'inputs/patient_metadata.csv',keep_default_na=False).set_index('sample_id',drop=False);IDS=MD.index.to_numpy();assert len(IDS)==244 and len(set(IDS))==244
SPEC=pd.read_csv(S/'inputs/Requested_comparisons.csv',keep_default_na=False).set_index('run_id',drop=False)
COUNTS=pd.read_csv(S/'inputs/Patient_state_cell_counts.csv').pivot(index='sample_id',columns='state',values='n_cells').reindex(IDS).fillna(0)
COUNTS=COUNTS.loc[:,COUNTS.sum(axis=0)>0]
CP=np.log((COUNTS.drop(columns='Monocyte').to_numpy()+.5)/(COUNTS.Monocyte.to_numpy()[:,None]+.5))
ACT=['FOS','JUN','DUSP1','EGR1','HSPA1A','TNFAIP3','NFKBIA']
ED=pd.read_csv(S/'inputs/LR_measured_prior.csv');ED=ED[ED.eligible]
EXCLUDE=set(ED.ligand)|set(ED.receptor)|set(ACT)|set(pd.read_csv(S/'inputs/Excluded_program_genes.csv').gene)|{'IL15RA','IL2RG','LY96','CD14','CXCL12','ITGB2','TGFBR2'}
CC=pd.read_csv(R/'inputs/Cell_cell_candidates.csv');LR=pd.read_csv(R/'inputs/Ligand_receptor_candidates.csv');TYPES=sorted(set(CC.receiver)|set(LR.receiver))
def read(p):return pd.read_csv(p).set_index('sample_id').reindex(IDS)
def zscore(x):
 x=np.asarray(x,float);mu=np.nanmean(x,axis=0);sd=np.nanstd(x,axis=0,ddof=1);return (x-mu)/np.where(sd>1e-10,sd,1)
def bh(v):
 a=np.asarray(v,float);p=np.where(np.isfinite(a),a,1.);n=len(p)
 if not n:return p
 ix=np.argsort(p);o=np.empty(n);o[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*n/np.arange(1,n+1))[::-1])[::-1]);o[~np.isfinite(a)]=np.nan;return o
def cohort(comp):
 s=SPEC.loc[comp];m=MD[s.field].isin([s.numerator,s.denominator])
 if s.diagnosis:m&=MD.Diagnosis1.eq(s.diagnosis)
 if s.drug:m&=MD.Biologic.isin(['AntiTNF','Vedolizumab','Ustekinumab'] if s.drug=='POOLED' else [s.drug])&MD.Diagnosis1.isin(['CD','UC'])
 return m.to_numpy()&pd.to_numeric(MD.Age,errors='coerce').notna().to_numpy()&MD.Sex.isin(['M','F']).to_numpy()
def nuisance(use,comp,coupling=False,activation=None,extra=None):
 m=MD.loc[use];s=SPEC.loc[comp];a=[np.ones((len(m),1)),m[['Age']].to_numpy(float),CP[use]]
 fields=['Sex']+(['Diagnosis1','Inflammation1'] if coupling else (['Diagnosis1'] if s.drug else []))+(['Biologic'] if s.drug=='POOLED' else [])
 for f in dict.fromkeys(fields):a.append(pd.get_dummies(m[f],drop_first=True,dtype=float).to_numpy())
 if activation is not None:a.append(activation[use,None])
 if extra is not None:a.append(extra[use])
 return np.column_stack(a)
def fit(Y,x,q):
 Y=np.asarray(Y,float);Y=Y[:,None] if Y.ndim==1 else Y;x=np.asarray(x,float);Q=linalg.orth(q);g=x-Q@(Q.T@x);gg=g@g;df=len(x)-Q.shape[1]-1
 if gg<1e-10 or df<5:return [np.full(Y.shape[1],np.nan)]*4+[np.repeat(df,Y.shape[1])]
 yr=Y-Q@(Q.T@Y);beta=g@yr/gg;err=yr-g[:,None]*beta;h=(Q*Q).sum(1)+g*g/gg;se=np.sqrt(((g/np.maximum(1-h,1e-8))**2)@(err**2)/gg**2);p=2*stats.t.sf(abs(beta)/np.maximum(se,1e-15),df);rho=g@yr/np.sqrt(gg*np.maximum((yr*yr).sum(0),1e-30));bad=np.std(Y,axis=0,ddof=1)<1e-10
 for v in [beta,se,p,rho]:v[bad]=np.nan
 return beta,se,p,rho,np.repeat(df,Y.shape[1])
def test(Y,features,comp,info,score=None,activation=None,extra=None):
 Y=np.asarray(Y,float);Y=Y[:,None] if Y.ndim==1 else Y
 if len(features)==0:return pd.DataFrame()
 valid=cohort(comp)&np.isfinite(Y).all(1)
 x=(MD[SPEC.loc[comp].field]==SPEC.loc[comp].numerator).to_numpy(float) if score is None else np.asarray(score)
 valid&=np.isfinite(x)
 if activation is not None:valid&=np.isfinite(activation)
 if extra is not None:valid&=np.isfinite(extra).all(1)
 n=int(valid.sum());clinical=(MD[SPEC.loc[comp].field]==SPEC.loc[comp].numerator).to_numpy();n1=int(clinical[valid].sum());n0=n-n1
 ok=n>=20 and min(n0,n1)>=5
 if ok:
  yy=zscore(stats.rankdata(Y[valid],axis=0) if score is not None else Y[valid]);xx=zscore(stats.rankdata(x[valid])) if score is not None else x[valid]
  v=fit(yy,xx,nuisance(valid,comp,score is not None,activation,extra))
 else:v=[np.repeat(np.nan,len(features))]*5
 d=pd.DataFrame({'feature':features,'beta_SD':v[0],'SE_HC3':v[1],'p':v[2],'partial_rho':v[3],'df':v[4]});d['n']=n;d['n_numerator']=n1;d['n_denominator']=n0;d['comparison']=comp;d['estimable']=np.isfinite(d.p)
 for k,val in info.items():d[k]=val
 return d
def savepart(parts,name,tag):
 if not parts:return
 d=pd.concat([x for x in parts if not x.empty],ignore_index=True) if any(not x.empty for x in parts) else pd.DataFrame()
 if len(d):
  p=R/'tables/parts'/name;p.mkdir(parents=True,exist_ok=True);d.to_csv(p/(tag+'.csv.gz'),index=False)
def finalize_family(name,keys):
 paths=sorted((R/'tables/parts'/name).glob('*.csv.gz'))
 if not paths:return None
 d=pd.concat([pd.read_csv(p) for p in paths],ignore_index=True);d['q_BH']=bh(d.p);d.to_csv(R/'tables'/f'{name}.csv.gz',index=False)
 if 'layer' in d:
  a=d[d.layer.eq('raw')].drop(columns='layer');b=d[d.layer.eq('corrected')].drop(columns='layer');o=a.merge(b,on=keys,suffixes=('_raw','_corrected'),validate='one_to_one');o['same_direction']=o.beta_SD_raw*o.beta_SD_corrected>0;o['robust_BH']=o.same_direction&o.q_BH_raw.le(.05)&o.q_BH_corrected.le(.05);o.to_csv(R/'tables'/f'{name}_paired.csv.gz',index=False)
 return d
def regulons():
 out=[]
 for res,file in [('CollecTRI','CollecTRI.tsv'),('DoRothEA','DoRothEA_AB.tsv')]:
  a=pd.read_csv(R/'resources'/file,sep='\t');a=a[a.is_stimulation!=a.is_inhibition].copy();a['weight']=np.where(a.is_stimulation,1.,-1.);a=a.rename(columns={'source_genesymbol':'regulator','target_genesymbol':'gene'});a=a[~a.gene.isin(EXCLUDE)]
  a=a.groupby(['regulator','gene']).weight.agg(['mean','nunique']).reset_index();a=a[a['nunique'].eq(1)].rename(columns={'mean':'weight'});a['resource']=res;out.append(a[['resource','regulator','gene','weight']])
 return pd.concat(out,ignore_index=True)
def ulm(X,genes,net):
 gi={g:i for i,g in enumerate(genes)};net=net[net.gene.isin(gi)];ng=net.groupby('regulator').gene.nunique();regs=sorted(ng[ng>=10].index);w=np.zeros((len(genes),len(regs)))
 for j,r in enumerate(regs):
  a=net[net.regulator.eq(r)];w[[gi[g] for g in a.gene],j]=a.weight
 w-=w.mean(0);w/=np.maximum(np.linalg.norm(w,axis=0),1e-15);z=zscore(X);z-=z.mean(1,keepdims=True);rho=z@w/np.maximum(np.linalg.norm(z,axis=1)[:,None],1e-15);sc=rho*np.sqrt((len(genes)-2)/np.maximum(1-rho*rho,1e-12));return sc,regs,ng,w
def write_matrix(a,cols,path):pd.DataFrame(a,index=IDS,columns=cols).to_csv(path,index_label='sample_id')
