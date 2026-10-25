from pathlib import Path
import json, shutil, sys, platform
import numpy as np
import pandas as pd
import scipy, statsmodels
from scipy import stats
import statsmodels.api as sm
import run_additional_direct_scores_20261021 as m

R=m.R
checks=[]
def check(name,value):
    checks.append(dict(check=name,passed=bool(value)))
    assert value,name

pan=pd.read_csv(R/'inputs/Frozen_molecular_contexts.csv.gz')
audit=pd.read_csv(R/'tables/Route_eligibility.csv')
md=pd.read_csv(m.S/'inputs/patient_metadata.csv').set_index('sample_id')
counts=pd.read_csv(R/'inputs/Cell_counts.csv').set_index('sample_id')
cohort=pd.read_csv(R/'inputs/Comparison_patient_registry.csv')
alltests={s:pd.read_csv(R/s/'All_direct_score_tests.csv.gz') for s in ['cell_cell','ligand_receptor']}
check('Unique frozen molecular hypotheses',not pan.duplicated(['comparison','feature_id']).any())
check('All tested routes have estimable HC3 uncertainty',audit[audit.eligible].max_leverage.lt(1-1e-8).all())
for v in audit[audit.reason.eq('HC3_undefined_unit_leverage')].itertuples():
    c=cohort[cohort.comparison.eq(v.comparison)]
    ids=c.sample_id[(counts.loc[c.sample_id,v.sender].to_numpy()>=10)&(counts.loc[c.sample_id,v.receiver].to_numpy()>=10)].tolist()
    a=md.loc[ids];sp=pd.read_csv(m.S/'inputs/Requested_comparisons.csv',keep_default_na=False).set_index('run_id').loc[v.comparison]
    X=pd.DataFrame({'intercept':1.,'numerator':a[sp.field].eq(sp.numerator).astype(float),'age':a.Age-a.Age.mean(),'male':a.Sex.eq('M').astype(float),'CD':a.Diagnosis1.eq('CD').astype(float),'Vedolizumab':a.Biologic.eq('Vedolizumab').astype(float),'Ustekinumab':a.Biologic.eq('Ustekinumab').astype(float)},index=a.index)
    X=X.loc[:,[x for x in X if x=='intercept' or X[x].nunique()>1]].to_numpy()
    check(v.sender+' to '+v.receiver+' independent unit-leverage exclusion',(X*np.linalg.pinv(X).T).sum(1).max()>=1-1e-8)
check('Ten primary and ten matched raw BH families',sum(len(x.groupby(['comparison','layer'])) for x in alltests.values())==20)
specs=pd.read_csv(m.S/'inputs/Requested_comparisons.csv',keep_default_na=False).set_index('run_id')
for run in m.RUNS:
    spec=specs.loc[run]
    c=cohort[cohort.comparison.eq(run)]
    check(run+' unique patients',not c.sample_id.duplicated().any())
    base=pd.read_csv(m.S/f'shared/UpdatedAnnotations/{run}/Patient_registry.csv')
    check(run+' matches authoritative baseline cohort',set(c.sample_id)==set(base.sample_id))
    check(run+' contrast labels match authoritative metadata',c.set_index('sample_id').group.eq(md.loc[c.sample_id,spec.field]).all())
    check(run+' numerator preserved',c.numerator.eq(spec.numerator).all() and c.denominator.eq(spec.denominator).all())
    for layer in ['corrected','raw']:
        molecular=pd.read_csv(R/f'ligand_receptor/{run}_{layer}_patient_scores.csv.gz').set_index('sample_id')
        cell=pd.read_csv(R/f'cell_cell/{run}_{layer}_patient_scores.csv.gz').set_index('sample_id')
        for s,d in alltests.items():
            tests=d[d.comparison.eq(run)&d.layer.eq(layer)]
            matrix=cell if s=='cell_cell' else molecular
            check(run+layer+s+' feature dictionary',set(matrix.columns)==set(tests.feature_id))
            check(run+layer+s+' independent BH',np.allclose(tests.q_BH,stats.false_discovery_control(tests.p,method='bh')))
            check(run+layer+s+' signs and significance flags',(tests.BH_significant==(tests.q_BH<=.05)).all())
            # Reconstruct covariates from authoritative metadata; independent stored-matrix regressions.
            for v in tests.nsmallest(3,'p').itertuples():
                y=matrix[v.feature_id].dropna();a=md.loc[y.index]
                X=pd.DataFrame({'intercept':1.,'numerator':a[spec.field].eq(spec.numerator).astype(float),'age_centered':a.Age-a.Age.mean(),'male':a.Sex.eq('M').astype(float)},index=a.index)
                if spec.drug:X['CD']=a.Diagnosis1.eq('CD').astype(float)
                if spec.drug=='POOLED':
                    for drug in ['Vedolizumab','Ustekinumab']:X[drug]=a.Biologic.eq(drug).astype(float)
                X=X.loc[:,[x for x in X if x=='intercept' or X[x].nunique()>1]]
                fit=sm.OLS(y,X).fit(cov_type='HC3',use_t=True)
                check(run+layer+s+v.feature_id+' independent matrix model',np.allclose([fit.params['numerator'],fit.bse['numerator'],fit.pvalues['numerator']],[v.beta,v.HC3_SE,v.p],rtol=1e-7,atol=1e-10))
        for (sender,receiver),p in pan[pan.comparison.eq(run)].groupby(['sender','receiver']):
            route=sender+'|'+receiver
            values=molecular[p.feature_id]
            check(run+layer+route+' route equals molecular average',np.allclose(values.mean(axis=1),cell[route],equal_nan=True))
            observed=cell[route].notna()
            expected=(counts.loc[cell.index,sender]>=10)&(counts.loc[cell.index,receiver]>=10)&md.loc[cell.index,'Age'].notna()&md.loc[cell.index,'Sex'].isin(['M','F'])
            check(run+layer+route+' patient eligibility',np.array_equal(observed,expected))
            v=audit[audit.comparison.eq(run)&audit.sender.eq(sender)&audit.receiver.eq(receiver)].iloc[0]
            check(run+layer+route+' sample counts',int(observed.sum())==v.n)

check('Both-layer flags agree across layers',all(d.groupby(['comparison','feature_id']).both_layers_BH_same_direction.nunique().eq(1).all() for d in alltests.values()))
native=pd.read_csv(R/'inputs/Frozen_native_strict_contexts.csv.gz')
for space,d in alltests.items():
    keys=['run_id','sender_state','receiver_state']+(['ligand','receptor'] if space=='ligand_receptor' else [])+['clinical_group']
    n=native[keys].drop_duplicates().rename(columns={'run_id':'comparison','sender_state':'sender','receiver_state':'receiver','clinical_group':'matched_group'})
    a=d.copy();a['matched_group']=np.where(a.beta>0,a.numerator,a.denominator)
    j=a.merge(n.assign(expected_native=True),on=n.columns.tolist(),how='left',validate='many_to_one')
    check(space+' independent native direction flags',np.array_equal(j.expected_native.eq(True),j.native_strict_supported_same_direction))
check('Pooled model includes diagnosis and both drug indicators',audit[audit.comparison.eq('Pooled_Biologic_Nonresponder_vs_Responder')&audit.eligible].design.str.contains('CD;Vedolizumab;Ustekinumab',regex=False).all())
check('Exact authoritative metadata copy',m.digest(m.S/'inputs/patient_metadata.csv')==m.digest(R/'inputs/patient_metadata.csv'))
for script in [Path(m.__file__),Path(__file__)]:shutil.copy2(script,R/'scripts'/script.name)
pd.DataFrame(checks).to_csv(R/'validation/Independent_matrix_and_cohort_checks.csv',index=False)
(R/'validation/Environment.json').write_text(json.dumps(dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,statsmodels=statsmodels.__version__,platform=platform.platform()),indent=2))
(R/'README.txt').write_text('''DIRECT PATIENT-LEVEL SCORE COMPARISONS
Read Findings.txt first; Protocol.txt specifies score construction, patient eligibility, inference, BH families and limits.
cell_cell/: complete tests, corrected BH findings, and patient-by-route score matrices.
ligand_receptor/: complete context tests, corrected BH findings, and patient-by-context matrices.
tables/Yield_summary.csv: denominators and discovery counts separately by comparison, space and layer.
tables/Route_eligibility.csv: every considered population pair, including reasons for exclusion.
inputs/: frozen molecular panel, authoritative metadata, normalized expression arrays and detection fractions.
figures/: two separate-space plots in PNG and vector PDF, with legends.
validation/: independent numerical checks, source hashes and before/after preservation records.
No prior files were overwritten. No manuscript or six-main-figure revision was made in this analysis run.
Reproduction: use Python 3.12 with the recorded package versions. Set IBD_PROJECT_ROOT to the original project workspace and PYTHONPATH to its existing corrected_analysis/python_library, then run scripts/run_additional_direct_scores_20261021.py. The script refuses to overwrite an existing analysis folder; reproduce in a separate project workspace. The verification script assumes the original source files remain available. --deliver copies a complete new package to D: and refuses to overwrite an existing delivery.
''',encoding='utf8')
print(json.dumps({'independent_checks':len(checks),'all_passed':True}))
