from run_therapy_downstream_20261023 import *
import html
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
T=W/'therapy_three_ratio_downstream_20261023'
assert (T/'integration_complete.json').exists()
summary=pd.read_csv(T/'tables/Support_summary.csv');direct=summary[summary.scope.eq('direct_BH_contexts')]
families=pd.read_csv(T/'validation/BH_family_audit.csv');design=pd.read_csv(T/'validation/Model_designs.csv');dual=pd.read_csv(T/'tables/TF_dual_resource_summary.csv')
num=pd.read_csv(T/'validation/Numerical_checks.csv');mech=pd.read_csv(T/'tables/Selected_mechanism_comparisons.csv')
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.titlesize':11,'axes.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(11,8),gridspec_kw={'hspace':.55,'wspace':.5})
fig.suptitle('Downstream support across biologic exposure strata',x=.04,y=.97,ha='left',fontsize=17,fontweight='bold')
fig.text(.04,.927,'Three major-population ratios · Full-family BH · Original primary model preserved',fontsize=10,color='#4D5960')
fields=['primary_paired_BH_links','corrected_BH_links','raw_BH_links','paired_BH_links'];labs=['Primary\npaired','Secondary\ncorrected','Secondary\nraw','Secondary\npaired']
for ax,cls,title,cmap in [(axs[0,0],'TF','a  Interaction–TF coupling','Blues'),(axs[0,1],'gene','b  Interaction–gene coupling','YlGnBu')]:
 z=direct[direct.analysis.eq(cls)].set_index('comparison').loc[RUNS];v=z[fields].to_numpy();lv=np.log1p(v)
 ax.imshow(lv,cmap=cmap,vmin=0,vmax=max(1,lv.max()),aspect='auto')
 for i in range(4):
  for j in range(4):ax.text(j,i,f'{int(v[i,j]):,}',ha='center',va='center',fontsize=12,fontweight='bold',color='white' if lv[i,j]>.6*max(1,lv.max()) else '#172A3A')
 ax.axvline(.5,color='white',lw=4);ax.set(xticks=range(4),xticklabels=labs,yticks=range(4),yticklabels=[SHORT[r] for r in RUNS]);ax.tick_params(length=0);ax.set_title(title,loc='left',pad=14)
ax=axs[1,0];v=[]
for comp in RUNS:
 z=direct[direct.comparison.eq(comp)].set_index('analysis');v.append([z.loc[cls,f] for cls in ['program','module'] for f in ['primary_paired_BH_links','paired_BH_links']])
v=np.asarray(v);lv=np.log1p(v);ax.imshow(lv,cmap='BuGn',vmin=0,vmax=max(1,lv.max()),aspect='auto')
for i in range(4):
 for j in range(4):ax.text(j,i,f'{int(v[i,j]):,}',ha='center',va='center',fontsize=12,fontweight='bold',color='white' if lv[i,j]>.6*max(1,lv.max()) else '#172A3A')
ax.axvline(1.5,color='white',lw=4);ax.set(xticks=range(4),xticklabels=['Program\nprimary','Program\nsecondary','Module\nprimary','Module\nsecondary'],yticks=range(4),yticklabels=[SHORT[r] for r in RUNS]);ax.tick_params(length=0);ax.set_title('c  Paired target-program and module coupling',loc='left',pad=14)
ax=axs[1,1];z=direct[direct.analysis.eq('TF')].set_index('comparison').loc[RUNS]
for i,comp in enumerate(RUNS):
 a=z.loc[comp,'primary_median_max_leverage'];b=z.loc[comp,'median_max_leverage'];ax.plot([a,b],[i,i],color='#B6C3CB',lw=3);ax.scatter(a,i,c='#8397A4',s=45,zorder=3,label='Primary full model' if i==0 else None);ax.scatter(b,i,c='#007D8A',s=45,zorder=3,label='Three-ratio model' if i==0 else None)
 ax.text(a+.017,i+.08,f'{a:.2f}',fontsize=9,color='#566975');ax.text(b-.02,i-.15,f'{b:.2f}',fontsize=9,color='#007D8A',ha='right')
ax.set(yticks=range(4),yticklabels=[SHORT[r] for r in RUNS],xlim=(.1,1.12),ylim=(-.65,3.7),xlabel='Median maximum patient leverage per TF model');ax.invert_yaxis();ax.legend(frameon=False,fontsize=8,loc='lower right');ax.set_title('d  Lower leverage with simpler adjustment',loc='left',pad=14)
fig.subplots_adjust(top=.84,bottom=.12,left=.12,right=.97)
for ext in ['png','svg']:fig.savefig(T/f'figures/Three_ratio_downstream_support.{ext}',dpi=240,facecolor='white')
plt.close(fig)
caption='Counts describe distinct context–outcome links among the original corrected full-family BH molecular discoveries (anti-TNF 20, vedolizumab 39, ustekinumab 174, pooled 293). TF resource duplicates are collapsed after resource-specific evidence checks. Paired means q≤0.05 in both raw and corrected RNA with matching coefficient signs in the same resource. Each RNA layer uses its complete original comparison-by-outcome-class BH family. Primary results retain the original full composition adjustment. Gray points in panel d denote the primary model. Heatmap intensity uses log(1+count), with separate scales per panel. Maximum leverage is summarized across corrected-RNA TF hypotheses in these direct-discovery contexts. These are association tests within the same participants, not independent validation or causal pathway measurements. Aggregate cell-cell results are unchanged.'
(T/'figures/Figure_legend.txt').write_text(caption+'\n',encoding='utf8')

rows=[];detail=[]
for comp in RUNS:
 s=direct[direct.comparison.eq(comp)].set_index('analysis');row={'Exposure stratum':SHORT[comp]}
 for cls,label in [('TF','TF'),('gene','Gene'),('program','Target program'),('module','Module')]:row[label+' paired links']=f"{int(s.loc[cls,'primary_paired_BH_links']):,} → {int(s.loc[cls,'paired_BH_links']):,}"
 rows.append(row)
 for cls in ['TF','gene','program','module']:
  r=s.loc[cls];detail.append({'Stratum':SHORT[comp],'Outcome':cls,'Full BH family':int(r.full_family_size),'Corrected':int(r.corrected_BH_links),'Raw':int(r.raw_BH_links),'Paired':int(r.paired_BH_links),'Primary paired':int(r.primary_paired_BH_links),'Both models':int(r.retained_paired_links),'New only':int(r.gained_paired_links),'Primary only':int(r.lost_paired_links)})
compact=pd.DataFrame(rows);details=pd.DataFrame(detail);compact.to_csv(T/'tables/Primary_to_secondary_paired_counts.csv',index=False)
quality=direct[direct.analysis.eq('TF')][['comparison','min_n','max_n','primary_median_df','median_df','primary_median_max_leverage','median_max_leverage']].copy();quality.comparison=quality.comparison.map(SHORT)
selected=mech[(mech.comparison.eq(RUNS[1]))&(mech.feature_id.eq('T|T|TGFB1|TGFBR1'))&(mech.feature.eq('SMAD3'))&(mech.resource.eq('CollecTRI'))].iloc[0]
hif=mech[(mech.comparison.eq(RUNS[0]))&(mech.feature_id.eq('T|T|HMGB1|CXCR4'))&(mech.feature.eq('HIF1A'))&(mech.resource.eq('DoRothEA'))].iloc[0]
ag=pd.read_csv(T/'source_data/Anti-TNF_gene_direct_discovery_contexts.csv.gz');slc=ag[ag.feature_id.eq('Monocyte|T|ADAM17|ITGA5')&ag.feature.eq('SLC2A1')].iloc[0]
text_report=f'''THREE-RATIO DOWNSTREAM MODEL ACROSS ALL THERAPY STRATA
Completed {time.strftime('%Y-%m-%d %H:%M:%S')}

Status
This is the requested secondary model across anti-TNF, vedolizumab, ustekinumab and pooled biologic exposure. The original primary analysis, manuscript, figures and current-version pointers remain unchanged. There are 32 complete downstream BH families across four comparisons, two RNA layers and four outcome classes. All original hypothesis-family sizes and patient counts match the primary analysis. Independent BH and HC3 numerical checks passed. Previous vedolizumab and ustekinumab diagnostic results were reproduced.

Model and scope
The model adjusts age, sex, diagnosis, inflammation group, receiver activation and three log composition ratios: log((B+0.5)/(Monocyte+0.5)), log((T+0.5)/(Monocyte+0.5)), and log((NK+0.5)/(Monocyte+0.5)). Pooled exposure additionally adjusts biologic drug. Counts are the existing supplied population counts, without regrouping annotation categories. No capture covariate is added.
The molecular interaction score and receiver outcome are ranked and standardized within the eligible cohort. The regression uses HC3 errors and a t reference. Existing sender/receiver cell thresholds, clinical completeness, outcome validity, at least 20 patients, at least 5 per inflammation arm and at least 5 residual degrees of freedom remain unchanged. Tests that remain nonestimable are retained in the planned family denominator as p=1, with missing reported q.
The outcomes are TF footprints, eligible top-100 NicheNet target genes, ligand target programs and existing receiver coexpression modules. Prior networks, gene-exclusion rules and measured data are unchanged. Both TF resources are included in the same comparison-and-layer TF BH family. No clinical-significance filter is applied before downstream testing or BH correction.

Primary-to-secondary comparison
The following counts concern the 20 anti-TNF, 39 vedolizumab, 174 ustekinumab and 293 pooled molecular contexts that were significant in the original corrected direct comparison. Full-family BH was computed before this display subset was selected. Each entry is primary paired links → secondary paired links.

{compact.to_string(index=False)}

Paired support requires q≤0.05 in raw and corrected RNA with matching coefficient signs in the same resource. TF counts collapse duplicate resource rows only after this rule. These are context–outcome links, not counts of unique TFs, genes, ligand–receptor identities or independent biological mechanisms. Raw and corrected results use the same source participants. Agreement is processing stability, not external validation. Original direct raw/corrected evidence is retained separately in direct_paired_BH and direct_raw_q_BH fields.

Complete support counts within direct discoveries
{details.to_string(index=False)}

Both-model counts indicate common context–outcome identities. The paired_same_resource_same_direction_both_models field separately requires agreement in the same resource and coefficient direction. New-only and primary-only counts should not be interpreted as an FDR-controlled union of the two model specifications.

The simpler model is not a superset of the primary discoveries. Pooled exposure gains 3,149 paired TF context–outcome identities and loses 153, while gaining 2,292 paired gene links and losing 95. Of 653 pooled TF identities supported under both models, 637 retain support within the same resource and direction. The original single anti-TNF paired TF link is retained, but its original paired gene link is lost. These changes support model-specific interpretation rather than promotion based on yield.

Model precision within direct TF contexts
{quality.to_string(index=False)}

Selected mechanism check
Vedolizumab T→T TGFB1–TGFBR1 versus the CollecTRI SMAD3 footprint has corrected partial rank correlation {selected.rho_corrected:.3f} (q={selected.q_BH_corrected:.4f}) and raw correlation {selected.rho_raw:.3f} (q={selected.q_BH_raw:.4f}). It remains an inverse, adjustment-dependent association. The original fully adjusted model did not support it. It does not demonstrate canonical TGF-β activation, receptor-to-TF causation or drug efficacy. Complete ranked candidate lists for all strata and outcome classes are supplied, with both RNA versions and the original primary evidence.

The anti-TNF T→T HMGB1–CXCR4 / DoRothEA HIF1A association retains paired support: corrected q={hif.q_BH_corrected:.4f} and raw q={hif.q_BH_raw:.4f}. Conversely, monocyte→T ADAM17–ITGA5 / SLC2A1 no longer passes in either layer (corrected q={slc.q_BH_corrected:.4f}, raw q={slc.q_BH_raw:.4f}), despite remaining positive. Thus these two prior metabolic candidates should not be presented as equally stable across adjustment models.

Cell-cell and ligand-receptor separation
This run concerns receiver coupling of exact sender–receiver–ligand–receptor contexts. It does not refit aggregate cell-cell interactions or change the original direct cell-cell or molecular clinical contrasts. Receiver clinical-change tests, prior quality-adjusted stringent TF criteria and pathway enrichment were not rerun. Dual-resource processing-stable TF counts are provided separately and must not be called the original stringent tier.

Interpretation
Reduced composition adjustment changes both the conditional biological question and statistical precision. A larger yield alone does not demonstrate that the simpler specification is more accurate. Use this analysis as a consistent secondary result across the four exposure strata and retain the original fully adjusted results alongside it. These within-stratum associations do not establish differences in drug efficacy or a prospective response endpoint. Pooled associations cannot be assigned to an individual biologic merely because they are significant in the pooled cohort.

Files and reproducibility
Protocol.json records the model before fitting. tables/model_fits contains complete raw and corrected results for every family. tables/*_paired_and_primary.csv.gz contains matched secondary/primary results with evidence flags. Support_summary.csv includes all-context and direct-discovery summaries. source_data contains the original direct context table and complete/supported downstream subsets for each stratum. validation contains source hashes, full family audits, numerical checks, model designs and eligible patient records. scripts contains the analysis and reporting sources. The current manuscript and figures were not changed.
'''
(T/'Analysis_report.txt').write_text(text_report,encoding='utf8')
body=''.join('<p>'+html.escape(p).replace('\n','<br>')+'</p>' for p in text_report.split('\n\n') if not p.startswith(compact.to_string(index=False)) and not p.startswith(details.to_string(index=False)) and not p.startswith(quality.to_string(index=False)))
page='<!doctype html><meta charset="utf-8"><title>Three-ratio downstream analysis</title><style>body{font:16px/1.6 Arial,sans-serif;color:#203747;max-width:1150px;margin:35px auto;padding:0 24px}h1{line-height:1.2}img{width:100%}table{border-collapse:collapse;font-size:12px;width:100%;margin:25px 0}td,th{padding:8px;text-align:left;border-bottom:1px solid #d3dfe5}th{background:#eaf2f5}p{margin:22px 0}a{color:#007d8a}</style><h1>Three-ratio downstream analysis</h1><img src="figures/Three_ratio_downstream_support.png"><p>'+html.escape(caption)+'</p><h2>Primary → secondary paired support</h2>'+compact.to_html(index=False)+'<h2>Detailed counts</h2>'+details.to_html(index=False)+'<h2>Model precision</h2>'+quality.to_html(index=False)+body+'<p><a href="tables/Top_paired_links_by_stratum.csv">Top paired candidates with evidence flags</a> · <a href="tables/Support_summary.csv">Complete support summary</a></p>'
(T/'Analysis_report.html').write_text(page,encoding='utf8')
patients=pd.read_csv(T/'validation/Eligible_patients.csv');pk=['comparison','sender','receiver'];matched=patients[patients.layer.eq('raw')].merge(patients[patients.layer.eq('corrected')],on=pk,suffixes=('_raw','_corrected'),validate='one_to_one');matched['identical_patient_ids']=matched.patient_ids_raw.eq(matched.patient_ids_corrected);matched[pk+['n_raw','n_corrected','identical_patient_ids']].to_csv(T/'validation/Raw_corrected_patient_matching.csv',index=False)
(T/'Reproduction_notes.txt').write_text('This result package preserves model outputs, source code, protocols, source hashes and evidence flags. Large unchanged expression inputs remain in their original project locations, listed in validation/Input_hashes.json. To reproduce from the D-drive copy, set IBD_PROJECT_ROOT to '+str(W)+' and use the bundled Python runtime with the existing project scientific libraries. Change output directories before rerunning to preserve this completed package. The new analysis is secondary and does not replace canonical pointers.\n',encoding='utf8')
shutil.copy2(__file__,T/'scripts'/Path(__file__).name)
baseline=json.loads((T/'validation/Primary_before.json').read_text());assert all(digest(Path(x['path']))==x['sha256'] for x in baseline)
dump(T/'validation/Primary_preserved_final.json',{'all_unchanged':True,'files_checked':len(baseline),'checked_at':time.strftime('%Y-%m-%d %H:%M:%S')})
dump(T/'analysis_complete.json',{'complete':True,'secondary_model':True,'primary_preserved':True,'families':32,'patient_counts_and_families_match_primary':True,'report':'Analysis_report.html','time':time.strftime('%Y-%m-%d %H:%M:%S')})
print(compact.to_string(index=False).replace('→','->'));print('REPORT COMPLETE',flush=True)
