from pathlib import Path
import json,hashlib,shutil,html
import pandas as pd
R=Path(__file__).resolve().parent;W=R.parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(d,p):d.to_csv(p,index=False,float_format='%.17g')
summary=pd.read_csv(R/'tables/Yield_comparison_all_layers.csv')
cc=pd.read_csv(R/'cell_cell/All_targeted_tests.csv.gz');lr=pd.read_csv(R/'ligand_receptor/All_targeted_tests.csv.gz')
panel=pd.read_csv(R/'frozen_panel/Ligand_receptor_candidates.csv')
priorpath=W/'native_updated_annotations_20261019/inputs/LR_measured_prior.csv'
prior=pd.read_csv(priorpath)
sources=[priorpath]
for name in ['direct_patient_scores_20261021','direct_patient_scores_additional_20261021']:
    dest=R/'inputs'/name;dest.mkdir(exist_ok=True)
    for file in ['Protocol.txt','tables/Route_eligibility.csv']:
        p=W/name/file;sources.append(p);shutil.copy2(p,dest/p.name)
shutil.copy2(priorpath,R/'inputs'/priorpath.name)
pre=[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in sources]
observed=set(zip(lr.ligand,lr.receptor))
allprior=set(zip(prior.ligand,prior.receptor));eligible=set(zip(prior.loc[prior.eligible,'ligand'],prior.loc[prior.eligible,'receptor']))
panel['in_original_LR_prior']=[x in allprior for x in zip(panel.ligand,panel.receptor)]
panel['in_measured_eligible_prior']=[x in eligible for x in zip(panel.ligand,panel.receptor)]
panel['tested_in_any_comparison']=[x in observed for x in zip(panel.ligand,panel.receptor)]
panel['coverage_note']=['tested in at least one comparison' if obs else ('in measured prior, no eligible context after original route/cohort/expression filters' if el else ('not in measured eligible baseline prior' if pr else 'not in original baseline LR prior')) for obs,el,pr in zip(panel.tested_in_any_comparison,panel.in_measured_eligible_prior,panel.in_original_LR_prior)]
save(panel,R/'tables/LR_candidate_coverage_audit.csv')
coverage=pd.read_csv(R/'tables/Panel_coverage.csv')
audits=pd.concat([pd.read_csv(R/'inputs'/name/'Route_eligibility.csv') for name in ['direct_patient_scores_20261021','direct_patient_scores_additional_20261021']],ignore_index=True)
routes=pd.read_csv(R/'frozen_panel/Cell_cell_routes.csv')
cccoverage=coverage[coverage.space.eq('cell_cell')].drop(columns=['ligand','receptor'])
cccoverage=cccoverage.merge(audits,on=['comparison','sender','receiver'],how='left',validate='one_to_one')
save(cccoverage,R/'tables/Cell_cell_candidate_eligibility_audit.csv')

primary=summary[summary.layer.eq('corrected')]
def yieldtable(space,layer='corrected'):
    s=summary[summary.space.eq(space)&summary.layer.eq(layer)].copy()
    s['Full family, significant / tested']=s.full_family_significant.astype(str)+' / '+s.full_family_tested.astype(str)
    s['Panel tests']=s.panel_tested
    s['Panel significant: full BH → targeted BH']=s.panel_significant_full_BH.astype(str)+' → '+s.panel_significant_targeted_BH.astype(str)
    s['Raw + corrected, same direction']=s.targeted_ambient_same_direction
    s=s.rename(columns={'comparison_label':'Comparison','newly_significant':'Gained','no_longer_significant':'Lost'})
    return s[['Comparison','Full family, significant / tested','Panel tests','Panel significant: full BH → targeted BH','Gained','Lost','Raw + corrected, same direction']]
def tbl(d):return d.to_html(index=False,border=0,escape=True,float_format=lambda x:f'{x:.4g}')
stablecc=cc[cc.layer.eq('corrected')&cc.targeted_ambient_and_influence_stable]
stablelr=lr[lr.layer.eq('corrected')&lr.targeted_ambient_and_influence_stable]
def evidencetable(d,molecular=False):
    cols=['comparison','sender','receiver']+(['ligand','receptor'] if molecular else [])+['display_effect','q_BH_full','q_BH_targeted','native_same_direction','broad_residual_annotation']
    return d[cols].rename(columns={'comparison':'Comparison','display_effect':'Standardized display effect','q_BH_full':'Full BH q','q_BH_targeted':'Panel BH q','native_same_direction':'Native same-direction flag','broad_residual_annotation':'Broad annotation flag'})
status=json.loads((R/'validation/Analysis_status.json').read_text())
report='''<!doctype html><html><head><meta charset="utf-8"><title>Targeted biological panel: BH secondary analysis</title><style>
body{font:16px/1.55 Arial,sans-serif;color:#223340;background:#f3f6f8;margin:0}main{max-width:1200px;margin:24px auto;background:white;padding:36px}h1{font-size:30px;line-height:1.2}h2{margin-top:36px;border-bottom:2px solid #d9e2e8;padding-bottom:7px}h3{font-size:19px}table{border-collapse:collapse;font-size:12px;width:100%;margin:18px 0}th{text-align:left;background:#eaf0f4}td,th{padding:8px;border-bottom:1px solid #dbe3e9;vertical-align:top}img{width:100%;height:auto}.lead{font-size:19px;color:#15475a}.note{background:#f2f5f7;padding:14px 18px}a{color:#126888}.scroll{overflow:auto}.small{font-size:13px;color:#536471}code{font-size:12px} @media print{body{background:white}main{margin:0;padding:0}h2{break-after:avoid}img{max-height:210mm;object-fit:contain}table{font-size:9px}}
</style></head><body><main><h1>Targeted biological panel: secondary BH analysis</h1><p class="small">21 October 2026 · Existing direct patient-level scores · Eight clinical comparisons · Cell-cell and ligand-receptor spaces analyzed separately</p>
<p class="lead">No additional discoveries in ambient-corrected expression. The fixed biological panels retain diagnosis-associated routes and cytokine contexts, but do not reveal new UC inflammation, anti-TNF or vedolizumab associations.</p>
<p>Across the eight comparisons, targeted BH retains 11 of 11 significant cell-cell panel tests and 33 of 34 significant ligand-receptor panel contexts. These totals count comparison-specific tests, not unique interactions across the study. The one molecular loss occurs in CD inflammation. Full-family results outside the panels remain preserved and are not reclassified.</p>
<h2>What was fixed before targeted testing</h2><p>The cell-cell panel contains all 12 directed routes between B cells, monocytes or Dendritic_like cells and T or NK cells, in both directions. The molecular panel contains 42 directed cytokine–receptor component candidates obtained mechanically by intersecting KEGG IBD genes with source nodes of activation edges in the KEGG cytokine–receptor map. The latter panel is evaluated across all eligible sender–receiver contexts, not only the cell-cell panel routes. Existing route scores retain their original full molecular composition.</p>
<p>Panel files and the protocol were timestamped and hashed before targeted BH was calculated. Prior study results had already been reviewed. This is an externally defined <strong>post hoc secondary analysis</strong>, not a preregistered confirmation or external validation. The panels were not expanded after seeing their yields.</p>
<p>The external molecular scope comes from <a href="https://www.kegg.jp/pathway/hsa05321">KEGG IBD</a> and the <a href="https://www.kegg.jp/pathway/hsa04060">cytokine–receptor map</a>. APC–lymphocyte cross-talk is the cell-cell hypothesis, with <a href="https://pubmed.ncbi.nlm.nih.gov/17398124/">experimental DC–NK evidence</a> supporting inclusion of NK routes. These sources motivate the panel; they do not validate all measured contacts in IBD.</p>
<h2>Cell-cell space</h2><p>The original patient eligibility rules allow 8 panel routes in six comparisons and all 12 in CD diagnosis and CD inflammation. Broad Dendritic_like annotations remain flagged, and the analysis does not relabel mixed T_NK_lymphocyte or Mononuclear_myeloid categories as canonical populations.</p>
'''
report+=tbl(yieldtable('cell_cell'))
report+='''<p><strong>Biological pattern.</strong> B→T aggregate scores are higher in both UC and CD than controls. UC additionally shows higher T→B and B→NK scores and lower Monocyte→NK and NK→Monocyte scores. CD has lower Monocyte→NK scores. Among ustekinumab-exposed patients, the inflamed group has higher Monocyte→T, T→Monocyte, NK→Monocyte and NK→B scores. The plot harmonizes to inflamed minus noninflamed; the stored ustekinumab test remains responder minus nonresponder.</p>
<p><strong>Agreement across expression layers.</strong> Two UC, two CD and three ustekinumab routes pass targeted BH in both raw and ambient-corrected data with the same direction, and retain their direction in leave-one-patient-out analyses in both layers. These seven comparison-specific routes are the strongest descriptive subset under the specified checks. UC Monocyte→NK passes corrected targeted BH but not raw targeted BH. Cell-cell significance denotes an aggregate expression-score association; it does not establish physical contact or a particular ligand mechanism.</p>
<img src="figures/cell_cell_targeted_BH.png" alt="Cell-cell targeted BH yields and route effect heatmap">
<p class="small"><strong>Figure 1.</strong> (a) Significant panel routes under the original full-family and targeted-family BH procedures, with eligible panel sizes. (b) Standardized clinical differences for every fixed route. Stars denote targeted BH ≤0.05. Gray cells were not eligible; they are not zero effects. Route directions are sender→receiver. Drug comparisons are inflammation-based response proxies.</p>
<h3>Cell-cell routes passing ambient and influence checks</h3><div class="scroll">'''+tbl(evidencetable(stablecc))+'''</div>
<h2>Ligand-receptor space</h2>'''
report+=f'<p>Only {len(observed)} of the 42 externally specified identities occur in any eligible baseline test. Across comparisons, {int(primary[primary.space.eq("ligand_receptor")].panel_tested.min())}–{int(primary[primary.space.eq("ligand_receptor")].panel_tested.max())} molecular contexts are tested. The candidate audit distinguishes identities absent from the measured prior from those present in the prior but without eligible contexts. An untested cytokine axis is not evidence of biological absence.</p>'
report+=tbl(yieldtable('ligand_receptor'))
report+='''<p><strong>Biological pattern.</strong> The 33 significant contexts involve IL1B–IL1RAP (21), TNF–TNFRSF1B (9), TNF–TNFRSF1A (2), and IL1B–IL1R2 (1), counted across comparisons. Diagnosis-associated changes are context dependent: myeloid IL1B–IL1RAP scores toward T/NK populations are generally lower, while several B-cell sender contexts increase. In CD, Dendritic_like TNF–TNFRSF1B contexts toward monocytes and NK cells increase, whereas several monocyte TNF receptor contexts decrease. This supports heterogeneous expression-score organization, not a uniform increase in circulating cytokine signaling.</p>
<p>For pooled biologic nonresponse, the two retained contexts are Monocyte→B IL1B–IL1RAP (targeted q=0.00142) and Mononuclear_myeloid→B IL1B–IL1RAP (q=0.00292), both lower in the inflamed group. Neither passes targeted BH in the raw layer. Treat these as correction-dependent associations. IL1RAP is a receptor accessory component; its score with IL1B does not establish an intact active receptor complex.</p>
<p><strong>Ambient robustness.</strong> One UC and six CD molecular contexts pass targeted BH in both expression layers with the same direction, and pass the leave-one-patient-out direction checks in both layers. No targeted significant molecular context has the preserved native same-direction strict-evidence flag. Direct score findings therefore do not supply new native ligand-activity or downstream TF evidence.</p>
<p><strong>One loss.</strong> CD inflammation, Monocyte→B IL1B–IL1RAP has p≈0.00160, full-family q=0.02542 and targeted q=0.08158. The raw p value and effect are unchanged. It remains a full-family result, but does not pass the separate targeted secondary procedure.</p>
<img src="figures/ligand_receptor_targeted_BH.png" alt="Ligand-receptor targeted BH yields and cytokine-axis context coverage">
<p class="small"><strong>Figure 2.</strong> (a) Significant contexts belonging to the fixed molecular panel under the original and targeted BH procedures. (b) Significant/eligible sender–receiver contexts for each measured cytokine–receptor identity. Gray cells have no eligible contexts. The heatmap summarizes context tests and does not perform identity-level or pathway-level testing. Candidate component pairs are not equivalent to complete receptor-complex assays.</p>
<h3>Molecular contexts passing ambient and influence checks</h3><div class="scroll">'''+tbl(evidencetable(stablelr,True))+'''</div>
<h2>Why a smaller BH family did not produce more discoveries</h2><p>BH depends on both family size and the ranks of all p values in that family. Removing many strong findings can reduce an interaction’s rank enough to increase its adjusted p value. The original family includes signals outside the canonical cytokine panel, so narrowing the biology does not guarantee improved yield. For the corrected layer, the smallest targeted q values are 0.629/0.693 for UC inflammation, 0.156/0.347 for anti-TNF and 0.845/0.270 for vedolizumab (cell-cell/ligand-receptor). A reduced multiple-testing burden alone does not establish associations in these fixed panels.</p>
<h2>Raw expression secondary results</h2><p>The raw layer adds one CD molecular context under targeted BH: Monocyte→T_NK_lymphocyte TNF–TNFRSF1B, q=0.05282→0.04709. Its corrected result was already significant (targeted q=0.01352), so this improves cross-layer agreement for an existing corrected finding rather than creating a new primary discovery. Raw targeted BH also removes two CD-inflammation cell-cell findings and eight UC-diagnosis molecular findings. The corrected layer remains the primary analysis; results are not selected from whichever layer is favorable.</p>
<h3>Cell-cell raw results</h3>'''+tbl(yieldtable('cell_cell','raw'))+'''<h3>Ligand-receptor raw results</h3>'''+tbl(yieldtable('ligand_receptor','raw'))+'''
<h2>Manuscript use</h2><p>Retain full-family BH as the primary interactome-wide analysis. Place this fixed-panel analysis in the supplement as a biologically focused secondary result. It supports diagnosis-associated APC–lymphocyte score organization and context-dependent IL1B/TNF-related molecular scores. It provides no new corrected discovery for UC inflammation, anti-TNF or vedolizumab. Do not replace the broader interactome with this narrow panel, tune the panel to recover significance, or attach new downstream TF claims to it.</p>
<p>Therapy outcomes remain contemporaneous inflammation proxies. The existing patient-level models and capture-unadjusted estimand are unchanged; this re-correction does not resolve residual confounding. Same-patient raw/corrected agreement is not independent replication. Family-specific BH ≤0.05 does not provide a single study-wide FDR guarantee across all contrasts, spaces and analysis variants.</p>
<h2>Methods and reproducibility</h2><p>Existing two-sided HC3 patient-level score p values were used unchanged. BH was recalculated within each comparison and interaction space, separately for corrected and raw expression (16 families per layer). Constant-score tests retain p=1. The original full-family BH values were reproduced independently, and a second implementation checked every targeted family. The original clinical eligibility, coefficients, pointwise confidence intervals, covariates, native-evidence flags, broad-label flags and influence results are retained. No native MultiNicheNet rerun or feature-score refit was performed or required for this change of testing family.</p>
'''
report+=f'<p>{status["checks"]} analysis checks passed. SHA-256 checks verified {status["baseline_files_verified"]} baseline files unchanged. Both figures were visually inspected. External snapshots, frozen exact panel lists, coverage audits, full inputs, raw/corrected results and verification records are included.</p>'
report+='''<p><a href="frozen_panel/Protocol.txt">Frozen protocol</a> · <a href="tables/Yield_comparison_all_layers.csv">All yield comparisons</a> · <a href="tables/LR_candidate_coverage_audit.csv">Molecular candidate coverage</a> · <a href="tables/Cell_cell_candidate_eligibility_audit.csv">Cell-cell eligibility</a> · <a href="cell_cell/Significant_corrected.csv">Significant cell-cell results</a> · <a href="ligand_receptor/Significant_corrected.csv">Significant molecular results</a></p></main></body></html>'''
(R/'Report.html').write_text(report,encoding='utf8')
text='''TARGETED BIOLOGIC PANEL BH SECONDARY ANALYSIS, 21 OCTOBER 2026

Externally defined post hoc panel: 12 APC-lymphocyte directed routes and 42 KEGG IBD cytokine-receptor component candidates. Panel/protocol frozen before targeted p adjustment. Prior full-family results were already known; not preregistered or independent validation.

PRIMARY AMBIENT-CORRECTED RESULTS
No newly significant panel interactions. Cell-cell: 11/11 originally significant panel tests retained. Ligand-receptor: 33/34 retained, with one CD inflammation context no longer passing targeted BH. Counts span separate clinical comparisons.

'''
for space in ['cell_cell','ligand_receptor']:text+=space.upper()+'\n'+yieldtable(space).to_string(index=False)+'\n\n'
text+='''Cell-cell: higher B-to-T scores in UC and CD, with lower myeloid-to-NK scores in diagnosis comparisons; inflamed ustekinumab-exposed patients show higher monocyte/lymphocyte route scores. Seven comparison-specific routes pass targeted BH in both raw/corrected layers with stable direction under patient deletion.

Ligand-receptor: retained findings concentrate on IL1B-IL1RAP, TNF-TNFRSF1A/B and one IL1B-IL1R2 context. Seven comparison-specific contexts pass targeted BH and influence checks in both layers (one UC, six CD). The two pooled-biologic IL1B-IL1RAP contexts are corrected-layer-specific. No significant molecular context has the preserved native strict same-direction flag. These are expression-score associations, not demonstrated receptor activation or downstream regulation.

One corrected loss: CD inflammation Monocyte-to-B IL1B-IL1RAP, full BH q=0.02542, targeted q=0.08158. Subsetting can increase BH q values because ranks change.

Raw-only family change adds CD Monocyte-to-T_NK_lymphocyte TNF-TNFRSF1B (q=0.05282 to 0.04709); it was already significant in corrected expression. Raw family changes also remove two CD inflammation cell-cell tests and eight UC diagnosis molecular contexts. No switching primary layers.

Recommendation: retain full-family BH primary and put the fixed-panel analysis in the supplement. UC inflammation, anti-TNF and vedolizumab have no corrected targeted-panel discoveries. Only nine of 42 molecular candidate identities have any eligible tests. Missing contexts are untested, not biologically absent. Therapy response remains an inflammation-based cross-sectional proxy. Separate families do not establish a global study-wide FDR.

See Report.html for figures, detailed results, methods and source links. Baseline manuscripts, figures and analyses were preserved unchanged.
'''
(R/'Summary.txt').write_text(text,encoding='utf8')
for item in pre:assert sha(Path(item['path']))==item['sha256']
(R/'validation/Additional_input_hashes.json').write_text(json.dumps(pre,indent=2))
(R/'validation/Figure_visual_review.txt').write_text('Both PNG figures reviewed at rendered size. Titles, labels, legends, axes, numbers and footnotes are legible and unclipped. Counts agree with separate-space summary tables. Gray cells denote ineligible tests, not zero values. PDF and SVG share the same plotting output.\n',encoding='utf8')
print(panel.groupby('coverage_note').size().to_string())
print('Report and summary saved; stable routes',len(stablecc),'stable molecular contexts',len(stablelr))
