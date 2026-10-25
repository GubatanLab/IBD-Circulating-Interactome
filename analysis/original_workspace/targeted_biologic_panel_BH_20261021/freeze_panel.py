from pathlib import Path
import csv, hashlib, json, datetime, re, xml.etree.ElementTree as ET
R=Path(__file__).resolve().parent
P=R/'frozen_panel'; P.mkdir(exist_ok=False)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def genes(p):
    out={}; active=False
    for line in p.read_text().splitlines():
        if line.startswith('GENE '):active=True
        elif line[:12].strip():active=False
        if active:
            m=re.match(r'\s*(\d+)\s+(\S+?);',line[12:])
            if m:out[m[1]]=m[2]
    return out
def save(name,rows):
    with (P/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
ibd=genes(R/'external_sources/hsa05321_entry.txt')
allg=genes(R/'external_sources/hsa04060_entry.txt')|ibd
root=ET.parse(R/'external_sources/hsa04060.kgml').getroot()
entries={e.attrib['id']:e for e in root.findall('entry')}
def expand(i):
    e=entries[i]
    if e.attrib['type']=='group':return sorted(set(g for c in e.findall('component') for g in expand(c.attrib['id'])))
    return [n.split(':')[1] for n in e.attrib['name'].split() if n.startswith('hsa:')]
pairs={}
for r in root.findall('relation'):
    if r.attrib['type']!='PPrel' or not any(s.attrib['name']=='activation' for s in r.findall('subtype')):continue
    a,b=expand(r.attrib['entry1']),expand(r.attrib['entry2'])
    for g in a:
        if g not in ibd:continue
        for h in b:
            key=(allg[g],allg[h]); row=pairs.setdefault(key,dict(ligand=key[0],receptor=key[1],ligand_entrez=g,receptor_entrez=h,kegg_relations=set(),source_gene_sets=set(),receptor_gene_sets=set(),component_expansion=False))
            row['kegg_relations'].add(r.attrib['entry1']+'>'+r.attrib['entry2'])
            row['source_gene_sets'].add('|'.join(allg[x] for x in a));row['receptor_gene_sets'].add('|'.join(allg[x] for x in b))
            row['component_expansion'] |= len(a)>1 or len(b)>1
rows=[]
for key,row in sorted(pairs.items()):
    rows.append({k:';'.join(sorted(v)) if isinstance(v,set) else v for k,v in row.items()})
save('Ligand_receptor_candidates.csv',rows)
save('IBD_anchor_genes.csv',[dict(entrez=k,gene=v) for k,v in sorted(ibd.items())])
routes=[]
for a in ['B','Monocyte','Dendritic_like']:
    for l in ['T','NK']:
        for s,r in [(a,l),(l,a)]:routes.append(dict(sender=s,receiver=r,panel='APC_lymphocyte_crosstalk',annotation_uncertainty='Dendritic_like' in (s,r)))
save('Cell_cell_routes.csv',routes)
protocol='''TARGETED SECONDARY BIOLOGIC PANEL ANALYSIS, 21 OCTOBER 2026

Purpose and status
This is a secondary reanalysis of existing direct patient-level interaction-score tests. The external panel and this protocol are frozen before computing targeted adjusted p values. Prior full-family findings have already been examined in this project. This is therefore an externally specified, post hoc secondary analysis, not a preregistered confirmatory analysis, blinded hypothesis generation, or external validation. No panel expansion or condition-specific tuning is permitted after this freeze.

Cell-cell hypothesis family
All twelve directed APC-lymphocyte routes: B, Monocyte or Dendritic_like with T or NK in either direction. This is a fixed APC-lymphocyte cross-talk hypothesis. APC/T-cell involvement is motivated by the KEGG IBD pathway; DC/NK cross-talk has primary experimental support (Lucas et al., Immunity 2007). This does not establish IBD-specific contact for every route. Dendritic_like remains an uncertain broad annotation. Mononuclear_myeloid and T_NK_lymphocyte are not reassigned to resolve their ambiguity. Homotypic and within-compartment routes are outside this narrow hypothesis. Original route scores still average ALL eligible baseline molecular scores; they are not recalculated from the targeted ligand panel.

Ligand-receptor hypothesis family
Use all source gene components that belong to the human KEGG IBD pathway hsa05321 AND occur at the source of a directed activation PPrel relation in the human KEGG cytokine-receptor map hsa04060. Expand gene and complex entries recursively and retain each directed source-component/target-component pair. Intersect these candidates with existing eligible molecular tests; do not add new molecular identities or reverse directions. Match exact official symbols from the KEGG entries. Include ALL eligible sender-receiver contexts for the matched identities, not just the targeted cell-cell routes. Component expansion is a candidate-mapping operation, not proof of direct binding or an intact signaling complex. Preserve the baseline molecular prior requirement and report component flags. Duplicate mapped identities are collapsed before selection. This is a cytokine-axis panel, not an exhaustive IBD interactome; adhesion, DAMP and many other interactions are outside its scope.

Statistical analysis
Retain original patient eligibility, cohort composition, p values, effects, HC3 intervals, age/sex and diagnosis/drug covariates, expression filters, missingness and influence flags. No model refitting, native MultiNicheNet rerun, or score redefinition. Granulocytes remain excluded; no TCR/BCR or capture covariate is added. Eight comparisons: UC diagnosis; CD diagnosis; UC inflammation; CD inflammation; anti-TNF, vedolizumab and ustekinumab inflammation-based response proxies; pooled biologic nonresponse proxy. Ustekinumab retains its stored responder-minus-nonresponder test direction, while existing display_sign harmonizes plots to inflamed-minus-noninflamed. Therapy response means contemporaneous inflamed/noninflamed status, not measured longitudinal treatment response.

Apply BH at 0.05 to all eligible panel p values separately for each comparison and space in ambient-corrected expression: sixteen primary targeted secondary families. Keep constant-score p=1 tests. Raw expression uses sixteen analogous secondary families. Neither layers nor families are selected based on yield. BH is not claimed to control a single FDR over all comparisons/spaces or under arbitrary dependence. Missing or invalid p values trigger a failure; no silent removal. Full-family BH is independently reproduced across every original eligible feature per comparison, space and layer. Within-panel p values are unchanged. Report full-family total tests/significant results, panel tests/significant results under full-family BH, targeted BH results, newly significant, no-longer-significant, and net changes. Report both directions; do not assume narrowing a BH family must improve every q value.

Evidence and robustness
Preserve baseline native-same-direction, same-gene, same-population, broad annotation and leave-one-patient-out flags. Add raw/corrected targeted BH and same-direction flags. Same-patient raw/corrected agreement is robustness to ambient correction, not independent replication. Counts of unique ligand-receptor identities are descriptive counts of significant contexts, not separate identity-level tests. Direct score significance does not establish ligand activity, receptor activation, TF regulation, physical contact or causality; no native target-gene/activity gates are overridden. Non-tested candidates are listed without treating absent evidence as nonsignificance. Exact reasons for missing contexts require the preserved original eligibility audits.

Outputs and baseline
Save the full-family input tables read-only as copied inputs, targeted full tables, separate space summaries, coverage, significant/gained/lost tables, figures, report, frozen panel, external snapshots and hashes. Preserve all current manuscripts, figures and prior analyses unchanged. Verify hashes before and after analysis, and verify the D: copy.

Sources
KEGG IBD: https://www.kegg.jp/pathway/hsa05321
KEGG cytokine-receptor: https://www.kegg.jp/pathway/hsa04060
KEGG source snapshots: https://rest.kegg.jp/get/hsa05321 ; https://rest.kegg.jp/get/hsa04060 ; https://rest.kegg.jp/get/hsa04060/kgml
Lucas et al., DC/NK priming: https://pubmed.ncbi.nlm.nih.gov/17398124/
Independent filtering rationale: Bourgon et al. https://pmc.ncbi.nlm.nih.gov/articles/PMC2906865/
BH implementation: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html
'''
(P/'Protocol.txt').write_text(protocol,encoding='utf8')
manifest=dict(frozen_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),cell_cell_candidates=len(routes),ligand_receptor_candidates=len(rows),ligands=sorted({r['ligand'] for r in rows}),files=[dict(path=str(p.relative_to(R)),sha256=sha(p)) for p in sorted(list(P.glob('*'))+list((R/'external_sources').glob('*'))) if p.is_file()])
(P/'Freeze_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in manifest.items() if k!='files'},indent=2))
