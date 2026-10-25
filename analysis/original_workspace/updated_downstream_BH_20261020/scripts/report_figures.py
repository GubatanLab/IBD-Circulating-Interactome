from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.backends.backend_pdf import PdfPages
import html,textwrap
summary=json.loads((R/'Results_summary.json').read_text());plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
COL={'cell_cell':'#008896','ligand_receptor':'#7852a2'};titles=[];bounds=[]
short={'CD_vs_Control':'CD / control','UC_vs_Control':'UC / control','CD_Inflamed_vs_Noninflamed':'CD inflammation','UC_Inflamed_vs_Noninflamed':'UC inflammation','AntiTNF_Nonresponder_vs_Responder':'Anti-TNF','Vedolizumab_Nonresponder_vs_Responder':'Vedolizumab','Ustekinumab_Responder_vs_Nonresponder':'Ustekinumab','Pooled_Biologic_Nonresponder_vs_Responder':'Pooled biologics'}
def save(fig,n,title,legend):
 fig.suptitle(title,x=.06,y=.975,ha='left',fontsize=12,fontweight='bold',color='#25343c');fig.text(.06,.025,'Updated annotations; granulocytes excluded | BH FDR | Same-cohort follow-up; inferred activity and paths, not measured signaling',fontsize=6,color='#596970');fig.canvas.draw();outside=[]
 for t in fig.findobj(matplotlib.text.Text):
  if not t.get_visible() or not t.get_text():continue
  b=t.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
  if b.x0<-.005 or b.y0<-.005 or b.x1>1.005 or b.y1>1.005:outside.append(t.get_text())
 bounds.append(dict(figure=n,outside_text=outside))
 for ext in ['png','pdf','svg']:fig.savefig(R/f'figures/Downstream_Figure_{n}.{ext}',dpi=300)
 titles.append(dict(figure=n,title=title,legend=legend));pdf.savefig(fig);plt.close(fig)
with PdfPages(R/'Updated_downstream_figures.pdf') as pdf:
 # Separate cellular and molecular TF panels; no connected causal chain is implied.
 for n,space in [(1,'cell_cell'),(2,'ligand_receptor')]:
  d=pd.read_csv(R/space/'TF_evidence_flags.csv.gz');s=summary['spaces'][space];color=COL[space];fig=plt.figure(figsize=(7.205,8.27));a=fig.add_axes([.26,.69,.65,.18]);labs=['Raw + corrected BH','Also quality adjusted','Both resources + quality'];vals=[s['TF_paired_BH'],s['TF_primary_and_quality_paired'],s['TF_contexts_both_resources_quality']];a.barh(range(3),vals,color=[color,color,'#db772f']);a.set(yticks=range(3),yticklabels=labs,xlabel='Supported hypotheses');a.invert_yaxis();a.set_xlim(0,max(vals+[1])*1.25)
  a.xaxis.set_major_locator(MaxNLocator(nbins=4,prune='upper',integer=True))
  for j,v in enumerate(vals):a.text(v+max(vals+[1])*.025,j,f'{v:,}',va='center',fontsize=8)
  fig.text(.06,.91,'a  TF evidence levels',weight='bold');fig.text(.26,.64,'First two counts are resource-specific; the third collapses concordant resources.',fontsize=6,color='#596970')
  b=fig.add_axes([.45,.16,.45,.41]);sel=d[d.both_resources_quality_concordant].sort_values('q_BH_corrected').drop_duplicates(['candidate_id','comparison','feature']).head(12)
  if sel.empty:sel=d[d.robust_BH].sort_values('q_BH_corrected').drop_duplicates(['candidate_id','comparison','feature']).head(12)
  if len(sel):
   label=[]
   for z in sel.itertuples():
    identity=(z.parent_interaction_raw.replace('|||','–')+' | ') if space=='ligand_receptor' else ''
    label.append(identity+z.sender_raw+' → '+z.receiver_raw+'\n'+short[z.comparison]+' | '+z.feature)
   y=np.arange(len(sel));b.hlines(y,sel.partial_rho_raw,sel.partial_rho_corrected,color='#a9b5bc',linewidth=2);b.scatter(sel.partial_rho_raw,y,facecolors='white',edgecolors=color,s=22,label='Raw');b.scatter(sel.partial_rho_corrected,y,c=color,s=17,label='Corrected');b.set(yticks=y,yticklabels=label,xlim=(-1,1),xlabel='Adjusted rank correlation');b.tick_params(axis='y',labelsize=6);b.invert_yaxis();b.axvline(0,color='#d9e0e4',lw=.7);b.legend(frameon=False,loc='lower right',bbox_to_anchor=(1,1.01),ncol=2,fontsize=7)
  else:b.axis('off');b.text(.5,.5,'No paired-BH TF coupling survived.\nCoverage and null results remain in the full tables.',ha='center',va='center',transform=b.transAxes)
  fig.text(.06,.59,'b  Selected TF relationships',weight='bold');fig.text(.06,.09,'Displayed rows prioritize the strict panel; if empty, paired-only rows are shown.\nSelection does not change BH families. Segments connect count layers; they are not confidence intervals.',fontsize=6,color='#596970')
  save(fig,n,('Cell–cell' if space=='cell_cell' else 'Ligand–receptor')+' receiver TF evidence','a, Resource-specific paired BH and quality-adjusted evidence, followed by distinct comparison/context/TF combinations supported by both resources and quality models. b, Selected associations shown as raw and corrected adjusted rank correlations. Both resources are correlated priors, not independent replication. All candidate sources and non-estimable hypotheses remain in full exports.')
 # Gene-module evidence is shown separately by space.
 fig=plt.figure(figsize=(7.205,8.27));en=pd.read_csv(R/'tables/Module_enrichment.csv.gz');legend=[]
 for row,(space,prefix) in enumerate([('cell_cell','CCI'),('ligand_receptor','LR')]):
  ax=fig.add_axes([.49,.57-row*.43,.42,.28]);d=pd.read_csv(R/'tables'/f'{prefix}_module_coupling_paired.csv.gz');d=d[d.robust_BH].sort_values('q_BH_corrected').head(8);y=np.arange(len(d));labs=[]
  for z in d.itertuples():
   context=z.parent_interaction_raw.replace(' -> ',' → ') if space=='cell_cell' else z.parent_interaction_raw.replace('|||','–')+' | '+z.sender_raw+' → '+z.receiver_raw
   labs.append(context+'\n'+short[z.comparison]+' | '+z.feature)
  if len(d):ax.scatter(d.partial_rho_corrected,y,color=COL[space],s=25);ax.set(yticks=y,yticklabels=labs,xlim=(-1,1));ax.invert_yaxis();ax.tick_params(axis='y',labelsize=6);ax.axvline(0,color='#d9e0e4',lw=.7)
  else:ax.axis('off');ax.text(.5,.5,'No paired-BH module association',ha='center',transform=ax.transAxes)
  ax.set_xlabel('Corrected adjusted rank correlation');fig.text(.06,.91-row*.43,('a  Cell–cell' if row==0 else 'b  Ligand–receptor')+' module associations',weight='bold')
 save(fig,3,'Receiver coexpression links remain space-specific','Top paired-BH module associations in each space, ranked within the complete BH family. Modules were learned from corrected recovered-cell pseudobulk expression, with fixed memberships projected into raw counts. Module labels do not themselves establish pathways; complete Reactome and TF-target enrichments, gene membership and hub stability are supplied separately.')
 # Summary shows each space with its own counts and a clear inference boundary.
 fig=plt.figure(figsize=(7.205,8.27))
 for j,space in enumerate(['cell_cell','ligand_receptor']):
  s=summary['spaces'][space];x=.07+j*.47;fig.text(x,.88,'Cell–cell space' if j==0 else 'Ligand–receptor space',color=COL[space],weight='bold',fontsize=11)
  lines=[f"{s['TF_contexts_both_resources_quality']:,} stringent TF associations",f"{s['gene_paired_BH']:,} paired gene associations",f"{s['module_paired_BH']:,} paired module associations",f"{s['Reactome_BH']:,} Reactome enrichment tests pass BH"]
  if j==1:lines.append(f"{s['program_paired_BH']:,} paired target-program associations")
  for i,t in enumerate(lines):fig.text(x,.81-i*.055,t,fontsize=8)
 fig.text(.07,.46,'How to interpret the updated downstream results',weight='bold',fontsize=11)
 notes=['Receiver programs were recomputed from updated cells. Stringent molecular TF links lack overlapping BH-supported TF-target gene links in the tested target panel.','A cellular route score does not identify a transmitting ligand. Molecular scores retain their sender and receiver context; native selection is flagged.','Receptor-to-TF paths are signed curated hypotheses. RNA expression, inferred TF activity and pathway enrichment do not demonstrate receptor engagement or causality.','Clinical selection and downstream testing use overlapping patients. BH applies within the stated follow-up families, not across the complete discovery process.','Therapy comparisons concern current inflammation during exposure; they are not prospective treatment-response tests.']
 y=.41
 for note in notes:
  t=textwrap.fill(note,95);fig.text(.07,y,t,fontsize=8,linespacing=1.4);y-=.045*(t.count('\n')+1)
 save(fig,4,'Updated downstream evidence and inference boundaries','Counts summarize different units of inference and cannot be compared as measures of biological importance. The two spaces remain separate. Strict TF requires raw/corrected BH agreement, quality-model agreement and concordance across CollecTRI and DoRothEA. Paths and modules are computational hypotheses.')
(R/'Figure_manifest.json').write_text(json.dumps(titles,indent=2));(R/'validation/Figure_bounds.json').write_text(json.dumps(bounds,indent=2));assert not any(x['outside_text'] for x in bounds),bounds
lines=['UPDATED-CELL DOWNSTREAM ANALYSES | BH FDR | 20 October 2026','',f"634,360 matched RNA-supported cells; 244 patients. {summary['checks_passed']} numerical and preservation checks passed.",'','CELL-CELL SPACE',json.dumps(summary['spaces']['cell_cell'],indent=2),'','LIGAND-RECEPTOR SPACE',json.dumps(summary['spaces']['ligand_receptor'],indent=2),'','SHARED RECEIVER CLINICAL TESTS',json.dumps(summary['receiver_clinical'],indent=2),'','INTERPRETATION','Candidates were selected from the updated native strict panel; prior patient-robust candidates were not imported. New downstream associations are same-cohort follow-ups, not independent validation. Both count layers and both TF resources are related measurements. Compare with baseline descriptively: cohorts, broad annotations, candidate sets, test families and coupling eligibility changed. No old downstream finding was transferred without recomputation.','', 'METHODS',json.dumps(json.loads((R/'Protocol.json').read_text()),indent=2)]
(R/'Results_and_methods.txt').write_text('\n'.join(lines),encoding='utf-8')
body='<h1>Updated-cell downstream gene networks and transcription factors</h1><p>634,360 cells · 244 patients · BH FDR · baseline preserved</p><p><a href="Results_and_methods.txt">Results and methods</a> · <a href="Updated_downstream_figures.pdf">Figure PDF</a> · <a href="Protocol.json">Full protocol</a></p>'
for s in ['cell_cell','ligand_receptor']:body+='<h2>'+s.replace('_',' ').title()+'</h2><pre>'+html.escape(json.dumps(summary['spaces'][s],indent=2))+'</pre>'
for a in titles:body+='<h2>'+html.escape(a['title'])+'</h2><img src="figures/Downstream_Figure_'+str(a['figure'])+'.png"><p>'+html.escape(a['legend'])+'</p>'
(R/'Report_and_figure_gallery.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Updated downstream results</title><style>body{max-width:1000px;margin:40px auto;padding:20px;font:16px/1.6 Arial;color:#24333b}img{max-width:100%}pre{white-space:pre-wrap;background:#f1f5f6;padding:20px}a{color:#087f8c}</style>'+body+'</html>',encoding='utf-8')
print('Four downstream figure plates and report generated',flush=True)
