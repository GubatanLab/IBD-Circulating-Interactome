from make import *
from abstract import build_abstract
from concurrent.futures import ThreadPoolExecutor
from PIL import Image
from xml.etree import ElementTree as ET
import shutil,zipfile,html
def render(n):
 file=F/(n+'.pdf')
 dst=P/n
 arg=['-r','300'] if n=='GA' else ['-scale-to','1536']
 subprocess.run(['pdftoppm','-png','-singlefile',*arg,str(file),str(dst)],check=True)
 if n=='GA':
  subprocess.run(['pdftoppm','-tiff','-tiffcompression','lzw','-r','300','-singlefile',str(file),str(O/'Graphical_abstract_300dpi')],check=True)
 subprocess.run(['pdftoppm','-png','-singlefile','-scale-to','520',str(file),'review/'+n],check=True)
 return str(file)
def audit():
 log=[]
 for m in [0,1]:
  df=cc if m==0 else dat('s','ligand_receptor_all_eight_comparisons',usecols='layer comparison feature_id q_BH display_effect both_layers_BH_same_direction n'.split()).query("layer=='corrected'")
  for i,e in enumerate(ep):
   b=df[df.comparison==e];r=sm.iloc[i+8*m];s=b[b.q_BH<=.05]
   assert len(b)==b.feature_id.nunique()==r.tests
   assert len(s)==r.significant and s.both_layers_BH_same_direction.sum()==r.paired
   assert sum(s.display_effect>0)==r.higher_disease_or_inflamed and sum(s.display_effect<0)==r.lower_disease_or_inflamed
   assert b.n.min()==r.n_min and b.n.max()==r.n_max
   log.append(dict(comparison=nn[i],space=r.space,eligible=len(b),discoveries=len(s),higher=sum(s.display_effect>0),lower=sum(s.display_effect<0),paired=sum(s.both_layers_BH_same_direction)))
  ref=df.set_index(['comparison','feature_id'])
  for k,v in ([('p','Figure_1_primary_heatmap'),('p','Figure_3_primary_heatmap')] if not m else [('p','Figure_2_primary_heatmap'),('p','Figure_4_primary_heatmap'),('s','S5_expanded_context_atlas'),('t','Figure_5_heatmap'),('t','Figure_5_patient_effects'),('v','Figure_S8_shared_context_examples')]):
   b=dat(k,v).dropna(subset=['q_BH']).set_index(['comparison','feature_id'])
   for key in ['display_effect','q_BH','n']:assert np.allclose(b[key].values,ref.loc[b.index,key].values,atol=1e-14,rtol=1e-8),(k,v,key)
  b=stats[stats.figure.isin([1,3] if m==0 else [2,4])].set_index(['comparison','feature_id'])
  assert np.allclose(b.q_BH,ref.loc[b.index,'q_BH'])
 pd.DataFrame(log).to_csv(O/'Checked_families.csv',index=False)
 print('All 16 primary families and plotted context checks passed')
def export():
 build_abstract()
 with ThreadPoolExecutor(4) as pool:list(pool.map(render,names))
 with Image.open(O/'Graphical_abstract_300dpi.tif') as im:
  print('TIFF',im.size,im.info['dpi']);assert im.size==(1200,1200) and im.info['dpi'][0]==300
 out=PdfWriter()
 for n in names:
  a=PdfReader(F/(n+'.pdf'));assert len(a.pages)==1
  p=a.pages[0];b=p.mediabox
  assert abs(float(b.width)-(288 if n=='GA' else 174*mm))<.01 and abs(float(b.height)-(288 if n=='GA' else 195*mm))<.01
  for kk,ff in p['/Resources']['/Font'].get_object().items():
   assert '/FontFile2' in ff.get_object()['/FontDescriptor'],(n,kk)
  txt=p.extract_text()
  if n!='GA':
   assert 'Figure '+n in txt and titles[n][0] in txt,(n,txt[:150])
  else:
   for term in ['ST6GAL1','0.0036','0.0167','0.0359','0.983','57 active','30 inactive','S100 scores','full-family BH']:assert term in txt,term
  if n=='GA':assert all(s.text in txt for s in ET.parse(O/'Graphical_abstract_editable.svg').getroot().findall('{*}text'))
  out.add_page(p);out.add_outline_item('Graphical abstract' if n=='GA' else 'Figure '+n+'. '+titles[n][0],len(out.pages)-1)
 out.add_metadata({'/Title':'IBD circulating interactome | Graphical abstract, main and supplementary figures | Preview'})
 file=O/'IBD_Interactome_Mechanistic_Figures.pdf';out.write(file)
 assert len(PdfReader(file).pages)==18
 print('Verified',file)
 headings=['Graphical abstract']+[titles[n][0] for n in names[1:]]
 text=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>IBD interactome · Review set</title><style>body{margin:0;background:#f2f6f8;color:#172f43;font:16px Arial}header{padding:1em 5%;position:sticky;top:0;background:white;box-shadow:0 1px 4px #17374820}a{color:#006f70;text-decoration:none;padding:.3em;display:inline-block}section{margin:2em auto;max-width:1100px;scroll-margin-top:8em}img{display:block;width:100%;background:white;box-shadow:0 1px 10px #17374811}h2{font-size:18px}h2 a{float:right;font-size:15px}h2{padding:0 12px}#GA{max-width:760px}</style><header><b>IBD interactome &nbsp; / &nbsp; Preview</b> &nbsp; <a href="IBD_Interactome_Mechanistic_Figures.pdf">All figures (PDF)</a> &nbsp;']
 text+=['<a href="#'+n+'">'+n+'</a>' for n in names]+['</header>']
 for n,t in zip(names,headings):
  text.append(f'<section id="{n}"><h2><a href="figures/{n}.pdf">Open PDF</a>{n} &nbsp; {t}</h2><a href="preview/{n}.png"><img loading="lazy" src="preview/{n}.png" alt="{t}"></a></section>')
 (O/'Gallery.html').write_text('\n'.join(text)+'</html>',encoding='utf-8')

if __name__=='__main__':
 audit()
 build()
 export()
