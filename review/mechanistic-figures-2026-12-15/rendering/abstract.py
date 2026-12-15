import make as m
from make import *
from svg_ga import Svg
from PIL import Image
from xml.etree import ElementTree as ET
src=dat('s','ligand_receptor_all_eight_comparisons',usecols='comparison feature_id q_BH raw_q_BH both_layers_BH_same_direction display_effect n n_numerator n_denominator layer'.split())
u=src[(src.comparison==ep[2])&(src.layer=='corrected')]
hits=u[u.q_BH<=.05].sort_values('q_BH')
assert len(u)==5246 and len(hits)==3 and all(hits.display_effect>0) and all(hits.both_layers_BH_same_direction)
assert (hits.n_numerator==57).all() and (hits.n_denominator==30).all()
assert hits.feature_id.tolist()==['Monocyte|Monocyte|S100A8|CD36','Monocyte|Monocyte|S100A8|TLR4','Monocyte|Monocyte|S100A12|CD36']
ag=cc[(cc.comparison==ep[2])&(cc.feature_id=='Monocyte|Monocyte')].iloc[0]
assert ag.q_BH>.05 and ag.n==87 and ag.components==231
assert len(cc[cc.comparison==ep[2]])==36
print('Corrected q values', [f'{a:.4f}' for a in hits.q_BH],f'{ag.q_BH:.3f}')
purple='#5C3797';coral='#BD3D29';turq='#006F70';muted='#516476';lt='#A8BDCC'
def vec(p,fc,ec=None,lw=.4):
 a=m.C.beginPath()
 for i,com in enumerate(p):
  if i==0:a.moveTo(com[0],288-com[1])
  elif len(com)==2:a.lineTo(com[0],288-com[1])
  else:a.curveTo(*sum(([x,288-y] for x,y in zip(com[::2],com[1::2])),[]))
 a.close();pen(fc,ec,lw);m.C.drawPath(a,stroke=int(bool(ec)),fill=int(bool(fc)))
def protein(x,y,typ=0,sc=1):
 co='#C95C2F' if typ==0 else '#BF5D19'
 for j,(i,k) in enumerate([(-1.9,-.9),(1.9,.9)]):
  a=x+i*sc;b=y+k*sc;sz=2.72*sc
  poly([(a+sz*cos(t*.2)*(1+.12*sin(t*.6)),b+sz*sin(t*.2)*(1+.14*cos(t*.8))) for t in range(32)],['#F4AA79','#FED398'][j] if not typ else ['#E98A5D','#ECAB53'][j],co,.6*sc)
  curve([(a-1.8*sc,b+.5*sc),(a-.5*sc,b-.5*sc),(a-.4*sc,b+1.4*sc),(a+1.6*sc,b-.3*sc)],co,.58*sc)
def receptor(x,y,t,sc=1):
 # Illustrative distinct receptor silhouettes, cytoplasmic side to the right.
 if t=='CD36':
  for v in [-1,1]:ln(x-4*sc,y+v*2.35*sc,x+4.6*sc,y+v*2.35*sc,purple,1.3*sc)
  vec([(x-3*sc,y-2.2*sc),(x-5*sc,y-4*sc,x-8*sc,y-4.8*sc,x-10*sc,y-1.6*sc),(x-13*sc,y+3.2*sc,x-6*sc,y+5.1*sc,x-3*sc,y+2.2*sc)],'#B99BDF',purple,.8)
  curve([(x-8*sc,y-2.1*sc),(x-6.8*sc,y-1.8*sc),(x-7*sc,y+1.7*sc),(x-5*sc,y+1.8*sc)],purple,.69)
 else:
  ln(x-4*sc,y,x+5*sc,y,purple,1.55*sc)
  ell(x+5*sc,y,1.85*sc,2.1*sc,'#B79BD7',purple)
  curve([(x-3*sc,y),(x-10*sc,y+8*sc),(x-16*sc,y-4*sc),(x-6*sc,y-4*sc)],purple,3.45*sc)
  curve([(x-3*sc,y),(x-10*sc,y+8*sc),(x-16*sc,y-4*sc),(x-6*sc,y-4*sc)],'#BFABDF',2.06*sc)
  for a,b in [(-6,2),(-9,1.9),(-11,0),(-10,-2.8),(-7.3,-4)]:dot(x+a*sc,y+b*sc,.48*sc,purple)
def membrane(x,y0,y1,sc=1):
 for j in range(int((y1-y0)/(2*sc))+1):
  y=y0+j*2*sc
  for s in [-1,1]:
   xx=x+s*2.02*sc;ln(xx,y,x+.18*s*sc,y-.24*sc,'#64AEA3',.64*sc)
   dot(xx,y,.9*sc,'#429487')
def ig(x,y,r,co):
 for i in [-1,1]:
  ln(x+i*.63*r,y+4.6*r,x+i*.63*r,y+.43*r,co,1*r)
  ln(x+i*.63*r,y+.43*r,x+i*4.2*r,y-3.1*r,co,1.13*r)
  ln(x+i*2.71*r,y-3.76*r,x+i*1.15*r,y-2.12*r,'#9673BE',.95*r)
def smallarrow(x,y,up=1,r=1):
 co=coral if up else blue
 d=1 if up else -1
 poly([(x+a*r,y+d*b*r) for a,b in [(0,-4.8),(3.3,-.65),(1.27,-.65),(1.27,4),(-1.27,4),(-1.27,-.65),(-3.3,-.65)]],co)
def vessel():
 vec([(4,7),(29,1,53,12,81,5),(81,24),(51,31,31,20,4,26)],'#FDEEEE')
 for i in [0,19]:
  p=[(4,7+i),(29,1+i),(53,12+i),(81,5+i)]
  curve(p,'#EBAFA6',2.4);curve(p,'#C16E60',.55)
 for x,y in [(9,11),(21,21),(34,10),(48,23),(57,15),(72,20),(77,11)]:
  ell(x,y,4.25,2.3,'#E0776C','#B74F48',.42);ell(x,y,2.55,1.18,'#F4B5A8')
 for x,y,k,r in [(13,18,'B',4.5),(27,12.6,'T',5.1),(41,16.5,mono,6.88),(54.2,20.6,'NK',4.67),(66,12,'T',5.2)]:cell(x,y,k,r)
def draw():
 start('GA')
 vessel()
 mid(186,10,'634,360 single-cell blood transcriptomes',10.35,ink,True,w=195)
 mid(186,23,'244 participants    87 UC   127 CD   30 controls',9,sub,w=195)
 mid(63,38,'Cell–cell interactome',10.9,turq,True,w=110)
 mid(203,38,'Ligand–receptor interactome',10.8,purple,True,w=153)
 ln(6,46,119,46,turq,1.22);ln(125,46,282,46,purple,1.22)
 mid(144,55,'Shared immune recognition changes in UC and CD vs controls',9.65,ink,True,w=276)
 for i,(k,t,l) in enumerate([('B','T','B → T'),(mono,'NK','Mono → NK')]):
  yy=69+i*16.75
  cells(29,yy,k,t,6.34,28)
  smallarrow(56,yy,not i,.85);txt(63,yy,l,8.8,blue if i else coral,True,w=56)
 ln(122,62,122,92,g,.8)
 cell(139,76,mono,9.3);cell(266,76,'B',10)
 glycan(245,77,.94)
 ln(252,80,256,80,slate,.8)
 mid(194,66,'Monocyte → B cell',8,sub)
 smallarrow(157,77,True,.9);txt(164,77,'ST6GAL1–CD22',9.6,coral,True,w=70)
 mid(194,88,'Glycan recognition',7.85,purple,True,w=111)
 # Central UC comparison. Molecular evidence and aggregate evidence use their own full families.
 rect(4,97,280,87,'#F1F7F7',None,rad=6.5)
 txt(10,106,'Monocyte S100 signatures distinguish active UC',9.5,ink,True,w=200)
 mid(247,102.7,'57 active',7.6,sub,True);mid(247,110.2,'30 inactive',7.6,sub,True)
 ln(11,114,277,114,'#B8CFD1',.63)
 mid(55,123,'Monocyte → monocyte',8.25,turq,True,w=95)
 poly([(85,138),(117,129),(117,174),(85,151)],'#DBE9EB')
 ln(85,138,117,129,'#7DA9AB',.65,[2,1.6]);ln(85,151,104,164.7,'#7DA9AB',.65,[2,1.6])
 ell(54,144,36.4,15.8,paper,'#6DA8AD',.85)
 cells(54,144,mono,mono,10.7,37,turq)
 mid(54,167.6,'No significant change',8.15,sub,True,w=91)
 mid(54,177.4,'Aggregate BH q = %.3f'%ag.q_BH,7.85,sub)
 mid(198,123,'Three significantly higher S100 scores',9.15,purple,True,w=162)
 membrane(140,131,174,1)
 for i,r in enumerate(hits.itertuples()):
  yy=137.6+15.1*i
  protein(110,yy,int('A12' in r.feature_id),.97)
  ln(117,yy,125,yy,'#8998A9',.9,[1.9,1.65])
  receptor(140,yy,r.feature_id.split('|')[-1])
  smallarrow(155,yy,1,.93)
  txt(162,yy,pair(r.feature_id),8.8,ink,True,w=65)
  rect(230,yy-5.85,48,11.7,purple,None,rad=3.4)
  mid(254,yy,f'q = {r.q_BH:.4f}',8.15,paper,True,w=44)
 mid(198,178.9,'All three pass full-family BH at q < 0.05',8.05,purple,True,w=164)
 mid(144,192,'Myeloid–lymphocyte remodeling accompanies active CD',9.8,ink,True,w=275)
 for i,(k,t,l) in enumerate([('B',my,'B → myeloid family'),(my,tn,'Myeloid → T/NK family')]):
  yy=204+13.8*i;cells(24,yy,k,t,5.65,21)
  smallarrow(46,yy,1,.79);txt(51,yy,l,7.95,coral,True,w=85)
 for i,(t,l) in enumerate([('NK','IL15–IL2RB'),('T','HMGB1–CXCR4')]):
  yy=204+13.8*i;cells(162,yy,mono,t,5.75,22,vio)
  smallarrow(188,yy,i,.81);txt(195,yy,l,8.6,coral if i else blue,True,w=82)
 ln(139,198,139,224,g,.7)
 ln(6,227,282,227,gr,.72)
 mid(144,235,'Recruitment, regulation and adhesion in biologic non-response',9.35,ink,True,w=276)
 for i,(drug,target,s1,s2,theme) in enumerate([('Anti-TNF','TNF','No significant cell pair','HMGB1–CXCR4','Recruitment'),('Vedolizumab','α4β7','No significant cell pair','TGFB1–TGFBR1','Regulation'),('Ustekinumab','IL-12/23','↑ NK→Mono, Mono→T','ICAM3–ITGAL','Adhesion')]):
  x=[49,143,238][i]
  ig(x-33,249,1.22,purple)
  mid(x+5,245.7,drug,8.7,ink,True)
  mid(x+5,254.3,target+' blockade',7.85,sub)
  mid(x,263.4,s1,7.9,turq,True,w=88)
  smallarrow(x-34,272.4,i!=1,.73);mid(x+3,272.4,s2,8.02,blue if i==1 else coral,True)
  mid(x,281.1,theme,7.9,purple,True)
  if i<2:ln([96,190][i],243,[96,190][i],284,g)
 end()

def build_abstract():
 draw()
 old=canvas.Canvas
 try:
  canvas.Canvas=Svg
  draw()
 finally:
  canvas.Canvas=old
