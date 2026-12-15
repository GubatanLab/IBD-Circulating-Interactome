"""Figures based on frozen clinical contrasts and saved receiver and prediction models."""
from titles import titles
from source import *
import math,sys,subprocess,io,hashlib,json, itertools
from math import sin,cos,pi
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import ImageReader
from reportlab.lib.units import mm
from pypdf import PdfReader,PdfWriter
fonts=Path(os.environ.get("IBD_ARIAL_DIR", "C:/Windows/Fonts"))
for fam,n in [('A','arial'),('B','arialbd')]:
 fm.registerFont(TTFont(fam,str(fonts/(n+'.ttf'))))
O=Path('output');P=O/'preview';F=O/'figures'
for z in [O,P,F,Path('review')]:z.mkdir(exist_ok=True)
ink='#172F43';sub='#455D70';slate='#6D8193';gr='#B6C7D2';paper='#FFFFFF';g='#DAE4E9';pale='#F0F5F7'
teal='#006F70';vio='#6942A1';red='#C14832';blue='#176BA6';amber='#A96C16'
nn=['UC diagnosis','CD diagnosis','Active UC','Active CD','Anti-TNF','Vedolizumab','Ustekinumab','Pooled']
drugs=nn[4:]; cshort=['UC','CD','UC','CD','αTNF','Vedo','Uste','Pool']
sm=dat('s','All_eight_summary');ep=sm.comparison.tolist()[:8]
cc=dat('s','cell_cell_all_eight_comparisons').query("layer=='corrected'").copy()
met=dat('s','Supervised_metrics').query("layer=='corrected'").copy()
stats=dat('p','Selected_patient_examples_original_statistics')
pts=dat('p','Plotted_patient_measurements')
th=dat('t','Figure_5_patient_effects')
tp=dat('t','Figure_5_patient_scores')
mono='Monocyte';my='Mononuclear_myeloid';tn='T_NK_lymphocyte';dc='Dendritic_like'
celltypes=['B','T','NK',tn,mono,my,dc]
short={'B':'B','T':'T','NK':'NK',tn:'T/NK f.',mono:'Mono',my:'Myel. f.',dc:'DC-like'}
long={**short,tn:'T/NK family',my:'Myeloid family',mono:'Monocyte'}
def route(f,full=False):
 return ' → '.join((long if full else short)[j] for j in f.split('|')[:2])
def pair(f):return '–'.join(f.split('|')[2:])
def q(v):
 return (f'{v:.1e}'.replace('e-0','e−').replace('e-','e−') if v<.001 else f'{v:.4f}' if v<.1 else f'{v:.3f}').replace('0.','0.',1)
def val(v,d=2):return f'{v:+.{d}f}'.replace('-','−')
def ci(r,d=2):return (f'{r.display_effect:+.{d}f}  [{r.display_CI95_low:.{d}f}, {r.display_CI95_high:.{d}f}]').replace('-','−')
def sign(v):return red if v>0 else blue
def col(s):return HexColor(s)
def rgb(c):return tuple(bytes.fromhex(c[1:]))
def mix(a,b,t):
 t=min(1,max(0,t));return '#'+''.join('%02x'%round(x*(1-t)+y*t) for x,y in zip(rgb(a),rgb(b)))
def dv(v,lim=2):return mix('#F8F9FA','#B43E2F' if v>0 else '#155D9A',(abs(v)/lim)**.84)
def fg(bg):return paper if sum(x*y for x,y in zip(rgb(bg),[.25,.62,.13]))<148 else ink
def txt(x,y,s,size=7,c=ink,b=False,a='l',w=None,back=None,rot=0):
 s=str(s);font='B' if b else 'A';ww=fm.stringWidth(s,font,size)
 if w and ww>w:
  size=max(6,size*w/ww);ww=fm.stringWidth(s,font,size)
  if ww>w+.45:print('wide',num,s, round(ww,1),w)
 left=x-ww*{'l':0,'c':.5,'r':1}[a]
 if not rot:
  if left<0 or left+ww>W0 or y-.5*size<0 or y+size*.5>H:print('bounds',num,s,round(left),round(left+ww),y)
  boxes.append([left,y-size*.48,left+ww,y+size*.45,s])
  if back:rect(left-1.6,y-size*.62,ww+3.2,size*1.24,back)
 C.saveState();C.translate(x,H-y);C.rotate(rot);C.setFillColor(col(c));C.setFont(font,size)
 C.drawString(left-x,-.33*size,s);C.restoreState()
def mid(x,y,s,*args,**kw):txt(x,y,s,*args,a='c',**kw)
def right(x,y,s,*args,**kw):txt(x,y,s,*args,a='r',**kw)
def pen(fc,ec,lw):
 if fc:C.setFillColor(col(fc))
 if ec:C.setStrokeColor(col(ec));C.setLineWidth(lw)
def rect(x,y,w,h,fc,ec=None,lw=.65,rad=0):
 pen(fc,ec,lw)
 if rad:C.roundRect(x,H-y-h,w,h,rad,stroke=int(bool(ec)),fill=int(bool(fc)))
 else:C.rect(x,H-y-h,w,h,stroke=int(bool(ec)),fill=int(bool(fc)))
def dot(x,y,r,fc,ec=None,lw=.6):
 pen(fc,ec,lw);C.circle(x,H-y,r,stroke=int(bool(ec)),fill=int(bool(fc)))
def ell(x,y,rx,ry,fc,ec=None,lw=.6):
 pen(fc,ec,lw);C.ellipse(x-rx,H-y-ry,x+rx,H-y+ry,stroke=int(bool(ec)),fill=int(bool(fc)))
def ln(x,y,x1,y1,c=g,lw=.65,dash=None):
 pen(None,c,lw)
 if dash:C.setDash(dash)
 C.line(x,H-y,x1,H-y1)
 if dash:C.setDash([])
def poly(pts,fc,ec=None,lw=.5,closed=True):
 pen(fc,ec,lw);p=C.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
 for x,y in pts[1:]:p.lineTo(x,H-y)
 if closed:p.close()
 C.drawPath(p,stroke=int(bool(ec)),fill=int(bool(fc)))
def dia(x,y,r,fc,ec=None):poly([(x-r,y),(x,y-r),(x+r,y),(x,y+r)],fc,ec)
def arrow(x,y,x1,y1,c=teal,lw=1,k=3.5):
 a=math.atan2(y1-y,x1-x);ln(x,y,x1-cos(a)*k*.72,y1-sin(a)*k*.72,c,lw)
 poly([(x1,y1),(x1-k*cos(a-.5),y1-k*sin(a-.5)),(x1-k*cos(a+.5),y1-k*sin(a+.5))],c)
def curve(p,c,lw=.65,dash=None):
 pen(None,c,lw)
 if dash:C.setDash(dash)
 C.bezier(*sum(([x,H-y] for x,y in p),[]))
 if dash:C.setDash([])
def cell(x,y,k,r=10):
 if k in (my,tn):
  cell(x-r*.37,y-r*.16,mono if k==my else 'T',r*.76)
  cell(x+r*.4,y+r*.25,'my2' if k==my else 'NK',r*.7)
  return
 co,cy,nu={'B':('#256AAA','#C5E4FC','#538CCB'),'T':('#00796F','#BCEDDB','#369F8E'),'NK':('#764298','#E7D5F6','#9865BC'),mono:('#A75824','#FFDFB5','#CB7942'),'my2':('#9F6A28','#F0DEAF','#C2944A'),dc:('#91702B','#FBDEA3','#C78C4C')}[k]
 t=max(.5,.058*r);C.saveState();C.setLineCap(1);C.setLineJoin(1)
 def u(a,h):return (x+r*h*cos(a),y+r*h*sin(a))
 if k in (mono,'my2',dc):
  p=C.beginPath()
  for i in range(120):
   a=i*pi/60;xx,yy=u(a,.965+.038*sin(7*a)+.02*cos(12*a))
   (p.lineTo if i else p.moveTo)(xx,H-yy)
  p.close();pen(cy,co,t);C.drawPath(p,fill=1,stroke=1)
  p=C.beginPath();p.moveTo(x+.35*r,H-y+.61*r)
  for vals in [[-.36,-.98,-.98,-.25,-.56,.4],[-.36,.76,.26,.83,.39,.47],[.48,.2,.08,.26,.13,-.02],[.18,-.26,.77,-.3,.35,-.61]]:
   p.curveTo(*sum(([x+r*a,H-y-r*b] for a,b in zip(vals[::2],vals[1::2])),[]))
  p.close();pen(nu,co,t*.64);C.drawPath(p,fill=1,stroke=1)
  for i in range(7):
   a=-.61+i*.25;dot(*u(a,.55+.21*(i%2)),r*.051,co)
 else:
  dot(x,y,r,cy,co,t)
  if k=='NK':
   ell(x-r*.19,y-r*.06,r*.52,r*.65,nu,co,t*.65)
   for i in range(10):dot(*u(-1.16+i*.244,.55+.20*(i%2)),r*.077,'#754497')
  else:
   dot(x-r*.045,y+r*.04,r*.676,nu,co,t*.58)
   for j in range(7 if k=='B' else 10):
    a=pi*2*j/(7 if k=='B' else 10)-.15
    if k=='B':
     ln(*u(a,.89),*u(a,1.10),co,t)
     for b in [-.1,.1]:ln(*u(a,1.1),*u(a+b,1.22),co,t)
    else:ln(*u(a,.92),*u(a+.035,1.09),co,t)
  for a in [.26,1.84,2.6,4.8]:dot(*u(a,.81),r*.041,co)
 C.restoreState()
def cells(x,y,k,j,r=9,gap=53,co=teal):
 cell(x-gap/2,y,k,r);cell(x+gap/2,y,j,r)
 arrow(x-gap/2+r*1.37,y,x+gap/2-r*1.37,y,co,1.25,4.5)
def glycan(x,y,r=1):
 for i,(x0,y0,x1,y1) in enumerate([(0,7,0,0),(0,0,-5,-4),(0,0,5,-4),(-5,-4,-5,-9),(5,-4,9,-8)]):
  ln(x+x0*r,y+y0*r,x+x1*r,y+y1*r,sub,r*.83)
 for j,(u,v) in enumerate([(0,5),(0,0),(-5,-4),(5,-4),(-5,-9),(9,-8)]):
  if j<2:rect(x+(u-1.4)*r,y+(v-1.4)*r,2.8*r,2.8*r,blue)
  elif j<4:dot(x+u*r,y+v*r,1.7*r,'#D59F2D')
  else:dia(x+u*r,y+v*r,2.1*r,vio)
def start(id,co=teal,title='',kicker=''):
 global C,W0,H,boxes,num,ac
 num=str(id);boxes=[];ac=co
 if num!='GA':title=titles[num][0]
 W0,H=(288,288) if num=='GA' else (174*mm,195*mm)
 C=canvas.Canvas(str(F/(num+'.pdf')),pagesize=(W0,H),pageCompression=1,initialFontName='A')
 C.setTitle('IBD circulating interactome | '+ ('Graphical abstract' if num=='GA' else 'Figure '+num+' | '+title))
 C.setAuthor('IBD interactome study | Figure preview')
 if id!='GA':
  txt(8,11,'Figure '+num,9.8,co,True,w=51)
  ln(63,5,63,17,mix(co,paper,.35),.85)
  length=fm.stringWidth(title,'B',11.2)
  assert length<=411,(num,title,length)
  txt(70,11,title,11.2,ink,True)
  label={'CELL–CELL':'Cell–cell','LIGAND–RECEPTOR':'Ligand–receptor','SECONDARY BH':'Secondary BH','STUDY DESIGN':'Cohort'}[kicker]
  room=485-70-length-6
  if fm.stringWidth(label,'B',7.05)<=room:right(485,11,label,7.05,co,True)
  ln(8,22,485,22,co,1)
def end():
 for i,(x,y,x1,y1,s) in enumerate(boxes):
  for a,b,d,e,m in boxes[:i]:
   if min(x1,d)-max(x,a)>.4 and min(y1,e)-max(b,y)>.7:print('text',num,round(x),round(y),s,'vs',m)
 C.showPage();C.save()
def panel(ch,s,x,y,w,c=None):
 c=c or ac
 txt(x,y,ch,10.5,c,True);txt(x+14,y,s,8.65,ink,True,w=w-14)
def bar(x,y,w,h,b,n,j,co):
 rect(x,y,w,h,'#E6ECF0');rect(x,y,w*b/n,h,mix(paper,co,.41))
 if j:rect(x,y,w*j/n,h,co)
def hatch(x,y,w,h):
 rect(x,y,w,h,'#E8EDF1')
 for z in np.arange(2,w+h,4):
  a=max(0,z-h);b=min(w,z);ln(x+a,y+z-a,x+b,y+z-b,'#B9C8D2',.5)
def heat(x,y,w,h,row,lab=False,mark=False):
 x+=.42;y+=.42;w-=.84;h-=.84
 if row is None or pd.isna(row.display_effect):hatch(x,y,w,h);return
 v=row.display_effect;s=row.q_BH<=.05;b=row.both_layers_BH_same_direction;bg=dv(v)
 rect(x,y,w,h,bg,ink if b else None,.85)
 if lab:mid(x+w/2-(1 if s else 0),y+h/2,val(v),6.3,fg(bg),s,w=w-4)
 if s:dot(x+w-2.55 if lab else x+w/2,y+2.5 if lab else y+h/2,1.22 if lab else 1.66,fg(bg))
 if mark:dia(x+2.9,y+h*.5,1.95,teal)
def scale(x,y,w=48,lim=2):
 for j in range(48):rect(x+j*w/48,y-2.8,w/48+.05,5.6,dv(j-23.5,23.5))
 right(x-3,y,'−'+str(lim),6.4,sub);txt(x+w+3,y,'+'+str(lim),6.4,sub)
def key(y,x=9):
 txt(x,y,'Standardized effect',6.5,sub,True);scale(x+79,y,42)
 dot(x+149,y,1.75,ink);txt(x+155,y,'Full-family BH q ≤ 0.05',6.5,sub)
 rect(x+234,y-3.25,10,6.5,paper,ink,.9);txt(x+248,y,'BH in both layers, same sign',6.45,sub)
 hatch(x+362,y-3.3,11,6.6);txt(x+377,y,'Untested',6.45,sub)
def rule(y):ln(8,y,485,y,g,.75)
def axes(x,y,w,h,xx,yy,xt,yt,xlab=None,ylab=None,zero=True):
 X=lambda a:x+w*(a-xx[0])/(xx[1]-xx[0]);Y=lambda a:y+h-h*(a-yy[0])/(yy[1]-yy[0])
 for v in xt:
  if zero and v==0:ln(X(v),y,X(v),y+h,gr,.6,[2,2])
  mid(X(v),y+h+6.6,f'{v:g}'.replace('-','−'),6.25,sub)
 for v in yt:
  if zero and v==0:ln(x,Y(v),x+w,Y(v),gr,.6,[2,2])
  right(x-4,Y(v),f'{v:g}'.replace('-','−'),6.25,sub)
 ln(x,y,x,y+h,slate,.58);ln(x,y+h,x+w,y+h,slate,.58)
 if xlab:mid(x+w*.5,y+h+16,xlab,6.7,sub,True)
 if ylab:mid(x-20,y+h*.5,ylab,6.7,sub,True,rot=90)
 return X,Y
def cloud(X,Y,xs,ys,r,c,opacity=.55):
 C.saveState();C.setFillColor(col(c));C.setFillAlpha(opacity)
 for x,y in zip(xs,ys):C.circle(X(x),H-Y(y),r,fill=1,stroke=0)
 C.restoreState()
def rowheat(x,y,w,h,v,limit=.8,outlined=False,lab=None):
 bg=dv(v,limit);rect(x+.5,y+.5,w-1,h-1,bg,ink if outlined else None,.85)
 mid(x+w*.5,y+h*.5,lab or val(v),6.85,fg(bg),outlined,w=w-2)
def net(x,y,c=vio,k=1):
 for a,b in [(0,1),(0,2),(2,3),(2,4),(0,4)]:
  pts2=[(0,0),(-6,-5),(-6,6),(4,8),(7,-3)]
  ln(x+pts2[a][0]*k,y+pts2[a][1]*k,x+pts2[b][0]*k,y+pts2[b][1]*k,c,.85)
 for i,(a,b) in enumerate(pts2):dot(x+a*k,y+b*k,k*(2.5 if not i else 1.8),c if not i else mix(c,paper,.71),c)


def pat(n,y1,y2):
 # Horizontal patient-level score strips with the adjusted estimate printed separately.
 a=th if n==5 else stats[stats.figure.eq(n)]
 if n==5:a=a.iloc[[0,4,1,5,2,6,3,7]]
 data=tp if n==5 else pts
 ann=dat('p','Endpoint_expression_medians')
 h=(y2-y1)/len(a)
 m1,m2=[(1,2.5),(0,4),(1,3),(0,8),(0,7)][n-1]
 x,w=157,130
 ax=lambda v:x+w*(v-m1)/(m2-m1)
 txt(10,y1-8,'Group',6.55,sub,True);txt(61 if n==5 else 36,y1-8,'Sender → receiver' if n in [1,3] else 'Molecular context',6.55,sub,True)
 for t in [m1,(m1+m2)/2,m2]:
  mid(ax(t),y1-8,f'{t:g}',6.3,sub)
  ln(ax(t),y1,ax(t),y2,g,.5)
 mid(309,y1-8,'n',6.45,sub,True);mid(370,y1-8,'Effect [95% CI]',6.55,sub,True)
 mid(425,y1-8,'BH q',6.55,sub,True);mid(467,y1-8,('Pairs' if n in [1,3] else 'Medians' if n==4 else 'Route'),6.55,sub,True)
 for i,r in enumerate(a.itertuples()):
  y=y1+(i+.5)*h;z=data[(data.feature_id==r.feature_id)&(data.comparison==r.comparison)]
  assert len(z)==r.n,(r,len(z))
  if i:ln(8,y-h*.5,485,y-h*.5,gr if (n!=4 and i%2==0) or (n==4 and i==3) else g,.55)
  c=sign(r.display_effect) if r.q_BH<=.05 else sub
  lab=nn[ep.index(r.comparison)] if n==5 else r.comparison[:2]
  txt(10,y,lab,6.95,ink,True,w=47 if n==5 else 24)
  if n==5:txt(61,y,pair(r.feature_id),6.95,c,True,w=87)
  elif n in [1,3]:txt(36,y,route(r.feature_id,True),7.1,c,True,w=113)
  elif n==4:txt(34,y,pair(r.feature_id),6.85,c,True);txt(99,y,route(r.feature_id),6.2,sub,w=51)
  else:txt(34,y,pair(r.feature_id),7.2,c,True)
  labels=['Control',lab] if n in [1,2] else ['Noninflamed','Inflamed']
  for j,k in enumerate(labels):
   v=z[z.group==k].score.values;assert len(v)>0 and min(v)>=m1 and max(v)<=m2,(n,k,min(v),max(v))
   dy=min(4.1,h*.22);yy=y+(-dy if not j else dy)
   rng=np.random.default_rng(5300+n*10+i*2+j);d=rng.uniform(-dy*.69,dy*.69,len(v))
   cloud(ax,lambda a:a,v,d+yy,1.0 if n==5 else 1.13,'#879DAD' if j==0 else '#253E57',.63)
   xx=ax(np.median(v));ln(xx,yy-dy*.82,xx,yy+dy*.82,paper,2.3);ln(xx,yy-dy*.82,xx,yy+dy*.82,'#071517',1.25)
   mid(309,yy,len(v),6.35,slate if j==0 else ink,j==1)
  mid(370,y,ci(r),6.85,ink,r.q_BH<=.05,w=86)
  mid(425,y,q(r.q_BH),6.65,c,r.q_BH<=.05,w=31)
  if n in [1,3]:mid(467,y,r.components,6.85,sub)
  elif n==4:
   b=ann[(ann.comparison==r.comparison)&(ann.feature_id==r.feature_id)].set_index('group').loc[labels]
   for j,l in enumerate(['ligand','receptor']):mid(467,y-3.45+j*6.9,l[0].upper()+' '+('→'.join(f'{f:.1f}' for f in b[l+'_median'])),6.25,sub,w=39)
  else:mid(464,y,route(r.feature_id),6.2,sub,w=44)
def pathead(n,y):
 panel('D' if n==5 else 'C','Patient scores',8,y,115)
 for x,l,c in [(121,'Controls' if n<3 else 'Inactive','#889DAC'),(180,'UC or CD' if n<3 else 'Active',ink)]:
  dot(x,y,2,c);txt(x+6,y,l,6.65,sub)
 ln(239,y-3,239,y+3,ink,1.3);txt(244,y,'Median',6.55,sub)
 right(485,y,'L / R   ligand / receptor RNA' if n==4 else 'Adjusted standardized effects   ·   pointwise HC3 intervals',6.6,sub)
def gain(x,y,n):
 space='cell_cell' if n in [1,3] else 'ligand_receptor'
 z=met[met.space==space];off=0 if n<3 else 2
 panel('E','Prediction beyond clinical features and composition',x,y,485-x)
 mid(x+73,y+15,'AUROC',7,sub,True);mid(x+175,y+15,'Ridge gain  [95% CI]',7,sub,True)
 X=lambda v:x+24+(v-.34)/.68*94
 G=lambda v:x+138+(v+.1)/.29*86
 for xx in [X(.5),G(0)]:ln(xx,y+22,xx,y+55,slate,.55,[2,2])
 for i in range(2):
  yy=y+30+i*18;df=z[z.endpoint==ep[off+i]].set_index('model');r=df.loc['ridge_combined'];s=df.loc['rbf_svm_combined']
  txt(x+1,yy,['UC','CD'][i],7,ink,True);ln(X(r.AUC_low),yy,X(r.AUC_high),yy,ac,1.15)
  dot(X(r.AUROC),yy,2.65,ac if r.q_BH<=.05 else paper,ac)
  rect(X(s.AUROC)-1.9,yy-6,3.8,3.8,paper,sub,.8);dia(X(r.baseline_AUROC),yy+4.1,2.6,slate)
  ln(G(r.delta_low),yy,G(r.delta_high),yy,ac,1.12);dia(G(r.delta_AUROC),yy,3,ac if r.delta_low>0 else paper,ac)
  mid(x+179,yy-5.7,val(r.delta_AUROC,3),6.3,ac,True,back=paper)
 for v in [.5,.75,1]:mid(X(v),y+62,f'{v:g}',6.2,sub)
 for v in [-.1,0,.1]:mid(G(v),y+62,f'{v:g}',6.2,sub)
 for i,(name,m) in enumerate([('Ridge','o'),('SVM','s'),('Benchmark','d')]):
  xx=x+5+52*i;yy=y+77
  if i==0:dot(xx,yy,2.4,ac)
  if i==1:rect(xx-2,yy-2,4,4,paper,sub)
  if i==2:dia(xx,yy,2.7,slate)
  txt(xx+6,yy,name,6.45,sub)
 if n!=4:
  mid(x+114,y+94,['Only the CD gain interval excludes zero.','Both diagnostic gain intervals exclude zero.','Both gain intervals cross zero.'][n-1],7.2,ac,True,w=227)
  mid(x+114,y+107,'Intervals condition on the fitted patient predictions.',6.5,sub)
 else:
  a=dat('a','Figure_4_focal_feature_folds').coefficient.values*1000
  txt(x,y+91,'UC   S100A8–TLR4',6.7,vio,True);txt(x,y+102,'Top 10 in 15/15 fits',6.4,sub)
  for i,b in enumerate(a):rect(x+90+i*8.75,y+108-b*1.85,5.8,b*1.85,vio)
  ln(x+88,y+108,x+223,y+108,gr);mid(x+156,y+115,'15 fits    ·    β × 1,000    (1.47–10.30)',6.25,sub)
def below(n,y):
 rule(y-10);gain(252,y,n);ln(244,y-2,244,546,g,.75)
 if n==1:
  panel('D','CD   ·   NK-cell E2F4 footprint',8,y,232)
  df=dat('d','Figure_1_E2F4')
  txt(10,y+15,'Native routes   ·   156 participants per route',7,sub)
  mid(133,y+28,'Adjusted rank correlation',6.5,sub,True);mid(219,y+28,'BH q',6.6,sub,True)
  for j,r in enumerate(df.itertuples()):
   yy=y+43+j*18;txt(10,yy,route(r.sender_raw+'|NK'),7.2,ink,True)
   X=lambda v:73+(v+.65)*205
   ln(73,yy,196,yy,g);ln(X(r.partial_rho_raw),yy,X(r.partial_rho_corrected),yy,teal,1.2)
   dot(X(r.partial_rho_raw),yy,2.6,paper,teal,1)
   dot(X(r.partial_rho_corrected),yy,2.6,teal)
   mid(219,yy,q(r.q_BH_corrected),6.7,sub)
  for v in [-.6,-.4,-.2,0]:
   if X(v)<204:mid(X(v),y+91,f'{v:g}',6.45,sub)
  dot(45,y+106,2.4,paper,teal,.85);txt(51,y+106,'Raw',6.7,sub);dot(102,y+106,2.4,teal);txt(108,y+106,'Ambient-corrected',6.7,sub)
 if n==2:
  panel('D','CD   ·   B → NK   HLA-DRA–CD53',8,y,232)
  txt(9,y+14,'Target program    ρ  −0.379 → −0.310     q  0.0431',7,vio,True)
  for u,l in [(9,'NK gene'),(86,'Raw ρ'),(136,'Corrected ρ'),(199,'Gene BH q')]:txt(u,y+27,l,6.5,sub,True,a='l' if u==9 else 'c')
  for j,r in enumerate(dat('d','Figure_2_selected_genes').itertuples()):
   yy=y+37+11.6*j;txt(10,yy,r.feature,6.65,ink,True)
   rowheat(64,yy-5.8,44,11.6,r.partial_rho_raw)
   rowheat(109,yy-5.8,54,11.6,r.partial_rho_corrected)
   mid(199,yy,q(r.q_BH_corrected),6.7,ink)
  txt(9,y+108,'Six of ten genes shown   ·   separate gene and program tests',6.4,sub)
 if n==3:
  panel('D','CD   ·   Native monocyte score and TFs',8,y,232)
  z=dat('d','Figure_3_TF_resource_support').query("resource=='CollecTRI'")
  for j,l in enumerate(['E2F4','SP1']):mid(111+82*j,y+17,l,7.2,ink,True)
  for i,k in enumerate(['NK','T']):
   yy=y+35+i*30;cell(19,yy,k,6);txt(31,yy,k+'  '+str(126+i),7,ink,True)
   for j,f in enumerate(['E2F4','SP1']):
    rr=z[(z.receiver_raw==k)&(z.feature==f)].iloc[0];xx=111+j*82
    bg=dv(rr.partial_rho_corrected,.8) if i==0 or j==1 else pale
    rect(xx-40,yy-14,80,28,bg);mid(xx,yy-5,val(rr.partial_rho_corrected,3) if i==0 or j else 'Not stringent',7.1,fg(bg),True);mid(xx,yy+5,'q  '+q(rr.q_BH_corrected),6.5,fg(bg))
  txt(9,y+90,'CollecTRI ρ and q   ·   T-cell E2F4 DoRothEA q = 0.0556',6.5,sub)
  txt(9,y+104,'Native monocyte scores use a narrower annotation than A.',6.5,sub)
 if n==4:
  panel('D','CD   ·   Native receiver associations',8,y,232)
  z=dat('d','Figure_4_distinct_programs')
  for i,r in enumerate(z.itertuples()):
   yy=y+24+i*30
   cell(19,yy,r.receiver_raw,7);txt(32,yy-5,('HMGB1–CXCR4' if i==0 else 'TIMP1–CD63')+'   Mono → '+r.receiver_raw,6.95,vio,True)
   txt(32,yy+5,('FOXO3 footprint' if i==0 else 'Target program')+f'   n = {r.n_corrected}',6.5,sub)
   ln(130,yy,145,yy,slate);net(152,yy,vio,.78)
   right(237,yy-5,f'ρ  {r.partial_rho_raw:.2f} → {r.partial_rho_corrected:.2f}',6.8,ink,True)
   right(237,yy+5,'q  '+q(r.q_BH_corrected),6.45,sub)
  txt(9,y+108,'Raw → corrected ρ    ·    UC native coupling was untested',6.4,sub)


def cellular(n):
 is3=n==3;off=2 if is3 else 0
 start(n,teal,'Myeloid relationships in active disease' if is3 else 'Circulating cell pairs in UC and CD', 'CELL–CELL')
 a=stats[stats.figure==n]
 if not is3:
  panel('A','Selected changes in both diagnoses relative to controls',8,34,470)
  for j,(k,l) in enumerate([(mono,mono),(mono,'NK'),('B','T')]):
   x=83+162*j
   cells(x,61,k,l,12,73)
   mid(x,85,('↓ ' if j<2 else '↑ ')+long[k]+' → '+long[l],8.1,blue if j<2 else red,True)
   if j<2:ln(x+81,47,x+81,90,g)
 else:
  panel('A','Active vs inactive disease   ·   broad immune families',8,34,475)
  for j,(s,k) in enumerate([('B',my),(my,tn)]):
   x=10+j*241
   cells(x+29,61,s,k,8.8,39);mid(x+111,47,long[s]+' → '+long[k],7.2,teal,True)
   X=lambda v:x+141+54*v
   ln(X(0),54,X(0),83,slate,.6,[2,1])
   for i,r in enumerate(a.iloc[2*j:2*j+2].itertuples()):
    y=62+14*i;txt(x+62,y,['UC','CD'][i],6.8,ink,True)
    ln(X(r.display_CI95_low),y,X(r.display_CI95_high),y,teal,1.25)
    dot(X(r.display_effect),y,2.75,teal if r.q_BH<=.05 else paper,teal,1)
   for t in [-1,0,1]:mid(X(t),88,str(t),6.3,sub)
  ln(244,45,244,90,g)
 rule(98);panel('B','Sender rows and receiver columns',8,109,230)
 right(485,109,'CD   19 raw discoveries → 2 corrected' if is3 else 'Counts show corrected discoveries / all eligible routes',6.85,sub)
 for j in range(2):
  df=cc[cc.comparison==ep[off+j]]
  x=60+j*239;w=25.6;h=14.8
  t=sm.iloc[off+j];lab=['Ulcerative colitis','Crohn’s disease'][j]
  txt(x-49,126,lab,8,teal,True);right(x+7*w,126,f'{t.significant}/{t.tests}     ·     {t.paired} in both layers',7.2,ink,True)
  for i,k in enumerate(celltypes):
   mid(x+(i+.5)*w,141,short[k],6.5,sub,True,w=w-2)
   right(x-4,148+h*(i+.5),long[k] if i!=5 else 'Myeloid f.',6.65,ink,True,w=47)
   for l,m in enumerate(celltypes):
    z=df[(df.sender==k)&(df.receiver==m)]
    heat(x+w*l,148+h*i,w,h,z.iloc[0] if len(z) else None,True,is3 and j==0 and i==4 and l==4)
 key(261)
 if is3:
  dia(12,279,2.35,teal);cells(37,279,mono,mono,6.1,29)
  txt(62,279,'UC   Monocyte → monocyte',7.5,teal,True);txt(182,279,'231 components   ·   q = 0.983   ·   87 patients',7.05,ink)
  right(484,279,'S100 scores in Figure 4',7.1,teal,True)
 else:
  txt(9,278,'T/NK f. = T/NK family      Myel. f. = mononuclear myeloid family      Mono = monocyte',6.75,sub)
 rule(290);pathead(n,302);pat(n,323,417);below(n,434)
 end()
def scatter(n):
 diag=n==2;a=dat('a',('Diagnosis' if diag else 'Inflammation')+'_jointly_tested_contexts')
 lim=2.2 if diag else 1.22;tt=[-2,0,2] if diag else [-1,0,1]
 x,y,w,h=(265,126,209,101 if diag else 143)
 mid(369,115,f'{len(a):,} contexts tested in both diseases',7.35,ink,True)
 X,Y=axes(x,y,w,h,[-lim,lim],[-lim,lim],tt,tt,None,'CD effect')
 colors=['#BCC7CE','#108C91','#C48724',vio]
 for j,k in enumerate(['Neither','CD only','UC only','Both']):
  b=a[a.BH_group==k];cloud(X,Y,b.display_effect_UC,b.display_effect_CD,.83 if j<3 else 1.02,colors[j],.45 if j==0 else .67)
  xx=244+j*61
  dot(xx,y+h+27,2,colors[j]);txt(xx+5,y+h+27,f'{k} {len(b):,}',6.45,sub,True,w=55)
 mid(369,y+h+16,'UC effect',6.7,sub,True)
 if diag:
  ids=[('Monocyte|B|ST6GAL1|CD22',321,134),('T_NK_lymphocyte|Monocyte|CCL5|CCR3',363,217)]
 else:
  ids=[('Monocyte|Monocyte|S100A8|TLR4',433,148),('Monocyte|Monocyte|S100A8|CD36',398,231),('Monocyte|Monocyte|S100A12|CD36',434,255),('Monocyte|T|HMGB1|CXCR4',324,138),('Monocyte|NK|IL15|IL2RB',297,251)]
 for fid,xx,yy in ids:
  b=a[a.feature_id==fid].iloc[0];px,py=X(b.display_effect_UC),Y(b.display_effect_CD)
  ln(px,py,xx,yy,ink,.7);dot(px,py,2.3,sign(b.display_effect_UC if (diag or 'S100' in fid) else b.display_effect_CD),paper,.6)
  mid(xx,yy,pair(fid),6.75,ink,True,back=paper)
  if diag:mid(xx,yy+(9 if yy<170 else -9),route(fid),6.45,sub,True,back=paper)
def mol(n):
 diag=n==2
 start(n,vio,'Glycan recognition and recruitment in IBD' if diag else 'Molecular associations with active disease','LIGAND–RECEPTOR')
 panel('A','Molecular scores vs controls' if diag else 'Active vs inactive disease',8,34,215)
 right(485,34,'UC   1,945 / 5,264       CD   1,787 / 7,553' if diag else 'UC   3 / 5,246       CD   768 / 7,516',7,vio,True)
 if diag:
  for j,(k,l,t,lab,cl) in enumerate([(mono,'B','↑ ST6GAL1–CD22','Glycan recognition',red),(tn,mono,'↓ CCL5–CCR3','Recruitment',blue),('B','T','Integrin components','Context-dependent adhesion',ink)]):
   x=84+161*j
   cell(x-33,59,k,9);cell(x+33,59,l,9)
   if not j:glycan(x+9,59,.94)
   elif j==1:
    for h in range(3):dot(x-9+h*7,59+(h%2)*4-2,2.6,vio)
    ln(x+13,59,x+21,59,slate,.75,[1.6,1.6])
   else:
    for h in [-1,1]:
     curve([(x+23,59+h*4),(x+16,59+h*4),(x+9,59+h*1),(x+6,59+h*3)],vio,2.4)
     dot(x+5,59+h*3,2.8,mix(vio,paper,.5),vio)
    ln(x-21,59,x-9,59,teal,1.4);dot(x-8,59,2.6,teal)
   mid(x,78,t,7.9,cl,True);mid(x,89,lab,7.05,sub)
   if j<2:ln(x+80,45,x+80,90,g)
 else:
  cells(39,65,mono,mono,10.6,36)
  txt(76,50,'UC     Monocyte → monocyte',7.5,vio,True)
  for j,l in enumerate(['S100A8–CD36','S100A8–TLR4','S100A12–CD36']):txt(76,62+11*j,'↑ '+l,7.35,red,True)
  right(228,70,'87 patients',7.1,sub);right(228,82,'See Figure 3B',6.6,teal,True)
  ln(237,45,237,92,g)
  for j,(m,l,t) in enumerate([('NK','↓ IL15–IL2RB','Cytokine support'),('T','↑ HMGB1–CXCR4','Recruitment context')]):
   yy=56+25*j;cells(272,yy,mono,m,8.5,34)
   txt(309,yy-4,'CD    Mono → '+m,7.3,ink,True);txt(309,yy+5,t,6.7,sub)
   right(483,yy,l,7.9,blue if not j else red,True)
 rule(98);panel('B','Selected contexts and shared testing coverage',8,108,225)
 df=dat('p',f'Figure_{n}_primary_heatmap')
 groups=df.sort_values('display_row').drop_duplicates('feature_id')
 for x,l in [(14,'Ligand–receptor'),(105,'Cell pair'),(175,'UC'),(207,'CD')]:txt(x,123,l,6.5,sub,True)
 gap=10.18 if diag else 11.95
 for j,r in enumerate(groups.itertuples()):
  yy=130+j*gap
  if j==0 or r.curated_theme!=last:
   ln(9,yy,229,yy,gr,.6)
  last=r.curated_theme
  rect(8,yy+.4,2.5,gap-.8,{'S100 contexts':red,'Chemokine contexts':blue,'Glycan contexts':vio,'Cytokine components':blue,'HMGB1 contexts':vio}.get(last,slate))
  txt(14,yy+gap/2,pair(r.feature_id),6.8,ink,j<3,w=87)
  txt(105,yy+gap/2,route(r.feature_id),6.4,sub,w=58)
  for l in range(2):
   z=df[(df.feature_id==r.feature_id)&(df.comparison==ep[l+(0 if diag else 2)])]
   heat(167+l*32,yy,32,gap,z.iloc[0] if len(z) else None,True)
 scatter(n)
 if diag:
  b=dat('a','Figure_2b_context_breadth')
  txt(9,290,'BH / tested',6.65,sub,True)
  for j,r in enumerate(b.itertuples()):
   i=j//2;xx=75+i*105;yy=291+(j%2)*10
   if j%2==0:txt(xx,281,r.ligand+'–'+r.receptor,6.5,ink,True)
   txt(xx,yy,r.comparison[:2],6.1,sub);bar(xx+15,yy-3,48,6,r.corrected_BH,r.eligible_contexts,r.both_layers,vio)
   txt(xx+67,yy,f'{r.corrected_BH}/{r.eligible_contexts}',6.4,sub)
  txt(9,302,'Dark = both',6.35,vio,True)
 key(313);rule(322);pathead(n,333);pat(n,352,419);below(n,432);end()


def f5():
 start(5,vio,'Molecular scores during biologic treatment','LIGAND–RECEPTOR')
 panel('A','Active vs inactive disease during treatment',8,34,294)
 right(484,34,'Dark segments pass BH in both RNA layers',6.65,sub)
 t=dat('s','ligand_receptor_all_eight_comparisons',usecols=['comparison','layer','q_BH','both_layers_BH_same_direction','display_effect'])
 t=t[(t.layer=='corrected')&(t.q_BH<=.05)]
 for x,lab in [(138,'Lower'),(287,'Higher'),(397,'BH / tested'),(462,'Paired')]:mid(x,47,lab,6.7,blue if lab=='Lower' else red if lab=='Higher' else sub,True)
 for j in range(4):
  r=sm.iloc[12+j];y=59+11.3*j+(2 if j==3 else 0)
  if j==3:ln(9,y-6.8,484,y-6.8,g)
  txt(10,y,drugs[j]+('   (overlap)' if j==3 else ''),7.25,ink,True)
  d=t[t.comparison==ep[j+4]]
  assert len(d)==r.significant
  for side in [-1,1]:
   a=d[d.display_effect*side>0];tot=len(a);z=a.both_layers_BH_same_direction.sum()
   c=sign(side);w=tot*.71
   rect(213-(w if side<0 else 0),y-3.25,w,6.5,mix(paper,c,.4))
   rect(213-(z*.71 if side<0 else 0),y-3.25,z*.71,6.5,c)
   txt(213+side*(w+4),y,tot,6.7,c,True,'l' if side>0 else 'r')
  mid(397,y,f'{r.significant} / {r.tests:,}',7.05,vio,True);mid(462,y,r.paired,7.15,ink,True)
 ln(213,53,213,100,sub,.65)
 rule(105);panel('B','Selected molecular contexts by treatment',8,116,340)
 right(484,116,'Separate pooled comparison',6.6,sub)
 for j in range(4):
  x=65+120*j
  if j:ln(x-60,124,x-60,178,slate if j==3 else g,.8)
  mid(x,130,drugs[j],7.85,vio,True)
  mid(x,142,['Recruitment','Regulation and uptake','Adhesion and recognition','Recruitment'][j],6.85,ink,True)
  for i in range(2):
   r=th.iloc[j+i*4];y=155+i*16
   cells(x-37,y,r.sender,r.receiver,5.1,20,vio)
   txt(x-17,y,('↑ ' if r.display_effect>0 else '↓ ')+pair(r.feature_id),6.75,sign(r.display_effect),True,w=75)
 rule(184);panel('C','Effects across treatment groups',8,195,236);txt(272,195,'Discovery counts by molecular pair',8.35,ink,True)
 a=dat('t','Figure_5_heatmap');ids=a.feature_id.drop_duplicates().tolist()
 for x,l in [(10,'Molecular pair'),(88,'Route')]:txt(x,208,l,6.45,sub,True)
 for j in range(4):mid(151+j*30,208,cshort[4+j],6.55,sub,True)
 for i,k in enumerate(ids):
  y=215+9.3*i
  txt(10,y+4.65,pair(k),6.65,ink,True);txt(88,y+4.65,route(k),6.4,sub)
  if i in [3,6,10]:ln(9,y,134,y,gr,.65)
  for j in range(4):
   b=a[(a.comparison==ep[4+j])&(a.feature_id==k)]
   heat(136+30*j,y,30,9.3,b.iloc[0] if len(b) else None,True)
 ln(225.8,213,225.8,327,slate,.75)
 tx=dat('t','Figure_5_identity_breadth');txt(272,208,'Drug',6.5,sub,True);txt(310,208,'Pair',6.5,sub,True)
 for i,r in enumerate(tx.itertuples()):
  y=221+i*13.3;txt(272,y,cshort[ep.index(r.comparison)],6.7,sub,True)
  txt(310,y,r.ligand+'–'+r.receptor,6.6,ink,True)
  bar(379,y-3.2,67,6.4,r.BH,r.eligible,r.paired,vio)
  right(483,y,f'{r.BH}/{r.eligible}',6.65,ink,True)
 for i,(s,c) in enumerate([('Both layers',vio),('Corrected only',mix(paper,vio,.41)),('Other','#E6ECF0')]):
  x=272+74*i;rect(x,314,9,6,c);txt(x+13,317,s,6.25,sub)
 key(337);rule(345);pathead(5,356);pat(5,375,474)
 rule(481);panel('E','Nested prediction and overlap with pooled discoveries',8,492,337)
 right(484,492,'Full overlap in Figure S8',6.45,vio,True)
 txt(10,504,'Ridge AUROC',6.4,sub,True);dia(98,504,2.4,slate);txt(104,504,'Benchmark',6.4,sub);txt(304,504,'Also significant in pooled analysis',6.55,sub,True)
 X=lambda v:80+(v-.2)*220
 for i in range(4):
  z=met[(met.endpoint==ep[4+i])&(met.space=='ligand_receptor')&(met.model=='ridge_combined')].iloc[0]
  y=515+i*9.65;txt(10,y,drugs[i],6.65,ink,True)
  ln(X(.2),y,X(1),y,g);ln(X(z.AUC_low),y,X(z.AUC_high),y,vio,1.2)
  dot(X(z.AUROC),y,2.1,vio if z.q_BH<=.05 else paper,vio,.85);dia(X(z.baseline_AUROC),y,2.7,slate)
  txt(262,y,f'{z.AUROC:.3f}',6.55,ink,True)
  if i<3:
   b=[18,14,24][i];c=[20,39,174][i];bar(304,y-3,137,6,b,c,b,vio);right(483,y,f'{b} / {c}',6.55,ink,True)
  else:txt(304,y,'Shared participants limit independent inference.',6.35,sub)
 for v in [.2,.5,.8,1]:mid(X(v),504,f'{v:g}',6.2,sub)
 end()
def f6():
 start(6,vio,'Receiver programs during biologic treatment','LIGAND–RECEPTOR')
 panel('A','Receiver evidence by treatment and model',8,34,469)
 z=dat('t','Figure_6f_association_strength_and_support')
 for i,head in enumerate(['Anti-TNF','Vedolizumab','Ustekinumab','Pooled']):
  x=65+i*120
  if i:ln(x-60,45,x-60,80,slate if i==3 else g)
  mid(x,50,head,8,vio,True);mid(x,63,['HIF1A   ·   one TF source','SMAD3   ·   inverse','46 clinical gene differences','FOXO3, FOXO4, TXNIP'][i],7,ink,True)
  mid(x,75,['Both models','Secondary model only','No paired TF coupling','Both models'][i],6.8,sub)
 rule(87);pt=dat('t','Figure_6_adjusted_patient_points')
 for i,(t,molname,model) in enumerate([('HIF1A','HMGB1–CXCR4','primary'),('SMAD3','TGFB1–TGFBR1','secondary')]):
  x=9+141*i;panel('BC'[i],drugs[i]+'   ·   '+t,x,99,136)
  d=pt[(pt.model==model)&(pt.feature==t)&(pt.layer=='corrected')]
  r=z[(z.feature==t)&(z.layer=='corrected')&(z.model==model)].iloc[0]
  mid(x+67,113,model.capitalize()+' model   ·   n = '+str(len(d)),6.9,vio,True)
  X,Y=axes(x+24,123,104,83,[-2,2],[-2,2],[-2,0,2],[-2,0,2],'T → T   '+molname,t+' footprint')
  u,v=d.residual_interaction,d.residual_footprint
  assert abs(u.corr(v)-r.rho)<.0001
  cloud(X,Y,u,v,1.77,'#693F98',.68)
  sl=u.cov(v)/u.var();ic=v.mean()-u.mean()*sl
  ln(X(u.min()),Y(u.min()*sl+ic),X(u.max()),Y(u.max()*sl+ic),ink,1.25)
  mid(x+68,234,'ρ = '+val(r.rho,3)+'     q = '+q(r.q_BH),7.1,ink,True)
  mid(x+68,245,['DoRothEA   ·   raw q = 0.0150','CollecTRI   ·   primary q ≈ 1'][i],6.5,sub)
 panel('D','Ustekinumab   ·   clinical RNA',291,99,194)
 txt(292,113,'Active vs inactive   ·   38 patients',6.65,sub)
 for x,l in [(292,'Cell'),(309,'Gene'),(354,'Theme'),(420,'Raw'),(462,'Corrected')]:txt(x,125,l,6.3,sub,True,'l' if x<400 else 'c')
 for j,r in enumerate(dat('t','Figure_6_ustekinumab_clinical_heatmap').itertuples()):
  y=132+j*11.7
  txt(292,y+5.85,r.receiver,6.5,sub);txt(309,y+5.85,r.feature,6.3,ink,True);txt(354,y+5.85,r.display_theme.replace('Protein handling','Handling').replace('Protein import','Import').replace('Glutaredoxin-like','Grx-like'),6.2,sub,w=44)
  for k,b in enumerate([r.beta_raw,r.beta_corrected]):rowheat(401+k*41,y,41,11.7,b,2,True)
 txt(292,234,'Eight of 46 paired gene differences',6.6,sub,True)
 txt(292,245,'Standardized effects   ·   separate clinical tests',6.3,sub,w=168)
 rule(254);panel('E','Pooled HMGB1–CXCR4 scores and T-cell readouts',8,266,314)
 right(485,266,'Primary partial ρ and full-family BH q',6.65,sub)
 for x,s in [(12,'Inferred context'),(180,'Receiver outcome'),(305,'ρ'),(356,'q'),(447,'Paired support')]:
  txt(x,282,s,6.7,sub,True,'l' if x<290 else 'c')
 for i,(k,tf,gene,n) in enumerate([('T','FOXO3','TXNIP',158),('B','FOXO4','GADD45A',156)]):
  y=305+i*45
  if i:ln(8,y-22,485,y-22)
  cell(22,y,k,10.6);cell(113,y,'T',10.6);ln(37,y,98,y,vio,1,[2,2])
  mid(68,y-8,'HMGB1–CXCR4',6.75,vio,True);mid(68,y+10,f'{k} → T    n = {n}',6.55,sub)
  ln(128,y,141,y,ink,.9);ln(141,y-9,141,y+9,ink,.9)
  for j,f in enumerate([tf,gene]):
   r=z[(z.feature==f)&(z.model=='primary')&(z.layer=='corrected')].iloc[0];yy=y-9+j*18
   ln(141,yy,155,yy,ink,.95);co=slate if f=='GADD45A' else vio
   if j:net(165,yy,co,.74)
   else:
    ell(165,yy,7.7,6.35,mix(paper,vio,.16),vio,.65);mid(165,yy,'TF',6.2,vio,True)
   txt(181,yy,f,7.75,co,True);txt(228,yy,'Footprint' if not j else 'Gene',6.7,sub)
   mid(305,yy,val(r.rho,3),7.25,ink,True);mid(356,yy,q(r.q_BH),7,ink)
   mid(447,yy,'Primary only' if f=='GADD45A' else 'Both models',7.15,co,True)

  for a,b,c,d in [(263,y-9,269,y-9),(269,y-9,269,y+9),(263,y+9,269,y+9)]:ln(a,b,c,d,slate,.65,[1.6,1.6])
 ln(10,378,28,378,ink,.9);txt(33,378,'Score association',6.45,sub)
 ln(117,378,135,378,slate,.7,[2,2]);txt(141,378,'Curated TF–gene prior',6.45,sub)
 right(484,378,'Parallel readouts do not establish a regulatory cascade.',6.45,sub)
 rule(389);panel('F','Model support across RNA layers',8,401,241)
 right(484,401,'Outline   full-family BH q ≤ 0.05',6.75,sub,True)
 for j,m in enumerate(['Primary','Secondary']):mid(282+j*86,415,m+' model',7.3,vio if not j else sub,True)
 for x,l in [(10,'Group'),(61,'Cell pair'),(107,'Molecular score'),(184,'Outcome'),(431,'Paired BH')]:txt(x,428,l,6.6,sub,True)
 for j in range(4):mid(260+j*43,428,['Raw','Corrected'][j%2],6.35,sub)
 for i,f in enumerate(['HIF1A','SLC2A1','SMAD3','FOXO3','TXNIP','FOXO4','GADD45A']):
  a=z[z.feature==f];y=435+i*13.1
  if i in (2,3,5):ln(8,y,233,y,gr)
  for x,l in zip([10,61,107],a.iloc[0].context.split('  ')):txt(x,y+6.55,l,6.75,sub if x==10 else ink,x==107)
  txt(184,y+6.55,f,6.85,ink,True)
  for j,(m,k) in enumerate(itertools.product(['primary','secondary'],['raw','corrected'])):
   r=a[(a.model==m)&(a.layer==k)].iloc[0];rowheat(238.5+43*j,y,43,13.1,r.rho,.8,r.BH_supported)
  txt(431,y+6.55,'Primary only' if i in [1,6] else 'Secondary only' if i==2 else 'Both models',6.45,sub if i in [1,2,6] else vio,True)
 ln(324.5,422,324.5,527,sub,.7);txt(9,539,'Adjusted rank correlation',6.65,sub,True);scale(113,539,49,.8)
 right(484,539,'Primary   12 composition ratios        Secondary   3 major-population ratios',6.6,sub)
 end()


def umap():
 # Scatter marks are binned only for the UMAP print layer, all coordinates retained.
 from PIL import Image
 a=dat('u','SCVI_Harmony_Analysis_Cohort_UMAP',usecols=['cell_type','UMAP1','UMAP2'])
 palette=dat('u','UMAP_population_palette')
 assert len(a)==634360 and a.groupby('cell_type').size().to_dict()==dict(zip(palette.cell_type,palette.cells))
 side=2400
 xp=np.rint((a.UMAP1.to_numpy()+7)*side/19).astype(int)
 yp=np.rint((9.6-a.UMAP2.to_numpy())*side/19).astype(int)
 idx=pd.Categorical(a.cell_type,categories=palette.cell_type.tolist()).codes
 rank=np.random.default_rng(520).permutation(len(idx))
 im=np.full(side*side,-1,dtype=np.int8)
 z=yp[rank]*side+xp[rank]
 for dx in range(-2,3):
  for dy in range(-2,3):
   if dx**2+dy**2<=5:im[z+dx+dy*side]=idx[rank]
 lut=np.array([rgb(i) for i in palette.color]+[(255,255,255)],dtype='uint8')
 return ImageReader(Image.fromarray(lut[im].reshape((side,side,3)))),palette
def s1():
 start('S1',teal,'Cohort and comparison-specific evidence','STUDY DESIGN')
 panel('A','Peripheral blood transcriptomes',8,34,245)
 for j,(k,m) in enumerate([('634,360','Transcriptomes'),('244','Participants'),('87','UC'),('127','CD'),('30','Non-IBD controls')]):
  x=[60,169,265,350,441][j];mid(x,54,k,13.5,teal,True);mid(x,68,m,7.15,sub)
 rule(79);panel('B','SCVI–Harmony UMAP of all 13 annotation groups',8,90,380)
 data,palette=umap()
 C.drawImage(data,16,H-366,263,263)
 for s,x,y in [('Monocytes',97,136),('T cells',63,262),('B cells',239,186),('NK cells',171,342)]:
  mid(x,y,s,8.35,ink,True,back=paper)
 arrow(22,347,22,325,ink,.85,3.2);arrow(22,347,44,347,ink,.85,3.2)
 txt(23,356,'UMAP 1',6.3,sub,True);mid(13,335,'UMAP 2',6.3,sub,True,rot=90)
 txt(305,112,'Cell annotation',7.5,ink,True);right(479,112,'Cells',7.5,ink,True)
 for i,r in enumerate(palette.itertuples()):
  y=130+i*16.3;dot(307,y,3.9,r.color);txt(320,y,r.display_label,7.55,ink,i<4);right(479,y,f'{r.cells:,}',7.55,sub,i<4)
  if i in [3,5]:ln(300,y+8,482,y+8)
 txt(304,345,'20 pooled captures   ·   50 scVI dimensions',7,sub)
 txt(304,358,'Annotations were applied after embedding.',6.7,sub)
 rule(370)
 for x,l,ti,c in [(8,'C','Registry participants',ink),(187,'D','Cell–cell routes',teal),(335,'E','Molecular contexts',vio)]:panel(l,ti,x,383,145,c)
 for x,label in [(10,'Comparison'),(112,'Group sizes'),(213,'BH / tested'),(276,'Paired'),(311,'Eligible n'),(363,'BH / tested'),(425,'Paired'),(461,'Eligible n')]:txt(x,398,label,6.65,sub,True,'l' if x==10 else 'c')
 reg=dat('s','Clinical_comparison_registry').set_index('run_id')
 for j,e in enumerate(ep):
  y=411+j*14.95
  if j in [2,4,7]:ln(8,y-7.45,485,y-7.45,g)
  txt(10,y,nn[j],6.65,ink,True);b=reg.loc[e];d,t=b.n_denominator,b.n_numerator
  if j==6:t,d=d,t
  rect(74,y-3.6,d*.39,7.2,gr);rect(74+d*.39,y-3.6,t*.39,7.2,sub)
  right(171,y,f'{d} / {t}',6.65,ink)
  for off,x,c in [(0,187,teal),(8,336,vio)]:
   r=sm.iloc[j+off];mid(x+24,y,f'{r.significant:,}/{r.tests:,}',6.7,c,True)
   bar(x+51,y-3.5,27,7,r.significant,r.tests,r.paired,c);mid(x+89,y,f'{r.paired:,}',6.1,c,True)
   right(x+141,y,f'{r.n_min}–{r.n_max}',6.5,sub)
 rect(9,531,8,6,gr);txt(21,534,'Control or inactive',6.5,sub);rect(88,531,8,6,sub);txt(100,534,'IBD or active',6.5,sub)
 txt(187,534,'Dark segments show paired BH support. Numbers give paired counts.',6.65,sub)
 txt(187,544,'Corrected full-family BH is primary. Comparison groups overlap.',6.5,sub)
 end()
def clinicalhead(x,y,w):
 for i,j,k in [(0,2,'Diagnosis'),(2,2,'Activity'),(4,4,'Active disease on treatment')]:
  mid(x+(i+j/2)*w,y,k,7.05,ac,True,w=j*w-2);ln(x+i*w+1,y+6,x+(i+j)*w-1,y+6,ac,.7)
 for j,l in enumerate(cshort):mid(x+w*(j+.5),y+14,l,6.65,sub,True)
def atlas(i):
 cellular=i==2
 start('S'+str(i),teal if cellular else vio,'All eligible sender–receiver comparisons' if cellular else 'Molecular themes across clinical comparisons','CELL–CELL' if cellular else 'LIGAND–RECEPTOR')
 if cellular:
  df=cc;labels=[(k,m,k+'|'+m) for k in celltypes for m in celltypes];x=174;gap=8.8
  panel('A','49 cell pairs   ·   294 eligible tests across eight comparisons',8,35,472)
 else:
  df=dat('s','S5_expanded_context_atlas')
  labs=['Glycan','Recruitment','Adhesion','Innate / damage','Cytokine','Protein-state']
  z=df.drop_duplicates('feature_id').copy();z['theme']=z.display_theme.str.replace(' context','',regex=False)
  z['sort']=z.theme.map(lambda k:labs.index(k))
  labels=[(r.theme,route(r.feature_id),r.feature_id) for r in z.sort_values(['sort','ligand','receptor','feature_id']).itertuples()]
  x=233;gap=11.9
  panel('A','36 selected molecular contexts   ·   277 eligible comparisons',8,35,470)
 key(51)
 rule(61);panel('B','Standardized effects',8,73,x-5)
 w=(484-x)/8;clinicalhead(x,75,w)
 for t,k in ([(9,'Sender'),(88,'Receiver')] if cellular else [(9,'Theme'),(71,'Ligand–receptor'),(158,'Cell pair')]):txt(t,89,k,6.75,sub,True)
 a={(r.feature_id,r.comparison):r for r in df.itertuples()}
 groups=[]
 for j,(s,m,k) in enumerate(labels):
  y=97+j*gap
  if j==0 or labels[j-1][0]!=s:
   ln(8,y,485,y,slate,.65);groups.append((s,y))
  if cellular:
   txt(88,y+gap*.5,long[m],6.7,ink)
  else:
   txt(71,y+gap*.5,pair(k),6.6,ink,True,w=84);txt(158,y+gap*.5,m,6.4,sub,w=70)
  for l in range(8):
   heat(x+l*w,y,w,gap,a.get((k,ep[l])),True)
 endy=y+gap
 for j,(s,y0) in enumerate(groups):
  y1=groups[j+1][1] if j+1<len(groups) else endy
  if cellular:
   cell(35,(y0+y1)*.5-7,s,9);mid(35,(y0+y1)*.5+12,long[s],7.15,teal,True)
  else:
   co=[vio,'#3E699E','#047775','#AD563F','#6766AA','#6F614A'][j]
   rect(9,y0+.8,2.5,y1-y0-1.6,co);txt(16,(y0+y1)*.5,s.replace('Innate / damage','Innate'),6.7,co,True,w=52)
 for j in [2,4,7]:ln(x+j*w,95,x+j*w,endy,slate,.67)
 txt(9,541,('Myeloid family = mononuclear myeloid family.    αTNF = anti-TNF     Vedo = vedolizumab     Uste = ustekinumab' if cellular else 'Myel. f. and T/NK f. denote broad families.    αTNF = anti-TNF     Vedo = vedolizumab     Uste = ustekinumab'),6.55,sub)
 end()
def assoc(x,y,w,r1,r2,l=-.8,h=.8):
 tr=lambda t:x+(t-l)/(h-l)*w
 ln(x,y,x+w,y,'#E5EBEE',.55);ln(tr(r1),y,tr(r2),y,ac,1.05)
 dot(tr(r1),y,2.72,paper,ac,.9);dot(tr(r2),y,2.26,ac)
def s3():
 start('S3',teal,'Cellular scores and receiver programs','CELL–CELL')
 panel('A','Pooled biologic treatment   ·   native monocyte → T-cell scores',8,35,475)
 cells(48,63,mono,'T',11.7,44);ln(89,63,145,63,ink,1.1)
 mid(116,53,'ρ = −0.375',6.6,ink,True);mid(116,72,'q = 0.00414',6.5,sub)
 ell(171,63,22,13,mix(teal,paper,.88),teal);mid(171,63,'MYC',8.4,teal,True)
 ln(195,63,276,63,slate,.85,[2.8,2.8]);mid(235,54,'Curated prior',6.75,sub)
 net(291,63,teal,1.42);txt(316,57,'5 RNA-processing genes',8,ink,True);txt(316,71,'4 overlapping Reactome terms',7.2,sub)
 rule(91);panel('B','33 stringent score–TF associations across 13 native cell pairs',8,104,471)
 z=dat('s','Cellular_strict_TF');tfs=sorted(z.feature.unique())
 for j,f in enumerate(tfs):mid(167+j*37.5,122,f,6.6,sub,True)
 txt(9,122,'Comparison',6.7,sub,True);txt(82,122,'Route',6.7,sub,True)
 i=0
 for e in [1,3,7]:
  zz=z[z.comparison==ep[e]];y=131+15.4*i;ln(9,y,485,y,gr)
  for l,((s,r),b) in enumerate(zz.groupby(['sender_raw','receiver_raw'])):
   y=131+15.4*i
   if l==0:txt(9,y+7.7,nn[e],7.1,teal,True)
   txt(82,y+7.7,route(s+'|'+r),6.95,ink,True)
   for j,f in enumerate(tfs):
    a=b[b.feature==f];x=148.25+37.5*j
    if a.empty:rect(x+.6,y+.6,36.3,14.2,'#EAEFF2')
    else:rowheat(x,y,37.5,15.4,a.iloc[0].partial_rho_corrected)
   i+=1
 assert i==13
 txt(9,344,'Corrected rank correlation',6.8,sub,True);scale(118,344,63,.8);rect(224,341,10,6,'#EAEFF2');txt(239,344,'Outside the stringent set',6.55,sub)
 rule(357);panel('C','Pooled T-cell gene associations',8,371,227);panel('D','Reactome membership',260,371,223)
 zg=dat('s','Cellular_five_genes');pathways=dat('s','Figure_S3_context_enrichment')
 txt(9,389,'Receiver gene',6.6,sub,True)
 for v in [-.8,-.6,-.4,-.2,0]:mid(78+(v+.8)*193,389,f'{v:g}',6.4,sub)
 for j,l in enumerate(['Major splice','Splicing','3′ ends','Poly(A)']):mid(287+56*j,389,l,6.65,sub,True)
 for i,r in enumerate(zg.itertuples()):
  y=406+i*17.5;txt(9,y,r.gene,7.1,ink,True);assoc(78,y,154.4,r.gene_rho_raw,r.gene_rho_corrected,-.8,0)
  for j,t in enumerate(pathways.itertuples()):
   inside=r.gene in t.genes.split(';');rect(261+j*56,y-7.7,52,15.4,teal if inside else pale)
   if inside:dot(287+j*56,y,1.6,paper)
 dot(12,495,2.5,paper,teal);txt(19,495,'Raw',6.8,sub);dot(60,495,2.45,teal);txt(67,495,'Corrected',6.8,sub)
 right(249,495,'Term q',6.8,sub,True)
 for j,t in enumerate(pathways.itertuples()):mid(287+j*56,495,q(t.q_BH),6.65,sub)
 rule(509);txt(9,523,'Score–gene associations and curated MYC links represent different evidence.',7.6,teal,True)
 txt(9,538,'Pathway tests used the complete foreground. Shared genes contribute to multiple RNA-processing terms.',7,sub)
 end()
def s4():
 start('S4',vio,'Molecular scores and distinct receiver readouts','LIGAND–RECEPTOR')
 panel('A','Native molecular associations',8,35,212)
 dot(252,35,2.75,paper,vio,.9);txt(259,35,'Raw',7,sub);dot(295,35,2.4,vio);txt(302,35,'Corrected',7,sub);right(485,35,'Adjusted rank correlation',7,vio,True)
 for j,(n,l) in enumerate([(11,'Stringent TF associations'),(5,'Ligand-derived programs'),(10,'Receiver gene associations')]):
  x=10+160*j;txt(x,58,n,13.2,vio,True);txt(x+24,58,l,7.3,ink,True,w=132)
 for p,(y,name,ttl,dy) in enumerate([(76,'Molecular_strict_TF','HMGB1–CXCR4 and T-cell transcription factor footprints',12.2),(248,'Molecular_programs','Ligand-derived target programs',13.8),(357,'Molecular_ten_genes','HLA-DRA–CD53 and NK-cell genes in CD diagnosis',12.7)]):
  rule(y);panel('BCD'[p],ttl,8,y+11,365)
  z=dat('s',name)
  for l,x in [('Comparison',9),('Route',72),(['TF','Ligand–receptor','Gene'][p],125),('Raw ρ',342),('Corr. ρ',383),('BH q',428),('n',475)]:txt(x,y+25,l,6.5,sub,True,'l' if x<300 else 'c')
  for t in [-.8,0,.8]:mid(201+118*(t+.8)/1.6,y+25,f'{t:g}',6.4,sub)
  ln(260,y+32,260,y+32+dy*len(z),slate,.6,[2,1])
  for i,r in enumerate(z.itertuples()):
   yy=y+32+dy*(i+.5)
   txt(9,yy,nn[ep.index(r.comparison)],6.7,sub);txt(72,yy,route(r.sender_raw+'|'+r.receiver_raw),6.8,ink,True)
   txt(125,yy,r.ligand_raw+'–'+r.receptor_raw if p==1 else r.feature,6.85,vio,True,w=73)
   assoc(201,yy,118,r.partial_rho_raw,r.partial_rho_corrected)
   for x,l in [(342,val(r.partial_rho_raw,3)),(383,val(r.partial_rho_corrected,3)),(428,q(r.q_BH_corrected)),(475,r.n_corrected)]:mid(x,yy,l,6.55,vio if x==383 else ink,x==383)
 txt(9,535,'Each readout has a separate BH family. Lines connect estimates from the same association across RNA layers.',6.9,sub)
 end()


def predictive(space,y,rows=range(8),pitch=15,ch='F',ch2='G'):
 panel(ch,'Nested models   ·   AUROC',8,y,262)
 panel(ch2,'Gain over the benchmark',288,y,190)
 df=met[met.space==space]
 x=lambda t:92+(t-.16)/.86*148
 h=lambda t:301+(t+.12)/.85*133
 for X,ticks in [(x,[.2,.5,.75,1]),(h,[0,.2,.4,.6])]:
  for v in ticks:
   mid(X(v),y+16,f'{v:g}',6.6,sub);ln(X(v),y+23,X(v),y+26+pitch*len(rows),slate if (X==h and v==0) or (X==x and v==.5) else g,.6,[2,2])
 for xx,l in [(9,'Comparison'),(75,'n'),(259,'Ridge'),(462,'ΔAUROC')]:txt(xx,y+16,l,6.65,sub,True,'l' if xx==9 else 'c')
 for i,j in enumerate(rows):
  d=df[df.endpoint==ep[j]].set_index('model');r=d.loc['ridge_combined'];s=d.loc['rbf_svm_combined']
  yy=y+29+i*pitch
  if i and j in [2,4,7]:ln(9,yy-pitch*.5,485,yy-pitch*.5)
  txt(9,yy,nn[j],6.85,ink,True);mid(75,yy,r.n,6.7,sub)
  ln(x(r.AUC_low),yy,x(r.AUC_high),yy,ac,1.29)
  dot(x(r.AUROC),yy,2.38,ac if r.q_BH<=.05 else paper,ac,.95)
  rect(x(s.AUROC)-1.9,yy-5.45,3.8,3.8,paper,sub,.77)
  dia(x(r.baseline_AUROC),yy+3.3,2.5,slate)
  mid(259,yy,f'{r.AUROC:.3f}',6.85,ink,r.q_BH<=.05)
  ln(h(r.delta_low),yy,h(r.delta_high),yy,ac,1.2);dia(h(r.delta_AUROC),yy,3.1,ac if r.delta_low>0 else paper,ac)
  mid(462,yy,val(r.delta_AUROC,3),7,ac if r.delta_low>0 else sub,r.delta_low>0)
 yy+=pitch*.5+10
 dot(12,yy,2.55,ac);txt(19,yy,'Ridge, BH q ≤ 0.05',6.55,sub);rect(102,yy-2,4,4,paper,sub);txt(110,yy,'SVM',6.55,sub);dia(145,yy,2.65,slate);txt(152,yy,'Clinical and composition benchmark',6.55,sub)
 dia(297,yy,3,ac);txt(304,yy,'Conditional 95% interval above zero',6.6,sub)
def ml(n):
 lr=n==7;space='ligand_receptor' if lr else 'cell_cell'
 start('S'+str(n),vio if lr else teal,'Patient clustering and clinical discrimination','LIGAND–RECEPTOR' if lr else 'CELL–CELL')
 data=dat('s','Patient_embeddings');df=data[data.space==space];z=df[df.layer=='corrected'];k=z.cluster.max()
 info=dat('s','Unsupervised_summary');d=info[info.space==space].set_index('layer')
 m=df.pivot(index='sample_id',values='cluster',columns='layer')
 tab=pd.crosstab(m.raw,m.corrected)
 ari=dat('s','Ambient_cluster_agreement').set_index('space').loc[space,'raw_corrected_ARI']
 panel('A','Raw vs corrected assignments',8,35,223)
 txt(9,53,'244 participants   ·   '+('512 molecular contexts' if lr else '16 cell pairs'),7.55,sub)
 mid(127,72,'Corrected assignment',7,ac,True)
 for i in range(k):
  x=67+i*(141/k);mid(x+70.5/k,87,f'C{i+1}  (n={tab.iloc[:,i].sum()})',6.7,sub,True)
  for j in range(2):
   c=tab.iloc[j,i];bg=mix(pale,ac,c/tab.values.max());rect(x+.75,96+j*21,141/k-1.5,19.5,bg);mid(x+70.5/k,106+j*21,c,8.6,fg(bg),True)
 for j in range(2):txt(11,106+j*21,f'Raw C{j+1}',7.25,sub,True)
 txt(10,152,'Adjusted Rand index',7.6,ink,True);right(206,152,f'{ari:.3f}',11,ac,True)
 txt(10,169,'Cluster numbers are specific to each fit.',6.9,sub)
 ln(229,32,229,174,g)
 panel('B','Corrected patient embedding',244,35,232)
 ar=[-26,26] if lr else [-8,8];br=[-14,30] if lr else [-6,6]
 X,Y=axes(277,59,195,96,ar,br,[-20,0,20] if lr else [-7,0,7],[-10,0,10,20] if lr else [-5,0,5],'PC1','PC2')
 for i,co in enumerate([ac,'#BC751F','#327887'][:k]):
  b=z[z.cluster==i+1];cloud(X,Y,b.PC1,b.PC2,1.88,co,.81);dot(275+i*61,48,2.65,co);txt(281+i*61,48,f'C{i+1}  n={len(b)}',6.7,sub)
 rule(182);panel('C','Selected cluster profiles',8,194,235)
 b=dat('s','Cluster_profiles_'+space);w=99/k
 txt(10,210,'Residual z score',6.65,sub,True)
 for j in range(k):mid(142+(j+.5)*w,210,'C'+str(j+1),6.5,sub,True)
 for i,r in enumerate(b.itertuples()):
  yy=218+i*12;lab=r.feature.replace(' -> ',' → ').replace(' - ','–').replace('Monocyte','Mono')
  txt(10,yy+6,lab,6.75,ink,True,w=128)
  for j in range(k):rowheat(142+j*w,yy,w,12,r[j+2],2)
 panel('D','Cluster stability across 100 refits',257,194,229)
 A=lambda v:309+122*v
 for v in [0,.5,1]:mid(A(v),209,v,6.2,sub);ln(A(v),215,A(v),246,g)
 for j,l in enumerate(['raw','corrected']):
  r=d.loc[l];yy=221+j*17;txt(258,yy,l.capitalize(),6.65,sub,True)
  ln(A(r.bootstrap_ARI_low),yy,A(r.bootstrap_ARI_high),yy,ac,1.4);dot(A(r.bootstrap_ARI_median),yy,2.7,ac);right(481,yy,f'{r.bootstrap_ARI_median:.3f}',6.9,ink,True)
 txt(258,254,'Median ARI and central 95% of bootstrap refits',6.55,sub)
 panel('E','Clinical associations after clustering',257,271,227)
 qs=dat('s','Cluster_clinical_BH');qs=qs[qs.space==space]
 for j,e in enumerate(ep):
  x=303+j*22.6;mid(x+11.3,286,cshort[j]+(' dx' if j<2 else ' act' if j<4 else ''),6.25,sub,True,w=22)
  for p,l in enumerate(['raw','corrected']):
   yy=293+p*13;r=qs[(qs.layer==l)&(qs.endpoint==e)].iloc[0].q_BH;bg=mix(paper,ac,min(.96,-math.log10(r)/2))
   rect(x+.45,yy+.45,21.7,12.1,bg,ac if r<=.05 else None)
   mid(x+11.3,yy+6.5,f'{r:.3f}'.lstrip('0'),6.25,fg(bg),r<=.05)
 for i,l in enumerate(['Raw','Corrected']):txt(257,299.5+13*i,l,6.55,sub,True)
 txt(10,329,'Color cap ±2',6.6,sub);scale(81,329,59)
 txt(257,329,'Full-family q    ·    Outline at q ≤ 0.05',6.5,sub)
 rule(341);predictive(space,353,pitch=16)
 txt(9,536,'The CD activity association depends on RNA correction.' if lr else 'No cluster–clinical association passed BH in either RNA layer.',7.15,ac,True)
 right(485,536,'Ustekinumab has a low benchmark and 38 patients.',6.55,sub)
 end()
def s8():
 start('S8',vio,'Molecular overlap across treatment groups','LIGAND–RECEPTOR')
 panel('A','Exact intersections among 470 distinct discoveries',8,35,348)
 right(485,35,'Full-family BH by comparison',6.7,sub)
 d=dat('s','S13_context_membership').filter(regex='_BH').value_counts();tot=0
 for j,(group,n) in enumerate(d.items()):
  x=124+j*47.7;co=vio if sum(group)>1 else '#9984B9' if group[-1] else '#657D91'
  y=155-94*n/238;rect(x-13,y,26,155-y,co)
  mid(x,y-7,n,7.9,co,True);tot+=n
  ix=np.where(group)[0];ln(x,167+ix.min()*13,x,167+ix.max()*13,co,1.6)
  for i,k in enumerate(group):dot(x,167+i*13,3.8 if k else 2.3,co if k else g)
 assert tot==470
 for i,l in enumerate(drugs):txt(10,167+i*13,l,7.45,ink,True);right(92,167+i*13,sm.iloc[12+i].significant,6.85,sub)
 ln(105,155,482,155,slate)
 for j,(l,co) in enumerate([('Pooled only','#9984B9'),('Individual only','#657D91'),('Shared',vio)]):
  xx=222+88*j;rect(xx,63,9,6,co);txt(xx+13,66,l,6.6,sub)
 rule(219);panel('B','Selected shared contexts',8,232,236);panel('C','Pooled status of individual discoveries',251,232,235)
 df=dat('v','Figure_S8_shared_context_examples')
 for x,s in [(10,'Group'),(67,'Pair and route'),(174,'Group'),(213,'Pooled')]:txt(x,249,s,6.55,sub,True)
 for j,k in enumerate(df.feature_id.unique()):
  a=df[df.feature_id==k].set_index('comparison');y=270+j*29
  txt(10,y,nn[4+j],6.8,ink,True);txt(67,y-4,pair(k),7.2,vio,True);txt(67,y+5,route(k),6.55,sub)
  for i,e in enumerate([ep[4+j],ep[7]]):
   v=a.loc[e,'display_effect'];rowheat(167+i*37,y-9,37,18,v,2)
  if j<2:ln(10,y+15,239,y+15)
 s=dat('s','S13_overlap_summary')
 for i,(l,c) in enumerate([('Shared',vio),('Tested, q > 0.05',gr),('Untested',None)]):
  x=[254,316,406][i]
  if c:rect(x,246,10,6,c)
  else:hatch(x,246,10,6)
  txt(x+14,249,l,6.45,sub)
 for j,r in enumerate(s.itertuples()):
  y=270+29*j;txt(253,y,drugs[j],6.9,ink,True)
  x=309;w=129/r.individual_discoveries
  rect(x,y-5,w*r.shared_pooled_discoveries,10,vio)
  rect(x+w*r.shared_pooled_discoveries,y-5,w*r.not_significant_in_pooled,10,gr)
  if r.untested_in_pooled:hatch(x+129-w,y-5,w,10)
  right(482,y,f'{r.shared_pooled_discoveries}/{r.individual_discoveries}',7.25,ink,True)
 txt(9,348,'Standardized effects among active vs inactive patients',6.5,sub)
 txt(254,348,'One vedolizumab context was untested in the pool.',6.55,sub)
 rule(360);panel('D','Individual vs pooled effects in all jointly tested contexts',8,373,338)
 dot(372,373,2.5,vio);txt(378,373,'BH in both analyses',6.55,sub,True)
 a=dat('s','S13_jointly_tested_effects')
 for j in range(3):
  b=a[a.comparison==ep[j+4]];x=32+159*j;lim=[1.12,1.55,1.7][j]
  mid(x+59,391,drugs[j]+f'    {len(b):,} tested',7.05,ink,True)
  X,Y=axes(x,402,123,100,[-lim,lim],[-lim,lim],[-1,0,1],[-1,0,1],'Individual effect','Pooled effect' if not j else None)
  h=(b.q_BH<=.05)&(b.q_BH_pooled<=.05)
  assert h.sum()==s.iloc[j].shared_pooled_discoveries
  for k in [False,True]:
   z=b[h==k];cloud(X,Y,z.display_effect,z.display_effect_pooled,1.79 if k else .76,vio if k else '#9AAEBD',.92 if k else .38)
 mid(246,538,'The pooled group reuses the individual treatment cohorts. Shared discoveries do not establish independent replication.',6.9,sub)
 end()


def target(n):
 lr=n==10
 start('S'+str(n),vio if lr else teal,'Targeted molecular panel' if lr else 'Targeted cellular panel','SECONDARY BH')
 a=dat('s',('Molecular' if lr else 'Cellular')+'_targeted_tests').query("layer=='corrected'").copy()
 ph=a.q_BH_full<=.05;sh=a.q_BH_targeted<=.05
 panel('A', 'Retention of full-family discoveries under targeted correction',8,35,467)
 for i,(l,t) in enumerate([(len(a),'Eligible tests'),(f'{(ph&sh).sum()} / {ph.sum()}','Primary discoveries retained'),((sh&~ph).sum(),'Additional discoveries')]):
  x=82+i*164;mid(x,56,l,13.8,ac,True);mid(x,72,t,7.55,sub,True)
  if i:ln(x-82,45,x-82,76)
 rule(85)
 if lr:
  panel('B','Coverage of externally defined cytokine pairs',8,98,476)
  for j,(l,c) in enumerate([('Candidate identities',42),('In the measured prior',20),('With eligible tests',9)]):
   xx=9+j*161;txt(xx,115,l,7.05,ink,True);right(xx+136,115,c,8.9,vio,True);bar(xx,126,136,6,c,42,c,vio)
   if j<2:arrow(xx+141,129,xx+155,129,slate,.82,3.7)
  panel('C','Eligible cell contexts',8,151,126)
  x=144;w=42.45;clinicalhead(x,152,w);y=174;h=13
  for i,((l,r),b) in enumerate(a.groupby(['ligand','receptor'])):
   yy=y+i*h;txt(10,yy+.5*h,l+'–'+r,7.1,ink,True)
   for j,e in enumerate(ep):
    count=sum(b.comparison==e)
    bg=mix(pale,vio,(count/36)**.6) if count else None
    if count:rect(x+w*j+.6,yy+.55,w-1.2,h-1.1,bg)
    else:hatch(x+w*j+.6,yy+.55,w-1.2,h-1.1)
    mid(x+w*(j+.5),yy+h*.5,count,6.9,fg(bg) if bg else sub,count>0)
  txt(10,303,'Numbers show eligible contexts. Zero indicates that no eligible test was available.',6.95,sub)
 else:
  panel('B','APC–lymphocyte pairs',8,99,141)
  x=157;w=40.8;clinicalhead(x,100,w);y=121;h=13.85
  for j,r in enumerate(dat('s','Targeted_cell_routes').itertuples()):
   yy=y+j*h;txt(10,yy+.5*h,long[r.sender]+' → '+long[r.receiver],7,ink,True)
   if j%2==0:ln(10,yy,485,yy,g)
   for i,e in enumerate(ep):
    b=a[(a.sender==r.sender)&(a.receiver==r.receiver)&(a.comparison==e)]
    if not len(b):hatch(x+i*w+.6,yy+.6,w-1.2,h-1.2)
    else:
     r0=b.iloc[0];both=r0.q_BH_full<=.05 and r0.q_BH_targeted<=.05
     rect(x+i*w+.6,yy+.6,w-1.2,h-1.2,teal if both else '#E6F1F3')
     if both:dot(x+(i+.5)*w,yy+.5*h,1.7,paper)
  for j,(c,l) in enumerate([(teal,'Both families'),('#E6F1F3','Neither family'),(None,'Untested')]):
   x=12+j*110
   if c:rect(x,298,13,7,c)
   else:hatch(x,298,13,7)
   txt(x+18,301.5,l,6.75,sub)
 rule(316);panel('D' if lr else 'C','Matched tests under full and targeted BH correction',8,328,476)
 def T(q):return -math.log10(q)
 X,Y=axes(42,350,213,164,[0,5.1],[0,5.1],range(6),range(6),'Primary full-family  −log10(q)','Secondary targeted  −log10(q)',False)
 ln(X(0),Y(0),X(5.1),Y(5.1),gr,.85)
 ln(X(T(.05)),Y(0),X(T(.05)),Y(5.1),slate,.75,[2,2]);ln(X(0),Y(T(.05)),X(5.1),Y(T(.05)),slate,.75,[2,2])
 for m,c in [((~ph)&(~sh),slate),(ph&sh,ac),(ph&(~sh),amber)]:
  b=a[m];cloud(X,Y,-np.log10(b.q_BH_full),-np.log10(b.q_BH_targeted),2.3 if c!=slate else 1.65,c,.8 if c!=slate else .55)
 if lr:
  z=a[ph&~sh].iloc[0];xx=X(T(z.q_BH_full));yy=Y(T(z.q_BH_targeted));dot(xx,yy,4.25,None,amber,1)
  ln(xx+4,yy+1,166,yy+11,amber,.7);txt(167,yy+11,'IL1B–IL1RAP',6.75,amber,True)
 for j,(l,c) in enumerate([('BH support in both families',ac),('Neither family',slate),('Primary only',amber)][:3 if lr else 2]):
  dot(285,352+j*14,2.55,c);txt(294,352+j*14,l,7.25,ink)
 ln(282,394,298,394,slate,.7,[2,2]);txt(304,394,'q = 0.05 thresholds',6.95,sub)
 ln(282,407,298,407,gr,.9);txt(304,407,'Equal q values',6.95,sub)
 txt(282,430,'CD activity   ·   monocyte → B' if lr else 'Retained cellular discoveries',8.15,ac,True)
 if lr:
  txt(282,447,'IL1B–IL1RAP',8.5,ink,True)
  for j,(l,t) in enumerate([('Primary q',z.q_BH_full),('Secondary q',z.q_BH_targeted)]):
   txt(282,463+14*j,l,7.25,sub);right(453,463+j*14,f'{t:.5f}',7.8,ink,True)
 else:
  for j,i in enumerate([0,1,6]):
   nn0=sum(ph&sh&(a.comparison==ep[i]));yy=449+j*15;txt(282,yy,nn[i],7.15,ink);rect(352,yy-3,nn0*17,6,teal);txt(356+nn0*17,yy,nn0,7.25,teal,True)
 txt(282,500,'The original full-family decision remains primary.',7.05,ac,True)
 txt(282,515,'Panel selection followed review of full results.',6.8,sub)
 txt(282,529,'Both adjustments use the same underlying p values.',6.8,sub)
 end()
def s11():
 start('S11',teal,'Cellular scores during biologic treatment','CELL–CELL')
 panel('A','Active vs inactive disease by treatment group',8,35,452)
 for i in range(4):
  r=sm.iloc[4+i];x=66+120*i
  mid(x,53,drugs[i],7.7,ink,True);mid(x,71,f'{r.significant} / {r.tests}',12,teal if r.significant else slate,True)
  mid(x,85,'11 in both layers' if i==2 else 'No BH discoveries',6.8,sub)
  if i:ln(x-60,47,x-60,89)
 rule(98);panel('B','Selected cellular routes',8,111,211);txt(253,111,'Ustekinumab   ·   four lowest q values',8.55,ink,True)
 a=pd.read_csv(W/'integrated_heatmap_main_figures_20261022/source_data/Figure_5_primary_heatmap.csv')
 ids=a.sort_values('display_row').feature_id.unique();assert len(ids)==16
 for j in range(4):mid(121+j*30,126,cshort[j+4],6.7,sub,True)
 txt(9,126,'Sender → receiver',6.7,sub,True)
 for i,k in enumerate(ids):
  yy=133+i*10.6;txt(9,yy+5.3,route(k),6.75,ink,True)
  for j in range(4):
   b=cc[(cc.feature_id==k)&(cc.comparison==ep[4+j])]
   heat(106+j*30,yy,30,10.6,b.iloc[0] if len(b) else None,True)
 z=cc[cc.comparison==ep[6]].nsmallest(4,'q_BH')
 X=lambda v:331+v*64
 for v in [0,.5,1,1.5]:mid(X(v),128,v,6.4,sub);ln(X(v),135,X(v),225,g if v else slate,.6,[2,2])
 mid(467,128,'BH q',6.65,sub,True)
 for i,r in enumerate(z.itertuples()):
  y=143+i*23;txt(252,y,route(r.feature_id,True),6.9,ink,True,w=75)
  ln(X(r.display_CI95_low),y,X(r.display_CI95_high),y,teal,1.55);dot(X(r.display_effect),y,2.85,teal)
  mid(467,y,q(r.q_BH),6.75,teal,True)
  mid(385,y+8.1,ci(r),6.45,sub,back=paper)
 ln(250,235,483,235,g)
 cells(276,253,'T','T',7.9,28)
 txt(304,250,'T → T aggregate',7.35,teal,True);txt(304,261,'Same T-cell pair as Figure 5D',6.65,sub)
 for j in [4,5]:
  r=cc[(cc.feature_id=='T|T')&(cc.comparison==ep[j])].iloc[0]
  y=277+(j-4)*14;txt(254,y,nn[j],6.85,ink,True);mid(365,y,ci(r),6.65,sub);right(481,y,'q = '+q(r.q_BH),6.7,ink)
 key(314);rule(326);panel('C','Pooled monocyte → T-cell scores and RNA processing',8,338,472)
 cells(48,375,mono,'T',12,42);ln(88,375,130,375,ink,1)
 ell(153,375,21,14,mix(teal,paper,.88),teal);mid(153,375,'MYC',8.25,teal,True)
 txt(11,402,'158 patients     ρ = −0.375     q = 0.00414',7.1,teal,True)
 txt(11,415,'Solid line   score association',6.6,sub)
 txt(11,426,'Dotted links   curated MYC priors',6.6,sub)
 for x,l in [(252,'T-cell gene'),(331,'Raw ρ'),(386,'Corrected ρ'),(455,'Gene q')]:mid(x,354,l,6.7,sub,True)
 for j,r in enumerate(dat('s','Cellular_five_genes').itertuples()):
  yy=367+j*13.4;ln(176,375,217,yy,slate,.68,[2,2]);dot(217,yy,1.9,teal)
  txt(225,yy,r.gene,6.85,ink,True)
  for i,v in enumerate([r.gene_rho_raw,r.gene_rho_corrected]):rowheat(304+55*i,yy-6.65,54,13.3,v)
  mid(455,yy,q(r.gene_q_corrected),6.6,sub)
 rule(434);predictive('cell_cell',446,range(4,8),12,'D','')
 txt(9,539,'Only the ustekinumab gain interval excludes zero. Its low benchmark and small cohort limit interpretation.',6.95,sub)
 end()
names=['GA']+[str(i) for i in range(1,7)]+['S'+str(i) for i in range(1,12)]
def build():
 cellular(1);mol(2);cellular(3);mol(4);f5();f6();s1();atlas(2);s3();s4();atlas(5);ml(6);ml(7);s8();target(9);target(10);s11()
