from xml.sax.saxutils import escape
class Svg:
 def __init__(self, *args, **kw):
  self.o=[];self.H=288;self.x=0;self.y=0;self.fc='#000000';self.ec='#000000';self.lw=.6;self.da='';self.hist=[]
 def setAuthor(self,x):pass
 def setTitle(self,x):pass
 def setFillColor(self,x):self.fc=x.hexval().replace('0x','#')
 def setStrokeColor(self,x):self.ec=x.hexval().replace('0x','#')
 def setLineWidth(self,x):self.lw=x
 def setLineCap(self,x):pass
 def setLineJoin(self,x):pass
 def setDash(self,x=[]):self.da=' stroke-dasharray="'+' '.join(map(str,x))+'"' if x else ''
 def saveState(self):self.hist.append((self.x,self.y,self.fc,self.ec,self.lw,self.da))
 def restoreState(self):self.x,self.y,self.fc,self.ec,self.lw,self.da=self.hist.pop()
 def translate(self,x,y):self.x=x;self.y=y
 def rotate(self,a):assert a==0
 def setFont(self,s,h):self.wei=700 if s=='B' else 400;self.h=h
 def drawString(self,x,y,s):
  self.o.append(f'<text x="{self.x+x:.4f}" y="{288-self.y-y:.4f}" font-size="{self.h:.5f}" font-weight="{self.wei}" fill="{self.fc}">{escape(s)}</text>')
 def st(self,stroke=1,fill=0):
  return f'fill="{self.fc if fill else "none"}" stroke="{self.ec if stroke else "none"}" stroke-width="{self.lw:.4f}"{self.da}'
 def line(self,x,y,u,v):self.o.append(f'<path d="M{x} {288-y} L{u} {288-v}" {self.st()}/>')
 def bezier(self,x,y,a,b,c,d,f,g):self.o.append(f'<path d="M{x} {288-y} C{a} {288-b} {c} {288-d} {f} {288-g}" {self.st()}/>')
 def circle(self,x,y,r,**kw):self.o.append(f'<circle cx="{x}" cy="{288-y}" r="{r}" {self.st(**kw)}/>')
 def ellipse(self,x,y,u,v,**kw):self.o.append(f'<ellipse cx="{(u+x)/2}" cy="{288-(v+y)/2}" rx="{(u-x)/2}" ry="{(v-y)/2}" {self.st(**kw)}/>')
 def roundRect(self,x,y,w,h,r,**kw):self.o.append(f'<rect x="{x}" y="{288-y-h}" width="{w}" height="{h}" rx="{r}" {self.st(**kw)}/>')
 def rect(self,x,y,w,h,**kw):self.roundRect(x,y,w,h,0,**kw)
 class Path:
  def __init__(self):self.d=''
  def moveTo(self,x,y):self.d+=f'M{x:.4f} {288-y:.4f} '
  def lineTo(self,x,y):self.d+=f'L{x:.4f} {288-y:.4f} '
  def curveTo(self,a,b,c,d,e,f):self.d+=f'C{a} {288-b} {c} {288-d} {e} {288-f} '
  def close(self):self.d+='Z'
 def beginPath(self):return self.Path()
 def drawPath(self,p,**kw):self.o.append(f'<path d="{p.d}" {self.st(**kw)}/>')
 def showPage(self):pass
 def save(self):
  from pathlib import Path
  import xml.etree.ElementTree as ET
  s='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 288 288" width="4in" height="4in" font-family="Arial, sans-serif" stroke-linejoin="round"><title>Circulating immune interactome in inflammatory bowel disease</title><rect width="288" height="288" fill="white"/>\n'+'\n'.join(self.o)+'</svg>'
  assert len(ET.fromstring(s).findall('{*}text'))>=30
  Path('output/Graphical_abstract_editable.svg').write_text(s,encoding='utf-8')
