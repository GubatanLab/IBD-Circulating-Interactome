from pathlib import Path
import html
R=Path(__file__).resolve().parents[1]
body=['<!doctype html><meta charset="utf-8"><title>Canonical IBD interactome figures</title><style>body{font-family:Arial;margin:30px;max-width:1000px}img{width:100%;height:auto}article{margin-bottom:50px}</style><h1>Canonical IBD interactome figures</h1><p>Frozen manuscript figures. Full-family BH primary. Secondary results retain their labels.</p>']
for kind,count,prefix in [('main',6,''),('supplementary',11,'S')]:
 body.append('<h2>'+kind.title()+'</h2>')
 for i in range(1,count+1):
  name=f'Figure_{prefix}{i}'
  body.append(f'<article><h3>{name.replace("_"," ")}</h3><a href="{kind}/{name}.pdf">PDF</a> | <a href="{kind}/{name}.svg">SVG</a><img loading="lazy" src="{kind}/{name}.png" alt="{name}"></article>')
(R/'figures/gallery.html').write_text('\n'.join(body),encoding='utf8')
print('Created figures/gallery.html')
