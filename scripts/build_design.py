from pathlib import Path
import csv, math, html
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
AS=ROOT/'assets'
P=np.array([[float(r[k]) for k in ('x','y','z')] for r in csv.DictReader((ROOT/'scripts/crambin-ca.csv').open())]); P-=P.mean(0)
# Principal axis orientation is fixed; rotating the coordinate system preserves the structure.
_,_,V=np.linalg.svd(P,full_matrices=False); P=P@V.T
if np.linalg.det(V)<0:P[:,2]*=-1
colors={'helix':np.array([13,148,136]),'sheet':np.array([44,100,211]),'loop':np.array([133,106,191])}
def kind(i):
    r=i+1
    return 'helix' if 7<=r<=19 or 23<=r<=30 else 'sheet' if 1<=r<=4 or 32<=r<=35 else 'loop'
def unit(x):return x/max(np.linalg.norm(x),1e-8)
def cat(a,b,c,d,t):return .5*((2*b)+(-a+c)*t+(2*a-5*b+4*c-d)*t*t+(-a+3*b-3*c+d)*t*t*t)
# Smooth C-alpha trace, with a local ribbon frame and simple secondary-structure widths.
pts=[]; types=[]; widths=[]
for i in range(len(P)-1):
    for j in range(8):
        t=j/8; pts.append(cat(P[max(0,i-1)],P[i],P[i+1],P[min(len(P)-1,i+2)],t)); k=kind(i if t<.5 else i+1); types.append(k)
        w={'helix':.86,'sheet':1.0,'loop':.27}[k]
        if k=='sheet':
            rr=i+1+t; end=4 if rr<10 else 35
            if end-.9<rr<=end: w=1.35*max(.10,(end-rr)/.9)
        widths.append(w)
pts.append(P[-1]);types.append(kind(45));widths.append(.27); pts=np.array(pts)
# Ribbon normal propagated to avoid abrupt orientation flips.
left=[];right=[];normals=[];prev=None
for i,p in enumerate(pts):
    tangent=unit(pts[min(i+1,len(pts)-1)]-pts[max(i-1,0)])
    curvature=pts[min(i+3,len(pts)-1)]+pts[max(i-3,0)]-2*p
    if types[i]=='helix': n=unit(curvature-np.dot(curvature,tangent)*tangent)
    elif prev is not None:n=unit(prev-np.dot(prev,tangent)*tangent)
    else:n=unit(np.cross(tangent,[0,0,1]))
    if np.linalg.norm(n)<.1:n=unit(np.cross(tangent,[0,1,0]))
    if prev is not None and np.dot(n,prev)<0:n=-n
    prev=n; left.append(p+n*widths[i]);right.append(p-n*widths[i]);normals.append(unit(np.cross(tangent,n)))
left=np.array(left);right=np.array(right);normals=np.array(normals)
# Render a rounded, shaded cross-section along the deposited C-alpha trace.
# This is a schematic mesh, not an atomistic surface or a physical simulation.
import json, os
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from functools import lru_cache
ring_count=8
rings=[]
for i,p in enumerate(pts):
    side=unit(left[i]-right[i]); normal=normals[i]; k=types[i]
    thick={'helix':.21,'sheet':.16,'loop':.25}[k]
    rings.append([p+math.cos(j*2*math.pi/ring_count)*widths[i]*side+math.sin(j*2*math.pi/ring_count)*thick*normal for j in range(ring_count)])
rings=np.array(rings)
# Geometric face normals are derived from each mesh face, not the view angle.
faces=[]
for i in range(len(rings)-1):
    for j in range(ring_count):
        k=(j+1)%ring_count
        v=np.array([rings[i,j],rings[i,k],rings[i+1,k],rings[i+1,j]])
        normal=unit(np.cross(v[1]-v[0],v[3]-v[0]))
        radial=v.mean(0)-(pts[i]+pts[i+1])/2
        if np.dot(normal,radial)<0: normal=-normal
        faces.append((i,j,normal))
face_idx=np.array([[i,j] for i,j,n in faces]); face_norm=np.array([n for i,j,n in faces]);
face_v=np.array([[rings[i,j],rings[i,(j+1)%ring_count],rings[i+1,(j+1)%ring_count],rings[i+1,j]] for i,j,n in faces])
face_base=np.array([colors[types[i]] for i,j,n in faces])
light_dir=unit(np.array([-.42,-.58,1.])); half_dir=unit(light_dir+np.array([0,0,1.]))
def scene(angle,cx=884,cy=229,scale=14.0):
    a=angle;b=.45;R=np.array([[math.cos(a),0,math.sin(a)],[0,1,0],[-math.sin(a),0,math.cos(a)]]);S=np.array([[1,0,0],[0,math.cos(b),-math.sin(b)],[0,math.sin(b),math.cos(b)]]);M=R@S
    V=face_v@M; N=face_norm@M; PP=P@M
    theta=-.48;ct,st=math.cos(theta),math.sin(theta)
    def xy(v):return (cx+scale*(v[0]*ct-v[1]*st),cy+scale*(v[0]*st+v[1]*ct))
    diffuse=np.maximum(0,N@light_dir); spec=np.maximum(0,N@half_dir)**14
    cols=np.clip(face_base*(.48+.60*diffuse[:,None])+np.array([235,248,255])*(.10+.27*spec[:,None]),0,255).astype(int)
    depth=V[:,:,2].mean(1);layers=[]
    for idx in np.flatnonzero(N[:,2]>-.03):
        poly=V[idx]; c='#%02x%02x%02x'%tuple(cols[idx]); points=' '.join(f'{x:.0f},{y:.0f}' for x,y in map(xy,poly));layers.append((depth[idx],f'<path d="M{points}Z" fill="{c}" stroke="{c}"/>'))
    # Only the annotated C-alpha endpoints are shown for the disulfide links.
    for a,b in [(2,39),(3,31),(15,25)]:
        x,y=xy(PP[a]);u,v=xy(PP[b]);layers.append(((PP[a,2]+PP[b,2])/2,f'<path d="M{x:.1f} {y:.1f}L{u:.1f} {v:.1f}" stroke="#a87937" stroke-width="1.1" stroke-dasharray="3 4" opacity=".7"/>'))
    return ''.join(s for _,s in sorted(layers,key=lambda x:x[0]))
def svg(w,h,body,title='Ali Ashrafpour | Molecular AI'):
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" font-family="Inter,Arial,sans-serif"><title>{html.escape(title)}</title>{body}</svg>'
# Convert only the displayed labels to vector outlines. No font files are distributed.
FONT_DIR=Path(os.environ.get('INTER_FONT_DIR','/usr/share/fonts/opentype/inter'))
SERIF_PATH=Path(os.environ.get('SERIF_FONT','/usr/share/fonts/truetype/noto/NotoSerif-Medium.ttf'))
@lru_cache(None)
def font(name):
    path=SERIF_PATH if name=='serif' else FONT_DIR/('Inter-'+name+'.otf')
    f=TTFont(path);return f.getGlyphSet(), f.getBestCmap(), f['hmtx'].metrics, f['head'].unitsPerEm
@lru_cache(None)
def outline(t,size,name,spacing):
    gs,cmap,metrics,units=font(name);sc=size/units; advance=0;pen=SVGPathPen(gs)
    for ch in t:
        g=cmap.get(ord(ch),'.notdef');gs[g].draw(TransformPen(pen,(sc,0,0,-sc,advance,0)));advance+=metrics[g][0]*sc+spacing
    return pen.getCommands(),advance

def txt(x,y,t,size=18,fill='#172c40',weight=400,extra='',family=None):
    import re
    spacing=float(re.search(r'letter-spacing="([.0-9]+)"',extra).group(1)) if 'letter-spacing' in extra else 0
    name=family or ('Bold' if weight>=700 else 'SemiBold' if weight>=600 else 'Medium' if weight>=500 else 'Regular')
    try:
        path,width=outline(t,size,name,spacing)
        return f'<g transform="translate({x} {y})" fill="{fill}" aria-label="{html.escape(t,quote=True)}"><path d="{path}"/></g>'
    except (OSError,KeyError):
        fallback='Georgia,serif' if name=='serif' else 'Inter,Arial,sans-serif'
        return f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" font-family="{fallback}" font-weight="{weight}" {extra}>{html.escape(t)}</text>'
base='''<defs><linearGradient id="paper" x2="0" y2="1"><stop stop-color="#fff"/><stop offset="1" stop-color="#f9fbfc"/></linearGradient><radialGradient id="halo"><stop stop-color="#deeeef" stop-opacity=".65"/><stop offset="1" stop-color="#fff" stop-opacity="0"/></radialGradient><pattern id="grid" width="20" height="20" patternUnits="userSpaceOnUse"><circle cx="1" cy="1" r=".75" fill="#9db9c5" opacity=".28"/></pattern></defs><rect x="1" y="1" width="1198" height="458" rx="20" fill="url(#paper)" stroke="#d8e2e7"/><rect x="641" y="18" width="540" height="424" rx="13" fill="url(#grid)"/><ellipse cx="884" cy="229" rx="245" ry="207" fill="url(#halo)"/><path d="M621 30V430" stroke="#dce5e9"/><g fill="none" stroke="#b4cbd1"><circle cx="884" cy="229" r="185" stroke-dasharray="1 7"/><circle cx="884" cy="229" r="165" stroke-opacity=".55"/><path d="M884 37v16m0 352v16M692 229h16m352 0h16"/></g><path d="M44 83H586M44 374H586" stroke="#dce5e9"/><path d="M44 83h72" stroke="#0e807d" stroke-width="2.4"/>'''
base+=txt(44,46,'AA',26,'#16444b',700,family='serif')+txt(105,38,'RESEARCH PORTFOLIO',12,'#0d7776',700,'letter-spacing="2.3"')+txt(105,60,'UNIVERSITY OF TABRIZ  /  M.Sc. AI STUDENT',12,'#5b7180',500,'letter-spacing=".8"')
base+=txt(41,149,'Ali Ashrafpour',55,'#142d3d',family='serif')+txt(44,208,'AI for Therapeutic',39,'#0d7375',600)+txt(44,255,'Protein Design',39,'#0d7375',600)
base+=txt(45,306,'From molecular representations to design decisions.',18,'#435d6c')+txt(45,334,'Biological relevance. Reproducible science.',18,'#435d6c')
base+=txt(44,397,'01 / RESEARCH FOCUS',11,'#0d7776',700,'letter-spacing="1.5"')+txt(44,424,'Protein language models · Generative design · Molecular ML',15,'#435d6c',500)
base+=txt(657,42,'STRUCTURE ATLAS',12,'#0d7776',700,'letter-spacing="1.8"')+txt(657,65,'01  /  CRAMBIN',15,'#233d4d',600)+txt(1080,42,'PDB 1CRN',11,'#233d4d',700)
base+=txt(657,416,'46 residues  /  Cα-derived ribbon',13,'#435d6c',500)+txt(657,436,'Rigid rotation · not molecular dynamics',10,'#647985')
for y,c,l in [(77,'#0d9488','α helix'),(98,'#2c64d3','β sheet'),(119,'#856abf','Loop')]:base+=f'<circle cx="1091" cy="{y-4}" r="3.5" fill="{c}"/>'+txt(1102,y,l,11,'#435d6c',500)
base+='<style>@media (prefers-reduced-motion: reduce){.frame{display:none!important}.frame-0{display:inline!important}}</style>'
frames=60;groups=[]
for i in range(frames):
    values=['inline' if j==i else 'none' for j in range(frames)];values.append(values[0]);times=';'.join(f'{j/frames:.6f}' for j in range(frames+1));display='inline' if i==0 else 'none'
    groups.append(f'<g display="{display}" fill="none" stroke="none" stroke-width=".55" stroke-linejoin="round" class="frame frame-{i}"><animate attributeName="display" values="{";".join(values)}" keyTimes="{times}" calcMode="discrete" dur="7.5s" repeatCount="indefinite"/>{scene(.55+2*math.pi*i/frames)}</g>')
(ROOT/'banner.svg').write_text(svg(1200,460,base+''.join(groups)))
(AS/'protein-static.svg').write_text(svg(1200,460,base+'<g fill="none" stroke="none" stroke-width=".55" stroke-linejoin="round">'+scene(.55)+'</g>'))
(ROOT/'docs/structure.js').write_text('window.PROTEIN='+json.dumps({'points':P.round(5).tolist(),'rings':rings.round(5).tolist(),'faceNormals':face_norm.round(5).tolist(),'types':types,'sequence':'TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN'},separators=(',',':'))+';\n')
icons={'gmail':'<path d="M4 20V5l12 9L28 5v15M4 5v15M28 5v15" stroke="#c84a49" stroke-width="3" fill="none" stroke-linejoin="round"/>','email':'<rect x="3" y="6" width="26" height="19" rx="3" fill="none" stroke="#0c807d" stroke-width="2"/><path d="m4 8 12 10L28 8" stroke="#0c807d" stroke-width="2" fill="none"/>','github':'<path d="M16 3a13 13 0 0 0-4 25v-4c-3 1-4-1-5-3 0-1-1-1-2-2 3 0 3 3 6 2 0-1 1-2 1-2-5-1-7-3-7-7 0-2 1-3 2-4-1-2 0-4 0-4 3 0 5 2 5 2a17 17 0 0 1 8 0s2-2 5-2c0 0 1 2 0 4 1 1 2 2 2 4 0 4-2 6-7 7 1 1 1 2 1 4v5A13 13 0 0 0 16 3Z" fill="#20394b"/>','lab':'<path d="M12 3h8m-6 0v10L5 26q-1 3 3 3h16q4 0 3-3l-9-13V3M9 21h14" fill="none" stroke="#2464c8" stroke-width="2" stroke-linecap="round"/>'}
for key,label,sub,col in [('gmail','Gmail','Compose a message','#c84a49'),('email','Email','Academic contact','#0c807d'),('github','GitHub','Public repositories','#20394b'),('lab','Molecular lab','Interactive explorer','#2464c8')]:
    body=f'<rect x="1" y="1" width="278" height="76" rx="15" fill="#fff" stroke="#ccdce5"/><rect x="12" y="13" width="48" height="48" rx="12" fill="{col}" opacity=".075"/><g transform="translate(20 21)">{icons[key]}</g>'+txt(73,32,label,20,'#183247',700)+txt(73,51,sub,12,'#536d7e')+f'<path d="m247 30 8 8-8 8" fill="none" stroke="{col}" stroke-width="2.2" stroke-linecap="round"/><path d="M73 63H255" stroke="{col}" opacity=".20"/>'
    (AS/f'contact-{key}.svg').write_text(svg(280,78,body))
# Consistent card system with scientific editorial typography.
for key,no,title,subtitle,desc,col in [('research-01','01','Therapeutic protein design','PRIMARY RESEARCH DIRECTION',['Sequence–structure–function relationships','Generative design and candidate prioritization'],'#0b807f'),('research-02','02','Molecular machine learning','METHODS & REPRESENTATIONS',['Protein language models and embeddings','Uncertainty-aware multi-objective learning'],'#2464c8'),('research-03','03','Reliable language intelligence','COMPLEMENTARY RESEARCH',['Cross-lingual retrieval and RAG','Faithfulness and evidence-based evaluation'],'#7358a9'),('research-04','04','Cryptography & security','COMPLEMENTARY ENGINEERING',['Attribute-based encryption and benchmarking','Secure software and authentication'],'#53667b')]:
    body=f'<rect x="1" y="1" width="558" height="169" rx="15" fill="#fff" stroke="#d5e2e9"/><rect x="16" y="18" width="42" height="42" rx="10" fill="{col}" opacity=".10"/>'+txt(26,45,no,19,col,700)+txt(74,33,subtitle,11,col,700,'letter-spacing="1.2"')+txt(74,57,title,23,'#183247',700)+f'<path d="M20 78H540" stroke="#e2ebef"/>'
    for j,s in enumerate(desc):body+=f'<circle cx="28" cy="{103+29*j}" r="3" fill="{col}"/>'+txt(41,108+29*j,s,16,'#425b70')
    body+=f'<path d="M20 151H540" stroke="{col}" opacity=".2"/>'
    (AS/f'{key}.svg').write_text(svg(560,170,body))
print('Generated assets',len(list(AS.glob('*.svg'))))
