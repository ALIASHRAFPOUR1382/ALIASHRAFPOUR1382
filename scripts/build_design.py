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
def scene(angle,cx=847,cy=217,scale=10.5):
    a=angle; b=.45; R=np.array([[math.cos(a),0,math.sin(a)],[0,1,0],[-math.sin(a),0,math.cos(a)]]); S=np.array([[1,0,0],[0,math.cos(b),-math.sin(b)],[0,math.sin(b),math.cos(b)]]); M=R@S
    L=left@M; Q=right@M; N=normals@M; PP=P@M
    # put long axis diagonally in the viewport
    theta=-.48; ct,st=math.cos(theta),math.sin(theta)
    def xy(v):return (cx+scale*(v[0]*ct-v[1]*st),cy+scale*(v[0]*st+v[1]*ct))
    layers=[]
    for i in range(len(L)-1):
        poly=[L[i],Q[i],Q[i+1],L[i+1]]; depth=sum(v[2] for v in poly)/4
        light=.49+.48*abs(np.dot(N[i],unit(np.array([-.35,-.45,1])))); base=colors[types[i]]
        col=np.clip(base*light+np.array([240,250,255])*(1-light)*.55,0,255).astype(int); c='#%02x%02x%02x'%tuple(col)
        points=' '.join(f'{x:.1f},{y:.1f}' for x,y in map(xy,poly));layers.append((depth,f'<polygon points="{points}" fill="{c}" stroke="{c}" stroke-width=".65" stroke-linejoin="round"/>'))
    for a,b in [(2,39),(3,31),(15,25)]:
        x,y=xy(PP[a]);u,v=xy(PP[b]);layers.append(((PP[a,2]+PP[b,2])/2,f'<path d="M{x:.1f} {y:.1f}L{u:.1f} {v:.1f}" stroke="#c99638" stroke-width="1.6" stroke-dasharray="3 3" opacity=".65"/>'))
    return ''.join(s for _,s in sorted(layers,key=lambda x:x[0]))
def svg(w,h,body):return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="Arial,Helvetica,sans-serif">{body}</svg>'
def txt(x,y,t,size=18,fill='#172c40',weight=400,extra=''):return f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" font-weight="{weight}" {extra}>{html.escape(t)}</text>'
base='''<defs><linearGradient id="paper" x2="1" y2="1"><stop stop-color="#fff"/><stop offset="1" stop-color="#edf7fa"/></linearGradient><radialGradient id="halo"><stop stop-color="#dcf4f3"/><stop offset="1" stop-color="#f9fcfe" stop-opacity="0"/></radialGradient><pattern id="grid" width="24" height="24" patternUnits="userSpaceOnUse"><circle cx="1" cy="1" r=".8" fill="#bfd1dd" opacity=".55"/></pattern></defs><rect x="1" y="1" width="1198" height="418" rx="24" fill="url(#paper)" stroke="#d5e2e9"/><rect x="625" y="20" width="550" height="380" rx="18" fill="url(#grid)"/><ellipse cx="850" cy="215" rx="242" ry="190" fill="url(#halo)"/><path d="M605 38V382" stroke="#dce7eb"/><circle cx="850" cy="216" r="170" fill="none" stroke="#a9d2d2" stroke-dasharray="2 7"/><circle cx="850" cy="216" r="147" fill="none" stroke="#d5e6e8"/><path d="M850 36v20m0 320v20M670 216h20m320 0h20" stroke="#91b7c3"/>'''
base+=txt(45,55,'A / A     RESEARCH PORTFOLIO',14,'#0b807f',700,'letter-spacing="3"')+txt(45,93,'UNIVERSITY OF TABRIZ  /  M.Sc. AI STUDENT',15,'#526b7e',600,'letter-spacing="1"')+txt(42,160,'Ali Ashrafpour',57,'#102d45',700)+txt(45,218,'AI for Therapeutic',42,'#0d666d',700)+txt(45,265,'Protein Design',42,'#0d666d',700)+txt(46,304,'Learning from biological sequences and structures.',19,'#405c70')+txt(46,332,'Designing with uncertainty. Evaluating with rigor.',19,'#405c70')
for x,w,s in [(45,170,'PROTEIN DESIGN'),(224,157,'MOLECULAR AI'),(390,162,'REPRODUCIBLE AI')]:base+=f'<rect x="{x}" y="356" width="{w}" height="32" rx="7" fill="#fff" stroke="#cddfe5"/>'+txt(x+11,377,s,12,'#315669',700,'letter-spacing=".5"')
base+=txt(642,48,'STRUCTURAL VIEW / 01',13,'#527487',700,'letter-spacing="1.5"')+txt(642,390,'PDB 1CRN  ·  Cα ribbon approximation',13,'#496577',600)+txt(1028,390,'46 RESIDUES',12,'#527487',700)
for x,c,l in [(1028,'#0d9488','Helix'),(1028,'#2c64d3','Sheet'),(1028,'#856abf','Loop')]:
    y={'Helix':77,'Sheet':100,'Loop':123}[l];base+=f'<circle cx="{x}" cy="{y-4}" r="4" fill="{c}"/>'+txt(x+10,y,l,12,'#4f6574')
# SMIL frames, with first frame visible when animation is not supported.
frames=48; groups=[]
for i in range(frames):
    values=['inline' if j==i else 'none' for j in range(frames)]; values.append(values[0]); times=';'.join(f'{j/frames:.6f}' for j in range(frames+1)); display='inline' if i==0 else 'none'
    groups.append(f'<g display="{display}"><animate attributeName="display" values="{";".join(values)}" keyTimes="{times}" calcMode="discrete" dur="7.2s" repeatCount="indefinite"/>{scene(.55+2*math.pi*i/frames)}</g>')
(ROOT/'banner.svg').write_text(svg(1200,420,base+''.join(groups)))
(AS/'protein-static.svg').write_text(svg(1200,420,base+scene(.55)))
# Actual coordinate data for a self-contained Canvas viewer on the Pages site.
import json
(ROOT/'docs/structure.js').write_text('window.PROTEIN='+json.dumps({'points':P.round(5).tolist(),'left':left.round(5).tolist(),'right':right.round(5).tolist(),'normals':normals.round(5).tolist(),'types':types,'sequence':'TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN'},separators=(',',':'))+';\n')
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
