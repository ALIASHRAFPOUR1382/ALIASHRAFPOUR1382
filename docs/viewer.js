'use strict';
const $=id=>document.getElementById(id), canvas=$('canvas'), ctx=canvas.getContext('2d'), data=window.PROTEIN;
let yaw=.55,pitch=.45,playing=!matchMedia('(prefers-reduced-motion: reduce)').matches,drag=null,last=0,remoteViewer=null,requestId=0,remoteScript=null;
const palette={helix:[13,148,136],sheet:[44,100,211],loop:[133,106,191]};
const names={'1CRN':'Crambin · 1CRN','1CRN-full':'Crambin · deposited full coordinates','1L2Y':'Designed Trp-cage · 1L2Y','1HZH':'Human antibody b12 · 1HZH'};
function fit(){const r=canvas.getBoundingClientRect(),d=Math.min(devicePixelRatio||1,2);canvas.width=Math.max(1,Math.round(r.width*d));canvas.height=Math.max(1,Math.round(r.height*d));}
new ResizeObserver(fit).observe(canvas);fit();
function rot(p){let [x,y,z]=p;const a=Math.cos(yaw),b=Math.sin(yaw),c=Math.cos(pitch),d=Math.sin(pitch);const X=x*a+z*b,Z=-x*b+z*a;return [X,y*c-Z*d,y*d+Z*c];}
function draw(){
  const w=canvas.width,h=canvas.height,scale=Math.min(w,h)/27*Number($('zoom').value);
  ctx.clearRect(0,0,w,h);ctx.lineWidth=1;ctx.strokeStyle='#a5c9cf80';ctx.setLineDash([2,6]);ctx.beginPath();ctx.arc(w/2,h/2,Math.min(w,h)*.43,0,2*Math.PI);ctx.stroke();ctx.setLineDash([]);
  const rings=data.rings.map(r=>r.map(rot)),N=data.faceNormals.map(rot),items=[];
  const theta=-.48,c=Math.cos(theta),s=Math.sin(theta);function xy(p){return [w/2+scale*(p[0]*c-p[1]*s),h/2+scale*(p[0]*s+p[1]*c)];}
  const norm=v=>{const l=Math.hypot(...v);return v.map(x=>x/l);},light=norm([-.42,-.58,1]),half=norm([light[0],light[1],light[2]+1]),dot=(a,b)=>a.reduce((sum,v,j)=>sum+v*b[j],0);
  const k=rings[0].length;
  for(let i=0;i<rings.length-1;i++)for(let j=0;j<k;j++){
    const n=N[i*k+j];if(n[2]<-.03)continue;const next=(j+1)%k;
    const p=[rings[i][j],rings[i][next],rings[i+1][next],rings[i+1][j]],depth=p.reduce((a,v)=>a+v[2],0)/4;
    const diffuse=Math.max(0,dot(n,light)),spec=Math.max(0,dot(n,half))**14;
    const color=palette[data.types[i]].map((v,j)=>Math.round(Math.min(255,v*(.48+.60*diffuse)+[235,248,255][j]*(.10+.27*spec))));
    items.push({depth,p:p.map(xy),color:`rgb(${color.join(',')})`});
  }
  const pp=data.points.map(rot);for(const [i,j] of [[2,39],[3,31],[15,25]])items.push({depth:(pp[i][2]+pp[j][2])/2,p:[xy(pp[i]),xy(pp[j])],link:true});
  items.sort((a,b)=>a.depth-b.depth);ctx.lineJoin='round';
  for(const item of items){ctx.beginPath();item.p.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));if(item.link){ctx.strokeStyle='#a87937';ctx.lineWidth=1.2;ctx.setLineDash([3,4]);ctx.stroke();ctx.setLineDash([]);}else{ctx.closePath();ctx.fillStyle=ctx.strokeStyle=item.color;ctx.lineWidth=.65;ctx.fill();ctx.stroke();}}
}
canvas.addEventListener('keydown',e=>{const delta=.12;if(e.key==='ArrowLeft')yaw-=delta;else if(e.key==='ArrowRight')yaw+=delta;else if(e.key==='ArrowUp')pitch-=delta;else if(e.key==='ArrowDown')pitch+=delta;else return;e.preventDefault();});
function loop(t){const dt=Math.min((t-last)/1000,.05);last=t;if($('model').value==='1CRN'){if(playing&&!drag)yaw+=dt*Number($('speed').value);draw();}requestAnimationFrame(loop);}requestAnimationFrame(loop);
canvas.addEventListener('pointerdown',e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);});canvas.addEventListener('pointermove',e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.012;pitch+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];});for(const evt of ['pointerup','pointercancel','lostpointercapture'])canvas.addEventListener(evt,()=>drag=null);
function spinRemote(){if(remoteViewer)remoteViewer.spin(playing?'y':false,Number($('speed').value));}
function sync(){ $('pause').textContent=playing?'Pause':'Play';spinRemote();}sync();$('pause').onclick=()=>{playing=!playing;sync();};$('speed').oninput=spinRemote;$('reset').onclick=()=>{yaw=.55;pitch=.45;$('zoom').value=1;if(remoteViewer){remoteViewer.zoomTo();remoteViewer.render();}};
function library(){if(window.$3Dmol)return Promise.resolve();if(!remoteScript){remoteScript=new Promise((resolve,reject)=>{const el=document.createElement('script');el.src='https://3Dmol.org/build/3Dmol-min.js';el.onload=resolve;el.onerror=()=>{remoteScript=null;el.remove();reject(new Error('Molecular viewer library unavailable'));};document.head.appendChild(el);});}return remoteScript;}
$('model').onchange=async()=>{const id=$('model').value, pdbId=id==='1CRN-full'?'1CRN':id, token=++requestId;$('modelName').textContent=names[id];$('pdbLink').href='https://www.rcsb.org/structure/'+pdbId;if(remoteViewer){remoteViewer.spin(false);remoteViewer.clear();remoteViewer=null;}$('remote').replaceChildren();$('remote').classList.remove('active');canvas.style.visibility='visible';$('legend').style.display='flex';$('zoom').disabled=id!=='1CRN';if(id==='1CRN'){$('status').textContent='Local shaded Cα mesh. Rotation only; not molecular dynamics.';return;}$('status').textContent='Loading public PDB coordinates and the 3D viewer…';canvas.style.visibility='hidden';$('legend').style.display='none';try{const [_,response]=await Promise.all([library(),fetch('https://files.rcsb.org/download/'+pdbId+'.pdb',{signal:AbortSignal.timeout(20000)})]);if(!response.ok)throw Error('PDB download failed');const pdb=await response.text();if(token!==requestId)return;$('remote').classList.add('active');remoteViewer=$3Dmol.createViewer($('remote'),{backgroundColor:'white'});remoteViewer.addModel(pdb,'pdb');remoteViewer.setStyle({},{cartoon:{color:'spectrum'}});remoteViewer.zoomTo();remoteViewer.render();spinRemote();$('status').textContent='Deposited structure rendered by 3Dmol.js. Rotation is a viewing operation, not a physical simulation.';}catch(e){if(token!==requestId)return;$('remote').classList.remove('active');$('status').textContent='Live structure unavailable. Open the original RCSB record below or select 1CRN for the offline model.';}};
for(let i=0;i<data.sequence.length;i++){let r=i+1,el=document.createElement('span');el.textContent=data.sequence[i];el.className=(r>=7&&r<=19||r>=23&&r<=30)?'h':(r<=4||r>=32&&r<=35)?'s':'l';el.title='Residue '+r;$('sequence').append(el);}
