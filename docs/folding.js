const titles=["Amino-acid sequence", "Peptide chain", "Secondary structure", "Folded protein"], notes=["Sequence encodes residue order.", "Residues form a polypeptide backbone.", "Local helices and sheets emerge.", "A three-dimensional architecture emerges."];
const frames=[...document.querySelectorAll('.scene img')], buttons=[...document.querySelectorAll('[data-stage]')];
let stage=0, elapsed=0, last=performance.now(), playing=!matchMedia('(prefers-reduced-motion: reduce)').matches;
const play=document.getElementById('play'), bar=document.getElementById('bar');
function render(){frames.forEach((f,i)=>{f.classList.toggle('active',i===stage);f.setAttribute('aria-hidden',String(i!==stage));});buttons.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===stage)));document.getElementById('stageTitle').textContent=`0${stage+1} / 04 · ${titles[stage]}`;document.getElementById('stageNote').textContent=notes[stage];play.textContent=playing?'Pause':'Play';bar.style.width=(elapsed/5000*100)+'%';}
buttons.forEach(b=>b.addEventListener('click',()=>{stage=Number(b.dataset.stage);elapsed=0;playing=false;render();}));
play.addEventListener('click',()=>{playing=!playing;last=performance.now();render();});
document.getElementById('restart').addEventListener('click',()=>{stage=0;elapsed=0;last=performance.now();render();});
function tick(now){if(playing&&!document.hidden){elapsed+=Math.min(now-last,250);if(elapsed>=5000){stage=(stage+1)%4;elapsed-=5000;render();}bar.style.width=(elapsed/5000*100)+'%';}last=now;requestAnimationFrame(tick);}
render();requestAnimationFrame(tick);
