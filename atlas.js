// ProtPrism 12.0 — Interactive Mechanistic Interpretability & Biophysical Flow Explorer
'use strict';
const $=id=>document.getElementById(id), round=Math.round, clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const sea='#68ded2',blue='#79baf8',lilac='#baa3f8',gold='#ffc37e',pink='#ec9bbb',mint='#76dcbe',rose='#ed8fa0';
const paths={
 compare:'M3 5h9l5 5h4M3 19h9l5-5h4M3 5v14M18 7l3 3-3 3',
 camera:'M23 19a2 2 0 0 1-2 2H3a2 2 0 0 1-2-2V8a2 2 0 0 1 2-2h4l2-3h6l2 3h4a2 2 0 0 1 2 2z M12 17a4 4 0 1 0 0-8 4 4 0 0 0 0 8z',
 flow:'M3 6h5c4 0 4 12 8 12h5 M3 18h5c4 0 4-12 8-12h5 M3 12h18',
 neurons:'M4 5h2v2H4z M11 5h2v2h-2z M18 5h2v2h-2z M4 11h2v2H4z M11 11h2v2h-2z M18 11h2v2h-2z M4 17h2v2H4z M11 17h2v2h-2z M18 17h2v2h-2z',
 contact:'M9 5a2.5 2.5 0 1 1-5 0 2.5 2.5 0 0 1 5 0 M20 11a2.5 2.5 0 1 1-5 0 2.5 2.5 0 0 1 5 0 M11 19a2.5 2.5 0 1 1-5 0 2.5 2.5 0 0 1 5 0 M8.8 6.5l6.5 3.4 M15.5 12.5l-5 4.7 M7 8l1 8',
 arc:'M2 19h20M3 16C3 1 21 1 21 16M3 16C3 8 13 8 13 16',
 model:'M12 2 3 7v10l9 5 9-5V7z M3 7l9 5 9-5M12 12v10',
 stack:'M2 7l10-5 10 5-10 5z M2 12l10 5 10-5 M2 17l10 5 10-5',
 matrix:'M3 3h18v18H3z M9 3v18 M15 3v18 M3 9h18 M3 15h18',
 bars:'M4 20v-6 M10 20V4 M16 20V8 M22 20v-8',
 evidence:'M4 18h16M6 15l3-4 3 2 4-6 2 3',
 book:'M12 6Q6 3 2 5v15q4-2 10 0 6-2 10 0V5q-5-2-10 1v14',
 info:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0 M12 11v6 M12 7v.5',
 download:'M4 15v5h16v-5M12 3v12M7 10l5 5 5-5',
 cloud:'M6 17A5 5 0 0 1 6 7a6.5 6.5 0 0 1 12 1 4.5 4.5 0 0 1 0 9M12 10v11 M8 17l4 4 4-4',
 helix:'M4 2c0 11 16 9 16 20M20 2C20 13 4 11 4 22M6 6h12M6 18h12',
 expand:'M3 8V3h5M16 3h5v5M21 16v5h-5M8 21H3v-5',
 fit:'M8 3H4v4M16 3h4v4M4 17v4h4M16 21h4v-4M7 7h10v10H7z',
 target:'M8 3H4v4M16 3h4v4M4 17v4h4M16 21h4v-4M16 12a4 4 0 1 1-8 0 4 4 0 1 1 8 0',
 side:'M3 4h18v16H3z M15 4v16 M8 9l3 3-3 3',
 list:'M4 6h1 M4 12h1 M4 18h1 M9 6h11 M9 12h11 M9 18h11',
 pin:'M9 3h9l-2 5 3 5H5l4-5z M12 13v8',
 chev:'M6 9l6 6 6-6',reset:'M4 10a8 8 0 1 1 1 7M4 4v6h6',
 prev:'M5 5v14 M19 5 8 12l11 7z',next:'M19 5v14 M5 5l11 7-11 7z',
 play:'M6 4l13 8-13 8z',pause:'M6 5h4v14H6z M14 5h4v14h-4z',
 wave:'M1 13h5l3-9 5 16 3-10 2 3h4',arrowLeft:'M21 12H3M10 5l-7 7 7 7',
 open:'M5 19 19 5M7 5h12v12'
};
const svg=n=>'<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="'+paths[n]+'"/></svg>';
document.querySelectorAll('i[data-icon]').forEach(x=>x.innerHTML=svg(x.dataset.icon));

// Curated benchmark proteins spanning 20 aa miniproteins up to 238 aa GFP beta-barrel
const examples={
 "Trp-cage":"NLYIQWLKDGGPSSGRPPPS",
 "Insulin B":"FVNQHLCGSHLVEALYLVCGERGFFYTPKT",
 "Villin HP35":"LSDEDFKAVFGMTRSAFANLPLWKQQNLKKEKGLF",
 "Crambin":"TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN",
 "Ubiquitin":"MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
 "Lysozyme C":"KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL",
 "Myoglobin":"VLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASEDLKKHGVTVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG",
 "T4 Lysozyme":"MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNCNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRCALINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL",
 "GFP":"MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
};
const LANDMARKS={
 "Trp-cage":[[6,"Core Trp"],[3,"Tyr cap"],[12,"3₁₀ helix"],[18,"Polyproline II"]],
 "Insulin B":[[7,"Disulfide"],[10,"Zn²⁺ His"],[19,"Disulfide"],[24,"Receptor Phe"]],
 "Villin HP35":[[6,"Phe core"],[10,"Phe core"],[17,"Phe core"],[23,"Helix 3 Trp"]],
 "Crambin":[[3,"SS C3-C40"],[10,"Salt Arg"],[16,"SS C16-C26"],[32,"SS C4-C32"]],
 "Ubiquitin":[[44,"Hydrophobic patch"],[48,"Proteasome tag"],[63,"Signaling tag"],[76,"C-term Gly"]],
 "Lysozyme C":[[35,"Catalytic acid"],[52,"Nucleophile"],[62,"Cleft Trp"],[108,"Active Trp"],[6,"SS C6-C127"]],
 "Myoglobin":[[64,"Distal O₂ His"],[93,"Proximal heme His"],[43,"CD1 heme Phe"],[68,"Pocket Val"]],
 "T4 Lysozyme":[[11,"Catalytic Glu"],[20,"Catalytic Asp"],[96,"Stability Arg"],[99,"Cavity Leu"],[102,"Core Met"]],
 "GFP":[[65,"Chromophore S"],[66,"Chromophore Y"],[67,"Chromophore G"],[96,"Cyclization R"],[148,"H-bond gate"],[203,"Spectral T"],[222,"Proton wire"]]
};
const BIO={
 A:{n:'Alanine',cls:'Hydrophobic',col:'#60a5fa',kd:1.8,mw:89,chg:'0'},
 V:{n:'Valine',cls:'Hydrophobic',col:'#60a5fa',kd:4.2,mw:117,chg:'0'},
 I:{n:'Isoleucine',cls:'Hydrophobic',col:'#60a5fa',kd:4.5,mw:131,chg:'0'},
 L:{n:'Leucine',cls:'Hydrophobic',col:'#60a5fa',kd:3.8,mw:131,chg:'0'},
 M:{n:'Methionine',cls:'Hydrophobic',col:'#60a5fa',kd:1.9,mw:149,chg:'0'},
 F:{n:'Phenylalanine',cls:'Aromatic',col:'#fbbf24',kd:2.8,mw:165,chg:'0'},
 W:{n:'Tryptophan',cls:'Aromatic',col:'#fbbf24',kd:-0.9,mw:204,chg:'0'},
 Y:{n:'Tyrosine',cls:'Aromatic',col:'#fbbf24',kd:-1.3,mw:181,chg:'0'},
 K:{n:'Lysine',cls:'Positive (+)',col:'#34d399',kd:-3.9,mw:146,chg:'+1'},
 R:{n:'Arginine',cls:'Positive (+)',col:'#34d399',kd:-4.5,mw:174,chg:'+1'},
 H:{n:'Histidine',cls:'Positive (+)',col:'#34d399',kd:-3.2,mw:155,chg:'+0.1'},
 D:{n:'Aspartate',cls:'Negative (−)',col:'#fb7185',kd:-3.5,mw:133,chg:'−1'},
 E:{n:'Glutamate',cls:'Negative (−)',col:'#fb7185',kd:-3.5,mw:147,chg:'−1'},
 S:{n:'Serine',cls:'Polar',col:'#c084fc',kd:-0.8,mw:105,chg:'0'},
 T:{n:'Threonine',cls:'Polar',col:'#c084fc',kd:-0.7,mw:119,chg:'0'},
 N:{n:'Asparagine',cls:'Polar',col:'#c084fc',kd:-3.5,mw:132,chg:'0'},
 Q:{n:'Glutamine',cls:'Polar',col:'#c084fc',kd:-3.5,mw:146,chg:'0'},
 C:{n:'Cysteine',cls:'Polar',col:'#c084fc',kd:2.5,mw:121,chg:'0'},
 G:{n:'Glycine',cls:'Special',col:'#94a3b8',kd:-0.4,mw:75,chg:'0'},
 P:{n:'Proline',cls:'Special',col:'#94a3b8',kd:-1.6,mw:115,chg:'0'},
 X:{n:'Unknown',cls:'Unknown',col:'#64748b',kd:0.0,mw:110,chg:'?'}
};
const AA=Object.fromEntries(Object.entries(BIO).map(([k,v])=>[k,v.n]));

function bioPillsHtml(bp){
 if(!bp)return '';
 if(bp.unknown)return '<small>'+bp.unknown+' unknown residues. Chemical descriptors omitted.</small>';
 return `<div class="bioPills">
  <span class="bioPill" title="Grand Average of Hydropathy (Kyte-Doolittle)">GRAVY ${bp.gravy>0?'+':''}${fmt(bp.gravy,2)}</span>
  <span class="bioPill" title="Estimated net charge of the free chain at pH 7.4">q₇.₄ ${bp.charge74>0?'+':''}${fmt(bp.charge74,1)}</span>
  <span class="bioPill" title="Estimated isoelectric point">pI ${fmt(bp.pI,1)}</span>
  <span class="bioPill" title="Aromatic residue fraction (F+W+Y)">Arom ${percent(bp.aromaticity,0)}</span>
  <span class="bioPill ${bp.lcrWarning?'warn':''}" title="Composition entropy in bits. Flagged for long repeats or low entropy.">${bp.lcrWarning?'⚠ LCR ':'H '}${fmt(bp.complexity,2)}b</span>
 </div>`;
}
const bioBadge=ch=>{if(ch==='X')return '<span class="bioBadge">Unknown residue · properties unavailable</span>';const b=BIO[ch]||BIO.X;return `<span class="bioBadge" title="KD is Kyte–Doolittle hydropathy. Mass is the approximate free amino acid mass. q is the approximate side-chain charge near pH 7."><i class="bioSwatch" style="background:${b.col}"></i>${b.cls} · KD ${b.kd>0?'+':''}${b.kd} · ${b.mw} Da · q ${b.chg}</span>`};
const num=x=>x.toLocaleString('en-US'), fmt=(x,d=3)=>x==null?'—':Number(x).toFixed(d);
function compact(x){for(const [v,s] of [[1e9,'B'],[1e6,'M'],[1e3,'K']])if(x>=v)return +(x/v).toFixed(2)+s;return ''+x}
const bytes=x=>x>=1e9?fmt(x/1e9,2)+' GB':fmt(x/1e6,x<1e8?1:0)+' MB';
const option=(v,t)=>new Option(t,v);
const mean=a=>a.reduce((s,n)=>s+n,0)/a.length;
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const sepColor=d=>d>=6?gold:(d===3||d===4)?lilac:blue;
const isCausal=q=>!!(q&&(q.causal||['gpt','mixtral','progen','rita'].includes(q.kind)));
const isMoE=q=>!!(q&&(q.kind==='mixtral'||q.experts));

let catalog,st={},m=null,c=null,gen=-1,view='model',index=1,r=5,j=0,choice='esm8',timer,toastTime,pollTime;
let linearVector=false,playing=false,moving=!matchMedia('(prefers-reduced-motion: reduce)').matches;
let selectedMeasure='flow',attHead=-1,headMetric='ent',pinned=null,delta=false,vecGrid=false,selectedGroup='',serial=0,activeData=null;
let flowDir='in',flowMode='direct',streamMode='residual',embedColor='bio';
let embedYaw=-.52,embedPitch=.26,embedYawT=-.52,embedPitchT=.26,pcaCur=null,rolloutCache=new Map();
let pView='site',lensMode='curve',topP=1.0,topK=20,sampledId=null,dmsData=null,dmsRunning=false,genProposal=null,genBusy=false,scanMode='fast_prefix';
let catFilter='all',expertId=0,pinnedPred=null,sweepData=null,sweepBusy=false,moeValues=null,showPcaTrail=true,interventionScope='site';
const layer=()=>m.layers[index], res=i=>m.seq[i]+(i+1), nres=()=>m.seq.length;
const LRU=new Map(),route=()=>'run/'+gen+'/';
const get=async(path,opts)=>{
 let lastErr;
 for(let attempt=0;attempt<3;attempt++){
  try{
   const a=await fetch(path,{cache:'no-store',...opts});
   if(!a.ok)throw Error('Local request failed ('+a.status+')');
   return a;
  }catch(e){
   lastErr=e;
   if(closedApp||opts?.method==='POST'||!(e instanceof TypeError)||attempt===2)throw e;
   await new Promise(res=>setTimeout(res,220*(attempt+1)));
  }
 }
 throw lastErr;
};
const json=async path=>(await get(path)).json();
async function post(path,data={}){
 const ans=await (await get(path,{method:'POST',headers:{'X-ProtPrism':'1','Content-Type':'application/json'},body:JSON.stringify(data)})).json();
 if(ans.error)throw Error(ans.error);return ans
}
function arr(key){
 const path=route()+key+'.npy';
 if(!LRU.has(path)){
  const promise=get(path).then(x=>x.arrayBuffer()).then(b=>{
   const u=new DataView(b);
   if(b.byteLength<16||u.getUint8(0)!==147||String.fromCharCode(...new Uint8Array(b,1,5))!=='NUMPY')throw Error('Invalid array header');
   const start=u.getUint8(6)===1?10+u.getUint16(8,true):12+u.getUint32(8,true);
   const hdr=new TextDecoder().decode(new Uint8Array(b,u.getUint8(6)===1?10:12,start-(u.getUint8(6)===1?10:12)));
   const shape=hdr.match(/'shape':\s*\(([^)]*)\)/)?.[1]?.split(',').map(s=>s.trim()).filter(Boolean).map(Number);
   if(!hdr.includes("'<f4'")||!hdr.includes('False')||!shape||shape.reduce((x,y)=>x*y,1)*4!==b.byteLength-start)throw Error('Unexpected shape or numeric type in '+key);
   return new Float32Array(b,start);
  }).catch(e=>{LRU.delete(path);throw e});
  LRU.set(path,promise);
  const bytesUsed=()=>[...LRU.values()].reduce((s,p)=>s+(p.byteSize||0),0);
  promise.then(a=>{promise.byteSize=a.byteLength;while(LRU.size>1&&bytesUsed()>96*1024*1024)LRU.delete(LRU.keys().next().value)},()=>{});
  if(LRU.size>72)LRU.delete(LRU.keys().next().value);
 }
 const hit=LRU.get(path);LRU.delete(path);LRU.set(path,hit);return hit;
}
function toast(t,ms=3800){$('toast').textContent=t;$('toast').hidden=false;clearTimeout(toastTime);toastTime=setTimeout(()=>$('toast').hidden=true,ms)}
function tip(e,t){let a=$('hover');a.hidden=false;a.textContent=t;a.style.left=clamp(e.clientX+13,5,innerWidth-a.offsetWidth-8)+'px';a.style.top=clamp(e.clientY+16,4,innerHeight-a.offsetHeight-9)+'px'}
function noTip(){$('hover').hidden=true}
function modal(title,html){pause();noTip();$('modalTitle').textContent=title;$('content').innerHTML=html;if(!$('modal').open)$('modal').showModal()}
document.querySelectorAll('[data-close]').forEach(b=>b.onclick=()=>b.closest('dialog').close());
document.querySelectorAll('dialog').forEach(d=>d.addEventListener('close',()=>{noTip();invalidate()}));

// High-DPI Publication PNG Snapshot Exporter
function snapshotPNG(){
 if(!m)return;
 if(view==='trace'&&!trReady())return toast('Wait for a live trace.');
 if(view==='params')return toast('Use the trace ZIP for the complete parameter inventory.');
 if((view==='science'&&!m)||(view==='compare'&&!cmpData)||(view==='contacts'&&!pairData)||(view==='mlp'&&!mlpValues&&!moeValues)||(view==='edge'&&!edgeValue)||(view==='predict'&&(pView==='dms'?!dmsData:lastProbe?.key!==probeKey()))||(view==='matrix'&&!activeData)||(view==='flow'&&$('saveFlow').disabled))return toast('Wait until the selected plot is ready.');
 const targetMap={trace:'trStream',science:'scienceChart',compare:'cmpMap',edge:'shiftPlot',model:'network',layer:'network',fold:'network',matrix:'heat',flow:'flowGraph',mlp:'unitGrid',contacts:'pairs',predict:pView==='dms'?'dmsGrid':'trajectory'};
 const src=$((targetMap[view])||'network');
 if(!src||!src.width||!src.height)return toast('No active visualization canvas to capture.');
 const prot=Object.keys(examples).find(k=>examples[k]===m.originalSequence)||'Custom input';
 const supportTitle=id=>$(id).value==='aa'?'20 aa':'full vocabulary';
 const hs=attHead<0?'head mean':'head '+(attHead+1);
 const cap={
  trace:view==='trace'?trName(tr.from)+' → '+trName(r)+' · '+trScope()+' · '+$('trMode').selectedOptions[0].text+' · full vocabulary · T = '+fmt(temp,2)+' · '+(tr.data.causal?'prefix':'masked query'):'',
  compare:view==='compare'?cmpChange()+' · '+$('cmpReceiver').textContent+' · '+$('cmpContext').textContent+' · T = '+fmt(temp,2):'',
  science:'Scientific evidence dashboard · '+$('scienceMetric').selectedOptions[0].text+' · '+$('scienceFingerprint').textContent,
  model:'Intact sequence · '+(flowDir==='arch'?'Block layout':'Projected source shares · '+flowDir+' · strongest links + self')+' · square-root RMS tiles',
  layer:layerName(layer())+' · RMS within plate · dotted lines show skip paths',
  flow:($('flowTitle').innerText||'Residue flow')+'  ·  '+$('flowLegend').innerText,
  matrix:(delta&&measure()==='cosine'?'Difference from '+pinned?.name+' · ':'')+titles[measure()]+(measure()==='attention'?' · '+hs:'')+' · rows and columns in model order',
  edge:view==='edge'?$('edgeSource').selectedOptions[0].text+' '+$('edgeDest').innerText+' · '+$('edgeHead').selectedOptions[0].text+' · '+edgeValue.context+' · T = '+fmt(temp,2)+' · '+supportTitle('edgeSupport'):'',
  contacts:$('pairTitle').innerText+' · min. gap '+$('sep').value+' aa'+(m.ref?' · PDB '+m.ref.pdb:''),
  mlp:layer().moe?'Normalized routing weights · top-2 experts':'Post-activation channels at '+res(r)+' · intact sequence',
  predict:pView==='dms'?'Site log ratios · T = 1 · relative to observed · 20 aa':$('pathTitle').innerText+' · '+task+' · '+supportTitle('alphabetMode')+' · T = '+fmt(temp,2)+(omit==='none'?'':' · '+omit+' L'+blockId+' ×'+fmt(alpha,2)),
  fold:'Cα coordinates · predicted structure'
 }[view]||view;
 const plots=view==='trace'?[[src,$('trLegend').textContent],[$('trPlot'),$('trPlotTitle').textContent+' · '+$('trNote').textContent]]:view==='compare'?[
  [$('cmpMap'),$('cmpScaleMode').selectedOptions[0].text+' · '+$('cmpScale').innerText+' · rows in model order'],
  [$('cmpPlot'),$('cmpPlotTitle').textContent+' · '+(cmpPlotMode==='lens'?'20 aa · final point is prediction':'signed contributions · common Δ direction per block')]
 ]:view==='edge'?[
  [$('edgePlot'),(edgeTab==='propagate'?'Downstream residual change · ':'Attention and message share · ')+$('edgeLegend').innerText],
  [src,'Change in probability · removal minus baseline · percentage points']
 ]:[[src,'']];
 const pad=28,w=Math.max(880,...plots.map(([pic])=>pic.width))+pad*2;
 const h=148+plots.reduce((a,[pic,t])=>a+pic.height+(t?36:0)+12,0);
 const out=document.createElement('canvas');out.width=w;out.height=h;
 const ctx=out.getContext('2d');
 ctx.fillStyle='#0a1422';ctx.fillRect(0,0,w,h);
 ctx.fillStyle='#75dfd4';ctx.font='600 20px "Segoe UI",Arial,sans-serif';
 ctx.fillText(c.name+'   /   '+prot+' · '+nres()+' aa   /   '+layer().title+'   /   '+res(r),pad,34,w-2*pad);
 ctx.fillStyle='#e2eaf5';ctx.font='15px "Segoe UI",Arial,sans-serif';
 ctx.fillText(cap.replace(/\s+/g,' '),pad,62,w-2*pad);
 let y=83;
 for(const [pic,label] of plots){
  if(label){
   ctx.fillStyle='#b9ccdf';ctx.font='14px "Segoe UI",Arial,sans-serif';
   ctx.fillText(label.replace(/\s+/g,' '),pad,y+16,w-2*pad);y+=36;
  }
  ctx.drawImage(pic,(w-pic.width)/2,y);y+=pic.height+12;
 }
 ctx.fillStyle='#102236';ctx.fillRect(0,h-46,w,46);
 ctx.fillStyle='#b8c9e4';ctx.font='13px Consolas,monospace';
 ctx.fillText('ProtPrism 12.0 · '+view.toUpperCase()+' · '+(m.direction==='cn'?'C→N':'N→C')+' · '+c.repo+' @ '+c.rev.slice(0,9)+' · input SHA256 '+m.sequenceSHA256.slice(0,12),pad,h-18,w-2*pad);
 out.toBlob(blob=>{
  if(!blob)return;
  const url=URL.createObjectURL(blob),a=document.createElement('a');
  a.href=url;a.download=`ProtPrism12-${m.key}-${view}-${res(r)}.png`;
  document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),10000);
  toast('Saved publication PNG snapshot.');
 },'image/png');
}
$('snapBtn').onclick=snapshotPNG;

function guide(){
 modal('ProtPrism: Mechanistic Tracing and Interventional Analysis for Protein Language Models',[
 '<h3>Start with a prediction</h3>',
 '<p>Trace (T) follows one masked site or one causal prefix. Use Trp-cage W6, sender Y3 and L3. Switch between attention, message share and projection. Test message reruns the model with that edge removed. For serial blocks it also repeats with the original MLP output held at the receiver. Open How to read for equations and controls. The Trace JSON includes the current test.</p>',
 '<h3>Follow an intact residue</h3>',
 '<p>Select W6 in Trp-cage. Use ↑ and ↓ to step through blocks. The thin colored strip encodes residue class. Each plate groups neighboring channels horizontally and positions vertically. Brightness represents tile RMS relative to the plate maximum on a square-root display scale. Compare exact magnitudes in the inspector. Shift-drag to pan and double-click to open a block.</p>',
 '<p>The white line marks the same position at each stage. Colored curves show up to five other sources or targets, plus self-attention in mint. In Both mode the top three in each direction appear, with dashed outgoing links. A dot follows the direction of computation. Width grows with the square root of each magnitude share. Color indicates sequence separation, which alone cannot identify a helix or a contact. Deep stacks show up to nine adjacent states around the selected layer.</p>',
 '<h3>Distinguish three measurements</h3>',
 '<p><b>Attention.</b> A row is a receiving query i. Column j supplies the value. The arc strip and Matrices display Aᵢⱼ for one head or the mean. Arcs are the top eight other residue keys. Their width is relative to the strongest visible key. Each full row includes boundary tokens.</p>',
 '<p><b>Projected messages.</b> For a block, cᵢⱼ = ∑ₕ Aₕᵢⱼ Wₒ,ₕ vₕⱼ. The value projection includes its bias. The shared output bias is counted once, outside the messages. Flow uses ‖cᵢⱼ‖₂ / ∑ₖ ‖cᵢₖ‖₂ over all tokens. The receiver is row i and the sender is column j. The flow ledger audits this full-token denominator before the residue-only crop is shown. Self-attention differs from the residual skip. Different messages can cancel. The alignment ratio ‖∑ c‖₂ / ∑ ‖c‖₂ quantifies cancellation. In Matrices the signed view projects c onto their sum. Negative values oppose that sum.</p>',
 '<p><b>Edge test.</b> Recompute a masked site or causal prefix. Subtract one source message, optionally for only one head. The operating point and attention weights in that block are fixed. The rest of the model runs again. Open Downstream Δh to see where the change appears in later layers. Each cell shows the root mean square of the difference over residual channels before final stack normalization. The export includes every token. Compare final probability shifts and Jensen–Shannon divergence in bits. This is a local model intervention. Alternative paths, nonlinear interactions and the choice of baseline matter.</p>',
 '<h3>Test a residue pair</h3>',
 '<p>Open Compare (C). With Trp-cage, W6 is held out and Y3 can be replaced by A. The heatmap shows the change at every residue in the same prediction context. Cyan marks the receiving site, amber the changed source. Use No change for an identity control. RMS is the Euclidean norm divided by the square root of the width. Relative change divides by the original norm. A zero denominator uses zero in the relative map.</p>',
 '<p>For each block at the receiver, Δh = Δh<sub>previous</sub> + Δattention + ΔMLP. The bars are signed projections of these terms onto the direction of Δh, measured in RMS units. Their sum recovers the line within numerical precision. They do not measure unique paths or a conserved flow. Switch to Token by depth for both readouts. Click an edge in Model to see its matrix entry. Use Edge test in the new prediction context.</p>',
 '<p><b>Message change.</b> Use the heatmap selector to isolate each sender’s contribution. For each attention head, Δ(AV) = ΔA × mean(V) + mean(A) × ΔV. Each mean uses the original and changed pass. The first term captures redistribution of attention, the second captures changes to the information sent. This symmetric split allocates their interaction equally. Both terms pass through the same output projection. The common output bias cancels. Summing rows, including special tokens, recovers the signed attention contribution along the receiver’s change. These are local changes at a layer. Earlier layers can already have mixed the source into other rows. A zero direction is undefined.</p>',
 '<p>In Contacts, gray gives the expected precision of random pairs matched to the top list by exact sequence gap. Average precision groups tied scores at a common threshold. AUROC counts tied scores as half a win. Head rankings refer to gap ≥6 and are exploratory. Annotation shortcuts are reference labels, never inferred functions.</p>',
 '<h3>Interpret the readout</h3>',
 '<p>The Model, MLP and geometry views trace the intact sequence. Predict uses a separate masked pass for ESM or a prefix for a causal decoder. A left-context ESM estimate is still a masked prediction. The C → N option reverses the input once. All displayed positions count in processing order. The original input is in the trace metadata.</p>',
 '<p>Temperature rescales output logits only. The 20-aa setting conditions on standard amino acids. Full vocabulary includes boundary and noncanonical tokens. Sampling filters restrict draws and do not alter the plotted distribution. A likelihood ratio compares model scores at T = 1. It cannot establish fitness or function. Depth curves apply the final head to intermediate states. Branch differences are readout changes. Head and MLP interventions in Predict operate at all positions.</p>',
 '<h3>Evidence dashboard</h3>',
 '<p>Evidence separates numerical checks from exploratory residue profiles. Attention-row, projected-message and residual-closure errors test the trace implementation. Hub score, drift, hidden norm and attention balance summarize the current sequence across layers. They are computational descriptors, not biological evidence. Export the JSON report to preserve the checkpoint revision, sequence hash, selected residue and check values.</p>',
 '<h3>Examine geometry and structure</h3>',
 '<p>Rollout multiplies (I + mean attention)/2 across all tokens as a routing heuristic. It omits value projections and MLPs. PCA fits one basis per compatible state family after centering and RMS scaling each layer. Trails compare representations in that same basis. The connecting line follows sequence order. Only Contacts and Structure use physical coordinates. MLP correlations and head rankings are exploratory comparisons within one input.</p>',
 '<p>All measurements in this guide are generated from the current ProtPrism run.</p>',
 '<p>Space plays or pauses. ← → change residues. ↑ ↓ change layers. Enter opens the block. W opens Flow. V opens Evidence. C opens Compare. E opens Edge test. P opens Predict. M opens MLP. S saves a figure. R resets the camera. I toggles the inspector. Esc returns to Model.</p>',
 '<div class="line"><button id="unload">Release model memory</button><button id="exit">Exit ProtPrism</button></div>'].join(''));
 $('unload').disabled=!!st.busy;$('unload').onclick=async()=>{await post('stop');$('modal').close();toast('Model released. Your recorded trace remains available.')};
 $('exit').onclick=async()=>{closedApp=true;if(sseConn){try{sseConn.close()}catch{}sseConn=null}clearTimeout(pollTime);cancelAnimationFrame(frame);pause();m=null;serial++;document.onvisibilitychange=null;
  await post('exit');$('modal').close();document.body.classList.add('closed');document.body.insertAdjacentHTML('beforeend','<div class="goodbye">ProtPrism has stopped. You can close this window.</div>');if(window.opener)window.close()};
}
$('guideBtn').onclick=guide;

function provenance(){
 if(!m)return;
 modal(c.name,'<p>'+esc(c.note)+'</p><div class="label">'+(gen===0?'Initialising':'Local inference')+'</div>'+
 '<p>'+nres()+' residues · '+m.layers.length+' captured states · '+esc(m.hardware)+' · '+fmt(m.elapsed,2)+' s for trace and export<br>'+esc(m.time)+'</p>'+
 '<p>Checkpoint revision<br><code>'+c.rev+'</code></p>'+
 details(layer())+
 '<p>PyTorch '+esc(m.torch)+' · Transformers '+esc(m.transformers)+' · NumPy '+esc(m.numpy)+'</p><p class="footnote">Runtime and weights<br><code>'+esc(st.home)+'</code></p>');
}
$('source').onclick=$('info').onclick=provenance;
$('exportBtn').onclick=()=>{if(!m)return;modal('Export trace','<p>'+c.name+' · '+nres()+' residues. Exports include your sequence. For a masked or prefix trace and its current test, use JSON in Trace.</p>'+
 '<a class="button primary" href="'+route()+'all.zip" download>Intact sequence · ZIP</a><p class="footnote">Includes NumPy vectors, attention, message shares, signed projections, APC, and rollout matrices, model revision, parameter inventory, per-residue CSV, FASTA and interpretation notes.</p>'+
 '<a class="button" href="'+route()+'residues.csv" download>Residue metrics · CSV</a>'+(m.plddt?'<a class="button" href="'+route()+'fold.pdb" download>Final structure · PDB</a>':'')+
 '<a class="button" href="'+route()+'trace.json" download="atlas-trace.json">Run metadata · JSON</a>')};

function selectModel(key){
 choice=key;const q=catalog[key], cached=st.cached.includes(key),dev=$('device').value;
 for(let b of $('catalog').children)b.classList.toggle('active',b.dataset.key===key);
 $('alphabet').textContent=q.kind==='fold'||q.noX?'20 standard residues':'20 standard residues + X';$('choice').textContent=q.name;$('size').textContent=(cached?'Cached · ':'')+bytes(q.size);
 $('repo').textContent='Checkpoint revision · '+q.rev;
 $('note').textContent=q.note;$('recycleBox').hidden=q.kind!=='fold';
 $('dirBox').hidden=!q.dirTokens;
 if(!q.dirTokens)$('direction').value='nc';
 $('resources').textContent=(q.kind==='fold'?'36 stem + 48 trunk + 8 structure steps. Allow ample RAM and fast storage. ':(isMoE(q)?'Sparse MoE causal decoder ('+q.experts+' experts · top-'+q.expertsPerTok+')':isCausal(q)?'Causal decoder':q.kind==='esm'?'Masked encoder':'Encoder')+' · '+q.depth+' layers · '+q.heads+' heads · '+num(q.width)+' channels · up to '+q.limit+' aa. ')+
 (dev==='cuda'?'Requires a compatible NVIDIA driver. ':'')+
 (st.ready.includes(dev)?(cached?'Runtime ready. Cached files are verified at load.':'Runtime ready. This checkpoint downloads on first use.'):'First use installs a private '+(dev==='cpu'?'CPU':'CUDA')+' runtime. Allow several GB of disk space.');
 $('inputError').textContent='';updateLength();
}
function updateLength(){
 const val=$('seq').value.trim().replace(/^>[^\r\n]*/,'').replace(/\s/g,'').toUpperCase();
 $('length').textContent=val.length+' / '+catalog[choice].limit+' aa';
 $('example').value=Object.keys(examples).find(k=>examples[k]===val)||'Custom';
}
$('seq').oninput=updateLength;
$('example').onchange=()=>{if($('example').value==='Custom'){$('seq').focus();$('seq').select();return}$('seq').value=examples[$('example').value];updateLength()};
$('device').onchange=()=>selectModel(choice);
function renderCatalogList(){
 $('catalog').replaceChildren();
 $('catFilter').querySelectorAll('button').forEach(b=>b.classList.toggle('active',b.dataset.cf===catFilter));
 for(const [key,q] of Object.entries(catalog)){
  if(catFilter==='causal'&&!isCausal(q))continue;
  if(catFilter==='enc'&&(isCausal(q)||q.kind==='fold'))continue;
  if(catFilter==='fold'&&q.kind!=='fold')continue;
  const b=document.createElement('button');b.dataset.key=key;
  const tag=isMoE(q)?'<span class="catTag moe">MoE</span>':isCausal(q)?'<span class="catTag causal">Causal</span>':'';
  b.innerHTML='<span>'+q.name+tag+'</span><small>'+(st.cached.includes(key)?'<span class="teal">✓ </span>':'')+bytes(q.size)+'</small>';
  b.onclick=()=>selectModel(key);$('catalog').append(b);
 }
 if($('catalog').querySelector('[data-key="'+choice+'"]'))selectModel(choice);
 else if($('catalog').firstElementChild)selectModel($('catalog').firstElementChild.dataset.key);
}
$('catFilter').querySelectorAll('button').forEach(b=>b.onclick=()=>{catFilter=b.dataset.cf;renderCatalogList()});
function loadDialog(){
 if(!catalog||!st.cached)return;
 requestedForecast=null;
 pause();noTip();catFilter='all';
 $('seq').value=m?m.originalSequence:examples['Trp-cage'];$('device').value=m?m.device:'cpu';
 $('direction').value=m?.direction||'nc';$('run').disabled=st.busy;
 choice=m?m.key:choice;renderCatalogList();$('load').showModal();
}
$('openLoad').onclick=$('modelName').onclick=$('seqBtn').onclick=loadDialog;
$('run').onclick=async()=>{
 $('run').disabled=true;
 try{
  await post('run',{key:choice,seq:$('seq').value,device:$('device').value,recycles:+$('recycles').value,direction:$('direction').value});
  $('load').close();st.busy=true;pollSoon();
 }catch(e){$('inputError').textContent=e.message}finally{$('run').disabled=false}
};
$('cancel').onclick=async()=>{await post('stop');pollSoon()};

let runningPoll=false,urgent=false,closedApp=false,pollFails=0,sseConn=null;
function pollSoon(){if(runningPoll){urgent=true;return}clearTimeout(pollTime);poll()}
async function poll(){
 if(runningPoll||closedApp)return;
 runningPoll=true;
 let delay=10000;
 try{
  const old=st;st=await json('state');pollFails=0;if(closedApp)return;
  if(st.hasTrace&&gen!==st.generation){
   const trace=await json('run/'+st.generation+'/trace.json');
   useTrace(trace,st.generation);
  }
  $('waiting').hidden=!!m;$('hello').textContent=st.busy?st.phase:'Choose a model to begin';
  $('openLoad').disabled=st.busy;$('progress').hidden=!st.busy;
  if(st.busy){
   $('phase').textContent=st.phase;$('meter').value=st.progress;
   $('timing').textContent=fmt(st.progress,0)+'%  ·  '+(st.total?bytes(st.received)+' of '+bytes(st.total)+'  ·  '+fmt(st.rate/1e6,1)+' MB/s  ·  ~'+Math.ceil(st.eta)+' s':catalog[st.key].name+'  ·  local engine');
   delay=360;
  }else if(st.error&&(old.busy||old.error!==st.error)){
   if($('load').open)$('load').close();
   modal('Trace unavailable','<p>'+esc(st.error)+'</p><p class="footnote">The previous result is preserved. Log file in <code>'+esc(st.home)+'</code></p><button id="retry">Choose a model</button>');
   $('retry').onclick=()=>{$('modal').close();loadDialog()};
  }else if(!m&&!$('load').open&&!$('modal').open)loadDialog();
  else if(old.busy&&st.phase==='Cancelled')toast('Cancelled. Downloaded chunks will be reused.');
 }catch(e){
  pollFails++;
  if(pollFails>=3&&e instanceof TypeError){
   toast('Local ProtPrism.exe engine is not responding. Relaunch ProtPrism.exe if it was closed.',8000);
  }else{
   toast(e.message+' · checking the local connection',4000);
  }
  delay=2500;
 }
 finally{runningPoll=false;pollTime=setTimeout(poll,urgent?50:delay);urgent=false}
}

let requestedForecast=null;
$('switchGPT').onclick=()=>{
 if(st.busy)return toast('Wait until the current run is complete.');
 loadDialog();catFilter='causal';renderCatalogList();selectModel('gpt');
 requestedForecast={from:gen,seq:m.seq,site:Math.max(0,r-1)};
 $('note').textContent=r>0?'The same sequence opens in Predict. The causal model reads through '+res(r-1)+' to score '+res(r)+'.':
  'This view reads at an existing residue. The first available next-token prediction is for position 2, after '+res(0)+'.';
};

function renderLandmarks(){
 const box=$('landmarks');box.replaceChildren();
 const pname=Object.keys(examples).find(k=>examples[k]===m.seq);
 const list=pname?LANDMARKS[pname]:null;
 if(!list)return;
 for(const [pos1,label] of list){
  const idx=pos1-1;if(idx<0||idx>=nres())continue;
  const b=document.createElement('button');b.className='lmBtn'+(idx===r?' hot':'');
  b.dataset.pos=idx;b.innerHTML=`<span>${res(idx)}</span><em>${label}</em>`;
  b.title=`Jump to ${res(idx)} (${AA[m.seq[idx]]}) · ${label}`;
  b.onclick=()=>{pause();selectResidue(idx)};
  box.append(b);
 }
}

function drawMinimap(){
 if(!m)return;
 const el=$('seqMinimap'),w=el.clientWidth,h=el.clientHeight;
 if(!w||!h)return;
 const ctx=canvasSize(el),n=nres(),l=layer();
 // Smoothed Kyte-Doolittle hydropathy curve
 const win=n>100?4:2;
 const kdSmooth=Array.from({length:n},(_,i)=>{
  let s=0,cnt=0;
  for(let k=Math.max(0,i-win);k<=Math.min(n-1,i+win);k++){if(m.seq[k]!=='X'){s+=BIO[m.seq[k]].kd;cnt++}}
  return cnt?s/cnt:null;
 });
 const hubs=l.hubScore;
 const maxHub=hubs?Math.max(0.05,...hubs):1;
 // Center baseline
 ctx.strokeStyle='#1d2c42';ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(0,h/2);ctx.lineTo(w,h/2);ctx.stroke();
 // Hydropathy fill
 for(let i=0;i<n;i++){
  const x0=i*w/n,cw=Math.max(1.2,w/n);
  const v=kdSmooth[i]==null?0:clamp(kdSmooth[i]/4.5,-1,1);
  ctx.fillStyle=v>=0?'#f5b96158':'#45c9d458';
  const bh=Math.abs(v)*(h/2-2);
  ctx.fillRect(x0,v>=0?h/2-bh:h/2,cw,bh);
  if(hubs){
   const ht=clamp(hubs[i]/maxHub,0,1);
   if(ht>0.35){ctx.fillStyle=gold;ctx.globalAlpha=ht*0.85;ctx.fillRect(x0,0,Math.max(1.4,cw),3.5);ctx.globalAlpha=1}
  }
 }
 // Landmark ticks
 const pname=Object.keys(examples).find(k=>examples[k]===m.seq);
 if(pname&&LANDMARKS[pname]){
  ctx.fillStyle=lilac;
  for(const [pos1] of LANDMARKS[pname]){
   const lx=((pos1-0.5)/n)*w;
   ctx.fillRect(lx-1,h-4,2,4);
  }
 }
 // Active residue cursor
 const rx=((r+0.5)/n)*w;
 ctx.fillStyle=sea;ctx.fillRect(rx-1.5,0,3,h);
 const at=e=>clamp(Math.floor(e.offsetX/w*n),0,n-1);
 el.onpointerdown=e=>{el.setPointerCapture(e.pointerId);el.scrub=true;pause();selectResidue(at(e))};
 el.onpointermove=e=>{
  const i=at(e);
  if(el.scrub){if(i!==r)queueResidue(i);return}
  tip(e,`${res(i)} · ${BIO[m.seq[i]].n} (${BIO[m.seq[i]].cls})\nSmoothed KD: ${fmt(kdSmooth[i],2)}${hubs?' · Flow hub: '+fmt(hubs[i],2):''}`);
 };
 el.onpointerup=()=>{el.scrub=false};el.onpointercancel=()=>{el.scrub=false};el.onpointerleave=noTip;
}

function useTrace(trace,generation){
 const old=m,same=!!old&&trace.seq===old.seq,prior=r,forecastSite=requestedForecast?.site;
 const forecast=isCausal(trace.checkpoint)&&requestedForecast?.seq===trace.seq&&requestedForecast.from===gen;
 requestedForecast=null;
 pause();serial++;cancelAnimationFrame(scrubFrame);scrubFrame=0;LRU.clear();rolloutCache.clear();activeData=null;pcaCur=null;gen=generation;m=trace;c=m.checkpoint;resetLive();
 if(pinned&&pinned.seq!==m.seq){pinned=null;toast('Cleared the comparison because the input sequence changed.')}
 index=Math.min(3,c.depth);
 const pname=Object.keys(examples).find(k=>examples[k]===m.seq);
 const defaultSite=pname&&LANDMARKS[pname]?LANDMARKS[pname][0][0]-1:0;
 r=forecast?forecastSite:same?prior:Math.min(defaultSite,nres()-1);
 j=0;attHead=-1;selectedGroup='';selectedMeasure=layer().maps.includes('flow')?'flow':layer().heads?'attention':'cosine';delta=false;
 $('foldTab').hidden=!m.plddt;$('seqName').textContent=(pname||'Custom')+' · '+nres()+' aa';
 $('residues').replaceChildren(...Array.from(m.seq,(a,i)=>{
  let b=document.createElement('button');const bio=BIO[a]||BIO.X;
  b.textContent=a;b.style.setProperty('--bio',bio.col);
  b.title=res(i)+' · '+bio.n+' ('+bio.cls+')';b.onclick=()=>{pause();selectResidue(i)};return b
 }));
 renderLandmarks();
 $('jump').replaceChildren(...m.layers.map((l,i)=>option(i,l.title)));
 $('source').querySelector('span').textContent='Live · '+m.device.toUpperCase();
 $('weightSearch').value='';$('by').value='layer';textures.clear();setView(forecast?'predict':pinned?'matrix':m.vocab?'trace':'model');
}

function playback(){
 if(!m)return;
 const by=$('by').value==='layer',start=by&&view==='fold'?m.layers.findIndex(l=>l.ca):0;
 const v=by?index-start:r,max=(by?m.layers.length-start:nres())-1;
 $('timeline').max=max;$('timeline').value=v;$('timeline').style.setProperty('--pct',(100*v/Math.max(1,max))+'%');
 $('jump').value=index;$('prev').disabled=v===0;$('next').disabled=v===max;
 $('pos').textContent=(m.direction==='cn'?'C→N · ':'')+(r+1)+' / '+nres()+' aa';
 const aa=$('residues').children;
 for(let i=0;i<aa.length;i++)aa[i].classList.toggle('hot',i===r);
 traceMarks();
 for(const b of $('landmarks').children)b.classList.toggle('hot',+b.dataset.pos===r);
 for(let i=0;i<aa.length;i++)aa[i].classList.toggle('cmpSrc',view==='compare'&&i===cmpSrc);
 const el=aa[r],box=$('residues'),a=el.getBoundingClientRect(),b=box.getBoundingClientRect();
 if(a.left<b.left+5||a.right>b.right-5)box.scrollLeft+=a.left-b.left-b.width/2+a.width/2;
 drawMinimap();
}
function pause(){playing=false;clearTimeout(timer);$('play').innerHTML='<i>'+svg('play')+'</i>'}
function step(v){if($('by').value==='layer')setLayer(v+(view==='fold'?m.layers.findIndex(l=>l.ca):0));else selectResidue(v)}
function togglePlay(){
 if(!m)return;
 if(playing){pause();return}
 playing=true;$('play').innerHTML='<i>'+svg('pause')+'</i>';
 if(+$('timeline').value>=+$('timeline').max)step(0);
 function tick(){
  if(!playing)return;
  if(+$('timeline').value>=+$('timeline').max){pause();return}
  step(+$('timeline').value+1);
  timer=setTimeout(tick,850/+$('speed').value);
 }
 timer=setTimeout(tick,500/+$('speed').value);
}
$('play').onclick=togglePlay;
$('by').onchange=()=>{pause();playback()};
$('timeline').oninput=e=>{pause();step(+e.target.value)};
$('jump').onchange=e=>{pause();setLayer(+e.target.value)};
$('prev').onclick=()=>{pause();step(+$('timeline').value-1)};
$('next').onclick=()=>{pause();step(+$('timeline').value+1)};
$('restart').onclick=()=>{pause();step(0)};

let scrubFrame=0,nextResidue=null;
function queueResidue(i){
 nextResidue=i;
 if(!scrubFrame)scrubFrame=requestAnimationFrame(()=>{scrubFrame=0;if(m&&r!==nextResidue)selectResidue(nextResidue)});
}
function selectResidue(i){
 if(!m)return;
 r=clamp(i,0,nres()-1);sampledId=null;genProposal=null;sweepData=null;playback();noTip();
 if(studyViews.includes(view)){updateStudy();return}
 inspect();if(view==='matrix')paintHeat();
 if(view==='model'){buildScene();drawArcs();updateSceneHint();showTransition()}
 invalidate()
}
function setLayer(i){
 if(!m)return;
 index=clamp(i,0,m.layers.length-1);
 if(view==='fold'&&!layer().ca){view='model';resetCamera()}
 if(view==='mlp'&&!layer().mlp&&!layer().moe){view='model';resetCamera()}
 if((view==='layer'||view==='edge')&&index===0){view='model';resetCamera()}
 if(attHead>=layer().heads)attHead=-1;
 refresh();
}
function setView(v){
 if(!m)return;
 pause();noTip();
 if((v==='layer'||v==='edge')&&index===0)index=1;if(v==='edge'&&!m.vocab)return;
 if(v==='mlp'&&!layer().mlp&&!layer().moe){index=m.layers.findIndex(l=>l.mlp||l.moe);if(index<0){index=1;return}}
 if((v==='predict'||v==='compare'||v==='trace')&&!m.vocab)return;
 if(v==='contacts'&&!m.ref&&!m.contact)return;
 if(v!==view)$('bodyPanel').scrollTop=0;
 if(v==='fold'){if(!m.plddt)return;if(!layer().ca)index=m.layers.length-1}
 if(v==='params')selectedGroup='';
 view=v;resetCamera();refresh();
}
for(const b of $('nav').children)b.onclick=()=>setView(b.dataset.view);
$('backModel').onclick=()=>setView('model');
function collapse(hide){
 $('workspace').classList.toggle('collapsed',hide);$('inspector').hidden=hide;$('show').hidden=!hide;
 if(!hide&&m){if(studyViews.includes(view))updateStudy();else inspect()}
}
$('hide').onclick=()=>collapse(true);$('show').onclick=()=>collapse(false);

function refresh(){
 let l=layer();
 for(const b of $('nav').children){
  b.classList.toggle('selected',view===b.dataset.view);
  if(view===b.dataset.view){b.setAttribute('aria-current','page');if(b.offsetLeft<$('nav').scrollLeft||b.offsetLeft+b.offsetWidth>$('nav').clientWidth+$('nav').scrollLeft)b.scrollIntoView({block:'nearest',inline:'nearest'})}
  else b.removeAttribute('aria-current')
 }
 $('workspace').dataset.page=view;
 $('tracePane').hidden=view!=='trace';
 updateViewMenu();
 if(view!=='trace'){clearTimeout(tr.timer);tr.queued=null}
 $('comparePane').hidden=view!=='compare';$('flowPane').hidden=view!=='flow';$('edgePane').hidden=view!=='edge';$('sciencePane').hidden=view!=='science';
 $('contextActions').hidden=view!=='model';
 $('inspectBlock').textContent=index?'Open block '+index:'Open first block';
 $('tested').textContent='✓ '+m.checks.projectedBlocks+' projections checked';
 $('tested').onclick=provenance;$('inspectBlock').onclick=()=>setView('layer');
 $('predictPane').hidden=view!=='predict';$('neurons').hidden=view!=='mlp';$('contacts').hidden=view!=='contacts';
 $('scene').hidden=view==='matrix'||view==='params'||studyViews.includes(view);
 $('matrices').hidden=view!=='matrix';$('params').hidden=view!=='params';
 $('layerTools').hidden=view!=='layer';$('sceneControls').hidden=view!=='model';
 $('flowKeyBar').hidden=view!=='model'||flowDir==='arch';
 $('modelName').textContent=({trace:'Residue trace',model:c.name,compare:'Residue comparison',edge:'Single-message test',layer:l.title+' · '+layerName(l),flow:'Residue flow & embedding space',science:'Evidence dashboard',matrix:'Residue matrices',params:'Parameter map',fold:'Predicted backbone',predict:pView==='dms'?'Per-site likelihood ratios':isCausal(c)?'Next-token probabilities':'Masked-site probabilities',contacts:'Contact evidence',mlp:isMoE(c)?'MoE Expert Routing':'Inside the MLP'})[view];
 const info=view==='trace'?[[c.name,''],[isCausal(c)?'Causal prefix':'Masked site',''],[c.depth,'blocks'],[c.heads,'heads'],[m.direction==='cn'?'C → N':'N → C','']]:view==='model'?[[compact(m.total),'params'],[c.depth,c.kind==='fold'?'stem':'layers'],[c.heads,'heads'],...(isMoE(c)?[[c.experts+'E','top-'+(c.expertsPerTok||2)]]:[]),...(c.dirTokens?[[m.direction==='cn'?'C→N':'N→C','dir']]:[]),...(m.biophysics&&!m.biophysics.unknown?[['GRAVY '+(m.biophysics.gravy>0?'+':'')+fmt(m.biophysics.gravy,2),'pI '+fmt(m.biophysics.pI,1)]]:[])]:
 view==='compare'?[[c.name,''],[l.title,''],[isCausal(c)?'Causal prefix':'Masked site',''],['Paired','inference']]:
 view==='edge'?[[c.name,''],[l.title,''],[isCausal(c)?'Causal':'Masked','pass'],['Paired','inference']]:view==='flow'?[[c.name,''],[l.title,''],[fmt(l.effRank,1),'effective rank'],[l.meanDist!=null?fmt(l.meanDist,1)+' aa':fmt(l.anisotropy,2),l.meanDist!=null?'mean coupling':'anisotropy']]:
 view==='science'?[[c.name,''],[nres(),'residues'],[m.checks?.projectedBlocks||0,'checks'],[m.direction==='cn'?'C → N':'N → C','order']]:
 view==='predict'?[[c.name,''],[isCausal(c)?'Causal':'Masked','language model'],[m.vocab.length,'tokens']]:
 view==='mlp'?(l.moe?[[c.name,''],[l.title,''],[l.moe.experts+' experts','top-'+(c.expertsPerTok||2)+' · H='+fmt(l.moe.meanEntropy,2)+'b']]:[[c.name,''],[l.title,''],[num(l.mlp.width),l.mlp.activation+' channels']]):
 view==='contacts'?[[c.name,''],[nres(),'residues'],[m.ref?m.ref.pdb+' · '+m.ref.method:'No matched reference','']]:
 view==='fold'?[[c.name,''],[fmt(mean(m.plddt),1),'mean Cα pLDDT'],[fmt(m.ptm),'pTM'],[m.recycles,m.recycles===1?'recycle':'recycles']]:
 view==='params'?[[c.name,''],[num(m.parameters.length),'tensors'],['Unique','parameters']]:
 [[c.name,''],[view==='layer'?num(l.width):l.title,view==='layer'?'channels':''],[nres(),'residues']];
 $('specs').innerHTML=info.map(a=>'<span><b>'+a[0]+'</b> '+a[1]+'</span>').join('<em></em>');
 updateSceneHint();
 setupArcs();showTransition();
 playback();buildScene();invalidate();
 if(studyViews.includes(view)){serial++;activeData=null;openStudy();return}
 if(view==='params'){activeData=null;drawParams();return}
 const id=++serial;
 if(view==='matrix')matrixControls();
 activeData=null;
 inspect();
 const field=measure();
 const folder=index+'/';
 const file=field==='pae'?'pae':folder+(field==='attention'&&attHead>=0?'head'+attHead:field);
 Promise.all([arr(folder+'states'),arr(file),arr(folder+'cosine'),l.heads?arr(folder+'entropy'):null]).then(([h,map,cos,ent])=>{
  if(id!==serial)return;activeData={h,map,cos,field,ent};drawArcs();
  inspect();if(view==='matrix')paintHeat();
 }).catch(e=>{if(id===serial)toast(e.message)});
}
function updateSceneHint(){
 if(!m)return;
 $('flowKeyBar').innerHTML=dotText(sea,'Self')+dotText(blue,'1–2, 5')+dotText(lilac,'3–4')+dotText(gold,'≥6 aa');
 $('hint').textContent=view==='fold'?'Drag to orbit · Select a Cα atom · Wheel to zoom':
  view==='layer'?'Measured RMS tiles · arrows show operations · dashed skips · select a plate':
  flowDir==='arch'?'Block layout · tiles encode RMS within each plate · drag to orbit':
  'Intact · projected shares · top '+(flowDir==='both'?'3 each way':'5')+' + self · click a curve or double-click a block';
}

// Inspector, vector grid, attention head specialization & matrices
const titles={flow:'Projected share',magnitude:'Message magnitude',signed:'Signed alignment',apc:'Signed APC attention',attention:'Raw attention',rollout:'Attention rollout',cosine:'Cosine similarity',pair:'Pair-state norm',distance:'Cα distance',pae:'Final aligned error'};
function layerName(l){
 return ({input:'Token representation',encoder:c.kind==='mixtral'?'Mixtral MoE (8E·top2)':c.kind==='progen'?'ProGen2 (parallel)':c.kind==='rita'?'RITA rotary decoder':isCausal(c)?'Causal GPT-2':c.kind==='ankh'?'Gated T5':c.kind==='t5'?'T5 block':c.kind==='albert'?'Shared ALBERT':c.kind==='bert'?'BERT block':m.key.startsWith('esm1')?'ESM-1 block':'ESM-2 block',trunk:'Triangular block',ipa:'Invariant point attention'})[l.kind];
}
function measure(){
 const l=layer();
 if(view==='matrix'&&m.pae&&selectedMeasure==='pae')return 'pae';
 if(view==='matrix'&&l.maps.includes(selectedMeasure))return selectedMeasure;
 if(view==='model'&&l.maps.includes('attention'))return 'attention';
 return l.maps.at(-1);
}
function interpretation(field){
 return ({
  flow:'Magnitude of each projected value message divided by the sum of magnitudes over all sources, including special tokens. Rows receive from columns.',
  magnitude:'L2 norm in hidden units after combining heads by source. Shared output bias excluded. Rows receive from columns.',
  signed:'Projection on the bias-free attention output divided by its squared norm. Contributions can oppose one another. All-token rows sum to 1 unless the output is zero.',
  apc:'Signed deviation from a product-of-marginals background for symmetric mean attention. Off-diagonal only. This is not a contact probability.',
  attention:'Rows receive values from columns. The display omits boundary tokens without renormalizing. Inspect their share above.',
  rollout:'Heuristic from the input to this block. Each step uses half identity plus half mean attention over all tokens. Special tokens are cropped after multiplication.',
  cosine:'Pairwise cosine similarity in this hidden state. Range −1 to 1.',
  pair:'Pair-state L2 magnitude across channels.',
  distance:'Euclidean distance between predicted Cα atoms, in Å.',
  pae:'Expected position error in Å at the column residue after alignment on the row residue.'
 })[field];
}
function val(v,f){return ['attention','flow','rollout'].includes(f)?fmt(100*v,2)+'%':f==='distance'||f==='pae'?fmt(v,2)+' Å':fmt(v)}
function layerParams(l){
 let rows=m.parameters.filter(a=>a[4]===l.kind&&(a[5]===l.num||l.kind==='ipa')||a[4]==='shared'&&l.kind==='encoder');
 return rows.reduce((s,a)=>s+a[2],0)
}
const block=html=>'<div class="block">'+html+'</div>';
const numberBox=(a,b)=>'<div><span class="subline">'+a+'</span><b>'+b+'</b></div>';
const pairBox=(a,b,d,e)=>'<div class="numbers">'+numberBox(a,b)+numberBox(d,e)+'</div>';

function inspect(){
 if(!m||$('inspector').hidden||studyViews.includes(view))return;
 if(view==='params'){groupList();return}
 const l=layer(),f=measure(),w=l.width;
 $('inspectTitle').textContent=({model:'Residue inspector',layer:'Layer inspector',matrix:'Matrix inspector',fold:'Structure inspector'})[view];
 let panel=$('bodyPanel'),html='';
 let tag=view==='layer'?layerName(l):l.title;
 const attnShare=(l.attnNorm&&l.mlpNorm)?l.attnNorm[r]/Math.max(1e-8,l.attnNorm[r]+l.mlpNorm[r]):null;
 html+=block('<div class="line"><span class="label">'+tag+'</span><small>'+num(w)+' dims</small></div>'+
 '<div class="line"><div class="hero">'+res(r)+'<small>'+AA[m.seq[r]]+'</small></div><code>ID '+m.tokenIds[r]+'</code></div>'+
 bioBadge(m.seq[r])+
 (view==='fold'?
 pairBox('Final Cα pLDDT',fmt(m.plddt[r],1),'Final pTM',fmt(m.ptm))+'<div class="confKey"></div><div class="line footnote"><span>0</span><span>Final confidence</span><span>100</span></div>':
 '<div class="line"><span class="title">Hidden vector · intact</span><button class="plain" id="enlarge" title="Inspect all channels"><i>'+svg('open')+'</i></button></div>'+
 '<canvas id="vector"></canvas><div class="legend"><span><i class="dot"></i> Positive</span><span><i class="dot" style="background:'+lilac+'"></i> Negative</span><button id="vecScale" class="subtle" title="Toggle linear or asinh scale">'+(linearVector?'Linear':'Asinh')+'</button><button id="vecMode">'+(vecGrid?'Bars':'Grid')+'</button></div>'+
 pairBox('L2 norm',fmt(l.norm[r],2),'Layer drift',l.drift[r]&&l.drift[r]<.001?l.drift[r].toExponential(2):fmt(l.drift[r]))+
 (attnShare!=null?pairBox('‖Attn update‖₂',fmt(l.attnNorm[r],2),'‖MLP update‖₂',fmt(l.mlpNorm[r],2)):'')));
 if(view==='matrix'){
  html=block(`<div class="line"><div class="hero">${res(r)}<small>${AA[m.seq[r]]}</small></div><code>${layer().title}</code></div>${bioBadge(m.seq[r])}`+attentionMass(f))
 }
 if(view==='layer'){
  const p=layerParams(l),shared=c.kind==='albert'&&l.kind==='encoder'||l.kind==='ipa';
  const details=l.kind==='trunk'?'Sequence updates use pair bias. Triangle operations then update pair features.':l.kind==='ipa'?'The same structure module updates residue frames, torsions and atom coordinates at each step.':
    c.heads+' attention heads · '+(isMoE(c)?c.experts+' MoE experts (top-'+(c.expertsPerTok||2)+', '+num(c.ff)+'d each)':num(c.ff)+' feed-forward width')+(c.kind==='albert'?' · shared across 12 passes':'');
  html+=block('<div class="line"><b class="title">'+(shared?'Shared module':'Block parameters')+'</b><code>'+compact(p)+'</code></div><div class="footnote">'+details+'</div><div class="actionRow"><button id="inspectWeights">Tensors ↗</button><button id="goFlow">Flow &amp; PCA ↗</button></div>');
 }else if(view==='matrix'){
  const layerId=pinned?esc(pinned.name):'';
  html+=block('<b class="title">'+(delta&&f==='cosine'?'Cosine difference':titles[f])+(f==='attention'?(attHead<0?' · head mean':' · head '+(attHead+1)):'')+'</b><div class="footnote">'+(delta&&f==='cosine'?'Current minus pinned cosine. The scale is symmetric about zero and fits the largest absolute difference.':interpretation(f))+'</div>'+
    (pinned?'<div class="label">Pinned comparison</div><small>'+layerId+'</small><div class="line">Linear CKA <b class="teal" id="cka">—</b></div><button id="toggleDiff">'+(delta?'Show current matrix':'Show cosine difference')+'</button>':
    '<small>Pin this layer, then change the step or load the same sequence in another encoder to compare.</small>'));
 }else if(view==='fold'){
  html+=block('<span class="title">Structure refinement</span><select id="structureStep" aria-label="Refinement step"></select><p class="footnote">Backbone through predicted Cα positions. Colors reflect the final pLDDT, including on earlier steps.</p><a class="button" download href="'+route()+'fold.pdb">Save final PDB</a>');
 }
 if(view==='model'&&m.vocab)html+=miniBox();
 if(['model','layer'].includes(view))html+=quality(l);
 if(view==='layer'&&l.update)html+=block('<b>Signed block update · '+fmt(l.update.net[r],3)+' L2</b>'+
  pairBox('Attention',signedValue(l.update.attention[r]),'MLP',signedValue(l.update.mlp[r]))+
  '<small>Projection of each update on their combined direction. Negative values oppose the net change. The two values sum to its length.</small>');
 if(view==='matrix'&&m.vocab&&l.decomposition&&(!isCausal(c)||j<=r)&&['flow','attention','magnitude','signed'].includes(f))
  html+=block((validCmp(j)?'<button id="compareCell">Compare inputs at '+res(j)+' ↗</button>':'')+'<button id="testCell">Test '+res(j)+' → '+(isCausal(c)?res(r):'mask '+(r+1))+' ↗</button>');

 if((view==='layer'||view==='matrix'&&['attention','flow','apc'].includes(f))&&l.headStats)html+=headBox(l);
 if(activeData&&view!=='layer'&&!(view==='matrix'&&delta)&&!(view==='model'&&m.vocab)){
  const v=activeData.map.subarray(r*nres(),(r+1)*nres()),asc=['distance','pae'].includes(f);
  const items=Array.from(v,(value,i)=>({i,value})).filter(t=>t.i!==r&&(!['attention','flow','apc'].includes(f)||t.value>0)).sort((a,b)=>(a.value-b.value)*(asc?1:-1)).slice(0,4);
  const top=Math.max(...items.map(a=>Math.abs(a.value)),1e-10);
  let rows=items.map(({i,value})=>'<button class="rank" data-r="'+i+'"><span>'+res(i)+'</span><b><i style="background:'+sepColor(Math.abs(i-r))+';width:'+Math.abs(value)/top*100+'%"></i></b><span>'+val(value,f)+'</span></button>').join('');
  const title=f==='magnitude'?'Largest messages → '+res(r):f==='signed'?'Most aligned → '+res(r):f==='attention'?'Attention into '+res(r):f==='flow'?'Projected share → '+res(r):f==='apc'?'Highest APC scores · '+res(r):f==='rollout'?'Rollout into '+res(r):asc?(f==='distance'?'Nearest Cα atoms':'Lowest aligned error'):f==='pair'?'Largest pair norms':'Most similar residues';
  html+=block('<div class="line"><b class="title">'+title+'</b><button title="Open matrix" class="plain" id="seeMap"><i>'+svg('open')+'</i></button></div><div class="ranks">'+rows+'</div><small>Sequence gap in aa · amber ≥6, violet 3–4, blue 1–2 or 5.</small>');
 }
 if(view==='layer')html+=block('<button id="seeMap">Open residue matrices ↗</button>');
 const scroll=panel.scrollTop;panel.innerHTML=html;panel.scrollTop=scroll;
 bindExtras();
 if($('vector')){
  $('vecScale').onclick=()=>{linearVector=!linearVector;inspect()};
  $('vecMode').onclick=()=>{vecGrid=!vecGrid;inspect()};
  $('enlarge').onclick=()=>{if(!activeData)return;modal(res(r)+' · '+l.title,'<p>'+w+' channels · '+(linearVector?'linear':'signed asinh')+' scale. Hover for the raw value.</p><canvas id="largeVector"></canvas><div id="coordinate" class="mono">Positive in mint · negative in violet</div><a class="button" download="states.npy" href="'+route()+index+'/states.npy">Save layer vectors · NumPy</a>');plotVector($('largeVector'),true)};
  if(activeData)plotVector($('vector'),vecGrid);
 }
 if($('seeMap'))$('seeMap').onclick=()=>{selectedMeasure=f;setView('matrix')};
 if($('goFlow'))$('goFlow').onclick=()=>setView('flow');
 if($('structureStep')){
  $('structureStep').replaceChildren(...m.layers.filter(t=>t.ca).map(t=>option(t.i,t.title)));$('structureStep').value=index;
  $('structureStep').onchange=e=>setLayer(+e.target.value);
 }
 if($('inspectWeights'))$('inspectWeights').onclick=()=>{
  const find=l.kind==='trunk'?'trunk.blocks.'+(l.num-1)+'.':l.kind==='ipa'?'trunk.structure_module.':c.kind==='mixtral'?'model.layers.'+(l.num-1)+'.':c.kind==='rita'?'layers.'+(l.num-1)+'.':isCausal(c)?'transformer.h.'+(l.num-1)+'.':c.kind==='albert'?'albert_layer_groups.':(c.kind==='t5'||c.kind==='ankh'?'encoder.block.':'encoder.layer.')+(l.num-1)+'.';
  $('weightSearch').value=find;setView('params')
 };
 if($('toggleDiff')){
  if(activeData)$('cka').textContent=fmt(cka(activeData.cos,l.norm,pinned.cos,pinned.norm),4);
  $('toggleDiff').onclick=()=>{delta=!delta;if(delta)selectedMeasure='cosine';refresh()};
 }
 bindQuality();panel.querySelectorAll('[data-r]').forEach(x=>x.onclick=()=>{pause();selectResidue(+x.dataset.r)});
}

function canvasSize(el,width=el.clientWidth,height=el.clientHeight){
 const dpr=Math.min(devicePixelRatio||1,2);
 const x=Math.max(1,round(width*dpr)), y=Math.max(1,round(height*dpr)),ctx=el.getContext('2d');
 if(el.width!==x||el.height!==y){el.width=x;el.height=y}
 else if(ctx.reset)ctx.reset();else el.width=x;
 ctx.setTransform(dpr,0,0,dpr,0,0);return ctx;
}
function plotVector(el,grid){
 const dim=layer().width,vec=activeData.h.subarray(r*dim,(r+1)*dim),w=el.clientWidth,h=el.clientHeight,ctx=canvasSize(el);
 if(!w||!h)return;
 const absolute=vec.map(Math.abs).sort(),max=Math.max(1e-10,absolute[dim-1]),scale=Math.max(1e-10,absolute[dim>>1]);
 const amplitude=v=>linearVector?v/max:Math.asinh(v/scale)/Math.asinh(max/scale);
 const cols=grid?Math.ceil(Math.sqrt(dim*w/h)):Math.min(dim,Math.floor(w/2)),rows=Math.ceil(dim/cols);
 if(grid){
  for(let i=0;i<dim;i++){
   ctx.fillStyle=vec[i]<0?lilac:sea;ctx.globalAlpha=.08+.92*Math.abs(amplitude(vec[i]));
   ctx.fillRect(i%cols*w/cols,Math.floor(i/cols)*h/rows,Math.max(1,w/cols-.8),Math.max(1,h/rows-.8));
  }
 }else{
  ctx.fillStyle='#455366';ctx.fillRect(0,h/2,w,1);
  for(let i=0;i<cols;i++){
   const a=vec.subarray(Math.floor(i*dim/cols),Math.floor((i+1)*dim/cols));
   for(const v of [Math.min(0,...a),Math.max(0,...a)]){
    if(!v)continue;ctx.fillStyle=v<0?lilac:sea;
    ctx.fillRect(i*w/cols,h/2-Math.sign(v),Math.max(1,w/cols-.7),-amplitude(v)*(h/2-2));
   }
  }
 }
 el.onpointermove=e=>{
  let x=clamp(Math.floor(e.offsetX/w*cols),0,cols-1),i=grid?x+Math.floor(e.offsetY/h*rows)*cols:Math.floor(x*dim/cols);
  if(i>=dim)return noTip();
  if(!grid)for(let a=i+1;a<Math.floor((x+1)*dim/cols);a++)if((e.offsetY<h/2?1:-1)*(vec[a]-vec[i])>0)i=a;
  let t='Channel '+(i+1)+'   '+vec[i].toPrecision(7);
  if(el.id==='largeVector')$('coordinate').textContent=t;else tip(e,t);
 };el.onpointerleave=noTip;
}

function cka(a,s,b,t){
 const n=s.length;if(n<3)return null;
 function center(c,d){
  const u=new Float64Array(c.length),rows=new Float64Array(n);
  for(let y=0;y<n;y++)for(let x=0;x<n;x++){const i=y*n+x;u[i]=c[i]*d[y]*d[x];rows[y]+=u[i]/n}
  const avg=mean(rows);
  for(let y=0;y<n;y++)for(let x=0;x<n;x++)u[y*n+x]+=avg-rows[y]-rows[x];
  return u
 }
 const k=center(a,s),l=center(b,t);let kl=0,kk=0,ll=0;
 for(let i=0;i<k.length;i++){kl+=k[i]*l[i];kk+=k[i]*k[i];ll+=l[i]*l[i]}
 return kk*ll>1e-20?clamp(kl/Math.sqrt(kk*ll),0,1):null;
}
function matrixControls(){
 const l=layer(),ms=[...l.maps];
 $('matrixAxis').textContent=['attention','flow','signed','magnitude','rollout'].includes(measure())?
  'Rows receive at L'+index+'   ←   columns supply from '+(measure()==='rollout'?'input':'L'+(index-1))+'   ·   model order':
  'Rows and columns follow model order';if(m.pae)ms.push('pae');
 $('measure').replaceChildren(...ms.map(s=>option(s,titles[s]||s)));$('measure').value=measure();
 $('head').hidden=measure()!=='attention';
 $('head').replaceChildren(option(-1,'Head mean'),...Array.from({length:l.heads},(_,i)=>option(i,'Head '+(i+1)+(l.headStats?' · '+l.headStats[i][6]:''))));
 $('head').value=attHead;$('pin').innerHTML='<i>'+svg('pin')+'</i>'+(pinned?'Unpin':'Pin layer');
 $('heat').style.opacity='.35';
}
$('measure').onchange=e=>{delta=false;selectedMeasure=e.target.value;refresh()};
$('head').onchange=e=>{attHead=+e.target.value;refresh()};
$('pin').onclick=()=>{
 if(!activeData)return;
 pinned=pinned?null:{name:c.name+' · '+layer().title,seq:m.seq,cos:activeData.cos.slice(),norm:layer().norm.slice()};
 delta=false;refresh();
};
function paintHeat(){
 if(!activeData||view!=='matrix')return;
 const canvas=$('heat'),box=$('matrixSlot'),side=Math.floor(Math.min(box.clientWidth,box.clientHeight)),n=nres();
 if(!side)return;
 canvas.style.width=canvas.style.height=side+'px';canvas.style.opacity=1;
 const ctx=canvasSize(canvas,side,side),a=activeData;
 const margin=side>245?32:17, size=side-margin-2;
 ctx.translate(margin,margin);
 const diff=!!(pinned&&delta&&a.field==='cosine');
 const data=diff?a.cos.map((v,i)=>v-pinned.cos[i]):a.map;
 const unsigned=!['cosine','signed','apc'].includes(a.field);
 let max=unsigned?data.reduce((b,x)=>Math.max(b,x),0):diff||a.field!=='cosine'?Math.max(.000001,data.reduce((b,x)=>Math.max(b,Math.abs(x)),0)):1;
 if(max===0)max=1;
 const min=unsigned?0:-max;
 const pal=unsigned?[[11,19,36],[43,111,179],[74,220,196],[255,227,144]]:[[167,128,255],[19,27,48],[76,233,208]];
 const gradient=pal.map(a=>'rgb('+a.join(',')+')').join(',');
 $('gradient').style.background='linear-gradient(90deg,'+gradient+')';
 $('lo').textContent=val(min,a.field);$('hi').textContent=val(max,a.field);
 const raw=document.createElement('canvas');raw.width=raw.height=n;const rc=raw.getContext('2d'),im=rc.createImageData(n,n);
 for(let i=0;i<data.length;i++){
  const y=clamp((data[i]-min)/(max-min),0,.999999)*(pal.length-1),k=Math.floor(y),t=y-k;
  for(let p=0;p<3;p++)im.data[4*i+p]=pal[k][p]*(1-t)+pal[k+1][p]*t;
  im.data[i*4+3]=255;
 }
 rc.putImageData(im,0,0);ctx.imageSmoothingEnabled=false;ctx.drawImage(raw,0,0,size,size);
 ctx.textAlign='center';ctx.textBaseline='middle';ctx.font='10px Consolas, monospace';
 const spacing=size/n;
 for(let k=0;k<n;k++){
  const coord=(k+.5)*spacing,txt=spacing>=20&&margin>20?res(k):k+1;
  if(k===r||k%Math.max(1,Math.ceil(14/spacing))===0&&Math.abs(k-r)*spacing>=14){
   ctx.fillStyle=k===r?sea:'#a0b0c9';ctx.fillText(txt,-margin*.55,coord)
  }
  if(k===j||k%Math.max(1,Math.ceil((n<100?22:30)/spacing))===0&&Math.abs(k-j)*spacing>=(n<100?18:25)){
   ctx.fillStyle=k===j?gold:'#a0b0c9';ctx.fillText(txt,coord,-margin*.49)
  }
 }
 ctx.strokeStyle='#ffffffba';ctx.lineWidth=1;ctx.strokeRect(.5,(r+.5)*size/n,size-1,0);ctx.strokeRect((j+.5)*size/n,0,0,size);
 function read(y,x){$('cellDetail').textContent=(diff?'Δ cosine   ':'')+(['attention','flow','signed','magnitude','rollout'].includes(a.field)?res(x)+' → '+res(y):res(y)+' · '+res(x))+'    '+val(data[y*n+x],a.field)+'   ·   |i − j| = '+Math.abs(y-x)}
 function coords(e){return [clamp(Math.floor(n*(e.offsetY-margin)/size),0,n-1),clamp(Math.floor(n*(e.offsetX-margin)/size),0,n-1)]}
 read(r,j);canvas.onpointermove=e=>read(...coords(e));canvas.onpointerleave=()=>read(r,j);
 canvas.onclick=e=>{pause();const p=coords(e);j=p[1];selectResidue(p[0])};
}

let groups=[];
function drawParams(){
 serial++;const d=new Map();
 for(const [,key,q] of m.parameters)d.set(key,(d.get(key)||0)+q);
 const colors=['#9090fc','#4ddac4','#f3b266','#629feb','#e08bcf','#87dfa0','#d3c4ff','#f49988','#93c7ec','#dfdc8d','#77bbbd','#bb95e9','#bdc8d9'];
 groups=[...d.entries()].sort((a,b)=>b[1]-a[1]).map(([key,q],i)=>({key,q,color:colors[i%colors.length]}));
 $('count').textContent=num(m.total);
 $('bits').onchange=()=>{
  const b=+$('bits').value;$('bytes').textContent=bytes(m.parameters.reduce((s,a)=>s+a[2]*(b||(a[6]==='float32'?32:16))/8,0))
 };$('bits').onchange();
 const target=$('tree');target.replaceChildren();
 function split(items,x,y,w,h){
  if(items.length===1){
   const {key,q,color}=items[0],b=document.createElement('button');
   b.className='tile'+(key===selectedGroup?' picked':'');b.title=key+' · '+num(q);b.setAttribute('aria-label',b.title);
   Object.assign(b.style,{left:x+'%',top:y+'%',width:w+'%',height:h+'%',backgroundColor:color});
   if(w*target.clientWidth>15000&&h*target.clientHeight>6200)b.innerHTML='<span>'+key+'</span><span>'+fmt(q*100/m.total,1)+'%</span>';
   b.onclick=()=>pickGroup(key);target.append(b);return
  }
  const total=items.reduce((s,t)=>s+t.q,0);let i=1,a=items[0].q;
  while(i<items.length-1&&Math.abs(a+items[i].q-total/2)<Math.abs(a-total/2))a+=items[i++];
  const f=a/total,wide=w*target.clientWidth>=h*target.clientHeight;
  split(items.slice(0,i),x,y,wide?w*f:w,wide?h:h*f);
  split(items.slice(i),wide?x+w*f:x,wide?y:y+h*f,wide?w*(1-f):w,wide?h:h*(1-f));
 }
 split(groups,0,0,100,100);weightRows();inspect();
}
function pickGroup(key){selectedGroup=selectedGroup===key?'':key;$('weightSearch').value='';drawParams()}
function groupList(){
 $('inspectTitle').textContent='Weight groups';
 $('bodyPanel').innerHTML=block('<div>'+groups.map(({key,q,color},i)=>'<button class="group '+(selectedGroup===key?'active':'')+'" data-g="'+i+'"><span class="dot" style="background:'+color+';box-shadow:none"></span><span>'+key+'</span><small>'+compact(q)+' · '+(q/m.total<.001?'&lt;0.1':fmt(q*100/m.total,1))+'%</small></button>').join('')+'</div>')+
 block('<p class="footnote">Each shared parameter appears once. Tensor counts cover the loaded model and may include unused auxiliary heads. Selecting a group filters the tensor list.</p><button id="allWeights">All tensors</button>');
 $('bodyPanel').querySelectorAll('[data-g]').forEach(x=>x.onclick=()=>pickGroup(groups[+x.dataset.g].key));
 $('allWeights').onclick=()=>pickGroup('');
}
function weightRows(){
 const q=$('weightSearch').value.toLowerCase(),rows=m.parameters.filter(a=>(!selectedGroup||a[1]===selectedGroup)&&a[0].toLowerCase().includes(q));
 $('groupName').textContent=(selectedGroup||'Tensors')+' · '+num(rows.length);
 $('weightTable').innerHTML=rows.map(a=>'<div class="tensor"><span>'+esc(a[0])+'</span><span>'+a[3].join(' × ')+'</span><b>'+num(a[2])+'</b></div>').join('')||'<small>No matching tensor names.</small>';
}
$('weightSearch').oninput=weightRows;

// =========================================================================
// ORTHOGRAPHIC 3D ENGINE — DAMPED CAMERA + BIDIRECTIONAL NORM-WEIGHTED FLOW
// =========================================================================
const canvas=$('network'),context=canvas.getContext('2d',{alpha:true}),base=document.createElement('canvas'),textures=new Map();
let width=0,height=0,dpr=1,camera={yaw:.57,pitch:.165,zoom:1,dx:0,dy:0},camTarget={...camera},dirty=true;
let levels=[],labels=[],hits=[],sparks=[],atoms=[],callouts=[],drag=null,hovered=null,frame=0,lastPaint=0;
function setCameraPreset(mode){
 const p=mode==='side'?{yaw:.20,pitch:.06,zoom:1.05,dx:0,dy:0}:mode==='front'?{yaw:1.25,pitch:.14,zoom:1.08,dx:0,dy:0}:mode==='top'?{yaw:.12,pitch:1.18,zoom:1.0,dx:0,dy:0}:{yaw:.57,pitch:.165,zoom:1,dx:0,dy:0};
 camTarget={...p};
 document.querySelectorAll('[data-cam]').forEach(b=>b.classList.toggle('active',b.dataset.cam===mode));
 invalidate();
}
function resetCamera(){setCameraPreset('iso')}
function invalidate(){dirty=true;if(!frame)frame=requestAnimationFrame(render)}
document.querySelectorAll('[data-cam]').forEach(b=>b.onclick=()=>setCameraPreset(b.dataset.cam));
$('flowDirSwitch').querySelectorAll('button').forEach(b=>b.onclick=()=>{
 flowDir=b.dataset.fdir;
 $('flowDirSwitch').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x===b));
 $('flowKeyBar').hidden=view!=='model'||flowDir==='arch';
 updateSceneHint();showTransition();invalidate();
});

let layoutKey='',sceneFrom=null,sceneStart=0,sceneAnimating=false;
const reduceMotion=matchMedia('(prefers-reduced-motion: reduce)');
const tint=i=>mix('#63b9ef','#ac91ee',clamp((i-1)/Math.max(1,c.depth-1),0,1));
function buildScene(){
 if(!m||$('scene').hidden||view==='fold')return;
 const prev=levels.flat(),key=gen+'/'+view+'/'+index+'/'+$('alone').checked;
 levels=[];labels=[];hovered=null;
 const l=layer(),add=(i,x,color,title,tile,extra={})=>{
  const p={x,y:0,z:0,w:94,h:276,from:i,to:i,color,title,tile,active:i===index,...extra};
  levels.push([p]);return p;
 };
 if(view==='model'){
  // A sliding window preserves physical adjacency. No edge ever jumps over hidden blocks.
  const list=m.layers, k=Math.min(9,list.length),first=clamp(index-4,0,list.length-k),last=first+k-1;
  const output=last===list.length-1&&!!m.outputTile;
  const xmin=-465,xmax=output?335:465, gap=(xmax-xmin-((index>first)?100:0))/(k-1);
  for(let i=first;i<=last;i++){
   const L=list[i],col=i===0?sea:L.kind==='ipa'?gold:L.kind==='trunk'?mint:tint(i);
   const name=i===0?'Embedding':(L.kind==='encoder'?'L':L.kind==='trunk'?'T':'S')+String(L.num).padStart(2,'0');
   const label=(first>0&&i===first?'…  ':'')+name+(i===last&&last<list.length-1?'  …':'');
   add(i,xmin+(i-first)*gap+(i>=index&&index>first?100:0),col,label,L,
      {w:Math.min(126,gap*1.03),h:i===0?252:284,prev:i===index-1,showShare:i>first});
  }
  if(output)add(last,475,gold,'Logits',m.outputTile,{output:true,active:false,h:203,w:93});
 }else{
  const prev=m.layers[index-1],s=l.tiles,post=['bert','albert'].includes(c.kind),parallel=c.kind==='progen';
  const base=(tag,txt,tile,color,x,y,h,action)=>add(index,x,color,txt,tile,{tag,detail:txt,action,y,h,w:94,active:false});
  if(l.kind!=='encoder'){
   base('in','Previous state',prev,sea,-280,0,240,'cosine');
   base('out',l.kind==='trunk'?'Trunk state':'Structure state',l,gold,280,0,240,l.kind==='trunk'?'pair':'distance');
   labels.push(['in','out',0,'stage transition']);
  }else{
   const spread=$('alone').checked?1:.86;
   const node=(t,txt,data,col,x,y,h,act)=>base(t,txt,data,col,x*spread,y,h,act);
   const wire=(a,b,bend=0,txt='')=>labels.push([a,b,bend,txt]);
   node('in','Input',prev,sea,-477,0,218,'cosine');
   node('att','QK → A',s.attention,blue,-305,-88,119,'attention');
   node('v','Values',s.value,blue,-305,parallel?32:88,parallel?78:119,'values');
   node('proj','AV → Wₒ',s.projected,blue,-130,parallel?-82:0,175,'attentionUpdate');
   wire('in','att');wire('in','v');wire('att','proj');wire('v','proj');
   if(parallel){
    node('wide','MLP',l.mlp?.tile,lilac,-30,132,100,'mlp');
    node('ff','MLP out',s.ffn,lilac,196,132,100,'mlpUpdate');
    wire('in','wide',150);wire('proj','out');wire('wide','ff');wire('ff','out');
    wire('in','out',-240,'skip');
   }else if(!s.ffn){
    wire('proj','out');wire('in','out',-220,'residual path');
   }else{
    if(s.mid){
     node('mid','Add',s.mid,sea,12,0,188,'mid');
     wire('in','mid',-218,'skip');wire('proj','mid');
    }else{
     node('mid','Add + LN',null,sea,12,0,62,'cosine');
     wire('in','mid',-218,'skip');wire('proj','mid');
    }
    node('wide',l.moe?'Top-2 gate':'MLP',l.mlp?.tile||s.router,lilac,165,0,256,'mlp');
    node('ff',l.moe?'MoE out':'MLP out',s.ffn,pink,319,0,179,'mlpUpdate');
    wire('mid','wide');wire('wide','ff');wire('ff','out');wire('mid','out',198,'skip');
   }
   node('out',post?'Add + LN':'Output',l,gold,478,0,219,'cosine');
  }
 }
 if(layoutKey!==key){
  const before=layoutKey.split('/');
  sceneFrom=prev.length&&+before[0]===gen&&!reduceMotion.matches?prev:null;
  if(sceneFrom){
   for(const [p] of levels){
    const from=sceneFrom.find(q=>q.from===p.from&&q.tag===p.tag&&q.output===p.output)||
       sceneFrom.find(q=>q.active)||sceneFrom[Math.floor(sceneFrom.length/2)];
    p.origin={x:from.x,y:from.y,h:from.h,w:from.w};
   }
   sceneStart=performance.now();
  }
  layoutKey=key;
 }
}
function mix(a,b,x){
 let q='#';for(const k of [1,3,5])q+=round(parseInt(a.slice(k,k+2),16)*(1-x)+parseInt(b.slice(k,k+2),16)*x).toString(16).padStart(2,'0');return q
}
function sprite(color){
 const id='glow'+color;
 if(textures.has(id))return textures.get(id);
 const a=document.createElement('canvas');a.width=a.height=64;const g=a.getContext('2d');
 let grad=g.createRadialGradient(32,32,0,32,32,32);grad.addColorStop(0,'#ffffff');grad.addColorStop(.12,color);grad.addColorStop(.32,color+'75');grad.addColorStop(1,color+'00');
 g.fillStyle=grad;g.fillRect(0,0,64,64);textures.set(id,a);return a;
}
function glow(ctx,x,y,color,size){ctx.drawImage(sprite(color),x-size/2,y-size/2,size,size)}
function plateTexture(p){
 const s=p.tile;
 if(!s)return null;
 const id=[gen,p.from,p.tag||'state',p.output||false,p.color,s.tileRows,s.tileCols].join('/');
 if(textures.has(id))return textures.get(id);
 const a=document.createElement('canvas'),nx=s.tileCols,ny=s.tileRows;
 const w=a.width=nx*12+16,h=a.height=Math.max(360,ny*10),g=a.getContext('2d');
 const dx=(w-16)/nx,dy=h/ny;
 g.fillStyle='#0c1828';g.fillRect(0,0,w,h);
 for(let i=0;i<ny;i++)for(let j=0;j<nx;j++){
  const t=s.texture[i*nx+j]/255;
  const c0=mix('#132335',p.color,Math.sqrt(t));
  g.fillStyle=t>.77?mix(c0,'#eaffff',(t-.77)*2.8):c0;
  g.fillRect(10+j*dx,i*dy+1,dx-1.6,Math.max(1,dy-1.8));
 }
 for(let k=0;k<nres();k++){
  g.fillStyle=BIO[m.seq[k]].col;g.fillRect(0,k*h/nres(),6,Math.max(1,h/nres()));
 }
 if(textures.size>110)textures.clear();
 textures.set(id,a);return a;
}
function ortho(scale){
 const cy=Math.cos(camera.yaw),sy=Math.sin(camera.yaw),cp=Math.cos(camera.pitch),sp=Math.sin(camera.pitch);
 const s=scale*camera.zoom;
 return (x,y,z)=>[width/2+camera.dx+(x*cy-z*sy)*s,height*.51+camera.dy+(y*cp+(x*sy+z*cy)*sp)*s,(x*sy+z*cy)*cp-y*sp];
}
function poly(ctx,P){
 ctx.beginPath();ctx.moveTo(P[0][0],P[0][1]);for(let i=1;i<P.length;i++)ctx.lineTo(P[i][0],P[i][1]);ctx.closePath();
}
function yOfResidue(idx,p){return p.y+((idx+.5)/nres()-.5)*p.h}
function renderPlate(ctx,p,P){
 const center=P(p.x,p.y,0),hot=p.active||p===hovered;
 const corners=dx=>[[-1,1],[-1,-1],[1,-1],[1,1]].map(([a,b])=>P(p.x+dx,p.y+a*p.h/2,b*p.w/2));
 let near=corners(3),far=corners(-3);
 if(near[0][2]<far[0][2])[near,far]=[far,near];
 const [a,b,,d]=near;
 ctx.save();
 poly(ctx,far);ctx.fillStyle='#0c1929';ctx.fill();ctx.lineWidth=1;ctx.strokeStyle=p.color+'95';ctx.stroke();
 ctx.fillStyle=p.color+'32';
 for(let i=0;i<4;i++){const j=(i+1)%4;poly(ctx,[far[i],near[i],near[j],far[j]]);ctx.fill()}
 if(p.tile){
  ctx.save();ctx.transform(b[0]-a[0],b[1]-a[1],d[0]-a[0],d[1]-a[1],a[0],a[1]);
  ctx.globalAlpha=hot?1:.9;ctx.drawImage(plateTexture(p),0,0,1,1);ctx.restore();
 }
 poly(ctx,near);ctx.lineWidth=hot?1.8:1;ctx.strokeStyle=hot?'#ebffff':p.color;
 ctx.shadowColor=p.color;ctx.shadowBlur=hot?9:2;ctx.stroke();ctx.shadowBlur=0;
 if(p.tile){
  const y=yOfResidue(r,p),s=P(p.x,y,-p.w/2),t=P(p.x,y,p.w/2);
  ctx.strokeStyle='#e2fff9';ctx.lineWidth=hot?2.3:1.3;
  ctx.beginPath();ctx.moveTo(s[0],s[1]);ctx.lineTo(t[0],t[1]);ctx.stroke();
 }
 ctx.restore();hits.push({p:p.basePlate||p,poly:near,center});
}
function bezier(u,q,s,v,t){
 const a=1-t,A=a*a*a,B=3*a*a*t,C=3*a*t*t,D=t*t*t;
 return [A*u[0]+B*q[0]+C*s[0]+D*v[0],A*u[1]+B*q[1]+C*s[1]+D*v[1]]
}
function drawNetwork(ctx){
 const scale=Math.min(width/926,height/(view==='layer'?468:418));
 const baseP=ortho(scale);
 // Space layers across the horizontal viewport while keeping residue rows legible.
 const spread=clamp(width/(scale*981),1,2.1);
 const P=(x,y,z)=>baseP(x*spread,y,z),tl=clamp((performance.now()-sceneStart)/340,0,1),t=1-Math.pow(1-tl,3);
 sceneAnimating=!!sceneFrom&&tl<1;
 const all=levels.flat().map(p=>{
  if(!sceneAnimating||!p.origin)return p;
  const a={...p,basePlate:p};
  for(const k of ['x','y','w','h'])a[k]=p.origin[k]*(1-t)+p[k]*t;
  return a;
 });
 $('tags').replaceChildren();
 const occupied=[];
 function label(x,y,txt,color,featured=false){
  ctx.save();ctx.font=(featured?'600 12px ':'11.5px ')+'"Cascadia Mono",Consolas,monospace';
  const half=ctx.measureText(txt).width/2+8;
  if(x<-10||x>width+10||y<-25||y>height+25){ctx.restore();return}
  x=clamp(x,half+2,width-half-2);y=clamp(y,13,height-13);
  if(occupied.some(a=>Math.abs(a.x-x)<a.half+half+1&&Math.abs(a.y-y)<24)){ctx.restore();return}
  occupied.push({x,y,half});ctx.beginPath();ctx.roundRect(x-half,y-11,half*2,22,5);
  ctx.fillStyle=featured?'#122934':'#0a1422f5';ctx.fill();
  if(featured){ctx.strokeStyle=color+'a0';ctx.lineWidth=1;ctx.stroke()}
  ctx.fillStyle=color;ctx.textAlign='center';ctx.textBaseline='middle';ctx.fillText(txt,x,y+.5);ctx.restore();
 }
 function wire(a,b,from,to,col,weight,bend=0,dashed=false,selected=false){
  const dx=b.x-a.x,ya=from===null?a.y:yOfResidue(from,a),yb=to===null?b.y:yOfResidue(to,b);
  const u=P(a.x,ya,-a.w/2),v=P(b.x,yb,b.w/2),q=P(a.x+dx*.42,ya+bend,-a.w*.23),s=P(b.x-dx*.42,yb+bend,b.w*.23);
  const strength=Math.sqrt(Math.max(0,weight));
  ctx.save();ctx.lineWidth=weight<0?1.35:.8+5*strength;
  if(dashed)ctx.setLineDash([4,3]);
  ctx.globalAlpha=weight<0?.69:clamp((selected?.64:.32)+strength,.2,.96);
  ctx.strokeStyle=col;ctx.beginPath();ctx.moveTo(...u.slice(0,2));ctx.bezierCurveTo(q[0],q[1],s[0],s[1],v[0],v[1]);ctx.stroke();
  if(weight>=0){
   ctx.fillStyle=col;ctx.beginPath();ctx.arc(u[0],u[1],1.45+3*strength,0,Math.PI*2);ctx.fill();
   ctx.beginPath();ctx.arc(v[0],v[1],1.65+3*strength,0,Math.PI*2);ctx.fill();
   curves.push({points:[u,q,s,v],from,to,k:b.from,weight});
   if(!moving){
    const [cx,cy]=bezier(u,q,s,v,.7),[px,py]=bezier(u,q,s,v,.66);
    ctx.save();ctx.translate(cx,cy);ctx.rotate(Math.atan2(cy-py,cx-px));
    ctx.beginPath();ctx.moveTo(4,0);ctx.lineTo(-2,-2.8);ctx.lineTo(-2,2.8);ctx.closePath();ctx.fill();ctx.restore()
   }
   sparks.push({u,q,s,v,t:((from+1)*.177+(to+2)*.34+a.from*.217)%1,speed:.56,color:col,size:5+11*strength});
  }else{
   const [x,y]=bezier(u,q,s,v,.82),[x0,y0]=bezier(u,q,s,v,.79);
   ctx.translate(x,y);ctx.rotate(Math.atan2(y-y0,x-x0));ctx.fillStyle=col;
   ctx.beginPath();ctx.moveTo(4,0);ctx.lineTo(-3,-3);ctx.lineTo(-3,3);ctx.closePath();ctx.fill();
  }
  ctx.restore();return [u,q,s,v];
 }
 const leg=[];
 if(view==='layer'){
  for(const [ta,tb,bend,txt] of labels){
   const a=all.find(p=>p.tag===ta),b=all.find(p=>p.tag===tb);
   const v=wire(a,b,null,null,bend?sea:mix(a.color,b.color,.5),-1,bend,!!bend);
   if(txt){const xy=bezier(...v,.5);leg.push([xy[0],xy[1],txt,sea])}
  }
 }
 [...all].sort((a,b)=>P(a.x,a.y,0)[2]-P(b.x,b.y,0)[2]).forEach(p=>renderPlate(ctx,p,P));
 if(view==='model'){
  for(let i=1;i<all.length;i++){
   const a=all[i-1],b=all[i],L=m.layers[b.from];
   if(b.output){wire(a,b,r,r,gold,-1);continue}
   if(!L.decomposition||flowDir==='arch'){
    wire(a,b,null,null,'#8ca4bc',-1,0,true);continue
   }
   const edges=[],top=flowDir==='both'?3:5;
   if(flowDir!=='out')for(const [s,w] of L.flowIn[r][1].slice(0,top))edges.push([s,r,w,false]);
   if(flowDir!=='in')for(const [d,w] of L.flowOut[r].slice(0,top))edges.push([r,d,w,flowDir==='both']);
   const self=L.flowIn[r][0];if(self>0)wire(a,b,r,r,sea,self,0,false,b.active);
   edges.sort((x,y)=>x[2]-y[2]).forEach(([s,d,w,dashed])=>wire(a,b,s,d,sepColor(Math.abs(s-d)),w,0,dashed,b.active));
   if(b.active&&edges.length&&height>258){
    const [s,d,w]=edges.at(-1),q=P((a.x+b.x)*.5,-176,0);
    leg.push([q[0],q[1],res(s)+' → '+res(d)+'   '+percent(w,1),sepColor(Math.abs(s-d)),true]);
   }
  }
 }
 for(const v of leg)label(...v);
 for(const p of [...all].sort((x,y)=>Number(y.active)-Number(x.active))){
  const sign=view==='model'?1:(p.y<0||['proj','wide'].includes(p.tag)&&p.y===0?-1:1);
  const [x,y]=P(p.x,p.y+sign*(p.h*.5+36),0);
  label(x,y,p.title,p.active?'#b4fff3':p.color,p.active||p===hovered);
 }
}
function conf(v){return v>=90?'#5087ff':v>=70?'#57d8f9':v>=50?'#f4cf58':'#ff9064'}
function drawFold(ctx){
 $('tags').replaceChildren();
 const ca=layer().ca;
 if(!ca)return;
 const mid=[0,1,2].map(k=>mean(ca.map(v=>v[k]))),coords=ca.map(t=>t.map((v,k)=>v-mid[k]));
 const radius=Math.max(1,...coords.map(t=>Math.hypot(...t))),scale=.42*Math.min(width,height)/radius;
 const P=ortho(scale);atoms=coords.map((p,i)=>({i,xyz:P(...p),clr:conf(m.plddt[i])}));
 const rr=clamp(scale*camera.zoom*.6,2.4,13),items=[];
 for(let i=1;i<atoms.length;i++){
  const a=atoms[i-1],b=atoms[i];
  for(let j=0;j<2;j++){
   const point=t=>a.xyz.map((x,k)=>x+(b.xyz[k]-x)*t);
   items.push({a:point(j/2),b:point((j+1)/2),depth:point((j+.5)/2)[2],clr:j===0?a.clr:b.clr});
  }
 }
 for(const a of atoms)items.push({atom:a,depth:a.xyz[2]+rr/scale});
 ctx.lineCap='round';
 for(const item of items.sort((a,b)=>a.depth-b.depth)){
  if(item.atom){
   const {xyz:[x,y],clr}=item.atom;
   const g=ctx.createRadialGradient(x-.32*rr,y-.4*rr,.04*rr,x,y,rr);
   g.addColorStop(0,'#fff');g.addColorStop(.43,clr);g.addColorStop(1,mix(clr,'#192037',.61));
   ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,rr,0,Math.PI*2);ctx.fill();
  }else{
   const {a,b,clr}=item;
   for(const [w,color,off] of [[1.36,mix(clr,'#050d23',.5),0],[.94,clr,-.08],[.27,'#ffffff60',-.29]]){
    ctx.strokeStyle=color;ctx.lineWidth=rr*w;ctx.beginPath();ctx.moveTo(a[0],a[1]+rr*off);ctx.lineTo(b[0],b[1]+rr*off);ctx.stroke();
   }
  }
 }
 const [x,y]=atoms[r].xyz;
 ctx.strokeStyle='#fff';ctx.lineWidth=1.75;ctx.beginPath();ctx.arc(x,y,rr+5,0,Math.PI*2);ctx.stroke();
 ctx.fillStyle='#fff';ctx.font='bold 14px monospace';ctx.shadowBlur=5;ctx.shadowColor='#080c14';ctx.fillText(res(r),x+rr+10,y-rr-2);ctx.shadowBlur=0;
}
function render(t){
 frame=0;if(!m||$('scene').hidden||document.hidden||closedApp)return;
 let camMoving=false;
 for(const k of ['yaw','pitch','zoom','dx','dy']){
  const diff=camTarget[k]-camera[k];
  if(Math.abs(diff)>1e-4){camera[k]+=diff*(reduceMotion.matches?1:drag?.44:.18);camMoving=true;dirty=true}
  else camera[k]=camTarget[k];
 }
 if(view==='fold')sceneAnimating=false;
 if(dirty){
  width=canvas.clientWidth;height=canvas.clientHeight;if(!width||!height)return;
  dpr=Math.min(devicePixelRatio||1,2);
  const pix=round(width*dpr),piy=round(height*dpr);
  if(canvas.width!==pix||canvas.height!==piy||base.width!==pix||base.height!==piy){canvas.width=base.width=pix;canvas.height=base.height=piy}
  const ctx=base.getContext('2d');ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,width,height);
  hits=[];sparks=[];atoms=[];curves=[];
  if(view==='fold')drawFold(ctx);else drawNetwork(ctx);
  dirty=false;lastPaint=-100;
 }
 if(t-lastPaint>(drag||camMoving||width<1650?13:21)){
  lastPaint=t;context.setTransform(1,0,0,1,0,0);context.clearRect(0,0,canvas.width,canvas.height);context.drawImage(base,0,0);
  if(moving&&view!=='fold'){
   context.setTransform(dpr,0,0,dpr,0,0);context.globalCompositeOperation='lighter';
   for(const p of sparks){
    const u=(t*.001*p.speed+p.t)%1,[x,y]=bezier(p.u,p.q,p.s,p.v,u);
    context.globalAlpha=.88*Math.sin(u*Math.PI);glow(context,x,y,p.color,p.size)
   }
   context.globalAlpha=1;context.globalCompositeOperation='source-over'
  }
 }
 if(sceneAnimating&&view!=='fold')dirty=true;
 if(!frame&&(dirty||camMoving||(moving&&sparks.length&&view!=='fold'))&&!document.querySelector('dialog[open]'))frame=requestAnimationFrame(render)
}
function hit(x,y){
 if(view==='fold'){
  let best=null,dist=16;for(const a of atoms){const d=Math.hypot(x-a.xyz[0],y-a.xyz[1]);if(d<dist){best=a;dist=d}}return best
 }
 for(let k=hits.length-1;k>=0;k--){
  const {p,poly:P}=hits[k];let inside=false;
  for(let i=0,j=P.length-1;i<P.length;j=i++){
   const a=P[i],b=P[j];
   if((a[1]>y)!==(b[1]>y)&&x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0])inside=!inside;
  }
  if(inside)return p
 }
 return null
}
function zoom(f,which){
 const z=clamp(camTarget.zoom*f,.48,4);
 if(view==='model'&&z>1.65&&which&&which.from>0){index=clamp(index,which.from,which.to);setView('layer');return}
 if(view==='layer'&&z<.72){setView('model');return}
 camTarget.zoom=z;invalidate();
}
canvas.onwheel=e=>{e.preventDefault();zoom(Math.exp(-clamp(e.deltaY,-180,180)*.0016),hit(e.offsetX,e.offsetY))};
canvas.onpointerdown=e=>{
 if(e.button!==0)return;drag={x:e.clientX,y:e.clientY,...camTarget};canvas.setPointerCapture(e.pointerId);noTip()
};
canvas.onpointermove=e=>{
 if(drag){
  const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
  if(e.shiftKey){camTarget.dx=drag.dx+dx;camTarget.dy=drag.dy+dy}
  else{camTarget.yaw=drag.yaw+dx*.008;camTarget.pitch=clamp(drag.pitch+dy*.008,-1.45,1.45)}
  invalidate();return
 }
 const a=hit(e.offsetX,e.offsetY);
 const edge=!a&&nearestCurve(e.offsetX,e.offsetY);
 if(edge){
  if(hovered){hovered=null;invalidate()}
  canvas.style.cursor='pointer';
  return tip(e,res(edge.from)+' · L'+(edge.k-1)+' → '+res(edge.to)+' · L'+edge.k+'\nIntact · '+percent(edge.weight,4)+' of summed message norms\nClick to inspect the matrix entry');
 }
 if(a!==hovered){hovered=a;canvas.style.cursor=a?'pointer':'grab';invalidate()}
 if(!a){canvas.style.cursor='grab';return noTip()}
 if(view==='fold')tip(e,res(a.i)+' · final pLDDT '+fmt(m.plddt[a.i],1));
 else{
  const tl=m.layers[a.to];
  const fl=tl?.flowIn?.[r],fo=tl?.flowOut?.[r];
  const topIn=fl&&fl[1]?.length?'\nTop input → '+res(r)+': '+fl[1].slice(0,2).map(([s,w])=>res(s)+' ('+percent(w,1)+')').join(', '):'';
  const topOut=fo?.length?'\nTop output '+res(r)+' → : '+fo.slice(0,2).map(([s,w])=>res(s)+' ('+percent(w,1)+')').join(', '):'';
  const data=a.tile?'\n'+a.tile.channels+' columns · peak tile RMS '+fmt(a.tile.tileMax,4):'';
  tip(e,(a.detail|| (a.output?'Raw logits · intact sequence':tl.title))+data+(a.detail||a.output?'':topIn+topOut)+'\n'+(a.detail?'Click to inspect this operation':'Click to select · Double-click to open'));
 }
};
canvas.onpointerup=e=>{
 if(!drag)return;
 const click=Math.hypot(e.clientX-drag.x,e.clientY-drag.y)<5;drag=null;
 const p=hit(e.offsetX,e.offsetY);invalidate();if(!click)return;
 if(!p){
  const edge=nearestCurve(e.offsetX,e.offsetY);
  if(edge){pause();noTip();openLinkMatrix(edge.k,edge.from,edge.to)}
  return;
 }
 pause();noTip();
 if(view==='fold')selectResidue(p.i);
 else if(view==='model'&&p.output&&m.vocab)setView('predict');
 else if(view==='model'&&p.output&&m.plddt)setView('fold');
 else if(view==='layer'&&p.detail)inspectStage(p);
 else setLayer(clamp(index,p.from,p.to));
};
canvas.ondblclick=e=>{if(view==='model'&&index>0)setView('layer')};
canvas.onpointercancel=()=>{drag=null};canvas.onpointerleave=()=>{hovered=null;noTip();invalidate()};
$('zoomIn').onclick=()=>zoom(1.2);$('zoomOut').onclick=()=>zoom(1/1.2);$('fit').onclick=resetCamera;$('alone').onchange=()=>{buildScene();invalidate()};
$('motion').classList.toggle('on',moving);$('motion').onclick=()=>{moving=!moving;$('motion').classList.toggle('on',moving);invalidate()};
$('full').onclick=async()=>{try{if(document.fullscreenElement)await document.exitFullscreen();else await document.documentElement.requestFullscreen()}catch{toast('Full screen is unavailable in this window.')}};

document.addEventListener('keydown',e=>{
 if(!m||closedApp||document.querySelector('dialog[open]')||e.ctrlKey||e.altKey||e.metaKey||['SELECT','TEXTAREA'].includes(e.target.tagName)||(e.target.tagName==='INPUT'&&e.target.id!=='timeline'))return;
 const k=e.key.toLowerCase();
 if(k===' '&&e.target.tagName!=='BUTTON'){e.preventDefault();togglePlay();return}
 if(k.startsWith('arrow')||['home','end'].includes(k)){e.preventDefault();pause()}
 if(k==='arrowleft')selectResidue(r-1);if(k==='arrowright')selectResidue(r+1);
 if(k==='arrowup')setLayer(index-1);if(k==='arrowdown')setLayer(index+1);
 if(k==='home')step(0);if(k==='end')step(+$('timeline').max);
 if(k==='r')resetCamera();if(k==='f')$('full').click();if(k==='i')collapse(!$('inspector').hidden);
 if(k==='s')snapshotPNG();if(k==='t'&&m.vocab)setView('trace');
 if(k==='escape')setView('model');if(k==='enter'&&e.target.tagName!=='BUTTON')setView('layer');
 if(k==='v')setView('science');if(k==='c'&&m.vocab)setView('compare');if(k==='e'&&m.vocab)goEdge(null);if(k==='w')setView('flow');if(k==='?')guide();if(k==='p'&&m.vocab)setView('predict');if(k==='m'&&(layer().mlp||layer().moe))setView('mlp');if(k==='+'||k==='=')zoom(1.2);if(k==='-')zoom(1/1.2);
});
document.onvisibilitychange=()=>{if(document.hidden)pause();else{invalidate();pollSoon()}};
new ResizeObserver(()=>{invalidate();if(m){drawMinimap();if(view==='matrix')paintHeat();if($('vector')&&activeData)plotVector($('vector'),vecGrid)}}).observe($('stage'));
new ResizeObserver(()=>{if(m&&view==='matrix')paintHeat()}).observe($('matrixSlot'));
new ResizeObserver(invalidate).observe(canvas);

function connectKeepAlive(){
 if(closedApp||typeof EventSource==='undefined')return;
 try{
  if(sseConn)sseConn.close();
  sseConn=new EventSource('events');
  sseConn.onopen=()=>{pollFails=0};
 }catch{}
}
window.addEventListener('pagehide',()=>{if(sseConn){try{sseConn.close()}catch{}sseConn=null}});
async function boot(){
 connectKeepAlive();
 catalog=await json('catalog.json');
 $('example').replaceChildren(...Object.entries(examples).map(([t,sq])=>option(t,`${t} (${sq.length} aa)`)),option('Custom','Custom sequence'));
 if(innerWidth<790)collapse(true);
 await poll();
}

// =========================================================================
// STUDY VIEWS: FLOW & SPACE, PREDICT (DLA + STEERING + GEN + DMS), MLP, CONTACTS
// =========================================================================
const studyViews=['trace','compare','edge','flow','science','mlp','contacts','predict'], canonical='ACDEFGHIKLMNPQRSTVWY';
const percent=(x,d=1)=>x==null?'—':(x>0&&x<.00005?'<0.005%':fmt(100*x,d)+'%');
const signed=(x,d=2)=>(x>0?'+':'')+fmt(x,d);
const range=n=>Array.from({length:n},(_,i)=>i);
const pickMax=a=>a.reduce((k,v,i)=>Math.abs(v)>Math.abs(a[k])?i:k,0);
const dotText=(col,t)=>`<span class="dotlabel"><i class="dot" style="background:${col};box-shadow:none"></i>${t}</span>`;
let samplingSeed=7;
let temp=1, task='mask', omit='none', alpha=0, blockId=1, headId=0, unitId=0, unitLocked=false;
let scoreToken=null, lastProbe=null, pending=null, running=false, debounceId, snapshots=new Map(), sampleSerial=0;
let mlpValues=null, pairData=null, selectedPair=null, pairOrder=[], confIndex=0, refYaw=-.48,refPitch=.23,refYawT=-.48,refPitchT=.23;

function resetLive(){
 resetTrace();
 resetCompare();edgeTab='source';$('edgeSupport').value='aa';$('unitGradient').style.background='';genBusy=false;
 $('edgeTabs').querySelectorAll('button').forEach(t=>t.classList.toggle('active',t.dataset.result===edgeTab));
 edgeValue=sourceId=edgePending=flowLoad=null;edgeKey=flowError='';edgeHead=-1;edgeCache.clear();clearTimeout(edgeTimer);
 $('edgeTab').hidden=!m.vocab;routeMaps.clear();

 task=isCausal(c)?'after':'mask';omit='none';alpha=0;expertId=0;scoreToken=null;temp=1;topP=1.0;topK=20;sampledId=null;genProposal=null;sweepData=null;sweepBusy=false;moeValues=null;
 pView='site';dmsData=null;dmsRunning=false;blockId=1;headId=unitId=0;unitLocked=false;
 clearTimeout(debounceId);pending=lastProbe=mlpValues=pairData=selectedPair=null;sampleSerial++;snapshots.clear();
 $('mlpTab').hidden=!m.layers.some(l=>l.mlp||l.moe);
 $('mlpTabLabel').textContent=isMoE(c)?'Experts':'MLP';$('predictTab').hidden=!m.vocab;$('contactTab').hidden=!m.contact&&!m.ref;
 $('alphabetMode').value='aa';$('sep').value='6';if($('scanMode'))$('scanMode').value=isCausal(c)?'fast_prefix':'masked_marginal';if($('scopeMode'))$('scopeMode').value='site';interventionScope='site';refYaw=refYawT=-.48;refPitch=refPitchT=.23;confIndex=0;
}
function saveLocal(name,data,mime='application/json'){
 const a=document.createElement('a'),url=URL.createObjectURL(new Blob([data],{type:mime}));
 a.href=url;a.download='Atlas9-'+m.key+'-'+name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),12000);
}

// Arc ribbon in Model view
function setupArcs(){
 const show=view==='model'&&layer().heads>0;
 $('scene').classList.toggle('hasLinks',show);$('linkView').hidden=!show;
 if(!show)return;
 $('arcHead').replaceChildren(option(-1,'Head mean'),...range(layer().heads).map(k=>option(k,'Head '+(k+1)+(layer().headStats?' · '+layer().headStats[k][6]:''))));
 $('arcHead').value=attHead;$('arcTitle').textContent='Attention · '+res(r);$('strongLink').textContent='';
 canvasSize($('arcs'));
}
$('arcHead').onchange=e=>{attHead=+e.target.value;refresh()};
$('fullAttention').onclick=()=>{selectedMeasure='attention';delta=false;setView('matrix')};
function drawArcs(){
 if(!m||view!=='model'||$('linkView').hidden||activeData?.field!=='attention')return;
 const el=$('arcs'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el),n=nres(),v=activeData.map.subarray(n*r,n*(r+1)),X=i=>13+(w-26)*(i+.5)/n;
 const top=range(n).filter(i=>i!==r&&v[i]>0).sort((a,b)=>v[b]-v[a]).slice(0,8);
 const other=Math.max(0,1-v.reduce((a,b)=>a+b,0));
 $('arcTitle').textContent='Attention into '+res(r);
 $('strongLink').textContent=top.length?'← '+res(top[0])+'  '+percent(v[top[0]],2):'No other residues in view';
 $('strongLink').title='Self '+percent(v[r])+' · special tokens '+percent(other)+' · top 8 other keys, no rescaling';
 const y=h-19,X0=X(r);
 ctx.strokeStyle='#344056';ctx.beginPath();ctx.moveTo(12,y);ctx.lineTo(w-12,y);ctx.stroke();
 for(let i=top.length-1;i>=0;i--){
  const k=top[i],x=X(k),ratio=v[k]/v[top[0]],peak=y-(h-23)*(.38+.6*Math.sqrt(Math.abs(k-r)/n));
  const color=sepColor(Math.abs(k-r)),g=ctx.createLinearGradient(X0,0,x,0);g.addColorStop(0,sea);g.addColorStop(1,color);
  ctx.strokeStyle=g;ctx.lineWidth=.85+1.7*ratio;ctx.globalAlpha=.31+.69*ratio;
  ctx.beginPath();ctx.moveTo(X0,y);ctx.bezierCurveTo(X0,peak-(y-peak)*.28,x,peak-(y-peak)*.28,x,y);ctx.stroke();
 }
 ctx.globalAlpha=1;ctx.font='11px Consolas, monospace';ctx.textAlign='center';
 for(let i=0;i<n;i++){
  const clr=i===r?sea:i===top[0]?gold:top.includes(i)?(BIO[m.seq[i]]?.col||blue):'#7e90aa',rad=i===r?4:top.includes(i)?2.8:1.55;
  ctx.fillStyle=clr;ctx.beginPath();ctx.arc(X(i),y,rad,0,Math.PI*2);ctx.fill();
  if(n*16<=w||i===r||i===top[0]&&Math.abs(i-r)*w/n>25||i%Math.ceil(n*42/w)===0&&Math.abs(i-r)*w/n>31&&(!top.length||Math.abs(i-top[0])*w/n>32))ctx.fillText(n*45<=w||n*16>w?res(i):m.seq[i],X(i),h-3);
 }
 const coord=e=>clamp(Math.floor((e.offsetX-13)*n/(w-26)),0,n-1);
 el.onpointermove=e=>{const i=coord(e);tip(e,res(i)+' → '+res(r)+'   '+percent(v[i],3)+'\n'+BIO[m.seq[i]].cls+' · Separation '+Math.abs(i-r)+' · special '+percent(other))};
 el.onclick=e=>{pause();selectResidue(coord(e))};el.onpointerleave=noTip;
}

// Attention Head Specialization Grid
function headBox(l){
 const mlp=view==='matrix'?(attHead>=0&&m.vocab?`<button id="testHead">Steer head ${attHead+1} in Predict ↗</button>`:''):(l.moe?`<button id="goMlp" class="subtle">Explore MoE · ${l.moe.experts} experts ↗</button>`:l.mlp?`<button id="goMlp" class="subtle">Explore MLP · ${num(l.mlp.width)} ↗</button>`:'');
 const stats=l.headStats;
 if(!stats)return block(mlp);
 const n=nres(),maxEnt=Math.log2(m.allTokenIds.length+(m.plddt?2:0));
 const metricIdx={ent:0,long:1,helix:2,local:3}[headMetric]??0;
 const scores=stats.map((s,k)=>headMetric==='ent'&&activeData?.ent?activeData.ent[k*n+r]:s[metricIdx]);
 const hi=Math.max(...scores,1e-6);
 const cells=scores.map((v,k)=>{
  const t=headMetric==='ent'?clamp(1-v/maxEnt,0,1):clamp(v/Math.max(hi,0.15),0,1);
  const col=headMetric==='long'?mix('#182536','#c48b36',t):headMetric==='helix'?mix('#182536','#8968db',t):mix('#182536','#339996',t);
  const s=stats[k];
  return `<button data-head="${k}" title="Head ${k+1} · ${s[6]}\nEntropy ${fmt(s[0],2)} bits · Gap ≥6 ${percent(s[1])} · Gap 3–4 ${percent(s[2])} · Local ${percent(s[3])}" style="--ink:${col}" class="${attHead===k?'chosen':''}">${k+1}</button>`;
 }).join('');
 const best=headMetric==='ent'?scores.indexOf(Math.min(...scores)):scores.indexOf(Math.max(...scores));
 const curStat=attHead>=0?stats[attHead]:stats[best];
 const summary=attHead>=0?`Head ${attHead+1} · <b>${curStat[6]}</b> · Long ${percent(curStat[1])} · Gap 3–4 ${percent(curStat[2])} · ${fmt(curStat[0],2)} bits`:
  `${headMetric==='ent'?'Lowest H ·':'Highest ·'} head ${best+1} (${stats[best][6]}): ${headMetric==='ent'?fmt(scores[best],2)+' bits':percent(scores[best])}.`;
 return block(`<div class="line"><b class="title">Head profiles</b><select id="headMetricSel" aria-label="Head coloring metric"><option value="ent">Entropy</option><option value="long">Gap ≥6</option><option value="helix">Gap 3–4</option><option value="local">Local 1–2</option></select></div><div class="headCells">${cells}</div><small>${headMetric==="ent"?"Darker cells have higher entropy at "+res(r)+".":"Fractions are means over query positions."} Tags describe average patterns.</small><div class="line"><small>${summary}</small><button class="subtle" id="meanHeads">Mean</button></div>${mlp}`);
}
function attentionMass(f){
 if(!['attention','flow'].includes(f)||!activeData)return '';
 const v=activeData.map.subarray(r*nres(),(r+1)*nres()),groups=[0,0,0,0],colors=[lilac,blue,sea,gold];
 v.forEach((x,i)=>groups[i===r?0:Math.abs(r-i)<6?1:2]+=x);
 groups[3]=Math.max(0,1-groups[0]-groups[1]-groups[2]);
 return `<div class="massBar">${groups.map((x,k)=>`<i style="width:${100*x}%;background:${colors[k]}"></i>`).join('')}</div>
 <div class="massKey">${groups.map((x,k)=>dotText(colors[k],['Self','1–5 away','6+ away','Special'][k]+' '+percent(x))).join('')}</div>`;
}
function bindExtras(){
 bindQuality();
 if($('headMetricSel')){$('headMetricSel').value=headMetric;$('headMetricSel').onchange=e=>{headMetric=e.target.value;inspect()}}
 if($('testHead'))$('testHead').onclick=()=>{omit='head';alpha=0;blockId=index;headId=attHead;task=isCausal(c)?'after':'mask';scoreToken=null;pView='site';setView('predict')};
 if($('goMlp'))$('goMlp').onclick=()=>setView('mlp');
 function choose(h){attHead=h;selectedMeasure='attention';delta=false;setView('matrix')}
 if($('meanHeads'))$('meanHeads').onclick=()=>choose(-1);
 $('bodyPanel').querySelectorAll('[data-head]').forEach(el=>el.onclick=()=>choose(+el.dataset.head));
 if($('miniRead')){
  $('miniGo').onclick=()=>{omit='none';pView='site';task=isCausal(c)?'after':'mask';setView('predict')};
  bindThermo();requestProbe();
 }
}

// =========================================================================
// FLOW & EMBEDDING SPACE VIEW (Effective Flow, Rollout, Outgoing, Animated 3D PCA)
// =========================================================================
$('flowModeSwitch').querySelectorAll('button').forEach(b=>b.onclick=()=>{
 flowMode=b.dataset.fmode;
 $('flowModeSwitch').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x===b));
 if(view==='flow')renderFlowView();
});
$('streamModeSwitch').querySelectorAll('button').forEach(b=>b.onclick=()=>{
 streamMode=b.dataset.smode;
 $('streamModeSwitch').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x===b));
 if(view==='flow')drawStreamChart();
});
$('embedColor').onchange=e=>{embedColor=e.target.value;if(view==='flow')startEmbedAnim()};
$('embedReset').onclick=()=>{embedYawT=-.52;embedPitchT=.26;if(view==='flow')startEmbedAnim()};
$('pcaTrail').onchange=e=>{showPcaTrail=e.target.checked;if(view==='flow')drawEmbed3D()};

const routeMaps=new Map();
let flowLoad=null,flowError='';
async function openFlow(){
 const stamp=gen,attLayers=m.layers.filter(l=>l.decomposition);
 if(!flowLoad){
  flowLoad=(async()=>{
   for(let b=0;b<attLayers.length;b+=3){
    await Promise.all(attLayers.slice(b,b+3).map(async l=>{
     const [a,b]=await Promise.all([arr(l.i+'/flow'),arr(l.i+'/rollout')]);
     if(gen!==stamp)return;routeMaps.set(l.i,a);rolloutCache.set(l.i,b)
    }));
    if(gen!==stamp)return;
   }
  })();
 }
 renderFlowView();
 try{await flowLoad}catch(e){if(gen===stamp){flowError=e.message;flowLoad=null;toast(e.message)}}
 if(view==='flow'&&gen===stamp)renderFlowView()
}
function renderFlowView(){
 if(!m||view!=='flow')return;
 drawFlowGraph();drawStreamChart();startEmbedAnim();inspectFlow()
}
function drawFlowGraph(){
 const el=$('flowGraph'),w=el.clientWidth,h=el.clientHeight;
 if(!w||!h||view!=='flow')return;
 const ctx=canvasSize(el),n=nres(),ls=m.layers.filter(l=>l.decomposition),cols=ls.length;
 const roll=flowMode==='rollout',out=flowMode==='outgoing';
 $('flowTitle').textContent=(roll?'Rollout into ':out?'Receivers of ':'Sources for ')+res(r);
 $('flowSub').textContent='';$('saveFlow').disabled=true;
 el.onpointermove=el.onclick=null;
 if(!ls.length||routeMaps.size!==ls.length){
  ctx.fillStyle='#a5bdcd';ctx.font='13px Segoe UI,sans-serif';
  ctx.fillText(flowError||'Loading complete per-layer matrices…',12,32);return;
 }
 $('saveFlow').disabled=false;
 const mat=ls.map(l=>{
  const arr=(roll?rolloutCache:routeMaps).get(l.i);
  const a=range(n).map(i=>out?arr[i*n+r]:arr[r*n+i]);
  if(!out)a.push(Math.max(0,1-a.reduce((s,v)=>s+v,0)));
  return a;
 });
 const score=i=>mat.reduce((s,v)=>s+v[i],0),all=range(n).filter(i=>i!==r);
 const best=all.map(i=>[i,score(i)]).filter(a=>a[1]>0).sort((a,b)=>b[1]-a[1]);
 const tracks=[r,...best.slice(0,clamp(Math.floor((h-24)/17)-2,3,10)).map(v=>v[0]),...out?[]:[n]];
 const name=i=>i===n?'Special':res(i);
 const gapIndex=ls.findIndex(x=>x.i===index),left=61,top=3,cw=(w-left-3)/cols,ch=(h-top-22)/tracks.length;
 const palette=t=>{t=Math.sqrt(clamp(t,0,1));return t<.34?mix('#111f31','#32649a',t/.34):t<.67?mix('#32649a','#52cdbd',(t-.34)/.33):mix('#52cdbd','#ffe296',(t-.67)/.33)};
 ctx.font='11px Consolas, monospace';ctx.textBaseline='middle';ctx.textAlign='right';
 tracks.forEach((v,i)=>{
  const y=top+ch*i;ctx.fillStyle=v===r?sea:v===n?'#91a7bb':'#cbd7e9';ctx.fillText(name(v),left-9,y+ch*.5);
  mat.forEach((row,k)=>{
   const x=left+k*cw,a=row[v];ctx.fillStyle=palette(a);ctx.fillRect(x+.6,y+.6,Math.max(cw-1.2,.7),Math.max(ch-1.2,.7));
   if(cw>=51&&ch>=15){
    ctx.textAlign='center';ctx.fillStyle=a>.28?'#082432':'#deebf5';ctx.fillText(percent(a,1),x+cw/2,y+ch*.5);ctx.textAlign='right'
   }
  });
 });
 ctx.textAlign='center';
 if(gapIndex>=0){ctx.strokeStyle='#e2ffff';ctx.lineWidth=1.2;ctx.strokeRect(left+gapIndex*cw,top,cw,ch*tracks.length)}
 ls.forEach((l,k)=>{
  if(k===gapIndex||k%Math.ceil(28/cw)===0&&Math.abs(k-gapIndex)*cw>=24){
   ctx.fillStyle=k===gapIndex?sea:'#a7bacd';ctx.fillText('L'+l.num,left+(k+.5)*cw,h-9)
  }
 });
 $('flowLegend').innerHTML='<span class="ramp"></span> 0 → 100% · √ scale <span>'+(roll?'Input → L':'L−1 → L')+' · '+(out?'per receiving row':'all tokens')+'</span>';
 const getPos=e=>[clamp(Math.floor((e.offsetX-left)/cw),0,cols-1),tracks[clamp(Math.floor((e.offsetY-top)/ch),0,tracks.length-1)]];
 el.onpointermove=e=>{const [k,v]=getPos(e);
  tip(e,(roll?'Input':'L'+k)+' → L'+(k+1)+'   '+(out?res(r)+' → '+name(v):name(v)+' → '+res(r))+'\n'+(roll?'Rollout ':'Projected share ')+percent(mat[k][v],4)+'\nTop partners by sum across blocks. CSV includes all.')};
 el.onpointerleave=noTip;
 el.onclick=e=>{const [k,v]=getPos(e);pause();noTip();if(e.offsetX<left&&v<n)selectResidue(v);else setLayer(ls[k].i)};
 $('saveFlow').onclick=()=>{
  const text=['checkpoint,revision,direction,origin_depth,receiver_depth,mode,source,receiver,weight'];
  mat.forEach((row,k)=>row.forEach((v,i)=>text.push([c.repo,c.rev,m.direction,roll?0:k,k+1,flowMode,out?res(r):name(i),out?name(i):res(r),v].join(','))));
  saveLocal('flow-'+res(r)+'.csv',text.join('\n')+'\n','text/csv')
 };
}
function drawStreamChart(){
 const el=$('streamChart'),w=el.clientWidth,h=el.clientHeight;
 if(!w||!h)return;
 const ctx=canvasSize(el),ls=m.layers,nL=ls.length;
 const padL=46,padR=16,padT=18,padB=24;
 const X=i=>nL===1?(padL+w-padR)/2:padL+i*(w-padL-padR)/(nL-1);
 const hasDecomp=ls.some(l=>l.attnNorm&&l.mlpNorm);
 const series=[];
 if(streamMode==='residual'){
  if(hasDecomp){
   $('streamTitle').textContent='Residual stream Δh · '+res(r)+' (Attention vs. MLP)';
   series.push({name:'Attn Δh L2',col:sea,vals:ls.map(l=>l.attnNorm?l.attnNorm[r]:null)});
   series.push({name:'MLP Δh L2',col:pink,vals:ls.map(l=>l.mlpNorm?l.mlpNorm[r]:null)});
  }else{
   $('streamTitle').textContent='Hidden norm & drift · '+res(r);
   series.push({name:'Hidden L2',col:sea,vals:ls.map(l=>l.norm[r])});
  }
  const dr=ls.map(l=>l.drift[r]);
  const maxMain=Math.max(1e-6,...series.flatMap(s=>s.vals.filter(v=>v!=null)));
  const maxDr=Math.max(1e-6,...dr.filter(v=>v!=null));
  series.push({name:'Layer drift (scaled)',col:gold,vals:dr.map(v=>v==null?null:v/maxDr*maxMain),raw:dr,dashed:true});
 }else if(streamMode==='range'){
  $('streamTitle').textContent='Mean effective coupling separation E[|i − j|] across depth';
  const md=ls.map(l=>l.meanDist??null);
  series.push({name:'Mean |i − j| (aa)',col:gold,vals:md});
  const hub=ls.map(l=>l.hubScore?l.hubScore[r]:null);
  const maxMd=Math.max(1,...md.filter(v=>v!=null));
  const maxHub=Math.max(0.1,...hub.filter(v=>v!=null));
  series.push({name:res(r)+' hub score (scaled)',col:sea,vals:hub.map(v=>v==null?null:v/maxHub*maxMd),dashed:true});
 }else if(streamMode==='biosep'){
  $('streamTitle').textContent='Biophysical class separation (intra − inter class cosine)';
  const bs=ls.map(l=>l.bioSep);
  series.push({name:'Bio class separation',col:sea,vals:bs});
  const an=ls.map(l=>l.anisotropy??0);
  const maxBs=Math.max(0.05,...bs.filter(x=>x!=null).map(Math.abs));
  series.push({name:'Anisotropy (scaled)',col:gold,vals:an.map(v=>v*maxBs),raw:an,dashed:true});
 }else{
  $('streamTitle').textContent='Representation geometry across layers';
  const er=ls.map(l=>l.effRank??1);
  const an=ls.map(l=>l.anisotropy??0);
  const maxEr=Math.max(2,...er);
  series.push({name:'Effective rank (PR)',col:mint,vals:er});
  series.push({name:'Anisotropy (cos × '+fmt(maxEr,1)+')',col:gold,vals:an.map(v=>v*maxEr),raw:an,dashed:true});
 }
 const maxY=Math.max(1e-4,...series.flatMap(s=>s.vals.filter(v=>v!=null)))*1.14;
 const minY=Math.min(0,...series.flatMap(s=>s.vals.filter(v=>v!=null)))*1.10;
 const Y=v=>h-padB-(h-padT-padB)*(v-minY)/(maxY-minY);
 if(minY<0){ctx.fillStyle='#849ab0';ctx.fillRect(padL,Y(0),w-padL-padR,1)}
 ctx.font='10.5px Consolas, monospace';ctx.textAlign='right';ctx.textBaseline='middle';
 for(let g=0;g<=2;g++){
  const v=minY+(maxY-minY)*g/2,y=Y(v);
  ctx.strokeStyle='#223047';ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(padL,y);ctx.lineTo(w-padR,y);ctx.stroke();
  ctx.fillStyle='#899db9';ctx.fillText(fmt(v,maxY>=10?1:2),padL-6,y);
 }
 const ax=X(index);
 ctx.strokeStyle='#c2d4eb70';ctx.setLineDash([3,3]);ctx.beginPath();ctx.moveTo(ax,padT);ctx.lineTo(ax,h-padB);ctx.stroke();ctx.setLineDash([]);
 series.forEach(s=>{
  ctx.save();ctx.strokeStyle=s.col;ctx.fillStyle=s.col;ctx.lineWidth=1.9;
  if(s.dashed)ctx.setLineDash([4,3]);
  ctx.beginPath();let started=false;
  s.vals.forEach((v,i)=>{if(v==null){started=false;return}if(!started){ctx.moveTo(X(i),Y(v));started=true}else ctx.lineTo(X(i),Y(v))});
  ctx.stroke();ctx.setLineDash([]);
  s.vals.forEach((v,i)=>{if(v==null)return;ctx.beginPath();ctx.arc(X(i),Y(v),i===index?4:2.2,0,Math.PI*2);ctx.fill()});
  ctx.restore();
 });
 ctx.font='11px Segoe UI,sans-serif';ctx.textAlign='left';ctx.textBaseline='top';
 let lx=padL+6;
 series.forEach(s=>{
  ctx.fillStyle=s.col;ctx.fillRect(lx,4,10,3);
  ctx.fillStyle='#c5d4ea';ctx.fillText(s.name,lx+14,0);
  lx+=ctx.measureText(s.name).width+26;
 });
 ctx.fillStyle='#8ea1bd';ctx.font='10.5px Consolas, monospace';ctx.textAlign='center';ctx.textBaseline='top';
 const stepLbl=Math.max(1,Math.ceil(nL*34/(w-padL-padR)));
 ls.forEach((l,i)=>{
  if(i===0||i===nL-1||i===index||i%stepLbl===0){
   ctx.fillStyle=i===index?sea:'#8ea1bd';
   ctx.fillText(i===0?'Emb':l.num,X(i),h-padB+6);
  }
 });
 const at=e=>clamp(round((e.offsetX-padL)/Math.max(1,w-padL-padR)*(nL-1)),0,nL-1);
 el.onpointermove=e=>{
  const i=at(e),l=ls[i];
  const lines=[l.title+' · '+res(r)];
  if(streamMode==='residual'){
   if(l.attnNorm)lines.push('Attn Δh L2: '+fmt(l.attnNorm[r],3));
   if(l.mlpNorm)lines.push('MLP Δh L2: '+fmt(l.mlpNorm[r],3));
   lines.push('Hidden L2: '+fmt(l.norm[r],3)+' · Drift: '+fmt(l.drift[r],4));
  }else if(streamMode==='range'){
   lines.push('Mean coupling range: '+(l.meanDist!=null?fmt(l.meanDist,2)+' residues':'—'));
   if(l.hubScore)lines.push(res(r)+' flow hub score: '+fmt(l.hubScore[r],3));
  }else if(streamMode==='biosep'){
   lines.push('Bio class separation: '+signedValue(l.bioSep,4));
   lines.push('Anisotropy (mean cos): '+fmt(l.anisotropy,4));
  }else{
   lines.push('Effective rank (PR): '+fmt(l.effRank,2));
   lines.push('Anisotropy (mean cos): '+fmt(l.anisotropy,4));
  }
  tip(e,lines.join('\n'));
 };
 el.onpointerleave=noTip;
 el.onclick=e=>{pause();noTip();setLayer(at(e))};
}

// Smoothly Animated 3D PCA Embedding Manifold with Live Coupling Arcs
let embedFrame=0;
function startEmbedAnim(){
 if(!embedFrame&&view==='flow')embedFrame=requestAnimationFrame(stepEmbedAnim);
}
function stepEmbedAnim(){
 embedFrame=0;
 if(!m||view!=='flow'||closedApp)return;
 const target=layer().pca3;
 if(!target)return;
 let stillMoving=false;
 // Damped orbit
 const dy=embedYawT-embedYaw,dp=embedPitchT-embedPitch;
 if(Math.abs(dy)>1e-4||Math.abs(dp)>1e-4){embedYaw+=dy*.22;embedPitch+=dp*.22;stillMoving=true}
 else{embedYaw=embedYawT;embedPitch=embedPitchT}
 // Smooth morph of 3D PCA coordinates between layers
 if(reduceMotion.matches||flowMode!=='rollout'||!pcaCur||pcaCur.length!==target.length||pcaCur.family!==layer().pcaGroup){
  pcaCur=target.map(p=>p.slice());pcaCur.family=layer().pcaGroup;
 }else{
  for(let i=0;i<target.length;i++){
   for(let k=0;k<3;k++){
    const d=target[i][k]-pcaCur[i][k];
    if(Math.abs(d)>1e-3){pcaCur[i][k]+=d*.24;stillMoving=true}
    else pcaCur[i][k]=target[i][k];
   }
  }
 }
 drawEmbed3D();
 if(stillMoving)embedFrame=requestAnimationFrame(stepEmbedAnim);
}
function drawEmbed3D(){
 const el=$('embed3d'),w=el.clientWidth,h=el.clientHeight;
 if(!w||!h)return;
 const ctx=canvasSize(el),l=layer(),coords=pcaCur||l.pca3;
 if(!coords)return;
 const n=coords.length,mid=[0,1,2].map(k=>mean(coords.map(p=>p[k])));
 const centered=coords.map(p=>p.map((v,k)=>v-mid[k]));
 const rad=l.pcaRadius;
 const scale=.41*Math.min(w,h)/rad;
 const cy=Math.cos(embedYaw),sy=Math.sin(embedYaw),cp=Math.cos(embedPitch),sp=Math.sin(embedPitch);
 const rollMat=rolloutCache.get(l.i);
 const rollRow=rollMat?Array.from(rollMat.subarray(r*n,(r+1)*n)):null;
 const maxRoll=rollRow?Math.max(1e-4,...rollRow.filter((_,i)=>i!==r)):1;
 const maxNorm=Math.max(1e-4,...l.norm),minNorm=Math.min(...l.norm);
 const pts=centered.map(([x,y,z],i)=>{
  const t=x*sy+z*cy,Z=t*cp-y*sp;
  let col=BIO[m.seq[i]]?.col||sea;
  if(embedColor==='seq')col=mix('#4fa6ff','#ffc279',i/Math.max(1,n-1));
  else if(embedColor==='rollout')col=i===r?sea:mix('#263854',gold,clamp((rollRow?.[i]||0)/maxRoll,0,1));
  else if(embedColor==='norm')col=mix('#5b73e8',sea,clamp((l.norm[i]-minNorm)/Math.max(1e-4,maxNorm-minNorm),0,1));
  else if(embedColor==='kd'&&m.seq[i]!=='X'){const kd=clamp((BIO[m.seq[i]].kd+4.5)/9,0,1);col=mix('#38bdf8','#fbbf24',kd)}
  return {i,x:w/2+scale*(x*cy-z*sy),y:h/2+scale*(y*cp+t*sp),z:Z,col};
 });
 const axLen=rad*.72;
 const proj=(x,y,z)=>{const t=x*sy+z*cy;return [w/2+scale*(x*cy-z*sy),h/2+scale*(y*cp+t*sp)]};
 const o=proj(0,0,0);
 [['PC1',axLen,0,0,'#52e4d055'],['PC2',0,axLen,0,'#ac9aff55'],['PC3',0,0,axLen,'#ffc47855']].forEach(([lbl,ax,ay,az,c0])=>{
  const p=proj(ax,ay,az);
  ctx.strokeStyle=c0;ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(o[0],o[1]);ctx.lineTo(p[0],p[1]);ctx.stroke();
  ctx.fillStyle='#899db9';ctx.font='10px Consolas,monospace';ctx.fillText(lbl,p[0]+4,p[1]);
 });
 // Backbone path in embedding space
 ctx.strokeStyle='#7a94bd42';ctx.lineWidth=1.25;ctx.beginPath();
 pts.forEach((p,i)=>i?ctx.lineTo(p.x,p.y):ctx.moveTo(p.x,p.y));ctx.stroke();
 // Layer-by-layer depth trajectory trail for selected residue r in 3D PCA space
 if(showPcaTrail&&m.layers.length>2){
  const trailPts=[];
  for(let li=0;li<m.layers.length;li++){
   const cL=m.layers[li].pca3;
   if(!cL||!cL[r]||m.layers[li].pcaGroup!==l.pcaGroup)continue;
   const vL=cL[r];
   const scL=scale;
   const tL=vL[0]*sy+vL[2]*cy;
   trailPts.push({li,x:w/2+scL*(vL[0]*cy-vL[2]*sy),y:h/2+scL*(vL[1]*cp+tL*sp)});
  }
  if(trailPts.length>1){
   ctx.save();ctx.strokeStyle=sea+'95';ctx.lineWidth=1.7;ctx.setLineDash([3,3]);
   ctx.beginPath();trailPts.forEach((tp,idx)=>idx?ctx.lineTo(tp.x,tp.y):ctx.moveTo(tp.x,tp.y));ctx.stroke();ctx.setLineDash([]);
   trailPts.forEach((tp,idx)=>{
    ctx.fillStyle=tp.li===index?'#ffffff':mix(blue,gold,idx/(trailPts.length-1));
    ctx.beginPath();ctx.arc(tp.x,tp.y,tp.li===index?3.5:2.0,0,Math.PI*2);ctx.fill();
   });
   ctx.restore();
  }
 }
 // Dashed links originate at previous-block coordinates, never at the receiver's depth.
 const prior=m.layers[index-1],dest=layer(),inbound=flowMode==='direct',outbound=flowMode==='outgoing';
 const pairs=inbound?l.flowIn?.[r]?.[1]||[]:outbound?l.flowOut?.[r]||[]:[];
 if(pairs.length&&prior&&prior.pcaGroup===dest.pcaGroup){
  const topW=Math.max(pairs[0][1],1.e-10);
  pairs.slice(0,4).forEach(([partner,wt])=>{
   const src=inbound?partner:r,rec=inbound?r:partner;
   const [x0,y0]=proj(...prior.pca3[src]),[x1,y1]=proj(...dest.pca3[rec]);
   const col=sepColor(Math.abs(rec-src)),strength=Math.sqrt(wt/topW);
   const cx=(x0+x1)/2,cy=(y0+y1)/2-12;
   ctx.save();ctx.strokeStyle=ctx.fillStyle=col;ctx.lineWidth=1+strength;ctx.globalAlpha=.5+.4*strength;
   ctx.setLineDash([3,3]);ctx.beginPath();ctx.moveTo(x0,y0);ctx.quadraticCurveTo(cx,cy,x1,y1);ctx.stroke();ctx.setLineDash([]);
   ctx.strokeRect(x0-3.5,y0-3.5,7,7);
   const u=.72,v=1-u;
   ctx.translate(x0*v*v+2*u*v*cx+x1*u*u,y0*v*v+2*u*v*cy+y1*u*u);
   ctx.rotate(Math.atan2(v*(cy-y0)+u*(y1-cy),v*(cx-x0)+u*(x1-cx)));
   ctx.beginPath();ctx.moveTo(4,0);ctx.lineTo(-3,-3);ctx.lineTo(-3,3);ctx.closePath();ctx.fill();ctx.restore();
  });
 }
 const R0=clamp(Math.min(w,h)/(n*2.2),2.6,7.8);
 [...pts].sort((a,b)=>a.z-b.z).forEach(p=>{
  const depthA=clamp(.5+.5*(p.z/rad+1)/2,.32,1);
  const radP=p.i===r?R0*1.65:R0;
  ctx.globalAlpha=p.i===r?1:depthA;
  const g=ctx.createRadialGradient(p.x-.3*radP,p.y-.35*radP,.08*radP,p.x,p.y,radP);
  g.addColorStop(0,'#ffffff');g.addColorStop(.42,p.col);g.addColorStop(1,mix(p.col,'#08111f',.62));
  ctx.fillStyle=g;ctx.beginPath();ctx.arc(p.x,p.y,radP,0,Math.PI*2);ctx.fill();
  if(p.i===r){
   ctx.strokeStyle='#ffffff';ctx.lineWidth=1.8;ctx.beginPath();ctx.arc(p.x,p.y,radP+3.5,0,Math.PI*2);ctx.stroke();
   ctx.fillStyle='#ffffff';ctx.font='bold 12px Consolas,monospace';ctx.shadowColor='#050912';ctx.shadowBlur=4;
   ctx.fillText(res(p.i),p.x+radP+6,p.y-radP-2);ctx.shadowBlur=0;
  }
 });
 ctx.globalAlpha=1;
 const pv=l.pcaVar||[0,0,0];
 $('embedMeta').textContent='Shared axes · '+l.pcaFit+' · '+percent(pv.reduce((a,b)=>a+b,0),1)+' of layer energy · line follows sequence order'+(pairs.length?' · squares at L'+(index-1)+' → dots at L'+index:'');
 const hitPt=e=>pts.reduce((a,b)=>Math.hypot(e.offsetX-b.x,e.offsetY-b.y)<(a?Math.hypot(e.offsetX-a.x,e.offsetY-a.y):15)?b:a,null);
 el.onpointerdown=e=>{noTip();el.setPointerCapture(e.pointerId);el.dragState={x:e.clientX,y:e.clientY,a:embedYawT,b:embedPitchT}};
 el.onpointermove=e=>{
  const z=el.dragState;
  if(z){embedYawT=z.a+(e.clientX-z.x)*.012;embedPitchT=clamp(z.b+(e.clientY-z.y)*.012,-1.5,1.5);startEmbedAnim();return}
  const a=hitPt(e);
  if(a){
   const rl=rollRow?'\nRollout → '+res(r)+': '+percent(rollRow[a.i],2):'';
   tip(e,res(a.i)+' · '+BIO[m.seq[a.i]].n+' ('+BIO[m.seq[a.i]].cls+')\nL2 norm '+fmt(l.norm[a.i],2)+rl);
  }else noTip();
 };
 el.onpointerup=e=>{const z=el.dragState;el.dragState=null;if(z&&Math.hypot(e.clientX-z.x,e.clientY-z.y)<5){const a=hitPt(e);if(a){pause();selectResidue(a.i)}}};
 el.onpointercancel=()=>{el.dragState=null};el.onpointerleave=noTip;
}
function inspectFlow(){
 if($('inspector').hidden||view!=='flow')return;
 const l=layer(),n=nres(),panel=$('bodyPanel');
 const aL2=l.attnNorm?l.attnNorm[r]:null,mL2=l.mlpNorm?l.mlpNorm[r]:null;
 const share=(aL2!=null&&mL2!=null)?aL2/Math.max(1e-8,aL2+mL2):null;
 const rollMat=rolloutCache.get(l.i);
 const sources=flowMode==='outgoing'?(l.flowOut?.[r]||[]).map(([i,w])=>({i,w})):
  flowMode==='rollout'?(!rollMat?[]:range(n).filter(i=>i!==r&&rollMat[r*n+i]>0).map(i=>({i,w:rollMat[r*n+i]})).sort((a,b)=>b.w-a.w).slice(0,5)):
  (l.flowIn?.[r]?.[1]||[]).map(([i,w])=>({i,w}));
 const topW=Math.max(sources[0]?.w||1e-6,1e-6);
 const rows=sources.map(({i,w})=>`<button class="rank" data-r="${i}"><span>${res(i)}</span><b><i style="background:${sepColor(Math.abs(i-r))};width:${100*w/topW}%"></i></b><span>${percent(w,2)}</span></button>`).join('');
 const topHubs=l.hubScore?range(n).sort((a,b)=>l.hubScore[b]-l.hubScore[a]).slice(0,4):[];
 const hubMax=topHubs.length?Math.max(0.01,l.hubScore[topHubs[0]]):1;
 panel.innerHTML=
  block(`<div class="line"><span class="label">${l.title}</span><small>${num(l.width)} dims</small></div>
  <div class="line"><div class="hero">${res(r)}<small>${AA[m.seq[r]]}</small></div><code>Pos ${r+1}/${n}</code></div>${bioBadge(m.seq[r])}
  ${l.decomposition?pairBox('Alignment ratio',fmt(l.decomposition.agreement[r],3),'Special share',percent(l.decomposition.specialShare[r],2))+'<small>Near 0 means strong cancellation. Near 1 means the projected vectors align.</small>':''}${share!=null?pairBox('Attn Δh L2',fmt(aL2,2),'MLP Δh L2',fmt(mL2,2))+pairBox('‖A‖ / (‖A‖+‖M‖)',percent(share,1),'Hub score',l.hubScore?fmt(l.hubScore[r],2):'—'):pairBox('Hidden L2',fmt(l.norm[r],2),'Layer drift',fmt(l.drift[r],4))}`)+
  block(`<div class="line"><b class="title">${flowMode==='outgoing'?'Top outgoing targets · '+res(r)+' →':flowMode==='rollout'?'Top rollout sources → '+res(r):'Projected messages → '+res(r)}</b></div>
  <div class="ranks">${rows||'<small>No other residue contributes in this view.</small>'}</div>
  <small>Sequence gap · amber ≥6, violet 3–4, blue 1–2 or 5. Select a partner to follow it.</small>`)+
  (topHubs.length?block(`<b class="title">Total outgoing share (${l.title})</b><div class="ranks">${topHubs.map(i=>`<button class="rank" data-r="${i}"><span>${res(i)}</span><b><i style="background:${gold};width:${100*l.hubScore[i]/hubMax}%"></i></b><span>${fmt(l.hubScore[i],2)}</span></button>`).join('')}</div><small>Sum over other receiving rows. Each row has its own denominator. Totals can exceed 1.</small>`):'')+
  quality(l)+block(`<b class="title">Representation geometry</b>${pairBox('Participation ratio',fmt(l.effRank,2),'Normalized PR',l.effRankNorm!=null?percent(l.effRankNorm,0):'—')}${pairBox('Centered bio separation',signedValue(l.bioSep,3),'Raw separation',signedValue(l.bioSepRaw,3))}${bioPillsHtml(m.biophysics)}`);
 bindQuality();panel.querySelectorAll('[data-r]').forEach(x=>x.onclick=()=>{pause();selectResidue(+x.dataset.r)});
}

// =========================================================================
// STUDY VIEWS DISPATCHER
// =========================================================================
function scientificMetricData(metric){
 const n=nres(), rows=Array.from({length:n},(_,i)=>({i,hub:0,hubN:0,drift:0,norm:0,normN:0,balance:0,balanceN:0}));
 for(const l of m.layers){
  for(let i=0;i<n;i++){
   if(l.hubScore){rows[i].hub+=Number(l.hubScore[i]||0);rows[i].hubN++}
   if(l.drift?.[i]!=null)rows[i].drift=Math.max(rows[i].drift,Number(l.drift[i]||0));
   if(l.norm?.[i]!=null){rows[i].norm+=Number(l.norm[i]||0);rows[i].normN++}
   if(l.attnNorm?.[i]!=null&&l.mlpNorm?.[i]!=null){const a=Number(l.attnNorm[i]||0),q=Number(l.mlpNorm[i]||0);rows[i].balance+=a/Math.max(1e-12,a+q);rows[i].balanceN++}
  }
 }
 return rows.map(x=>({i:x.i,value:metric==='hub'?(x.hubN?x.hub/x.hubN:0):metric==='drift'?x.drift:metric==='norm'?(x.normN?x.norm/x.normN:0):(x.balanceN?x.balance/x.balanceN:0)}));
}
function scienceValueLabel(metric,v){return metric==='balance'?percent(v,1):metric==='drift'?fmt(v,4):fmt(v,3)}
function scienceMetricText(metric){return ({hub:'Mean projected outgoing share across measured blocks. It is a routing descriptor, not a causal effect.',drift:'Largest 1 − cosine change between successive hidden states for this residue.',norm:'Mean L2 norm of the residue representation across captured states.',balance:'Mean fraction of local update norm supplied by attention rather than the MLP.'})[metric]}
function scienceIntegrity(){
 const ck=m.checks||{};const rows=[];
 const add=(name,value,good,detail)=>rows.push({name,value,good,detail});
 add('Attention rows',expo(ck.attentionRowMaxError),ck.attentionRowMaxError==null||ck.attentionRowMaxError<2e-3,'max |ΣⱼAᵢⱼ − 1|');
 add('Message projection',expo(ck.projectionMaxRelative),ck.projectionMaxRelative==null||ck.projectionMaxRelative<2e-4,'relative closure error');
 add('Flow ledger',expo(ck.flowRowMaxError),ck.flowRowMaxError==null||ck.flowRowMaxError<3e-5,'max |Σⱼ shareᵢⱼ − 1| over all tokens');
 if(isCausal(c))add('Future access',expo(ck.futureMax),ck.futureMax==null||ck.futureMax<1e-6,'max upper-triangle attention');
 add('Residual closure',expo(ck.residualMaxAbs),ck.residualMaxAbs==null||ck.residualMaxAbs<3e-4,'reconstructed additive update');
 return rows;
}
function drawScienceChart(){
 const el=$('scienceChart');if(!el||!m)return;const data=scientificMetricData($('scienceMetric').value),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;const ctx=canvasSize(el),pad={l:24,r:10,t:14,b:28},iw=w-pad.l-pad.r,ih=h-pad.t-pad.b,max=Math.max(1e-12,...data.map(x=>x.value)),step=iw/data.length;
 ctx.clearRect(0,0,w,h);ctx.strokeStyle='#24384f';ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(pad.l,pad.t+ih);ctx.lineTo(w-pad.r,pad.t+ih);ctx.stroke();
 data.forEach((x,k)=>{const bh=ih*(x.value/max),x0=pad.l+k*step+Math.max(0,step*.12),bw=Math.max(1,step*.76);ctx.fillStyle=k===r?'#ffc478':'#4fe7d3';ctx.globalAlpha=k===r?1:.72;ctx.fillRect(x0,pad.t+ih-bh,bw,bh);if(step>15&&k%Math.max(1,Math.ceil(data.length/24))===0){ctx.globalAlpha=1;ctx.fillStyle='#9fb4ca';ctx.font='10px Cascadia Mono,monospace';ctx.textAlign='center';ctx.fillText(String(k+1),x0+bw/2,h-9)}});ctx.globalAlpha=1;ctx.fillStyle='#b9ccdf';ctx.font='11px Segoe UI,Arial';ctx.textAlign='left';ctx.fillText(scienceValueLabel($('scienceMetric').value,max),pad.l,11);
 el.onclick=e=>{const k=clamp(Math.floor((e.offsetX-pad.l)/step),0,data.length-1);selectResidue(k)};el.onpointermove=e=>{const k=clamp(Math.floor((e.offsetX-pad.l)/step),0,data.length-1);tip(e,`${res(k)} · ${AA[m.seq[k]]}\n${scienceMetricText($('scienceMetric').value)}\nValue: ${scienceValueLabel($('scienceMetric').value,data[k].value)}`)};el.onpointerleave=noTip;
}
function scienceReport(){
 const metric=$('scienceMetric').value,data=scientificMetricData(metric),integrity=scienceIntegrity();
 const report={format:1,view:'evidence',generatedAt:new Date().toISOString(),model:{key:m.key,name:c.name,repo:c.repo,revision:c.rev,device:m.device,checkpointSHA256:c.sha256?.[c.weights]||null},sequence:{length:nres(),sha256:m.sequenceSHA256,direction:m.direction,biophysics:m.biophysics},selected:{residue:r+1,letter:m.seq[r],layer:index,metric},integrity,profile:data.map(x=>({position:x.i+1,residue:m.seq[x.i],value:x.value})),interpretation:{hub:'Projected outgoing message share averaged over blocks',drift:'Maximum cosine drift across successive hidden states',norm:'Mean hidden-state L2 norm',balance:'Attention fraction of local update norm'}};
 saveLocal('ProtPrism12-evidence.json',JSON.stringify(report,null,2));
}
function renderScience(){
 if(!m)return;const metric=$('scienceMetric').value, data=scientificMetricData(metric), integrity=scienceIntegrity();
 $('scienceLead').textContent=`${c.name} · ${nres()} residues · ${m.layers.length-1} measured blocks. Exact reconstruction checks are separated from exploratory residue diagnostics.`;
 $('scienceMetricNote').textContent=scienceMetricText(metric);drawScienceChart();
 const top=[...data].sort((a,b)=>b.value-a.value).slice(0,6),mx=Math.max(1e-12,top[0]?.value||1);
 $('scienceRanks').innerHTML=top.map(x=>`<button class="rank" data-science-r="${x.i}"><span>${res(x.i)}</span><b><i style="background:${x.i===r?gold:sea};width:${100*x.value/mx}%"></i></b><span>${scienceValueLabel(metric,x.value)}</span></button>`).join('');
 $('scienceRanks').querySelectorAll('[data-science-r]').forEach(b=>b.onclick=()=>selectResidue(+b.dataset.scienceR));
 $('scienceSummary').innerHTML=integrity.map(x=>`<div class="scienceBadge ${x.good?'good':'warn'}"><strong>${esc(x.name)}</strong><span>${esc(x.value)}</span></div>`).join('')+`<div class="scienceBadge neutral"><strong>Selected</strong><span>${res(r)} · L${index}</span></div>`;
 $('scienceMethods').innerHTML=`<div class="scienceMethods"><p><b>Exact checks.</b> Attention rows, projected messages and residual closures are numerical consistency tests on this run. They do not validate biological claims.</p><p><b>Residue profiles.</b> Hub score, drift, norm and attention balance summarize the current sequence across layers. They help locate model-computational hotspots. A hotspot is not proof of function, binding or fitness.</p><p><b>Flow semantics.</b> Rows receive from columns. Projected share uses the L2 norm of each value message divided by the sum over all sources, including boundary tokens. The 12.0 flow ledger checks that every full-token row sums to one and reports the boundary-token remainder separately, so a cropped residue map cannot silently look like a complete probability flow. Signed alignment and edge tests expose cancellation and local interventions.</p><p><b>Good practice.</b> Compare checkpoints, sequences and random controls. Use the DMS scan and paired Compare view for hypotheses, then validate against independent structural or experimental data.</p></div>`;
 $('scienceRecord').innerHTML=scienceIntegrity().map(x=>`<div class="recordItem"><b>${esc(x.name)}</b><span>${esc(x.value)} · ${esc(x.detail)}</span></div>`).join('')+`<div class="recordItem"><b>Input SHA-256</b><span>${esc(m.sequenceSHA256||'—')}</span></div><div class="recordItem"><b>Checkpoint</b><span>${esc(c.repo)} @ ${esc(c.rev.slice(0,12))}</span></div><div class="recordItem"><b>Run</b><span>${esc(m.hardware||m.device||'local')} · ${fmt(m.elapsed,2)} s</span></div><div class="recordItem"><b>Selected residue</b><span>${esc(res(r))} · ${esc(layer().title)}</span></div>`;
 $('scienceFingerprint').textContent=(m.sequenceSHA256||'').slice(0,16)+' · '+(c.rev||'').slice(0,12);
 $('scienceExport').onclick=scienceReport;$('scienceGuide').onclick=()=>modal('Methods & limits','<h3>Evidence classes</h3><p><b>Numerical checks</b> test reconstruction and causal masking for the current model run. <b>Exploratory profiles</b> rank residues by model-derived summaries. They are useful for generating hypotheses, but they are not biological assays.</p><p>Projected flow is an accounting of value messages in hidden units. It is not a conserved physical flow and should not be read as a percentage of causal influence. Use Edge test or Compare to measure a local intervention under a specified baseline.</p>');
}

function openScience(){renderScience()}

function openStudy(){
 if(view==='trace')return traceRequest();
 const panel=$('bodyPanel');
 $('inspectTitle').textContent=({compare:'Paired readout',edge:'Intervention result',flow:'Flow & geometry',predict:pView==='dms'?'Site likelihoods':'Prediction controls',mlp:'Channel inspector',contacts:'Pair inspector'})[view];
 if(view==='compare'){openCompare();return}
 if(view==='edge'){openEdge();return}
 if(view==='flow'){openFlow();return}
 if(view==='science'){openScience();return}
 if(view==='predict'){initProbe();return}
 if(view==='mlp'){
  const id=++sampleSerial;mlpValues=null;moeValues=null;
  if(layer().moe){
   $('inspectTitle').textContent='MoE Expert inspector';
   $('mlpMainTitle').textContent='Sparse MoE Routing (Residues × Experts)';
   $('mlpPickerWrap').hidden=true;
   panel.innerHTML=block('Reading MoE router probabilities…');
   canvasSize($('unitGrid'));canvasSize($('profile'));
   arr(index+'/router').then(values=>{
    if(id!==sampleSerial||view!=='mlp')return;
    moeValues=values;updateStudy();
   }).catch(e=>toast(e.message));return
  }
  $('mlpMainTitle').textContent='MLP activation grid';
  $('mlpPickerWrap').hidden=false;
  panel.innerHTML=block('Reading MLP activations…');$('unitPick').max=layer().mlp.width;
  $('unitFoot').textContent='';canvasSize($('unitGrid'));canvasSize($('profile'));
  arr(index+'/mlp').then(values=>{
   if(id!==sampleSerial||view!=='mlp')return;
   mlpValues=values;updateStudy();
  }).catch(e=>toast(e.message));return
 }
 if(view==='contacts')loadContacts();
}
function updateStudy(){
 if(view==='trace')return traceRequest();
 if(view==='compare')openCompare();
 if(view==='edge')openEdge();
 if(view==='flow')renderFlowView();
 if(view==='science')renderScience();
 if(view==='predict'){if(pView==='dms')drawDMS();else requestProbe()}
 if(view==='mlp'){if(layer().moe&&moeValues)showMoE();else if(mlpValues)showMLP()}
 if(view==='contacts'&&pairData)showContacts();
}

// =========================================================================
// PREDICT VIEW: Temp/Top-p/Top-k, Continuous Steering α, DLA, Live Generate, DMS
// =========================================================================
$('predictViewSwitch').querySelectorAll('button').forEach(b=>b.onclick=()=>{
 pView=b.dataset.pview;
 $('predictViewSwitch').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x===b));
 if(view==='predict')initProbe();
});
$('lensModeSwitch').querySelectorAll('button').forEach(b=>b.onclick=()=>{
 lensMode=b.dataset.lmode;
 $('lensModeSwitch').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x===b));
 if(lastProbe&&lastProbe.key===probeKey())paintProb(lastProbe.data);
});

function thermo(full=false){
 return `<div class="thermo"><label for="temperature">Temp (T)</label><input id="temperature" type="range" min=".1" max="2.5" step=".05" value="${temp}"><button id="resetTemp" class="subtle thermoVal" title="Reset T = 1">${fmt(temp,2)}</button></div>`+
 (full?`<div class="thermo"><label for="topPSlider">Top-p</label><input id="topPSlider" type="range" min=".1" max="1" step=".05" value="${topP}"><button id="resetTopP" class="subtle thermoVal" title="Reset Top-p = 1">${fmt(topP,2)}</button></div>
 <div class="thermo"><label for="topKSlider">Top-k</label><input id="topKSlider" type="range" min="1" max="20" step="1" value="${topK}"><button id="resetTopK" class="subtle thermoVal" title="Reset Top-k = 20">${topK}</button></div>`:'');
}
function bindThermo(){
 function setT(v){temp=+v;$('temperature').value=temp;$('resetTemp').textContent=fmt(temp,2);sampledId=null;if(lastProbe&&lastProbe.key===probeKey())paintProb(lastProbe.data)}
 $('temperature').oninput=e=>setT(e.target.value);
 $('resetTemp').onclick=()=>setT(1);
 if($('topPSlider')){
  function setP(v){topP=+v;$('topPSlider').value=topP;$('resetTopP').textContent=fmt(topP,2);sampledId=null;if(lastProbe&&lastProbe.key===probeKey())paintProb(lastProbe.data)}
  $('topPSlider').oninput=e=>setP(e.target.value);$('resetTopP').onclick=()=>setP(1);
 }
 if($('topKSlider')){
  function setK(v){topK=+v;$('topKSlider').value=topK;$('resetTopK').textContent=topK;sampledId=null;if(lastProbe&&lastProbe.key===probeKey())paintProb(lastProbe.data)}
  $('topKSlider').oninput=e=>setK(e.target.value);$('resetTopK').onclick=()=>setK(20);
 }
}
function miniBox(){
 return block(`<div class="line"><b class="title">${isCausal(c)?'Next after '+res(r):'Masked pass · '+res(r)}</b><button id="miniGo" class="subtle">Predict ↗</button></div><div id="miniRead" aria-live="polite">Running readout…</div>${thermo(false)}<div class="footnote" id="miniNote">Conditioned on 20 amino acids</div>`)
}
function renderGenStrip(){
 const el=$('genStrip');
 if(!genProposal){el.hidden=true;return}
 el.hidden=false;
 const chips=genProposal.steps.map(s=>`<span class="chip" title="p=${percent(s.prob,2)} · H=${fmt(s.entropy,2)}b">${s.wt?s.wt+s.pos+'→':''}<b>${s.aa}</b>${s.wt?'':s.pos}</span>`).join('');
 el.innerHTML=`<div class="line wrap"><span>${genProposal.mode==='causal'?'Live continuation':'Infill sample'} (${genProposal.newSeq.length} aa):</span><div class="genChips">${chips}</div></div><div class="line"><button id="traceGenBtn" class="primary">Trace sample</button><button id="closeGenBtn" class="subtle">×</button></div>${bioPillsHtml(genProposal.biophysics)}`;
 $('closeGenBtn').onclick=()=>{genProposal=null;renderGenStrip()};
 $('traceGenBtn').onclick=async()=>{
  if(st.busy)return;
  try{
   await post('run',{key:m.key,seq:m.direction==='cn'?[...genProposal.newSeq].reverse().join(''):genProposal.newSeq,device:m.device,recycles:m.recycles||0,direction:m.direction||'nc'});
   genProposal=null;renderGenStrip();st.busy=true;pollSoon();toast('Tracing sampled sequence…');
  }catch(e){toast(e.message)}
 };
}
function initProbe(){
 $('predictViewSwitch').querySelectorAll('button').forEach(x=>x.classList.toggle('active',x.dataset.pview===pView));
 $('siteReadoutWrap').hidden=pView!=='site';
 $('dmsWrap').hidden=pView!=='dms';
 $('taskMode').hidden=pView==='dms'||isCausal(c);$('pinPred').hidden=pView==='dms';
 $('alphabetMode').hidden=pView==='dms';
 $('saveProbe').hidden=pView==='dms';
 $('saveDms').hidden=pView!=='dms'||!dmsData;
 $('modelName').textContent=pView==='dms'?'Per-site likelihood ratios':isCausal(c)?'Next-token probabilities':'Masked-site probabilities';
 $('inspectTitle').textContent=pView==='dms'?'Site likelihoods':'Prediction controls';
 if(pView==='dms'){renderDmsPane();return}
 const opts=range(c.depth).map(k=>`<option value="${k+1}">${m.layers[k+1].title}</option>`).join('');
 if(omit==='none'){blockId=Math.max(1,index);headId=Math.max(0,attHead)}
 const panel=$('bodyPanel');
 const moeMode=isMoE(c);
 const omitOptions=moeMode
  ?'<option value="none">Baseline only</option><option value="head">Steer / ablate one head</option><option value="mlp">Steer / ablate full MoE branch</option><option value="expert">Steer / ablate one routed expert</option>'
  :'<option value="none">Baseline only</option><option value="head">Steer / ablate one head</option><option value="unit">Steer / ablate one MLP channel</option><option value="mlp">Steer / ablate MLP branch</option>';
 const dirBar=c.dirTokens?`<div class="line"><small>Reading order</small><button id="flipDirBtn" class="subtle">${m.direction==='cn'?'C → N (2) · Flip ⇄':'N → C (1) · Flip ⇄'}</button></div>`:'';
 panel.innerHTML=block(`<div id="observed"></div>${dirBar}${thermo(true)}<div class="actionRow"><button id="sampleTok">Draw baseline</button><button id="stepOneBtn" title="Sample one position">${isCausal(c)?'Step +1 aa':'Infill +1 aa'}</button></div><div class="actionRow"><button id="mutateRun" title="Substitute focused amino acid and re-run live trace">Mutate &amp; trace</button><button id="genRun" title="Live interactive multi-step sampling at current Temperature, Top-p and Top-k">${isCausal(c)?'Generate +5 aa':'Infill 5 sites'}</button></div><div class="line"><label for="sampleSeed" class="footnote">Sequence sampling seed</label><input id="sampleSeed" type="number" min="0" max="4294967295" step="1" value="${samplingSeed}"></div><div id="uncertainty"></div>`)+
 block(`<div class="line"><b>Causal steering (α)</b><button class="subtle" id="clearAblate">Reset</button></div>
 <select aria-label="Intervention" id="omit">${omitOptions}</select>
 <div id="ablateOpts" class="line"><select id="ablateBlock" aria-label="Block to modify">${opts}</select><select id="ablateHead" aria-label="Head to modify"></select><select id="ablateExpert" aria-label="MoE expert to modify"></select><input type="number" id="ablateUnit" aria-label="MLP channel to modify" min="1" max="${c.ff}"></div>
 <div class="line"><label for="scopeMode">Intervention scope</label><select id="scopeMode"><option value="site">Selected query site only</option><option value="all">All sequence positions</option></select></div>
 <div id="alphaBox" hidden>
  <div class="thermo"><label for="ablateAlpha">Scale α</label><input id="ablateAlpha" type="range" min="-2" max="2" step=".25" value="${alpha}"><span id="alphaVal" class="thermoVal">${fmt(alpha,2)}×</span></div>
  <div class="alphaChips"><button data-a="0">0× Ablate</button><button data-a="0.5">0.5×</button><button data-a="2">2× Boost</button><button data-a="-1">−1× Invert</button></div>
 </div>
 <div id="ablateStats"></div><small id="perturbHelp"></small>`)+
 block(`<div class="line"><b>Head ablation · 20 aa</b><button id="sweepHeadsBtn" class="subtle">Sweep L${blockId}</button></div><div id="sweepResults"><small>Zero each head in L${blockId} at the selected query site by default. Switch scope when a block-wide intervention is scientifically intended. Rank the change from baseline by Jensen–Shannon divergence in bits.</small></div>`)+
 block(`<b>Interpretation</b><span id="takeaway" class="footnote"></span><button id="toMlp">${moeMode?'Inspect MoE Experts ↗':'Inspect original MLP ↗'}</button>`);
 $('ablateHead').replaceChildren(...range(c.heads).map(k=>option(k,'Head '+(k+1))));
 $('ablateExpert').replaceChildren(...range(c.experts||8).map(k=>option(k,'Expert #'+(k+1))));
 if(moeMode&&omit==='unit')omit='expert';
 if(!moeMode&&omit==='expert')omit='unit';
 $('omit').value=omit;$('ablateBlock').value=blockId;$('ablateHead').value=headId;$('ablateExpert').value=expertId;$('ablateUnit').value=unitId+1;
 $('omit').onchange=e=>{omit=e.target.value;if(omit!=='none'&&alpha===1)alpha=0;requestProbe()};
 $('clearAblate').onclick=()=>{omit='none';alpha=0;$('omit').value=omit;requestProbe()};
 $('ablateBlock').onchange=e=>{blockId=+e.target.value;sweepData=null;if($('sweepHeadsBtn'))$('sweepHeadsBtn').textContent='Sweep L'+blockId;requestProbe()};
 $('ablateHead').onchange=e=>{headId=+e.target.value;requestProbe()};
 $('ablateExpert').onchange=e=>{expertId=+e.target.value;requestProbe()};
 $('ablateUnit').onchange=e=>{unitId=clamp(round(+e.target.value)-1,0,c.ff-1);e.target.value=unitId+1;requestProbe()};
 $('scopeMode').onchange=e=>{interventionScope=e.target.value;sweepData=null;requestProbe()};
 if($('flipDirBtn'))$('flipDirBtn').onclick=async()=>{
  if(st.busy)return;
  const nextDir=m.direction==='cn'?'nc':'cn';
  try{await post('run',{key:m.key,seq:m.originalSequence,device:m.device,recycles:0,direction:nextDir});st.busy=true;pollSoon();toast('Switching reading direction to '+(nextDir==='cn'?'C → N':'N → C')+'…')}
  catch(e){toast(e.message)}
 };
 $('sampleSeed').onchange=e=>{samplingSeed=Number(e.target.value)>>>0;e.target.value=samplingSeed};
 $('stepOneBtn').onclick=async()=>{
  if(genBusy||st.busy)return;
  const origin=gen,start=r,startKey=probeKey();genBusy=true;syncGenerationButtons();
  try{
   const baseSeq=genProposal?genProposal.newSeq:m.seq;
   const baseSite=genProposal?(genProposal.mode==='causal'?baseSeq.length-1:genProposal.steps.at(-1).pos):r;
   if(baseSite>=baseSeq.length)return toast('Reached the end of the sequence.');
   const seed=(Number($('sampleSeed').value)+(genProposal?.steps.length||0))>>>0;
   const ans=await post('generate',{generation:gen,context:baseSeq,site:baseSite,steps:1,temperature:temp,topP,topK,seed,forcedAA:!genProposal&&sampledId!=null&&lastProbe?lastProbe.data.vocab[sampledId]:null});
   if(origin!==gen||start!==r||view!=='predict'||pView!=='site'||probeKey()!==startKey)return;
   if(!ans.steps.length)return toast('The checkpoint length limit was reached.');
   if(genProposal&&genProposal.mode===ans.mode){
    genProposal={...ans,steps:[...genProposal.steps,...ans.steps]};
   }else genProposal=ans;
   sampledId=null;renderGenStrip();toast('Stepped +1 aa → '+ans.steps.at(-1).aa+' (p='+percent(ans.steps.at(-1).prob,1)+')');
  }catch(e){toast(e.message)}finally{genBusy=false;syncGenerationButtons()}
 };
 $('sweepHeadsBtn').onclick=runHeadSweep;
 renderSweepResults();
 function setAlpha(v){
  alpha=clamp(+v,-2,2);$('ablateAlpha').value=alpha;$('alphaVal').textContent=fmt(alpha,2)+'×';
  panel.querySelectorAll('[data-a]').forEach(b=>b.classList.toggle('active',+b.dataset.a===alpha));
  requestProbe();
 }
 $('ablateAlpha').oninput=e=>setAlpha(e.target.value);
 panel.querySelectorAll('[data-a]').forEach(b=>b.onclick=()=>setAlpha(+b.dataset.a));
 $('toMlp').onclick=()=>{index=omit==='none'?Math.max(1,index):blockId;unitLocked=omit==='unit';setView('mlp')};
 $('genRun').onclick=async()=>{
  if(genBusy||st.busy)return;
  const origin=gen,start=r,startKey=probeKey();genBusy=true;syncGenerationButtons();
  try{
   const ans=await post('generate',{generation:gen,site:r,steps:5,temperature:temp,topP,topK,seed:Number($('sampleSeed').value)>>>0});
   if(origin!==gen||start!==r||view!=='predict'||pView!=='site'||probeKey()!==startKey)return;
   if(!ans.steps.length)return toast('The checkpoint length limit was reached.');
   genProposal=ans;sampledId=null;renderGenStrip();
   toast((ans.mode==='causal'?'Generated ':'Infilled ')+ans.steps.length+' residues at T='+fmt(temp,2));
  }catch(e){toast(e.message)}
  finally{genBusy=false;syncGenerationButtons()}
 };
 renderGenStrip();bindThermo();requestProbe();
}
$('taskMode').querySelectorAll('[data-task]').forEach(b=>b.onclick=()=>{task=b.dataset.task;scoreToken=null;requestProbe()});
$('alphabetMode').onchange=()=>{scoreToken=null;sampledId=null;if(lastProbe&&lastProbe.key===probeKey())paintProb(lastProbe.data)};
function queryArgs(){
 const mini=view==='model',x=mini?'none':omit;
 return {generation:gen,site:r,mode:mini?(isCausal(c)?'after':'mask'):task,remove:x,
         alpha:x==='none'?0:alpha,scope:interventionScope,block:x==='none'?1:blockId,head:x==='head'?headId:0,unit:x==='unit'?unitId:0,expert:x==='expert'?expertId:0};
}
const probeKey=()=>JSON.stringify(queryArgs());
function onQuery(){return m?.vocab&&((view==='predict'&&pView==='site')||(view==='model'&&$('miniRead')&&!$('inspector').hidden))}
function syncGenerationButtons(){
 const allowed=omit==='none'&&task!=='prefix'&&$('alphabetMode').value==='aa';
 for(const id of ['stepOneBtn','genRun']){
  if(!$(id))continue;
  $(id).disabled=genBusy||!allowed||lastProbe?.key!==probeKey();
  $(id).title=allowed?'Sample from the baseline with the selected filters.':'Use Baseline only and 20 amino acids with a masked site or causal model to sample a sequence.';
 }
}
function requestProbe(){
 if(!onQuery())return;
 const params=queryArgs(),key=JSON.stringify(params);
 if(view==='predict'&&pView==='site'){
  const isGPT=isCausal(c);
  sampledId=null;
  for(const id of ['stepOneBtn','genRun','sampleTok','mutateRun'])$(id).disabled=true;
  renderSweepResults();renderGenStrip();
  $('taskMode').querySelectorAll('[data-task]').forEach(b=>b.classList.toggle('active',b.dataset.task===task));
  $('ablateOpts').hidden=omit==='none';$('alphaBox').hidden=omit==='none';
  $('ablateUnit').hidden=omit!=='unit';$('ablateHead').hidden=omit!=='head';$('ablateExpert').hidden=omit!=='expert';
  $('ablateAlpha').value=alpha;$('alphaVal').textContent=fmt(alpha,2)+'×';
  $('bodyPanel').querySelectorAll('[data-a]').forEach(b=>b.classList.toggle('active',+b.dataset.a===alpha));
  $('perturbHelp').textContent=omit==='none'?'Steer an attention head, MLP neuron, or MLP branch from −2× (invert) through 0× (zero-ablate) to +2× (amplify).':({head:`Scales Head ${headId+1} by ${fmt(alpha,2)}× before output projection.`,unit:`Scales MLP channel #${unitId+1} by ${fmt(alpha,2)}× before projection.`,mlp:`Scales the full ${isMoE(c)?'MoE':'MLP'} residual update by ${fmt(alpha,2)}×.`,expert:`Scales Expert #${expertId+1} only for tokens routed to it by ${fmt(alpha,2)}×.`})[omit]+' Applied at '+(interventionScope==='site'?'the selected query site only.':'every sequence position.')+' Zero-ablation is an OOD perturbation; use α=1 as the identity control.';
  const i=r+Number(isGPT),aa=m.seq[i],right=task==='mask'?m.seq.slice(r+1):'';
  const context=m.seq.slice(0,i);
  $('queryContext').innerHTML=`<span>${context.length>21?'…':''}${context.slice(-21).split('').join(' ')}</span> <b>${isGPT?'?':'MASK'}</b> <span>${right.slice(0,21).split('').join(' ')}${right.length>21?'…':''}</span><small>${isGPT?'After '+res(r):'Site '+(r+1)} · ${task==='mask'?'Both flanks':isGPT?'Prefix only':'Suffix removed'}</small>`;
  $('observed').innerHTML=`<div class="label">${isGPT?'Next position':'Held-out residue'}</div><div class="hero">${aa?res(i):'Site '+(i+1)}<small>${aa?AA[aa]:'Beyond input'}</small></div>`+(aa?bioBadge(aa):'');
  $('pinPred').disabled=true;$('pinnedPredBar').hidden=true;$('saveProbe').disabled=true;$('probBody').hidden=true;$('probeState').hidden=false;
  $('probeState').textContent='Computing '+(omit==='none'?'readout & branch logit changes…':'baseline & steered intervention…');
  for(const id of ['uncertainty','ablateStats','takeaway'])$(id).replaceChildren();
 }
 clearTimeout(debounceId);pending=null;
 if(snapshots.has(key)){publish(key,snapshots.get(key));return}
 debounceId=setTimeout(()=>{pending={key,params};pump()},playing?130:55);
}
function publish(key,data){
 if(!onQuery()||key!==probeKey())return;
 lastProbe={key,data};paintProb(data);
}
async function pump(){
 if(running||!pending||closedApp)return;
 if(!onQuery()||pending.key!==probeKey()){pending=null;return}
 const {key,params}=pending;pending=null;running=true;
 try{
  const data=await post('probe',params);
  if(data.logits&&params.generation===gen){
   snapshots.set(key,data);if(snapshots.size>100)snapshots.delete(snapshots.keys().next().value);
   publish(key,data);
  }
 }catch(e){
  if(onQuery()&&key===probeKey()){
   const el=view==='model'?$('miniRead'):$('probeState');
   el.hidden=false;el.textContent=e.message+' ';const retry=document.createElement('button');retry.textContent='Retry';retry.onclick=requestProbe;el.append(retry)
  }
 }finally{running=false;if(pending)pump()}
}
function softmax(logits,support,t){
 const max=Math.max(...support.map(i=>logits[i]));
 const weights=support.map(i=>Math.exp((logits[i]-max)/t)),total=weights.reduce((a,b)=>a+b,0);
 const p=Array(logits.length).fill(0);support.forEach((v,i)=>p[v]=weights[i]/total);return p;
}
const entropy=p=>p.reduce((s,v)=>s-(v>0?v*Math.log2(v):0),0);
const jsd=(p,q)=>Math.max(0,entropy(p.map((x,i)=>(x+q[i])/2))-(entropy(p)+entropy(q))/2);

function summarize(d){
 const all=range(d.vocab.length),aa=all.filter(i=>d.vocab[i].length===1&&canonical.includes(d.vocab[i]));
 const support=view==='model'||$('alphabetMode').value==='aa'?aa:all;
 const last=d.logits.at(-1),p=softmax(last,support,temp),q=d.ablated?softmax(d.ablated.at(-1),support,temp):null;
 const p1=softmax(last,support,1.0);
 const full=softmax(last,all,temp),mass=aa.reduce((s,i)=>s+full[i],0);
 const order=[...support].sort((a,b)=>p[b]-p[a]),target=d.vocab.indexOf(d.observed),rank=order.indexOf(target);
 const activeSet=new Set();let cum=0;
 const kLim=Math.min(order.length,topK);
 for(let idx=0;idx<kLim;idx++){
  const tokId=order[idx];
  activeSet.add(tokId);cum+=p[tokId];
  if(cum>=topP)break;
 }
 const llr=target>=0&&support.includes(target)?support.reduce((acc,id)=>{acc[id]=last[id]-last[target];return acc},{}):null;
 return {order,p,q,p1,llr,activeSet,mass,rank,target,support,bits:entropy(p),div:q?jsd(p,q):null};
}
function paintProb(d){
 const {order,p,q,llr,activeSet,mass,rank,target,support,bits,div}=summarize(d),top=order[0];
 if(view==='model'){
  if(!$('miniRead'))return;
  $('miniRead').innerHTML=order.slice(0,4).map((id,i)=>`<div class="rank" title="${AA[d.vocab[id]]||d.vocab[id]} · ${percent(p[id],4)}"><span>${d.vocab[id]}${target===id?' •':''}</span><b><i style="background:${i===0?gold:blue};width:${100*p[id]/p[top]}%"></i></b><span>${percent(p[id],2)}</span></div>`).join('');
  $('miniNote').textContent='20 aa · '+fmt(bits,2)+' bits · mass '+percent(mass,1)+(rank<0?'':' · '+d.observed+' #'+(rank+1));return;
 }
 if(view!=='predict'||pView!=='site')return;
 $('pinPred').disabled=false;$('sampleTok').disabled=false;
 syncGenerationButtons();
 $('probeState').hidden=true;$('probBody').hidden=false;$('saveProbe').disabled=false;
 const linked=d.vocab.indexOf(scoreToken),focus=support.includes(linked)?linked:(rank<0?top:target);
 const focusLlr=llr?llr[focus]:null;
 $('uncertainty').innerHTML=pairBox('Bits · effective size',fmt(bits,2)+' b · '+fmt(2**bits,1),'Observed rank',rank>=0?(rank+1)+' / '+support.length:'—')+
  (focusLlr!=null?pairBox('Focus LLR (T=1)',signed(focusLlr,3),'Nucleus set',activeSet.size+' tokens'):'')+
  `<div class="footnote">Canonical mass in full vocab · ${percent(mass,2)}</div>`;
 $('ablateStats').innerHTML=q?pairBox('JSD · bits',div<.001?div.toExponential(2):fmt(div,4),'Δ '+esc(d.vocab[focus])+' · pp',signed(100*(q[focus]-p[focus]),3)):'';
 $('ablateStats').hidden=!q;
 const tok=esc(d.vocab[focus]),hasAA=support.length===20;
 $('takeaway').textContent=(d.mode==='after'?'Only the causal prefix reaches this decoder position. ':d.mode==='mask'?'This pass masks the selected site while keeping both flanks. ':'Left-context mask estimate. ')+
  (q?`Steering (${fmt(d.alpha??0,2)}×) shifts ${d.vocab[focus]} from ${percent(p[focus],3)} to ${percent(q[focus],3)}.`:`At T = ${fmt(temp,2)}, top candidate is ${d.vocab[top]} (${percent(p[top],2)}).`)+
  (focusLlr!=null&&focus!==target?' Zero-shot LLR('+d.observed+(d.position)+'→'+d.vocab[focus]+') = '+signed(focusLlr,2)+'.':'');
 $('probTitle').textContent=hasAA?'Amino acid probabilities & LLR':'Full token probabilities';
 $('probLegend').innerHTML=dotText(sea,'Baseline')+(q?dotText(pink,'Steered · Δ pp'):(llr?dotText(mint,'LLR · nats at T=1'):'Raw logit'))+(rank>=0?dotText(gold,'Observed'):'');
 const cap=Math.max(...p,...(q||[0])),probs=$('probTable');
 probs.style.setProperty('--rows',Math.ceil(order.length/2));
 probs.innerHTML=order.map((i,k)=>{
  const out=!activeSet.has(i),isSamp=sampledId===i;
  const col5=q?`<code class="change">${signed(100*(q[i]-p[i]),2)}</code>`:
   (llr?`<code class="${i===target?'llrZero':llr[i]>0?'llrPos':'llrNeg'}">${i===target?'obs':signed(llr[i],2)}</code>`:`<code>${fmt(d.logits.at(-1)[i],1)}</code>`);
  const bioC=BIO[d.vocab[i]]?.col||'#d5deed';
  return `<button data-score="${i}" class="probRow ${focus===i?'focus':''} ${out?'outside':''} ${isSamp?'sampled':''}" title="Token ${esc(d.vocab[i])} · ID ${i} · logit ${fmt(d.logits.at(-1)[i],4)} · ${percent(p[i],4)}${llr?' · LLR '+signed(llr[i],3):''}${q?' → '+percent(q[i],4):''}"><span>${k+1}</span><b style="color:${i===target?gold:bioC}">${esc(d.vocab[i])}</b><span class="tracks"><i style="width:${p[i]/cap*100}%"></i>${q?`<i style="width:${q[i]/cap*100}%"></i>`:''}</span><code>${percent(p[i],2)}</code>${col5}</button>`;
 }).join('');
 probs.querySelectorAll('button').forEach(b=>b.onclick=()=>{scoreToken=d.vocab[+b.dataset.score];paintProb(d)});
 renderPinnedPredBar(d,p);renderSweepResults();
 $('pathTitle').innerHTML=(lensMode==='temp'?'Temperature vs. Entropy & Probability · ':lensMode==='dla'?'Branch logit changes · baseline · ':lensMode==='heatmap'?'Logit lens depth heatmap · ':'Readout by depth · ')+'<span class="teal">'+tok+'</span>';
 if($('sampleTok'))$('sampleTok').onclick=()=>{
  const pool=[...activeSet],tot=pool.reduce((s,id)=>s+p[id],0);
  let u=Math.random()*tot,picked=pool[0];
  for(const id of pool){u-=p[id];if(u<=0){picked=id;break}}
  sampledId=picked;scoreToken=d.vocab[picked];paintProb(d);
  toast('Sampled '+d.vocab[picked]+' ('+(AA[d.vocab[picked]]||'token')+') · p = '+percent(p[picked],2)+' at T='+fmt(temp,2)+', top-p='+fmt(topP,2));
 };
 if($('mutateRun')){
  const targetSite=d.position-1,mutAA=d.vocab[focus];
  const validMut=mutAA.length===1&&canonical.includes(mutAA)&&targetSite<m.seq.length&&mutAA!==m.seq[targetSite];
  $('mutateRun').disabled=!validMut||st.busy;
  $('mutateRun').textContent=validMut?`Mutate ${m.seq[targetSite]}${d.position}→${mutAA}`:'Select mutant';
  $('mutateRun').onclick=async()=>{
   if(!validMut||st.busy)return;
   const newSeq=m.seq.slice(0,targetSite)+mutAA+m.seq.slice(targetSite+1);
   try{
    await post('run',{key:m.key,seq:m.direction==='cn'?[...newSeq].reverse().join(''):newSeq,device:m.device,recycles:m.recycles||0,direction:m.direction||'nc'});
    st.busy=true;pollSoon();toast('Tracing mutant '+m.seq[targetSite]+d.position+mutAA+'…');
   }catch(e){toast(e.message)}
  };
 }
 $('saveProbe').onclick=()=>saveLocal('site-'+d.position+'.json',JSON.stringify({checkpoint:c,hardware:m.hardware,sequence:m.seq,temperature:temp,topP,topK,alpha:d.alpha,support:support.map(i=>d.vocab[i]),baseline:p,intervention:q,llr,samplingSeed,sample:genProposal,entropyBits:bits,effectiveAlphabetSize:2**bits,jsdBits:div,headSweep20:sweepData?.context===sweepContext()?sweepData:null,focus:d.vocab[focus],query:d},null,2));
 if(lensMode==='temp')drawTempCurve(d,focus,support);
 else if(lensMode==='dla')drawDLA(d,focus);
 else if(lensMode==='heatmap')drawLensHeatmap(d,order.slice(0,10),support);
 else drawLens(d,focus,support);
}

function sweepContext(){
 return JSON.stringify([gen,r,blockId,task,scoreToken,temp]);
}
function renderSweepResults(){
 const box=$('sweepResults');
 if(!box)return;
 if(!sweepData||sweepData.context!==sweepContext()){box.innerHTML=`<small>Zero each of the ${c.heads} heads in L${blockId} separately across all positions. Rank the change from baseline by Jensen–Shannon divergence in bits.</small>`;return}
 const topJ=Math.max(1e-5,...sweepData.heads.map(h=>h.jsd));
 box.innerHTML=`<div class="ranks">${sweepData.heads.slice(0,5).map(h=>`<button class="rank sweepRow" data-swh="${h.head}" title="Click to steer Head ${h.head+1} in Layer ${sweepData.block} · top token after ablation: ${h.topAfter}"><span>L${sweepData.block}·H${h.head+1}</span><b><i style="background:${gold};width:${100*h.jsd/topJ}%"></i></b><span>${h.jsd<.001?h.jsd.toExponential(1):fmt(h.jsd,3)}b (${signed(100*h.deltaFocus,1)}pp)</span></button>`).join('')}</div><small>Swept ${sweepData.heads.length} heads in ${fmt(sweepData.elapsed,2)}s · focus ${sweepData.focus} (p=${percent(sweepData.baseProb,1)}). Click any head to steer.</small>`;
 box.querySelectorAll('[data-swh]').forEach(b=>b.onclick=()=>{omit='head';alpha=0;headId=+b.dataset.swh;$('omit').value='head';$('ablateHead').value=headId;requestProbe()});
}
async function runHeadSweep(){
 if(sweepBusy||st.busy||!m?.vocab)return;
 sweepBusy=true;if($('sweepHeadsBtn')){$('sweepHeadsBtn').disabled=true;$('sweepHeadsBtn').textContent='Sweeping…'}
 try{
  const focusAA=lastProbe?.key===probeKey()&&canonical.includes(scoreToken||'-')?scoreToken:
    lastProbe?.key===probeKey()&&canonical.includes(lastProbe.data.observed||'-')?lastProbe.data.observed:null;
  const context=sweepContext();const result=await post('sweep',{generation:gen,site:r,block:blockId,mode:task,scope:interventionScope,focus:focusAA,temperature:temp});
  if(sweepContext()!==context)return;sweepData={...result,context};renderSweepResults();toast('Ranked all '+sweepData.heads.length+' heads in L'+sweepData.block+' by change from baseline (JSD).');
 }catch(e){toast(e.message)}
 finally{sweepBusy=false;if($('sweepHeadsBtn')){$('sweepHeadsBtn').disabled=false;$('sweepHeadsBtn').textContent='Sweep L'+blockId}}
}
function renderPinnedPredBar(d,p){
 const bar=$('pinnedPredBar');
 if(!bar)return;
 $('pinPred').textContent=pinnedPred?'Unpin readout':'Pin readout';
 if(!pinnedPred){bar.hidden=true;return}
 bar.hidden=false;
 if(pinnedPred.context!==JSON.stringify([m.seq,m.direction,d.mode,d.position,temp])){
  bar.textContent='Pin retained. Match sequence, direction, task, site and temperature to compare.';return
 }
 // Compare distributions conditioned on the canonical amino acids.
 const cur20=Array.from(canonical,aa=>{const i=d.vocab.indexOf(aa);return i>=0?p[i]:0});
 const sC=cur20.reduce((a,b)=>a+b,0)||1, pC=cur20.map(v=>v/sC);
 const pP=pinnedPred.probs20;
 const kl=pC.reduce((s,v,i)=>s+(v>1e-12?v*Math.log2(v/Math.max(pP[i],1e-12)):0),0);
 const jv=jsd(pC,pP);
 let bestIdx=0,bestAbs=0;
 for(let i=0;i<20;i++){const df=Math.abs(pC[i]-pP[i]);if(df>bestAbs){bestAbs=df;bestIdx=i}}
 const aaB=canonical[bestIdx], dpp=100*(pC[bestIdx]-pP[bestIdx]);
 bar.innerHTML=`<span>Pinned · 20 aa <b>${esc(pinnedPred.label)}</b> · KL(cur‖pin) <b>${fmt(kl,3)}b</b> · JSD <b>${fmt(jv,4)}b</b> · Max shift: <b>${aaB} ${signed(dpp,1)} pp</b></span><button id="clearPinPred" class="subtle">Clear</button>`;
 $('clearPinPred').onclick=()=>{pinnedPred=null;renderPinnedPredBar(d,p)};
}
$('pinPred').onclick=()=>{
 if(pinnedPred){pinnedPred=null;if(lastProbe)renderPinnedPredBar(lastProbe.data,summarize(lastProbe.data).p);return}
 if(!lastProbe||lastProbe.key!==probeKey())return toast('Wait for the live readout first.');
 const d=lastProbe.data,{p}=summarize(d);
 const raw20=Array.from(canonical,aa=>{const i=d.vocab.indexOf(aa);return i>=0?p[i]:0});
 const tot=raw20.reduce((a,b)=>a+b,0)||1;
 pinnedPred={context:JSON.stringify([m.seq,m.direction,d.mode,d.position,temp]),label:`${c.name} (${m.direction==='cn'?'C→N':'N→C'} · pos ${d.position} · T=${fmt(temp,2)})`,probs20:raw20.map(v=>v/tot)};
 renderPinnedPredBar(d,p);toast('Pinned distribution. Load another checkpoint (e.g. ProtGPT3 Base vs DPO) to measure KL/JSD shifts.');
};
function drawTempCurve(d,focus,support){
 const el=$('trajectory'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el);
 const lastLogits=d.logits.at(-1);
 const ts=[];for(let v=0.1;v<=2.501;v+=0.08)ts.push(+v.toFixed(2));
 const ents=[],pTops=[],pFoc=[];
 for(const tv of ts){
  const pv=softmax(lastLogits,support,tv);
  ents.push(entropy(pv));
  pTops.push(Math.max(...support.map(i=>pv[i])));
  pFoc.push(pv[focus]);
 }
 const padL=48,padR=48,padT=14,padB=22;
 const X=tv=>padL+(tv-0.1)/(2.5-0.1)*(w-padL-padR);
 const maxH=Math.log2(Math.max(2,support.length));
 const YH=v=>h-padB-(h-padT-padB)*(v/maxH);
 const YP=v=>h-padB-(h-padT-padB)*v;
 // Grid
 ctx.font='10.5px Consolas,monospace';ctx.textBaseline='middle';
 for(let k=0;k<=2;k++){
  const f=k/2,y=YP(f);
  ctx.strokeStyle='#24334a';ctx.beginPath();ctx.moveTo(padL,y);ctx.lineTo(w-padR,y);ctx.stroke();
  ctx.fillStyle=sea;ctx.textAlign='right';ctx.fillText(fmt(maxH*f,1)+'b',padL-6,y);
  ctx.fillStyle=gold;ctx.textAlign='left';ctx.fillText(round(100*f)+'%',w-padR+6,y);
 }
 // Active temperature vertical line
 const ax=X(clamp(temp,0.1,2.5));
 ctx.strokeStyle='#ffffffb0';ctx.lineWidth=1.4;ctx.setLineDash([3,3]);ctx.beginPath();ctx.moveTo(ax,padT);ctx.lineTo(ax,h-padB);ctx.stroke();ctx.setLineDash([]);
 // Plot curves
 const plotLine=(ys,mapY,col,dash)=>{
  ctx.save();ctx.strokeStyle=col;ctx.lineWidth=2;if(dash)ctx.setLineDash([4,3]);
  ctx.beginPath();ts.forEach((tv,i)=>i?ctx.lineTo(X(tv),mapY(ys[i])):ctx.moveTo(X(tv),mapY(ys[i])));ctx.stroke();ctx.restore();
 };
 plotLine(ents,YH,sea,false);
 plotLine(pTops,YP,gold,false);
 plotLine(pFoc,YP,pink,true);
 // Legend & X ticks
 ctx.font='11px Segoe UI,sans-serif';ctx.textAlign='left';ctx.textBaseline='top';
 ctx.fillStyle=sea;ctx.fillRect(padL+6,2,10,3);ctx.fillStyle='#cbd9ee';ctx.fillText('Entropy (bits)',padL+20,-1);
 ctx.fillStyle=gold;ctx.fillRect(padL+118,2,10,3);ctx.fillStyle='#cbd9ee';ctx.fillText('Top-1 prob',padL+132,-1);
 ctx.fillStyle=pink;ctx.fillRect(padL+212,2,10,3);ctx.fillStyle='#cbd9ee';ctx.fillText('P('+d.vocab[focus]+')',padL+226,-1);
 ctx.fillStyle='#91a4c0';ctx.font='10.5px Consolas,monospace';ctx.textAlign='center';
 [0.1,0.5,1.0,1.5,2.0,2.5].forEach(tv=>ctx.fillText('T='+tv.toFixed(1),X(tv),h-padB+5));
 const curP=softmax(lastLogits,support,temp),curH=entropy(curP);
 $('pathNote').textContent=`Temperature response · T = ${fmt(temp,2)} → H = ${fmt(curH,2)} bits (effective size ${fmt(2**curH,1)}) · Click anywhere on chart to set Temperature live.`;
 const tAt=e=>clamp(0.1+((e.offsetX-padL)/(w-padL-padR))*2.4,0.1,2.5);
 el.onpointermove=e=>{const tv=+tAt(e).toFixed(2),pv=softmax(lastLogits,support,tv),hv=entropy(pv);tip(e,`T = ${fmt(tv,2)}\\nEntropy: ${fmt(hv,2)} bits · Effective size ${fmt(2**hv,1)}\\nTop-1: ${percent(Math.max(...support.map(i=>pv[i])),1)} · P(${d.vocab[focus]}): ${percent(pv[focus],2)}`)};
 el.onpointerleave=noTip;
 el.onclick=e=>{const tv=Math.round(tAt(e)*20)/20;temp=clamp(tv,0.1,2.5);sampledId=null;if($('temperature')){$('temperature').value=temp;$('resetTemp').textContent=fmt(temp,2)}paintProb(d)};
}

function drawDLA(d,focus){
 const el=$('trajectory'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el);
 if(!d.dlaAttn||!d.dlaMlp){ctx.fillStyle='#8da0bc';ctx.font='12px Segoe UI,sans-serif';ctx.fillText('branch logit changes unavailable for this run.',16,32);return}
 const nB=d.dlaAttn.length;
 const aVals=d.dlaAttn.map(row=>row[focus]);
 const mVals=d.dlaMlp.map(row=>row[focus]);
 const maxV=Math.max(0.25,...aVals.map(Math.abs),...mVals.map(Math.abs))*1.12;
 const padL=48,padR=14,padT=16,padB=22;
 const midY=padT+(h-padT-padB)/2, halfH=(h-padT-padB)/2-2;
 const slot=(w-padL-padR)/nB, bw=Math.max(2,Math.min(18,slot*.36));
 // Zero line & ticks
 ctx.strokeStyle='#344662';ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(padL,midY);ctx.lineTo(w-padR,midY);ctx.stroke();
 ctx.font='10.5px Consolas,monospace';ctx.fillStyle='#8fa2be';ctx.textAlign='right';ctx.textBaseline='middle';
 ctx.fillText('+'+fmt(maxV,1),padL-6,padT+4);ctx.fillText('0',padL-6,midY);ctx.fillText('−'+fmt(maxV,1),padL-6,h-padB-4);
 // Active layer highlight
 if(index>=1&&index<=nB){
  ctx.fillStyle='#4fe7d318';ctx.fillRect(padL+(index-1)*slot,padT,slot,h-padT-padB);
 }
 // Paired bars (Attn in sea/cyan, MLP in pink/magenta)
 for(let i=0;i<nB;i++){
  const cx=padL+(i+.5)*slot;
  const ah=clamp(aVals[i]/maxV,-1,1)*halfH;
  const mh=clamp(mVals[i]/maxV,-1,1)*halfH;
  ctx.fillStyle=aVals[i]>=0?sea:'#358a99';
  ctx.fillRect(cx-bw-1,ah>=0?midY-ah:midY,bw,Math.abs(ah));
  ctx.fillStyle=mVals[i]>=0?pink:'#a34978';
  ctx.fillRect(cx+1,mh>=0?midY-mh:midY,bw,Math.abs(mh));
 }
 // Legend
 ctx.font='11px Segoe UI,sans-serif';ctx.textAlign='left';ctx.textBaseline='top';
 ctx.fillStyle=sea;ctx.fillRect(padL+4,3,9,4);ctx.fillStyle='#cbd9ee';ctx.fillText('Attention Δlogit',padL+17,0);
 ctx.fillStyle=pink;ctx.fillRect(padL+122,3,9,4);ctx.fillStyle='#cbd9ee';ctx.fillText('MLP Δlogit',padL+135,0);
 // X axis labels
 ctx.fillStyle='#91a4c0';ctx.font='10.5px Consolas,monospace';ctx.textAlign='center';ctx.textBaseline='top';
 const stepL=Math.max(1,Math.ceil(nB*26/(w-padL-padR)));
 for(let i=0;i<nB;i++)if(i===0||i===nB-1||i+1===index||i%stepL===0){
  ctx.fillStyle=(i+1===index)?sea:'#91a4c0';
  ctx.fillText('L'+(i+1),padL+(i+.5)*slot,h-padB+5);
 }
 const sumA=aVals.reduce((s,v)=>s+v,0),sumM=mVals.reduce((s,v)=>s+v,0);
 const geom=d.representationStats?.[index]||d.representationStats?.[d.representationStats.length-1];
 const geomNote=geom?` · state↔final cosine ${fmt(geom.cosineToFinal,3)} · norm ratio ${fmt(geom.normRatioToFinal,2)}`:'';
 $('pathNote').textContent=(c.kind==='progen')?'Parallel branches evaluated separately. The nonlinear readout means their changes need not sum to the block change.':`Sequential readout for ${d.vocab[focus]} · Attention ${signed(sumA,2)} · MLP ${signed(sumM,2)} · Shifts depend on branch order${geomNote}.`;
 const at=e=>clamp(Math.floor((e.offsetX-padL)/slot),0,nB-1);
 el.onpointermove=e=>{const i=at(e);tip(e,`Layer ${i+1} · ${d.vocab[focus]}\nAttention Δlogit: ${signed(aVals[i],3)}\nMLP Δlogit: ${signed(mVals[i],3)}\nNet block Δlogit: ${signed(d.logits[i+1][focus]-d.logits[i][focus],3)}`)};
 el.onpointerleave=noTip;
 el.onclick=e=>{pause();noTip();setLayer(at(e)+1)};
}
function drawLens(d,focus,support){
 const a=d.logits.map(row=>softmax(row,support,temp)[focus]),b=d.ablated?.map(row=>softmax(row,support,temp)[focus]);
 const el=$('trajectory'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el),n=a.length,cap=Math.max(...a,...(b||[]),.00001)*1.07;
 const X=i=>54+i*(w-81)/(n-1),Y=t=>h-22-(h-33)*t/cap;
 ctx.textAlign='right';ctx.font='11px Consolas, monospace';
 for(let k=0;k<3;k++){
  const z=cap*k/2;ctx.strokeStyle='#253448';ctx.beginPath();ctx.moveTo(51,Y(z));ctx.lineTo(w-16,Y(z));ctx.stroke();
  ctx.fillStyle='#92a5bd';ctx.fillText(percent(z,cap>.1?1:2),47,Y(z)+4);
 }
 ctx.fillStyle='#9babc5';ctx.textAlign='center';
 for(let k=0;k<n;k++)if(k===0||k===n-1||k%Math.max(1,Math.ceil(n*28/w))===0)ctx.fillText(!k?'Emb':k===n-1?'Final':k,X(k),h-4);
 ctx.strokeStyle='#c2d4eb80';ctx.setLineDash([3,3]);ctx.beginPath();ctx.moveTo(X(index),3);ctx.lineTo(X(index),h-22);ctx.stroke();ctx.setLineDash([]);
 for(const [z,color] of [[a,sea],[b,pink]]){
  if(!z)continue;
  ctx.strokeStyle=ctx.fillStyle=color;ctx.beginPath();ctx.lineWidth=1.85;
  z.forEach((v,k)=>ctx.lineTo(X(k),Y(v)));ctx.stroke();
  z.forEach((v,k)=>{ctx.beginPath();ctx.arc(X(k),Y(v),k===index?4.6:2.6,0,Math.PI*2);ctx.fill()});
 }
 const read=i=>m.layers[i].title+' · '+d.vocab[focus]+'  '+percent(a[i],3)+(b?' → '+percent(b[i],3):'')+(i===n-1?' · Model output':' · Logit lens');
 const coord=e=>clamp(round((e.offsetX-54)/(w-81)*(n-1)),0,n-1);
 $('pathNote').textContent=read(index)+'   ·   Click any layer, or switch to Depth heatmap / Branch Δ.';
 el.onpointermove=e=>tip(e,read(coord(e)));el.onpointerleave=noTip;
 el.onclick=e=>{pause();noTip();setLayer(coord(e))};
}
function drawLensHeatmap(d,topTokens,support){
 const el=$('trajectory'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el),nL=d.logits.length,nT=topTokens.length;
 const probsByLayer=d.logits.map(row=>softmax(row,support,temp));
 const padL=36,padR=10,padT=6,padB=20;
 const cw=(w-padL-padR)/nL,ch=(h-padT-padB)/nT;
 const pal=[[12,20,38],[37,97,156],[72,216,196],[255,222,132]];
 const colAt=v=>{const y=clamp(v,0,.9999)*(pal.length-1),k=Math.floor(y),t=y-k;return `rgb(${round(pal[k][0]*(1-t)+pal[k+1][0]*t)},${round(pal[k][1]*(1-t)+pal[k+1][1]*t)},${round(pal[k][2]*(1-t)+pal[k+1][2]*t)})`};
 ctx.font='600 10.5px Consolas,monospace';ctx.textAlign='right';ctx.textBaseline='middle';
 for(let ti=0;ti<nT;ti++){
  const tokId=topTokens[ti],tokStr=d.vocab[tokId];
  ctx.fillStyle=tokStr===d.observed?gold:(BIO[tokStr]?.col||'#cbd8ee');
  ctx.fillText(tokStr,padL-6,padT+(ti+.5)*ch);
  for(let li=0;li<nL;li++){
   const pv=probsByLayer[li][tokId];
   ctx.fillStyle=colAt(Math.sqrt(pv));
   ctx.fillRect(padL+li*cw,padT+ti*ch,Math.max(1,cw-1),Math.max(1,ch-1));
  }
 }
 ctx.strokeStyle='#ffffffcc';ctx.lineWidth=1.4;ctx.strokeRect(padL+index*cw,padT,cw-1,h-padT-padB);
 ctx.fillStyle='#91a4c0';ctx.textAlign='center';ctx.textBaseline='top';
 for(let li=0;li<nL;li++)if(li===0||li===nL-1||li%Math.max(1,Math.ceil(nL*30/(w-padL-padR)))===0)ctx.fillText(!li?'Emb':li===nL-1?'Fin':li,padL+(li+.5)*cw,h-padB+4);
 $('pathNote').textContent='Logit lens probability emergence across top 10 tokens (sqrt color scale). Click any cell to focus token & layer.';
 const at=e=>[clamp(Math.floor((e.offsetX-padL)/cw),0,nL-1),clamp(Math.floor((e.offsetY-padT)/ch),0,nT-1)];
 el.onpointermove=e=>{const [li,ti]=at(e),tid=topTokens[ti];tip(e,m.layers[li].title+' · '+d.vocab[tid]+'   '+percent(probsByLayer[li][tid],3))};
 el.onpointerleave=noTip;
 el.onclick=e=>{pause();noTip();const [li,ti]=at(e);scoreToken=d.vocab[topTokens[ti]];setLayer(li)};
}

// Deep Mutational Scan (DMS) Sub-view
function renderDmsPane(){
 $('dmsEmpty').hidden=!!dmsData;
 $('dmsBody').hidden=!dmsData;
 $('saveDms').hidden=!dmsData;
 if(!dmsData){
  $('dmsStatus').textContent=dmsRunning?'Running batched inference across '+nres()+' sites…':'';
  $('runDmsBtn').disabled=dmsRunning||st.busy;
  $('bodyPanel').innerHTML=block(`<b>Site likelihoods at T = 1</b><p class="footnote">Evaluates all 20 canonical amino acids at every position of ${nres()} residues using ${c.name}. LLR compares natural log probabilities with the observed residue. Information is log₂(20) minus entropy in bits. Sequence scores condition on the 20 standard amino acids.</p><button id="runDmsSide" class="primary">Run site scan</button>`);
  $('runDmsSide').disabled=dmsRunning||st.busy;
  $('runDmsSide').onclick=triggerDMS;
  return;
 }
 drawDMS();
}
async function triggerDMS(){
 if(dmsRunning||st.busy||!m?.vocab)return;
 const requested=gen;dmsRunning=true;$('runDmsBtn').disabled=true;
 $('dmsStatus').textContent='Running live '+(isCausal(c)?'causal':'batched masked')+' scan across '+nres()+' positions…';
 if($('runDmsSide'))$('runDmsSide').disabled=true;
 try{
  scanMode=$('scanMode')?.value||(isCausal(c)?'fast_prefix':'masked_marginal');
  const resScan=await post('scan',{generation:gen,scanMode});
  if(gen===requested&&resScan.seq===m.seq){dmsData=resScan;toast('Site scan complete in '+fmt(resScan.elapsed,2)+' s')}
 }catch(e){$('dmsStatus').textContent=e.message;toast(e.message)}
 finally{if(gen===requested){dmsRunning=false;if(view==='predict'&&pView==='dms')renderDmsPane()}}
}
$('runDmsBtn').onclick=triggerDMS;
$('saveDms').onclick=()=>{
 if(!dmsData)return;
 const hdr=['checkpoint','sha256','direction','context','temperature','position','observed','p_observed_20aa','information_bits','mean_llr_nats',...Array.from(dmsData.aa)].join(',');
 const rows=dmsData.llr.map((row,i)=>[m.key,c.sha256[c.weights],m.direction,dmsData.mode,1,i+1,m.seq[i],dmsData.wtProb[i],dmsData.conservation[i],dmsData.meanLlr[i],...row].join(','));
 saveLocal('site-log-ratios.csv',hdr+'\n'+rows.join('\n')+'\n','text/csv');
};
function inspectScanPosition(i,aa){
 if(isCausal(c)&&i===0)return toast('Position 1 was scored from the start token. Choose position 2 or later for a residue-based prefix.');
 pause();noTip();r=i-Number(isCausal(c));scoreToken=aa;pView='site';task=isCausal(c)?'after':'mask';
 omit='none';genProposal=null;playback();initProbe();
}
function drawDMS(){
 if(!dmsData||view!=='predict'||pView!=='dms')return;
 const d=dmsData,n=nres(),aas=Array.from(d.aa);
 $('dmsTitle').textContent=`Site log ratios (20 × ${n}) · ${d.scoreDefinition|| (d.mode==='causal'?'Causal LLR':'Masked marginal LLR')}`;
 $('dmsSummaryText').textContent=`20-aa conditional PPPL: ${fmt(d.aaPppl??d.pppl,2)}${d.fullPppl!=null?' · full-vocabulary PPPL: '+fmt(d.fullPppl,2):''} · computed in ${fmt(d.elapsed,2)} s`;
 const el=$('dmsGrid'),w=el.clientWidth,h=el.clientHeight;
 if(w&&h){
  const ctx=canvasSize(el),padL=24,padR=6,padT=6,padB=18;
  const cw=(w-padL-padR)/n,ch=(h-padT-padB)/20;
  const llrCol=v=>{
   if(v<0){const t=clamp(-v/6,0,1);return t<.5?mix('#141d2e','#5a2759',t*2):mix('#5a2759','#d94a82',(t-.5)*2)}
   const t=clamp(v/2,0,1);return mix('#141d2e','#62f0d5',t);
  };
  ctx.font='600 10px Consolas,monospace';ctx.textAlign='right';ctx.textBaseline='middle';
  for(let a=0;a<20;a++){
   ctx.fillStyle=BIO[aas[a]]?.col||'#b8c7e0';ctx.fillText(aas[a],padL-5,padT+(a+.5)*ch);
   for(let i=0;i<n;i++){
    const v=d.llr[i][a];
    ctx.fillStyle=llrCol(v);
    ctx.fillRect(padL+i*cw,padT+a*ch,Math.max(1,cw-.5),Math.max(1,ch-.5));
    if(m.seq[i]===aas[a]){
     ctx.fillStyle=gold;ctx.fillRect(padL+i*cw+cw*.25,padT+a*ch+ch*.25,Math.max(1.8,cw*.5),Math.max(1.8,ch*.5));
    }
   }
  }
  ctx.strokeStyle='#ffffffcc';ctx.lineWidth=1.3;ctx.strokeRect(padL+r*cw,padT,cw,h-padT-padB);
  ctx.fillStyle='#8ea1bd';ctx.textAlign='center';ctx.textBaseline='top';
  const stepL=Math.max(1,Math.ceil(n*26/(w-padL-padR)));
  for(let i=0;i<n;i++)if(i===r||i%stepL===0)ctx.fillText(i+1,padL+(i+.5)*cw,h-padB+4);
  const at=e=>[clamp(Math.floor((e.offsetX-padL)/cw),0,n-1),clamp(Math.floor((e.offsetY-padT)/ch),0,19)];
  el.onpointermove=e=>{
   const [i,a]=at(e),v=d.llr[i][a];
   $('dmsReadout').textContent=`${m.seq[i]}${i+1}→${aas[a]}  LLR ${signed(v,3)}  ·  Information ${fmt(d.conservation[i],2)} bits`;
   tip(e,`${m.seq[i]}${i+1} → ${aas[a]} (${AA[aas[a]]})\nLLR: ${signed(v,3)}\nObserved p: ${percent(d.wtProb[i],2)} · Information: ${fmt(d.conservation[i],2)} bits`);
  };
  el.onpointerleave=noTip;
  el.onclick=e=>{const [i,a]=at(e);inspectScanPosition(i,aas[a])};
 }
 const pe=$('dmsProfile'),pw=pe.clientWidth,ph=pe.clientHeight;
 if(pw&&ph){
  const ctx=canvasSize(pe),padL=24,padR=6,padT=8,padB=18;
  const cw=(pw-padL-padR)/n,maxC=Math.log2(20);
  ctx.font='10px Consolas,monospace';ctx.textAlign='center';
  for(let i=0;i<n;i++){
   const cBits=d.conservation[i],bh=(ph-padT-padB)*(cBits/maxC);
   const col=i===r?gold:d.meanLlr[i]<-3?rose:d.meanLlr[i]<-1.5?lilac:sea;
   ctx.fillStyle=col;ctx.fillRect(padL+i*cw+cw*.1,ph-padB-bh,Math.max(1.2,cw*.8),bh);
   if(n*22<pw||i===r||i%Math.ceil(n*38/pw)===0){ctx.fillStyle=i===r?gold:'#8fa3c0';ctx.fillText(res(i),padL+(i+.5)*cw,ph-4)}
  }
  const atP=e=>clamp(Math.floor((e.offsetX-padL)/cw),0,n-1);
  pe.onpointermove=e=>{const i=atP(e);tip(e,res(i)+' · Information '+fmt(d.conservation[i],2)+' bits\nMean mutant LLR: '+signed(d.meanLlr[i],2)+' · Observed p: '+percent(d.wtProb[i],2))};
  pe.onpointerleave=noTip;pe.onclick=e=>{pause();selectResidue(atP(e))};
 }
 const constrained=range(n).sort((a,b)=>d.meanLlr[a]-d.meanLlr[b]).slice(0,4);
 const bestMuts=[];
 for(let i=0;i<n;i++)for(let a=0;a<20;a++)if(aas[a]!==m.seq[i])bestMuts.push({i,aa:aas[a],v:d.llr[i][a]});
 bestMuts.sort((a,b)=>b.v-a.v);
 $('bodyPanel').innerHTML=
  block(`<div class="line"><div class="hero">${res(r)}<small>${AA[m.seq[r]]}</small></div><code>${isCausal(c)?"PPL":"PPPL"} ${fmt(d.pppl,2)}</code></div>${bioBadge(m.seq[r])}
  ${pairBox('Information',fmt(d.conservation[r],2)+' bits','Mean mut LLR',signed(d.meanLlr[r],2))}`)+
  block(`<b>Lowest mean log ratios</b><div class="ranks">${constrained.map(i=>`<button class="rank" data-r="${i}"><span>${res(i)}</span><b><i style="background:${rose};width:${clamp(-d.meanLlr[i]/6,0.08,1)*100}%"></i></b><span>${signed(d.meanLlr[i],2)}</span></button>`).join('')}</div><small>Lower values mean the model favors the observed residue over alternatives on average. Fitness requires independent evidence.</small>`)+
  block(`<b>Highest-scoring substitutions</b><div class="ranks">${bestMuts.slice(0,4).map(x=>`<button class="rank" data-mut="${x.i},${x.aa}"><span>${m.seq[x.i]}${x.i+1}${x.aa}</span><b><i style="background:${x.v>0?mint:blue};width:${clamp((x.v+4)/6,0.1,1)*100}%"></i></b><span>${signed(x.v,2)}</span></button>`).join('')}</div><small>Click any substitution to inspect its readout by depth in Site readout.</small>`);
 $('bodyPanel').querySelectorAll('[data-r]').forEach(b=>b.onclick=()=>{pause();selectResidue(+b.dataset.r)});
 $('bodyPanel').querySelectorAll('[data-mut]').forEach(b=>b.onclick=()=>{const [si,aa]=b.dataset.mut.split(',');inspectScanPosition(+si,aa)});
}

// =========================================================================
// MLP ACTIVATION INSPECTOR
// =========================================================================
function chooseUnit(v){
 if(!mlpValues||view!=='mlp')return;
 unitId=clamp(round(v),0,layer().mlp.width-1);unitLocked=true;showMLP();
}
$('unitPick').onchange=e=>chooseUnit(+e.target.value-1);
$('strongUnit').onclick=()=>{unitLocked=false;showMLP()};
function showMLP(){
 $('unitGradient').style.background='';
 const l=layer(),d=l.mlp.width,vals=mlpValues.subarray(r*d,r*d+d),n=nres();
 if(!unitLocked||unitId>=d)unitId=pickMax(vals);
 $('unitPick').value=unitId+1;
 const order=range(d).sort((a,b)=>Math.abs(vals[b])-Math.abs(vals[a])),v=vals[unitId];
 const profile=range(n).map(k=>mlpValues[k*d+unitId]),avg=mean(profile),sd=Math.sqrt(mean(profile.map(x=>(x-avg)**2)));
 const panel=$('bodyPanel'),peak=order[0];
 panel.innerHTML=block(`<div class="line"><span class="label">${res(r)} · ${l.title}</span><small>${l.mlp.activation}</small></div>
 <div class="hero">#${unitId+1}<small>${signed(v,5)}</small></div>${bioBadge(m.seq[r])}`+
 pairBox('Vector L2',fmt(l.mlp.l2[r],2),'Positive values',percent(vals.reduce((s,x)=>s+Number(x>0),0)/d))+
 pairBox('Channel mean',fmt(avg,4),'SD over residues',fmt(sd,4))+
 `<small>Peak magnitude for this channel occurs at ${res(pickMax(profile))}. ${unitLocked?'Channel stays fixed while you move.':'Peak mode follows each selected residue.'}</small>`+
 (m.vocab?'<button id="testUnit" class="primary">Steer this channel in Predict ↗</button>':''))+
 block(`<b>Largest |activation| at ${res(r)}</b><div class="ranks">${order.slice(0,5).map(i=>`<button class="rank" data-unit="${i}"><span>#${i+1}</span><b><i style="width:${100*Math.abs(vals[i])/Math.max(1.e-10,Math.abs(vals[peak]))}%;background:${vals[i]<0?lilac:sea}"></i></b><span>${signed(vals[i],4)}</span></button>`).join('')}</div>
 <a class="button" download="mlp-${index}.npy" href="${route()+index}/mlp.npy">Save layer · NumPy</a><small>Original sequence. Magnitude alone cannot establish importance.</small>`) + (l.mlp.bioCorr?.length?block(`<b>Channel correlations</b><div class="ranks">${l.mlp.bioCorr.map(row=>{const [lbl,ch,rv,null95,pv,,qv]=row;const sig=qv==null?Math.abs(rv)>=Number(null95||1):qv<=0.05;return `<button class="rank bioCorrRow" data-unit="${ch}" title="Click to lock MLP channel #${ch+1}"><span>${lbl}</span><b><i style="width:${clamp(Math.abs(rv),0.08,1)*100}%;background:${sig?(rv>=0?mint:lilac):'#64748b'}"></i></b><span>#${ch+1} (${signed(rv,2)}) · null95 ${fmt(null95,2)} · p=${fmt(pv,3)} · BH q=${qv==null?'—':fmt(qv,3)}</span></button>`}).join('')}</div><small>Maximum |Pearson r| across channels in this sequence. The circular-shift null re-selects the maximum channel 1,000 times and BH q-values adjust across all MLP layers and tracks. Gray rows do not clear that sequence-level null threshold. This remains exploratory and does not establish a biological neuron.</small>`):'');
 panel.insertAdjacentHTML('beforeend',channelReference(l));
 if($('shiftCheck'))$('shiftCheck').onclick=shiftCheck;
 panel.querySelectorAll('[data-unit]').forEach(b=>b.onclick=()=>chooseUnit(+b.dataset.unit));
 if($('testUnit'))$('testUnit').onclick=()=>{omit='unit';alpha=0;blockId=index;unitLocked=true;pView='site';task=isCausal(c)?'after':'mask';scoreToken=null;setView('predict')};
 $('profileTitle').textContent='Channel '+(unitId+1)+' across residues';
 $('unitStatus').textContent=res(r)+'   '+signed(v,5);
 $('unitFoot').textContent=`${num(d)} values before the output projection. Mint is positive and violet is negative. Colors clip at the 99th percentile of |activation|. Click a cell to lock its channel.`;
 const lim=Math.max(1.e-10,Math.abs(vals[order[Math.floor(d*.01)]])||Math.abs(vals[peak]));
 $('negClip').textContent=fmt(-lim,4);$('posClip').textContent='+'+fmt(lim,4);
 const el=$('unitGrid'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el),nx=Math.ceil(Math.sqrt(d*w/h)),ny=Math.ceil(d/nx),cw=w/nx,ch=h/ny;
 for(let k=0;k<d;k++){
  const z=vals[k];ctx.fillStyle=z<0?lilac:sea;ctx.globalAlpha=.07+.93*clamp(Math.abs(z)/lim,0,1);
  ctx.fillRect(k%nx*cw,Math.floor(k/nx)*ch,Math.max(1,cw-.95),Math.max(1,ch-.95));
 }
 ctx.globalAlpha=1;ctx.strokeStyle=gold;ctx.lineWidth=2;ctx.strokeRect(unitId%nx*cw-1,Math.floor(unitId/nx)*ch-1,cw+1,ch+1);
 const id=e=>Math.floor(e.offsetX/cw)+nx*Math.floor(e.offsetY/ch);
 el.onpointermove=e=>{let k=id(e);if(k>=d)return noTip();tip(e,res(r)+' · channel '+(k+1)+'\n'+signed(vals[k],7))};
 el.onpointerleave=noTip;el.onclick=e=>{noTip();if(id(e)<d)chooseUnit(id(e))};
 const a=$('profile'),pw=a.clientWidth,ph=a.clientHeight,g=canvasSize(a);
 const max=Math.max(1.e-10,...profile.map(Math.abs)),step=pw/n,base=(ph-18)/2;
 g.fillStyle='#445068';g.fillRect(0,base,pw,1);g.font='11px monospace';g.textAlign='center';
 profile.forEach((v,i)=>{
  g.fillStyle=i===r?gold:v<0?lilac:sea;
  g.fillRect(i*step+Math.max(0,step*.08),base,Math.max(1,step*.84),-v/max*(base-2));
  if(n*25<pw||i===r||i%Math.ceil(n*44/pw)===0&&Math.abs(i-r)*step>32)g.fillText(res(i),step*(i+.5),ph-1)
 });
 const hit=e=>clamp(Math.floor(e.offsetX/step),0,n-1);
 a.onpointermove=e=>tip(e,res(hit(e))+'   '+signed(profile[hit(e)],6));a.onpointerleave=noTip;
 a.onclick=e=>{pause();unitLocked=true;selectResidue(hit(e))};
}


function showMoE(){
 const l=layer(),info=l.moe,E=info.experts,n=nres(),vals=moeValues;
 if(!vals||!info)return;
 expertId=clamp(expertId,0,E-1);
 const role=info.expertRoles[expertId]||['General',1,0,null];
 const rowR=range(E).map(e=>vals[r*E+e]);
 const sortedE=range(E).sort((a,b)=>rowR[b]-rowR[a]);
 const topLoad=Math.max(...info.load,0.01);
 $('negClip').textContent='0%';$('posClip').textContent='100% weight · √ scale';
 $('unitGradient').style.background='linear-gradient(90deg,#0b1324,#2b6fb3,#4adcc4,#ffe390)';
 $('profileTitle').textContent=`Expert #${expertId+1} (${role[0]}) probability across sequence`;
 $('unitStatus').textContent=`${res(r)} → ${percent(rowR[expertId],1)}`;
 $('unitFoot').textContent=`Renormalized routing weights across ${E} experts (top-${c.expertsPerTok||2} active per residue). Click any cell to pick residue & expert.`;
 // Draw E x n routing heatmap on unitGrid
 const el=$('unitGrid'),w=el.clientWidth,h=el.clientHeight;
 if(w&&h){
  const ctx=canvasSize(el),padL=64,padR=8,padT=8,padB=18;
  const cw=(w-padL-padR)/n,ch=(h-padT-padB)/E;
  const pal=[[11,19,36],[43,111,179],[74,220,196],[255,227,144]];
  const colAt=v=>{const y=clamp(v,0,.9999)*(pal.length-1),k=Math.floor(y),t=y-k;return `rgb(${round(pal[k][0]*(1-t)+pal[k+1][0]*t)},${round(pal[k][1]*(1-t)+pal[k+1][1]*t)},${round(pal[k][2]*(1-t)+pal[k+1][2]*t)})`};
  ctx.font='600 10.5px Consolas,monospace';ctx.textAlign='right';ctx.textBaseline='middle';
  for(let e=0;e<E;e++){
   ctx.fillStyle=e===expertId?gold:'#b8c8e2';
   ctx.fillText('Exp '+(e+1),padL-6,padT+(e+.5)*ch);
   for(let i=0;i<n;i++){
    const v=vals[i*E+e];
    ctx.fillStyle=colAt(Math.sqrt(v));
    ctx.fillRect(padL+i*cw,padT+e*ch,Math.max(1,cw-.5),Math.max(1,ch-1));
   }
  }
  ctx.strokeStyle=sea;ctx.lineWidth=1.5;ctx.strokeRect(padL+r*cw,padT,cw,h-padT-padB);
  ctx.strokeStyle=gold;ctx.lineWidth=1.5;ctx.strokeRect(padL,padT+expertId*ch,w-padL-padR,ch);
  ctx.fillStyle='#8ea1bd';ctx.textAlign='center';ctx.textBaseline='top';
  const stepL=Math.max(1,Math.ceil(n*28/(w-padL-padR)));
  for(let i=0;i<n;i++)if(i===r||i%stepL===0)ctx.fillText(i+1,padL+(i+.5)*cw,h-padB+4);
  const at=ev=>[clamp(Math.floor((ev.offsetX-padL)/cw),0,n-1),clamp(Math.floor((ev.offsetY-padT)/ch),0,E-1)];
  el.onpointermove=ev=>{const [i,e]=at(ev);const rr=info.expertRoles[e]||['General',1,0,null];tip(ev,`${res(i)} (${BIO[m.seq[i]].cls}) · Expert #${e+1} (${rr[0]})\\nRouter probability: ${percent(vals[i*E+e],2)}\\nRole support: ${rr[2]} residues${rr[3]==null?'':' · permutation p='+fmt(rr[3],3)}`)};
  el.onpointerleave=noTip;
  el.onclick=ev=>{const [i,e]=at(ev);expertId=e;pause();selectResidue(i)};
 }
 // Draw selected expert probability profile across sequence on profile canvas
 const a=$('profile'),pw=a.clientWidth,ph=a.clientHeight;
 if(pw&&ph){
  const g=canvasSize(a),step=pw/n,prof=range(n).map(i=>vals[i*E+expertId]),maxP=Math.max(0.1,...prof);
  g.font='10.5px monospace';g.textAlign='center';
  prof.forEach((v,i)=>{
   const bh=(ph-20)*(v/maxP);
   g.fillStyle=i===r?gold:(BIO[m.seq[i]]?.col||sea);
   g.fillRect(i*step+step*.08,ph-18-bh,Math.max(1.2,step*.84),bh);
   if(n*25<pw||i===r||i%Math.ceil(n*44/pw)===0)g.fillText(res(i),step*(i+.5),ph-3);
  });
  const hit=ev=>clamp(Math.floor(ev.offsetX/step),0,n-1);
  a.onpointermove=ev=>{const i=hit(ev);tip(ev,`${res(i)} (${BIO[m.seq[i]].cls}) · Expert #${expertId+1}: ${percent(prof[i],2)}`)};
  a.onpointerleave=noTip;a.onclick=ev=>{pause();selectResidue(hit(ev))};
 }
 // Inspector panel with Expert load, Biochemical affinity & 1-click Steer Expert in Predict!
 const bioAffRows=info.bioClasses.map((cname,ci)=>({cname,v:info.bioMatrix[ci][expertId]})).sort((a,b)=>b.v-a.v);
 const maxAff=Math.max(0.05,...bioAffRows.map(x=>x.v));
 const panel=$('bodyPanel');
 panel.innerHTML=block(`<div class="line"><span class="label">${res(r)} · ${l.title}</span><small>Sparse MoE</small></div>
  <div class="hero">Expert #${expertId+1}<small>${percent(rowR[expertId],1)} · ${role[2]}-residue role support${role[3]==null?'': ' · p='+fmt(role[3],3)}</small></div>${bioBadge(m.seq[r])}
  ${pairBox('Layer load',percent(info.load[expertId],1),'Class ratio',role[0]+' ('+role[1]+'×)')}
  <button id="steerExpBtn" class="primary">Steer Expert #${expertId+1} in Predict ↗</button>`)+
  block(`<b>Active experts at ${res(r)}</b><div class="ranks">${sortedE.filter(e=>rowR[e]>0).map(e=>`<button class="rank" data-exp="${e}"><span>Exp #${e+1}</span><b><i style="width:${100*rowR[e]/Math.max(0.01,rowR[sortedE[0]])}%;background:${e===expertId?gold:sea}"></i></b><span>${percent(rowR[e],1)}</span></button>`).join('')}</div><small>Top-${c.expertsPerTok||2} experts execute at this residue. Click any expert to inspect.</small>`)+
  block(`<b>Expert #${expertId+1} mean weight by residue class</b><div class="ranks">${bioAffRows.map(x=>`<div class="rank" style="cursor:default"><span>${x.cname.slice(0,8)}</span><b><i style="width:${100*x.v/maxAff}%;background:${mint}"></i></b><span>${percent(x.v,1)}</span></div>`).join('')}</div><a class="button" download="router-${index}.npy" href="${route()+index}/router.npy">Save router · NumPy</a>`);
 panel.querySelectorAll('[data-exp]').forEach(b=>b.onclick=()=>{expertId=+b.dataset.exp;showMoE()});
 $('steerExpBtn').onclick=()=>{omit='expert';alpha=0;blockId=index;pView='site';task='after';scoreToken=null;setView('predict')};
}

// =========================================================================
// CONTACTS (ImageData Matrix + Top Structural Heads + Damped 3D PDB)
// =========================================================================
async function loadContacts(){
 const id=++sampleSerial, ref=m.ref;
 $('molArea').hidden=!ref;$('comparison').classList.toggle('noMol',!ref);$('savePairs').disabled=true;
 if(pairData){showContacts();return}
 $('bodyPanel').innerHTML=block('Reading pairwise measurements…');$('pairReadout').textContent='';
 try{
  const [scores,freq,med,refs]=await Promise.all([m.contact?arr('contact'):null,ref?arr('frequency'):null,ref?arr('median'):null,ref&&ref.count>1?json('reference.json'):null]);
  if(id!==sampleSerial||view!=='contacts')return;
  pairData={scores,freq,med,models:refs?.[m.seq]?.models};
  $('conformer').replaceChildren(...range(ref?.count||0).map(k=>option(k,ref.pdb+' · '+(ref.count===1?'Chain A':'Model '+(k+1)+' / '+ref.count))));
  $('conformer').value=confIndex;
  showContacts()
 }catch(e){if(id===sampleSerial)$('bodyPanel').innerHTML=block(esc(e.message))}
}
$('sep').onchange=()=>{selectedPair=null;showContacts()};
$('conformer').onchange=e=>{confIndex=+e.target.value;startMolAnim()};
$('reorient').onclick=()=>{refYawT=-.48;refPitchT=.23;startMolAnim()};
const pairName=(i,j)=>res(i)+' · '+res(j);
function pickPair(i,k){
 pause();noTip();r=i;j=k;selectedPair=[r,j];playback();showContacts()
}
function showContacts(){
 if(!pairData||view!=='contacts')return;
 const {scores,freq,med}=pairData,n=nres(),gap=+$('sep').value;
 const all=[];
 for(let a=0;a<n;a++)for(let b=a+gap;b<n;b++)all.push({a,b,k:a*n+b});
 const by=scores||freq;
 all.sort((u,v)=>by[v.k]-by[u.k]||u.k-v.k);pairOrder=all;
 const k=Math.min(all.length,Math.max(1,Math.floor(n/5))),top=all.slice(0,k);
 const good=ls=>ls.reduce((s,row)=>s+Number(freq[row.k]>=.5),0);
 if(!selectedPair||selectedPair[0]!==r||Math.abs(r-selectedPair[1])<gap){
  const best=all.find(p=>p.a===r||p.b===r);
  selectedPair=best?[r,best.a===r?best.b:best.a]:null;
 }
 j=selectedPair?.[1]??r;
 $('savePairs').disabled=!all.length;
 $('pairTitle').textContent=scores&&freq?'Model vs. experiment':scores?'ESM contact scores':'Experimental contact frequency';
 $('pairLegend').innerHTML=`<span>${scores?dotText(gold,freq?'Upper · ESM score':'ESM contact score'):''}${freq?dotText(sea,scores?'Lower · PDB fraction':'PDB fraction'):''}</span><small>Brighter = larger · 0 to 1</small>`;
 $('pairExplain').textContent=(freq?'PDB '+m.ref.pdb+' chain A · Cβ separation below 8 Å (Cα for Gly). '+(m.ref.count>1?'Fraction over all '+m.ref.count+' models. ':'')+'Drag the Cα backbone to rotate. The dashed line links the selected residues. ':'No experimental match. Only learned scores are available. ')+(scores?'ESM combines all heads across layers.':'Open Matrices → APC contact attention to inspect raw-attention contacts.');
 const d=r*n+j;
 const title=selectedPair?`<div class="hero">${pairName(r,j)}<small>|i − j| = ${Math.abs(r-j)}</small></div>`:'<p>No eligible partner for '+res(r)+'. Select a different residue or decrease separation.</p>';
 const s=selectedPair?((scores?`<div class="line"><span>ESM score</span><code>${fmt(scores[d],4)}</code></div>`:'')+
  (freq?pairBox('Median distance',fmt(med[d],2)+' Å','PDB fraction',percent(freq[d])):'')):'';
 const evidence=(scores&&freq&&selectedPair)?`<div class="evidence">${m.ref.count===1?'The deposited structure '+(freq[d]?'meets':'falls outside')+' the 8 Å cutoff.':round(freq[d]*m.ref.count)+' of '+m.ref.count+' conformers meet the 8 Å cutoff.'}</div>`:'';
 const summary=contactPanel(all,scores,freq,k,gap);
 const sh=gap===6&&m.structHeads?.length?block(`<b>Head ranking on this structure</b><div class="ranks">${m.structHeads.slice(0,5).map(row=>{const [li,hi,pr,au,kPairs,nPos,under]=row;return `<button class="rank pairRank" data-sh="${li},${hi}"><span>L${li} · H${hi+1}</span><b><i style="background:${under?'#64748b':mint};width:${clamp(pr,0.05,1)*100}%"></i></b><span>${percent(pr,0)} · ${fmt(au,2)} · ${kPairs}/${kPairs} pairs · n+${nPos}</span></button>`}).join('')}</div><small>APC precision@L/5 and AUROC at gap ≥6. The same structure is used for ranking and evaluation. Gray rows have fewer than 10 selected pairs and are underpowered. Treat this as descriptive evidence.</small>`):'';
 $('bodyPanel').innerHTML=block(title+s+evidence+(m.ref?`<span class="footnote teal">PDB ${m.ref.pdb} · ${m.ref.method}</span>`:''))+summary+sh+
 block(`<b>${all.length?'Highest '+(scores?'scores':'fractions'):'No eligible pairs'}</b><div class="ranks">${all.slice(0,4).map(({a,b,k})=>`<button class="rank pairRank" data-pair="${a},${b}"><span>${pairName(a,b)}</span><b><i style="background:${scores?gold:sea};width:${100*by[k]}%"></i></b><span>${fmt(by[k],3)} ${freq?(freq[k]>=.5?'✓':'–'):''}</span></button>`).join('')}</div><small>${all.length?num(all.length)+' pairs · |i − j| ≥ '+gap+(freq?' · ✓ PDB fraction ≥ 0.5':''):'Reduce the separation for a short chain.'}</small>`);
 $('bodyPanel').querySelectorAll('[data-pair]').forEach(b=>b.onclick=()=>pickPair(...b.dataset.pair.split(',').map(Number)));
 $('bodyPanel').querySelectorAll('[data-sh]').forEach(b=>b.onclick=()=>{
  const [li,hi]=b.dataset.sh.split(',').map(Number);
  index=li;attHead=hi;selectedMeasure='attention';delta=false;setView('matrix');
 });
 drawPairs();startMolAnim();
}
$('savePairs').onclick=()=>{
 const {scores,freq,med}=pairData;
 const rows=pairOrder.map(({a,b,k},t)=>[t+1,a+1,m.seq[a],b+1,m.seq[b],b-a,scores?.[k]??'',freq?.[k]??'',med?.[k]??'',m.ref?.pdb||'',m.ref?.count||'',m.key,c.rev,$('sep').value].join(','));
 saveLocal('pairs.csv','rank,i,aa_i,j,aa_j,separation,esm_contact_score,pdb_fraction_below_8A,median_distance_A,pdb,models,model_key,revision,min_separation\n'+rows.join('\n')+'\n','text/csv')
};
// Offscreen contact matrix renderer. Cache rasterized values while the pointer moves.
function drawPairs(){
 if(!pairData||view!=='contacts')return;
 const {scores,freq,med}=pairData,n=nres(),gap=+$('sep').value;
 const el=$('pairs'),area=$('pairArea'),s=Math.floor(Math.min(area.clientWidth,area.clientHeight));
 if(!s)return;el.style.width=el.style.height=s+'px';const g=canvasSize(el,s,s);
 const pad=24,size=s-pad-3,step=size/n,center=i=>pad+step*(i+.5);
 const raw=document.createElement('canvas');raw.width=raw.height=n;
 const rc=raw.getContext('2d'),im=rc.createImageData(n,n),buf=im.data;
 for(let i=0;i<n;i++){
  for(let k=0;k<n;k++){
   const off=(i*n+k)*4;
   if(Math.abs(i-k)<gap){
    if(i===k){buf[off]=53;buf[off+1]=65;buf[off+2]=89}
    else{buf[off]=19;buf[off+1]=30;buf[off+2]=45}
   }else{
    const useRef=freq&&(!scores||i>k),v=clamp((useRef?freq:scores)[i*n+k],0,1);
    if(useRef){
     buf[off]=round(16+(79-16)*v);buf[off+1]=round(38+(231-38)*v);buf[off+2]=round(56+(211-56)*v);
    }else{
     buf[off]=round(42+(255-42)*v);buf[off+1]=round(34+(196-34)*v);buf[off+2]=round(34+(120-34)*v);
    }
   }
   buf[off+3]=255;
  }
 }
 rc.putImageData(im,0,0);
 g.fillStyle='#0a111c';g.fillRect(0,0,s,s);
 g.imageSmoothingEnabled=false;g.drawImage(raw,pad,pad,size,size);
 g.font='10px Consolas, monospace';g.textAlign='center';
 const tickStep=Math.max(1,Math.ceil(26/step));
 for(let i=0;i<n;i++){
  if(i===r||i===j||i%tickStep===0&&Math.min(Math.abs(i-r),Math.abs(i-j))*step>20){
   g.fillStyle=i===r||i===j?'#fcfff6':'#9baec8';g.fillText(i+1,center(i),15);g.fillText(i+1,11,center(i)+3);
  }
 }
 if(selectedPair){
  g.strokeStyle='#fff';g.lineWidth=1.5;
  const boxSz=Math.max(4,step+1);
  for(const [a,b] of [[r,j],[j,r]])g.strokeRect(center(a)-boxSz/2,center(b)-boxSz/2,boxSz,boxSz);
 }
 function read(i,k){
  const z=i*n+k;
  $('pairReadout').textContent=pairName(i,k)+(Math.abs(i-k)<gap?'  ·  Excluded by separation':(scores?'  ·  ESM '+fmt(scores[z],3):'')+(freq?'  ·  PDB '+percent(freq[z])+'  ·  '+(med[z]>90?'unresolved':fmt(med[z],2)+' Å median'):''));
 }
 const restore=()=>{if(selectedPair)read(r,j);else $('pairReadout').textContent='Select an eligible pair in the matrix.'};
 const at=e=>[e.offsetY,e.offsetX].map(a=>clamp(Math.floor((a-pad)/step),0,n-1));
 el.onpointermove=e=>read(...at(e));el.onpointerleave=restore;restore();
 el.onclick=e=>{const [a,b]=at(e);if(Math.abs(a-b)>=gap)pickPair(a,b);else toast('Excluded by the current sequence separation.')};
}
let moleculeFrame=0;
function startMolAnim(){if(!moleculeFrame&&view==='contacts'&&m?.ref)moleculeFrame=requestAnimationFrame(stepMolAnim)}
function stepMolAnim(){
 moleculeFrame=0;
 if(!m?.ref||view!=='contacts'||!pairData)return;
 const dy=refYawT-refYaw,dp=refPitchT-refPitch;
 let movingMol=false;
 if(Math.abs(dy)>1e-4||Math.abs(dp)>1e-4){refYaw+=dy*.24;refPitch+=dp*.24;movingMol=true}
 else{refYaw=refYawT;refPitch=refPitchT}
 drawMolecule();
 if(movingMol)moleculeFrame=requestAnimationFrame(stepMolAnim);
}
function drawMolecule(){
 if(!m?.ref||view!=='contacts'||!pairData)return;
 const el=$('molecule'),w=el.clientWidth,h=el.clientHeight;if(!w||!h)return;
 const ctx=canvasSize(el),coords=pairData.models?.[confIndex]?.map(p=>p.slice(0,3).map(a=>a/1000))||m.ref.ca;
 const mid=[0,1,2].map(k=>mean(coords.map(p=>p[k]))),v=coords.map(p=>p.map((a,i)=>a-mid[i]));
 const R=Math.max(...v.map(p=>Math.hypot(...p))),scale=.42*Math.min(w,h-26)/Math.max(R,1);
 const cy=Math.cos(refYaw),sy=Math.sin(refYaw),ct=Math.cos(refPitch),st=Math.sin(refPitch);
 const pts=v.map(([x,y,z],i)=>{
  const t=x*sy+z*cy,Z=t*ct-y*st;
  return {x:w*.5+scale*(x*cy-z*sy),y:h*.5+16+scale*(y*ct+t*st),z:Z,i,col:i===r?gold:i===j&&selectedPair?sea:mix('#739ee9','#bc94e8',i/(v.length-1))};
 });
 const R0=clamp(scale*.34,1.8,6.5);
 const paint=[];
 for(let k=0;k<pts.length;k++){
  const a=pts[k];paint.push({atom:a,z:a.z+.15});
  if(k){let b=pts[k-1];paint.push({a,b,z:(a.z+b.z)/2})}
 }
 ctx.lineCap='round';
 for(const item of paint.sort((a,b)=>a.z-b.z)){
  ctx.globalAlpha=.78+.22*item.z/R;
  if(item.atom){
   const {x,y,col,i}=item.atom,d=R0*(i===r||i===j&&selectedPair?1.7:1);
   const g=ctx.createRadialGradient(x-.32*d,y-.45*d,.06*d,x,y,d);g.addColorStop(0,'#eaffff');g.addColorStop(.4,col);g.addColorStop(1,mix(col,'#06162b',.58));
   ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,d,0,Math.PI*2);ctx.fill()
  }else{
   const {a,b}=item;
   for(const [size,col] of [[1.48,'#18273f'],[1.16,a.col],[.24,'#edefff70']]){
    ctx.strokeStyle=col;ctx.lineWidth=R0*size;ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.stroke()
   }
  }
 }
 ctx.globalAlpha=1;
 if(selectedPair){
  const [a,b]=[pts[r],pts[j]];ctx.strokeStyle='#fff';ctx.lineWidth=1.5;ctx.setLineDash([3,5]);
  ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.stroke();ctx.setLineDash([]);
 }
 for(const i of selectedPair||[r]){
  const {x,y,col}=pts[i];ctx.strokeStyle=col;ctx.lineWidth=2;ctx.beginPath();ctx.arc(x,y,1.7*R0+3,0,Math.PI*2);ctx.stroke();
  ctx.fillStyle=col;ctx.font='bold 13px Consolas, monospace';ctx.shadowColor='#030913';ctx.shadowBlur=5;
  ctx.fillText(res(i),clamp(x+12,0,w-36),clamp(y+(i===r?-14:22),30,h-2));ctx.shadowBlur=0
 }
 const hit=e=>pts.reduce((a,b)=>Math.hypot(e.offsetX-b.x,e.offsetY-b.y)<(a?Math.hypot(e.offsetX-a.x,e.offsetY-a.y):14)?b:a,null);
 el.onpointerdown=e=>{noTip();el.setPointerCapture(e.pointerId);el.dragState={x:e.clientX,y:e.clientY,a:refYawT,b:refPitchT}};
 el.onpointermove=e=>{
  const z=el.dragState;
  if(z){refYawT=z.a+(e.clientX-z.x)*.012;refPitchT=z.b+(e.clientY-z.y)*.012;startMolAnim();return}
  const a=hit(e);if(a)tip(e,res(a.i)+' · '+AA[m.seq[a.i]]);else noTip()
 };
 el.onpointerup=e=>{const z=el.dragState;el.dragState=null;if(z&&Math.hypot(e.clientX-z.x,e.clientY-z.y)<5){const a=hit(e);if(a){pause();selectResidue(a.i)}}};
 el.onpointercancel=()=>{el.dragState=null};el.onpointerleave=noTip;
}

let resizePending=0;
const redrawLive=new ResizeObserver(()=>{
 if(resizePending)return;
 resizePending=requestAnimationFrame(()=>{
  resizePending=0;if(!m)return;
  drawMinimap();
  if(view==='model')drawArcs();
  if(trReady()){drawTraceMap();drawTracePlot()}
  if(view==='compare')drawCompare();
  if(view==='edge')drawEdge();
  if(view==='flow'){drawFlowGraph();drawStreamChart();drawEmbed3D()}
  if(view==='contacts'){drawPairs();drawMolecule()}
  if(view==='predict'){if(pView==='dms')drawDMS();else if(lastProbe?.key===probeKey())paintProb(lastProbe.data)}
  if(view==='mlp'){if(layer().moe&&moeValues)showMoE();else if(mlpValues)showMLP()}
 })
});
for(const k of ['trStreamWrap','trPlotBox','stage','linkView','pairArea','unitArea','trajectory','flowGraphWrap','streamWrap','embedWrap','dmsGridWrap','dmsProfWrap','minimapWrap','cmpMapBox','cmpPlotBox'])redrawLive.observe($(k));

function quality(l){
 if(!l.decomposition)return '';
 const b=l.decomposition,shares=l.flowIn[r],top=shares[1][0],own=shares[0];
 return block(`<div class="line"><b>Projected messages</b><button class="subtle" id="openMessages">Flow ↗</button></div>
 <div class="massBar">${[own,Math.max(0,1-own-b.specialShare[r]),b.specialShare[r]].map((v,i)=>`<i style="width:${100*v}%;background:${[sea,blue,'#647892'][i]}"></i>`).join('')}</div>
 <div class="massKey">${dotText(sea,'Self '+percent(own))}${dotText(blue,'Others '+percent(Math.max(0,1-own-b.specialShare[r])))}${dotText('#7991ac','Special '+percent(b.specialShare[r]))}</div>
 ${top?`<small>Largest other source for ${res(r)} is <b>${res(top[0])}</b> at ${percent(top[1],2)} of summed magnitudes.</small>`:''}
 ${m.vocab&&top?`<button id="testTop">Test ${res(top[0])} → ${isCausal(c)?res(r):'mask '+(r+1)} ↗</button>`:''}`);
}
function bindQuality(){
 if($('openMessages'))$('openMessages').onclick=()=>setView('flow');
 if($('testTop'))$('testTop').onclick=()=>goEdge(layer().flowIn[r][1][0][0]);
 if($('compareCell'))$('compareCell').onclick=()=>goCompare(j);
 if($('testCell'))$('testCell').onclick=()=>goEdge(j,measure()==='attention'?attHead:-1);
}
function details(l){
 const ck=m.checks;
 return `<div class="checkGrid">${pairBox('Projected blocks',ck.projectedBlocks+' / '+c.depth,'Max row error',expo(ck.attentionRowMaxError))}
 ${pairBox('Projection · rel. L2',expo(ck.projectionMaxRelative),'Residual · max abs.',expo(ck.residualMaxAbs))}
 ${pairBox('Future attention',ck.futureMax===null?'Bidirectional':expo(ck.futureMax),'Readout · max abs.',expo(ck.readoutMaxAbs))}</div>
 <p class="footnote">Projection compares the sum of all projected messages with the attention output minus its shared bias. Residual checks apply to sequential or parallel additive blocks before the final stack norm. A dash means that the check is inapplicable or unavailable.</p>
 ${m.referenceWarning?'<p>'+esc(m.referenceWarning)+'</p>':''}
 ${m.contactMethod?'<p>'+esc(m.contactMethod)+'</p>':''}
 <p>SHA-256 of input in N → C order<br><code>${m.sequenceSHA256}</code></p><p>Verified checkpoint weights<br><code>${c.sha256[c.weights]}</code></p>`;
}
async function inspectStage(p){
 if(!m)return;
 if(p.action==='mlp'){setView('mlp');return}
 if(p.tag==='in'){selectedMeasure='cosine';attHead=-1;delta=false;index=Math.max(0,index-1);setView('matrix');return}
 if(['attention','cosine','pair','distance'].includes(p.action)){selectedMeasure=p.action;attHead=-1;delta=false;setView('matrix');return}
 const idx=index,start=p.action==='values'?(m.stemOffset??m.tokenOffset):0,stamp=gen,site=r;
 try{
  let data;
  if(p.action==='mid'){
   const [x,y]=await Promise.all([arr((idx-1)+'/states'),arr(idx+'/attentionUpdate')]);data=x.map((v,k)=>v+y[k])
  }else data=await arr(idx+'/'+p.action);
  if(stamp!==gen||idx!==index||r!==site||view!=='layer')return;
  const dim=p.tile.channels,row=data.subarray((site+start)*dim,(site+start+1)*dim);
  const top=range(dim).sort((a,b)=>Math.abs(row[b])-Math.abs(row[a]));
  modal(p.title+' · '+res(site),`<p>${dim} channels · intact pass · ${layer().title}. ${p.action==='values'?'Values are shown before multiplication by attention weights.':'Values include the projection bias where present.'}</p>
   <div id="channelPlot" class="canvasWrap"><canvas id="stageVector"></canvas></div>
   <div id="channelNote" class="mono">Largest absolute component · #${top[0]+1}  ${signed(row[top[0]],5)}</div>
   <p class="footnote">One cell per channel in row-major order. Color intensity scales with absolute value. Mint is positive and violet is negative.</p>`);
  const el=$('stageVector'),w=el.clientWidth,h=el.clientHeight,ctx=canvasSize(el),cols=Math.ceil(Math.sqrt(dim*w/h)),rows=Math.ceil(dim/cols),scale=Math.max(1.e-9,Math.abs(row[top[0]]));
  row.forEach((v,i)=>{ctx.fillStyle=mix('#172439',v>=0?sea:lilac,Math.sqrt(Math.abs(v)/scale));ctx.fillRect(i%cols*w/cols,Math.floor(i/cols)*h/rows,Math.max(.5,w/cols-1),Math.max(.5,h/rows-1))});
  el.onpointermove=e=>{const id=Math.floor(e.offsetY*rows/h)*cols+Math.floor(e.offsetX*cols/w);if(id<dim)$('channelNote').textContent='#'+(id+1)+'   '+signed(row[id],6)}
 }catch(e){toast(e.message)}
}

// Edge test uses a paired masked or prefix pass and has a separate cache from intact measurements.
let sourceId=null,edgeHead=-1,edgeKey='',edgeValue=null,edgeRun=false,edgePending=null,edgeTimer;
const edgeCache=new Map();
const expo=x=>x==null?'—':Number(x).toExponential(2);
function goEdge(src,which=-1){
 if(!m.vocab)return;
 sourceId=src;edgeHead=which;
 setView('edge');
}
function openEdge(){
 if(!m.vocab||view!=='edge')return;
 const causal=isCausal(c),limit=causal?r+1:nres(),l=layer();
 if(sourceId===null||sourceId>=limit)
  sourceId=l.flowIn[r][1]?.find(e=>e[0]<limit)?.[0]??(r>0?r-1:0);
 if(edgeHead>=c.heads)edgeHead=-1;
 $('edgeSource').replaceChildren(...range(limit).map(i=>option(i,!causal&&i===r?'MASK '+(i+1):res(i))));
 $('edgeSource').value=sourceId;
 $('edgeDest').textContent='→ '+(causal?res(r):'MASK '+(r+1))+'  ·  L'+index;
 $('edgeHead').replaceChildren(option(-1,'All heads'),...range(c.heads).map(i=>option(i,'Head '+(i+1))));
 $('edgeHead').value=edgeHead;
 const edgePatch=$('edgePatchLetter');edgePatch.replaceChildren(option('', 'Zero-ablation'), ...Array.from(canonical).filter(a=>a!==m.seq[sourceId]).map(a=>option(a, 'Patch source → '+a)));$('edgePatchMode').hidden=!edgePatch.value;
 $('edgeContext').textContent=causal?'Prefix through '+res(r)+' → predict position '+(r+2)+'. All later residues are excluded.':'Held out '+res(r)+' · both flanks retained. This is a new masked pass, so links may differ from the intact trace.';
 if($('edgePatchLetter')?.value) $('edgeContext').textContent+=' Counterfactual path patching uses '+($('edgePatchMode')?.value==='full_row'?'a normalized full attention-row replacement':'a value-only replacement with clean attention weights')+'; it is a local mediation test, not a biological mutation simulation.';
 $('edgeLegend').textContent='';
 const request={site:r,block:index,source:sourceId,which:edgeHead,generation:gen,patchLetter:$('edgePatchLetter')?.value||'',patchMode:$('edgePatchMode')?.value||'value_only'};
 edgeKey=JSON.stringify(request);edgeValue=null;clearTimeout(edgeTimer);edgePending=null;
 $('saveEdge').disabled=true;$('edgeSummary').textContent='Running both passes…';
 for(const id of ['edgePlot','shiftPlot']){canvasSize($(id));$(id).onclick=$(id).onpointermove=null}
 $('bodyPanel').innerHTML=block('<b>Comparing model outputs…</b><small>The same input and checkpoint are used in each pass.</small>');
 if(edgeCache.has(edgeKey)){edgeValue=edgeCache.get(edgeKey);return drawEdge()}
 const key=edgeKey;
 edgeTimer=setTimeout(()=>{edgePending={key,request};runEdges()},110);
}
async function runEdges(){
 if(edgeRun||!edgePending)return;
 const {key,request}=edgePending;edgePending=null;
 if(view!=='edge'||key!==edgeKey)return;
 edgeRun=true;
 try{
  const result=await post('edge',request);
  if(gen!==request.generation)return;
  edgeCache.set(key,result);
  if(edgeCache.size>32)edgeCache.delete(edgeCache.keys().next().value);
  if(key===edgeKey&&view==='edge'){edgeValue=result;drawEdge()}
 }catch(e){if(key===edgeKey&&view==='edge'){
  $('edgeSummary').textContent=e.message;
  $('bodyPanel').innerHTML=block('<button id="retryEdge">Retry paired pass</button>');$('retryEdge').onclick=openEdge;
 }}finally{edgeRun=false;if(edgePending)runEdges()}
}
function testSource(i){pause();sourceId=i;noTip();openEdge()}
$('edgeHead').onchange=e=>{pause();edgeHead=+e.target.value;openEdge()};$('edgePatchLetter').onchange=()=>openEdge();$('edgePatchMode').onchange=()=>openEdge();
$('edgeSource').onchange=e=>testSource(+e.target.value);
$('edgeSupport').onchange=()=>drawEdge();
let edgeTab='source';
$('edgeTabs').querySelectorAll('button').forEach(b=>b.onclick=()=>{
 edgeTab=b.dataset.result;noTip();
 $('edgeTabs').querySelectorAll('button').forEach(t=>t.classList.toggle('active',b===t));
 if(edgeValue)drawEdge();
});
function plotPropagation(plot,ctx,d,off,n,names){
 const w=plot.clientWidth,h=plot.clientHeight,{rms,relative}=d.propagation,L=rms.length;
 const l=41,t=4,b=21,pw=w-l-6,ph=h-b-t;
 const ch=ph/L,cw=pw/n;
 let peak=0;
 for(const row of rms)for(let i=off;i<off+n;i++)peak=Math.max(peak,row[i]);
 const fill=v=>{
  const z=Math.sqrt(v/Math.max(1.e-14,peak));
  return z<.33?mix('#111f31','#32649a',z/.33):z<.70?mix('#32649a','#52cdbd',(z-.33)/.37):mix('#52cdbd','#ffe296',(z-.70)/.30);
 };
 $('edgeLegend').innerHTML='RMS Δh &nbsp;0 <span class="ramp"></span> '+(peak<.01?expo(peak):fmt(peak,3))+' &nbsp;·&nbsp; √ scale';
 ctx.textBaseline='middle';ctx.font='11px Consolas, monospace';
 const rowSkip=Math.max(1,Math.ceil(12/ch)),colSkip=Math.max(1,Math.ceil(36/cw));
 for(let k=0;k<L;k++){
  const y=t+k*ch;
  ctx.fillStyle=k===index?gold:'#a9bdcf';ctx.textAlign='right';
  if(k===index||Math.abs(k-index)>=rowSkip&&(k%rowSkip===0||k===L-1)&&!(k!==L-1&&L-1-k<rowSkip))ctx.fillText(k?'L'+k:'Emb',l-5,y+ch*.5);
  for(let i=0;i<n;i++){
   const v=rms[k][i+off],x=l+i*cw;
   ctx.fillStyle=fill(v);
   ctx.fillRect(x,y,Math.max(.7,cw-(cw>=4?1:0)),Math.max(1,ch-(ch>=5?1:0)));
   if(cw>=43&&ch>=15&&v>0){
    ctx.fillStyle=v>peak*.27?'#08122a':'#d6ecfd';ctx.textAlign='center';
    ctx.fillText(v>=.001?fmt(v,3):v.toExponential(0),x+cw*.5,y+ch*.5)
   }
  }
 }
 for(let i=0;i<n;i++){
  const x=l+i*cw;ctx.textAlign='center';ctx.fillStyle=i===r?gold:'#a6bacf';
  if(i===r||i%colSkip===0&&Math.abs(i-r)*cw>32)ctx.fillText(names[i],x+cw*.5,h-10);
 }
 ctx.strokeStyle=gold;ctx.lineWidth=1.5;
 ctx.strokeRect(l+r*cw,t+index*ch,Math.max(1,cw-1),Math.max(1,ch-1));
 plot.onpointermove=e=>{
  const k=clamp(Math.floor((e.offsetY-t)/ch),0,L-1),i=clamp(Math.floor((e.offsetX-l)/cw),0,n-1),j=i+off;
  tip(e,names[i]+' · '+(k?'Layer '+k:'Embedding')+'\nRMS change '+expo(rms[k][j])+'\nRelative to baseline L2 '+percent(relative[k][j],4)+'\nAfter removal at L'+d.block+' · '+names[r]);
 };
 plot.onpointerleave=noTip;plot.onclick=null;
 const last=rms[L-1].slice(off,off+n);
 const others=range(n).filter(i=>i!==r).sort((a,b)=>last[b]-last[a]);
 $('edgeSummary').textContent=(d.causalMethod?d.causalMethod+' · ':'')+'Gold marks the intervention. '+(isCausal(c)?'Earlier positions cannot receive information from this query.':(others.length&&last[others[0]]>0?'Largest final change outside the query at '+names[others[0]]+' · RMS '+expo(last[others[0]])+'.':'Only the query changed.'))+' Hover for relative change.';
}
function drawEdge(updating=false){
 if(view!=='edge'||!edgeValue)return;
 const d=edgeValue,off=d.offset,n=isCausal(c)?r+1:nres(),chosen=sourceId+off;
 const total=d.norms.reduce((x,y)=>x+y,0),share=d.norms.map(x=>total?x/total:0),weights=d.weights;
 const names=range(n).map(i=>!isCausal(c)&&i===r?'∗'+(r+1):res(i));
 const aa=range(d.vocab.length).filter(i=>d.vocab[i].length===1&&canonical.includes(d.vocab[i]));
 const support=$('edgeSupport').value==='all'?range(d.vocab.length):aa;
 const p=softmax(d.baseline,support,temp),q=softmax(d.removed,support,temp);
 const delta=q.map((v,i)=>100*(v-p[i])),best=support.reduce((a,b)=>Math.abs(delta[b])>Math.abs(delta[a])?b:a);
 const obs=d.vocab.indexOf(d.observed),target=support.includes(obs)?obs:support.reduce((a,b)=>p[a]>=p[b]?a:b);
 const div=jsd(p,q),scale=Math.max(.0000001,...delta.map(Math.abs));
 const direction=delta[target]>=0?'raises':'lowers';
 const plot=$('edgePlot'),w=plot.clientWidth,h=plot.clientHeight,ctx=canvasSize(plot);
 if(edgeTab==='propagate')plotPropagation(plot,ctx,d,off,n,names);
 else{
 $('edgeLegend').innerHTML=dotText(blue,edgeHead<0?'Mean attention':'Head weight')+dotText(gold,'Message share');
 const cap=Math.max(.001,...share.slice(off,off+n),...weights.slice(off,off+n)),bottom=h-24,top=14,W=(w-60)/n;
 const x=i=>48+W*(i+.5),coord=e=>clamp(Math.floor((e.offsetX-48)/W),0,n-1);
 ctx.font='11px Consolas, monospace';ctx.textBaseline='middle';
 for(let i=0;i<3;i++){
  const y=bottom-i*(bottom-top)/2;ctx.fillStyle='#283948';ctx.fillRect(48,y,w-56,1);
  ctx.fillStyle='#a5b7c8';ctx.textAlign='right';ctx.fillText(percent(cap*i/2,1),42,y);
 }
 for(let i=0;i<n;i++){
  const at=x(i);
  if(i===sourceId){ctx.fillStyle='#f6bd601f';ctx.fillRect(at-W*.5,0,W,h);ctx.fillStyle=gold;ctx.fillRect(at-W*.45,0,W*.9,2)}
  const bw=Math.min(17,W*.39);
  for(const [a,f,col] of [[weights,-1,blue],[share,0,gold]]){
   ctx.fillStyle=col;ctx.fillRect(at+f*bw,bottom,Math.max(.7,bw-.75),-(bottom-top)*a[i+off]/cap);
  }
  ctx.textAlign='center';ctx.fillStyle=i===sourceId?gold:'#a6bacf';
  if(i===sourceId||i%Math.max(1,Math.ceil(36/W))===0&&Math.abs(i-sourceId)*W>32)ctx.fillText(names[i],at,h-9);
 }
 plot.onpointermove=e=>{const i=coord(e);tip(e,names[i]+' → query '+(r+1)+'\nAttention '+percent(weights[i+off],3)+'\nMessage share '+percent(share[i+off],3)+'\nClick to test this source')};
 plot.onpointerleave=noTip;plot.onclick=e=>testSource(coord(e));
 const hidden=share.reduce((s,v,i)=>s+(i<off||i>=off+n?v:0),0);
 $('edgeSummary').textContent='Boundary tokens account for '+percent(hidden,2)+' of message magnitude. Bar heights use all tokens in the denominator.'+(!isCausal(c)?' ∗'+(r+1)+' denotes the mask.':'');
 }
 const chart=$('shiftPlot'),sw=chart.clientWidth,sh=chart.clientHeight,g=canvasSize(chart),mid=sh/2-3,step=(sw-64)/support.length;
 g.font='11px Consolas,monospace';g.textAlign='right';g.textBaseline='middle';
 const axisVal=x=>Math.abs(x)<.01&&x!==0?x.toExponential(1):signed(x,2);
 for(const f of [-1,0,1]){
  const y=mid-f*(mid-20);g.fillStyle=f?'#253847':'#7790a3';g.fillRect(54,y,sw-58,1);
  g.fillStyle='#a8bacd';g.fillText(f?axisVal(scale*f):'0',50,y)
 }
 g.textAlign='center';
 support.forEach((v,i)=>{
  const cx=54+(i+.5)*step,bw=Math.max(2,Math.min(step*.65,32));
  g.fillStyle=delta[v]<0?lilac:sea;g.fillRect(cx-bw/2,mid,bw,-delta[v]/scale*(mid-20));
  g.fillStyle=v===target?gold:'#c3cfda';
  if(d.vocab[v].length===1&&step>10||i%Math.ceil(25/step)===0)g.fillText(d.vocab[v].length<=2?d.vocab[v]:'#'+v,cx,sh-8);
 });
 chart.onpointermove=e=>{const id=support[clamp(Math.floor((e.offsetX-54)/step),0,support.length-1)];tip(e,d.vocab[id]+' · '+percent(p[id],4)+' → '+percent(q[id],4)+'\nΔ '+signed(delta[id],5)+' pp')};chart.onpointerleave=noTip;
 const panel=$('bodyPanel'),prev=panel.scrollTop;
 const patchLabel=d.patchMode?('Counterfactual '+(d.patchMode==='value_only'?'value-only':'full-row')+' patch · L'+index):'Single message · L'+index;
 const patchNote=d.patchMode?` · simplex ${d.patchSimplexPreserved?'preserved':'changed'}`:'';
 const liveHTML=block(`<div class="label">${patchLabel}</div><div class="hero">${names[sourceId]} → ${isCausal(c)?res(r):'Mask '+(r+1)}</div>
  <small>${edgeHead<0?'All '+c.heads+' heads':'Head '+(edgeHead+1)} · ${d.context}${patchNote}</small>
  ${pairBox('Attention',percent(weights[chosen],2),'Message share',percent(share[chosen],2))}
  ${pairBox('Removed ‖c‖₂',fmt(d.norms[chosen],5),'Rebuild error',expo(d.reconstructionMaxAbs))}`)+
  block(`<div class="line"><b>${target===obs?'Observed':'Top baseline'} · ${esc(d.vocab[target])}</b><small>${support.length} tokens</small></div>
  ${pairBox('Baseline',percent(p[target],3),'After removal',percent(q[target],3))}
  ${pairBox('Δ probability',signed(delta[target],4)+' pp','JSD · bits',div<.001?expo(div):fmt(div,5))}
  <div class="thermo"><label for="edgeT">Temp (T)</label><input id="edgeT" type="range" min=".1" max="2.5" step=".05" value="${temp}"><button id="edgeReset" class="subtle thermoVal">${fmt(temp,2)}</button></div>
  <div id="edgeInsight" class="footnote">${delta[target]===0?'No measurable change for this token.':'Removal '+direction+' the probability of '+esc(d.vocab[target])+'.'} Largest absolute shift occurs for ${esc(d.vocab[best])} (${signed(delta[best],4)} pp).</div>`)+
  block(`<b>Interpretation</b><small>The test changes one activation in the model. Nonlinear effects in later blocks can amplify or cancel it. A large shift alone does not establish a structural contact or a biological effect.</small><button id="edgeMore">Inspect full prediction ↗</button>`);
 if(updating){
  const fresh=document.createElement('div');fresh.innerHTML=liveHTML;
  const old=panel.children[1],next=fresh.children[1];
  for(const i of [1,2,4])old.children[i].innerHTML=next.children[i].innerHTML;
  $('edgeReset').textContent=fmt(temp,2);
 }else panel.innerHTML=liveHTML+headsForEdge(d);
 panel.querySelectorAll('[data-edge-part]').forEach(b=>b.onclick=()=>{edgeHead=+b.dataset.edgePart;pause();openEdge()});
 panel.scrollTop=prev;
 $('edgeMore').onclick=()=>{omit='none';task=isCausal(c)?'after':'mask';pView='site';setView('predict')};
 $('edgeReset').onclick=()=>{temp=1;drawEdge()};
 $('edgeT').oninput=e=>{temp=+e.target.value;drawEdge(true)};
 $('saveEdge').disabled=false;
 $('saveEdge').onclick=()=>saveLocal('edge-L'+index+'-'+names[sourceId]+'-to-'+(r+1)+'.json',JSON.stringify({checkpoint:c,sequence:m.seq,direction:m.direction,hardware:m.hardware,result:d,temperature:temp,support:support.map(i=>d.vocab[i]),baseline:p,removed:q,shiftPP:delta,jsdBits:div,torch:m.torch,transformers:m.transformers},null,2));
}

// Choosing a visible edge must preserve both its receiver and its layer index.
let curves=[],hoverCurve=null;
function nearestCurve(x,y){
 if(view!=='model'||flowDir==='arch')return null;
 let best=null,limit=6;
 for(const edge of curves){
  const [u,q,s,v]=edge.points;
  if(x<Math.min(u[0],q[0],s[0],v[0])-7||x>Math.max(u[0],q[0],s[0],v[0])+7)continue;
  let a=u;
  for(let i=1;i<=16;i++){
   const b=bezier(u,q,s,v,i/16),dx=b[0]-a[0],dy=b[1]-a[1];
   const p=clamp(((x-a[0])*dx+(y-a[1])*dy)/(dx*dx+dy*dy||1),0,1);
   const d=Math.hypot(x-a[0]-p*dx,y-a[1]-p*dy);
   if(d<limit){best=edge;limit=d}
   a=b;
  }
 }
 return best;
}
function showTransition(){
 const el=$('transitionReadout');
 el.hidden=view!=='model'||!layer().decomposition||flowDir==='arch';
 if(el.hidden)return;
 const l=layer(),incoming=l.flowIn[r][1][0],outgoing=l.flowOut[r][0];
 const out=flowDir==='out'||(flowDir==='both'&&(outgoing?.[1]||0)>(incoming?.[1]||0));
 const top=out?outgoing:incoming;
 const [i,val]=top||[r,l.flowIn[r][0]],s=out?r:i,d=out?i:r;
 el.innerHTML='<small>'+(top?(out?'Top other target':'Top other source'):'Self message')+'</small>'+
  '<button id="linkMeasure" title="Inspect this cell in the intact projected-message matrix"><b class="delta-source">'+res(s)+'</b> L'+(index-1)+' → <b class="teal">'+res(d)+'</b> L'+index+'<strong>'+percent(val,2)+'</strong></button>'+
  (m.vocab&&s!==d?'<button id="goCompare" title="Change this input and rerun the model twice">Compare inputs ↗</button>':'')+
  (m.vocab?'<button id="transitionEdge" title="Rerun in prediction context">Edge test ↗</button>':'');
 $('linkMeasure').onclick=()=>openLinkMatrix(index,s,d);
 if($('goCompare'))$('goCompare').onclick=()=>{r=d;goCompare(s)};
 if($('transitionEdge'))$('transitionEdge').onclick=()=>{r=d;goEdge(s)};
}
function openLinkMatrix(k,s,d){
 index=k;r=d;j=s;delta=false;selectedMeasure='flow';attHead=-1;setView('matrix');
}
function headsForEdge(d){
 if(!d.messageNormByHead)return '';
 const high=Math.max(1.e-15,...d.alignmentByHead.map(Math.abs));
 const agreement=d.headSumNorm>1.e-12?fmt(d.allHeadNorm/d.headSumNorm,3):'—';
 const buttons=d.alignmentByHead.map((v,k)=>
  '<button class="'+(k===edgeHead?'chosen':'')+'" data-edge-part="'+k+'" style="--size:'+100*Math.abs(v)/high+'%;--bar:'+(v<0?lilac:sea)+'" title="Head '+(k+1)+' · A '+percent(d.attentionByHead[k],3)+' · ‖cₕ‖ '+cmpNumber(d.messageNormByHead[k])+' · projection '+signedValue(v,5)+'">'+(k+1)+'<i></i></button>').join('');
 return block('<div class="line"><b>Heads on this edge</b><button class="subtle" data-edge-part="-1">All heads</button></div>'+
  '<div id="edgeHeadBars">'+buttons+'</div>'+
  '<small>Projection onto the summed message across heads. Mint reinforces it, violet opposes it. Select a head to remove its part only.</small>'+
  pairBox('‖Sum‖ / Σ norms',agreement,'All-head norm',cmpNumber(d.allHeadNorm))+
  '<small>Near zero indicates cancellation. A zero sum has no preferred direction.</small>');
}
// Contact evaluation uses the active gap, tie groups, and a distance-matched background.
function contactStats(all,scores,freq,k){
 if(!scores||!freq||!all.length||!k)return null;
 const n=all.length,positive=row=>Number(freq[row.k]>=.5);
 const buckets=new Map();
 let pos=0;
 for(const row of all){
  const dx=row.b-row.a,bin=buckets.get(dx)||[0,0];
  bin[0]+=positive(row);bin[1]++;buckets.set(dx,bin);pos+=positive(row)
 }
 let won=0,tp=0,ap=0,hits=0,expected=0;
 const neg=n-pos;
 for(let a=0;a<n;){
  let b=a,g=0;
  while(b<n&&scores[all[a].k]===scores[all[b].k]){g+=positive(all[b]);b++}
  const tiedNeg=b-a-g;
  won+=g*(neg-(a-tp)-.5*tiedNeg);tp+=g;ap+=g*tp/b;
  const frac=clamp((k-a)/(b-a),0,1);
  hits+=g*frac;
  if(frac>0)for(let z=a;z<b;z++){
   const row=all[z],bin=buckets.get(row.b-row.a);
   expected+=frac*bin[0]/bin[1];
  }
  a=b
 }
 return {n,pos,prec:hits/k,expected:expected/k,prevalence:pos/n,ap:pos?ap/pos:null,auc:pos&&neg?won/(pos*neg):null};
}
function contactPanel(all,scores,freq,k,gap){
 const metrics=contactStats(all,scores,freq,k);
 if(!metrics)return '';
 const {n,pos,prec,expected,prevalence,ap,auc}=metrics;
 return block('<div class="line"><b>Gap ≥ '+gap+' aa</b><code>'+num(pos)+' / '+num(n)+' pairs</code></div>'+
  pairBox('Top '+k+' precision',percent(prec,1),'Matched baseline',percent(expected,1))+
  '<div class="dualBars"><div style="width:'+100*prec+'%"></div><div style="width:'+100*expected+'%"></div></div>'+
  pairBox('Average precision',fmt(ap,3),'AUROC',fmt(auc,3))+
  '<small>Overall contact rate '+percent(prevalence,1)+'. Gray shows expected precision for random pairs with the same sequence gaps as the top '+k+'. Boundary ties receive fractional credit. One structure is descriptive evidence.</small>');
}
// Empirical reference for a screen over many neurons. Circular shifts keep the sequence order within each track.
function shiftCheck(){
 if(view!=='mlp'||!mlpValues||!layer().mlp?.bioCorr?.length)return;
 const l=layer(),d=l.mlp.width,n=nres(),track=l.mlp.bioCorr,channels=mlpValues;
 const props=track.map(([s])=>Array.from(m.seq,ch=>s.startsWith('Hydro')?BIO[ch].kd:
    Number((s.startsWith('Positive')?'KRH':s.startsWith('Negative')?'DE':s.startsWith('Arom')?'FWY':'PG').includes(ch))));
 const zscore=a=>{const avg=mean(a),b=a.map(x=>x-avg),norm=Math.sqrt(b.reduce((s,v)=>s+v*v,0));return norm>1.e-8?b.map(x=>x/norm):null};
 const x=props.map(zscore),nshift=Math.min(31,n-1),shifts=range(nshift+1).map(k=>Math.floor(n*k/(nshift+1)));
 const maxima=track.map(()=>Array(shifts.length).fill(0));
 let start=0,stamp=serial,site=r;
 $('shiftCheck').disabled=true;
 function batch(){
  if(stamp!==serial||site!==r||view!=='mlp'||!$('shiftCheck')||channels!==mlpValues)return;
  const until=performance.now()+11;
  for(;start<d;start++){
   const y=zscore(Array.from({length:n},(_,i)=>channels[i*d+start]));
   if(y)for(let p=0;p<x.length;p++){
    if(!x[p])continue;
    for(let b=0;b<shifts.length;b++){
     const off=shifts[b];let dot=0;
     for(let i=0;i<n;i++)dot+=y[i]*x[p][(i+off)%n];
     maxima[p][b]=Math.max(Math.abs(dot),maxima[p][b]);
    }
   }
   if((start&15)===0&&performance.now()>until){start++;break}
  }
  if(start<d){$('shiftCheck').textContent='Checking '+round(100*start/d)+'%';return requestAnimationFrame(batch)}
  l.shiftStats=maxima.map((t,i)=>[track[i][0],t[0],t.slice(1).filter(u=>u>=t[0]-1.e-10).length,nshift]);
  showMLP();
 }
 requestAnimationFrame(batch);
}
function channelReference(l){
 if(!l.mlp?.bioCorr?.length)return '';
 if(!l.shiftStats)return block('<b>Check selection bias</b><small>Recalculate the maximum |r| over all channels after shifting each property track along this sequence.</small><button id="shiftCheck">Compare with circular shifts</button>');
 return block('<b>Shifts matching or exceeding |r|</b>'+l.shiftStats.map(([lbl,v,k,n])=>'<div class="line"><small>'+esc(lbl)+'</small><code>'+k+' / '+n+'</code></div>').join('')+
  '<small>Each shift repeats the full channel search. Up to 31 evenly spaced nonzero circular offsets. A sensitivity check only. These offsets are dependent and do not supply a significance test.</small>');
}



// Paired intervention on a visible INPUT token, distinct from subtracting a local edge.
let cmpSrc=null, cmpAA=null, cmpData=null, cmpKey='', cmpBusy=false, cmpNext=null, cmpTimer=0;
let cmpPlotMode='branch', cmpFocus=null, cmpPaint=0;
const cmpCache=new Map();
const cmpNumber=x=>Math.abs(x)<1.e-3 && x!==0?Number(x).toExponential(2):fmt(x,4);
const cmpDepth=i=>i?'L'+i:'Emb';
const cmpSite=i=>!isCausal(c)&&i===r?'∗'+(r+1):res(i);
const cmpChange=()=>res(cmpSrc)+' → '+cmpAA+(cmpSrc+1);
const validCmp=i=>Number.isInteger(i)&&i>=0&&i<nres()&&(isCausal(c)?i<=r:i!==r);
function goCompare(src){
 if(!m?.vocab)return;
 cmpSrc=validCmp(src)?src:null;cmpAA=null;cmpFocus=null;
 setView('compare');
}
function resetCompare(){
 cmpCache.clear();clearTimeout(cmpTimer);cmpSrc=cmpAA=cmpData=cmpNext=cmpFocus=null;cmpKey='';
 $('compareTab').hidden=!m.vocab;
 $('cmpScaleMode').value='rms';cmpPlotMode='branch';
}
function cmpSourceOptions(){
 const choices=range(nres()).filter(validCmp);
 if(!validCmp(cmpSrc)){
  const preferred=m.seq===examples['Trp-cage']&&r===5?2:null;
  cmpSrc=preferred??(m.layers[Math.max(1,index)].flowIn?.[r]?.[1]||[]).find(([s])=>validCmp(s))?.[0]??choices[0];
  cmpAA=null;
 }
 const aa=m.seq[cmpSrc],alphabet=Array.from(aa==='X'?canonical+'X':canonical);
 if(!cmpAA||!alphabet.includes(cmpAA))cmpAA=aa==='A'?'G':'A';
 $('cmpSource').replaceChildren(...choices.map(i=>option(i,res(i))));
 $('cmpSource').value=cmpSrc;
 $('cmpLetter').replaceChildren(...alphabet.map(s=>option(s,s+' · '+AA[s]+(s===aa?' (same)':''))));
 $('cmpLetter').value=cmpAA;
 $('cmpReceiver').textContent=isCausal(c)?'Read after '+res(r):'Hold out '+res(r);
 $('cmpContext').innerHTML='<i>'+cmpChange()+'</i> &nbsp; '+(isCausal(c)?
  'Both runs end at position '+(r+1)+'. Predict position '+(r+2)+'.':
  'Both runs mask position '+(r+1)+'. The flanking context differs only at the selected source.')+
  ' Select the receiver in the sequence strip.';
 if(aa===cmpAA)$('cmpContext').textContent='Identity control · Both inputs are identical. Residual changes should be near zero.';
 for(let i=0;i<nres();i++)$('residues').children[i].classList.toggle('cmpSrc',i===cmpSrc);
}
$('cmpSource').onchange=e=>{pause();cmpSrc=+e.target.value;cmpAA=null;openCompare()};
$('cmpLetter').onchange=e=>{pause();cmpAA=e.target.value;openCompare()};
$('cmpControl').onclick=()=>{pause();cmpAA=m.seq[cmpSrc];openCompare()};
$('cmpScaleMode').onchange=()=>drawCompare();
$('cmpPlots').querySelectorAll('button').forEach(b=>b.onclick=()=>{cmpPlotMode=b.dataset.cplot;drawCompare()});
function openCompare(){
 if(view!=='compare'||!m?.vocab)return;
 cmpSourceOptions();
 const params={generation:gen,source:cmpSrc,letter:cmpAA,site:r};
 const key=JSON.stringify(params);
 if(key===cmpKey&&cmpData){drawCompare();return}
 clearTimeout(cmpTimer);cmpNext=null;
 if(key!==cmpKey)cmpFocus=null;
 cmpKey=key;cmpData=cmpCache.get(key)||null;
 $('cmpResult').hidden=!cmpData;$('cmpStatus').hidden=!!cmpData;$('cmpSave').disabled=!cmpData;
 if(cmpData){drawCompare();return}
 $('cmpStatus').textContent='Running both contexts and checking the residual updates…';
 $('bodyPanel').innerHTML=block('<span class="label">Paired inference</span><b>'+cmpChange()+'</b><small>Measuring each layer with the same model, query and sequence length.</small>');
 cmpTimer=setTimeout(()=>{cmpNext={key,params};pumpCompare()},playing?200:80);
}
async function pumpCompare(){
 if(!cmpNext||cmpBusy||view!=='compare'||closedApp)return;
 const {key,params}=cmpNext;cmpNext=null;cmpBusy=true;
 try{
  const result=await post('compare',params);
  if(gen!==params.generation)return;
  if(result.sequence!==m.seq||result.revision!==c.rev||result.source!==params.source||result.query!==params.site||result.letter!==params.letter)
    throw Error('The comparison does not match the current context.');
  cmpCache.set(key,result);
  if(cmpCache.size>12)cmpCache.delete(cmpCache.keys().next().value);
  if(view==='compare'&&cmpKey===key){cmpData=result;drawCompare()}
 }catch(e){
  if(view==='compare'&&cmpKey===key){
   $('cmpResult').hidden=true;$('cmpStatus').hidden=false;
   $('cmpStatus').innerHTML=esc(e.message)+'<br><button id="cmpRetry">Retry</button>';
   $('cmpRetry').onclick=openCompare;$('bodyPanel').innerHTML=block('No paired result is shown.');
  }
 }finally{cmpBusy=false;if(cmpNext)pumpCompare()}
}
function cmpReadout(d){
 const ids=Array.from(canonical,a=>d.vocab.indexOf(a));
 const p=d.logits.map(t=>softmax(t,ids,temp)),q=d.changedLogits.map(t=>softmax(t,ids,temp));
 const last=p.at(-1),alt=q.at(-1),order=ids.slice().sort((i,j)=>last[j]-last[i]);
 if(cmpFocus==null||!ids.includes(cmpFocus)){
  const wt=d.vocab.indexOf(d.observed);cmpFocus=ids.includes(wt)?wt:order[0];
 }
 const delta=last.map((v,id)=>100*(alt[id]-v)),rank=ids.slice().sort((i,j)=>Math.abs(delta[j])-Math.abs(delta[i]));
 return {ids,p,q,last,alt,delta,rank,div:jsd(last,alt),focus:cmpFocus};
}
function signedValue(x,d=3){return x==null?'—':(x>0?'+':'')+(Math.abs(x)>0&&Math.abs(x)<Math.pow(10,-d)?x.toExponential(1):fmt(x,d))}
function drawCompare(retain=false){
 if(!cmpData||view!=='compare'||!m)return;
 const d=cmpData;
 if(d.query!==r||d.source!==cmpSrc||d.letter!==cmpAA)return;
 $('cmpStatus').hidden=true;$('cmpResult').hidden=false;$('cmpSave').disabled=false;
 const pr=cmpReadout(d),{ids,last,alt,delta,rank,div,focus}=pr;
 const a=d.effects,z=a.receiver,k=index-1,letter=d.vocab[focus],n=last.length;
 const l=layer(),top=rank[0],panel=$('bodyPanel'),prev=panel.scrollTop;
 $('cmpPlots').querySelectorAll('button').forEach(b=>b.classList.toggle('active',b.dataset.cplot===cmpPlotMode));
 $('cmpPlotTitle').textContent=(cmpPlotMode==='branch'?'Residual change at '+cmpSite(r):'P('+letter+') by depth');
 const headline=d.identity?'Identity control':cmpChange();
 const receiverLabel=isCausal(c)?'After '+res(r)+' → position '+(r+2):'Masked site '+(r+1)+' · observed '+res(r);
 if(!retain){
  panel.innerHTML=block('<div class="label">Visible source</div><div class="hero delta-source">'+headline+'</div>'+
   '<div class="line"><b>'+receiverLabel+'</b><select id="cmpFocus" aria-label="Focus amino acid"></select></div>'+
   '<div id="cmpStats"></div><div class="thermo"><label for="cmpT">Temp (T)</label><input id="cmpT" type="range" min=".1" max="2.5" step=".05" value="'+temp+'"><button id="cmpResetT" class="subtle thermoVal">'+fmt(temp,2)+'</button></div>'+
   '<small>Final readout conditioned on 20 amino acids. Temperature only rescales logits.</small>')+
   block('<b>Largest probability shifts</b><div id="cmpTop"></div><small>Changed minus original, in percentage points.</small>')+
   block('<div class="line"><b>'+l.title+' · '+cmpSite(r)+'</b><code>Δ RMS '+cmpNumber(a.rms[index][z])+'</code></div>'+
    (index&&a.defined[k]?
     '<div class="deltaKey">'+dotText('#a5b8d2','Carry '+signedValue(a.carry[k],4))+dotText(blue,'Attention '+signedValue(a.attention[k],4))+dotText(gold,'MLP '+signedValue(a.mlp[k],4))+'</div>'+
     pairBox('Attention Δ RMS',cmpNumber(a.attentionRMS[k]),'MLP Δ RMS',cmpNumber(a.mlpRMS[k])):'<small>'+(index?'Zero difference. The projection direction is undefined.':'Only the chosen input can change at embedding depth.')+'</small>')+
    (index?'<button id="cmpEdge">Test one baseline message ↗</button>':'')+
    '<small>Edge test subtracts one message from the baseline. This comparison changes an input and allows every path to respond.</small>')+
   (index?block(messageSummary(d,k)):'')+'<div id="cmpRef"></div>'+
   block('<b>Numerical checks</b>'+pairBox('Message error',expo(d.messageChange.vectorError),'Projection error',expo(d.messageChange.projectionError))+pairBox('Max closure error',expo(a.maxClosureAbs),'Other embeddings',expo(a.outsideEmbeddingRMS))+
   (isCausal(c)?'<small>Largest earlier-position Δ RMS '+expo(a.earlierCausalRMS)+'</small>':'')+
   '<small>'+fmt(d.elapsed,2)+' s · matched inputs · changes describe the model. They do not measure fitness or biological causality.</small>');
  pairReference(d);
  if($('cmpExploreMessages')){
   const active=$('cmpScaleMode').value==='message';
   $('cmpExploreMessages').textContent=active?'Return to hidden changes':'Show changes by sender ↗';
   $('cmpExploreMessages').onclick=()=>{$('cmpScaleMode').value=active?'rms':'message';drawCompare()}
  }
  $('cmpFocus').replaceChildren(...ids.map(i=>option(i,d.vocab[i])));$('cmpFocus').value=focus;
  $('cmpFocus').onchange=e=>{cmpFocus=+e.target.value;cmpPlotMode='lens';drawCompare()};
  $('cmpResetT').onclick=()=>{temp=1;drawCompare()};
  $('cmpT').oninput=e=>{
   temp=+e.target.value;
   if(!cmpPaint)cmpPaint=requestAnimationFrame(()=>{cmpPaint=0;if($('cmpT'))drawCompare(true)});
  };
  if($('cmpEdge'))$('cmpEdge').onclick=()=>goEdge(cmpSrc);
 }
 if(!$('cmpStats'))return;
 $('cmpResetT').textContent=fmt(temp,2);
 $('cmpStats').innerHTML=pairBox('Original P('+letter+')',percent(last[focus],3),'Changed P('+letter+')',percent(alt[focus],3))+
  pairBox('Change · pp',signedValue(delta[focus],4),'JSD · bits',cmpNumber(div));
 $('cmpTop').innerHTML=rank.slice(0,4).map(i=>'<button data-cid="'+i+'"><b>'+d.vocab[i]+'</b><span>'+percent(last[i],2)+' → '+percent(alt[i],2)+'</span><strong style="color:'+(delta[i]<0?lilac:sea)+'">'+signedValue(delta[i],3)+'</strong></button>').join('');
 $('cmpTop').querySelectorAll('button').forEach(b=>b.onclick=()=>{cmpFocus=+b.dataset.cid;cmpPlotMode='lens';drawCompare()});
 panel.scrollTop=prev;
 if(!retain)drawCompareMap(d);
 drawComparePlot(d,pr);
 $('cmpSave').onclick=()=>{
  const current=cmpReadout(d);
  saveLocal('paired-'+m.key+'-'+res(cmpSrc)+'-'+cmpAA+'-query'+(r+1)+'.json',JSON.stringify({
    format:10,checkpoint:c,hardware:m.hardware,torch:m.torch,transformers:m.transformers,numpy:m.numpy,
    inputSHA256:m.sequenceSHA256,temperature:temp,focus:d.vocab[current.focus],support:canonical,
    probability:current.ids.map(i=>current.last[i]),changedProbability:current.ids.map(i=>current.alt[i]),
    deltaPP:current.ids.map(i=>current.delta[i]),jsdBits:current.div,experiment:d
  },null,2));
 };
}
function rampColor(z){
 z=clamp(z,0,1);
 return z<.34?mix('#111f31','#32649a',z/.34):z<.67?mix('#32649a','#52cdbd',(z-.34)/.33):mix('#52cdbd','#ffe296',(z-.67)/.33)
}
function messageSummary(d,k){
 if(k<0)return '';
 const b=d.messageChange,a=d.effects,src=a.source;
 if(!a.defined[k])return '<small>The receiver has no change direction at this depth.</small>';
 const w=b.weights[k],v=b.values[k],sum=x=>x.reduce((t,y)=>t+y,0);
 const tok=i=>i>=d.offset&&i<d.offset+m.seq.length?cmpSite(i-d.offset):d.vocab[d.inputIds[i]];
 const u=w.map((x,j)=>x+v[j]),id=range(w.length).sort((i,j)=>Math.abs(u[j])-Math.abs(u[i]))[0];
 return '<div class="line"><b>Attention change</b><code>L'+k+' → L'+(k+1)+'</code></div>'+
  pairBox('Weight term',signedValue(sum(w),4),'Value term',signedValue(sum(v),4))+
  pairBox('Via '+esc(tok(src)),signedValue(u[src],4),'Largest · '+esc(tok(id)),signedValue(u[id],4))+
  '<small>Both terms sum across all sending tokens. The lower row shows individual senders at L'+k+'. '+(k?'Their states already include earlier mixing.':'These states come from the embedding.')+'</small>'+
  '<button id="cmpExploreMessages">Show changes by sender ↗</button>';
}
async function pairReference(d){
 const el=$('cmpRef');
 if(!el||!m.ref||cmpSrc===r)return;
 const ix=cmpSrc*nres()+r,ref=m.ref;
 try{
  const [freq,med]=await Promise.all([arr('frequency'),arr('median')]);
  if(el!==$('cmpRef')||d!==cmpData)return;
  if(!Number.isFinite(freq[ix])||!Number.isFinite(med[ix]))return;
  const count=round(freq[ix]*ref.count);
  d.originalStructure={pdb:ref.pdb,count:ref.count,contactCount:count,medianAngstrom:med[ix],
   pairInOriginalRun:[cmpSrc+1,r+1],sequenceGap:Math.abs(cmpSrc-r),definition:ref.definition};
  el.innerHTML=block('<div class="line"><b>Original structure · '+esc(ref.pdb)+'</b><code>'+res(cmpSrc)+' – '+res(r)+'</code></div>'+
   pairBox('Median distance',fmt(med[ix],2)+' Å','Below 8 Å',count+' / '+ref.count)+
   '<small>Cβ, or Cα for glycine. Gap '+Math.abs(cmpSrc-r)+' residues. These coordinates describe the original sequence. No structural change was simulated.</small>');
 }catch(e){if(el===$('cmpRef'))el.textContent='Reference unavailable.'}
}
function drawCompareMap(d){
 const el=$('cmpMap'),w=el.clientWidth,h=el.clientHeight;
 if(!w||!h)return;
 const g=canvasSize(el),a=d.effects,b=d.messageChange,mode=$('cmpScaleMode').value;
 const rel=mode==='rel',msg=['message','weights','values'].includes(mode);
 const n=msg?d.inputIds.length:isCausal(c)?r+1:nres(),L=a.rms.length,off=d.offset;
 const src=msg?a.source:cmpSrc,dst=msg?a.receiver:r;
 const left=msg?65:48,top=3,right=8,bottom=24,pw=w-left-right,ph=h-top-bottom,cw=pw/L,ch=ph/n;
 const x=k=>left+cw*k,y=i=>top+ch*i;
 const name=i=>!msg?cmpSite(i):i>=off&&i<off+nres()?cmpSite(i-off):d.vocab[d.inputIds[i]];
 const exists=k=>!msg||(k>0&&a.defined[k-1]);
 const value=(k,i)=>{
  if(!msg)return (rel?a.relative:a.rms)[k][i+off];
  if(!exists(k))return 0;
  const u=b.weights[k-1][i],v=b.values[k-1][i];
  return mode==='message'?u+v:mode==='weights'?u:v;
 };
 const label=t=>rel?percent(t,2):cmpNumber(t);
 let peak=0;
 for(let k=0;k<L;k++)for(let i=0;i<n;i++)peak=Math.max(peak,Math.abs(value(k,i)));
 $('cmpMapTitle').textContent=msg?'Senders → '+cmpSite(r):'Change in hidden state';
 $('cmpScale').innerHTML=peak===0?(msg?'No directional signal':'No measurable change'):
   (msg?'−'+label(peak)+' <span class="ramp diverge"></span> +':'0 <span class="ramp"></span> ')+label(peak)+' · √ scale';
 g.font='11px Consolas, monospace';g.textBaseline='middle';
 const bins=Math.min(n,Math.max(1,Math.floor(ph)));
 function strongest(k,lo,hi){
  let i=lo;for(let u=lo+1;u<hi;u++)if(Math.abs(value(k,u))>Math.abs(value(k,i)))i=u;
  return i
 }
 for(let k=0;k<L;k++){
  if(!exists(k)){
   g.fillStyle='#182331';g.fillRect(x(k),top,cw-1,ph);
   g.fillStyle='#8c9cae';g.textAlign='center';g.fillText('—',x(k+.5),top+ph/2);continue
  }
  for(let bin=0;bin<bins;bin++){
   const i=strongest(k,Math.floor(bin*n/bins),Math.floor((bin+1)*n/bins)),t=value(k,i);
   const intensity=Math.sqrt(Math.abs(t)/Math.max(1.e-20,peak));
   g.fillStyle=msg?mix('#111f31',t<0?lilac:sea,intensity):rampColor(intensity);
   g.fillRect(x(k),top+bin*ph/bins,Math.max(.5,cw-(cw>5?1:0)),ph/bins-(ph/bins>6?1:0));
  }
 }
 g.textAlign='right';
 const rowSkip=Math.max(1,Math.ceil(13/ch));
 for(let i=0;i<n;i++){
  const focus=i===dst||i===src;
  if(focus||i%rowSkip===0&&Math.min(Math.abs(i-dst),Math.abs(i-src))*ch>=13){
   const col=i===dst?sea:i===src?gold:'#a9bdcf';
   const yy=clamp(y(i+.5),7,h-bottom-4);
   g.fillStyle=col;
   if(i!==src||dst===src||Math.abs(dst-src)*ch>=13)g.fillText(name(i),left-8,yy,left-10);
   if(focus){g.fillRect(left-5,y(i),3,Math.max(2,ch-1));g.strokeStyle=col;g.lineWidth=1;g.strokeRect(left+.5,y(i)+.5,pw-1,Math.max(1,ch-1))}
  }
 }
 g.textAlign='center';
 for(let k=0;k<L;k++)if(k===index||k%Math.max(1,Math.ceil(32/cw))===0&&Math.abs(k-index)*cw>26){
  g.fillStyle=k===index?'#fff':'#9db3c7';g.fillText(cmpDepth(k),x(k+.5),h-10)
 }
 g.strokeStyle='#f5fbff';g.lineWidth=1.5;g.strokeRect(x(index)+.5,top,cw-1,ph);
 const at=e=>[clamp(Math.floor((e.offsetX-left)/cw),0,L-1),clamp(Math.floor((e.offsetY-top)*bins/ph),0,bins-1)];
 el.onpointermove=e=>{
  const [k,bin]=at(e),lo=Math.floor(bin*n/bins),hi=Math.floor((bin+1)*n/bins);
  if(!exists(k))return tip(e,k?'No direction for zero receiver change.':'The embedding has no incoming attention.');
  const i=strongest(k,lo,hi),info=hi>lo+1?' · max |value| in rows '+(lo+1)+'–'+hi:'';
  if(msg){
   const wt=b.weights[k-1][i],v=b.values[k-1][i];
   return tip(e,name(i)+' at '+cmpDepth(k-1)+' → '+cmpSite(r)+' at '+cmpDepth(k)+info+
    '\nWeight term '+signedValue(wt,5)+' · Value term '+signedValue(v,5)+'\nSum '+signedValue(wt+v,5)+' RMS · signed projection')
  }
  tip(e,cmpDepth(k)+' · '+name(i)+info+'\nΔ RMS '+cmpNumber(a.rms[k][i+off])+' · relative '+percent(a.relative[k][i+off],3)+'\nClick to inspect this depth');
 };
 el.onclick=e=>{pause();noTip();setLayer(at(e)[0])};el.onpointerleave=noTip;
 el.dataset.binned=bins<n?'1':'0';el.dataset.msg=msg?'1':'0';
}
function drawComparePlot(d,pr){
 const el=$('cmpPlot'),w=el.clientWidth,h=el.clientHeight;
 if(!w||!h)return;
 const g=canvasSize(el),a=d.effects,mode=cmpPlotMode,focus=pr.focus;
 const branch=mode==='branch',L=a.rms.length;
 const series=branch?[['Carry','#a5b8d2',[0,...a.carry]],['Attention',blue,[0,...a.attention]],['MLP',gold,[0,...a.mlp]],['Δ RMS',sea,a.rms.map(row=>row[a.receiver])]]:
  [['Original',sea,pr.p.map(p=>p[focus])],['Changed',gold,pr.q.map(p=>p[focus])]];
 const values=series.flatMap(t=>t[2]);
 const flat=values.every(x=>x===0),ymin=Math.min(0,...values)*1.1,ymax=Math.max(...values,1.e-8)*1.08;
 const left=58,top=21,bottom=21,cw=(w-left-8)/L,X=i=>left+(i+.5)*cw,Y=v=>top+(ymax-v)/(ymax-ymin)*(h-top-bottom);
 const label=x=>branch?(x!==0&&Math.abs(x)<.01?x.toExponential(1):fmt(x,3)):percent(x,1);
 g.font='11px Consolas,monospace';g.textBaseline='middle';g.textAlign='right';
 g.fillStyle='#cee7f216';g.fillRect(X(index)-cw/2,top,cw,h-top-bottom);
 for(const v of flat?[0]:[0,ymax,ymin<0?ymin:ymax*.5]){
  if(v!==0&&Math.abs(Y(v)-Y(0))<13)continue;
  g.fillStyle=v?'#273a4e':'#7994a8';g.fillRect(left,Y(v),w-left-8,1);
  g.fillStyle='#aac0d5';g.fillText(label(v),left-6,Y(v));
 }
 g.textAlign='left';let lx=left;
 series.forEach(([name,color,vals],t)=>{
  g.fillStyle=color;g.fillRect(lx,7,9,3);g.fillStyle='#d2deea';g.fillText(name,lx+13,9);
  lx+=g.measureText(name).width+27;
  if(branch&&t<3){
   const bw=Math.min(18,cw*.24);g.fillStyle=color;
   vals.forEach((v,k)=>{if(v)g.fillRect(X(k)+(t-1.5)*bw,Y(0),Math.max(.6,bw-.8),Y(v)-Y(0))});
  }else{
   g.save();g.strokeStyle=color;g.lineWidth=1.8;if(!branch&&t)g.setLineDash([5,3]);
   g.beginPath();vals.forEach((v,k)=>k?g.lineTo(X(k),Y(v)):g.moveTo(X(k),Y(v)));g.stroke();
   vals.forEach((v,k)=>{g.fillStyle=color;g.beginPath();g.arc(X(k),Y(v),k===index?4:2.2,0,2*Math.PI);g.fill()});g.restore()
  }
 });
 g.textAlign='center';g.fillStyle='#9fb5c8';
 if(flat&&branch)g.fillText('No measured change at the receiver',left+(w-left)/2,(h-top-bottom)/2+top);
 for(let k=0;k<L;k++)if(k===index||k%Math.max(1,Math.ceil(31/cw))===0&&Math.abs(k-index)*cw>26)g.fillText(cmpDepth(k),X(k),h-9);
 const at=e=>clamp(Math.floor((e.offsetX-left)/cw),0,L-1);
 el.onpointermove=e=>{const k=at(e);tip(e,cmpDepth(k)+' · '+cmpSite(r)+'\n'+series.filter((s,t)=>!branch||k>0||t===3).map(([name,col,v])=>name+' '+(branch?cmpNumber(v[k]):percent(v[k],4))).join('\n'))};
 el.onpointerleave=noTip;el.onclick=e=>{pause();noTip();setLayer(at(e))};
 const msg=$('cmpMap').dataset.msg==='1';
 $('cmpNote').textContent=($('cmpMap').dataset.binned==='1'?'Each bin shows its largest absolute value with sign. ':'')+(msg?
  'Rows send from L−1 to the selected receiver at L. Mint supports the change and violet opposes it. A dash means no attention or no direction. The weight and value terms sum to the attention bar.':
  branch?
  'At each block the bars project changes onto the direction of the receiver’s total change. They sum to Δ RMS within rounding. Negative values oppose that change.':
  'Earlier points apply the final normalization and output head to intermediate states. Only the last point is the model prediction.');
}



// Live, context-matched prediction viewer. Cache only the active generation.
// Large forward passes are serialised. Rapid scrubs replace queued jobs rather than piling up.
const tr={head:-1,from:null,focus:null,key:'',data:null,tests:new Map(),cache:new Map(),timer:0,
 running:false,queued:null,animation:!reduceMotion.matches,raf:0,paths:[],plot:'lens',testBusy:false,
 testKey:'',test:null,ref:null,metric:'share',hover:null,vector:'state',frame:0};
const trIndex=()=>Math.max(1,index), trRow=()=>tr.data.rows[trIndex()-1];
const trKey=()=>[gen,r,tr.head].join('/'), testKey=()=>[trKey(),index,tr.from].join('/');
const trFrom=()=>tr.from+tr.data.offset;
const trReady=()=>!!m&&view==='trace'&&!!tr.data&&tr.key===trKey();
const trPosition=(i)=>Number.isInteger(i)&&i>=0&&i<(isCausal(c)?r+1:nres());
const trName=i=>trPosition(i)?(!isCausal(c)&&i===r?'Mask '+(i+1):res(i)):'—';
const trLabel=i=>trPosition(i-tr.data.offset)?trName(i-tr.data.offset):tr.data.tokenLabels[i].replace(/[<>|]/g,'').toUpperCase();
const trScope=()=>tr.head<0?'All heads':'Head '+(tr.head+1);
const trShort=x=>Math.abs(x)>0&&Math.abs(x)<.001?x.toExponential(1):fmt(x,3);
const trFmt=(z,k=tr.metric)=>k==='projection'?signedValue(z,3):percent(z,2);
const trFull=(d,logits)=>softmax(logits,range(d.vocab.length),temp);
const trOrder=p=>range(p.length).sort((a,b)=>p[b]-p[a]);
const trDepth=k=>k===0?'Emb':'L'+k;
function resetTrace(){
 clearTimeout(tr.timer);cancelAnimationFrame(tr.raf);
 Object.assign(tr,{key:'',data:null,head:-1,from:null,focus:null,queued:null,testKey:'',test:null,ref:null,raf:0,hover:null,plot:'lens',metric:'share',vector:'state'});
 tr.cache.clear();tr.tests.clear();$('traceTab').hidden=!m.vocab;
 $('trHead').replaceChildren(option(-1,'All heads'),...range(c.heads).map(i=>option(i,'Head '+(i+1))));
 $('trMode').value=tr.metric;
 if(m.ref&&m.vocab){
  const g=gen;
  Promise.all([arr('median'),arr('frequency')]).then(([med,freq])=>{
    if(gen===g){tr.ref={med,freq};if(trReady())traceStructure()}
  }).catch(()=>{if(gen===g)tr.ref=null})
 }
}
function traceRequest(){
 if(view!=='trace'||!m?.vocab)return;
 const key=trKey();
 $('trHead').value=tr.head;
 $('trTo').textContent='→ '+trName(r)+'  ·  '+(index?'L'+index:'Emb');
 $('trSource').disabled=$('trSave').disabled=true;
 if(tr.data&&key===tr.key)return traceDisplay();
 clearTimeout(tr.timer);tr.queued=null;tr.data=null;tr.key=key;tr.test=null;tr.testKey='';
 $('trSource').replaceChildren();$('trContent').hidden=true;$('trWait').hidden=false;
 $('trWait').textContent='Reading '+(isCausal(c)?'the prefix through '+res(r):'position '+(r+1)+' with '+res(r)+' held out')+'…';
 $('bodyPanel').innerHTML=block('<small>Computing attention, values, MLP outputs and logits in one pass…</small>');
 if(tr.cache.has(key)){tr.data=tr.cache.get(key);return traceDisplay(true)}
 const request={site:r,which:tr.head,generation:gen};
 tr.timer=setTimeout(()=>{if(view==='trace'&&trKey()===key){tr.queued={request,key};tracePump()}},75)
}
async function tracePump(){
 if(tr.running||!tr.queued)return;
 const {key,request}=tr.queued;tr.queued=null;tr.running=true;
 try{
  const d=await post('matched',request);
  if(gen!==request.generation)return;
  if(d.site!==request.site||d.which!==request.which||d.sequence!==m.seq||d.revision!==c.rev||d.rows.length!==c.depth)throw Error('Context mismatch. Please rerun this trace.');
  tr.cache.set(key,d);
  const cap=clamp(Math.floor(700000/(c.depth*(c.width+c.ff+4*d.inputIds.length))),2,12);
  while(tr.cache.size>cap)tr.cache.delete(tr.cache.keys().next().value);
  if(view==='trace'&&key===trKey()){tr.data=d;tr.key=key;traceDisplay(true)}
 }catch(e){
  if(view==='trace'&&key===trKey()){
   tr.data=null; $('trContent').hidden=true;$('trWait').hidden=false;
   $('trWait').innerHTML=esc(e.message)+'<button id="trRetry">Retry live trace</button>';
   $('trRetry').onclick=()=>{tr.cache.delete(key);traceRequest()};
   $('bodyPanel').innerHTML=block('No valid measurements for this selection.');
  }
 }finally{tr.running=false;if(tr.queued)tracePump()}
}
function traceDisplay(fresh=false){
 const d=tr.data;
 if(!trReady())return;
 $('trContent').hidden=false;$('trWait').hidden=true;
 $('trSource').disabled=$('trSave').disabled=false;
 const n=d.causal?r+1:nres(),p=trFull(d,d.logits.at(-1)),order=trOrder(p);
 if(!trPosition(tr.from)){
  const top=trOrder(trRow().share).map(i=>i-d.offset).find(i=>trPosition(i)&&i!==r);
  tr.from=r===5&&m.seq===examples['Trp-cage']?2:(top??r)
 }
 if(fresh||$('trSource').options.length!==n){
   $('trSource').replaceChildren(...range(n).map(i=>option(i,trName(i))));
   tr.focus=d.observed&&d.vocab.includes(d.observed)?d.vocab.indexOf(d.observed):order[0]
 }
 if(tr.focus===null)tr.focus=order[0];
 $('trSource').value=tr.from;traceMarks();
 $('trTo').textContent='→ '+trName(r)+'  ·  '+trDepth(index);
 $('inspectTitle').textContent=d.causal?'Next-token readout':'Masked-site readout';
 const panel=$('bodyPanel'),prev=panel.scrollTop;
 const prompt=d.causal?'After '+res(r)+' → position '+d.targetPosition:'Position '+(r+1)+' · '+res(r)+' held out';
 panel.innerHTML=block(`<div class="line"><strong class="trFocus">${prompt}</strong></div>
  <div class="line"><small>All ${p.length} tokens</small><select id="trToken" aria-label="Token to follow in readout"></select></div>
  <div id="trBars"></div><div id="trStats"></div>
  <div class="thermo"><label for="trT">Temp (T)</label><input id="trT" type="range" min="0.1" max="2.5" step="0.05" value="${temp}"><button id="trReset" class="subtle thermoVal" title="Reset temperature">${fmt(temp,2)}</button></div>`)+
  block(`<div class="line"><b id="trTitle"></b><span id="trMethod"></span></div><div id="trNumbers"></div>
   <div id="trExplain"></div><div id="trStruct"></div>
   <div class="trActions"><button id="trTest" class="primary">Test message</button><button id="trEdge">Edge details</button></div>
   <div id="trResult" role="status" aria-live="polite"></div>`)+
  block(`<div class="line"><b>Explore further</b><button id="trContext">Input tokens</button></div>
    <div class="trActions"><button id="trPred">Predict</button><button id="trEmb">Embeddings</button><button id="tr3d">3D model</button></div>
    <small>Predict uses the same context by default. Embeddings and 3D model show the intact chain.</small><div id="trCheck"></div>`);
 $('trToken').replaceChildren(...d.vocab.map((v,i)=>option(i,'Track '+v)));
 $('trToken').value=tr.focus;
 $('trToken').onchange=e=>{tr.focus=+e.target.value;traceReadout()};
 $('trT').oninput=e=>{temp=+e.target.value;sampledId=null;traceReadout()};
 $('trReset').onclick=()=>{temp=1;sampledId=null;$('trT').value=1;traceReadout()};
 $('trTest').onclick=traceTest;
 $('trEdge').onclick=()=>{if(index)goEdge(tr.from,tr.head)};
 $('trPred').onclick=()=>{omit='none';task=isCausal(c)?'after':'mask';pView='site';scoreToken=d.vocab[tr.focus];$('alphabetMode').value='all';setView('predict')};
 $('trEmb').onclick=()=>setView('flow');$('tr3d').onclick=()=>setView('model');
 $('trContext').onclick=traceHelp;
 if(tr.testKey!==testKey()){tr.testKey=testKey();tr.test=tr.tests.get(tr.testKey)||null}
 $('trCheck').textContent='Max |error| · residual '+expo(d.residualError)+' · readout '+expo(d.readoutError);
 traceValues();traceReadout();drawTraceMap();panel.scrollTop=fresh?0:prev;
}
function traceValues(){
 if(!trReady())return;
 const d=tr.data,row=trRow(),j=trFrom(),i=d.readIndex;
 $('trTitle').textContent=index?trName(tr.from)+' → '+trName(r):'Input embedding';
 $('trMethod').textContent=index?'L'+index+' · '+trScope():'Layer 0';
 $('trNumbers').innerHTML=index?[['Attention',percent(row.attention[j],2)],['Msg. share',row.mass?percent(row.share[j],2):'—'],['Projection',signedValue(row.projection[j],3)]].map(([k,v])=>'<div><small>'+k+'</small><b>'+v+'</b></div>').join(''):'';
 const ids=range(d.inputIds.length),bound=ids.filter(t=>!trPosition(t-d.offset)),peers=ids.filter(t=>trPosition(t-d.offset)&&t!==i);
 const total=(a,ix)=>ix.reduce((s,t)=>s+a[t],0);
 const peak=k=>peers.slice().sort((x,y)=>row[k][y]-row[k][x])[0];
 const lead=peak('attention'),winner=peak('share');
 const peakText=!row.mass?'Zero message mass.':peers.length&&row.share[winner]>0?
   lead===winner?trLabel(winner)+' leads other residues in both attention and message share.':
   trLabel(lead)+' leads other residues in attention. '+trLabel(winner)+' sends the largest projected message among them.':'No other residue contributes at this site.';
 $('trExplain').innerHTML=index?esc(peakText)+'<br><b>Self</b> '+percent(row.share[i])+' · <b>Boundary</b> '+percent(total(row.share,bound))+' of message norm.':
 'The first column is the input residual. Pick a numbered block to inspect its incoming messages.';
 $('trTest').disabled=!index||tr.testBusy;$('trEdge').disabled=!index;
 $('trTest').textContent=tr.testBusy?'Testing…':tr.test?'Repeat test':'Test message';
 traceStructure();
}
// Coordinate inset, projected from the first experimental conformer, with depth sorting.
function drawTraceBackbone(el,dist,fraction,med,gap){
 const summary=document.createElement('span'),btn=document.createElement('button');
 btn.className='plain';btn.title='Inspect the pair on the intact chain in Contacts';
 btn.setAttribute('aria-label',btn.title);
 const cv=document.createElement('canvas');cv.width=184;cv.height=132;btn.append(cv);
 const g=cv.getContext('2d');g.scale(2,2);
 const label=document.createElement('strong');
 label.textContent=m.ref.pdb+' · '+fmt(dist,1)+' Å · '+round(fraction*m.ref.count)+'/'+m.ref.count+' contacts';
 summary.append(label,document.createElement('br'),document.createTextNode(med===null?'No other pair at this separation.':'Other pairs '+gap+' apart · median '+fmt(med,1)+' Å'));
 el.replaceChildren(btn,summary);
 btn.onclick=()=>{pause();selectedPair=[r,tr.from];$('sep').value='1';setView('contacts')};
 const xyz=m.ref.ca;
 // Face the sender-query segment toward the viewer's horizontal axis.
 const diff=(a,b)=>a.map((v,i)=>v-b[i]),dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 const unit=a=>a.map(v=>v/Math.max(1.e-12,Math.hypot(...a)));
 const ex=unit(diff(xyz[r],xyz[tr.from]));
 const trial=Math.abs(ex[1])<.9?[0,1,0]:[0,0,1];
 const ey=unit(diff(trial,ex.map(v=>v*dot(ex,trial))));
 const ez=ex.map((_,i)=>ex[(i+1)%3]*ey[(i+2)%3]-ex[(i+2)%3]*ey[(i+1)%3]);
 const pos=xyz.map(v=>[dot(v,ex),dot(v,ey),dot(v,ez)]);
 const lo=[0,1,2].map(i=>Math.min(...pos.map(p=>p[i]))),hi=[0,1,2].map(i=>Math.max(...pos.map(p=>p[i])));
 const scale=Math.min(78/Math.max(.01,hi[0]-lo[0]),51/Math.max(.01,hi[1]-lo[1]));
 const P=pos.map(([x,y,z])=>[46+scale*(x-(lo[0]+hi[0])/2),33+scale*(y-(lo[1]+hi[1])/2),(z-lo[2])/Math.max(.001,hi[2]-lo[2])]);
 function stroke(a,b,color,w){g.beginPath();g.moveTo(...P[a].slice(0,2));g.lineTo(...P[b].slice(0,2));g.strokeStyle=color;g.lineWidth=w;g.stroke()}
 g.lineCap='round';
 range(P.length-1).sort((a,b)=>P[a][2]+P[a+1][2]-P[b][2]-P[b+1][2]).forEach(i=>{
  const z=(P[i][2]+P[i+1][2])/2;
  stroke(i,i+1,mix('#415972','#cae2f6',z),xyz.length>45?.6+1.1*z:1.55+1.5*z)
 });
 g.setLineDash([2,2]);stroke(tr.from,r,'#faf6e9',1);g.setLineDash([]);
 for(const i of [tr.from,r]){
  g.fillStyle=i===r?sea:gold;g.beginPath();g.arc(...P[i].slice(0,2),3.7,0,Math.PI*2);g.fill();g.strokeStyle='#101925';g.lineWidth=1;g.stroke()
 }
}

function traceMarks(){
 const buttons=$('residues').children;
 for(let a=0;a<buttons.length;a++){
  buttons[a].classList.toggle('trSender',view==='trace'&&tr.from===a&&a!==r);
  buttons[a].classList.toggle('trFuture',view==='trace'&&isCausal(c)&&a>r)
 }
}
function traceStructure(){
 const el=$('trStruct');if(!el)return;
 el.textContent='';
 if(!tr.ref||!m.ref||tr.from===r||!index)return;
 const n=nres(),gap=Math.abs(tr.from-r),key=tr.from*n+r;
 const dist=tr.ref.med[key],f=tr.ref.freq[key];
 if(!Number.isFinite(dist)||!Number.isFinite(f))return;
 const others=range(n-gap).filter(i=>i!==Math.min(tr.from,r)).map(i=>tr.ref.med[i*n+i+gap]).filter(Number.isFinite);
 const sorted=others.sort((a,b)=>a-b),mid=sorted.length>>1;
 const med=others.length?(sorted[mid]+sorted[(sorted.length-1)>>1])/2:null;
 drawTraceBackbone(el,dist,f,med,gap);
 el.title='Click to open Contacts. First Cα backbone, intact structure. Gold sender to mint query. Cβ (Gly Cα) distance < 8 Å. Median over conformers, then across other pairs at this exact gap. Descriptive only.';
}
function traceReadout(){
 if(!trReady()||!$('trBars'))return;
 const d=tr.data,p=trFull(d,d.logits.at(-1)),order=trOrder(p),rank=order.indexOf(tr.focus)+1;
 const ids=order.slice(0,4);if(!ids.includes(tr.focus))ids[3]=tr.focus;
 $('trBars').innerHTML=ids.map(i=>`<div class="trProb ${i===tr.focus?'trFocusBar':''}" title="${esc(d.vocab[i])} · rank ${order.indexOf(i)+1} · ${percent(p[i],5)}"><span>${esc(d.vocab[i])}</span><b><i style="width:${100*p[i]/p[order[0]]}%"></i></b><strong>${percent(p[i],2)}</strong></div>`).join('');
 $('trStats').textContent='Rank '+rank+' for '+d.vocab[tr.focus]+' · entropy '+fmt(entropy(p),2)+' bits';
 $('trReset').textContent=fmt(temp,2);traceTestResult();drawTracePlot()
}
function traceTestResult(){
 if(!trReady()||!$('trResult'))return;
 const el=$('trResult'),q=tr.test,d=tr.data,k=tr.focus;
 if(!index){el.textContent='';return}
 if(!q||tr.testKey!==testKey()){
  el.innerHTML='<p>'+(tr.testBusy?'Comparing forward passes…':c.kind==='progen'?'Remove this message and measure the final probability shift.':'Remove this message, then repeat with the local MLP output held fixed.')+'</p>';return
 }
 const prob=x=>trFull(d,x),base=prob(q.baseline),cut=prob(q.removed),held=q.replay?prob(q.replay.heldLogits):null;
 const line=(name,v)=>'<tr><td>'+name+'</td><td>'+percent(v[k],3)+'</td><td>'+signedValue(100*(v[k]-base[k]),3)+'</td></tr>';
 const tiny=Math.max(...q.baseline.map((v,i)=>Math.abs(q.removed[i]-v)))<1.e-4;
 el.innerHTML=(tiny?'<p>Max |Δlogit| below 0.0001. Treat this small change cautiously.</p>':'')+`<div class="accent">Final P(${esc(d.vocab[k])}) · T ${fmt(temp,2)}</div><table><tr><th>Condition</th><th>P</th><th>Δ pp</th></tr>${line('Original',base)}${line('Removed',cut)}${held?line('Removed + held',held):''}</table>
 <p>Distribution shift · ${trShort(jsd(base,cut))} bits (JS).</p>`+
 (held?`<p>The local MLP response shifted P by <b>${signedValue(100*(cut[k]-held[k]),3)} pp</b> versus holding it fixed.</p><small>Sham max |Δlogit| ${expo(q.replay.shamMaxAbs)} · block error ${expo(q.replay.closureMaxAbs)}</small>`:'<p>Parallel branches have no serial MLP response within the block.</p>');
}
async function traceTest(){
 if(!trReady()||!index||tr.testBusy)return;
 pause();
 const d=tr.data,req={generation:gen,site:r,block:index,source:tr.from,which:tr.head},k=testKey();
 tr.testBusy=true;tr.test=null;tr.tests.delete(k);traceValues();traceTestResult();drawTracePlot();
 try{
  const q=await post(c.kind==='progen'?'edge':'replay',req);
  if(gen!==req.generation)return;
  const j=d.offset+req.source;
  if(JSON.stringify(q.inputIds)!==JSON.stringify(d.inputIds)||q.baseline.some((v,i)=>Math.abs(v-d.logits.at(-1)[i])>.0005)||
     Math.abs(q.norms[j]-d.rows[req.block-1].magnitude[j])>.0005+q.norms[j]*2e-4)throw Error('The control disagrees with this trace.');
  tr.tests.set(k,q);if(tr.tests.size>20)tr.tests.delete(tr.tests.keys().next().value);
  if(k===testKey()&&trReady()){tr.test=q;tr.testKey=k;tr.plot='effect'}
 }catch(e){if(k===testKey()&&trReady())toast(e.message,8000)}
 finally{tr.testBusy=false;if(trReady()){traceValues();traceTestResult();drawTracePlot();if(tr.test&&k===testKey())$('trResult').scrollIntoView({block:'nearest',behavior:reduceMotion.matches?'instant':'smooth'})}}
}
$('trSource').onchange=e=>{pause();tr.from=+e.target.value;traceDisplay()};
$('trHead').onchange=e=>{pause();tr.head=+e.target.value;traceRequest()};
$('trMode').onchange=e=>{tr.metric=e.target.value;drawTraceMap()};
$('trPlots').querySelectorAll('button').forEach(b=>b.onclick=()=>{tr.plot=b.dataset.tplot;drawTracePlot()});
$('trSave').onclick=()=>{
 if(!trReady())return;
 const k=tr.from*nres()+r;
 saveLocal('trace-'+res(r)+'-'+trDepth(index)+'.json',JSON.stringify({trace:tr.data,
   selection:{layer:index,sender:tr.from+1,trackedToken:tr.data.vocab[tr.focus],temperature:temp,support:'full vocabulary',metric:tr.metric},
   originalSequenceSHA256:m.sequenceSHA256,hardware:m.hardware,
   structure:tr.ref&&tr.from!==r?{pdb:m.ref.pdb,definition:m.ref.definition,models:m.ref.count,medianAngstrom:tr.ref.med[k],frequency:tr.ref.freq[k]}:null,
   intervention:tr.testKey===testKey()?tr.test:null},null,2))
};
function traceHelp(){
 if(!trReady())return guide();
 const d=tr.data;
 modal('Reading a prediction trace',`<p>${d.causal?'The last prefix residue reads the next token. Later sequence positions are absent.':'The highlighted residue is replaced by a mask before the forward pass. Both flanks remain visible.'} Input tokens in model order</p>
 <div id="trTokens">${d.tokenLabels.map((a,i)=>'<span class="'+(i===d.readIndex?'mask':i===trFrom()?'from':'')+'">'+esc(a)+'</span>').join('')}</div>
 <h3>Follow the arrows from left to right</h3>
 <p>One link goes from sender j in the previous state to the attention addition at query i. The new state also contains its residual and a position-local MLP update. The line through the query locates that position at successive depths. Consecutive links do not establish an end-to-end causal path. Click a sender dot or layer header. Use the sequence below to move the query.</p>
 <p><b>Attention</b> is the softmax weight, averaged for all heads or restricted to one head. <b>Message share</b> divides the norm of ∑ₕ Aₕᵢⱼ Wₒ,ₕ vₕⱼ by the sum of those norms across all tokens in the chosen head scope. Opposing directions can cancel. Boundaries remain in the denominator. The shared output bias enters once per block.</p>
 <p><b>Signed projection</b> is the dot product of a message with the unit direction of the whole block change at this site. Negative values oppose that update. Projection is zero by convention for a zero update. The Updates chart includes all heads, bias and MLP. Signed projections sum to the update norm within numerical precision.</p>
 <h3>Test one message</h3>
 <p>Only one projected message is subtracted at one query. Other attention weights stay fixed within the block. The ordinary pass lets the MLP respond. The held pass restores its original output at that query only. The sham restores it without removing a message. Later blocks run normally. The difference isolates sensitivity to that local response under this intervention. It is not a unique decomposition of the final prediction.</p>
 <p>The Effect chart compares the original and intervened readouts at the same query across depth. Token colors in the map show the sender in amber, the query in mint, boundary tokens in violet and other residues in blue. The thin swatches refer to amino acid class. In causal mode the dimmed suffix in the footer is excluded from all prediction calculations. Probability changes are in percentage points (pp). JS compares full token distributions in bits. Temperature rescales the output only. Bars are relative to the most probable token. Earlier readouts apply the final head to intermediate states and can be poorly calibrated. Only the last point is the model prediction.</p>
 <p>Reference distances use Cβ (Gly Cα) in the intact protein at the sender and query, including in prefix mode. A contact uses a strict 8 Å cutoff. Conformers are dependent and do not give independent samples. Model messages alone establish neither physical contact nor biological function.</p>
 <p>Maximum absolute errors · attention reconstruction ${expo(Math.max(...d.rows.map(q=>q.messageError)))} · branch balance ${expo(Math.max(...d.rows.map(q=>q.closure)))} · final readout ${expo(d.readoutError)}.</p>`)
}
$('trHelp').onclick=traceHelp;

// Render a bounded window of adjacent blocks. Only the pulse overlay is animated.
function traceCanvas(id){
 const el=$(id),ctx=canvasSize(el),w=el.clientWidth,h=el.clientHeight;
 const text=(s,x,y,fill='#a8bfd3',size=11,align='center',bold=false)=>{
  ctx.font=(bold?'600 ':'')+size+'px "Cascadia Mono", Consolas, monospace';ctx.textAlign=align;
  ctx.textBaseline='middle';ctx.fillStyle=fill;ctx.fillText(s,x,y)
 };
 const line=(x,y,X,Y,col,width=1)=>{ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(X,Y);ctx.lineWidth=width;ctx.strokeStyle=col;ctx.stroke()};
 const disk=(x,y,rad,col)=>{ctx.beginPath();ctx.arc(x,y,rad,0,Math.PI*2);ctx.fillStyle=col;ctx.fill()};
 const rect=(x,y,b,a,rad,col)=>{ctx.beginPath();ctx.roundRect(x,y,b,a,rad);ctx.fillStyle=col;ctx.fill()};
 return {el,ctx,w,h,text,line,disk,rect}
}
function drawTraceMap(){
 if(!trReady())return;
 const {el,ctx,w,h,text,line,disk,rect}=traceCanvas('trStream');
 if(w<100||h<80)return;
 const d=tr.data,metric=tr.metric,q=d.readIndex,src=trFrom(),last=d.rows.length,n=d.inputIds.length;
 const length=Math.min(last,Math.max(2,Math.floor((w-105)/75))),first=clamp(index-Math.ceil(length/2),0,last-length);
 const l=64,right=w-35,dx=(right-l)/length,x=k=>l+(k-first)*dx;
 const blockIds=range(length).map(i=>first+i+1),top=32,bt=h-30;
 const rowsMax=Math.max(6,Math.floor((bt-top)/10.0)+1);
 const weights=k=>d.rows[k-1][metric],vals=blockIds.map(k=>weights(k));
 const peak=Math.max(1.e-12,...vals.map(v=>Math.max(...v.map(Math.abs))));
 const select=[q,src,...range(n).filter(i=>!trPosition(i-d.offset))];
 const rank=range(n).sort((a,b)=>Math.max(...vals.map(v=>Math.abs(v[b])))-Math.max(...vals.map(v=>Math.abs(v[a]))));
 const shown=[...new Set([...select,...rank])].slice(0,rowsMax).sort((a,b)=>a-b);
 const scaleY=(bt-top)/Math.max(1,shown.length-1),slot=new Map(shown.map((t,i)=>[t,i])),y=t=>top+scaleY*slot.get(t);
 const hrow=clamp(scaleY*.86,7,18),firstX=x(first),lastX=x(first+length);
 const toColor=(z,i)=>metric==='projection'?(z<0?rose:sea):i===src?gold:i===q?sea:!trPosition(i-d.offset)?lilac:blue;
 const stageColor=k=>k===index?sea:'#879fb5';
 const selX=x(index);
 const stripe=ctx.createLinearGradient(0,22,0,h-19);
 stripe.addColorStop(0,'#1d524d52');stripe.addColorStop(1,'#18483e16');
 rect(selX-Math.min(27,dx*.36),2,Math.min(54,dx*.72),h-24,9,stripe);
 rect(3,y(q)-hrow/2,w-6,hrow,4,'#22584f55');
 if(src!==q)rect(3,y(src)-hrow/2,w-6,hrow,4,'#885f2635');
 for(let s=0;s<shown.length;s++){
  const t=shown[s],Y=y(t),focus=t===q||t===src,lab=trLabel(t).replace('Mask ','∗');
  if(s&&t>shown[s-1]+1)text('⋮',5,Y-scaleY*.5,'#97afbf',9);
  text(lab.length>6?lab.slice(0,5)+'…':lab,43,Y,t===q?sea:t===src?gold:!trPosition(t-d.offset)?lilac:'#b1c6d9',scaleY<12?10:11,'right',focus);
  if(!focus)line(l-5,Y,right+4,Y,'#21415a59',.6);
  if(trPosition(t-d.offset)&&t!==q)rect(48,Y-2,3,4,1,BIO[m.seq[t-d.offset]]?.col||'#8399aa')
 }
 for(let k=first;k<=first+length;k++){
   const X=x(k);
   text(k?'L'+k:'Emb',X,12,stageColor(k),12,'center',k===index);
   line(X,top-5,X,bt+5,k===index?'#4b948960':'#304c6577',1);
   if(k===first+length)continue;
   const val=weights(k+1)[src];
   text(trFmt(val),X+dx*.5,h-10,metric==='projection'?toColor(val,src):gold,dx<91?10:11);
 }
 if(first>0)text('‹',18,12,sea,17);
 if(first+length<last)text('›',w-10,12,sea,17);
 const active=[];
 tr.paths=[];
 for(const k of blockIds){
  const v=weights(k),from=x(k-1),to=x(k);
  const links=[...new Set([q,src,...range(n).sort((i,j)=>Math.abs(v[j])-Math.abs(v[i])).slice(0,6)])].filter(t=>slot.has(t));
  links.sort((a,b)=>(a===src?3:a===q?2:0)-(b===src?3:b===q?2:0)||Math.abs(v[a])-Math.abs(v[b]));
  active.push([k,links]);
  for(const t of links){
   const z=v[t],s=Math.sqrt(Math.abs(z)/peak),col=toColor(z,t),isSrc=t===src;
   if(!s)continue;
   const Y=y(t),Y2=y(q),cx=from+dx*.43,ex=to-dx*.43;
   ctx.beginPath();ctx.moveTo(from,Y);ctx.bezierCurveTo(cx,Y,ex,Y2,to,Y2);
   ctx.lineCap='round';ctx.lineWidth=.55+s*4.4;
   ctx.strokeStyle=col;ctx.globalAlpha=isSrc?.97:t===q?.76:clamp(.17+.49*s+(k===index?.13:0),0,.87);ctx.stroke();ctx.globalAlpha=1;
   tr.paths.push({k,t,from,to,Y,Y2,cx,ex,col,rad:isSrc?2.45:1.55,off:(k*.21+t*.33)%1});
  }
  for(const t of shown){
   const z=v[t],s=Math.sqrt(Math.abs(z)/peak);
   if(t!==q){
    const R=1.65+Math.min(3.2,scaleY*.21)*s;
    disk(from,y(t),R+.85,'#0b1722');disk(from,y(t),R,mix('#436078',toColor(z,t),s?(.25+.75*s):0));
    if(t===src){ctx.strokeStyle=gold;ctx.lineWidth=1.15;ctx.beginPath();ctx.arc(from,y(t),R+1.6,0,2*Math.PI);ctx.stroke()}
   }
  }
 }
 for(let k=first;k<=first+length;k++){
   const X=x(k),Y=y(q),f=k===index;
   if(f)disk(X,Y,9,'#69ecd238');
   disk(X,Y,f?6:4.7,'#0a1a29');disk(X,Y,f?4.7:3.3,sea);disk(X,Y,1.5,'#e1fff8');
 }
 // Links terminate at attention additions. The cyan markers locate the corresponding query state.
 text('→',lastX+17,y(q),sea,15);
 if(!tr.animation){
  for(const a of tr.paths){
   const u=.47,v=1-u;
   const X=v*v*v*a.from+3*u*v*v*a.cx+3*u*u*v*a.ex+u*u*u*a.to;
   const Y=(v*v*v+3*u*v*v)*a.Y+(3*u*u*v+u*u*u)*a.Y2;
   ctx.save();ctx.translate(X,Y);
   ctx.rotate(Math.atan2(6*u*v*(a.Y2-a.Y),3*(a.to-a.from)*(.43*(v*v+u*u)+.28*u*v)));
   ctx.beginPath();ctx.moveTo(3.6,0);ctx.lineTo(-2.2,-2.5);ctx.lineTo(-2.2,2.5);ctx.fillStyle=a.col;ctx.fill();ctx.restore()
  }
 }
 const cur=active.find(([k])=>k===trIndex());
 const visible=cur?cur[1].reduce((z,t)=>z+weights(cur[0])[t],0):0;
 $('trLegend').innerHTML=`<span style="color:${gold}">${esc(trName(tr.from))}</span> below each link · ${metric==='projection'?'teal + / rose − · L2 units':(index?percent(visible,1)+' drawn at L'+index:'input state')} · width ∝ √|value| · ${shown.length===n?'all '+n+' tokens':shown.length+'/'+n+' rows by peak |value|'} · strongest visible links + pair`;
 const pick=e=>{
  const K=clamp(Math.round((e.offsetX-l)/dx)+first,first,first+length);
  if(e.offsetY<23)return {k:K};
  if(e.offsetY>h-21)return {k:clamp(first+Math.floor((e.offsetX-l)/dx)+1,first+1,first+length),t:src};
  const s=clamp(round((e.offsetY-top)/scaleY),0,shown.length-1);
  // Hit-test actual cubic curves. Projecting the pointer to a row would give the wrong
  // sender where paths bend toward the query.
  if(e.offsetX>=l&&e.offsetX<lastX&&Math.abs(e.offsetX-x(K))>5){
   const b=first+1+Math.floor((e.offsetX-l)/dx);
   const p=(e.offsetX-x(b-1))/dx;
   let low=0,high=1;
   for(let z=0;z<12;z++){
    const u=(low+high)*.5,v=1-u;
    if(3*u*v*v*.43+3*u*u*v*.57+u*u*u<p)low=u;else high=u
   }
   const u=(low+high)*.5,v=1-u;
   let match=null,delta=6;
   for(const a of tr.paths){
    if(a.k!==b)continue;
    const err=Math.abs(e.offsetY-((v*v*v+3*u*v*v)*a.Y+(3*u*u*v+u*u*u)*a.Y2));
    if(err<delta){match=a.t;delta=err}
   }
   if(match!==null)return {k:b,t:match};
   return {k:b};
  }
  if(e.offsetX>=lastX-5)return {k:first+length};
  return {k:e.offsetX<l-9?trIndex():Math.min(first+length,K+1),t:shown[s]}
 };
 el.onpointermove=e=>{
   const {k,t}=pick(e);
   if(t===undefined)return tip(e,trDepth(k)+' · click to inspect');
   const row=d.rows[k-1];
   tip(e,trLabel(t)+' at '+trDepth(k-1)+' → '+trName(r)+' in L'+k+'\nAttention '+percent(row.attention[t],3)+' · share '+percent(row.share[t],3)+'\nMessage L2 '+trShort(row.magnitude[t])+' · projection '+signedValue(row.projection[t],4)+'\n'+(trPosition(t-d.offset)?'Click to select sender and block':'Tokenizer boundary · included in totals'));
 };
 el.onpointerleave=noTip;
 el.onclick=e=>{
   pause();noTip();const {k,t}=pick(e);
   if(t!==undefined&&trPosition(t-d.offset))tr.from=t-d.offset;
   setLayer(k)
 };
 $('trMove').innerHTML='<i>'+svg(tr.animation?'pause':'play')+'</i>';
 $('trMove').title=tr.animation?'Pause link animation':'Animate link direction';
 canvasSize($('trPulse'));startTracePulse()
}
function startTracePulse(){
 if(!tr.raf&&tr.animation&&trReady()&&!document.hidden)tr.raf=requestAnimationFrame(tracePulse)
}
function tracePulse(t){
 tr.raf=0;if(!tr.animation||!trReady()||document.hidden||closedApp)return;
 if(document.querySelector('dialog[open]'))return;
 if(t-tr.frame>=24){
  tr.frame=t;
  const el=$('trPulse'),ctx=el.getContext('2d');ctx.clearRect(0,0,el.clientWidth,el.clientHeight);
  for(const p of tr.paths){
   const u=(t/2050+p.off)%1,v=1-u;
   const X=v*v*v*p.from+3*u*v*v*p.cx+3*u*u*v*p.ex+u*u*u*p.to;
   const Y=(v*v*v+3*u*v*v)*p.Y+(3*u*u*v+u*u*u)*p.Y2;
   ctx.globalAlpha=Math.sin(Math.PI*u)*.94;
   ctx.beginPath();ctx.arc(X,Y,p.rad,0,Math.PI*2);ctx.fillStyle=p.col;ctx.fill()
  }ctx.globalAlpha=1;
 }startTracePulse()
}
$('trMove').onclick=()=>{tr.animation=!tr.animation;drawTraceMap()};
document.addEventListener('visibilitychange',startTracePulse);
document.addEventListener('close',startTracePulse,true);

function drawTracePlot(){
 if(!trReady())return;
 const {el,ctx,w,h,text,line,disk,rect}=traceCanvas('trPlot');
 if(w<60||h<40)return;
 const d=tr.data,f=tr.focus,depth=d.rows.length,ids=range(depth+1);
 const left=48,right=w-22,dx=(right-left)/depth,X=k=>left+dx*k,bt=h-18,top=10;
 $('trEffect').hidden=!tr.test||tr.testKey!==testKey();
 if(tr.plot==='effect'&&$('trEffect').hidden)tr.plot='lens';
 $('trPlots').querySelectorAll('button').forEach(b=>b.classList.toggle('active',b.dataset.tplot===tr.plot));
 const ticks=(start=0)=>{
  for(let k=start;k<=depth;k++)if(k===index||dx>33||k%Math.ceil(36/dx)===0)text(trDepth(k),X(k),h-6,k===index?sea:'#92abbe',10,'center',k===index)
 };
 const pick=e=>clamp(round((e.offsetX-left)/dx),tr.plot==='balance'?1:0,depth);
 el.onpointerleave=noTip;el.onclick=e=>{pause();noTip();setLayer(pick(e))};
 if(tr.plot==='effect'){
  const q=tr.test,values=q.depthScores;
  // Compute deltas with the intervention run's own baseline to control for rounding.
  const prob=logits=>trFull(d,logits)[f],diff=path=>path.map((ls,k)=>100*(prob(ls)-prob(values.baseline[k])));
  const a=diff(values.removed),b=values.held?diff(values.held):null;
  const peak=Math.max(1.e-9,...a.map(Math.abs),...(b||[]).map(Math.abs));
  const mid=(top+bt)*.5,Y=v=>mid-.46*(bt-top)*v/peak;
  $('trPlotTitle').textContent='Δ P('+d.vocab[f]+') · removal at L'+q.block+' · pp';
  $('trNote').innerHTML='<span style="color:'+gold+'">Removed</span>'+(b?' · <span style="color:'+lilac+'">Removed + original MLP</span>':'')+' · relative to baseline. Earlier points use the logit lens. Only the endpoint is a prediction.';
  const digits=peak<.01?4:peak<1?3:2;
  for(const z of [-peak,0,peak]){
   const y=Y(z);line(left,y,right,y,z?'#263c4f':'#517086',.8);
   text(z===0?'0':peak<.0001?z.toExponential(0):fmt(z,digits),left-5,y,'#b3c6d9',10,'right')
  }
  rect(X(q.block)-6,top,12,bt-top,3,'#e1ba7528');
  const paint=(v,col,dash)=>{
    ctx.setLineDash(dash);
    for(let i=1;i<=depth;i++)line(X(i-1),Y(v[i-1]),X(i),Y(v[i]),i<q.block?'#788e9d':col,1.8);
    ctx.setLineDash([]);
    for(let i=q.block;i<=depth;i++){
     disk(X(i),Y(v[i]),i===depth?4:3,col);
     if(i!==depth)disk(X(i),Y(v[i]),1.4,'#0c1826')
    }
  };
  if(b)paint(b,lilac,[5,3]);paint(a,gold,[]);ticks();
  el.onclick=null;
  el.onpointermove=e=>{
   const k=pick(e);
   tip(e,trDepth(k)+(k===depth?' · actual readout':' · lens')+'\nRemoved '+signedValue(a[k],5)+' pp'+(b?'\nRemoved + held '+signedValue(b[k],5)+' pp\nDifference '+signedValue(a[k]-b[k],5)+' pp':''))
  }
 }else if(tr.plot==='lens'){

  const p=d.logits.map(v=>trFull(d,v)[f]),mx=Math.min(1,Math.max(...p,1.e-9)*1.12),Y=v=>bt-(bt-top)*v/mx;
  $('trPlotTitle').textContent='P('+d.vocab[f]+') by depth  ·  '+percent(p[index],2)+' at '+trDepth(index);
  $('trNote').textContent='Earlier points use the final head as a logit lens. The filled endpoint is the actual prediction.';
  for(const a of [0,.5,1]){
    const y=Y(a*mx);line(left,y,right,y,'#2a4155',.7);text(percent(a*mx,mx<.02?2:1),left-6,y,'#9bafc0',10,'right')
  }
  const g=ctx.createLinearGradient(0,top,0,bt);g.addColorStop(0,'#5ee6ce48');g.addColorStop(1,'#5ee6ce04');
  ctx.beginPath();ctx.moveTo(left,bt);ids.forEach(k=>ctx.lineTo(X(k),Y(p[k])));ctx.lineTo(right,bt);ctx.fillStyle=g;ctx.fill();
  line(X(index),top,X(index),bt,'#68dccf7a',1);
  for(let i=1;i<=depth;i++)line(X(i-1),Y(p[i-1]),X(i),Y(p[i]),sea,1.8);
  ids.forEach(k=>{
    const x=X(k),y=Y(p[k]);disk(x,y,k===index?5:3.4,k===index?gold:sea);
    if(k!==depth)disk(x,y,k===index?2.6:1.9,'#0c1826')
  });ticks();
  el.onpointermove=e=>{
    const k=pick(e);
    const mid=d.midLogits&&k?trFull(d,d.midLogits[k-1])[f]:null;
    tip(e,trDepth(k)+' · '+d.vocab[f]+' '+percent(p[k],4)+(k===depth?' (final)':' (lens)')+(mid===null?'':'\nAfter attention '+percent(mid,4)+' · after MLP '+percent(p[k],4)))
  }
 }else if(tr.plot==='balance'){
  const terms=d.rows.map(t=>[t.projection.reduce((a,b)=>a+b,0)+t.otherHeadsProjection+t.biasProjection,t.mlpProjection,t.updateL2]);
  const mx=Math.max(1.e-9,...terms.flat().map(Math.abs)),mid=(bt+top)*.5,Y=v=>mid-v*(bt-top)/2/mx;
  $('trPlotTitle').textContent='Signed block updates · all heads';
  $('trNote').innerHTML='<span style="color:'+blue+'">Attention + bias</span> and <span style="color:'+lilac+'">MLP</span> project onto the net change. Their sum gives <span style="color:'+gold+'">◆ Δ L2</span>.';
  line(left,mid,right,mid,'#476076');
  for(const a of [-1,0,1])text(fmt(mx*a,1),left-6,Y(mx*a),'#9bafc0',10,'right');
  for(const [a,values] of terms.entries()){
   const x=X(a+1),bw=Math.min(15,dx*.3);
   if(a+1===index)rect(x-bw*1.35,top,bw*2.7,bt-top,3,'#9dd2ff13');
   [blue,lilac].forEach((col,i)=>rect(x+(i-1)*bw,Math.min(Y(values[i]),mid),Math.max(1,bw-1),Math.abs(Y(values[i])-mid),1,col));
   ctx.save();ctx.translate(x,Y(values[2]));ctx.rotate(Math.PI/4);rect(-3,-3,6,6,.5,gold);ctx.restore()
  }ticks(1);
  el.onpointermove=e=>{
   const k=pick(e),z=terms[k-1];tip(e,'L'+k+' · signed L2 units\nAttention + bias '+signedValue(z[0],4)+'\nMLP '+signedValue(z[1],4)+'\nNet change '+trShort(z[2])+' · error '+expo(d.rows[k-1].closure))
  }
 }else{
  const arrs=[['State',d.residuals[index]],...(index&&d.mlpChannels.length?[['MLP',d.mlpChannels[index-1]]]:[])];
  const dh=(h-4)/arrs.length;
  $('trPlotTitle').textContent=trDepth(index)+' · '+trName(r)+' channels';
  $('trNote').textContent='Signed values · mint + / rose −. Each pixel bin shows its largest absolute value. Hover for channel ID.';
  const bins=[];
  for(const [a,[label,v]] of arrs.entries()){
    const n=Math.min(v.length,Math.floor(w-53)),dx=(w-53)/n,cy=a*dh+dh*.5,mx=Math.max(1.e-10,...v.map(Math.abs));
    const b=[];bins.push(b);text(label,0,cy,'#d2dee7',11,'left');line(48,cy,w-5,cy,'#4e687f');
    for(let i=0;i<n;i++){
     let k=Math.floor(i*v.length/n),end=Math.floor((i+1)*v.length/n);
     for(let j=k+1;j<end;j++)if(Math.abs(v[j])>Math.abs(v[k]))k=j;
     const z=v[k],delta=z/mx*(dh*.47);ctx.fillStyle=z>0?sea:rose;
     ctx.fillRect(48+i*dx,cy,Math.max(1,dx*.8),-delta);b.push(k)
    }
  }
  el.onclick=null;
  el.onpointermove=e=>{
   const a=clamp(Math.floor(e.offsetY/dh),0,bins.length-1),b=bins[a],k=b[clamp(Math.floor((e.offsetX-48)*b.length/(w-53)),0,b.length-1)];
   tip(e,arrs[a][0]+' '+(k+1)+' / '+arrs[a][1].length+' · '+signedValue(arrs[a][1][k],6))
  }
 }
}


function updateViewMenu(){
 const nav=$('nav');$('navMore').hidden=true;
 $('navMore').hidden=nav.scrollWidth<=nav.clientWidth+1;
}
$('navMore').onclick=()=>{
 if(!m)return;
 modal('Explorer views','<div id="viewList"></div>');
 for(const b of $('nav').children){
  if(b.hidden)continue;
  const btn=document.createElement('button');btn.innerHTML=b.innerHTML;
  btn.onclick=()=>{$('modal').close();setView(b.dataset.view)};
  $('viewList').append(btn);
 }
};
window.addEventListener('resize',updateViewMenu);

boot().catch(e=>toast(e.message,15000));
