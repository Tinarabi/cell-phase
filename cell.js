'use strict';
// Complex numbers as [real, imaginary].
const cis = x=>[Math.cos(x),Math.sin(x)];
const scale = ([x,y],s)=>[x*s,y*s];
const product = ([x,y],[a,b])=>[x*a-y*b,x*b+y*a];
const conjugate = ([x,y])=>[x,-y];
const off = (k,t)=>[1+t*Math.cos(k),-t*Math.sin(k)];
// exp(iπq) and 1 + t exp(-iπq) for |q| < 2. Past the half zone they are written with the
// signed distance 1 - |q| from the zone end, which is exact, so that nothing cancels against π.
const turn = q=>{
  const d=(1-Math.abs(q))*Math.PI;
  return Math.abs(q)<=.5?cis(q*Math.PI):[-Math.cos(d),Math.sign(q)*Math.sin(d)];
};
function element(q,t){
  if(Math.abs(q)<=.5)return off(q*Math.PI,t);
  const half=Math.sin((1-Math.abs(q))*Math.PI/2);
  return [(1-t)+2*t*half*half,-t*turn(q)[1]];
}
// Upper bound on the change of the gap when both inputs move by one rounding step, for |q| <= 2.
const tolerance = t=>2*(1+Math.PI)*Number.EPSILON*Math.max(1,t);
function solve(q,t,s){
  if(![q,t].every(Number.isFinite)||t<0||![0,1].includes(s)) throw Error('Invalid inputs');
  const zone=q%2;
  const k=zone*Math.PI, h=element(zone,t), moved=s?product(h,turn(zone)):h, energy=Math.hypot(...h);
  const gap=2*energy, limit=tolerance(t);
  const status=gap===0?'degenerate':gap<=limit?'unresolved':'resolved';
  const numerical={status,rank:status==='resolved'?1:2,gap,tolerance:limit};
  const a=[Math.SQRT1_2,0];
  const zero=[0,0], one=[1,0], half=[.5,0];
  if(numerical.rank===2) return {q,t,s,h,moved,energy,original:null,changed:null,
    before:null,after:null,projector:[[one,zero],[zero,one]],numerical};
  const b=z=>scale(conjugate(z),-Math.SQRT1_2/energy);
  const original=b(h),changed=b(moved),p=scale(moved,-.5/energy);
  function reconstruct(v,shift){
    return [-2,-1,0,1,2].map(j=>[a,v].map((c,i)=>
      scale(product(c,cis((j+i*shift)*k)),1/Math.sqrt(5))));
  }
  return {q,t,s,h,moved,energy,original,changed,projector:[[half,p],[conjugate(p),half]],
    before:reconstruct(original,0),after:reconstruct(changed,s),numerical};
}
if(typeof process!=='undefined' && process.argv[2]!=='--build'){
  const rows=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
  console.log(JSON.stringify(rows.map(args=>solve(...args))));
}
const ink='#172e44',warm='#b44019',cool='#166863',muted='#576b7e';
const fmt=x=>(Math.abs(x)<.0005?0:x).toFixed(3);
// Values below the three displayed decimals keep their size instead of reading 0.000.
const sci=x=>{
  if(x===0)return '0';
  const [m,e]=Math.abs(x).toExponential(1).split('e');
  return (x<0?'−':'')+m+'×10'+[...String(+e)].map(c=>c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[c]).join('');
};
const amount=x=>x!==0&&Math.abs(x)<.0005?sci(x):fmt(x);
const ratio=t=>t!==1&&Math.abs(t-1)<.0005?'1 '+(t>1?'+ ':'− ')+sci(Math.abs(t-1)):fmt(t);
const entry=(z,r)=>r.energy===0||r.energy>=.0005?complex(z):
  sci(z[0])+(z[1]<0?' − ':' + ')+sci(Math.abs(z[1]))+'i';
const phase=z=>Math.atan2(z[1],z[0])/Math.PI;
const complex=([x,y])=>fmt(x)+(y<-.0005?' − ':' + ')+fmt(Math.abs(y))+'i';
function error(r){
  if(!r.before)return null;
  const left=r.before.flat(2),right=r.after.flat(2);
  return Math.max(...left.map((x,i)=>Math.abs(x-right[i])));
}
function draw(r){
  let g='';
  function line(x,y,a,b,color,width=1,dash=''){
    g+='<line x1="'+x+'" y1="'+y+'" x2="'+a+'" y2="'+b+'" stroke="'+color+
       '" stroke-width="'+width+'" stroke-dasharray="'+(dash||'none')+'"/>';
  }
  function dot(x,y,rad,fill){
    g+='<circle cx="'+x+'" cy="'+y+'" r="'+rad+'" fill="'+fill+'"/>';
  }
  function label(x,y,text,color=ink,size=16,weight=400){
    g+='<text x="'+x+'" y="'+y+'" text-anchor="middle" fill="'+color+'" font-size="'+size+
      '" font-weight="'+weight+'">'+text+'</text>';
  }
  const sq=['₋₂','₋₁','₀','₁','₂'];
  label(360,28,'Physical sites fixed    /    cell 0 shaded    /    ka = '+fmt(r.q)+'π',ink,18,600);
  const x0=330-r.s*65;
  g+='<rect x="'+(x0-39)+'" y="46" width="130" height="74" rx="8" fill="#fbe8c6"/>';
  for(let i=0;i<5;i++){
    const x=70+i*130;
    line(x,77,x+52,77,ink,3);
    if(i<4&&r.t>0)line(x+52,77,x+130,77,muted,1+2*r.t,'6 4');
    dot(x,77,9,cool);dot(x+52,77,9,warm);
    label(x,108,'A'+sq[i],cool,16,600);label(x+52,108,'B'+sq[i],warm,16,600);
  }
  label(360,145,'Solid  t₁ = 1      /      Dashed  t₂ = '+ratio(r.t)+'      /      shift  s = '+r.s,muted);
  line(42,160,678,160,'#c7d1da');
  [r.h,r.moved].forEach((z,i)=>{
    const x=180+i*360,c=i?warm:cool,b=i?r.changed:r.original;
    label(x,190,i?'Relabeled basis':'Reference basis',c,19,600);
    const top=209,bot=264;
    for(const sign of [-1,1]){
      const u=x+sign*142;
      line(u,top,u,bot,ink,2);line(u,top,u-sign*8,top,ink,2);line(u,bot,u-sign*8,bot,ink,2);
    }
    label(x-100,231,'0');label(x+44,231,entry(z,r));
    label(x-44,255,entry(conjugate(z),r));label(x+100,255,'0');
    g+='<circle cx="'+x+'" cy="342" r="52" stroke="#9eacb4" fill="none"/>';
    line(x-65,342,x+65,342,'#9eacb4');line(x,277,x,407,'#9eacb4');
    label(x+77,347,'Re',muted,13);label(x+17,291,'Im',muted,13);
    if(b){
      const u=x+52*Math.SQRT2*b[0],v=342-52*Math.SQRT2*b[1];
      line(x,342,u,v,c,4);dot(u,v,6,c);
      label(x,426,'arg cB = '+fmt(phase(b))+'π',c,18,600);
    }else label(x,426,(r.energy===0?'Degenerate':'Unresolved')+' · rank 2 · P = I',c,18,600);
  });
  line(42,446,678,446,'#c7d1da');
  label(360,476,'Both conventions    /    E = ±'+amount(r.energy)+' t₁',ink,18,600);
  const X=q=>360+q*270,Y=e=>584-e*28;
  line(90,584,630,584,'#acb8c0');
  line(360,495,360,673,'#acb8c0');
  for(const sign of [1,-1]){
    let path='';
    for(let i=-100;i<=100;i++){
      const e=Math.hypot(...off(i*Math.PI/100,r.t));
      path+=(i===-100?'M':'L')+X(i/100)+' '+Y(sign*e);
    }
    g+='<path d="'+path+'" stroke="'+ink+'" fill="none" stroke-width="2.5"/>';
    dot(X(r.q),Y(sign*r.energy),6,warm);
    label(57,Y(sign*3)+5,sign*3,muted,14);
  }
  line(X(r.q),495,X(r.q),673,warm,1,'4 4');
  label(90,696,'−π');label(360,696,'ka = 0');label(630,696,'π');
  return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 720 720" role="img" aria-label="Fixed chain, two Hamiltonians, '+(r.changed?'lower-band B phases':'no single-band phase')+' and invariant dispersion" font-family="sans-serif"><rect width="720" height="720" fill="#fff"/>'+g+'</svg>';
}
// The same bands drawn for a narrow screen, so that the labels stay readable.
function bands(r){
  const X=q=>180+q*135,Y=e=>112-e*28;
  const text=(x,y,t,c=muted)=>'<text x="'+x+'" y="'+y+'" text-anchor="middle" fill="'+c+'">'+t+'</text>';
  let g='<path d="M45 112H315M180 24V200" stroke="#acb8c0"/>';
  for(const sign of [1,-1]){
    let path='';
    for(let i=-100;i<=100;i++)path+=(i===-100?'M':'L')+X(i/100).toFixed(1)+' '+Y(sign*Math.hypot(...off(i*Math.PI/100,r.t))).toFixed(1);
    g+='<path d="'+path+'" stroke="'+ink+'" fill="none" stroke-width="2.5"/>';
    g+='<circle cx="'+X(r.q)+'" cy="'+Y(sign*r.energy)+'" r="6" fill="'+warm+'"/>'+text(24,Y(sign*3)+6,sign>0?'3':'−3');
  }
  g+='<path d="M'+X(r.q)+' 24V200" stroke="'+warm+'" stroke-dasharray="4 4"/>';
  return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 360 224" role="img" aria-label="Band energies in units of t1" font-family="sans-serif" font-size="16">'+
    g+text(45,218,'−π')+text(180,218,'ka = 0')+text(315,218,'π')+'</svg>';
}
const initial=solve(.5,1.6,1);
// The opening state keeps the fields it was first published with.
const opening={...initial,numerical:undefined};
if(typeof process!=='undefined'&&process.argv[2]==='--build'){
  const fs=require('node:fs');
  fs.writeFileSync('chain.svg',draw(initial)+'\n');
  fs.writeFileSync('state.json',JSON.stringify(opening,null,2)+'\n');
}
if(typeof document!=='undefined'){
  const el=id=>document.getElementById(id);
  // Hopping ratios closer to one than a slider step, all at ka = π.
  const close={small:1+1e-12,step:1+Number.EPSILON,closed:1};
  function refresh(){
    const exact=close[el('close').value];
    const r=solve(+el('q').value,exact??+el('t').value,+el('s').value);
    el('plot').innerHTML=draw(r);
    const panel=(name,box)=>{
      const svg=el('plot').firstElementChild.cloneNode(true);
      svg.setAttribute('viewBox',box);
      svg.setAttribute('aria-label',name);
      return svg;
    };
    el('mobile').replaceChildren(panel('Central physical sites','175 40 370 86'),
      panel('Reference matrix and phase','0 164 360 278'),
      panel('Relabeled matrix and phase','360 164 360 278'),
      Object.assign(document.createElement('p'),{textContent:'Both conventions  E = ±'+amount(r.energy)+' t₁'}),
      new DOMParser().parseFromString(bands(r),'image/svg+xml').documentElement);
    el('mobile').prepend(Object.assign(document.createElement('p'),
      {textContent:'Physical sites. Cell 0 is shaded. Solid bonds t₁ = 1, dashed bonds t₂ = '+ratio(r.t)+'.'}));
    const back=product(r.moved,cis(-r.s*r.q*Math.PI));
    const residual=Math.hypot(back[0]-r.h[0],back[1]-r.h[1]);
    let check='Matrix |h′ exp(−iksa) − h| = '+residual.toExponential(1);
    if(r.before){
      const overlap=r.before.flat().reduce((z,v,i)=>{
        const u=product(conjugate(v),r.after.flat()[i]);
        return [z[0]+u[0],z[1]+u[1]];
      },[0,0]);
      const missing=Math.hypot(...r.changed.map((x,i)=>x-r.original[i]))/Math.sqrt(5);
      check+=' · Site overlap '+Math.hypot(...overlap).toFixed(6)
        +' · B₀ error without the site phase '+fmt(missing);
    }else check+=' · Rank 2, no single-band overlap';
    el('checks').textContent=check;
    el('export').hidden=false;
    el('export').href='data:application/json;charset=utf-8,'+encodeURIComponent(JSON.stringify(r,null,2));
    el('qval').textContent=fmt(r.q)+'π';
    el('tval').textContent=ratio(r.t);
    el('sval').textContent=r.s;
    el('readout').textContent=r.before?
      'B phase '+fmt(phase(r.original))+'π → '+fmt(phase(r.changed))+'π. Largest component discrepancy '+error(r).toExponential(2)+'.':
      r.energy===0?'Closed gap. The full two-dimensional projector is I. Individual phases are undefined.':
      'Unresolved gap. It is not zero, but it is within the tolerance set by rounding of the inputs. No single-band phase is shown.';
    const n=r.numerical;
    el('gap').textContent='Gap '+amount(n.gap)+' t₁, tolerance '+sci(n.tolerance)+' t₁. '+
      {resolved:'Resolved',unresolved:'Unresolved',degenerate:'Degenerate'}[n.status]+
      (n.rank===1?': the lower band is a rank 1 subspace.':': only the rank 2 subspace is reported.');
    el('sites').innerHTML=r.before?r.before.map((pair,j)=>pair.map((z,i)=>
       '<tr><td>'+('AB'[i])+(j-2)+'</td><td>'+complex(z)+'</td><td>'+complex(r.after[j][i])+'</td></tr>').join('')).join(''):'';
    el('table').hidden=!r.before;
  }
  el('s').oninput=refresh;
  for(const key of ['q','t'])el(key).oninput=()=>{el('close').value='';refresh();};
  el('close').onchange=()=>{
    if(el('close').value)for(const key of ['q','t'])el(key).value=1;
    refresh();
  };
  el('reset').onclick=()=>{
    for(const key of ['q','t','s'])el(key).value=initial[key];
    el('close').value='';
    document.querySelectorAll('details').forEach(node=>node.open=false);
    refresh();
  };
  if(location.protocol==='file:')
    document.querySelector('a[href="state.json"]').href='data:application/json;charset=utf-8,'+encodeURIComponent(JSON.stringify(opening,null,2)+'\n');
  refresh();
}
