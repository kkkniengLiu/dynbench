'use strict';
const one=s=>document.querySelector(s), many=s=>Array.from(document.querySelectorAll(s));
const cn=document.documentElement.lang==='zh-CN';
const normalized=s=>s.normalize('NFKD').toLowerCase().replace(/[^a-z0-9\u4e00-\u9fff]/g,'');
const search=one('#search');
if(search){
 let group='all';
 const rows=many('.entry'),filters=many('.flist button');
 function redraw(){
  const terms=search.value.trim().split(/\s+/).map(normalized).filter(Boolean);
  const total=rows.filter(el=>{
   const show=(group==='all'||el.dataset.types.split(' ').includes(group))&&terms.every(w=>normalized(el.dataset.find).includes(w));
   el.hidden=!show;
   const variants=JSON.parse(el.dataset.variants).filter(v=>terms.every(w=>normalized(v[1]).includes(w)));
   if(terms.length&&variants.length===1)el.hash=variants[0][0];
   else el.hash='';
   return show
  }).length;
  filters.forEach(b=>b.setAttribute('aria-pressed',b.dataset.tag===group));
  one('#shown').textContent=total+' / '+rows.length;
  one('#none').hidden=total!==0;
  let q=new URLSearchParams();
  if(search.value)q.set('q',search.value);
  if(group!=='all')q.set('type',group);
  try{history.replaceState(null,'',location.pathname+(q.size?'?'+q:''))}catch{}
  many('.mirror').forEach(a=>a.search=q.toString());
 }
 const query=new URLSearchParams(location.search);
 if(filters.some(b=>b.dataset.tag===query.get('type')))group=query.get('type');
 search.value=query.get('q')||'';
 search.oninput=redraw;filters.forEach(b=>b.onclick=()=>{group=b.dataset.tag;redraw()});
 one('#reset').onclick=()=>{group='all';search.value='';redraw();search.focus()};
 document.addEventListener('keydown',e=>{
  if(e.key==='/'&&document.activeElement!==search&&!e.ctrlKey&&!e.metaKey){e.preventDefault();search.focus()}
  if(e.key==='Enter'&&document.activeElement===search){
   const visible=rows.filter(x=>!x.hidden);
   (visible.find(x=>normalized(x.querySelector('strong').textContent)===normalized(search.value))||visible[0])?.click()
  }
  if(e.key==='Escape'&&document.activeElement===search){search.value='';redraw()}
 });
 redraw();
}else{
 const buttons=many('.cfg'),profiles=many('article');
 let sel=0,cohort=0;
 const root=()=>profiles[sel];
 function paint(write){
  buttons.forEach((a,i)=>a.setAttribute('aria-current',sel===i));
  profiles.forEach((p,i)=>p.hidden=i!==sel);
  if(!root().querySelector('.cohort'))cohort=0;
  root().querySelectorAll('[data-pane]').forEach(p=>p.hidden=String(cohort)!==p.dataset.pane);
  root().querySelectorAll('[data-co]').forEach(b=>b.setAttribute('aria-pressed',String(cohort)===b.dataset.co));
  const q=(cohort?'?co='+cohort:'')+'#'+buttons[sel].dataset.opt;
  if(write)try{history.replaceState(null,'',location.pathname+q)}catch{}
  many('.mirror').forEach(a=>{a.hash=buttons[sel].dataset.opt;a.search=cohort?'co='+cohort:''});
 }
 function read(){
  sel=Math.max(0,buttons.findIndex(b=>b.dataset.opt===location.hash.slice(1)));
  const v=Number(new URLSearchParams(location.search).get('co'));cohort=[0,1,2].includes(v)?v:0;
  paint(false);
 }
 buttons.forEach((b,i)=>b.onclick=e=>{e.preventDefault();sel=i;paint(true)});
 many('[data-co]').forEach(b=>b.onclick=()=>{cohort=Number(b.dataset.co);paint(true)});
 window.addEventListener('hashchange',read);read()
}
