import {parsePDB, parseCIF, proteinAtoms, ligandAtoms, ligandCodes, distance} from './pdb.js';
import {detectInteractions, studyExplanation} from './interactions.js';

const presets={
  // 🌿 SISTEMA CANABINOIDE — CB1
  '5XRA':{
    pdb:'5XRA',
    ligand:'8D3',
    name:'AM11542',
    target:'Receptor canabinoide CB1 humano'
  },

  '5XR8':{
    pdb:'5XR8',
    ligand:'8D0',
    name:'AM841',
    target:'Receptor canabinoide CB1 humano'
  },

  '9ERX':{
    pdb:'9ERX',
    ligand:'A1H66',
    name:'HU210',
    target:'Receptor canabinoide CB1 humano'
  },

  '5TGZ':{
    pdb:'5TGZ',
    ligand:'ZDG',
    name:'AM6538',
    target:'Receptor canabinoide CB1 humano'
  },

  '5U09':{
    pdb:'5U09',
    ligand:'7DY',
    name:'Taranabant',
    target:'Receptor canabinoide CB1 humano'
  },

  // 🌿 SISTEMA CANABINOIDE — CB2
  '6PT0':{
    pdb:'6PT0',
    ligand:'WI5',
    name:'WIN 55,212-2',
    target:'Receptor canabinoide CB2 humano'
  },

  '5ZTY':{
    pdb:'5ZTY',
    ligand:'9JU',
    name:'AM10257',
    target:'Receptor canabinoide CB2 humano'
  },

  // 💊 OUTROS EXEMPLOS
  '4EY7':{
    pdb:'4EY7',
    ligand:'E20',
    name:'Donepezila',
    pubchem:'donepezil',
    target:'Acetilcolinesterase humana',
    formula:'C24H29NO3'
  },

  '3EML':{
    pdb:'3EML',
    ligand:'ZMA',
    name:'ZM241385',
    pubchem:'ZM241385',
    target:'Receptor humano de adenosina A2A',
    formula:'C16H15N7O2'
  };
};
const $=id=>document.getElementById(id);
let viewer, rawPdb='', parsed=null, currentLigand='', interactions=[], studyMode=false, measurementMode=false, selectedMeasure=[], currentPreset=null, currentMeta={}, activeLigandSel=null, groupFocusActive=false;

function status(msg){$('status').textContent=msg}

function chooseActiveLigandInstance(){
  activeLigandSel=null;
  if(!parsed||!currentLigand) return;
  const all=ligandAtoms(parsed.atoms,currentLigand);
  if(!all.length) return;
  // Um PDB pode conter o mesmo ligante em mais de uma cadeia. Para estudo visual,
  // usamos uma única cópia para não duplicar a molécula na tela.
  const first=all[0];
  activeLigandSel={resn:currentLigand,chain:first.chain,resi:first.resi};
}
function activeLigandAtoms(){
  if(!parsed||!currentLigand) return [];
  if(!activeLigandSel) chooseActiveLigandInstance();
  return ligandAtoms(parsed.atoms,currentLigand).filter(a=>
    !activeLigandSel || (a.chain===activeLigandSel.chain && a.resi===activeLigandSel.resi)
  );
}
function ligandSel(){ return activeLigandSel || (currentLigand?{resn:currentLigand}:{}); }
function serialSel(serials){ return {or:serials.map(serial=>({serial}))}; }
function restoreComplexView(){
  groupFocusActive=false;
  viewer.removeAllLabels(); viewer.removeAllShapes();
  applyStyles('cartoon','ballstick',false);
  if(currentLigand){viewer.zoomTo(ligandSel());viewer.zoom(1.25)} else viewer.zoomTo();
  viewer.render();
  status('Complexo restaurado');
}
function initViewer(){
  viewer=$3Dmol.createViewer($('viewer'),{backgroundColor:'#08111f',antialias:true});
  // Sem contorno preto: ele escondia as cores em alguns navegadores.
  viewer.setViewStyle({style:'none'});
  window.addEventListener('resize',()=>viewer.resize());
}

async function fetchPdb(id){
  const clean=id.trim().toUpperCase();
  if(!/^[A-Z0-9_]{4,12}$/.test(clean)) throw new Error('ID PDB inválido.');
  const r=await fetch(`https://files.rcsb.org/download/${clean}.pdb`);
  if(!r.ok) throw new Error(`RCSB respondeu ${r.status}. Alguns depósitos novos podem não ter PDB legado; use um arquivo local.`);
  return await r.text();
}

async function fetchPubChem(name){
  try{
    const props='MolecularFormula,MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,IsomericSMILES,Charge';
    const u=`https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/${encodeURIComponent(name)}/property/${props}/JSON`;
    const r=await fetch(u); if(!r.ok) return null;
    return (await r.json()).PropertyTable?.Properties?.[0]||null;
  }catch{return null}
}

function showLigandMeta(meta={}){
  currentMeta={...meta};
  const items=[['Nome',meta.name||currentLigand||'—'],['Código PDB',currentLigand||'—'],['Fórmula',meta.MolecularFormula||meta.formula||'—'],['Massa molar',meta.MolecularWeight?`${meta.MolecularWeight} g/mol`:'—'],['HBD',meta.HBondDonorCount??'—'],['HBA',meta.HBondAcceptorCount??'—'],['XLogP',meta.XLogP??'—'],['Carga',meta.Charge??'—']];
  $('ligandMeta').innerHTML=items.map(([k,v])=>`<div class="meta-item"><div class="k">${k}</div><div class="v">${v}</div></div>`).join('');
  const badges=[];
  if(meta.HBondDonorCount>0) badges.push('doador(es) de H');
  if(meta.HBondAcceptorCount>0) badges.push('aceptor(es) de H');
  if(meta.XLogP!=null) badges.push(meta.XLogP>2?'mais lipofílico':'polaridade relevante');
  $('ligandBadges').innerHTML=badges.map(x=>`<span class="badge">${x}</span>`).join('');
}

function colorLigandCPK(sel, radiusScale=1){
  // Cores explícitas por elemento para não depender de colorscheme do navegador/3Dmol.
  const colors={C:'#B8C0CC',N:'#3B82F6',O:'#EF4444',H:'#F8FAFC',S:'#FACC15',P:'#FB923C',F:'#86EFAC',Cl:'#22C55E',Br:'#A16207',I:'#A855F7'};
  const elems=['C','N','O','H','S','P','F','Cl','Br','I'];
  for(const elem of elems){
    const c=colors[elem];
    viewer.setStyle({...sel,elem},{stick:{radius:.22*radiusScale,color:c},sphere:{scale:.30*radiusScale,color:c}});
  }
}

function applyStyles(proteinMode='cartoon', ligandMode='ballstick', onlyLigand=false){
  if(!viewer) return;
  viewer.removeAllSurfaces();
  viewer.setStyle({},{});
  if(!onlyLigand){
    if(proteinMode==='cartoon') viewer.setStyle({hetflag:false},{cartoon:{color:'spectrum'}});
    if(proteinMode==='stick') viewer.setStyle({hetflag:false},{stick:{radius:.16,colorscheme:'Jmol'}});
    if(proteinMode==='sphere') viewer.setStyle({hetflag:false},{sphere:{scale:.55,colorscheme:'Jmol'}});
    if(proteinMode==='surface'){
      viewer.setStyle({hetflag:false},{cartoon:{color:'spectrum',opacity:.45}});
      viewer.addSurface($3Dmol.SurfaceType.VDW,{opacity:.38,color:'#5d7fa6'},{hetflag:false});
    }
  }
  if(currentLigand){
    // Esconde cópias equivalentes do ligante e mostra somente a instância escolhida.
    viewer.setStyle({resn:currentLigand},{});
    const sel=ligandSel();
    if(ligandMode==='ballstick') colorLigandCPK(sel,1);
    if(ligandMode==='stick'){
      const colors={C:'#B8C0CC',N:'#3B82F6',O:'#EF4444',H:'#F8FAFC',S:'#FACC15',P:'#FB923C'};
      for(const [elem,color] of Object.entries(colors)) viewer.setStyle({...sel,elem},{stick:{radius:.24,color}});
    }
    if(ligandMode==='sphere'){
      const colors={C:'#B8C0CC',N:'#3B82F6',O:'#EF4444',H:'#F8FAFC',S:'#FACC15',P:'#FB923C'};
      for(const [elem,color] of Object.entries(colors)) viewer.setStyle({...sel,elem},{sphere:{scale:.75,color}});
    }
  }
  makeAtomsClickable();
  viewer.render();
}

function showView(mode){
  if(!viewer) return;
  if(mode==='ribbon'){applyStyles('cartoon','ballstick',false); viewer.zoomTo();}
  if(mode==='sticks'){applyStyles('stick','ballstick',false); viewer.zoomTo();}
  if(mode==='spheres'){applyStyles('sphere','ballstick',false); viewer.zoomTo();}
  if(mode==='surface'){applyStyles('surface','ballstick',false); viewer.zoomTo();}
  if(mode==='ligand'){applyStyles('cartoon','ballstick',true); if(currentLigand){viewer.zoomTo(ligandSel());viewer.zoom(1.6)}else viewer.zoomTo();}
  if(mode==='complex'){applyStyles('cartoon','ballstick',false); if(currentLigand){viewer.zoomTo(ligandSel());viewer.zoom(1.15)}else viewer.zoomTo();}
  viewer.render();
}

function makeAtomsClickable(){
  viewer.setClickable({},true,(atom)=>{
    if(!measurementMode) return;
    selectedMeasure.push(atom);
    viewer.addSphere({center:{x:atom.x,y:atom.y,z:atom.z},radius:.35,color:'#ffffff',opacity:.85});
    if(selectedMeasure.length===2){
      const [a,b]=selectedMeasure;
      const d=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
      viewer.addCylinder({start:a,end:b,radius:.06,color:'#ffffff',dashed:true});
      viewer.addLabel(`${d.toFixed(2)} Å`,{position:{x:(a.x+b.x)/2,y:(a.y+b.y)/2,z:(a.z+b.z)/2},backgroundColor:'#111827',fontColor:'white',fontSize:14});
      measurementMode=false; selectedMeasure=[]; $('measureBanner').classList.add('hidden');
    }
    viewer.render();
  });
}

function drawInteraction(i,idx){
  const color=i.type==='hbond'?'#5edcff':i.type==='hydrophobic'?'#ffc66d':'#aa9bff';
  viewer.addCylinder({start:i.la,end:i.pa,radius:.045,color,dashed:true,fromCap:1,toCap:1});
}

function renderInteractions(){
  $('interactionCount').textContent=interactions.length;
  if(!interactions.length){$('interactionList').innerHTML='<div class="empty">Nenhum candidato encontrado pelos limiares conservadores do MVP.</div>';return}
  $('interactionList').innerHTML=interactions.map((i,n)=>`<div class="interaction" data-i="${n}"><div class="title">${i.label}</div><div class="sub">${i.la.resn}:${i.la.name} ↔ ${i.pa.resn}${i.pa.resi}:${i.pa.name} • ${i.d.toFixed(2)} Å</div></div>`).join('');
  document.querySelectorAll('.interaction').forEach(el=>el.onclick=()=>selectInteraction(+el.dataset.i));
}

function selectInteraction(n){
  const i=interactions[n]; if(!i) return;
  document.querySelectorAll('.interaction').forEach((el,idx)=>el.classList.toggle('selected',idx===n));
  // Limpa destaques anteriores e redesenha somente a interação escolhida.
  viewer.removeAllShapes(); viewer.removeAllLabels();
  drawInteraction(i,n);
  viewer.addSphere({center:i.la,radius:.42,color:'#5edcff',opacity:.75});
  viewer.addSphere({center:i.pa,radius:.42,color:'#ffcf70',opacity:.75});
  const center={x:(i.la.x+i.pa.x)/2,y:(i.la.y+i.pa.y)/2,z:(i.la.z+i.pa.z)/2};
  viewer.addLabel(`${i.d.toFixed(2)} Å`,{position:center,backgroundColor:'#07111f',fontColor:'white',fontSize:14,borderColor:'#5edcff',borderThickness:1});
  viewer.zoomTo({or:[{serial:i.la.serial},{serial:i.pa.serial}]}); viewer.zoom(2.5); viewer.render();
  const typeName=i.type==='hbond'?'Possível ligação de hidrogênio':i.type==='hydrophobic'?'Contato hidrofóbico':'Contato de Van der Waals';
  const why=i.type==='hbond'?'Pode ajudar a orientar e estabilizar o ligante no sítio quando a geometria, a protonação e a direção do H são adequadas.':i.type==='hydrophobic'?'Regiões apolares podem se acomodar em bolsões apolares e favorecer a complementaridade do encaixe.':'Muitos contatos fracos e bem ajustados, somados, podem contribuir para a estabilidade do complexo.';
  $('studyText').innerHTML=`
    <p class="study-tip">A visualização aproximou os dois participantes. <strong>Azul = átomo do fármaco</strong>; <strong>amarelo = átomo do receptor</strong>.</p>
    <div class="study-block"><strong>1. Tipo de interação</strong><span>${typeName}</span></div>
    <div class="study-block"><strong>2. Quem participa?</strong><span>Fármaco: ${i.la.resn} — átomo ${i.la.name} (${i.la.elem}).<br>Receptor: aminoácido ${i.pa.resn}${i.pa.resi} — átomo ${i.pa.name} (${i.pa.elem}).</span></div>
    <div class="study-block"><strong>3. Distância</strong><span>${i.d.toFixed(2)} Å entre os dois átomos destacados.</span></div>
    <div class="study-block"><strong>4. O que está acontecendo?</strong><span>${studyExplanation(i)}</span></div>
    <div class="study-block"><strong>5. Por que importa em Química Medicinal?</strong><span>${why}</span></div>
    <div class="study-warning"><strong>Nota científica:</strong> ${i.caveat} Portanto, o programa mostra um candidato geométrico, não uma energia ou afinidade experimental.</div>`;
  if(studyMode){ $('studyPanel').classList.remove('hidden'); $('studyPanel').classList.add('active'); $('studyPanel').scrollIntoView({behavior:'smooth',block:'nearest'}); }
}


function detectAndShow(){
  if(!parsed||!currentLigand){alert('Carregue um PDB e informe o código do ligante.');return}
  const lig=activeLigandAtoms(), prot=proteinAtoms(parsed.atoms);
  if(!lig.length){alert(`Ligante ${currentLigand} não encontrado no arquivo.`);return}
  interactions=detectInteractions(lig,prot);
  interactions.slice(0,35).forEach(drawInteraction);
  renderInteractions(); viewer.render();
  status(`${interactions.length} candidatos geométricos`);
}

function highlightSite(){
  if(!parsed||!currentLigand) return;
  const lig=activeLigandAtoms(), prot=proteinAtoms(parsed.atoms);
  const residues=new Set();
  for(const l of lig) for(const p of prot) if(distance(l,p)<=5) residues.add(`${p.chain}|${p.resi}`);
  for(const key of residues){const [chain,resi]=key.split('|');viewer.addStyle({chain,resi:+resi},{stick:{radius:.16,color:'#ff7f96'}})}
  viewer.zoomTo(ligandSel()); viewer.zoom(1.5); viewer.render();
}

async function loadStructure(pdbText,pdbId,ligandCode,preset=null){
  status('Processando estrutura…'); rawPdb=pdbText; parsed=parsePDB(pdbText); currentLigand=(ligandCode||'').toUpperCase(); currentPreset=preset;
  viewer.clear(); viewer.addModel(pdbText,'pdb');
  if(!currentLigand){
    const candidates=ligandCodes(parsed.atoms).filter(x=>!x.excluded); currentLigand=candidates[0]?.code||'';
    $('ligandCode').value=currentLigand;
  }
  chooseActiveLigandInstance(); applyStyles(); viewer.zoomTo(currentLigand?ligandSel():{}); if(currentLigand) viewer.zoom(1.25); viewer.render();
  interactions=[]; renderInteractions();
  let meta={name:preset?.name,formula:preset?.formula};
  if(preset?.pubchem){const pc=await fetchPubChem(preset.pubchem); if(pc) meta={...meta,...pc}}
  showLigandMeta(meta);
  status(`${pdbId||'arquivo'} carregado • ligante ${currentLigand||'não definido'}`);
}

async function loadPreset(){
  const p=presets[$('presetSelect').value]; $('pdbId').value=p.pdb; $('ligandCode').value=p.ligand;
  try{status('Baixando do RCSB…'); await loadStructure(await fetchPdb(p.pdb),p.pdb,p.ligand,p)}catch(e){status('Erro');alert(e.message)}
}

function fileFormat(name){return name.split('.').pop().toLowerCase().replace('mol','mol')}

$('loadPresetBtn').onclick=loadPreset;
$('loadPdbBtn').onclick=async()=>{try{const id=$('pdbId').value; const code=$('ligandCode').value; await loadStructure(await fetchPdb(id),id,code,null)}catch(e){alert(e.message)}};
$('interactionsBtn').onclick=detectAndShow;
$('viewRibbonBtn').onclick=()=>showView('ribbon');
$('viewSticksBtn').onclick=()=>showView('sticks');
$('viewSpheresBtn').onclick=()=>showView('spheres');
$('viewSurfaceBtn').onclick=()=>showView('surface');
$('viewLigandBtn').onclick=()=>showView('ligand');
$('viewComplexBtn').onclick=()=>showView('complex');
$('siteBtn').onclick=highlightSite;
$('resetBtn').onclick=restoreComplexView;
$('rotateLeftBtn').onclick=()=>{viewer.rotate(18,'y');viewer.render()};
$('rotateRightBtn').onclick=()=>{viewer.rotate(-18,'y');viewer.render()};
$('rotateUpBtn').onclick=()=>{viewer.rotate(18,'x');viewer.render()};
$('rotateDownBtn').onclick=()=>{viewer.rotate(-18,'x');viewer.render()};
$('zoomInBtn').onclick=()=>{viewer.zoom(1.25);viewer.render()};
$('zoomOutBtn').onclick=()=>{viewer.zoom(0.8);viewer.render()};
$('focusLigandBtn').onclick=()=>{if(currentLigand){viewer.zoomTo(ligandSel());viewer.zoom(1.5)}else viewer.zoomTo();viewer.render()};
$('focusAllBtn').onclick=()=>{viewer.zoomTo();viewer.render()};
$('measureBtn').onclick=()=>{measurementMode=true;selectedMeasure=[];$('measureBanner').classList.remove('hidden');makeAtomsClickable();status('Medição: selecione 2 átomos')};
$('studyBtn').onclick=()=>{
  studyMode=!studyMode;
  $('studyPanel').classList.toggle('hidden',!studyMode);
  $('studyBtn').textContent=studyMode?'🎓 Modo Estudo: ON':'🎓 Modo Estudo';
  if(studyMode){
    $('studyText').innerHTML='<p><strong>Modo Estudo ativado.</strong> Use as mini-aulas de grupos funcionais, polaridade, HBD/HBA e SAR. Para estudar um contato específico, clique em ✨ Interações e depois em uma interação da lista.</p>';
    if(!interactions.length) detectAndShow();
  }
};
$('ligandCode').onchange=()=>{currentLigand=$('ligandCode').value.trim().toUpperCase();chooseActiveLigandInstance();applyStyles();viewer.zoomTo(ligandSel());viewer.render();showLigandMeta({name:currentLigand})};
$('fileInput').onchange=async(e)=>{
  const f=e.target.files[0];
  if(!f)return;

  const text=await f.text();
  const fmt=fileFormat(f.name);

  viewer.clear();

  if(fmt==='pdb'){
    await loadStructure(text,f.name,$('ligandCode').value,null);
  }
  else if(fmt==='cif'){
    parsed=parseCIF(text);
    currentLigand='';
    viewer.addModel(text,'cif');
    viewer.setStyle({}, {stick:{radius:.22}});
    viewer.zoomTo();
    viewer.render();
    status(`CIF carregado: ${parsed.atoms.length} átomos reconhecidos.`);
  }
  else{
    parsed=null;
    currentLigand='';
    viewer.addModel(text,fmt);
    viewer.setStyle({},fmt==='sdf'||fmt==='mol'?{stick:{radius:.22}}:{stick:{}});
    viewer.zoomTo();
    viewer.render();
  }
};



const curatedLessons={
  '4EY7':{
    groups:[
      ['Amina terciária','O nitrogênio da piperidina é básico e pode ficar protonado em condições fisiológicas; isso influencia solubilidade e reconhecimento eletrostático.','tertiaryAmine'],
      ['Carbonila (cetona)','O oxigênio da carbonila é uma região polar e tipicamente atua como aceptor de ligação de hidrogênio.','carbonyl'],
      ['Éteres metoxi','Os dois grupos metoxi adicionam aceptores de H e modulam polaridade/lipofilicidade.','ether'],
      ['Anéis aromáticos','Fornecem grandes superfícies apolares e podem participar de contatos hidrofóbicos e interações aromáticas quando a geometria é adequada.','rings']
    ],
    sar:'Na donepezila, mudanças nos anéis aromáticos, na posição dos metoxi ou na amina podem alterar encaixe, lipofilicidade, protonação e o padrão de contatos. Uma substituição pode melhorar uma interação local e, ao mesmo tempo, piorar solubilidade ou orientação; SAR é sempre um balanço entre vários efeitos.'
  },
  '3EML':{
    groups:[
      ['Núcleo heteroaromático rico em nitrogênio','Concentra átomos eletronegativos capazes de contribuir para reconhecimento polar e aceitar ligações de hidrogênio, dependendo da posição e protonação.','heteroRings'],
      ['Anel furano','É aromático e contém oxigênio; combina caráter aromático com uma região eletronegativa.','oxygenRing'],
      ['Grupo fenólico','O OH fenólico pode participar de ligação de hidrogênio e aumenta a polaridade local.','phenolic'],
      ['Grupos amino','Podem atuar como doadores de ligação de hidrogênio e influenciar a orientação do ligante no sítio.','amino']
    ],
    sar:'No ZM241385, substituições no núcleo heteroaromático, no furano, no fenol ou na cadeia lateral podem alterar a rede de H-bonds, o preenchimento do bolsão e a seletividade. Alterar apenas um grupo pode também mudar pKa, solubilidade e conformação.'
  }
};

function ensureStudy(){
  if(!studyMode){studyMode=true;$('studyPanel').classList.remove('hidden');$('studyBtn').textContent='🎓 Modo Estudo: ON';}
}
function lessonHtml(title,body){$('lessonCard').innerHTML=`<div class="lesson-title">${title}</div><div class="lesson-body">${body}</div>`;$('lessonCard').scrollIntoView({behavior:'smooth',block:'nearest'});}

const covRad={H:.31,C:.76,N:.71,O:.66,F:.57,P:1.07,S:1.05,CL:1.02,BR:1.20,I:1.39};
function inferLigandGraph(){
  if(!parsed||!currentLigand) return {atoms:[],adj:new Map(),cycles:[]};
  const atoms=activeLigandAtoms();
  const adj=new Map(atoms.map(a=>[a.serial,new Set()]));
  for(let i=0;i<atoms.length;i++) for(let j=i+1;j<atoms.length;j++){
    const a=atoms[i],b=atoms[j];
    if(a.elem==='H'||b.elem==='H') continue;
    const r=(covRad[a.elem]||.77)+(covRad[b.elem]||.77)+.42;
    const d=distance(a,b);
    if(d>.75&&d<=r){adj.get(a.serial).add(b.serial);adj.get(b.serial).add(a.serial);}
  }
  const bySerial=new Map(atoms.map(a=>[a.serial,a]));
  // Busca ciclos simples de 5–7 membros; suficiente para visualização didática de anéis comuns.
  const cycleKeys=new Set(),cycles=[];
  function dfs(start,current,path,seen){
    if(path.length>7) return;
    for(const n of adj.get(current)||[]){
      if(n===start&&path.length>=5){
        const cyc=[...path];
        const key=[...cyc].sort((a,b)=>a-b).join('-');
        if(!cycleKeys.has(key)){cycleKeys.add(key);cycles.push(cyc);}
      }else if(!seen.has(n)&&n>=start){
        seen.add(n);dfs(start,n,[...path,n],seen);seen.delete(n);
      }
    }
  }
  for(const a of atoms){const seen=new Set([a.serial]);dfs(a.serial,a.serial,[a.serial],seen);}
  // Remove ciclos que são supersets óbvios de ciclos menores.
  const minimal=cycles.filter(c=>!cycles.some(d=>d.length<c.length&&d.every(x=>c.includes(x))));
  return {atoms,adj,cycles:minimal,bySerial};
}
function groupSerials(kind){
  const atoms=activeLigandAtoms();
  if(!atoms.length) return [];
  const pdbKey=currentPreset?.pdb||$('pdbId').value.trim().toUpperCase();
  // 4EY7 / donepezila: seleção curada pelos nomes de átomos do próprio PDB.
  // Isso evita erros de inferência quando há duas cópias do ligante no cristal.
  if(pdbKey==='4EY7' && currentLigand==='E20'){
    const names={
      tertiaryAmine:['N14','C13','C15','C17'],
      carbonyl:['C7','O24'],
      ether:['O25','C1','C26','O27','C2','C28'],
      rings:['C1','C2','C3','C4','C5','C6','C18','C19','C20','C21','C22','C23']
    }[kind]||[];
    return atoms.filter(a=>names.includes(a.name)).map(a=>a.serial);
  }
  const g=inferLigandGraph(), {adj,cycles,bySerial}=g;
  const serials=new Set();
  const ringSet=new Set(cycles.flat());
  const neigh=a=>[...(adj.get(a.serial)||[])].map(x=>bySerial.get(x)).filter(Boolean);
  const add=a=>a&&serials.add(a.serial);
  if(kind==='rings') ringSet.forEach(x=>serials.add(x));
  if(kind==='heteroRings') cycles.filter(c=>c.some(s=>['N','O','S'].includes(bySerial.get(s)?.elem))).forEach(c=>c.forEach(x=>serials.add(x)));
  if(kind==='oxygenRing') cycles.filter(c=>c.length===5&&c.some(s=>bySerial.get(s)?.elem==='O')).forEach(c=>c.forEach(x=>serials.add(x)));
  if(kind==='tertiaryAmine') atoms.filter(a=>a.elem==='N'&&neigh(a).filter(n=>n.elem==='C').length>=3).forEach(a=>{add(a);neigh(a).forEach(add)});
  if(kind==='carbonyl') atoms.filter(a=>a.elem==='O').forEach(o=>{const ns=neigh(o);if(ns.length===1&&ns[0].elem==='C'&&distance(o,ns[0])<1.37){add(o);add(ns[0]);}});
  if(kind==='ether') atoms.filter(a=>a.elem==='O').forEach(o=>{const ns=neigh(o);if(ns.filter(n=>n.elem==='C').length===2){add(o);ns.forEach(add)}});
  if(kind==='phenolic') atoms.filter(a=>a.elem==='O').forEach(o=>{const ns=neigh(o);if(ns.length===1&&ns[0].elem==='C'&&ringSet.has(ns[0].serial)&&distance(o,ns[0])>=1.30){add(o);add(ns[0]);}});
  if(kind==='amino') atoms.filter(a=>a.elem==='N'&&!ringSet.has(a.serial)&&neigh(a).filter(n=>n.elem!=='H').length<=2).forEach(a=>{add(a);neigh(a).forEach(add)});
  return [...serials];
}
function highlightFunctionalGroup(kind,label){
  if(!viewer||!currentLigand) return;
  const serials=groupSerials(kind);
  viewer.removeAllSurfaces(); viewer.removeAllShapes(); viewer.removeAllLabels();
  viewer.setStyle({},{});
  if(serials.length){
    groupFocusActive=true;
    const sel=ligandSel();
    // Molécula inteira fica clara e discreta, nunca preta.
    viewer.setStyle(sel,{stick:{radius:.12,color:'#64748B'},sphere:{scale:.16,color:'#94A3B8'}});
    // Grupo selecionado em rosa vivo e maior.
    const gsel=serialSel(serials);
    viewer.setStyle(gsel,{stick:{radius:.30,color:'#FF4FC8'},sphere:{scale:.48,color:'#FF4FC8'}});
    viewer.zoomTo(gsel); viewer.zoom(2.0);
    status(`${label} • foco no grupo funcional`);
    $('groupFocusNote').innerHTML=`<div class="focus-ok"><strong>${label}</strong> está destacado em rosa. O restante da donepezila aparece em cinza claro apenas como referência.</div><button id="backComplexBtn" class="back-complex">← Voltar para receptor + fármaco</button>`;
    $('backComplexBtn').onclick=restoreComplexView;
  }else{
    $('groupFocusNote').innerHTML=`Não consegui localizar <strong>${label}</strong> com segurança nesta estrutura. O programa não vai inventar uma seleção.`;
  }
  viewer.render();
}

function highlightLigandByPolarity(){
  if(!currentLigand) return;
  applyStyles('cartoon','ballstick',false);
  viewer.addStyle({...ligandSel(),elem:'C'},{stick:{radius:.24,color:'#ffc66d'},sphere:{scale:.28,color:'#ffc66d'}});
  ['N','O','S','P'].forEach(elem=>viewer.addStyle({...ligandSel(),elem},{stick:{radius:.25,color:'#5edcff'},sphere:{scale:.42,color:'#5edcff'}}));
  viewer.zoomTo(ligandSel());viewer.zoom(1.6);viewer.render();
}
function showGroupsLesson(){
  ensureStudy();
  const key=currentPreset?.pdb||$('pdbId').value.trim().toUpperCase();
  const lesson=curatedLessons[key];
  if(lesson){
    const items=lesson.groups.map(([g,e,k],idx)=>`<button class="group-card" data-group="${k}" data-label="${g}"><span class="group-name">${idx+1}. ${g}</span><span class="group-explain">${e}</span><span class="group-action">👆 Mostrar este grupo no 3D</span></button>`).join('');
    lessonHtml('🧩 Grupos funcionais do ligante',`<p>Clique em qualquer grupo abaixo. O programa vai <strong>aproximar a molécula e destacar em rosa os átomos daquele grupo</strong>.</p><div class="group-list">${items}</div><div id="groupFocusNote" class="group-focus-note">Escolha um grupo para localizá-lo na estrutura 3D.</div><div class="sar-note">As anotações são didáticas e curadas para este exemplo. A seleção dos átomos usa conectividade geométrica da estrutura; se houver ambiguidade, o programa prefere não marcar.</div>`);
    document.querySelectorAll('.group-card').forEach(btn=>btn.onclick=()=>highlightFunctionalGroup(btn.dataset.group,btn.dataset.label));
    viewer.zoomTo(ligandSel());viewer.zoom(1.5);viewer.render();
  }else{
    lessonHtml('🧩 Grupos funcionais',`Para moléculas importadas, este MVP ainda não faz percepção química completa. A próxima etapa ideal é integrar RDKit.js para aromaticidade, ordem de ligação e grupos funcionais com maior robustez.`);
  }
}
function showPolarityLesson(){
  ensureStudy(); highlightLigandByPolarity();
  const x=currentMeta.XLogP;
  const xtext=x!=null?`O PubChem informa XLogP ≈ <strong>${x}</strong> para este composto; use isso como um descritor global, não como um mapa local de polaridade.`:'O XLogP não está disponível neste carregamento.';
  lessonHtml('🧲 Regiões polares e apolares',`<span class="lesson-key polar">azul = heteroátomos N/O/S/P</span><span class="lesson-key apolar">amarelo = carbonos</span><p><strong>Polar:</strong> regiões com heteroátomos costumam concentrar dipolos e podem participar de H-bonds ou interações eletrostáticas. <strong>Apolar:</strong> regiões ricas em carbono tendem a favorecer contatos hidrofóbicos.</p><p>${xtext}</p><div class="sar-note">Isso é uma visualização educacional por elemento. A polaridade real depende de carga, ressonância, protonação e ambiente químico.</div>`);
}
function showHBLesson(){
  ensureStudy();
  const hbd=currentMeta.HBondDonorCount, hba=currentMeta.HBondAcceptorCount;
  highlightLigandByPolarity();
  lessonHtml('💧 HBD e HBA',`<span class="lesson-key hbd">HBD = doador de H</span><span class="lesson-key hba">HBA = aceptor de H</span><p><strong>HBD</strong> é um grupo capaz de fornecer um H para uma ligação de hidrogênio. <strong>HBA</strong> é um átomo com par de elétrons disponível para aceitar essa interação.</p><p>Neste ligante, os dados do PubChem indicam <strong>${hbd??'—'} HBD</strong> e <strong>${hba??'—'} HBA</strong>.</p><p>Os heteroátomos foram destacados para você localizar as regiões mais prováveis, mas <strong>nem todo N ou O é automaticamente HBD/HBA</strong>; ressonância, carga e protonação importam.</p>`);
}
function showSARLesson(){
  ensureStudy();
  const key=currentPreset?.pdb||$('pdbId').value.trim().toUpperCase();
  const lesson=curatedLessons[key];
  lessonHtml('🧠 SAR — Relação Estrutura–Atividade',`<p><strong>SAR pergunta:</strong> “se eu mudar esta parte da molécula, o que pode acontecer com atividade/afinidade?”</p><p>${lesson?.sar||'Para uma SAR confiável, precisamos comparar uma série de ligantes com dados experimentais de atividade. Para moléculas sem série experimental, o programa deve tratar qualquer previsão como hipótese.'}</p><ul class="lesson-list"><li><strong>Adicionar grupo polar:</strong> pode criar H-bond, mas também pode aumentar dessolvatação ou reduzir permeabilidade.</li><li><strong>Aumentar região apolar:</strong> pode preencher melhor um bolsão hidrofóbico, mas elevar lipofilicidade.</li><li><strong>Aumentar volume:</strong> pode melhorar preenchimento ou gerar impedimento estérico.</li><li><strong>Mudar basicidade/acidez:</strong> pode alterar carga, solubilidade e interações iônicas.</li></ul><div class="sar-note">Importante: estas são regras de raciocínio de Química Medicinal, não previsão quantitativa de afinidade. Para afirmar que uma substituição aumenta atividade, precisamos de dados experimentais comparáveis.</div>`);
}

$('lessonGroupsBtn').onclick=showGroupsLesson;
$('lessonPolarityBtn').onclick=showPolarityLesson;
$('lessonHBBtn').onclick=showHBLesson;
$('lessonSARBtn').onclick=showSARLesson;

initViewer(); showLigandMeta({name:'—'}); loadPreset();
