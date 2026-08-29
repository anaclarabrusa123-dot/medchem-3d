import {distance} from './pdb.js';

const HETERO=new Set(['N','O','S']);
const HYDROPHOBIC_ELEMS=new Set(['C','F','CL','BR','I']);
const hydrophobicResidues=new Set(['ALA','VAL','LEU','ILE','MET','PRO','PHE','TRP','TYR']);

function key(i){return `${i.type}|${i.la.serial}|${i.pa.serial}`}

export function detectInteractions(ligand, protein){
  const out=[];
  for(const la of ligand){
    for(const pa of protein){
      const d=distance(la,pa);
      if(d>4.5) continue;
      // Conservative geometric candidate: heavy heteroatom pair only.
      if(d>=2.4 && d<=3.6 && HETERO.has(la.elem) && HETERO.has(pa.elem)){
        out.push({type:'hbond',label:'Ligação de H — candidato geométrico',la,pa,d,priority:1,
          caveat:'A direção do H e o estado de protonação não são conhecidos apenas pelas coordenadas PDB.'});
        continue;
      }
      if(d>=3.0 && d<=4.5 && HYDROPHOBIC_ELEMS.has(la.elem) && pa.elem==='C' && hydrophobicResidues.has(pa.resn)){
        out.push({type:'hydrophobic',label:'Contato hidrofóbico — candidato',la,pa,d,priority:2,
          caveat:'Classificação baseada em proximidade entre regiões majoritariamente apolares.'});
        continue;
      }
      if(d>=2.8 && d<=4.0){
        out.push({type:'vdw',label:'Contato de Van der Waals — proximidade',la,pa,d,priority:3,
          caveat:'É um contato geométrico; a energia real depende do ambiente e dos raios atômicos.'});
      }
    }
  }
  // keep the most informative pair and cap clutter
  const unique=new Map();
  out.sort((a,b)=>a.priority-b.priority||a.d-b.d).forEach(i=>{if(!unique.has(key(i))) unique.set(key(i),i)});
  return [...unique.values()].slice(0,80);
}

export function studyExplanation(i){
  const ligandAtom=`${i.la.resn} ${i.la.name} (${i.la.elem})`;
  const receptorAtom=`${i.pa.resn}${i.pa.resi} ${i.pa.name} (${i.pa.elem})`;
  if(i.type==='hbond') return `O átomo ${ligandAtom} está a ${i.d.toFixed(2)} Å de ${receptorAtom}. Como ambos são heteroátomos, a geometria é compatível com uma possível ligação de hidrogênio. Para afirmar doador/aceptor com segurança, ainda é preciso considerar protonação, hidrogênios e orientação. Em Química Medicinal, esse tipo de contato pode ajudar a orientar o ligante e aumentar a complementaridade no sítio.`;
  if(i.type==='hydrophobic') return `O átomo ${ligandAtom} está a ${i.d.toFixed(2)} Å de uma região apolar associada a ${receptorAtom}. Isso sugere contato hidrofóbico: grupos pouco polares tendem a se acomodar em bolsões apolares. Esse encaixe pode favorecer a afinidade, mas excesso de lipofilicidade também pode piorar solubilidade e propriedades farmacocinéticas.`;
  return `O átomo ${ligandAtom} está a ${i.d.toFixed(2)} Å de ${receptorAtom}. Essa proximidade é compatível com contato de Van der Waals. Essas forças são individualmente fracas, mas muitos contatos bem ajustados podem contribuir de forma importante para a complementaridade ligante–receptor.`;
}
