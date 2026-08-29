export const WATER = new Set(['HOH','WAT','DOD']);
export const COMMON_EXCLUDE = new Set(['HOH','WAT','DOD','SO4','PO4','CL','NA','K','MG','CA','ZN','EDO','GOL','PEG','STE']);

export function parsePDB(text){
  const atoms=[];
  const conect=[];
  for(const line of text.split(/\r?\n/)){
    const rec=line.slice(0,6).trim();
    if(rec==='ATOM'||rec==='HETATM'){
      const atom={
        record:rec, serial:+line.slice(6,11), name:line.slice(12,16).trim(), altLoc:line.slice(16,17).trim(),
        resn:line.slice(17,20).trim(), chain:line.slice(21,22).trim(), resi:+line.slice(22,26),
        x:+line.slice(30,38), y:+line.slice(38,46), z:+line.slice(46,54),
        elem:(line.slice(76,78).trim()||line.slice(12,14).trim().replace(/[^A-Za-z]/g,'')).toUpperCase()
      };
      if(Number.isFinite(atom.x)&&Number.isFinite(atom.y)&&Number.isFinite(atom.z)) atoms.push(atom);
    } else if(rec==='CONECT') conect.push(line);
  }
  return {atoms,conect};
}

export function ligandCodes(atoms){
  const counts=new Map();
  atoms.filter(a=>a.record==='HETATM'&&!WATER.has(a.resn)).forEach(a=>counts.set(a.resn,(counts.get(a.resn)||0)+1));
  return [...counts.entries()].sort((a,b)=>b[1]-a[1]).map(([code,count])=>({code,count,excluded:COMMON_EXCLUDE.has(code)}));
}

export function proteinAtoms(atoms){ return atoms.filter(a=>a.record==='ATOM'); }
export function ligandAtoms(atoms, code){ return atoms.filter(a=>a.record==='HETATM'&&a.resn===code); }

export function distance(a,b){ return Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z); }
