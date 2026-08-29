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
export function parseCIF(text){
  const atoms=[];
  const conect=[];
  const lines=text.split(/\r?\n/);

  const clean=v=>{
    if(v===undefined || v===null || v==='.' || v==='?') return '';
    return String(v).replace(/^['"]|['"]$/g,'');
  };

  const tokenize=line=>{
    const out=[];
    const re=/'([^']*)'|"([^"]*)"|(\S+)/g;
    let m;
    while((m=re.exec(line))!==null){
      out.push(m[1]!==undefined ? m[1] : m[2]!==undefined ? m[2] : m[3]);
    }
    return out;
  };

  for(let i=0;i<lines.length;i++){
    if(lines[i].trim()!=='loop_') continue;

    const headers=[];
    let j=i+1;

    while(j<lines.length && lines[j].trim().startsWith('_')){
      headers.push(lines[j].trim());
      j++;
    }

    if(!headers.some(h=>h.startsWith('_atom_site.'))) continue;

    const index={};
    headers.forEach((h,k)=>index[h]=k);

    const get=(row,...names)=>{
      for(const name of names){
        if(index[name]!==undefined) return clean(row[index[name]]);
      }
      return '';
    };

    let pending=[];

    for(;j<lines.length;j++){
      const t=lines[j].trim();

      if(!t || t.startsWith('#')){
        if(t.startsWith('#')) break;
        continue;
      }

      if(t==='loop_' || t.startsWith('_') || t.startsWith('data_')) break;

      pending.push(...tokenize(lines[j]));

      while(pending.length>=headers.length){
        const row=pending.splice(0,headers.length);

        const record=get(row,'_atom_site.group_PDB');
        if(record!=='ATOM' && record!=='HETATM') continue;

        const atom={
          record,
          serial:Number(get(row,'_atom_site.id')) || atoms.length+1,
          name:get(row,'_atom_site.auth_atom_id','_atom_site.label_atom_id'),
          altLoc:get(row,'_atom_site.label_alt_id'),
          resn:get(row,'_atom_site.auth_comp_id','_atom_site.label_comp_id'),
          chain:get(row,'_atom_site.auth_asym_id','_atom_site.label_asym_id'),
          resi:Number(get(row,'_atom_site.auth_seq_id','_atom_site.label_seq_id')),
          x:Number(get(row,'_atom_site.Cartn_x')),
          y:Number(get(row,'_atom_site.Cartn_y')),
          z:Number(get(row,'_atom_site.Cartn_z')),
          elem:get(row,'_atom_site.type_symbol').toUpperCase()
        };

        if(Number.isFinite(atom.x)&&Number.isFinite(atom.y)&&Number.isFinite(atom.z)){
          atoms.push(atom);
        }
      }
    }

    if(atoms.length) break;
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
