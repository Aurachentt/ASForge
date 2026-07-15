#!/usr/bin/env python3
"""Build a solvated/ionized GROMACS system and render a configurable MD protocol."""
import argparse, re, shutil, subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def run(cmd,cwd,stdin=None):
    print('+',' '.join(cmd),flush=True); subprocess.run(cmd,cwd=cwd,input=stdin,text=True,check=True)
def merge(a,b,out):
    x,y=a.read_text().splitlines(),b.read_text().splitlines(); out.write_text('\n'.join([x[0],str(int(x[1])+int(y[1]))]+x[2:-1]+y[2:-1]+[x[-1]])+'\n')
def topology(out):
    (out/'topol.top').write_text('''#include "./amber14sb.ff/forcefield.itp"\n#include "./gaff2.itp"\n#include "Protein_chain_A.itp"\n#include "LIG.itp"\n#include "./amber14sb.ff/tip3p.itp"\n#ifdef POSRES_WATER\n[ position_restraints ]\n1 1 1000 1000 1000\n#endif\n#include "./amber14sb.ff/ions.itp"\n\n[ system ]\nProtein-ligand complex\n\n[ molecules ]\nProtein_chain_A 1\nLIG 1\n''')
def update_mdp(path:Path,values:dict[str,object]):
    lines=path.read_text().splitlines(); found=set(); output=[]
    for line in lines:
        match=re.match(r'^(\s*)([A-Za-z][A-Za-z0-9_-]*)(\s*=.*)$',line)
        key=match.group(2).lower().replace('-','_') if match else None
        if key in values:
            output.append(f'{match.group(1)}{match.group(2)} = {values[key]}'); found.add(key)
        else: output.append(line)
    for key,value in values.items():
        if key not in found: output.append(f'{key} = {value}')
    path.write_text('\n'.join(output)+'\n')
def render_protocol(out:Path,a):
    dt=float(a.timestep_ps)
    common={'dt':dt,'rcoulomb':a.cutoff_nm,'rvdw':a.cutoff_nm,'ref_t':f'{a.temperature_k} {a.temperature_k} {a.temperature_k}'}
    update_mdp(out/'nvt.mdp',{**common,'nsteps':round(a.nvt_ps/dt)})
    update_mdp(out/'npt.mdp',{**common,'nsteps':round(a.npt_ps/dt),'pcoupl':a.equilibration_barostat,'ref_p':a.pressure_bar})
    update_mdp(out/'prod.mdp',{**common,'nsteps':round(a.production_ps/dt),'pcoupl':a.production_barostat,'ref_p':a.pressure_bar,
                               'nstxout_compressed':max(1,round(a.trajectory_interval_ps/dt))})

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--protein',required=True,type=Path); p.add_argument('--ligand-dir',required=True,type=Path); p.add_argument('--output-dir',required=True,type=Path)
    p.add_argument('--box-distance',type=float,default=1.0); p.add_argument('--salt',type=float,default=0.15); p.add_argument('--mdp-dir',type=Path,default=ROOT/'deps/mdp'); p.add_argument('--gmx',default='gmx')
    p.add_argument('--temperature-k',type=float,default=310.15); p.add_argument('--pressure-bar',type=float,default=1.0)
    p.add_argument('--nvt-ps',type=float,default=1000); p.add_argument('--npt-ps',type=float,default=2000); p.add_argument('--production-ps',type=float,default=200000)
    p.add_argument('--timestep-ps',type=float,default=0.002); p.add_argument('--trajectory-interval-ps',type=float,default=10); p.add_argument('--cutoff-nm',type=float,default=1.2)
    p.add_argument('--equilibration-barostat',default='Berendsen'); p.add_argument('--production-barostat',default='Parrinello-Rahman')
    a=p.parse_args(); protein=a.protein.resolve(); lig=a.ligand_dir.resolve(); out=a.output_dir.resolve(); mdp_dir=a.mdp_dir.resolve()
    if not mdp_dir.is_dir(): raise NotADirectoryError(mdp_dir)
    for value,name in ((a.box_distance,'box distance'),(a.temperature_k,'temperature'),(a.pressure_bar,'pressure'),(a.nvt_ps,'NVT duration'),(a.npt_ps,'NPT duration'),(a.production_ps,'production duration'),(a.timestep_ps,'time step'),(a.trajectory_interval_ps,'trajectory interval'),(a.cutoff_nm,'cutoff')):
        if value<=0: raise ValueError(f'{name} must be positive')
    if not 0<=a.salt<=1: raise ValueError('salt concentration must be between 0 and 1 M')
    required=['LIG-1.mol2','LIG.frcmod','LIG.prmtop','LIG.inpcrd','gromacs.top','gromacs.gro']
    if not protein.is_file(): raise FileNotFoundError(protein)
    for f in required:
        if not (lig/f).is_file(): raise FileNotFoundError(f'Missing ligand artifact: {lig/f}')
    if out.exists() and any(out.iterdir()): raise RuntimeError(f'Output directory is not empty: {out}')
    out.mkdir(parents=True,exist_ok=True); shutil.copy2(protein,out/'protein.pdb')
    for f in required: shutil.copy2(lig/f,out/f)
    shutil.copytree(ROOT/'deps/forcefields/amber14sb.ff',out/'amber14sb.ff'); shutil.copy2(ROOT/'deps/toppar/gaff2.itp',out/'gaff2.itp')
    for f in mdp_dir.glob('*.mdp'): shutil.copy2(f,out/f.name)
    render_protocol(out,a)
    run([a.gmx,'pdb2gmx','-f','protein.pdb','-o','protein.gro','-p','protein.top','-i','posre_protein.itp','-ff','amber14sb','-water','tip3p','-ignh'],out)
    text=(out/'protein.top').read_text(); start=text.index('[ moleculetype ]'); end=text.index('; Include water topology'); (out/'Protein_chain_A.itp').write_text(text[start:end])
    (out/'gromacs.gro').write_text((out/'gromacs.gro').read_text().replace('MOL','LIG')); merge(out/'protein.gro',out/'gromacs.gro',out/'complex.gro')
    text=(out/'gromacs.top').read_text(); start=text.index('[ moleculetype ]'); (out/'LIG.itp').write_text(text[start:text.index('[ system ]',start)].replace('MOL','LIG')+'\n#ifdef POSRES\n#include "posre_LIG.itp"\n#endif\n')
    run([a.gmx,'genrestr','-f','gromacs.gro','-o','posre_LIG.itp','-fc','1000','1000','1000'],out,'0\n'); topology(out)
    run([a.gmx,'editconf','-f','complex.gro','-o','newbox.gro','-bt','cubic','-d',str(a.box_distance)],out); run([a.gmx,'solvate','-cp','newbox.gro','-cs','spc216.gro','-p','topol.top','-o','solv.gro'],out)
    run([a.gmx,'grompp','-f','ions.mdp','-c','solv.gro','-p','topol.top','-o','ions.tpr','-maxwarn','2'],out); run([a.gmx,'genion','-s','ions.tpr','-o','solv_ions.gro','-p','topol.top','-pname','NA','-nname','CL','-neutral','-conc',str(a.salt)],out,'SOL\n')
    run([a.gmx,'make_ndx','-f','solv_ions.gro','-o','index.ndx'],out,'q\n'); index=(out/'index.ndx').read_text().replace('[ Protein ]','[ SOLU ]').replace('[ Water_and_ions ]','[ SOLV ]').replace('[ LIG ]','[ MOL ]'); (out/'index.ndx').write_text(index)
    run([a.gmx,'grompp','-f','em.mdp','-c','solv_ions.gro','-r','solv_ions.gro','-p','topol.top','-n','index.ndx','-o','em.tpr','-maxwarn','5'],out); print(f'Solvated MD system ready: {out}')
if __name__=='__main__': main()
