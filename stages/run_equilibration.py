#!/usr/bin/env python3
"""Run EM, NVT and NPT, then write production TPR for one MD system."""
import argparse
import subprocess
from pathlib import Path

def run(command, cwd):
    print('+', ' '.join(command), flush=True)
    subprocess.run(command, cwd=cwd, check=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--system-dir',required=True,type=Path); p.add_argument('--gmx',default='gmx'); p.add_argument('--threads',type=int,default=12)
    p.add_argument('--stop-after',choices=['em','nvt','npt','prod-tpr'],default='prod-tpr'); p.add_argument('--run-production',action='store_true')
    a=p.parse_args(); work=a.system_dir.resolve()
    for f in ('em.tpr','topol.top','index.ndx','nvt.mdp','npt.mdp','prod.mdp'):
        if not (work/f).is_file(): raise FileNotFoundError(work/f)
    mdrun=[a.gmx,'mdrun','-ntomp',str(a.threads)]
    run(mdrun+['-deffnm','em'],work)
    if a.stop_after=='em': return
    run([a.gmx,'grompp','-f','nvt.mdp','-c','em.gro','-r','em.gro','-p','topol.top','-n','index.ndx','-o','nvt.tpr','-maxwarn','5'],work); run(mdrun+['-deffnm','nvt'],work)
    if a.stop_after=='nvt': return
    run([a.gmx,'grompp','-f','npt.mdp','-c','nvt.gro','-r','nvt.gro','-t','nvt.cpt','-p','topol.top','-n','index.ndx','-o','npt.tpr','-maxwarn','5'],work); run(mdrun+['-deffnm','npt'],work)
    if a.stop_after=='npt': return
    run([a.gmx,'grompp','-f','prod.mdp','-c','npt.gro','-t','npt.cpt','-p','topol.top','-n','index.ndx','-o','prod.tpr','-maxwarn','5'],work)
    if a.run_production: run(mdrun+['-deffnm','prod'],work)
    print(f'Production {"trajectory" if a.run_production else "TPR"} ready: {work / "prod.xtc" if a.run_production else work / "prod.tpr"}')
if __name__=='__main__': main()
