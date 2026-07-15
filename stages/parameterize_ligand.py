#!/usr/bin/env python3
"""Create GAFF2/AM1-BCC ligand force-field files from GNINA pose 1."""
import argparse, shutil, subprocess
from pathlib import Path

def run(cmd, cwd, stdin=None):
    print('+', ' '.join(cmd), flush=True)
    subprocess.run(cmd, cwd=cwd, input=stdin, text=True, check=True)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--docked-ligand', required=True, type=Path)
    p.add_argument('--output-dir', required=True, type=Path)
    p.add_argument('--charge', required=True, type=int)
    p.add_argument('--multiplicity', type=int, default=1)
    p.add_argument('--obabel', default='obabel')
    a = p.parse_args()
    ligand = a.docked_ligand.resolve()
    if not ligand.is_file(): raise FileNotFoundError(ligand)
    out = a.output_dir.resolve()
    if out.exists() and any(out.iterdir()): raise RuntimeError(f'Output directory is not empty: {out}')
    out.mkdir(parents=True, exist_ok=True)
    shutil.copy2(ligand, out / f'docked_input{"".join(ligand.suffixes)}')
    run([a.obabel, str(ligand), '-O', 'ligand_pose1.sdf', '-f', '1', '-l', '1'], out)
    run([a.obabel, 'ligand_pose1.sdf', '-O', 'ligand_h.sdf', '-h'], out)
    run(['antechamber', '-i', 'ligand_h.sdf', '-fi', 'sdf', '-o', 'LIG-1.mol2', '-fo', 'mol2', '-at', 'gaff2', '-c', 'bcc', '-nc', str(a.charge), '-m', str(a.multiplicity), '-rn', 'LIG', '-s', '2'], out)
    run(['parmchk2', '-i', 'LIG-1.mol2', '-f', 'mol2', '-o', 'LIG.frcmod'], out)
    (out / 'tleap.in').write_text('''source oldff/leaprc.ff14SB\nsource leaprc.water.tip3p\nsource leaprc.gaff2\nloadamberparams frcmod.ionsjc_tip3p\nloadamberparams LIG.frcmod\nLIG = loadmol2 LIG-1.mol2\nsaveamberparm LIG LIG.prmtop LIG.inpcrd\nquit\n''')
    run(['tleap', '-f', 'tleap.in'], out)
    run(['python', '-c', "import parmed as pmd; parm=pmd.load_file('LIG.prmtop', 'LIG.inpcrd'); parm.save('gromacs.top', format='gromacs'); parm.save('gromacs.gro')"], out)
    print(f'Ligand force field ready: {out}')

if __name__ == '__main__': main()
