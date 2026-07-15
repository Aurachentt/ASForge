#!/usr/bin/env python3
"""Build a protein-ligand complex when needed and run PLIP interaction profiling."""
from __future__ import annotations
import argparse
import json
import re
import subprocess
from pathlib import Path


def build_complex(receptor: Path, ligand: Path, output: Path, obabel: str) -> None:
    ligand_pdb = output.with_name('ligand_pose.pdb')
    subprocess.run([obabel, str(ligand), '-O', str(ligand_pdb), '-f', '1', '-l', '1'], check=True)
    protein_lines = [line for line in receptor.read_text().splitlines() if not line.startswith(('TER','MASTER','END'))]
    ligand_lines = ligand_pdb.read_text().splitlines()
    maximum = 0
    for line in protein_lines:
        if line.startswith(('ATOM  ','HETATM')):
            try: maximum = max(maximum, int(line[6:11]))
            except ValueError: pass
    serial_map, atoms, conect = {}, [], []
    for line in ligand_lines:
        if line.startswith(('ATOM  ','HETATM')):
            old = int(line[6:11]); new = old + maximum; serial_map[old] = new
            changed = f'HETATM{new:5d}{line[11:]}'
            atoms.append(changed[:17] + 'LIG' + changed[20:])
    for line in ligand_lines:
        if not line.startswith('CONECT'): continue
        values = [int(value) for value in re.findall(r'\d+', line[6:])]
        mapped = [serial_map[value] for value in values if value in serial_map]
        if len(mapped) > 1: conect.append('CONECT' + ''.join(f'{value:5d}' for value in mapped))
    output.write_text('\n'.join([*protein_lines, *atoms, *conect, 'END']) + '\n')


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--complex-pdb',type=Path)
    parser.add_argument('--receptor-pdb',type=Path)
    parser.add_argument('--docked-ligand',type=Path)
    parser.add_argument('--output-dir',required=True,type=Path)
    parser.add_argument('--plip-bin',default='plip'); parser.add_argument('--obabel',default='obabel')
    args=parser.parse_args(); out=args.output_dir.resolve()
    if out.exists() and any(out.iterdir()): raise RuntimeError(f'Output directory is not empty: {out}')
    out.mkdir(parents=True,exist_ok=True)
    if args.complex_pdb:
        structure=args.complex_pdb.resolve()
        if not structure.is_file(): raise FileNotFoundError(structure)
    else:
        if not args.receptor_pdb or not args.docked_ligand:
            raise ValueError('Provide --complex-pdb or both --receptor-pdb and --docked-ligand')
        receptor, ligand=args.receptor_pdb.resolve(), args.docked_ligand.resolve()
        for path in (receptor,ligand):
            if not path.is_file(): raise FileNotFoundError(path)
        structure=out/'complex.pdb'; build_complex(receptor,ligand,structure,args.obabel)
    command=[args.plip_bin,'-f',str(structure),'-o',str(out),'-x','-t']
    print('+',' '.join(command),flush=True); subprocess.run(command,check=True)
    files=sorted(str(path.name) for path in out.iterdir() if path.is_file())
    (out/'plip_summary.json').write_text(json.dumps({'input':str(structure),'outputs':files},indent=2)+'\n')
    print(f'PLIP analysis ready: {out}')
if __name__=='__main__': main()
