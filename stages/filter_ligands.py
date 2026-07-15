#!/usr/bin/env python3
"""Deduplicate SDF molecules and apply deterministic drug-likeness rules."""
from __future__ import annotations
import argparse, csv
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors


def main() -> None:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',required=True,type=Path); p.add_argument('--output-dir',required=True,type=Path)
    p.add_argument('--mode',choices=['lipinski-veber','strict'],default='lipinski-veber')
    p.add_argument('--lipinski-max-violations',type=int,default=1)
    p.add_argument('--mw-max',type=float,default=500); p.add_argument('--hbd-max',type=int,default=5); p.add_argument('--hba-max',type=int,default=10)
    p.add_argument('--rotatable-max',type=int,default=10); p.add_argument('--tpsa-max',type=float,default=140)
    p.add_argument('--logp-min',type=float); p.add_argument('--logp-max',type=float,default=5.0)
    a=p.parse_args(); source=a.input_dir.resolve(); out=a.output_dir.resolve()
    if not source.is_dir(): raise NotADirectoryError(source)
    if out.exists() and any(out.iterdir()): raise RuntimeError(f'Output directory is not empty: {out}')
    if a.lipinski_max_violations < 0: raise ValueError('--lipinski-max-violations must be nonnegative')
    out.mkdir(parents=True,exist_ok=True); seen=set(); rows=[]
    files=sorted([*source.glob('*.sdf'),*source.glob('*.sdf.gz')])
    for file in files:
        for index,mol in enumerate(Chem.ForwardSDMolSupplier(str(file),removeHs=False)):
            if mol is None: continue
            smiles=Chem.MolToSmiles(Chem.RemoveHs(mol),canonical=True)
            if smiles in seen: continue
            seen.add(smiles)
            values={'mw':Descriptors.MolWt(mol),'hbd':Lipinski.NumHDonors(mol),'hba':Lipinski.NumHAcceptors(mol),'rotatable':Lipinski.NumRotatableBonds(mol),'tpsa':rdMolDescriptors.CalcTPSA(mol),'logp':Crippen.MolLogP(mol)}
            lipinski=[]
            if values['mw'] > a.mw_max: lipinski.append('MW')
            if values['hbd'] > a.hbd_max: lipinski.append('HBD')
            if values['hba'] > a.hba_max: lipinski.append('HBA')
            if values['logp'] > a.logp_max or (a.logp_min is not None and values['logp'] < a.logp_min): lipinski.append('logP')
            veber=[]
            if values['rotatable'] > a.rotatable_max: veber.append('RB')
            if values['tpsa'] > a.tpsa_max: veber.append('TPSA')
            passed=(len(lipinski)<=a.lipinski_max_violations and not veber) if a.mode=='lipinski-veber' else (not lipinski and not veber)
            identifier=f'{file.stem.replace(".sdf", "")}_{index:04d}'
            rows.append({'id':identifier,'source':str(file),'smiles':smiles,'pass':passed,'mode':a.mode,'lipinski_violations':';'.join(lipinski),'lipinski_violation_count':len(lipinski),'veber_violations':';'.join(veber),**values})
            if passed:
                mol.SetProp('_Name',identifier)
                writer=Chem.SDWriter(str(out/f'{identifier}.sdf')); writer.write(mol); writer.close()
    with (out/'filter_manifest.csv').open('w',newline='') as handle:
        fields=['id','source','smiles','pass','mode','lipinski_violations','lipinski_violation_count','veber_violations','mw','hbd','hba','rotatable','tpsa','logp']
        writer=csv.DictWriter(handle,fieldnames=fields); writer.writeheader(); writer.writerows(rows)
    print(f'Unique molecules: {len(rows)}; passed: {sum(bool(x["pass"]) for x in rows)}; output: {out}')
if __name__=='__main__': main()
