#!/usr/bin/env python3
"""Apply validated, allowlisted configuration updates requested through ASForge."""
from __future__ import annotations
import argparse
import json
import time
from pathlib import Path
from typing import Any

FIELD_TYPES = {
    'target.name': str, 'target.full_complex': str, 'target.ligand_resname': str, 'target.pocket_radius_angstrom': (int,float),
    'targetdiff.repository': str, 'targetdiff.sampling_config': str, 'targetdiff.conda_env': str, 'targetdiff.device': str,
    'targetdiff.num_samples': int, 'targetdiff.batch_size': int,
    'pocket2mol.repository': str, 'pocket2mol.checkpoint': (str,type(None)), 'pocket2mol.config': (str,type(None)),
    'pocket2mol.conda_env': str, 'pocket2mol.device': str, 'pocket2mol.num_samples': int,
    'characterization.generated': str, 'characterization.smiles_column': str, 'characterization.fingerprint_radius': int,
    'characterization.fingerprint_bits': int, 'characterization.plots': bool, 'characterization.reference_sets': list,
    'filter.mode': str, 'filter.lipinski_max_violations': int, 'filter.mw_max': (int,float), 'filter.hbd_max': int,
    'filter.hba_max': int, 'filter.rotatable_max': int, 'filter.tpsa_max': (int,float),
    'filter.logp_min': (int,float,type(None)), 'filter.logp_max': (int,float),
    'docking.gnina_bin': str, 'docking.target': str, 'docking.receptor': str, 'docking.autobox_ligand': str,
    'docking.reference_ligand': str, 'docking.reference_id': str, 'docking.seed': int, 'docking.exhaustiveness': int,
    'docking.num_modes': int, 'docking.ligand_dir': str, 'docking.ld_library_path': (str,type(None)), 'docking.gpu': (int,str,type(None)), 'docking.selection_metric': str,
    'vina.vina_bin': str, 'vina.target': str, 'vina.receptor_pdbqt': str, 'vina.center_x': (int,float), 'vina.center_y': (int,float),
    'vina.center_z': (int,float), 'vina.size_x': (int,float), 'vina.size_y': (int,float), 'vina.size_z': (int,float),
    'vina.seed': int, 'vina.exhaustiveness': int, 'vina.num_modes': int, 'vina.prepare_ligands': bool,
    'pose_selection.target': str, 'pose_selection.metric': str, 'pose_selection.lowest': bool, 'dual_target.required_targets': list, 'dual_target.evidence_files': list, 'dual_target.reference_id': str,
    'md.protein': str, 'md.docked_ligand': str, 'md.ligand_charge': int, 'md.ligand_multiplicity': int,
    'md.mdp_dir': str, 'md.box_distance_nm': (int,float), 'md.salt_molar': (int,float), 'md.gmx': str, 'md.threads': int,
    'md.run_production': bool, 'md.temperature_k': (int,float), 'md.pressure_bar': (int,float),
    'md.nvt_ps': (int,float), 'md.npt_ps': (int,float), 'md.production_ps': (int,float),
    'md.timestep_ps': (int,float), 'md.trajectory_interval_ps': (int,float), 'md.cutoff_nm': (int,float),
    'md.equilibration_barostat': str, 'md.production_barostat': str,
    'trajectory_analysis.begin_ps': (int,float,type(None)), 'trajectory_analysis.end_ps': (int,float,type(None)),
    'trajectory_analysis.gmx': str, 'mmgbsa.input_file': str, 'mmgbsa.conda_env': str, 'mmgbsa.gmx': str,
    'mmgbsa.begin_ps': (int,float,type(None)), 'mmgbsa.end_ps': (int,float,type(None)), 'mmgbsa.interval_ps': (int,float),
    'mmgbsa.candidate_id': str, 'mmgbsa.target': str, 'mmgbsa.reference_id': str, 'mmgbsa.evidence_files': list,
    'interactions.complex_pdb': (str,type(None)), 'interactions.receptor_pdb': str,
    'interactions.docked_ligand': str, 'interactions.plip_bin': str, 'agent.enforce_policy': bool,
}
POSITIVE = {
    'target.pocket_radius_angstrom','targetdiff.num_samples','targetdiff.batch_size','pocket2mol.num_samples',
    'characterization.fingerprint_radius','characterization.fingerprint_bits','docking.exhaustiveness','docking.num_modes',
    'vina.size_x','vina.size_y','vina.size_z','vina.exhaustiveness','vina.num_modes','md.box_distance_nm','md.threads',
    'md.temperature_k','md.nvt_ps','md.npt_ps','md.production_ps','md.timestep_ps','md.trajectory_interval_ps',
    'md.cutoff_nm','mmgbsa.interval_ps',
}
BAROSTATS = {'berendsen':'Berendsen','parrinello-rahman':'Parrinello-Rahman','c-rescale':'C-rescale','no':'no'}


def set_nested(config: dict[str,Any], dotted: str, value: Any) -> Any:
    section,key=dotted.split('.',1); target=config.setdefault(section,{})
    before=target.get(key); target[key]=value; return before


def validate(updates: dict[str,Any]) -> None:
    unknown=sorted(set(updates)-set(FIELD_TYPES))
    if unknown: raise ValueError(f'Unsupported configuration fields: {unknown}')
    for key,value in updates.items():
        if not isinstance(value,FIELD_TYPES[key]) or isinstance(value,bool) and FIELD_TYPES[key] is not bool:
            raise ValueError(f'{key} has invalid type: {type(value).__name__}')
        if key in POSITIVE and value <= 0: raise ValueError(f'{key} must be positive')
    if 'filter.mode' in updates and updates['filter.mode'] not in {'lipinski-veber','strict'}: raise ValueError('filter.mode must be lipinski-veber or strict')
    for key in ('md.equilibration_barostat','md.production_barostat'):
        if key in updates:
            normalized=str(updates[key]).strip().lower()
            if normalized not in BAROSTATS: raise ValueError(f'{key} must be one of {sorted(BAROSTATS)}')
            updates[key]=BAROSTATS[normalized]
    for key in ('md.salt_molar',):
        if key in updates and not 0 <= float(updates[key]) <= 1: raise ValueError(f'{key} must be between 0 and 1 M')
    low,high=updates.get('filter.logp_min'),updates.get('filter.logp_max')
    if low is not None and high is not None and float(low)>=float(high): raise ValueError('filter.logp_min must be lower than filter.logp_max')
    begin,end=updates.get('mmgbsa.begin_ps'),updates.get('mmgbsa.end_ps')
    if begin is not None and end is not None and float(begin)>=float(end): raise ValueError('mmgbsa.begin_ps must be lower than mmgbsa.end_ps')


def run_dir(config_path: Path, config: dict[str,Any]) -> Path:
    value=config.get('run',{}).get('manifest_dir') or Path(config.get('run',{}).get('target_prep_dir','../runs/unknown/01_target_prep')).parent
    path=Path(value); path=(config_path.parent/path).resolve() if not path.is_absolute() else path.resolve()
    if path.name.startswith('0'): path=path.parent
    path.mkdir(parents=True,exist_ok=True); return path


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--config',required=True,type=Path)
    parser.add_argument('--set',action='append',default=[],metavar='DOTTED_KEY=JSON_VALUE'); parser.add_argument('--updates-json')
    parser.add_argument('--request',help='Original natural-language request recorded for provenance; values still come from validated structured updates.')
    parser.add_argument('--dry-run',action='store_true'); args=parser.parse_args(); path=args.config.expanduser().resolve()
    if not path.is_file(): raise FileNotFoundError(path)
    updates=json.loads(args.updates_json) if args.updates_json else {}
    if not isinstance(updates,dict): raise ValueError('--updates-json must contain a JSON object')
    for item in args.set:
        if '=' not in item: raise ValueError(f'Expected DOTTED_KEY=JSON_VALUE: {item}')
        key,value=item.split('=',1); updates[key]=json.loads(value)
    if not updates: raise ValueError('No structured configuration updates supplied')
    validate(updates); config=json.loads(path.read_text()); changes={}
    for key,value in updates.items(): changes[key]={'before':set_nested(config,key,value),'after':value}
    result={'status':'planned' if args.dry_run else 'success','config':str(path),'request':args.request,'updates':updates,'changes':changes}
    if not args.dry_run:
        path.write_text(json.dumps(config,indent=2)+'\n'); result['time_epoch']=time.time(); log=run_dir(path,config)/'configuration_updates.jsonl'
        with log.open('a') as handle: handle.write(json.dumps(result,sort_keys=True)+'\n')
        result['log']=str(log)
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=='__main__': main()
