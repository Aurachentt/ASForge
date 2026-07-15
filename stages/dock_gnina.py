#!/usr/bin/env python3
"""Run GNINA and emit all-pose, per-ligand-best, and ranking evidence tables."""
from __future__ import annotations
import argparse
import csv
import gzip
import os
import subprocess
from pathlib import Path

SDF_SUFFIXES=(".sdf",".sdf.gz")
PROPERTIES=('CNNscore','minimizedAffinity','CNNaffinity','CNN_VS','CNNaffinity_variance')


def is_sdf(path: Path) -> bool: return any(path.name.lower().endswith(suffix) for suffix in SDF_SUFFIXES)

def collect_ligands(ligand: str|None, ligand_dir: str|None, reference: str|None) -> list[Path]:
    paths=[]
    if ligand: paths.append(Path(ligand).expanduser().resolve())
    if ligand_dir:
        directory=Path(ligand_dir).expanduser().resolve()
        if not directory.exists(): raise FileNotFoundError(directory)
        paths.extend(sorted(path.resolve() for path in directory.iterdir() if path.is_file() and is_sdf(path)))
    if reference: paths.append(Path(reference).expanduser().resolve())
    unique=[]; seen=set()
    for path in paths:
        if path not in seen: seen.add(path); unique.append(path)
    if not unique: raise ValueError('Provide --ligand, --ligand-dir, or --reference-ligand')
    return unique


def stem(path: Path) -> str:
    return path.name[:-7] if path.name.endswith('.sdf.gz') else path.stem

def output_name(ligand: Path, output_dir: Path) -> Path: return output_dir/f'{stem(ligand)}_gnina.sdf.gz'

def sdf_records(path: Path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt') as handle: text=handle.read()
    return [record+'$$$$\n' for record in text.split('$$$$') if record.strip()]

def sdf_property(record: str, name: str):
    marker=f'> <{name}>'
    if marker not in record: return None
    try: return float(record.split(marker,1)[1].splitlines()[1].strip())
    except (IndexError,ValueError): return None


def write_tables(output_dir: Path, target: str, metric: str) -> None:
    rows=[]
    for file in sorted(output_dir.glob('*_gnina.sdf.gz')):
        candidate=file.name[:-13]
        for rank,record in enumerate(sdf_records(file),1):
            row={'candidate_id':candidate,'target':target,'pose_rank':rank,'pose_file':str(file)}
            row.update({name:sdf_property(record,name) for name in PROPERTIES}); rows.append(row)
    fields=['candidate_id','target','pose_rank',*PROPERTIES,'pose_file']
    with (output_dir/'gnina_all_poses.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields); writer.writeheader(); writer.writerows(rows)
    usable=[row for row in rows if row.get(metric) is not None]
    best={}
    for row in usable:
        candidate=row['candidate_id']
        if candidate not in best or row[metric]>best[candidate][metric]: best[candidate]=row
    best_rows=sorted(best.values(),key=lambda row:(-row[metric],row['candidate_id']))
    with (output_dir/'gnina_best_per_ligand.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields); writer.writeheader(); writer.writerows(best_rows)
    evidence_fields=['candidate_id','target','backend','metric','score_direction','raw_score','status','pose_id','run_id']
    with (output_dir/'gnina_evidence.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=evidence_fields); writer.writeheader()
        for row in best_rows:
            writer.writerow({'candidate_id':row['candidate_id'],'target':target,'backend':'gnina','metric':metric,
                             'score_direction':'higher_is_better','raw_score':row[metric],'status':'success',
                             'pose_id':f"{row['pose_file']}#{row['pose_rank']}",'run_id':''})
    print(f'GNINA summary: poses={len(rows)} ligands={len(best_rows)} metric={metric}')


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gnina-bin',required=True); parser.add_argument('--receptor',required=True); parser.add_argument('--autobox-ligand',required=True)
    parser.add_argument('--ligand'); parser.add_argument('--ligand-dir'); parser.add_argument('--reference-ligand')
    parser.add_argument('--reference-id',default='reference_ligand'); parser.add_argument('--target',default='target')
    parser.add_argument('--output-dir',required=True); parser.add_argument('--seed',type=int,default=42); parser.add_argument('--exhaustiveness',type=int,default=8); parser.add_argument('--num-modes',type=int,default=9)
    parser.add_argument('--selection-metric',default='CNN_VS'); parser.add_argument('--gpu'); parser.add_argument('--ld-library-path'); parser.add_argument('--dry-run',action='store_true')
    args=parser.parse_args(); gnina=Path(args.gnina_bin).expanduser().resolve(); receptor=Path(args.receptor).expanduser().resolve(); autobox=Path(args.autobox_ligand).expanduser().resolve(); output=Path(args.output_dir).expanduser().resolve()
    for path in (gnina,receptor,autobox):
        if not path.exists(): raise FileNotFoundError(path)
    ligands=collect_ligands(args.ligand,args.ligand_dir,args.reference_ligand); output.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy()
    if args.gpu is not None: env['CUDA_VISIBLE_DEVICES']=str(args.gpu)
    if args.ld_library_path:
        old=env.get('LD_LIBRARY_PATH',''); env['LD_LIBRARY_PATH']=args.ld_library_path if not old else f'{args.ld_library_path}:{old}'
    reference_path=Path(args.reference_ligand).expanduser().resolve() if args.reference_ligand else None
    for ligand in ligands:
        if not ligand.exists(): raise FileNotFoundError(ligand)
        candidate_id=args.reference_id if reference_path and ligand==reference_path else stem(ligand)
        out_path=output/f'{candidate_id}_gnina.sdf.gz'; log_path=output/f'{candidate_id}_gnina.log'
        command=[str(gnina),'-r',str(receptor),'-l',str(ligand),'--autobox_ligand',str(autobox),'-o',str(out_path),'--log',str(log_path),'--seed',str(args.seed),'--exhaustiveness',str(args.exhaustiveness),'--num_modes',str(args.num_modes)]
        print('Command:\n'+' '.join(command))
        if not args.dry_run: subprocess.run(command,check=True,env=env)
    if not args.dry_run: write_tables(output,args.target,args.selection_metric)


if __name__=='__main__': main()
