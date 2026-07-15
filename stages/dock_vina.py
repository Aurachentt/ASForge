#!/usr/bin/env python3
"""Run AutoDock Vina for one or more ligands with a stable pipeline contract."""
from __future__ import annotations
import argparse
import csv
import json
import subprocess
from pathlib import Path

SDF_SUFFIXES = ('.sdf', '.sdf.gz')
PDBQT_SUFFIX = '.pdbqt'


def is_ligand(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith(PDBQT_SUFFIX) or any(name.endswith(suffix) for suffix in SDF_SUFFIXES)


def collect_ligands(ligand_dir: Path) -> list[Path]:
    if not ligand_dir.is_dir():
        raise NotADirectoryError(ligand_dir)
    ligands = sorted(path for path in ligand_dir.iterdir() if path.is_file() and is_ligand(path))
    if not ligands:
        raise RuntimeError(f'No SDF/PDBQT ligands found: {ligand_dir}')
    return ligands


def prepare_pdbqt(ligand: Path, prepared_dir: Path, prepare_ligands: bool) -> Path:
    if ligand.name.lower().endswith('.pdbqt'):
        return ligand
    if not prepare_ligands:
        raise RuntimeError(f'Vina requires PDBQT ligand or --prepare-ligands true: {ligand}')
    prepared_dir.mkdir(parents=True, exist_ok=True)
    out = prepared_dir / f'{ligand.stem.replace(".sdf", "")}.pdbqt'
    subprocess.run(['obabel', str(ligand), '-O', str(out), '--partialcharge', 'gasteiger'], check=True)
    return out


def parse_affinity(log_path: Path) -> float | None:
    for line in log_path.read_text(errors='ignore').splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0].isdigit():
            try:
                return float(parts[1])
            except ValueError:
                continue
    return None


def bool_arg(value: str) -> bool:
    return value.lower() in {'1', 'true', 'yes', 'on'}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--vina-bin', required=True, type=Path)
    parser.add_argument('--receptor', required=True, type=Path, help='Prepared receptor PDBQT.')
    parser.add_argument('--ligand-dir', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--target', default='target')
    parser.add_argument('--center-x', required=True, type=float)
    parser.add_argument('--center-y', required=True, type=float)
    parser.add_argument('--center-z', required=True, type=float)
    parser.add_argument('--size-x', type=float, default=20.0)
    parser.add_argument('--size-y', type=float, default=20.0)
    parser.add_argument('--size-z', type=float, default=20.0)
    parser.add_argument('--exhaustiveness', type=int, default=8)
    parser.add_argument('--num-modes', type=int, default=9)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--prepare-ligands', type=bool_arg, default=False)
    args = parser.parse_args()

    vina_bin = args.vina_bin.resolve()
    receptor = args.receptor.resolve()
    ligand_dir = args.ligand_dir.resolve()
    output_dir = args.output_dir.resolve()
    if not vina_bin.exists():
        raise FileNotFoundError(vina_bin)
    if not receptor.is_file():
        raise FileNotFoundError(receptor)
    output_dir.mkdir(parents=True, exist_ok=True)
    prepared_dir = output_dir / 'prepared_ligands'
    rows = []

    for ligand in collect_ligands(ligand_dir):
        pdbqt = prepare_pdbqt(ligand.resolve(), prepared_dir, args.prepare_ligands)
        stem = ligand.name
        for suffix in ('.sdf.gz', '.sdf', '.pdbqt'):
            if stem.endswith(suffix):
                stem = stem[:-len(suffix)]
                break
        out_pdbqt = output_dir / f'{stem}_vina.pdbqt'
        log_path = output_dir / f'{stem}_vina.log'
        command = [
            str(vina_bin), '--receptor', str(receptor), '--ligand', str(pdbqt),
            '--center_x', str(args.center_x), '--center_y', str(args.center_y), '--center_z', str(args.center_z),
            '--size_x', str(args.size_x), '--size_y', str(args.size_y), '--size_z', str(args.size_z),
            '--exhaustiveness', str(args.exhaustiveness), '--num_modes', str(args.num_modes),
            '--out', str(out_pdbqt), '--log', str(log_path),
        ]
        if args.seed is not None:
            command += ['--seed', str(args.seed)]
        print('Command:')
        print(' '.join(command))
        subprocess.run(command, check=True)
        rows.append({'candidate_id': stem, 'target': args.target, 'status': 'success', 'affinity': parse_affinity(log_path), 'pose_file': str(out_pdbqt), 'log_file': str(log_path)})

    (output_dir / 'vina_results.json').write_text(json.dumps({'status': 'success', 'target': args.target, 'results': rows}, indent=2) + '\n')
    fields = ['candidate_id', 'target', 'backend', 'metric', 'score_direction', 'raw_score', 'status', 'pose_id', 'run_id']
    with (output_dir / 'vina_evidence.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields); writer.writeheader()
        for row in rows:
            writer.writerow({'candidate_id': row['candidate_id'], 'target': args.target, 'backend': 'vina', 'metric': 'affinity', 'score_direction': 'lower_is_better', 'raw_score': row['affinity'], 'status': row['status'], 'pose_id': row['pose_file'], 'run_id': ''})
    print(f'Vina docking complete: {output_dir / "vina_results.json"}')


if __name__ == '__main__':
    main()
