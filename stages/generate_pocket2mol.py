#!/usr/bin/env python3
"""Run Pocket2Mol as an optional pocket-conditioned molecule generator.

Pocket2Mol forks differ in CLI names and arguments. This wrapper supports a
configurable command template with placeholders while still exposing a stable
pipeline contract.
"""
from __future__ import annotations
import argparse
import json
import shlex
import subprocess
from pathlib import Path


def build_command(args: argparse.Namespace) -> list[str]:
    values = {
        'pocket2mol_dir': str(args.pocket2mol_dir),
        'pocket_pdb': str(args.pocket_pdb),
        'output_dir': str(args.output_dir),
        'num_samples': str(args.num_samples),
        'device': args.device,
        'checkpoint': str(args.checkpoint) if args.checkpoint else '',
        'config': str(args.config) if args.config else '',
    }
    if args.command_template:
        return [part.format(**values) for part in shlex.split(args.command_template)]
    entry = args.pocket2mol_dir / 'sample_for_pocket.py'
    if entry.is_file():
        command = ['python', str(entry), '--pocket', str(args.pocket_pdb), '--outdir', str(args.output_dir), '--num_samples', str(args.num_samples), '--device', args.device]
    else:
        command = ['python', '-m', 'pocket2mol.sample_for_pocket', '--pocket', str(args.pocket_pdb), '--outdir', str(args.output_dir), '--num_samples', str(args.num_samples), '--device', args.device]
    if args.checkpoint:
        command += ['--checkpoint', str(args.checkpoint)]
    if args.config:
        command += ['--config', str(args.config)]
    return command


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pocket2mol-dir', required=True, type=Path)
    parser.add_argument('--pocket-pdb', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--num-samples', type=int, default=10)
    parser.add_argument('--device', default='cuda:0')
    parser.add_argument('--checkpoint', type=Path)
    parser.add_argument('--config', type=Path)
    parser.add_argument('--conda-env')
    parser.add_argument('--command-template', help='Command with placeholders: {pocket_pdb}, {output_dir}, {num_samples}, {device}, {checkpoint}, {config}.')
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()

    args.pocket2mol_dir = args.pocket2mol_dir.resolve()
    args.pocket_pdb = args.pocket_pdb.resolve()
    args.output_dir = args.output_dir.resolve()
    if not args.pocket2mol_dir.is_dir():
        raise NotADirectoryError(args.pocket2mol_dir)
    if not args.pocket_pdb.is_file():
        raise FileNotFoundError(args.pocket_pdb)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    command = build_command(args)
    if args.conda_env:
        command = ['conda', 'run', '-n', args.conda_env, *command]
    manifest = {
        'generator': 'pocket2mol',
        'status': 'planned' if args.dry_run else 'running',
        'pocket_pdb': str(args.pocket_pdb),
        'output_dir': str(args.output_dir),
        'num_samples': args.num_samples,
        'command': command,
    }
    (args.output_dir / 'pocket2mol_command.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('Command:')
    print(' '.join(command))
    if args.dry_run:
        return
    subprocess.run(command, cwd=args.pocket2mol_dir, check=True)
    manifest['status'] = 'success'
    manifest['sdf_count'] = len(list(args.output_dir.rglob('*.sdf')))
    (args.output_dir / 'pocket2mol_command.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
