#!/usr/bin/env python3
"""Single entry point for the ASForge runtime."""
from __future__ import annotations
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RUNTIME = ROOT / '.asforge-runtime.json'
STAGE_ENV = {
    'prepare-pocket': 'targetdiff_env',
    'generate': 'targetdiff_env',
    'characterize': 'targetdiff_env',
    'generate-pocket2mol': 'targetdiff_env',
    'filter': 'targetdiff_env',
    'validate-docking': 'targetdiff_env',
    'dock': 'gnina_env',
    'dock-vina': 'md_env',
    'select-pose': 'targetdiff_env',
    'rank-dual': 'targetdiff_env',
    'parameterize': 'md_env',
    'solvate': 'md_env',
    'equilibrate': 'md_env',
    'analyze-md': 'md_env',
    'analyze-interactions': 'md_env',
    'mmgbsa': 'md_env',
    'rank-mmgbsa': 'md_env',
    'report': 'md_env',
    'finalize': 'md_env',
}
ORDER = ['prepare-pocket', 'generate', 'characterize', 'filter', 'dock', 'select-pose', 'parameterize', 'solvate', 'equilibrate', 'analyze-md', 'mmgbsa']


def load_runtime() -> dict:
    if not RUNTIME.is_file():
        raise RuntimeError(f'Runtime is not installed. Run: {ROOT / "scripts/install_environments.sh"} --gmx /path/to/gmx')
    return json.loads(RUNTIME.read_text())


def command_run(args: argparse.Namespace) -> int:
    runtime = load_runtime()
    if args.stage == 'all':
        start = args.from_stage or 'prepare-pocket'
        end = args.until or ('select-pose' if start == 'prepare-pocket' else 'mmgbsa')
        if ORDER.index(start) > ORDER.index(end):
            raise ValueError('--from-stage must not be after --until')
        stages = ORDER[ORDER.index(start):ORDER.index(end) + 1]
    else:
        stages = [args.stage]
    for stage in stages:
        env = runtime[STAGE_ENV[stage]]
        command = ['conda', 'run', '-n', env, 'python', str(ROOT / 'run_stage.py'), '--config', str(args.config.resolve()), '--stage', stage]
        if args.dry_run:
            command.append('--dry-run')
        print('+', ' '.join(command), flush=True)
        subprocess.run(command, check=True)
    return 0


def command_init(args: argparse.Namespace) -> int:
    runtime = load_runtime()
    output = args.config.resolve()
    if output.exists() and not args.force:
        raise FileExistsError(f'Config already exists: {output}; use --force to replace')
    cfg = json.loads((ROOT / 'configs/pipeline.example.json').read_text())
    cfg['run']['id'] = args.run_id
    for key in ('target_prep_dir','generation_dir','pocket2mol_dir','characterization_dir','filter_dir','docking_dir','docking_validation_dir','vina_dir','pose_selection_dir','dual_rank_dir','interaction_dir','ligand_parameter_dir','md_system_dir','trajectory_analysis_dir','mmgbsa_rank_dir','report_dir'):
        cfg['run'][key] = cfg['run'][key].replace('example_target_001', args.run_id)
    cfg['targetdiff']['repository'] = runtime['targetdiff_repo']
    cfg['targetdiff']['sampling_config'] = str(Path(runtime['targetdiff_repo']) / 'configs/sampling.yml')
    cfg['targetdiff']['conda_env'] = runtime['targetdiff_env']
    if runtime.get('pocket2mol_repo'):
        cfg['pocket2mol']['repository'] = runtime['pocket2mol_repo']
    cfg['docking']['gnina_bin'] = runtime['gnina_bin']
    cfg['docking']['ld_library_path'] = runtime['gnina_ld_library_path']
    if runtime.get('vina_bin'):
        cfg['vina']['vina_bin'] = runtime['vina_bin']
    cfg['md']['gmx'] = runtime['gmx']
    cfg['mmgbsa']['gmx'] = runtime['gmx']
    cfg['mmgbsa']['conda_env'] = runtime['md_env']
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(cfg, indent=2) + '\n')
    print(f'Created configuration: {output}')
    print('Set target structures, generation backend, docking receptor/autobox, MD protein, ligand charge, and MMGBSA input file.')
    return 0


def probe(command: list[str], label: str, env: dict | None = None) -> bool:
    try:
        subprocess.run(command, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        print(f'[OK] {label}')
        return True
    except (subprocess.CalledProcessError, FileNotFoundError):
        print(f'[FAIL] {label}')
        return False


def command_doctor(_: argparse.Namespace) -> int:
    runtime = load_runtime()
    status = True
    status &= probe([runtime['gmx'], '--version'], f'GROMACS: {runtime["gmx"]}')
    status &= probe(['conda','run','-n',runtime['targetdiff_env'],'python','-c','import torch, torch_scatter, torch_cluster, rdkit, pandas, scipy, sklearn, matplotlib; assert torch.cuda.is_available()'], 'TargetDiff/Pocket2Mol environment')
    status &= probe(['conda','run','-n',runtime['md_env'],'python','-c','import parmed; import subprocess; subprocess.run(["gmx_MMPBSA","--version"],check=True)'], 'MD/MMGBSA environment')
    status &= probe(['conda','run','-n',runtime['md_env'],'plip','--help'], 'PLIP environment')
    env = {'LD_LIBRARY_PATH': runtime['gnina_ld_library_path']}
    env.update({key: value for key, value in os.environ.items() if key not in env})
    status &= probe([runtime['gnina_bin'], '--help'], 'GNINA binary', env)
    if runtime.get('vina_bin'):
        status &= probe([runtime['vina_bin'], '--help'], 'AutoDock Vina binary')
    models_ok = (Path(runtime['targetdiff_repo']) / 'pretrained_models').is_dir()
    print('[OK] TargetDiff pretrained_models' if models_ok else '[FAIL] TargetDiff pretrained_models')
    status &= models_ok
    if runtime.get('pocket2mol_repo'):
        pocket2mol_ok = Path(runtime['pocket2mol_repo']).is_dir()
        print('[OK] Pocket2Mol repository' if pocket2mol_ok else '[FAIL] Pocket2Mol repository')
        status &= pocket2mol_ok
    return 0 if status else 1


def main() -> int:
    if len(sys.argv) > 1 and sys.argv[1] == 'install':
        return subprocess.call([str(ROOT / 'scripts/install_environments.sh'), *sys.argv[2:]])
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    install = sub.add_parser('install', help='Create environments and install external tools')
    install.add_argument('arguments', nargs=argparse.REMAINDER)
    init = sub.add_parser('init', help='Create a run configuration from installed runtime')
    init.add_argument('--config', required=True, type=Path)
    init.add_argument('--run-id', required=True)
    init.add_argument('--force', action='store_true')
    sub.add_parser('doctor', help='Verify GROMACS, environments, models, GNINA, and optional Vina/Pocket2Mol')
    run = sub.add_parser('run', help='Execute one pipeline stage')
    run.add_argument('--config', required=True, type=Path)
    run.add_argument('--stage', required=True, choices=[*STAGE_ENV.keys(), 'all'])
    run.add_argument('--from-stage', choices=ORDER)
    run.add_argument('--until', choices=ORDER)
    run.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    if args.command == 'init':
        return command_init(args)
    if args.command == 'doctor':
        return command_doctor(args)
    return command_run(args)


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f'ERROR: {error}', file=sys.stderr)
        raise SystemExit(1)
