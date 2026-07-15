#!/usr/bin/env python3
"""Run one bounded pipeline stage from a JSON configuration."""
from __future__ import annotations
import argparse
import json
import re
import sys
from pathlib import Path

from stages.common import prepare_policy_transition, required, resolve_path, run_logged

ROOT = Path(__file__).resolve().parent
STAGES = {
    'prepare-pocket': 'prepare_pocket.py',
    'generate': 'generate_targetdiff.py',
    'characterize': 'characterize_ligands.py',
    'generate-pocket2mol': 'generate_pocket2mol.py',
    'filter': 'filter_ligands.py',
    'validate-docking': 'validate_docking.py',
    'dock': 'dock_gnina.py',
    'dock-vina': 'dock_vina.py',
    'select-pose': 'select_best_gnina_pose.py',
    'rank-dual': 'rank_dual_target_candidates.py',
    'parameterize': 'parameterize_ligand.py',
    'solvate': 'solvate_system.py',
    'equilibrate': 'run_equilibration.py',
    'analyze-md': 'analyze_trajectory.py',
    'analyze-interactions': 'analyze_interactions_plip.py',
    'mmgbsa': 'run_mmgbsa.py',
    'rank-mmgbsa': 'rank_mmgbsa_candidates.py',
    'report': 'generate_provenance_report.py',
    'finalize': 'finalize_workflow.py',
}


def path(value: str, base: Path) -> str:
    return resolve_path(value, base)


def executable(value: str, base: Path) -> str:
    if '/' not in value and not value.startswith('~'):
        return value
    return resolve_path(value, base)

def safe_target_name(value: str) -> str:
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip()).strip("._-")
    if not name:
        raise ValueError(f"Target name cannot be converted to a safe directory: {value!r}")
    return name


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--stage', required=True, choices=STAGES)
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    config_path = args.config.resolve()
    cfg = json.loads(config_path.read_text())
    base = config_path.parent
    run = cfg['run']
    target = cfg['target']
    stage = args.stage
    command = [sys.executable, str(ROOT / 'stages' / STAGES[stage])]

    if stage == 'prepare-pocket':
        command += ['--structure', path(required(target, 'full_complex'), base), '--ligand-resname', required(target, 'ligand_resname'), '--radius', str(target.get('pocket_radius_angstrom', 10.0)), '--output-dir', path(run['target_prep_dir'], base)]
    elif stage == 'generate':
        item = cfg['targetdiff']
        command += ['--targetdiff-dir', path(required(item, 'repository'), base), '--config', path(required(item, 'sampling_config'), base), '--pocket-pdb', path(item.get('pocket_pdb', str(Path(run['target_prep_dir']) / 'pocket.pdb')), base), '--result-path', path(run['generation_dir'], base), '--num-samples', str(item.get('num_samples', 10)), '--batch-size', str(item.get('batch_size', 10)), '--device', str(item.get('device', 'cuda:0'))]
        if item.get('conda_env'):
            command += ['--conda-env', str(item['conda_env'])]
    elif stage == 'characterize':
        item = cfg.get('characterization', {})
        command += ['--generated', path(item.get('generated', str(Path(run['generation_dir']) / 'sdf')), base), '--output-dir', path(run['characterization_dir'], base), '--smiles-column', str(item.get('smiles_column', 'smiles')), '--fingerprint-radius', str(item.get('fingerprint_radius', 2)), '--fingerprint-bits', str(item.get('fingerprint_bits', 2048))]
        for reference in item.get('reference_sets', []):
            command += ['--reference', f"{required(reference, 'name')}={path(required(reference, 'path'), base)}"]
        if not item.get('plots', True):
            command += ['--no-plots']
    elif stage == 'generate-pocket2mol':
        item = cfg['pocket2mol']
        command += ['--pocket2mol-dir', path(required(item, 'repository'), base), '--pocket-pdb', path(item.get('pocket_pdb', str(Path(run['target_prep_dir']) / 'pocket.pdb')), base), '--output-dir', path(run.get('pocket2mol_dir', run['generation_dir']), base), '--num-samples', str(item.get('num_samples', 10)), '--device', str(item.get('device', 'cuda:0'))]
        if item.get('checkpoint'):
            command += ['--checkpoint', path(item['checkpoint'], base)]
        if item.get('config'):
            command += ['--config', path(item['config'], base)]
        if item.get('conda_env'):
            command += ['--conda-env', str(item['conda_env'])]
        if item.get('command_template'):
            command += ['--command-template', str(item['command_template'])]
    elif stage == 'filter':
        item = cfg.get('filter', {})
        command += ['--input-dir', path(item.get('input_dir', str(Path(run['generation_dir']) / 'sdf')), base), '--output-dir', path(run['filter_dir'], base), '--mode', str(item.get('mode', 'lipinski-veber')), '--lipinski-max-violations', str(item.get('lipinski_max_violations', 1)), '--mw-max', str(item.get('mw_max', 500)), '--hbd-max', str(item.get('hbd_max', 5)), '--hba-max', str(item.get('hba_max', 10)), '--rotatable-max', str(item.get('rotatable_max', 10)), '--tpsa-max', str(item.get('tpsa_max', 140)), '--logp-max', str(item.get('logp_max', 5.0))]
        if item.get('logp_min') is not None:
            command += ['--logp-min', str(item['logp_min'])]
    elif stage == 'validate-docking':
        command += ['--config', str(config_path), '--output-dir', path(run['docking_validation_dir'], base)]
    elif stage == 'dock':
        item = cfg['docking']
        target_id = str(item.get('target', target.get('name', 'target')))
        docking_output = Path(path(run['docking_dir'], base)) / safe_target_name(target_id)
        command += ['--gnina-bin', executable(required(item, 'gnina_bin'), base), '--receptor', path(required(item, 'receptor'), base), '--autobox-ligand', path(required(item, 'autobox_ligand'), base), '--ligand-dir', path(item.get('ligand_dir', str(Path(run['filter_dir']))), base), '--output-dir', str(docking_output), '--seed', str(item.get('seed', 42)), '--exhaustiveness', str(item.get('exhaustiveness', 8)), '--num-modes', str(item.get('num_modes', 9)), '--target', target_id, '--selection-metric', str(item.get('selection_metric', 'CNN_VS')), '--reference-id', str(item.get('reference_id', 'crizotinib'))]
        if item.get('reference_ligand'):
            command += ['--reference-ligand', path(item['reference_ligand'], base)]
        if item.get('gpu') is not None:
            command += ['--gpu', str(item['gpu'])]
        if item.get('ld_library_path'):
            command += ['--ld-library-path', path(item['ld_library_path'], base)]
    elif stage == 'dock-vina':
        item = cfg['vina']
        target_id = str(item.get('target', target.get('name', 'target')))
        vina_output = Path(path(run.get('vina_dir', run['docking_dir']), base)) / safe_target_name(target_id)
        command += ['--vina-bin', executable(required(item, 'vina_bin'), base), '--receptor', path(required(item, 'receptor_pdbqt'), base), '--ligand-dir', path(item.get('ligand_dir', str(Path(run['filter_dir']))), base), '--output-dir', str(vina_output), '--target', target_id, '--center-x', str(required(item, 'center_x')), '--center-y', str(required(item, 'center_y')), '--center-z', str(required(item, 'center_z')), '--size-x', str(item.get('size_x', 20)), '--size-y', str(item.get('size_y', 20)), '--size-z', str(item.get('size_z', 20)), '--exhaustiveness', str(item.get('exhaustiveness', 8)), '--num-modes', str(item.get('num_modes', 9))]
        if item.get('seed') is not None:
            command += ['--seed', str(item['seed'])]
        if item.get('prepare_ligands') is not None:
            command += ['--prepare-ligands', str(item['prepare_ligands']).lower()]
    elif stage == 'select-pose':
        item = cfg.get('pose_selection', {})
        target_id = str(item.get('target', cfg.get('docking', {}).get('target', target.get('name', 'target'))))
        default_docking_dir = Path(path(run['docking_dir'], base)) / safe_target_name(target_id)
        command += ['--docking-dir', path(item['docking_dir'], base) if item.get('docking_dir') else str(default_docking_dir), '--output', path(item.get('output', str(Path(run.get('pose_selection_dir', run['docking_dir'])) / 'best_pose.sdf')), base), '--metric', str(item.get('metric', 'CNN_VS'))]
        if item.get('lowest'):
            command += ['--lowest']
    elif stage == 'rank-dual':
        item = cfg['dual_target']
        evidence_files = list(item.get("evidence_files", []))
        if not evidence_files:
            for required_target in item.get("required_targets", []):
                slug = safe_target_name(str(required_target))
                candidates = [
                    Path(path(run["docking_dir"], base)) / slug / "gnina_evidence.csv",
                    Path(path(run.get("vina_dir", run["docking_dir"]), base)) / slug / "vina_evidence.csv",
                ]
                found = [candidate for candidate in candidates if candidate.is_file()]
                if not found:
                    raise FileNotFoundError(f"No docking evidence found for target {required_target}: {candidates}")
                evidence_files.extend(str(candidate) for candidate in found)
        if not evidence_files:
            evidence_files = [required(item, "evidence_table")]
        for evidence_file in evidence_files:
            command += ["--input", path(str(evidence_file), base)]
        command += ['--policy', path(cfg.get('policy_file', 'workflow_policy.yaml'), base), '--output-dir', path(run['dual_rank_dir'], base)]
        for required_target in item.get('required_targets', []):
            command += ['--required-target', str(required_target)]
        reference_id = item.get('reference_id') or cfg.get('docking', {}).get('reference_id')
        if reference_id:
            command += ['--reference-id', str(reference_id)]
    elif stage == 'analyze-interactions':
        item = cfg['interactions']
        command += ['--output-dir', path(run['interaction_dir'], base), '--plip-bin', executable(item.get('plip_bin', 'plip'), base)]
        if item.get('complex_pdb'):
            command += ['--complex-pdb', path(item['complex_pdb'], base)]
        else:
            command += ['--receptor-pdb', path(required(item, 'receptor_pdb'), base), '--docked-ligand', path(required(item, 'docked_ligand'), base), '--obabel', executable(item.get('obabel', 'obabel'), base)]
    elif stage == 'parameterize':
        item = cfg['md']
        command += ['--docked-ligand', path(required(item, 'docked_ligand'), base), '--output-dir', path(run['ligand_parameter_dir'], base), '--charge', str(required(item, 'ligand_charge')), '--multiplicity', str(item.get('ligand_multiplicity', 1))]
    elif stage == 'solvate':
        item = cfg['md']
        command += ['--protein', path(required(item, 'protein'), base), '--ligand-dir', path(run['ligand_parameter_dir'], base), '--output-dir', path(run['md_system_dir'], base), '--box-distance', str(item.get('box_distance_nm', 1.0)), '--salt', str(item.get('salt_molar', 0.15))]
        command += ['--temperature-k', str(item.get('temperature_k', 310.15)), '--pressure-bar', str(item.get('pressure_bar', 1.0)), '--nvt-ps', str(item.get('nvt_ps', 1000)), '--npt-ps', str(item.get('npt_ps', 2000)), '--production-ps', str(item.get('production_ps', 200000)), '--timestep-ps', str(item.get('timestep_ps', 0.002)), '--trajectory-interval-ps', str(item.get('trajectory_interval_ps', 10)), '--cutoff-nm', str(item.get('cutoff_nm', 1.2)), '--equilibration-barostat', str(item.get('equilibration_barostat', 'Berendsen')), '--production-barostat', str(item.get('production_barostat', 'Parrinello-Rahman'))]
        if item.get('mdp_dir'):
            command += ['--mdp-dir', path(item['mdp_dir'], base)]
        if item.get('gmx'):
            command += ['--gmx', str(item['gmx'])]
    elif stage == 'equilibrate':
        item = cfg['md']
        command += ['--system-dir', path(run['md_system_dir'], base), '--threads', str(item.get('threads', 12))]
        if item.get('run_production'):
            command += ['--run-production']
        if item.get('gmx'):
            command += ['--gmx', str(item['gmx'])]
    elif stage == "analyze-md":
        item = cfg.get('trajectory_analysis', {})
        command += ['--system-dir', path(run['md_system_dir'], base), '--output-dir', path(run['trajectory_analysis_dir'], base)]
        if item.get('gmx') or cfg.get('md', {}).get('gmx'):
            command += ['--gmx', str(item.get('gmx', cfg.get('md', {}).get('gmx')))]
        if item.get('begin_ps') is not None:
            command += ['--begin-ps', str(item['begin_ps'])]
        if item.get("end_ps") is not None:
            command += ["--end-ps", str(item["end_ps"])]
        policy_path = path(cfg.get("policy_file", "workflow_policy.yaml"), base)
        try:
            import yaml
            policy = yaml.safe_load(Path(policy_path).read_text()) or {}
        except ImportError as exc:
            raise RuntimeError("PyYAML is required to enforce MD policy") from exc
        md_policy = policy.get("md", {})
        command += ["--max-ligand-rmsd-nm", str(md_policy.get("max_ligand_rmsd_nm", 0.30))]
        if md_policy.get("require_pose_stability", False):
            command += ["--require-pose-stability"]
    elif stage == "mmgbsa":
        item = cfg['mmgbsa']
        command += ['--system-dir', path(run['md_system_dir'], base), '--input', path(required(item, 'input_file'), base)]
        if item.get('begin_ps') is not None:
            command += ['--begin-ps', str(item['begin_ps'])]
        if item.get('end_ps') is not None:
            command += ['--end-ps', str(item['end_ps'])]
        if item.get('interval_ps') is not None:
            command += ['--interval-ps', str(item['interval_ps'])]
        if item.get('gmx'):
            command += ['--gmx', str(item['gmx'])]
        if item.get("conda_env"):
            command += ["--conda-env", str(item["conda_env"])]
        command += ["--candidate-id", str(item.get("candidate_id", "candidate")), "--target", str(item.get("target", target.get("name", "target")))]
    elif stage == "rank-mmgbsa":
        item = cfg["mmgbsa"]
        evidence_files = item.get("evidence_files", [])
        if not evidence_files:
            raise ValueError("mmgbsa.evidence_files is required for rank-mmgbsa")
        for evidence_file in evidence_files:
            command += ["--input", path(evidence_file, base)]
        command += ["--policy", path(cfg.get("policy_file", "workflow_policy.yaml"), base), "--output-dir", path(run["mmgbsa_rank_dir"], base)]
        for required_target in cfg.get("dual_target", {}).get("required_targets", []):
            command += ["--required-target", str(required_target)]
        reference_id = item.get("reference_id") or cfg.get("dual_target", {}).get("reference_id")
        if reference_id:
            command += ["--reference-id", str(reference_id)]
    elif stage == "report":
        run_dir = Path(path(run.get("manifest_dir", str(Path(run["target_prep_dir"]).parent)), base))
        command += ["--manifest", str(run_dir / "manifest.jsonl"), "--policy", path(cfg.get("policy_file", "workflow_policy.yaml"), base), "--output-dir", path(run["report_dir"], base)]
        for report_path in [Path(path(run.get("dual_rank_dir", ""), base)) / "decision_report.json", Path(path(run.get("mmgbsa_rank_dir", ""), base)) / "mmgbsa_decision_report.json"]:
            if report_path.is_file():
                command += ["--decision-report", str(report_path)]
    else:
        policy_file = path(cfg.get("policy_file", "workflow_policy.yaml"), base)
        decision_report = Path(path(run["mmgbsa_rank_dir"], base)) / "mmgbsa_decision_report.json"
        command += ["--policy", policy_file, "--output-dir", path(run["report_dir"], base)]
        if decision_report.is_file():
            command += ["--mmgbsa-decision-report", str(decision_report)]

    transition = prepare_policy_transition(config_path, stage, args.dry_run)
    run_logged(command, config_path, stage, args.dry_run, transition)


if __name__ == '__main__':
    main()
