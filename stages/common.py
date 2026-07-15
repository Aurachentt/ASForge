"""Shared helpers for auditable, policy-constrained stage execution."""
from __future__ import annotations
import hashlib
import json
import os
import platform
import re
import subprocess
import time
import traceback
from pathlib import Path
from typing import Any

MAIN_TRANSITIONS: dict[str, tuple[set[str], str]] = {
    'prepare-pocket': ({'INITIALIZED'}, 'TARGET_VALIDATED'),
    'generate': ({'TARGET_VALIDATED'}, 'CANDIDATES_GENERATED'),
    'characterize': ({'CANDIDATES_GENERATED'}, 'CANDIDATES_CHARACTERIZED'),
    'generate-pocket2mol': ({'TARGET_VALIDATED'}, 'CANDIDATES_GENERATED'),
    'filter': ({'CANDIDATES_GENERATED', 'CANDIDATES_CHARACTERIZED'}, 'CANDIDATES_FILTERED'),
    'validate-docking': ({'CANDIDATES_FILTERED'}, 'CANDIDATES_FILTERED'),
    'dock': ({'CANDIDATES_FILTERED', 'TARGET_DOCKING_IN_PROGRESS', 'DOCKING_COMPLETED'}, 'DOCKING_COMPLETED'),
    'dock-vina': ({'CANDIDATES_FILTERED', 'TARGET_DOCKING_IN_PROGRESS', 'DOCKING_COMPLETED'}, 'DOCKING_COMPLETED'),
    'select-pose': ({'DOCKING_COMPLETED'}, 'MD_SELECTED'),
    'analyze-interactions': ({'MD_SELECTED'}, 'MD_SELECTED'),
    'rank-dual': ({'DUAL_DOCKING_COMPLETED'}, 'MD_SELECTED'),
    'parameterize': ({'MD_SELECTED'}, 'LIGAND_PARAMETERIZED'),
    'solvate': ({'LIGAND_PARAMETERIZED'}, 'MD_SYSTEM_PREPARED'),
    'equilibrate': ({'MD_SYSTEM_PREPARED'}, 'MD_COMPLETED'),
    'analyze-md': ({'MD_COMPLETED'}, 'MD_ANALYZED'),
    'mmgbsa': ({'MD_COMPLETED', 'MD_ANALYZED', 'MMGBSA_COMPLETED'}, 'MMGBSA_COMPLETED'),
    'rank-mmgbsa': ({'MMGBSA_COMPLETED'}, 'FINAL_CANDIDATES_SELECTED'),
    'report': ({'INITIALIZED', 'TARGET_VALIDATED', 'CANDIDATES_GENERATED', 'CANDIDATES_CHARACTERIZED', 'CANDIDATES_FILTERED', 'TARGET_DOCKING_IN_PROGRESS', 'DOCKING_COMPLETED', 'DUAL_DOCKING_COMPLETED', 'MD_SELECTED', 'LIGAND_PARAMETERIZED', 'MD_SYSTEM_PREPARED', 'MD_COMPLETED', 'MD_ANALYZED', 'MMGBSA_COMPLETED', 'FINAL_CANDIDATES_SELECTED', 'WORKFLOW_COMPLETED'}, 'INITIALIZED'),
    'finalize': ({'MMGBSA_COMPLETED', 'FINAL_CANDIDATES_SELECTED'}, 'WORKFLOW_COMPLETED'),
}


def resolve_path(value: str, base: Path) -> str:
    value_path = Path(value).expanduser()
    return str((base / value_path).resolve()) if not value_path.is_absolute() else str(value_path)


def required(section: dict[str, Any], key: str) -> str:
    value = section.get(key)
    if value in (None, ''):
        raise ValueError(f'Missing required configuration key: {key}')
    return str(value)


def sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def run_dir_for_config(config_path: Path, cfg: dict[str, Any] | None = None) -> Path:
    cfg = cfg or json.loads(config_path.read_text())
    base = config_path.parent
    run = cfg.get('run', {})
    run_dir_value = run.get('manifest_dir') or Path(run.get('target_prep_dir', '../runs/unknown/01_target_prep')).parent
    run_dir = Path(resolve_path(str(run_dir_value), base))
    if run_dir.name.startswith('0'):
        run_dir = run_dir.parent
    run_dir.mkdir(parents=True, exist_ok=True)
    return run_dir


def command_file_hashes(command: list[str]) -> dict[str, str]:
    hashes: dict[str, str] = {}
    skip_next = False
    for index, token in enumerate(command):
        if skip_next:
            skip_next = False
            continue
        if token.startswith('-') and index + 1 < len(command):
            candidate = Path(command[index + 1])
            if candidate.is_file():
                hashes[command[index + 1]] = sha256(candidate) or ''
            skip_next = True
        else:
            candidate = Path(token)
            if candidate.is_file():
                hashes[token] = sha256(candidate) or ''
    return hashes


def policy_path_for_config(config_path: Path, cfg: dict[str, Any]) -> Path | None:
    policy_file = cfg.get('policy_file')
    if not policy_file:
        return None
    policy = Path(policy_file).expanduser()
    if not policy.is_absolute():
        policy = config_path.parent / policy
    return policy.resolve()


def load_agent_state(config_path: Path, cfg: dict[str, Any]) -> dict[str, Any]:
    run_dir = run_dir_for_config(config_path, cfg)
    state_path = run_dir / 'agent_state.json'
    if state_path.is_file():
        return json.loads(state_path.read_text())
    return {'state': 'INITIALIZED', 'history': []}


def save_agent_state(config_path: Path, cfg: dict[str, Any], state: dict[str, Any]) -> None:
    state_path = run_dir_for_config(config_path, cfg) / 'agent_state.json'
    state_path.write_text(json.dumps(state, indent=2, sort_keys=True) + '\n')


def check_stage_prerequisites(stage: str, config_path: Path, cfg: dict[str, Any]) -> list[str]:
    base = config_path.parent
    run = cfg.get('run', {})
    required_files: dict[str, list[str]] = {
        'generate': [str(Path(run.get('target_prep_dir', '')) / 'pocket.pdb')],
        'generate-pocket2mol': [str(Path(run.get('target_prep_dir', '')) / 'pocket.pdb')],
        'characterize': [str(Path(run.get('generation_dir', '')) / 'sdf')],
        'filter': [str(Path(run.get('generation_dir', '')) / 'sdf')],
        'dock': [run.get('filter_dir', '')],
        'dock-vina': [run.get('filter_dir', '')],
        'parameterize': [cfg.get('md', {}).get('docked_ligand', '')],
        'solvate': [run.get('ligand_parameter_dir', '')],
        'equilibrate': [str(Path(run.get('md_system_dir', '')) / 'em.tpr')],
        'analyze-md': [str(Path(run.get('md_system_dir', '')) / 'prod.tpr'), str(Path(run.get('md_system_dir', '')) / 'prod.xtc')],
        'analyze-interactions': ([cfg.get('interactions', {}).get('complex_pdb', '')] if cfg.get('interactions', {}).get('complex_pdb') else [cfg.get('interactions', {}).get('receptor_pdb', ''), cfg.get('interactions', {}).get('docked_ligand', '')]),
        'mmgbsa': [str(Path(run.get('md_system_dir', '')) / 'prod.tpr'), str(Path(run.get('md_system_dir', '')) / 'prod.xtc')],
    }
    missing: list[str] = []
    for value in required_files.get(stage, []):
        if not value:
            continue
        path = Path(resolve_path(value, base))
        if not path.exists():
            missing.append(str(path))
    return missing


def dual_required_targets(cfg: dict[str, Any]) -> list[str]:
    values = cfg.get("dual_target", {}).get("required_targets", [])
    return [str(value).strip() for value in values if str(value).strip()]


def docking_target(cfg: dict[str, Any], stage: str) -> str:
    section = "vina" if stage == "dock-vina" else "docking"
    value = cfg.get(section, {}).get("target") or cfg.get("target", {}).get("name")
    if not value:
        raise ValueError(f"Missing target identifier for {stage}")
    return str(value).strip()


def prepare_policy_transition(config_path: Path, stage: str, dry_run: bool) -> dict[str, Any]:
    cfg = json.loads(config_path.read_text())
    enforce = bool(cfg.get("agent", {}).get("enforce_policy", False))
    state = load_agent_state(config_path, cfg)
    before = state.get("state", "INITIALIZED")
    transition = MAIN_TRANSITIONS.get(stage)
    policy_path = policy_path_for_config(config_path, cfg)
    result = {
        "enforced": enforce,
        "workflow_state_before": before,
        "workflow_state_after": before,
        "policy_hash": sha256(policy_path) if policy_path else None,
        "policy_path": str(policy_path) if policy_path else None,
    }
    if transition:
        result["workflow_state_after"] = transition[1]

    required_targets = dual_required_targets(cfg)
    dual_mode = len(required_targets) >= 2
    if stage in {"dock", "dock-vina"}:
        target = docking_target(cfg, stage)
        completed = set(state.get("completed_docking_targets", []))
        completed.add(target)
        slug = re.sub(r"[^A-Za-z0-9._-]+", "_", target).strip("._-")
        root_key = "vina_dir" if stage == "dock-vina" else "docking_dir"
        filename = "vina_evidence.csv" if stage == "dock-vina" else "gnina_evidence.csv"
        root = cfg.get("run", {}).get(root_key) or cfg.get("run", {}).get("docking_dir", "")
        result["expected_docking_evidence"] = resolve_path(str(Path(root) / slug / filename), config_path.parent)
        result["docking_target"] = target
        result["required_targets"] = required_targets
        result["completed_docking_targets_after"] = sorted(completed)
        if dual_mode:
            result["workflow_state_after"] = (
                "DUAL_DOCKING_COMPLETED"
                if set(required_targets).issubset(completed)
                else "TARGET_DOCKING_IN_PROGRESS"
            )
        else:
            result["workflow_state_after"] = "DOCKING_COMPLETED"
    elif stage == "select-pose" and dual_mode:
        raise RuntimeError("Policy rejected select-pose: dual-target candidates must advance through rank-dual")
    elif stage == "rank-dual" and not dual_mode:
        raise RuntimeError("Policy rejected rank-dual: dual_target.required_targets must contain at least two targets")
    elif stage == "report":
        result["workflow_state_after"] = before
    elif stage == "finalize":
        if policy_path and policy_path.is_file():
            from stages.rank_dual_target_candidates import read_policy
            mmgbsa_policy = (read_policy(policy_path) or {}).get("mmgbsa", {})
        else:
            mmgbsa_policy = {}
        requires_ranking = bool(mmgbsa_policy.get("require_better_than_reference_on_all_targets", False))
        if requires_ranking and before != "FINAL_CANDIDATES_SELECTED":
            raise RuntimeError("Policy rejected finalize: deterministic rank-mmgbsa selection is required")
        result["workflow_state_after"] = "WORKFLOW_COMPLETED"

    if not enforce or dry_run:
        return result
    if not transition:
        raise RuntimeError(f"No policy transition registered for stage: {stage}")
    allowed_before, _ = transition
    if before not in allowed_before:
        allowed = ", ".join(sorted(allowed_before))
        raise RuntimeError(f"Policy rejected stage {stage}: current state {before}, expected one of {allowed}")
    missing = check_stage_prerequisites(stage, config_path, cfg)
    if missing:
        raise RuntimeError(f"Policy rejected stage {stage}: missing prerequisites: {missing}")
    return result


def commit_policy_transition(config_path: Path, stage: str, transition: dict[str, Any], success: bool) -> None:
    if not transition.get('enforced') or not success:
        return
    cfg = json.loads(config_path.read_text())
    state = load_agent_state(config_path, cfg)
    state["state"] = transition["workflow_state_after"]
    if "completed_docking_targets_after" in transition:
        state["completed_docking_targets"] = transition["completed_docking_targets_after"]
    state.setdefault('history', []).append({
        'stage': stage,
        'from': transition['workflow_state_before'],
        'to': transition['workflow_state_after'],
        'time_epoch': time.time(),
        'policy_hash': transition.get('policy_hash'),
    })
    save_agent_state(config_path, cfg, state)


def stage_output_files(config_path: Path, cfg: dict[str, Any], started: float) -> list[Path]:
    run_dir = run_dir_for_config(config_path, cfg)
    outputs = []
    for candidate in run_dir.rglob("*"):
        if not candidate.is_file() or candidate.name in {"manifest.jsonl", "agent_state.json"}:
            continue
        try:
            if candidate.stat().st_mtime >= started - 1.0:
                outputs.append(candidate)
        except FileNotFoundError:
            continue
    return sorted(outputs)


def append_manifest(config_path: Path, stage: str, command: list[str], started: float, returncode: int, error: str | None = None, transition: dict[str, Any] | None = None) -> None:
    cfg = json.loads(config_path.read_text())
    run = cfg.get('run', {})
    manifest_path = run_dir_for_config(config_path, cfg) / 'manifest.jsonl'
    policy_path = policy_path_for_config(config_path, cfg)
    output_files = stage_output_files(config_path, cfg, started)
    record = {
        'run_id': run.get('id'),
        'stage': stage,
        'status': 'success' if returncode == 0 else 'failed',
        'command': command,
        'config': str(config_path),
        'config_hash': sha256(config_path),
        'policy_path': str(policy_path) if policy_path else None,
        'policy_hash': sha256(policy_path) if policy_path else None,
        'workflow_state_before': (transition or {}).get('workflow_state_before'),
        'workflow_state_after': (transition or {}).get('workflow_state_after'),
        'policy_enforced': (transition or {}).get('enforced', False),
        'input_file_hashes': command_file_hashes(command),
        'outputs': [str(path) for path in output_files],
        'output_file_hashes': {str(path): sha256(path) for path in output_files},
        'cwd': os.getcwd(),
        'python': platform.python_version(),
        'platform': platform.platform(),
        'started_at_epoch': started,
        'ended_at_epoch': time.time(),
        'duration_seconds': round(time.time() - started, 3),
        'returncode': returncode,
        'error': error,
    }
    with manifest_path.open('a') as handle:
        handle.write(json.dumps(record, sort_keys=True) + '\n')


def verify_transition_outputs(stage: str, transition: dict[str, Any]) -> None:
    evidence = transition.get("expected_docking_evidence")
    if evidence and not Path(evidence).is_file():
        raise RuntimeError(f"{stage} completed without required evidence file: {evidence}")


def run_logged(command: list[str], config_path: Path, stage: str, dry_run: bool = False, transition: dict[str, Any] | None = None) -> None:
    print('Command:\n' + ' '.join(command))
    if dry_run:
        return
    started = time.time()
    try:
        subprocess.run(command, check=True)
        verify_transition_outputs(stage, transition or {})
    except subprocess.CalledProcessError as exc:
        append_manifest(config_path, stage, command, started, exc.returncode, traceback.format_exc(), transition)
        raise
    except Exception:
        append_manifest(config_path, stage, command, started, 1, traceback.format_exc(), transition)
        raise
    append_manifest(config_path, stage, command, started, 0, transition=transition)
    commit_policy_transition(config_path, stage, transition or {}, True)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + '\n')
