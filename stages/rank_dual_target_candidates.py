#!/usr/bin/env python3
"""Rank candidates across targets without mixing incompatible docking metrics.

Expected evidence columns:
  candidate_id,target,backend,metric,score_direction,raw_score,status,pose_id,run_id
Legacy columns such as CNNscore or affinity are also accepted and converted.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from statistics import mean, pstdev
from typing import Any

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None


def parse_scalar(value: str) -> Any:
    value = value.strip()
    if value in {'true', 'True'}: return True
    if value in {'false', 'False'}: return False
    if value in {'null', 'None', '~'}: return None
    if value.startswith('[') and value.endswith(']'):
        inner = value[1:-1].strip()
        return [] if not inner else [parse_scalar(item.strip()) for item in inner.split(',')]
    try: return int(value)
    except ValueError: pass
    try: return float(value)
    except ValueError: return value.strip('"\'')


def parse_simple_yaml(text: str) -> dict[str, Any]:
    root: dict[str, Any] = {}; current: dict[str, Any] | None = None; current_list_key: str | None = None
    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith('#'): continue
        indent = len(raw) - len(raw.lstrip(' ')); line = raw.strip()
        if indent == 0 and line.endswith(':'):
            key = line[:-1]; root[key] = {}; current = root[key]; current_list_key = None
        elif indent == 2 and current is not None and ':' in line:
            key, value = line.split(':', 1); key, value = key.strip(), value.strip()
            if value == '': current[key] = []; current_list_key = key
            else: current[key] = parse_scalar(value); current_list_key = None
        elif indent >= 4 and line.startswith('- ') and current is not None and current_list_key:
            current[current_list_key].append(parse_scalar(line[2:]))
    return root


def read_policy(path: Path) -> dict[str, Any]:
    text = path.read_text()
    if yaml is not None: return yaml.safe_load(text)
    if path.suffix.lower() == '.json': return json.loads(text)
    return parse_simple_yaml(text)


def as_float(value: Any) -> float | None:
    if value in ('', 'NA', 'None', None): return None
    try: return float(value)
    except (TypeError, ValueError): return None


def infer_direction(metric: str, row: dict[str, str], policy: dict[str, Any]) -> str:
    direction = row.get('score_direction') or row.get('direction')
    if direction:
        return direction
    metric_lower = metric.lower()
    if metric_lower in {'cnnscore', 'cnn_score', 'cnn_vs'}:
        return 'higher_is_better'
    if metric_lower in {'affinity', 'vina_affinity', 'minimizedaffinity', 'minimized_affinity', 'binding_energy'}:
        return 'lower_is_better'
    return 'higher_is_better' if policy.get('higher_is_better', True) else 'lower_is_better'


def canonical_row(row: dict[str, str], policy: dict[str, Any]) -> dict[str, Any] | None:
    if row.get('status', 'success') not in {'success', 'ok', 'passed', ''}:
        return None
    candidate = row.get('candidate_id') or row.get('id') or row.get('compound_id')
    target = row.get('target')
    if not candidate or not target:
        return None
    metric = row.get('metric') or policy.get('primary_metric', 'CNNscore')
    raw = as_float(row.get('raw_score'))
    if raw is None:
        for key in (metric, metric.lower(), 'CNNscore', 'cnn_score', 'affinity', 'score'):
            raw = as_float(row.get(key))
            if raw is not None:
                metric = key
                break
    if raw is None:
        return None
    backend = (row.get('backend') or ('gnina' if metric.lower() in {'cnnscore', 'cnn_score', 'cnn_vs'} else 'vina')).lower()
    direction = infer_direction(metric, row, policy)
    return {
        'candidate_id': candidate,
        'target': target,
        'backend': backend,
        'metric': metric,
        'score_direction': direction,
        'raw_score': raw,
        'pose_id': row.get('pose_id') or row.get('pose_file') or '',
        'run_id': row.get('run_id') or '',
    }


def normalize_group(rows: list[dict[str, Any]]) -> None:
    values = [row['raw_score'] for row in rows]
    mu = mean(values); sigma = pstdev(values) or 1.0
    direction = rows[0]['score_direction']
    sign = 1.0 if direction == 'higher_is_better' else -1.0
    for row in rows:
        row['normalized_score'] = sign * ((row['raw_score'] - mu) / sigma)


def pareto_front(rows: list[dict[str, Any]], targets: list[str]) -> set[str]:
    front: set[str] = set()
    for row in rows:
        dominated = False
        for other in rows:
            if row is other: continue
            ge_all = all(other[f'score_{target}'] >= row[f'score_{target}'] for target in targets)
            gt_any = any(other[f'score_{target}'] > row[f'score_{target}'] for target in targets)
            if ge_all and gt_any:
                dominated = True; break
        if not dominated:
            front.add(row['candidate_id'])
    return front


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, action='append', type=Path, help='CSV evidence table; repeat for each target or run.')
    parser.add_argument('--policy', required=True, type=Path)
    parser.add_argument('--required-target', action='append', default=[], help='Target required by workflow policy; repeat for each target.')
    parser.add_argument('--reference-id', help='Reference candidate ID; overrides policy reference.ligand_name.')
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()

    policy = read_policy(args.policy)
    docking_policy = policy.get('docking', {})
    top_k = int(docking_policy.get('top_k_for_md', 10))
    require_all_targets = bool(docking_policy.get('require_success_for_all_targets', True))

    raw_rows = []
    for input_path in args.input:
        with input_path.open() as handle:
            raw_rows.extend(csv.DictReader(handle))
    evidence = [item for row in raw_rows if (item := canonical_row(row, docking_policy))]
    if not evidence:
        raise RuntimeError(f'No usable evidence rows found: {args.input}')
    reference_policy = policy.get('reference', {})
    reference_name = str(args.reference_id or reference_policy.get('ligand_name', 'reference_ligand')).strip()
    require_reference = bool(reference_policy.get('require_evidence', False))
    reference_rows = [row for row in evidence if row['candidate_id'].strip().lower() == reference_name.lower()]
    if require_reference and not reference_rows:
        raise RuntimeError(f'Reference ligand evidence is required but missing: {reference_name}')
    reference_scores = {}
    for row in reference_rows:
        key = (row['target'], row['backend'], row['metric'])
        values = [item['raw_score'] for item in reference_rows if (item['target'], item['backend'], item['metric']) == key]
        reference_scores[key] = max(values) if row['score_direction'] == 'higher_is_better' else min(values)
    for row in evidence:
        key = (row['target'], row['backend'], row['metric'])
        reference_score = reference_scores.get(key)
        row['reference_delta'] = None if reference_score is None else ((row['raw_score'] - reference_score) if row['score_direction'] == 'higher_is_better' else (reference_score - row['raw_score']))
        row['beats_reference'] = row['reference_delta'] is not None and row['reference_delta'] > 0

    groups: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    for row in evidence:
        groups.setdefault((row['target'], row['backend'], row['metric']), []).append(row)
    for rows in groups.values():
        normalize_group(rows)

    observed_targets = sorted({row['target'] for row in evidence})
    targets = args.required_target or observed_targets
    missing_targets = sorted(set(targets) - set(observed_targets))
    if missing_targets:
        raise RuntimeError(f'Required docking targets are missing from evidence: {missing_targets}')
    candidates = sorted({row['candidate_id'] for row in evidence if row['candidate_id'].strip().lower() != reference_name.lower()})
    if len(targets) < 2:
        raise RuntimeError('Dual-target ranking requires at least two targets')

    # Consensus per candidate/target: average normalized scores across backends/metrics.
    per_target_scores: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in evidence:
        per_target_scores.setdefault((row['candidate_id'], row['target']), []).append(row)

    rank_rows: list[dict[str, Any]] = []
    for candidate in candidates:
        if reference_scores and reference_policy.get('compare_within_each_target', True) and any(not any(entry.get('beats_reference') for entry in per_target_scores.get((candidate, target), [])) for target in targets):
            continue
        if require_all_targets and any((candidate, target) not in per_target_scores for target in targets):
            continue
        row: dict[str, Any] = {'candidate_id': candidate}
        target_scores: list[float] = []
        for target in targets:
            entries = per_target_scores.get((candidate, target), [])
            if not entries:
                continue
            score = mean([entry['normalized_score'] for entry in entries])
            target_scores.append(score)
            row[f'score_{target}'] = score
            row[f'evidence_{target}'] = ';'.join(f"{entry['backend']}:{entry['metric']}={entry['raw_score']}" for entry in entries)
        if not target_scores:
            continue
        row['dual_score'] = min(target_scores)
        row['mean_score'] = mean(target_scores)
        rank_rows.append(row)

    if not rank_rows:
        raise RuntimeError('No candidates have the required target evidence')
    front = pareto_front(rank_rows, targets)
    for row in rank_rows:
        row['pareto_front'] = row['candidate_id'] in front
    rank_rows.sort(key=lambda item: (not item['pareto_front'], -item['dual_score'], -item['mean_score'], item['candidate_id']))
    selected = rank_rows[:top_k]

    args.output_dir.mkdir(parents=True, exist_ok=True)
    evidence_fields = ['candidate_id','target','backend','metric','score_direction','raw_score','normalized_score','reference_delta','beats_reference','pose_id','run_id']
    with (args.output_dir / 'normalized_evidence.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=evidence_fields); writer.writeheader(); writer.writerows(evidence)
    rank_fields = ['candidate_id','pareto_front','dual_score','mean_score']
    for target in targets:
        rank_fields += [f'score_{target}', f'evidence_{target}']
    for filename, subset in [('dual_target_ranking.csv', rank_rows), ('selected_for_md.csv', selected), ('pareto_front.csv', [row for row in rank_rows if row['pareto_front']])]:
        with (args.output_dir / filename).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=rank_fields); writer.writeheader(); writer.writerows(subset)
    report = {
        'status': 'success',
        'schema': 'candidate_id,target,backend,metric,score_direction,raw_score,status,pose_id,run_id',
        'normalization_scope': 'target+backend+metric',
        'consensus_rule': 'mean normalized score per candidate-target across backends/metrics',
        'dual_score_rule': 'minimum target consensus score',
        'targets': targets,
        'n_input_rows': len(raw_rows),
        'n_usable_evidence_rows': len(evidence),
        'n_candidates_with_required_targets': len(rank_rows),
        'n_pareto_front': len(front),
        'top_k_for_md': top_k,
        'reference_ligand': reference_name,
        'reference_evidence_rows': len(reference_rows),
        'reference_comparison_applied': bool(reference_scores),
        'selected_candidates': [row['candidate_id'] for row in selected],
        'policy': str(args.policy),
        'inputs': [str(path) for path in args.input],
    }
    (args.output_dir / 'decision_report.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
