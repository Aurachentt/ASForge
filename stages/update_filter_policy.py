#!/usr/bin/env python3
"""Safely update physicochemical filtering thresholds from structured args or text."""
from __future__ import annotations
import argparse
import json
import re
import time
from pathlib import Path
from typing import Any

FILTER_KEYS = ('mw_max', 'hbd_max', 'hba_max', 'rotatable_max', 'tpsa_max', 'logp_min', 'logp_max')
KEY_ALIASES = {
    'mw_max': ['mw', 'molecular weight', '分子量'],
    'hbd_max': ['hbd', 'hydrogen bond donor', '氢键供体', '供氢'],
    'hba_max': ['hba', 'hydrogen bond acceptor', '氢键受体', '受氢'],
    'rotatable_max': ['rotatable', 'rotatable bonds', '可旋转键'],
    'tpsa_max': ['tpsa', 'psa', '极性表面积'],
}


def parse_number(text: str) -> float:
    return float(text.strip())


def maybe_int(key: str, value: float) -> int | float:
    return int(value) if key in {'hbd_max', 'hba_max', 'rotatable_max'} else value


def parse_instruction(text: str) -> dict[str, int | float]:
    updates: dict[str, int | float] = {}
    normalized = text.replace('，', ',').replace('；', ';').replace('到', ' to ').replace('至', ' to ')
    normalized = normalized.replace('不超过', '<=').replace('小于等于', '<=').replace('低于', '<=')
    normalized = normalized.replace('大于等于', '>=').replace('高于', '>=')

    # logP ranges: "logP 0 to 5", "logP限制在0到5", "logp between -1 and 6.5"
    range_patterns = [
        r'log\s*p[^\d\-+]*(-?\d+(?:\.\d+)?)\s*(?:to|and|-)\s*(-?\d+(?:\.\d+)?)',
        r'logp_min\s*[=:]\s*(-?\d+(?:\.\d+)?).*?logp_max\s*[=:]\s*(-?\d+(?:\.\d+)?)',
    ]
    for pattern in range_patterns:
        match = re.search(pattern, normalized, flags=re.I)
        if match:
            low, high = parse_number(match.group(1)), parse_number(match.group(2))
            updates['logp_min'] = low
            updates['logp_max'] = high
            break

    explicit_patterns = {
        'logp_min': [r'logp_min\s*[=:<>]*\s*(-?\d+(?:\.\d+)?)', r'log\s*p\s*(?:min|最低|下限)[^\d\-+]*(-?\d+(?:\.\d+)?)'],
        'logp_max': [r'logp_max\s*[=:<>]*\s*(-?\d+(?:\.\d+)?)', r'log\s*p\s*(?:max|最高|上限)[^\d\-+]*(-?\d+(?:\.\d+)?)'],
    }
    for key, patterns in explicit_patterns.items():
        for pattern in patterns:
            match = re.search(pattern, normalized, flags=re.I)
            if match:
                updates[key] = parse_number(match.group(1))
                break

    for key, aliases in KEY_ALIASES.items():
        alias_pattern = '|'.join(re.escape(alias) for alias in aliases)
        patterns = [
            rf'(?:{alias_pattern})\s*(?:max|最大|上限)?\s*(?:<=|=|:|为|到|放宽到|限制为)?\s*(-?\d+(?:\.\d+)?)',
            rf'(?:{alias_pattern}).{{0,8}}?(-?\d+(?:\.\d+)?)',
        ]
        for pattern in patterns:
            match = re.search(pattern, normalized, flags=re.I)
            if match:
                updates[key] = maybe_int(key, parse_number(match.group(1)))
                break
    return updates


def validate(updates: dict[str, Any]) -> None:
    unknown = set(updates) - set(FILTER_KEYS)
    if unknown:
        raise ValueError(f'Unknown filter keys: {sorted(unknown)}')
    for key, value in updates.items():
        if not isinstance(value, (int, float)):
            raise ValueError(f'{key} must be numeric')
    for key in ('mw_max', 'hbd_max', 'hba_max', 'rotatable_max', 'tpsa_max'):
        if key in updates and updates[key] < 0:
            raise ValueError(f'{key} must be non-negative')
    low, high = updates.get('logp_min'), updates.get('logp_max')
    if low is not None and high is not None and float(low) >= float(high):
        raise ValueError('logp_min must be smaller than logp_max')


def resolve_policy_path(config_path: Path, cfg: dict[str, Any], explicit: str | None) -> Path | None:
    value = explicit or cfg.get('policy_file')
    if not value:
        return None
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = config_path.parent / path
    return path.resolve()


def update_config_filter(config_path: Path, updates: dict[str, Any]) -> dict[str, Any]:
    cfg = json.loads(config_path.read_text())
    before = dict(cfg.get('filter', {}))
    cfg.setdefault('filter', {}).update(updates)
    config_path.write_text(json.dumps(cfg, indent=2) + '\n')
    return {'before': before, 'after': dict(cfg.get('filter', {}))}


def update_policy_filter(policy_path: Path, updates: dict[str, Any]) -> dict[str, Any]:
    lines = policy_path.read_text().splitlines()
    before: dict[str, Any] = {}
    in_filtering = False
    existing: dict[str, int] = {}
    for index, line in enumerate(lines):
        if re.match(r'^filtering:\s*$', line):
            in_filtering = True
            continue
        if in_filtering and line and not line.startswith(' '):
            break
        if in_filtering:
            match = re.match(r'^\s{2}([A-Za-z0-9_]+):\s*(.+?)\s*$', line)
            if match:
                key, value = match.group(1), match.group(2)
                existing[key] = index
                try:
                    before[key] = int(value) if re.match(r'^-?\d+$', value) else float(value)
                except ValueError:
                    before[key] = value
    if not existing:
        raise RuntimeError(f'No filtering section found in policy: {policy_path}')
    for key, value in updates.items():
        text = str(value)
        if key in existing:
            lines[existing[key]] = f'  {key}: {text}'
        else:
            insert_at = max(existing.values()) + 1
            lines.insert(insert_at, f'  {key}: {text}')
    policy_path.write_text('\n'.join(lines) + '\n')
    after = dict(before)
    after.update(updates)
    return {'before': before, 'after': after}


def run_dir(config_path: Path) -> Path:
    cfg = json.loads(config_path.read_text())
    run = cfg.get('run', {})
    value = run.get('manifest_dir') or Path(run.get('target_prep_dir', '../runs/unknown/01_target_prep')).parent
    path = Path(value)
    if not path.is_absolute():
        path = config_path.parent / path
    path = path.resolve()
    if path.name.startswith('0'):
        path = path.parent
    path.mkdir(parents=True, exist_ok=True)
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--policy-file')
    parser.add_argument('--instruction', help='Natural-language update request, e.g. "MW 750, logP 0 to 5, HBD <= 3".')
    parser.add_argument('--config-only', action='store_true')
    parser.add_argument('--policy-only', action='store_true')
    parser.add_argument('--dry-run', action='store_true')
    for key in FILTER_KEYS:
        parser.add_argument(f'--{key.replace("_", "-")}', type=float)
    args = parser.parse_args()

    config_path = args.config.expanduser().resolve()
    if not config_path.is_file():
        raise FileNotFoundError(config_path)
    cfg = json.loads(config_path.read_text())
    updates: dict[str, Any] = {}
    if args.instruction:
        updates.update(parse_instruction(args.instruction))
    for key in FILTER_KEYS:
        value = getattr(args, key)
        if value is not None:
            updates[key] = maybe_int(key, value)
    if not updates:
        raise ValueError('No filter updates were parsed or provided')
    validate(updates)

    policy_path = resolve_policy_path(config_path, cfg, args.policy_file)
    result = {'status': 'planned' if args.dry_run else 'success', 'config': str(config_path), 'policy_file': str(policy_path) if policy_path else None, 'updates': updates, 'changed': {}}
    if not args.dry_run:
        if not args.policy_only:
            result['changed']['config_filter'] = update_config_filter(config_path, updates)
        if not args.config_only:
            if policy_path is None:
                raise RuntimeError('No policy file configured; use --config-only or --policy-file')
            result['changed']['policy_filtering'] = update_policy_filter(policy_path, updates)
        result['time_epoch'] = time.time()
        log_path = run_dir(config_path) / 'filter_policy_updates.jsonl'
        with log_path.open('a') as handle:
            handle.write(json.dumps(result, sort_keys=True) + '\n')
        result['log'] = str(log_path)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
