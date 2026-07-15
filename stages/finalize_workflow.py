#!/usr/bin/env python3
"""Finalize scientific workflow only after all required deterministic decisions."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from common import sha256
from rank_dual_target_candidates import read_policy


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--policy", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--mmgbsa-decision-report", type=Path)
    args = parser.parse_args()
    policy = read_policy(args.policy)
    requires_ranking = bool(policy.get("mmgbsa", {}).get("require_better_than_reference_on_all_targets", False))
    decision = None
    if args.mmgbsa_decision_report and args.mmgbsa_decision_report.is_file():
        decision = json.loads(args.mmgbsa_decision_report.read_text())
    if requires_ranking:
        if decision is None:
            raise FileNotFoundError("MM/GBSA decision report is required by policy")
        if decision.get("status") != "success":
            raise RuntimeError("MM/GBSA decision report is not successful")
    report = {
        "status": "workflow_completed",
        "policy": str(args.policy),
        "policy_sha256": sha256(args.policy),
        "mmgbsa_ranking_required": requires_ranking,
        "mmgbsa_decision_report": str(args.mmgbsa_decision_report) if decision is not None else None,
        "selected_candidates": decision.get("selected_candidates", []) if decision else [],
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / "workflow_completion_report.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(output)


if __name__ == "__main__":
    main()
