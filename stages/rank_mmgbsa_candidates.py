#!/usr/bin/env python3
"""Apply deterministic MM/GBSA quality and reference-comparison policy."""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from typing import Any
from rank_dual_target_candidates import read_policy


def load_rows(paths: list[Path]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for path in paths:
        if path.suffix.lower() == ".json":
            payload = json.loads(path.read_text())
            rows.extend(payload if isinstance(payload, list) else [payload])
        else:
            with path.open(newline="") as handle:
                rows.extend(csv.DictReader(handle))
    normalized = []
    for row in rows:
        try:
            normalized.append({
                "candidate_id": str(row["candidate_id"]).strip(),
                "target": str(row["target"]).strip(),
                "binding_energy_mean": float(row["binding_energy_mean"]),
                "binding_energy_sd": float(row["binding_energy_sd"]),
                "status": str(row.get("status", "success")).strip().lower(),
                "source": str(row.get("source", "")),
            })
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"Invalid MM/GBSA evidence row: {row}") from exc
    return normalized


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, action="append", type=Path)
    parser.add_argument("--policy", required=True, type=Path)
    parser.add_argument("--required-target", action="append", default=[])
    parser.add_argument("--reference-id")
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    policy = read_policy(args.policy)
    settings = policy.get("mmgbsa", {})
    max_sd = float(settings.get("max_binding_energy_sd", float("inf")))
    require_better = bool(settings.get("require_better_than_reference_on_all_targets", False))
    reference_id = str(args.reference_id or settings.get("reference_ligand", "reference_ligand"))
    rows = load_rows(args.input)
    usable = [row for row in rows if row["status"] in {"success", "ok", "passed"}]
    targets = args.required_target or sorted({row["target"] for row in usable})
    if len(targets) < 1:
        raise RuntimeError("No MM/GBSA targets were provided")

    references: dict[str, dict[str, Any]] = {}
    for target in targets:
        matches = [row for row in usable if row["target"] == target and row["candidate_id"].lower() == reference_id.lower()]
        if matches:
            references[target] = min(matches, key=lambda row: row["binding_energy_mean"])
    if require_better and set(references) != set(targets):
        missing = sorted(set(targets) - set(references))
        raise RuntimeError(f"Reference MM/GBSA evidence is required for all targets; missing={missing}")

    candidates = sorted({row["candidate_id"] for row in usable if row["candidate_id"].lower() != reference_id.lower()})
    decisions = []
    for candidate in candidates:
        evidence = {row["target"]: row for row in usable if row["candidate_id"] == candidate and row["target"] in targets}
        reasons = []
        if set(evidence) != set(targets):
            reasons.append("missing_required_target")
        for target, row in evidence.items():
            row["sd_passed"] = row["binding_energy_sd"] <= max_sd
            reference = references.get(target)
            row["reference_energy"] = None if reference is None else reference["binding_energy_mean"]
            row["better_than_reference"] = reference is not None and row["binding_energy_mean"] < reference["binding_energy_mean"]
            if not row["sd_passed"]:
                reasons.append(f"{target}:binding_energy_sd")
            if require_better and not row["better_than_reference"]:
                reasons.append(f"{target}:not_better_than_reference")
        decisions.append({
            "candidate_id": candidate,
            "passed": not reasons,
            "failure_reasons": ";".join(reasons),
            "worst_binding_energy": max((row["binding_energy_mean"] for row in evidence.values()), default=float("inf")),
            "mean_binding_energy": (sum(row["binding_energy_mean"] for row in evidence.values()) / len(evidence)) if evidence else float("inf"),
            "target_evidence": evidence,
        })
    decisions.sort(key=lambda row: (not row["passed"], row["worst_binding_energy"], row["mean_binding_energy"], row["candidate_id"]))
    selected = [row for row in decisions if row["passed"]]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fields = ["candidate_id", "passed", "failure_reasons", "worst_binding_energy", "mean_binding_energy"]
    for filename, subset in (("mmgbsa_candidate_decisions.csv", decisions), ("final_candidates.csv", selected)):
        with (args.output_dir / filename).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore"); writer.writeheader(); writer.writerows(subset)
    report = {
        "status": "success",
        "required_targets": targets,
        "reference_ligand": reference_id,
        "require_better_than_reference_on_all_targets": require_better,
        "max_binding_energy_sd": max_sd,
        "n_candidates": len(decisions),
        "n_selected": len(selected),
        "selected_candidates": [row["candidate_id"] for row in selected],
        "decisions": decisions,
        "inputs": [str(path) for path in args.input],
        "policy": str(args.policy),
    }
    (args.output_dir / "mmgbsa_decision_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
