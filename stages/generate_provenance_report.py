#!/usr/bin/env python3
"""Generate a machine-readable provenance index from an ASForge run manifest."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from common import sha256


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--policy", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--decision-report", action="append", type=Path, default=[])
    args = parser.parse_args()
    records = [json.loads(line) for line in args.manifest.read_text().splitlines() if line.strip()]
    decisions = []
    for path in args.decision_report:
        if path.is_file():
            decisions.append({"path": str(path), "sha256": sha256(path), "content": json.loads(path.read_text())})
    report = {
        "schema_version": 1,
        "manifest": str(args.manifest),
        "manifest_sha256": sha256(args.manifest),
        "policy": str(args.policy),
        "policy_sha256": sha256(args.policy),
        "n_tool_calls": len(records),
        "successful_stages": [row.get("stage") for row in records if row.get("status") == "success"],
        "failed_stages": [row.get("stage") for row in records if row.get("status") != "success"],
        "records": records,
        "decision_reports": decisions,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / "provenance_report.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(output)


if __name__ == "__main__":
    main()
