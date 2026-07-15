#!/usr/bin/env python3
"""Small wrapper for running TargetDiff from this refactor tree."""

from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Run TargetDiff sampling for a prepared pocket.")
    parser.add_argument("--targetdiff-dir", required=True, help="Path to the TargetDiff repository.")
    parser.add_argument("--config", required=True, help="TargetDiff sampling YAML.")
    parser.add_argument("--pocket-pdb", required=True, help="Pocket PDB input.")
    parser.add_argument("--result-path", required=True, help="TargetDiff output directory.")
    parser.add_argument("--num-samples", type=int, default=10, help="Number of molecules to sample.")
    parser.add_argument("--batch-size", type=int, default=10, help="Sampling batch size.")
    parser.add_argument("--device", default="cuda:0", help="Torch device, e.g. cuda:0 or cpu.")
    parser.add_argument("--conda-env", default=None, help="Optional conda environment name.")
    parser.add_argument("--dry-run", action="store_true", help="Print command without executing.")
    args = parser.parse_args()

    targetdiff_dir = Path(args.targetdiff_dir).expanduser().resolve()
    config = Path(args.config).expanduser().resolve()
    pocket_pdb = Path(args.pocket_pdb).expanduser().resolve()
    result_path = Path(args.result_path).expanduser().resolve()

    for path in [targetdiff_dir, config, pocket_pdb]:
        if not path.exists():
            raise FileNotFoundError(path)

    script = targetdiff_dir / "sample_for_pocket.py"
    if not script.exists():
        script = targetdiff_dir / "scripts" / "sample_for_pocket.py"
    if not script.exists():
        raise FileNotFoundError(f"Cannot find sample_for_pocket.py under {targetdiff_dir}")

    command = [
        "python",
        str(script.relative_to(targetdiff_dir)),
        str(config),
        "--pdb_path",
        str(pocket_pdb),
        "--result_path",
        str(result_path),
        "--num_samples",
        str(args.num_samples),
        "--batch_size",
        str(args.batch_size),
        "--device",
        args.device,
    ]
    if args.conda_env:
        command = ["conda", "run", "-n", args.conda_env, *command]

    print("Command:")
    print(" ".join(command))
    if args.dry_run:
        return

    result_path.mkdir(parents=True, exist_ok=True)
    env = __import__("os").environ.copy()
    env["PYTHONPATH"] = str(targetdiff_dir) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    subprocess.run(command, cwd=targetdiff_dir, env=env, check=True)

    sdf_dir = result_path / "sdf"
    n_sdf = len(list(sdf_dir.glob("*.sdf"))) if sdf_dir.exists() else 0
    print(f"Generated SDF files: {n_sdf}")
    print(f"Output: {result_path}")


if __name__ == "__main__":
    main()

