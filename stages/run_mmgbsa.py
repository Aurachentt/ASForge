#!/usr/bin/env python3
"""Prepare Protein/LIG trajectories and invoke gmx_MMPBSA without target-specific IDs."""
from __future__ import annotations
import argparse
import csv
import json
import subprocess
from pathlib import Path

def run(command: list[str], cwd: Path, stdin: str | None = None) -> None:
    print('+', ' '.join(command), flush=True)
    subprocess.run(command, cwd=cwd, input=stdin, text=True, check=True)

def read_ndx(path: Path) -> tuple[list[str], dict[str, list[int]]]:
    names, groups, current = [], {}, None
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if stripped.startswith('[') and stripped.endswith(']'):
            current = stripped[1:-1].strip(); names.append(current); groups[current] = []
        elif current and stripped:
            groups[current].extend(int(value) for value in stripped.split())
    return names, groups

def append_group(path: Path, name: str, atoms: list[int]) -> None:
    with path.open('a') as handle:
        handle.write(f'\n[ {name} ]\n')
        for i in range(0, len(atoms), 15): handle.write(' '.join(map(str, atoms[i:i + 15])) + '\n')

def group_id(path: Path, name: str) -> int:
    return read_ndx(path)[0].index(name)

def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--system-dir', required=True, type=Path)
    p.add_argument('--input', required=True, type=Path)
    p.add_argument('--gmx', default='gmx')
    p.add_argument('--conda-env')
    p.add_argument('--begin-ps', type=float)
    p.add_argument('--end-ps', type=float)
    p.add_argument('--interval-ps', type=float)
    p.add_argument('--candidate-id', default='candidate')
    p.add_argument('--target', default='target')
    a = p.parse_args(); work, input_file = a.system_dir.resolve(), a.input.resolve()
    time_args = []
    if a.begin_ps is not None: time_args += ['-b', str(a.begin_ps)]
    if a.end_ps is not None: time_args += ['-e', str(a.end_ps)]
    if a.interval_ps is not None: time_args += ['-dt', str(a.interval_ps)]
    for file in ('prod.tpr', 'prod.xtc', 'solv_ions.gro', 'topol.top'):
        if not (work / file).is_file(): raise FileNotFoundError(work / file)
    if not input_file.is_file(): raise FileNotFoundError(input_file)
    ndx = work / 'mmpbsa.ndx'
    run([a.gmx, 'make_ndx', '-f', 'solv_ions.gro', '-o', str(ndx)], work, 'q\n')
    _, groups = read_ndx(ndx)
    if 'Protein' not in groups or 'LIG' not in groups:
        raise RuntimeError('index must contain groups named Protein and LIG')
    append_group(ndx, 'Receptor', groups['Protein'])
    append_group(ndx, 'Ligand', groups['LIG'])
    append_group(ndx, 'Complex', sorted(groups['Protein'] + groups['LIG']))
    receptor, ligand = group_id(ndx, 'Receptor'), group_id(ndx, 'Ligand')
    run([a.gmx, 'trjconv', '-s', 'prod.tpr', '-f', 'prod.xtc', '-o', 'nojump.xtc', '-pbc', 'nojump', '-n', str(ndx), *time_args], work, 'System\n')
    run([a.gmx, 'trjconv', '-s', 'prod.tpr', '-f', 'nojump.xtc', '-o', 'molecule.xtc', '-pbc', 'mol', '-center', '-ur', 'compact', '-n', str(ndx)], work, 'Complex\nComplex\n')
    run([a.gmx, 'trjconv', '-s', 'prod.tpr', '-f', 'molecule.xtc', '-o', 'mmpbsa_fit.xtc', '-fit', 'rot+trans', '-n', str(ndx)], work, 'Complex\nComplex\n')
    command = ['gmx_MMPBSA', '-O', '-i', str(input_file), '-cs', 'prod.tpr', '-ct', 'mmpbsa_fit.xtc', '-ci', str(ndx), '-cg', str(receptor), str(ligand), '-cp', 'topol.top', '-o', 'FINAL_RESULTS_MMPBSA.dat', '-eo', 'FINAL_RESULTS_MMPBSA.csv', '-nogui']
    if a.conda_env: command = ['conda', 'run', '-n', a.conda_env, *command]
    run(command, work)
    result = work / "FINAL_RESULTS_MMPBSA.csv"
    rows = list(csv.reader(result.open(newline="")))
    delta_row = next((row for row in rows if row and row[0].strip().upper() == "DELTA TOTAL"), None)
    if delta_row is None:
        raise RuntimeError("Could not find DELTA TOTAL in FINAL_RESULTS_MMPBSA.csv")
    row_index = rows.index(delta_row)
    header = next((row for row in reversed(rows[:row_index]) if any(cell.strip().lower() == "average" for cell in row)), None)
    if header is None:
        raise RuntimeError("Could not find MM/GBSA statistics header")
    normalized = [cell.strip().lower() for cell in header]
    average_index = normalized.index("average")
    sd_index = next((i for i, value in enumerate(normalized) if value in {"sd", "std", "std. dev.", "standard deviation"}), None)
    if sd_index is None:
        sd_index = next((i for i, value in enumerate(normalized) if value.startswith("sd") and "prop" not in value), None)
    if sd_index is None:
        raise RuntimeError(f"Could not identify MM/GBSA SD column: {header}")
    evidence = {
        "candidate_id": a.candidate_id,
        "target": a.target,
        "binding_energy_mean": float(delta_row[average_index]),
        "binding_energy_sd": float(delta_row[sd_index]),
        "score_direction": "lower_is_better",
        "status": "success",
        "source": str(result),
    }
    (work / "mmgbsa_summary.json").write_text(json.dumps(evidence, indent=2) + "\n")
    with (work / "mmgbsa_evidence.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(evidence)); writer.writeheader(); writer.writerow(evidence)
    print(json.dumps(evidence, indent=2))
if __name__ == "__main__": main()
