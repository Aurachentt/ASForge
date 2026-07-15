#!/usr/bin/env python3
"""Run manuscript RMSD, RMSF, Rg, H-bond, and C-alpha PCA analyses."""
from __future__ import annotations
import argparse
import json
import subprocess
from pathlib import Path


def run(command: list[str], cwd: Path, stdin: str | None = None) -> None:
    print('+', ' '.join(command), flush=True)
    subprocess.run(command, cwd=cwd, input=stdin, text=True, check=True)


def read_ndx(path: Path):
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
        for start in range(0, len(atoms), 15):
            handle.write(' '.join(map(str, atoms[start:start + 15])) + '\n')


def group_id(names: list[str], *choices: str) -> int:
    for choice in choices:
        if choice in names:
            return names.index(choice)
    raise RuntimeError(f'None of index groups {choices} exist; available={names}')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--system-dir', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--gmx', default='gmx')
    parser.add_argument('--begin-ps', type=float)
    parser.add_argument('--end-ps', type=float)
    parser.add_argument('--require-pose-stability', action='store_true')
    parser.add_argument('--max-ligand-rmsd-nm', type=float, default=0.30)
    args = parser.parse_args(); work = args.system_dir.resolve(); out = args.output_dir.resolve()
    for name in ('prod.tpr', 'prod.xtc'):
        if not (work / name).is_file(): raise FileNotFoundError(work / name)
    if out.exists() and any(out.iterdir()): raise RuntimeError(f'Output directory is not empty: {out}')
    out.mkdir(parents=True, exist_ok=True)
    ndx = out / 'analysis.ndx'
    run([args.gmx, 'make_ndx', '-f', str(work / 'prod.tpr'), '-o', str(ndx)], work, 'q\n')
    names, groups = read_ndx(ndx)
    protein = group_id(names, 'Protein'); ligand = group_id(names, 'LIG', 'MOL')
    backbone = group_id(names, 'Backbone'); calpha = group_id(names, 'C-alpha', 'C_alpha')
    system = group_id(names, 'System')
    non_h = group_id(names, 'non-H')
    ligand_heavy_atoms = sorted(set(groups[names[ligand]]) & set(groups[names[non_h]]))
    if not ligand_heavy_atoms:
        raise RuntimeError('No ligand heavy atoms were found')
    append_group(ndx, 'LigandHeavy', ligand_heavy_atoms)
    append_group(ndx, 'Complex', sorted(groups[names[protein]] + groups[names[ligand]]))
    names, _ = read_ndx(ndx); complex_group = group_id(names, 'Complex'); ligand_heavy = group_id(names, 'LigandHeavy')
    time_args = []
    if args.begin_ps is not None: time_args += ['-b', str(args.begin_ps)]
    if args.end_ps is not None: time_args += ['-e', str(args.end_ps)]
    nojump = out / '01_nojump.xtc'; centered = out / '02_centered.xtc'; fitted = out / '03_fitted.xtc'
    run([args.gmx, 'trjconv', '-s', str(work/'prod.tpr'), '-f', str(work/'prod.xtc'), '-o', str(nojump), '-pbc', 'nojump', '-n', str(ndx), *time_args], work, f'{system}\n')
    run([args.gmx, 'trjconv', '-s', str(work/'prod.tpr'), '-f', str(nojump), '-o', str(centered), '-pbc', 'mol', '-center', '-ur', 'compact', '-n', str(ndx)], work, f'{complex_group}\n{complex_group}\n')
    run([args.gmx, 'trjconv', '-s', str(work/'prod.tpr'), '-f', str(centered), '-o', str(fitted), '-fit', 'rot+trans', '-n', str(ndx)], work, f'{backbone}\n{complex_group}\n')
    run([args.gmx, 'rms', '-s', str(work/'prod.tpr'), '-f', str(fitted), '-n', str(ndx), '-o', str(out/'backbone_rmsd.xvg'), '-tu', 'ns'], work, f'{backbone}\n{backbone}\n')
    run([args.gmx, 'rms', '-s', str(work/'prod.tpr'), '-f', str(centered), '-n', str(ndx), '-o', str(out/'ligand_rmsd.xvg'), '-tu', 'ns'], work, f'{backbone}\n{ligand_heavy}\n')
    run([args.gmx, 'rmsf', '-s', str(work/'prod.tpr'), '-f', str(fitted), '-n', str(ndx), '-o', str(out/'calpha_rmsf.xvg'), '-res'], work, f'{calpha}\n')
    run([args.gmx, 'gyrate', '-s', str(work/'prod.tpr'), '-f', str(fitted), '-n', str(ndx), '-o', str(out/'protein_rg.xvg')], work, f'{protein}\n')
    run([args.gmx, 'hbond', '-s', str(work/'prod.tpr'), '-f', str(fitted), '-n', str(ndx), '-num', str(out/'protein_ligand_hbonds.xvg')], work, f'{protein}\n{ligand}\n')
    run([args.gmx, 'covar', '-s', str(work/'prod.tpr'), '-f', str(fitted), '-n', str(ndx), '-o', str(out/'pca_eigenvalues.xvg'), '-v', str(out/'pca_eigenvectors.trr'), '-av', str(out/'pca_average.pdb'), '-l', str(out/'pca_covar.log')], work, f'{calpha}\n{calpha}\n')
    run([args.gmx, 'anaeig', '-s', str(work/'prod.tpr'), '-f', str(fitted), '-n', str(ndx), '-v', str(out/'pca_eigenvectors.trr'), '-first', '1', '-last', '2', '-2d', str(out/'pca_pc1_pc2.xvg')], work, f'{calpha}\n')
    outputs = ["backbone_rmsd.xvg", "ligand_rmsd.xvg", "calpha_rmsf.xvg", "protein_rg.xvg", "protein_ligand_hbonds.xvg", "pca_eigenvalues.xvg", "pca_pc1_pc2.xvg"]
    ligand_values = []
    for line in (out / "ligand_rmsd.xvg").read_text().splitlines():
        if line.strip() and not line.lstrip().startswith(("#", "@")):
            fields = line.split()
            if len(fields) >= 2:
                ligand_values.append(float(fields[1]))
    if not ligand_values:
        raise RuntimeError("No ligand RMSD values were produced")
    ligand_max = max(ligand_values)
    ligand_mean = sum(ligand_values) / len(ligand_values)
    passed = ligand_max <= args.max_ligand_rmsd_nm
    summary = {
        "outputs": outputs, "begin_ps": args.begin_ps, "end_ps": args.end_ps,
        "ligand_rmsd_nm": {"mean": ligand_mean, "maximum": ligand_max, "frames": len(ligand_values)},
        "pose_stability_policy": {
            "required": args.require_pose_stability,
            "max_ligand_rmsd_nm": args.max_ligand_rmsd_nm,
            "metric": "maximum ligand heavy-atom RMSD after backbone alignment",
            "passed": passed,
        },
    }
    (out / "trajectory_analysis_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "md_policy_report.json").write_text(json.dumps(summary["pose_stability_policy"], indent=2) + "\n")
    if args.require_pose_stability and not passed:
        raise RuntimeError(f"Ligand pose stability policy failed: maximum RMSD {ligand_max:.3f} nm exceeds {args.max_ligand_rmsd_nm:.3f} nm")
    print(f"Trajectory analyses ready: {out}")


if __name__ == '__main__': main()
