#!/usr/bin/env python3
"""Extract a ligand-centered pocket from a PDB file without PyMOL.

This implements the practical equivalent of:

    select lig, resn VGH
    select pocket, (byres (target within 10 of lig)) and not lig
    select pocket_with_lig, byres (target within 10 of lig)

The output is suitable as a TargetDiff pocket input.
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path


ATOM_RECORDS = {"ATOM", "HETATM"}


@dataclass(frozen=True)
class AtomRecord:
    line: str
    record: str
    resname: str
    chain: str
    resseq: str
    icode: str
    x: float
    y: float
    z: float

    @property
    def residue_id(self) -> tuple[str, str, str, str]:
        return (self.chain, self.resseq, self.icode, self.resname)


def parse_atom_line(line: str) -> AtomRecord | None:
    record = line[0:6].strip()
    if record not in ATOM_RECORDS:
        return None
    try:
        return AtomRecord(
            line=line,
            record=record,
            resname=line[17:20].strip(),
            chain=line[21].strip(),
            resseq=line[22:26].strip(),
            icode=line[26].strip(),
            x=float(line[30:38]),
            y=float(line[38:46]),
            z=float(line[46:54]),
        )
    except ValueError as exc:
        raise ValueError(f"Cannot parse atom coordinates from line: {line.rstrip()}") from exc


def read_pdb_atoms(path: Path) -> list[AtomRecord]:
    atoms: list[AtomRecord] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            atom = parse_atom_line(line)
            if atom is not None:
                atoms.append(atom)
    if not atoms:
        raise ValueError(f"No ATOM/HETATM records found in {path}")
    return atoms


def sq_distance(a: AtomRecord, b: AtomRecord) -> float:
    return (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2


def atoms_within_ligand_residues(
    atoms: list[AtomRecord],
    ligand_atoms: list[AtomRecord],
    radius: float,
) -> set[tuple[str, str, str, str]]:
    radius_sq = radius * radius
    pocket_residues: set[tuple[str, str, str, str]] = set()
    for atom in atoms:
        for lig_atom in ligand_atoms:
            if sq_distance(atom, lig_atom) <= radius_sq:
                pocket_residues.add(atom.residue_id)
                break
    return pocket_residues


def write_atoms(path: Path, atoms: list[AtomRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for atom in atoms:
            handle.write(atom.line if atom.line.endswith("\n") else atom.line + "\n")
        handle.write("END\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract a by-residue pocket around a ligand resname.")
    parser.add_argument("--structure", required=True, help="Input full protein-ligand PDB.")
    parser.add_argument("--ligand-resname", required=True, help="Ligand residue name, e.g. VGH.")
    parser.add_argument("--radius", type=float, default=10.0, help="Pocket radius in Angstrom.")
    parser.add_argument("--output-dir", required=True, help="Output directory.")
    args = parser.parse_args()

    structure = Path(args.structure).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    ligand_resname = args.ligand_resname.strip()

    atoms = read_pdb_atoms(structure)
    ligand_atoms = [atom for atom in atoms if atom.resname == ligand_resname]
    if not ligand_atoms:
        raise ValueError(f"No ligand atoms found with resname {ligand_resname!r} in {structure}")

    ligand_residue_ids = {atom.residue_id for atom in ligand_atoms}
    pocket_residue_ids = atoms_within_ligand_residues(atoms, ligand_atoms, args.radius)

    ligand_out = [atom for atom in atoms if atom.residue_id in ligand_residue_ids]
    pocket_with_lig = [atom for atom in atoms if atom.residue_id in pocket_residue_ids]
    pocket_without_lig = [
        atom for atom in pocket_with_lig
        if atom.residue_id not in ligand_residue_ids
    ]
    protein_without_lig = [
        atom for atom in atoms
        if atom.residue_id not in ligand_residue_ids
    ]

    write_atoms(output_dir / "reference_ligand.pdb", ligand_out)
    write_atoms(output_dir / "pocket.pdb", pocket_without_lig)
    write_atoms(output_dir / "pocket_with_ligand.pdb", pocket_with_lig)
    write_atoms(output_dir / "protein_without_ligand.pdb", protein_without_lig)

    print(f"Input atoms: {len(atoms)}")
    print(f"Ligand atoms: {len(ligand_out)}")
    print(f"Pocket residues with ligand: {len(pocket_residue_ids)}")
    print(f"Pocket atoms without ligand: {len(pocket_without_lig)}")
    print(f"Wrote outputs under: {output_dir}")


if __name__ == "__main__":
    main()

