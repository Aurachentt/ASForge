#!/usr/bin/env python3
"""Compute manuscript physicochemical, chemical-space, and novelty outputs."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdFingerprintGenerator, rdMolDescriptors
from scipy.stats import gaussian_kde
from sklearn.decomposition import PCA


def canonical_mol(smiles: str):
    mol = Chem.MolFromSmiles(str(smiles).strip())
    return (mol, Chem.MolToSmiles(mol, canonical=True)) if mol is not None else (None, None)


def load_csv(path: Path, dataset: str, smiles_column: str):
    frame = pd.read_csv(path)
    if smiles_column not in frame.columns:
        raise ValueError(f"Missing column {smiles_column!r} in {path}")
    id_column = next((name for name in ("id", "name", "ligand_name", "candidate_id") if name in frame.columns), None)
    rows, invalid = [], 0
    for index, row in frame.iterrows():
        mol, smiles = canonical_mol(row[smiles_column])
        if mol is None:
            invalid += 1
            continue
        rows.append({"id": str(row[id_column]) if id_column else f"{dataset}_{index}", "dataset": dataset, "smiles": smiles, "mol": mol})
    return rows, invalid


def load_sdf(path: Path, dataset: str):
    files = [path] if path.is_file() else sorted([*path.glob("*.sdf"), *path.glob("*.sdf.gz")])
    rows, invalid = [], 0
    for file in files:
        for index, raw_mol in enumerate(Chem.ForwardSDMolSupplier(str(file), removeHs=False)):
            if raw_mol is None:
                invalid += 1
                continue
            mol = Chem.RemoveHs(raw_mol)
            identifier = raw_mol.GetProp("_Name") if raw_mol.HasProp("_Name") else f"{file.stem}_{index}"
            rows.append({"id": identifier, "dataset": dataset, "smiles": Chem.MolToSmiles(mol, canonical=True), "mol": mol})
    return rows, invalid


def load_dataset(path: Path, dataset: str, smiles_column: str):
    if not path.exists():
        raise FileNotFoundError(path)
    return load_csv(path, dataset, smiles_column) if path.suffix.lower() == ".csv" else load_sdf(path, dataset)


def parse_reference(value: str):
    if "=" not in value:
        raise ValueError(f"Reference must be NAME=PATH, received: {value}")
    name, path = value.split("=", 1)
    if not name.strip() or not path.strip():
        raise ValueError(f"Reference must be NAME=PATH, received: {value}")
    return name.strip(), Path(path).expanduser().resolve()


def descriptor_row(row: dict) -> dict:
    mol = row["mol"]
    return {
        "id": row["id"], "dataset": row["dataset"], "smiles": row["smiles"],
        "mw": float(Descriptors.MolWt(mol)), "clogp": float(Crippen.MolLogP(mol)),
        "tpsa": float(rdMolDescriptors.CalcTPSA(mol)), "qed": float(QED.qed(mol)),
        "hbd": int(Lipinski.NumHDonors(mol)), "hba": int(Lipinski.NumHAcceptors(mol)),
        "rotatable": int(Lipinski.NumRotatableBonds(mol)),
    }


def write_property_summary(frame: pd.DataFrame, output: Path) -> None:
    rows = []
    for dataset, group in frame.groupby("dataset", sort=False):
        for prop in ("mw", "clogp", "tpsa", "qed", "hbd", "hba", "rotatable"):
            values = group[prop].to_numpy(dtype=float)
            rows.append({"dataset": dataset, "property": prop, "n": len(values), "mean": np.mean(values),
                         "median": np.median(values), "q1": np.percentile(values, 25),
                         "q3": np.percentile(values, 75), "min": np.min(values), "max": np.max(values)})
    pd.DataFrame(rows).to_csv(output, index=False)


def plot_properties(frame: pd.DataFrame, output_dir: Path) -> None:
    settings = {"qed": ("Quantitative Estimate of Drug-likeness (QED)", (0, 1)),
                "tpsa": ("Topological Polar Surface Area (TPSA, A^2)", (0, 200)),
                "clogp": ("cLogP", (-2, 8)), "mw": ("Molecular Weight (Da)", (0, 800))}
    colors = ["#4c78a8", "#54a24b", "#8f63b8", "#e45756", "#f2cf5b"]
    for prop, (xlabel, limits) in settings.items():
        fig, ax = plt.subplots(figsize=(8, 6), dpi=200)
        xs = np.linspace(*limits, 400)
        for color, (dataset, group) in zip(colors, frame.groupby("dataset", sort=False)):
            values = group[prop].dropna().to_numpy(dtype=float)
            if len(values) < 2 or np.allclose(values, values[0]):
                continue
            density = gaussian_kde(values)(xs)
            ax.plot(xs, density, color=color, linewidth=1.8, label=dataset)
            ax.fill_between(xs, 0, density, color=color, alpha=0.18)
        ax.set(xlabel=xlabel, ylabel="Density", xlim=limits)
        ax.legend(frameon=False)
        fig.tight_layout(); fig.savefig(output_dir / f"property_{prop}.png", dpi=300); plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generated", required=True, type=Path, help="Generated SDF directory/file or CSV.")
    parser.add_argument("--reference", action="append", default=[], help="Known-active set as NAME=CSV; repeatable.")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--smiles-column", default="smiles")
    parser.add_argument("--fingerprint-radius", type=int, default=2, help="Morgan radius 2 is ECFP4.")
    parser.add_argument("--fingerprint-bits", type=int, default=2048)
    parser.add_argument("--no-plots", action="store_true")
    args = parser.parse_args()

    out = args.output_dir.expanduser().resolve()
    if out.exists() and any(out.iterdir()):
        raise RuntimeError(f"Output directory is not empty: {out}")
    out.mkdir(parents=True, exist_ok=True)
    generated, invalid_generated = load_dataset(args.generated.expanduser().resolve(), "Generated", args.smiles_column)
    references, invalid = [], {"Generated": invalid_generated}
    for value in args.reference:
        name, path = parse_reference(value)
        rows, count = load_dataset(path, name, args.smiles_column)
        references.extend(rows); invalid[name] = count
    if not generated:
        raise RuntimeError("No valid generated molecules were loaded")

    unique, seen = [], set()
    for row in [*generated, *references]:
        key = (row["dataset"], row["smiles"])
        if key not in seen:
            seen.add(key); unique.append(row)
    generated = [row for row in unique if row["dataset"] == "Generated"]
    references = [row for row in unique if row["dataset"] != "Generated"]
    all_rows = [*generated, *references]

    descriptor_frame = pd.DataFrame(descriptor_row(row) for row in all_rows)
    descriptor_frame.to_csv(out / "molecular_properties.csv", index=False)
    write_property_summary(descriptor_frame, out / "property_summary.csv")

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=args.fingerprint_radius, fpSize=args.fingerprint_bits)
    fingerprints = [generator.GetFingerprint(row["mol"]) for row in all_rows]
    arrays = np.zeros((len(fingerprints), args.fingerprint_bits), dtype=np.uint8)
    for index, fingerprint in enumerate(fingerprints):
        DataStructs.ConvertToNumpyArray(fingerprint, arrays[index])
    pca = PCA(n_components=2, random_state=0)
    coordinates = pca.fit_transform(arrays)
    pca_frame = pd.DataFrame({"id": [row["id"] for row in all_rows], "dataset": [row["dataset"] for row in all_rows],
                              "smiles": [row["smiles"] for row in all_rows], "pc1": coordinates[:, 0], "pc2": coordinates[:, 1]})
    pca_frame.to_csv(out / "chemical_space_pca.csv", index=False)

    similarity_rows = []
    reference_datasets = list(dict.fromkeys(row["dataset"] for row in references))
    reference_fps = {name: [generator.GetFingerprint(row["mol"]) for row in references if row["dataset"] == name] for name in reference_datasets}
    for generated_row, query in zip(generated, fingerprints[:len(generated)]):
        maxima = []
        for dataset, ref_fps in reference_fps.items():
            value = max(DataStructs.BulkTanimotoSimilarity(query, ref_fps)) if ref_fps else np.nan
            maxima.append(value)
            similarity_rows.append({"id": generated_row["id"], "smiles": generated_row["smiles"], "reference_set": dataset, "max_tanimoto": value})
        if maxima:
            similarity_rows.append({"id": generated_row["id"], "smiles": generated_row["smiles"], "reference_set": "All_actives", "max_tanimoto": max(maxima)})
    similarity_frame = pd.DataFrame(similarity_rows, columns=["id", "smiles", "reference_set", "max_tanimoto"])
    similarity_frame.to_csv(out / "novelty_tanimoto.csv", index=False)
    if not similarity_frame.empty:
        similarity_frame.groupby("reference_set")["max_tanimoto"].describe(percentiles=[0.25, 0.5, 0.75, 0.9]).to_csv(out / "novelty_summary.csv")

    if not args.no_plots:
        plot_properties(descriptor_frame, out)
        fig, ax = plt.subplots(figsize=(8, 6), dpi=200)
        for dataset, group in pca_frame.groupby("dataset", sort=False):
            ax.scatter(group.pc1, group.pc2, s=8 if dataset == "Generated" else 22, alpha=0.45 if dataset == "Generated" else 0.85, label=dataset, linewidths=0)
        ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}%)")
        ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}%)")
        ax.legend(frameon=False)
        fig.tight_layout(); fig.savefig(out / "chemical_space_pca.png", dpi=300); plt.close(fig)
        groups = [(name, group.max_tanimoto.to_numpy()) for name, group in similarity_frame.groupby("reference_set", sort=False) if name != "All_actives"]
        if groups:
            fig, ax = plt.subplots(figsize=(8, 6), dpi=200)
            ax.boxplot([values for _, values in groups], labels=[name for name, _ in groups], showfliers=False)
            ax.set_ylabel("Maximum Tanimoto similarity (ECFP4)")
            fig.tight_layout(); fig.savefig(out / "novelty_tanimoto.png", dpi=300); plt.close(fig)

    summary = {"generated_valid_unique": len(generated), "reference_valid_unique": len(references), "reference_sets": reference_datasets,
               "invalid_records": invalid, "fingerprint": {"type": "Morgan/ECFP4", "radius": args.fingerprint_radius, "bits": args.fingerprint_bits},
               "pca_explained_variance_ratio": pca.explained_variance_ratio_.tolist()}
    (out / "characterization_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
