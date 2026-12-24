"""Recalculate heavy-atom contacts with original 1RKP residue numbering."""

import csv
import math
from pathlib import Path


def heavy_atoms(path):
    atoms = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() in ("H", "D"):
            continue
        xyz = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
        atoms.append((line, xyz))
    if not atoms:
        raise ValueError(f"No heavy atoms in {path}")
    return atoms


def main():
    root = Path(__file__).resolve().parents[1]
    receptor = heavy_atoms(root / "prepared/receptor_heavy.pdb")
    ligand = heavy_atoms(root / "results/docked_ligand.pdb")
    residues = {}
    for line, xyz in receptor:
        key = (line[21], line[17:20].strip(), int(line[22:26]))
        distance, ligand_atom = min(
            (math.dist(xyz, point), atom[12:16].strip()) for atom, point in ligand
        )
        if key not in residues or distance < residues[key][0]:
            residues[key] = (distance, line[12:16].strip(), ligand_atom)

    output = root / "results/contacts.tsv"
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "original_chain", "original_resname", "original_resnum",
            "minimum_heavy_atom_distance_A", "receptor_atom", "ligand_atom",
        ])
        for key, (distance, receptor_atom, ligand_atom) in sorted(
            residues.items(), key=lambda item: item[1][0]
        ):
            if distance <= 4.0:
                writer.writerow([*key, f"{distance:.3f}", receptor_atom, ligand_atom])
    print(output)


if __name__ == "__main__":
    main()
