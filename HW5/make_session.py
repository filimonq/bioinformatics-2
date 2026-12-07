import argparse
from pathlib import Path

from pymol2 import PyMOL


def main():
    parser = argparse.ArgumentParser(description="Visualize a TM-align full-atom superposition in PyMOL.")
    parser.add_argument("superposition", type=Path, help="F*.pdb from TM-align, with ESMFold uploaded first")
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()

    # TM-align prefixes its PDB with commands for RasMol. Load only the PDB records.
    records = [
        line
        for line in args.superposition.read_text().splitlines()
        if line.startswith(("ATOM  ", "TER", "END"))
    ]
    chains = {line[21:22] for line in records if line.startswith("ATOM  ")}
    if chains != {"A", "B"}:
        parser.error(f"expected output chains A and B, found {sorted(chains)}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    with PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.read_pdbstr("\n".join(records) + "\n", "TM_align")
        cmd.create("ESMFold", "TM_align and chain A")
        cmd.create("AlphaFold2", "TM_align and chain B")
        cmd.delete("TM_align")
        cmd.hide("everything", "all")
        cmd.show("cartoon", "all")
        cmd.color("marine", "ESMFold")
        cmd.color("orange", "AlphaFold2")
        cmd.bg_color("white")
        cmd.set("ray_opaque_background", 1)
        cmd.orient("all")
        cmd.zoom("all", buffer=4)
        cmd.save(str(args.output_dir / "alignment.pse"))
        cmd.png(str(args.output_dir / "alignment.png"), width=1600, height=1200, dpi=180, ray=1)


if __name__ == "__main__":
    main()
