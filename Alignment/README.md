# 2. Alignment

Align one-chiral-flip chains and extract their ligands.

Scripts are in this folder. Outputs go under `../Data/Alignment/`. Paths: [`paths.py`](paths.py).

Needs [Data Preprocess](../Data_preprocess/README.md) through step 1.5.

## Run

From the repository root:

```bash
export SCHRODINGER=/path/to/your/schrodinger
bash run_alignment.sh
```

Skip Schrödinger: `--skip-mae-convert --skip-structalign`  
Skip ligand extract: `--skip-ligand-extract`

Needs BioPython, a licensed Schrödinger install (`structconvert`, `structalign`), and [LigandExtractor](https://www.zbh.uni-hamburg.de/forschung/amd/software/ligandextractor.html) (obtain from the [NAOMI ChemBio Suite](https://software.zbh.uni-hamburg.de) and place the tree at `Alignment/LigandExtractor_1.0.1/` so the binary is `LigandExtractor_1.0.1/LigandExtractor`). LigandExtractor is not included in this repository.

## Steps

| Step | Script | Output |
|------|--------|--------|
| 2.1–2.2 | `parse_chains.py` | MAE→PDB, then one PDB per chain |
| 2.3 | `schrodinger.sh` | Aligned PDBs |
| 2.4 | `ligand_extractor_prep.sh` | Ligand SDFs |

Existing prep PDBs, parsed chains, and ligand SDFs are skipped. Delete `Data/Alignment/` for a full redo of the alignment outputs. Step 2.3 re-runs `structalign`.

## Outputs (`Data/Alignment/`)

```
one_chiral_flip_prep_pdbformat/          # 2.1
one_chiral_flip_parsed_chain/            # 2.2
one_chiral_flip_aligned_structures/      # 2.3
one_chiral_flip_aligned_ligandextract/   # 2.4
```

Next: [Pharmacophore generation](../Pharmacophore_generation_after_alignment/README.md)
