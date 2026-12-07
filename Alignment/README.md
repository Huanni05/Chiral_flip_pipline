# 2. Alignment

Align enantiomer and epimer chains and extract their ligands.

Grouping is done in Data Preprocess (`group_one_chiral_flip.py`). Both pair types are written to `one_chiral_flip_groups/`. Structalign aligns every group in that folder.

Scripts are in this folder. Outputs go under `../Data/Alignment/`. Paths: [`paths.py`](paths.py).

Needs [Data Preprocess](../Data_preprocess/README.md) through step 1.4.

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
| 2.1–2.2 | `group_and_parse_chains.py` | MAE→PDB, chain PDBs for enantiomer and epimer groups |
| 2.3 | `schrodinger.sh` | Aligned PDBs |
| 2.4 | `ligand_extractor_prep.sh` | Ligand SDFs |

Group CSVs and `group_manifest.tsv` are written by Data Preprocess under `Data/chiral_classification_results/Uniprot_grouping/`. Filenames use `group_id`.

Existing prep PDBs, parsed chains, and ligand SDFs are skipped. Delete `Data/Alignment/` for a full redo of the alignment outputs. Step 2.3 re-runs `structalign`.

## Outputs

Grouping, from Data Preprocess (`Data/chiral_classification_results/Uniprot_grouping/`):

```
one_chiral_flip_groups/          # enantiomer and epimer pairs, pair_type column
one_chiral_flip_unpaired/
one_chiral_flip_pdb_ids.txt
group_manifest.tsv
grouping_summary.txt
```

Alignment (`Data/Alignment/`):

```
Enantiomer_prep_pdbformat/                   # 2.1
one_chiral_flip_parsed_chain/               # 2.2 both pair types
paired_enantiomers_aligned_structures/       # 2.3 both pair types
Enantiomer_aligned_structure_ligandextract/  # 2.4
```

Next: [Pharmacophore generation](../Pharmacophore_generation_after_alignment/README.md)
