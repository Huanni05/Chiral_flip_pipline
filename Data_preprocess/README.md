# 1. Data Preprocess

Extract ligands from PDB mmCIF files, find enantiomer pairs, keep drug-like ligands, add UniProt IDs, and prepare proteins with Schrödinger.

Scripts are in this folder. Outputs go under `../Data/`. Paths: [`paths.py`](paths.py).

Place gzipped mmCIF input in **`../Data/mmCIF/`** (`*.cif.gz`). The pipeline writes decompressed files to `../Data/mmCIF_rename/`. Test data is under `../Data/test/mmCIF/` (outputs under `../Data/test/`).

## Run

From the repository root:

```bash
export SCHRODINGER=/path/to/your/schrodinger
# Optional: only if your archive is not Data/mmCIF
export MMCIF_SOURCE=/path/to/your/mmCIF          # .cif.gz; default Data/mmCIF
export MMCIF_RENAME=/path/to/your/mmCIF_rename   # decompressed .cif; default Data/mmCIF_rename
bash run_data_preprocess.sh
```

Offline: add `--skip-uniprot --skip-prepwizard`

Needs RDKit, `requests`, `tqdm`, [UniCON](https://www.zbh.uni-hamburg.de/forschung/amd/software/unicon.html) (obtain from the [NAOMI ChemBio Suite](https://software.zbh.uni-hamburg.de) and place the tree at `Data_preprocess/unicon_1.5.0/` so the binary is `unicon_1.5.0/unicon`), a licensed Schrödinger install (PrepWizard), and RCSB access for UniProt. UniCON is not included in this repository.

## Steps

| Step | Script | Output |
|------|--------|--------|
| 1.1a | `extract_split_ligands.sh` | One SDF per ligand |
| 1.1b | `convert_sdf_to_inchi.py` | `all_inchis_dict.txt` |
| 1.1c | `classify_chiral_compounds.py` | `one_chiral_center_enantiomers.txt`, `epimers.txt`, and their SDFs |
| 1.2–1.3 | `filter_and_annotate_enantiomers.py` | `one_chiral_flip` SDF and index, UniProt map, `one_chiral_flip_ids.txt` |
| 1.3c | `group_one_chiral_flip.py` | m-pair and epimer group CSVs, `one_chiral_flip_pdb_ids.txt` |
| 1.4 | `maestro_protein_preparation.sh` | `{pdb}_prepped.mae` for those PDB ids |

Drug-likeness (1.2): MW strictly above 181 and below 800, HBA ≤ 16, rotatable bonds ≤ 20, at least one ring. These depend on connectivity, so each one-chiral-center enantiomer group and each epimer group is scored from its representative structure only. A failing representative removes the whole group. Passing groups are written together as `one_chiral_flip`, enantiomer groups first.

Identifiers look like `{pdb}_{het}_{chain}_{resseq}`. In `one_chiral_flip_ids.txt` an enantiomer ends in `_m0` or `_m1`. An epimer ends in its stereoisomer number and pair numbers, such as `_E1P1` or `_E2P1;E2P2`. One-chiral-center enantiomers are the stereoisomers with a single tetrahedral center that differ at that center. Epimers (two or more centers, linked by a one-center change) are included in the same filtered set.

Grouping (1.3c) writes enantiomer pairs and epimer groups together in `Uniprot_grouping/one_chiral_flip_groups/`. Each CSV has `pair_type` `enantiomer` or `epimer`. An enantiomer group shares a UniProt ID and the InChI before `/m`, and contains both `m0` and `m1`. An epimer group stays inside one classification block: the same UniProt ID, the same InChI before `/t`, and a `P` number carried by two different `E` numbers. Connected tags such as `E1P1;E1P2`, `E2P1`, and `E3P2` stay in one group. Protein preparation uses the lowercase PDB ids from both pair types. Alignment aligns both.

Existing files are skipped on re-run. Delete the relevant `Data/` folders for a full redo.

## Outputs (`Data/`)

```
ligand_sdf_structure_from_mmCIF(_separated)/   # 1.1a
ligand_sdf_..._InChI/                          # 1.1b
chiral_classification_results/                 # 1.1c–1.3
chiral_classification_results/Drug_likeness_evaluation/summary.txt  # 1.2
chiral_classification_results/Uniprot_grouping/  # 1.3c
one_chiral_flip_ids.txt                        # 1.3
Enantiomer_pdbstructure_maeformat/             # 1.4
Enantiomer_protein_preperation/                # 1.4 PrepWizard MAE
```

Next: [Alignment](../Alignment/README.md)
