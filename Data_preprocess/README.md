# 1. Data Preprocess

Extract ligands from PDB mmCIF files, find one-chiral-flip pairs (one-center enantiomers and epimers), keep drug-like ligands, add UniProt IDs, and prepare proteins with Schrödinger.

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
| 1.3c | `group_one_chiral_flip.py` | Enantiomer and epimer group CSVs, `one_chiral_flip_pdb_ids.txt` |
| 1.4 | `maestro_protein_preparation.sh` | `{pdb}_prepped.mae` for those PDB ids |

## How a one-chiral-flip pair is identified

A one-chiral-flip pair is two stereoisomers of the same connectivity that differ at exactly one tetrahedral center. The `/t` layer lists those centers and their signs. Before two InChIs are compared, the script reads `/m` and changes the signs only in this way:

- `/m1` flips every `/t` sign.
- `/m0` leaves every `/t` sign unchanged.
- A missing `/m` also leaves every `/t` sign unchanged. It is not given the label `m0`.
- Any other `/m` value is not compared.

`/s1` or a missing `/s` layer is accepted. `/s2` and `/s3` are not compared.

A ligand name looks like `1bnm_AL8_A_555`: PDB id, ligand residue name, chain, residue number. The examples below are rows from this dataset. In the output files the columns are separated by tabs. Long InChIs are shown from `/t` onward; the full string is in the cited file.

### 1.1a Extract and split

One ligand from a structure becomes one SDF. Two stereoisomers of the same ligand in different structures stay separate files.

```text
1bnm_AL8_A_555.sdf
1bnv_AL7_A_555.sdf
```

### 1.1b InChI

Each SDF is converted to one InChI. Ligands with no `/t` layer have no tetrahedral stereo and are dropped. A `?` in `/t` is undefined stereo and is dropped.

```text
1bnm_AL8_A_555    InChI=1S/C14H17N3O5S3/.../t12-/m0/s1
1bnv_AL7_A_555    InChI=1S/C14H17N3O5S3/.../t12-/m1/s1
```

### 1.1c Classify

Ligands are first grouped by the InChI before `/t`, so they share connectivity. Inside that group, two InChIs are a pair when exactly one center differs after the `/m` flip.

**One chiral center.** The two drawings are mirror images. The output tag is the `/m` layer itself. The chiral-center count is not printed.

From `one_chiral_center_enantiomers.txt`:

```text
Group representative: 1bnm_AL8_A_555
Number of entries in group: 2
1bnm_AL8_A_555    .../t12-/m0/s1    m0
1bnv_AL7_A_555    .../t12-/m1/s1    m1
```

`/m1` flips the `/t12-` sign, so the signs used for comparison are `12-` and `12+`. That is one difference, so the group is a one-center enantiomer.

**Two or more centers.** A link is one changed center, not a flip of every center. Distinct InChIs in the group are numbered `E1`, `E2`, `E3` in InChI sort order. Each one-center link is numbered `P1`, `P2` in the same sort order. A stereoisomer in two links keeps both tags, joined by `;`.

From `one_chiral_flip.txt`. All three InChIs are `/m1`, so every sign is flipped before the comparison. The centers that still differ are the epimer links:

```text
Group representative: 1v00_BGC_E_1_GAL_E_2
Number of entries in group: 4
Number of chiral center: 10
1v00_BGC_E_1_GAL_E_2    .../t3-,4-,5+,6+,7-,8-,9-,10-,11-,12+/m1/s1    E1P1
4u5k_BGC_C_1_BGC_C_2    .../t3-,4-,5-,6+,7-,8-,9-,10-,11-,12+/m1/s1    E2P1;E2P2
4u5k_BGC_D_1_BGC_D_2    .../t3-,4-,5-,6+,7-,8-,9-,10-,11-,12+/m1/s1    E2P1;E2P2
5d5a_BGC_B_1_GLC_B_2    .../t3-,4-,5-,6+,7-,8-,9-,10-,11-,12-/m1/s1    E3P2
```

After the `/m1` flip, `E1` and `E2` differ only at center 5, so they share `P1`. `E2` and `E3` differ only at center 12, so they share `P2`. `E1` and `E3` differ at both of those centers, so they are not a direct pair; they stay in this group because both are linked through `E2`. The two `4u5k` ligands have the same InChI, so both are `E2P1;E2P2`. `E` numbers follow InChI sort order. The epimer tag replaces the `/m` label, so these rows are not tagged `m1`.

A missing `/m` uses the `/t` signs as written and is not labeled `m0`. This pair is also in `one_chiral_flip.txt`:

```text
Group representative: 6igz_8CT_7_321
Number of entries in group: 2
Number of chiral center: 4
6igz_8CT_F_302    .../t35-,36+,37+,38-          E1P1
6igz_8CT_7_321    .../t35-,36+,37-,38-/m0/s1    E2P1
```

`6igz_8CT_F_302` has no `/m`, so its signs stay `35-,36+,37+,38-`. `/m0` on the other ligand also leaves its signs unchanged. The two differ only at center 37. The tag is `E1P1`, not `m0`.

A flip of every center, with two or more centers, is a multi-center enantiomer and is not written into the one-chiral-flip set. Stereoisomers that differ at two centers and have no one-center path between them are other diastereomers.

### 1.2 Drug-likeness

The four checks use connectivity only: molecular weight strictly above 181 and below 800, at most 16 hydrogen-bond acceptors, at most 20 rotatable bonds, and at least one ring. Only the group representative is scored. The representative is the first ligand name in alphabetical order.

The representative of the `1bnm` / `1bnv` group is `1bnm_AL8_A_555`. It passes, so `1bnv_AL7_A_555` is kept with it. If the representative fails, or its structure is missing, the whole group is removed. Passing enantiomer groups are written first, then passing epimer groups, into `one_chiral_flip.txt`.

### 1.3 UniProt and identifiers

Each kept ligand is one row: identifier, PDB id, InChI, UniProt id, chain.

```text
1bnm_AL8_A_555    1bnm    .../t12-/m0/s1    P00918    A
1bnv_AL7_A_555    1bnv    .../t12-/m1/s1    P00918    A
6jr2_36J_A_301    6jr2    .../t12-,14+/m0/s1    A0A0N9XBU7    A
```

`one_chiral_flip_ids.txt` copies the tag onto the ligand name. An enantiomer ends in `_m0` or `_m1`. An epimer ends in its `E`/`P` tag. Several ligands with the same InChI share that tag.

```text
1bnm_AL8_A_555_m0
1bnv_AL7_A_555_m1
6jr2_36J_A_301_E1P1
6jr5_ZHB_A_301_E2P1
6igz_8CT_F_302_E1P1
```

If `one_chiral_flip_with_uniprot.txt` already exists, this step does not query UniProt again.

### 1.3c Group by UniProt

Both pair types are written to `chiral_classification_results/Uniprot_grouping/one_chiral_flip_groups/`. Each CSV has `pair_type` `enantiomer` or `epimer`. Ligands with no UniProt id are left out.

An enantiomer group needs the same UniProt id and the same InChI before `/m`, so the `/t` signs match and only `/m` differs. It is kept only when both `m0` and `m1` are present. `1bnm_AL8_A_555` (`m0`) and `1bnv_AL7_A_555` (`m1`) share UniProt `P00918` and are alignment group `g000081`. The same two InChIs on a different UniProt id would be a different group. A lone `m0`, or a ligand with no `/m` layer, goes to `one_chiral_flip_unpaired/`.

An epimer group does not need `m0` and `m1`. It stays inside one classification block and needs the same UniProt id and the same InChI before `/t`. A `P` number is a link only when two different `E` numbers carry it. `6jr2_36J_A_301` and `6jr2_36J_B_301` are both `/t12-,14+/m0/s1` with tag `E1P1`. `6jr5_ZHB_A_301`, `6jr5_ZHB_B_301`, `6jrb_ZHB_A_301`, and `6jrb_ZHB_B_301` are `/t12-,14-/m0/s1` with tag `E2P1`. All six share UniProt `A0A0N9XBU7` and are alignment group `g000329`, even though none is `/m1`. The repeated `E2P1` rows stay because `E1P1` is present. `P1` with only `E1` is not a link. The `1v00` / `4u5k` / `5d5a` epimer block has no UniProt id, so it is not an alignment group. `6igz_8CT_F_302` and `6igz_8CT_7_321` are one classification pair, but their UniProt ids are `A0A4V8H008` and `A0A4V8H001`, so they are not aligned together. The same `E`/`P` tags in another classification block are not the same pair, because `P` numbers restart in every block. Alignment aligns both the enantiomer groups and the epimer groups that pass these checks.

`one_chiral_flip_pdb_ids.txt` lists the lowercase PDB ids from both pair types, including `1bnm`, `1bnv`, `6jr2`, and `6jr5`.

### 1.4 Protein preparation

PrepWizard runs only for the PDB ids in that list. `1BNM.cif` and `1bnm.cif` are the same entry. The prepared files are named with the lowercase id: `1bnm.mae` and `1bnm_prepped.mae`.

If `ligand_sdf_structure_from_mmCIF_separated_InChI/` already exists, steps 1.1a and 1.1b are not run again. Delete the relevant `Data/` folders for a full redo.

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
