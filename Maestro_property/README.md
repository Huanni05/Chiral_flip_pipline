# 5. Maestro property

Convert aligned receptor PDBs to Maestro `.mae` format and assign user properties for downstream visualization and analysis.

**Prerequisite:** aligned structures from [Alignment](../Alignment/README.md) (step 2.3), the paired-enantiomer group CSVs written by that stage, and `Data/EDIA_analysis/user_id_ediam.csv` from [`lookup_edia_scores.py`](../EDIA_analysis/lookup_edia_scores.py).

---

## Workflow

| Step | Script | Input | Output |
|------|--------|-------|--------|
| 4b | [`lookup_edia_scores.py`](../EDIA_analysis/lookup_edia_scores.py) | Paired-enantiomer group CSVs + structure-score CSVs | `Data/EDIA_analysis/user_id_ediam.csv` |
| 5 | [`editing_meastro_property_new.py`](editing_meastro_property_new.py) | Aligned PDBs + paired-enantiomer group CSVs + EDIA table | MAE files with user properties |

This script does not use `run_maestro_property.sh`. That shell script only launches the older pocket-CSV editor, [`editing_meastro_property.py`](editing_meastro_property.py).

### Steps performed

1. **PDB → MAE** — convert each file in `Data/Alignment/one_chiral_flip_aligned_structures/` using Schrödinger `structconvert`. Existing outputs in `converted_mae/` are reused and not re-converted (use `--overwrite` to force reconversion).
2. **Property editing** — for each aligned structure (e.g. `rot-g000001_b55a025257_4tyb_chain_D`), assign Maestro user properties from the paired-enantiomer group CSVs.

### Maestro user properties

| Property | Source | Example |
|----------|--------|---------|
| `s_user_ID` | `{uniprot_id}_{identifier}_{tag}` from the group CSV rows that match this structure's group, PDB id, and chain. The tag is `m0`, `m1`, or an `S`/`E` tag such as `S1E1`. Several ligands on that chain are stored as a list. | `['F2QVG4_2w1p_BOG_A_1274_m1', ...]` |
| `s_user_group` | Group token + InChI hash from the aligned filename | `{'g000001_b55a025257'}` |
| `s_user_previous_category` | `category_manual_check` from the manual-curation table when any instance id in `s_user_ID` is listed there. Ids absent from the table are ignored. If none match, the value is `new_entries`. | `1.1` |
| `s_user_EDIAm` | `EDIAm` from `Data/EDIA_analysis/user_id_ediam.csv` for each id in `s_user_ID`. The list has the same length as `s_user_ID`. A missing score file is `no_EDIA_result_for_this_PDB_structure`. A file with no matching ligand, or an id absent from the table, is `no matching ligand`. An entry whose title is only a PDB code, such as `4TYB`, gets an empty value. | `['0.41']` |

A leading `rot-` is stripped and a trailing `_copied` on a per-chain file is ignored, so `rot-g000001_b55a025257_4tyb_chain_D.pdb` and `g000001_b55a025257_4tyb_chain_D_copied.pdb` both get `{'g000001_b55a025257'}`.

`s_user_ID` lists the ligands in that group CSV for the same group, PDB id, and chain, including both enantiomer and epimer tags. A chain file does not receive ligands from another chain or from a structure that was left out of the group.

Structures whose names cannot be parsed, or for which no properties can be assigned, are **not** written to `edited_mae_new/` or the combined MAE. They are listed in `unassigned_structures_new.log`.

**Reference / copied structures without group tokens**

For structures like `rot-1ks7_prepped.pdb` or `9fa6_prepped_copied.pdb`:

1. Look for matching sibling files in the aligned folder with the same PDB id. `rot-<pdb>_prepped` uses per-chain siblings that are not `_copied`. `<pdb>_prepped_copied` uses per-chain `*_copied` siblings. When a prepped copy has none of those, it uses the `rot-` chain files for the same PDB, as with `4tyb_prepped_copied`.
2. If those siblings share one group, one MAE keeps the original name and takes properties from the first matching sibling.
3. If those siblings belong to different groups, the prepped structure is copied once per group. This is done for every such PDB. Each copy is named `[rot-]{group_id}_{original_stem}` and receives the properties of every chain in that group. The unsuffixed `rot-<pdb>_prepped.mae` is not written.
4. If no sibling exists, the structure is logged to `unassigned_structures_new.log` and skipped.

### Inputs

| Path | Source |
|------|--------|
| `Data/Alignment/one_chiral_flip_aligned_structures/` | Alignment step 2.3 |
| `Data/chiral_classification_results/Uniprot_grouping/one_chiral_flip_groups/` | One CSV per group. Each row's tag supplies the suffix of `s_user_ID`. |
| `Data_ready_to_zip/Data_set/Manual_curation_categories_include_invalid_groups.csv` | Tab-separated curation table. `ID` is a list of instance ids; `category_manual_check` is the previous category |
| `Data/EDIA_analysis/user_id_ediam.csv` | Lookup table from `EDIA_analysis/lookup_edia_scores.py`. Rows supply `s_user_EDIAm`. |

Override inputs with `--paired-enantiomers-dir`, `--previous-category-csv`, and `--edia-lookup`.

Build the EDIA table before the property script. It reads `{pdb}structurescores.csv` under `Data/EDIA_analysis/edia_outputs/structure_scores/` and still writes the table when that folder is missing:

```bash
python3 EDIA_analysis/lookup_edia_scores.py
```

### Outputs

```
Data/Maestro_property/
├── converted_mae/                              # PDB -> MAE conversion
├── edited_mae_new/                             # per-structure MAE with properties
├── unassigned_structures_new.log               # structures skipped (no properties)
└── all_structures_with_properties_new.mae      # combined output (assigned only)
```

---

## Production run

Requires Schrödinger (`$SCHRODINGER`):

```bash
export SCHRODINGER=/path/to/schrodinger
$SCHRODINGER/run python3 Maestro_property/editing_meastro_property_new.py
$SCHRODINGER/run python3 Maestro_property/editing_meastro_property_new.py --skip-convert
$SCHRODINGER/run python3 Maestro_property/editing_meastro_property_new.py --overwrite
```

`--skip-convert` reuses MAE files already in `converted_mae/`. `--overwrite` re-runs `structconvert` even when those files exist.

---

## Previous pocket-CSV workflow

[`editing_meastro_property.py`](editing_meastro_property.py) still assigns `s_user_ID` and `s_user_group` from pharmacophore interaction CSVs. [`run_maestro_property.sh`](../run_maestro_property.sh) launches only that script and checks for the pocket-based CSVs and the categorization file. Its outputs are `edited_mae/`, `unassigned_structures.log`, and `all_structures_with_properties.mae`.

```bash
bash run_maestro_property.sh
bash run_maestro_property.sh --clean
bash run_maestro_property.sh --skip-convert
bash run_maestro_property.sh --overwrite
```

---

## Paths

[`paths.py`](paths.py) — respects `PIPELINE_TEST=1` for `test/` outputs.

---

## Related documentation

- [Alignment](../Alignment/README.md)
