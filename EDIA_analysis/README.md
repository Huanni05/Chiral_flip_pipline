# EDIA analysis

Score the electron-density support of each X-ray structure used in the enantiomer set. PDB codes come from filenames in [`../Data/Alignment/Enantiomer_prep_pdbformat/`](../Data/Alignment/Enantiomer_prep_pdbformat/). The code is the part of the filename before the first `_`. Those prep files are only an ID list. The structure that is scored is the official deposited mmCIF from RCSB.

Scripts in this folder write under [`../Data/EDIA_analysis/`](../Data/EDIA_analysis/).

## Run

From this folder, with the EDIAscorer license already activated:

```bash
pip install gemmi
./EDIAscorer_1.4.0/EDIAscorer --license <license key>

./edia_scorer.sh -pdb 7jwn
./edia_scorer.sh -jobs 4
```

`-pdb` scores one PDB code. `-jobs` is how many structures to score at once (default 1). A code that already has `structure_scores/{pdb}structurescores.csv` is skipped. EM and NMR entries are not scored.

`gemmi` builds the 2Fo-Fc CCP4 map from the PDBe validation structure-factor CIF. `pip install gemmi` provides the Python package used here. If the `gemmi` command is on `PATH`, the script uses that instead.

## What the scorer does

For each unique X-ray PDB code:

1. Read `EXPDTA` from a local prep PDB. Entries that are not X-ray are recorded and skipped.
2. Download `{pdb}.cif` and `{pdb}_validation_2fo-fc_map_coef.cif.gz` from RCSB.
3. Build a CCP4 map with gemmi, masked to the deposited model.
4. Run [`EDIAscorer_1.4.0/EDIAscorer`](EDIAscorer_1.4.0/EDIAscorer) on that mmCIF and map.

The deposited model already contains the ligands, so no separate ligand file is passed. RSCC is left off.

## Outputs

Under `Data/EDIA_analysis/`:

```
pdb_id_edia_list.txt                         # every unique PDB code
edia_skipped_non_xray.txt                    # EM, NMR, and other non-X-ray codes
edia_error_log.txt                           # download, gemmi, or EDIAscorer failures
edia_outputs/structure_scores/{pdb}structurescores.csv
edia_outputs/atom_scores/{pdb}atomscores.csv
edia_outputs/cif_files/{pdb}EDIA.cif         # B-factor and occupancy replaced by EDIA
cache/{pdb}/                                 # official mmCIF and structure-factor CIF
```

`{pdb}structurescores.csv` columns used downstream are `Name`, `Chain`, `ID`, and `EDIAm`. Ligands are reported there as molecules. Delete a structure's `cache/{pdb}/` and its three output files to score it again.

## After scoring

[`lookup_edia_scores.py`](lookup_edia_scores.py) matches each paired-enantiomer user id to `EDIAm` in the structure-score CSVs and writes `Data/EDIA_analysis/user_id_ediam.csv`.

[`access_EDIA.py`](access_EDIA.py) is the earlier proteins.plus route. It submits the same PDB codes to the EDIA REST service instead of running the local binary.

## Citation

If you use EDIAscorer, cite Meyder et al., J. Chem. Inf. Model. 2017, 57, 2437–2447. DOI: [10.1021/acs.jcim.7b00391](https://doi.org/10.1021/acs.jcim.7b00391). Tool details are in [`EDIAscorer_1.4.0/README.md`](EDIAscorer_1.4.0/README.md).
