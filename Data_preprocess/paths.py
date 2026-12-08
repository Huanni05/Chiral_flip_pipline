"""Central path configuration for pipeline data under Data/ (or Data/test/)."""

import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(SCRIPT_DIR)


def _abs(path):
    if not os.path.isabs(path):
        path = os.path.join(PROJECT_ROOT, path)
    return os.path.normpath(os.path.abspath(path))


PRODUCTION_DATA = _abs(os.path.join(PROJECT_ROOT, "Data"))
TRIAL_DATA = _abs(os.path.join(PRODUCTION_DATA, "test"))
TRIAL_MMCIF = _abs(os.path.join(TRIAL_DATA, "mmCIF"))

IS_TEST = os.environ.get("PIPELINE_TEST", "") == "1"


def _select_data_dir():
    if IS_TEST:
        return _abs(os.path.join(PROJECT_ROOT, "test"))
    override = os.environ.get("PIPELINE_DATA_DIR")
    if override:
        return _abs(override)
    mmcif = os.environ.get("MMCIF_SOURCE")
    if mmcif and _abs(mmcif) == TRIAL_MMCIF:
        return TRIAL_DATA
    return PRODUCTION_DATA


DATA_DIR = _select_data_dir()
BASE_DIR = DATA_DIR

# Step 1.1 — ligand extraction
if IS_TEST:
    LIGAND_SDF_DIR = os.path.join(DATA_DIR, "ligand_sdf")
    SEPARATED_SDF_DIR = os.path.join(DATA_DIR, "ligand_sdf_separated")
    INCHI_DIR = os.path.join(DATA_DIR, "ligand_sdf_separated_InChI")
else:
    LIGAND_SDF_DIR = os.path.join(DATA_DIR, "ligand_sdf_structure_from_mmCIF")
    SEPARATED_SDF_DIR = os.path.join(DATA_DIR, "ligand_sdf_structure_from_mmCIF_separated")
    INCHI_DIR = os.path.join(DATA_DIR, "ligand_sdf_structure_from_mmCIF_separated_InChI")

MERGED_LIGANDS_SDF = os.path.join(INCHI_DIR, "merged_ligands.sdf")
ALL_INCHIS_DICT = os.path.join(INCHI_DIR, "all_inchis_dict.txt")
TIMER_DIR = os.path.join(BASE_DIR, "timer_mmCIF")
EXTRACT_ERROR_LOG = os.path.join(BASE_DIR, "extract_split_procedure_errors.log")

# Step 1.1c — chiral classification
CHIRAL_RESULTS_DIR = os.path.join(BASE_DIR, "chiral_classification_results")
CHIRAL_SDF_DIR = os.path.join(CHIRAL_RESULTS_DIR, "sdf")
DRUG_LIKENESS_DIR = os.path.join(CHIRAL_SDF_DIR, "Drug_likeness_evaluation")

# Step 1.1c — one connectivity group for every one-chiral-flip member.
ONE_CHIRAL_FLIP_PAIRS_TXT = os.path.join(CHIRAL_RESULTS_DIR, "one_chiral_flip_pairs.txt")
ONE_CHIRAL_FLIP_PAIR_STRUCTURE_SDF = os.path.join(
    CHIRAL_SDF_DIR, "one_chiral_flip_pair_structure.sdf"
)
ONE_CHIRAL_FLIP_PAIR_REPRESENTATIVE_SDF = os.path.join(
    CHIRAL_SDF_DIR, "one_chiral_flip_pair_representative.sdf"
)

# Step 1.2–1.3 — drug-like one-chiral-flip set. Constant names stay so Alignment can import them.
FILTERED_ENANTIOMER_STRUCTURE_SDF = os.path.join(
    DRUG_LIKENESS_DIR, "filtered_one_chiral_flip_structure.sdf"
)
FILTERED_ENANTIOMER_REPRESENTATIVE_SDF = os.path.join(
    DRUG_LIKENESS_DIR, "filtered_one_chiral_flip_representative.sdf"
)
FILTERED_ENANTIOMERS_TXT = os.path.join(CHIRAL_RESULTS_DIR, "filtered_one_chiral_flip.txt")
FILTERED_ENANTIOMER_WITH_UNIPROT_TXT = os.path.join(
    CHIRAL_RESULTS_DIR, "filtered_one_chiral_flip_with_uniprot.txt"
)

# Step 1.3c — one group per UniProt id and InChI before /t.
ALIGNMENT_DIR_DATA = os.path.join(BASE_DIR, "Alignment")
UNIPROT_GROUPING_DIR = os.path.join(CHIRAL_RESULTS_DIR, "Uniprot_grouping")
ONE_CHIRAL_FLIP_GROUPS_DIR = os.path.join(UNIPROT_GROUPING_DIR, "one_chiral_flip_groups")
ONE_CHIRAL_FLIP_M_PAIRS_DIR = ONE_CHIRAL_FLIP_GROUPS_DIR
# No longer written. Kept so older imports still resolve.
ONE_CHIRAL_FLIP_UNPAIRED_DIR = os.path.join(UNIPROT_GROUPING_DIR, "one_chiral_flip_unpaired")
ONE_CHIRAL_FLIP_GROUP_MANIFEST = os.path.join(UNIPROT_GROUPING_DIR, "group_manifest.tsv")
ONE_CHIRAL_FLIP_GROUPING_SUMMARY = os.path.join(UNIPROT_GROUPING_DIR, "grouping_summary.txt")
ONE_CHIRAL_FLIP_PDB_IDS = os.path.join(
    UNIPROT_GROUPING_DIR, "grouped_one_chiral_flip_pdb_ids.txt"
)
# Step 1.3b — ligand ids for structures that were written into a group.
DB_IDS_WITH_M_LAYER = os.path.join(
    UNIPROT_GROUPING_DIR, "grouped_one_chiral_flip_ligand_ids.txt"
)
ONE_CHIRAL_FLIP_PARSED_CHAIN_DIR = os.path.join(
    ALIGNMENT_DIR_DATA, "one_chiral_flip_parsed_chain"
)
ONE_CHIRAL_FLIP_M_PARSED_CHAIN_DIR = ONE_CHIRAL_FLIP_PARSED_CHAIN_DIR

# Step 1.4 — protein preparation
MAE_OUTPUT_DIR = os.path.join(BASE_DIR, "Enantiomer_pdbstructure_maeformat")
PREPWIZARD_OUTPUT_DIR = os.path.join(
    BASE_DIR, "Enantiomer_protein_preperation", "Enantiomer_prepwizard_results"
)
PREPWIZARD_TIMEOUT_LOG = os.path.join(BASE_DIR, "prepwizard_timeout_pdbids.txt")
PREPWIZARD_FAILED_LOG = os.path.join(BASE_DIR, "prepwizard_failed_pdbids.txt")

_raw_mmcif = os.environ.get("MMCIF_SOURCE")
_raw_rename = os.environ.get("MMCIF_RENAME")
MMCIF_SOURCE_DIR = _abs(_raw_mmcif) if _raw_mmcif else os.path.join(DATA_DIR, "mmCIF")
PDB_MMCIF_RENAME_DIR = (
    _abs(_raw_rename) if _raw_rename else os.path.join(DATA_DIR, "mmCIF_rename")
)


def ensure_parent_dir(path):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
