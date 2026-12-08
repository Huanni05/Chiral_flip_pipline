"""Path configuration for the Alignment stage."""

import importlib.util
import os

ALIGNMENT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(ALIGNMENT_DIR)

_preprocess_paths_file = os.path.join(PROJECT_ROOT, "Data_preprocess", "paths.py")
_spec = importlib.util.spec_from_file_location("preprocess_paths", _preprocess_paths_file)
preprocess_paths = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(preprocess_paths)

BASE_DIR = preprocess_paths.BASE_DIR
IS_TEST = preprocess_paths.IS_TEST

ALIGNMENT_DIR_DATA = preprocess_paths.ALIGNMENT_DIR_DATA

FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT = preprocess_paths.FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT
PREPWIZARD_OUTPUT_DIR = preprocess_paths.PREPWIZARD_OUTPUT_DIR
GROUPED_ONE_CHIRAL_FLIP_PDB_IDS = preprocess_paths.GROUPED_ONE_CHIRAL_FLIP_PDB_IDS

# One CSV per UniProt id and InChI before /t. tag and stereo_label are on each row.
PAIRED_ENANTIOMERS_DIR = preprocess_paths.ONE_CHIRAL_FLIP_GROUPS_DIR
SINGLE_ENANTIOMERS_DIR = preprocess_paths.ONE_CHIRAL_FLIP_UNPAIRED_DIR
GROUPING_SUMMARY = preprocess_paths.ONE_CHIRAL_FLIP_GROUPING_SUMMARY
GROUP_MANIFEST = preprocess_paths.ONE_CHIRAL_FLIP_GROUP_MANIFEST
PREP_PDB_DIR = os.path.join(ALIGNMENT_DIR_DATA, "one_chiral_flip_prep_pdbformat")
PARSED_CHAIN_DIR = preprocess_paths.ONE_CHIRAL_FLIP_PARSED_CHAIN_DIR
LIST_WITH_UNIPROT_ID = os.path.join(PARSED_CHAIN_DIR, "list_with_uniprot_id.txt")

ALIGNED_STRUCTURES_DIR = os.path.join(ALIGNMENT_DIR_DATA, "one_chiral_flip_aligned_structures")
LIGAND_EXTRACT_DIR = os.path.join(ALIGNMENT_DIR_DATA, "one_chiral_flip_aligned_ligandextract")
LIGAND_EXTRACT_LOG = os.path.join(ALIGNMENT_DIR_DATA, "ligand_extractor_prep_errors.log")

GROUPED_ONE_CHIRAL_FLIP_LIGAND_IDS = preprocess_paths.GROUPED_ONE_CHIRAL_FLIP_LIGAND_IDS


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)
