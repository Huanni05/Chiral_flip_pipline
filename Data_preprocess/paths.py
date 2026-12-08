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
# One summary for every Data Preprocess step.
PREPROCESS_SUMMARY = os.path.join(CHIRAL_RESULTS_DIR, "summary.txt")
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

# Step 1.2–1.3 — drug-like one-chiral-flip set.
FILTERED_ONE_CHIRAL_FLIP_STRUCTURE_SDF = os.path.join(
    DRUG_LIKENESS_DIR, "filtered_one_chiral_flip_structure.sdf"
)
FILTERED_ONE_CHIRAL_FLIP_REPRESENTATIVE_SDF = os.path.join(
    DRUG_LIKENESS_DIR, "filtered_one_chiral_flip_representative.sdf"
)
FILTERED_ONE_CHIRAL_FLIP_TXT = os.path.join(CHIRAL_RESULTS_DIR, "filtered_one_chiral_flip.txt")
FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT = os.path.join(
    CHIRAL_RESULTS_DIR, "filtered_one_chiral_flip_with_uniprot.txt"
)

# Step 1.3c — one group per UniProt id and InChI before /t.
ALIGNMENT_DIR_DATA = os.path.join(BASE_DIR, "Alignment")
UNIPROT_GROUPING_DIR = os.path.join(CHIRAL_RESULTS_DIR, "Uniprot_grouping")
ONE_CHIRAL_FLIP_GROUPS_DIR = os.path.join(UNIPROT_GROUPING_DIR, "one_chiral_flip_groups")
# No longer written. Kept so older imports still resolve.
ONE_CHIRAL_FLIP_UNPAIRED_DIR = os.path.join(UNIPROT_GROUPING_DIR, "one_chiral_flip_unpaired")
ONE_CHIRAL_FLIP_GROUP_MANIFEST = os.path.join(UNIPROT_GROUPING_DIR, "group_manifest.tsv")
# Grouping counts are a section of the shared preprocess summary.
ONE_CHIRAL_FLIP_GROUPING_SUMMARY = PREPROCESS_SUMMARY
GROUPED_ONE_CHIRAL_FLIP_PDB_IDS = os.path.join(
    UNIPROT_GROUPING_DIR, "grouped_one_chiral_flip_pdb_ids.txt"
)
GROUPED_ONE_CHIRAL_FLIP_LIGAND_IDS = os.path.join(
    UNIPROT_GROUPING_DIR, "grouped_one_chiral_flip_ligand_ids.txt"
)
ONE_CHIRAL_FLIP_PARSED_CHAIN_DIR = os.path.join(
    ALIGNMENT_DIR_DATA, "one_chiral_flip_parsed_chain"
)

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


_SUMMARY_ORDER = (
    "=== InChI conversion summary ===",
    "=== Chiral Compound Classification Summary ===",
    "=== One-chiral-flip drug-likeness filter, Uniprot ID mapping ===",
    "=== One-chiral-flip grouping summary ===",
)


def _summary_sections(text):
    sections = []
    header = None
    body = []
    for line in text.splitlines():
        if line.startswith("=== ") and line.endswith(" ==="):
            if header is not None:
                sections.append((header, body))
            header = line
            body = [line]
        elif header is not None:
            body.append(line)
    if header is not None:
        sections.append((header, body))
    return sections


def write_summary_section(lines):
    """Replace one section of the Data Preprocess summary and keep the others."""
    header = lines[0]
    ensure_parent_dir(PREPROCESS_SUMMARY)
    existing = ""
    if os.path.isfile(PREPROCESS_SUMMARY):
        with open(PREPROCESS_SUMMARY, "r") as handle:
            existing = handle.read()
    stored = {name: body for name, body in _summary_sections(existing)}
    stored[header] = list(lines)
    bodies = [stored[name] for name in _SUMMARY_ORDER if name in stored]
    if header not in _SUMMARY_ORDER:
        bodies.append(stored[header])
    bodies.extend(
        body
        for name, body in _summary_sections(existing)
        if name not in _SUMMARY_ORDER and name != header
    )
    chunks = ["\n".join(body).strip("\n") for body in bodies]
    with open(PREPROCESS_SUMMARY, "w") as handle:
        handle.write("\n\n".join(chunks) + "\n")
    return PREPROCESS_SUMMARY
