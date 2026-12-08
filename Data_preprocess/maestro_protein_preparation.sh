#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
# shellcheck source=data_root.sh
source "${PROJECT_ROOT}/Data_preprocess/data_root.sh"
DATA_DIR="$(select_pipeline_data_dir)"
WORK_DIR="${DATA_DIR}"

if [[ "${PIPELINE_TEST:-}" == "1" ]]; then
    CIF_DIR="${MMCIF_RENAME:-${WORK_DIR}/mmcif_rename}"
else
    CIF_DIR="${MMCIF_RENAME:-${DATA_DIR}/mmCIF_rename}"
fi
PDB_ID_LIST="${WORK_DIR}/chiral_classification_results/Uniprot_grouping/grouped_one_chiral_flip_pdb_ids.txt"
PREPWIZARD_TIMEOUT_LOG="${WORK_DIR}/prepwizard_timeout_pdbids.txt"
PREPWIZARD_FAILED_LOG="${WORK_DIR}/prepwizard_failed_pdbids.txt"

MAE_OUTPUT_DIR="${WORK_DIR}/Enantiomer_pdbstructure_maeformat"
PREPWIZARD_OUTPUT_DIR="${WORK_DIR}/Enantiomer_protein_preperation/Enantiomer_prepwizard_results"

# All required directories must exist
mkdir -p "$MAE_OUTPUT_DIR" "$PREPWIZARD_OUTPUT_DIR"
cd "$WORK_DIR"
echo "Schrödinger launch directory: $(pwd)"
echo "CIF directory: $CIF_DIR"

if [[ ! -f "$PDB_ID_LIST" ]]; then
    echo "Error: PDB id list not found: $PDB_ID_LIST" >&2
    echo "Run Data_preprocess/group_one_chiral_flip.py first." >&2
    exit 1
fi

find_cif() {
    local pdb_id="$1"
    local candidate base
    if [[ -f "${CIF_DIR}/${pdb_id}.cif" ]]; then
        printf '%s\n' "${CIF_DIR}/${pdb_id}.cif"
        return 0
    fi
    local nullglob_was=0
    if shopt -q nullglob; then
        nullglob_was=1
    fi
    shopt -s nullglob
    for candidate in "${CIF_DIR}"/*.cif "${CIF_DIR}"/*.CIF; do
        base="$(basename "$candidate")"
        base="${base%.*}"
        if [[ "${base,,}" == "$pdb_id" ]]; then
            if [[ "$nullglob_was" -eq 0 ]]; then
                shopt -u nullglob
            fi
            printf '%s\n' "$candidate"
            return 0
        fi
    done
    if [[ "$nullglob_was" -eq 0 ]]; then
        shopt -u nullglob
    fi
    return 1
}

# PDB ids already grouped by group_one_chiral_flip.py. Names are lowercase.
mapfile -t unique_pdb_id_list < <(awk 'NF {print tolower($1)}' "$PDB_ID_LIST" | sort -u)
echo "The number of unique PDB IDs is: ${#unique_pdb_id_list[@]}"

# Only convert .cif to .mae if .mae doesn't already exist, for each PDB ID
for pdb_id in "${unique_pdb_id_list[@]}"; do
    cif_file="$(find_cif "$pdb_id" || true)"
    mae_file="${MAE_OUTPUT_DIR}/${pdb_id}.mae"
    if [[ ! -f "$mae_file" ]]; then
        if [[ -f "$cif_file" ]]; then
            echo "Converting $cif_file to $mae_file ..."
            "$SCHRODINGER/utilities/structconvert" "$cif_file" "$mae_file"
            if [[ $? -ne 0 ]]; then
                echo "Conversion failed for $cif_file"
            else
                echo "Successfully converted $cif_file to $mae_file"
            fi
        else
            echo "CIF file not found for PDB ID $pdb_id at $cif_file"
        fi
    else
        echo "Mae file already exists for PDB ID $pdb_id at $mae_file. Skipping conversion."
    fi
done

# PrepWizard requires output paths and input files as absolute paths.
for pdb_id in "${unique_pdb_id_list[@]}"; do
    mae_file="${MAE_OUTPUT_DIR}/${pdb_id}.mae"
    prepped_mae_file="${PREPWIZARD_OUTPUT_DIR}/${pdb_id}_prepped.mae"
    if [[ -f "$prepped_mae_file" ]]; then
        echo "Prepped MAE already exists for $pdb_id. Skipping."
        continue
    fi
    if [[ ! -f "$mae_file" ]]; then
        echo "MAE file not found for PDB ID $pdb_id at $mae_file"
        continue
    fi
    echo "Running PrepWizard for $pdb_id ..."
    timeout 1200 "$SCHRODINGER/utilities/prepwizard" \
        -WAIT \
        -JOBNAME "prep_${pdb_id}_$$" \
        "$mae_file" "$prepped_mae_file"
    exit_status=$?
    if [[ $exit_status -eq 124 ]]; then
        echo "PrepWizard timed out for $pdb_id (over 20 min)."
        echo "$pdb_id" >> "$PREPWIZARD_TIMEOUT_LOG"
        continue
    fi
    if [[ $exit_status -ne 0 ]]; then
        echo "PrepWizard failed for $pdb_id (exit code $exit_status)."
        echo "$pdb_id" >> "$PREPWIZARD_FAILED_LOG"
        continue
    fi
    if [[ ! -s "$prepped_mae_file" ]]; then
        echo "PrepWizard produced empty output for $pdb_id."
        echo "$pdb_id" >> "$PREPWIZARD_FAILED_LOG"
        continue
    fi
    echo "Successfully prepared $pdb_id"
done

# Collect Schrödinger PrepWizard job logs (prep_*.log) from the launch directory
PREPWIZARD_LOG_DIR="${WORK_DIR}/Enantiomer_protein_preperation/log"
mkdir -p "$PREPWIZARD_LOG_DIR"
moved_logs=0
shopt -s nullglob
for log_file in "${WORK_DIR}"/prep_*.log; do
    mv -v "$log_file" "$PREPWIZARD_LOG_DIR/"
    moved_logs=$((moved_logs + 1))
done
shopt -u nullglob

if [[ "$moved_logs" -gt 0 ]]; then
    echo "Moved $moved_logs prep_*.log file(s) to $PREPWIZARD_LOG_DIR"
else
    echo "No prep_*.log files found in $WORK_DIR"
fi
