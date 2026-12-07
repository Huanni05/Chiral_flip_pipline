#!/bin/bash
# Score unique X-ray PDB codes with the local EDIAscorer.
#
# PDB codes are read from filenames in Data/Alignment/one_chiral_flip_prep_pdbformat.
# The deposited model is the official mmCIF from RCSB. A 2Fo-Fc CCP4 map is
# built with gemmi, then EDIAscorer writes structure scores, atom scores, and
# an annotated mmCIF under Data/EDIA_analysis.
#
# Usage:
#   bash edia_scorer.sh
#   bash edia_scorer.sh --pdb 7jwn
#   bash edia_scorer.sh --jobs 4

if [ -z "${BASH_VERSION:-}" ]; then
    exec /bin/bash "$0" "$@"
fi

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="$(cd "${SCRIPT_DIR}/../Data" && pwd)"
PREP_PDB_DIR="${DATA_DIR}/Alignment/one_chiral_flip_prep_pdbformat"
EDIA_DIR="${DATA_DIR}/EDIA_analysis"
OUTPUT_DIR="${EDIA_DIR}/edia_outputs"
STRUCT_DIR="${OUTPUT_DIR}/structure_scores"
ATOM_DIR="${OUTPUT_DIR}/atom_scores"
CIF_DIR="${OUTPUT_DIR}/cif_files"
CACHE_DIR="${EDIA_DIR}/cache"
ID_LIST="${EDIA_DIR}/pdb_id_edia_list.txt"
ERROR_LOG="${EDIA_DIR}/edia_error_log.txt"
SKIP_LOG="${EDIA_DIR}/edia_skipped_non_xray.txt"

TOOL_DIR="${SCRIPT_DIR}/EDIAscorer_1.4.0"
EDIA_BIN="${TOOL_DIR}/EDIAscorer"

ORIG_LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"
export LD_LIBRARY_PATH="${TOOL_DIR}/lib${ORIG_LD_LIBRARY_PATH:+:${ORIG_LD_LIBRARY_PATH}}"
export QT_QPA_PLATFORM="${QT_QPA_PLATFORM:-offscreen}"

JOBS=1
ONLY_PDB=""

usage() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]

Score each unique X-ray PDB code named in
  ${PREP_PDB_DIR}
with ${EDIA_BIN}.

For every code, the script downloads the official mmCIF and the 2Fo-Fc
structure-factor CIF from RCSB, builds a CCP4 map with gemmi, and runs
EDIAscorer. EM and NMR entries are skipped. A code that already has
structure_scores/{pdb}structurescores.csv is skipped.

Outputs (under ${EDIA_DIR}):
  pdb_id_edia_list.txt
  edia_skipped_non_xray.txt
  edia_error_log.txt
  edia_outputs/structure_scores/{pdb}structurescores.csv
  edia_outputs/atom_scores/{pdb}atomscores.csv
  edia_outputs/cif_files/{pdb}EDIA.cif
  cache/{pdb}/          official mmCIF and structure-factor CIF

Options:
  -pdb, --pdb ID        Score one PDB code and exit
  -jobs, --jobs N       Run up to N structures at a time (default: 1)
  -h, --help            Show this help message

Requires gemmi (pip install gemmi, or the gemmi command on PATH) and an
activated EDIAscorer license.
EOF
}

log_error() {
    local msg="$1"
    printf '%s\n' "$msg" >&2
    mkdir -p "$EDIA_DIR"
    {
        flock 9
        printf '%s\n' "$msg" >> "$ERROR_LOG"
    } 9>>"${ERROR_LOG}.lock"
}

log_skip() {
    local pdb="$1"
    local method="$2"
    mkdir -p "$EDIA_DIR"
    {
        flock 9
        printf '%s\t%s\n' "$pdb" "$method" >> "$SKIP_LOG"
    } 9>>"${SKIP_LOG}.lock"
}

with_clean_library_path() {
    if [[ -n "$ORIG_LD_LIBRARY_PATH" ]]; then
        LD_LIBRARY_PATH="$ORIG_LD_LIBRARY_PATH" "$@"
    else
        env -u LD_LIBRARY_PATH "$@"
    fi
}

gemmi_available() {
    if command -v gemmi >/dev/null 2>&1; then
        return 0
    fi
    with_clean_library_path python3 -c 'import gemmi' >/dev/null 2>&1
}

require_tools() {
    if ! gemmi_available; then
        echo "Error: gemmi is not available." >&2
        echo "Install the Python package with: pip install gemmi" >&2
        echo "or install the gemmi command-line program and put it on PATH." >&2
        exit 1
    fi
    if ! command -v python3 >/dev/null 2>&1; then
        echo "Error: python3 is not on PATH." >&2
        exit 1
    fi
    if ! command -v curl >/dev/null 2>&1; then
        echo "Error: curl is not on PATH." >&2
        exit 1
    fi
    if ! command -v gzip >/dev/null 2>&1; then
        echo "Error: gzip is not on PATH." >&2
        exit 1
    fi
    if [[ ! -x "$EDIA_BIN" ]]; then
        echo "Error: EDIAscorer not found or not executable: $EDIA_BIN" >&2
        exit 1
    fi
    if [[ ! -d "$PREP_PDB_DIR" ]]; then
        echo "Error: prep PDB folder not found: $PREP_PDB_DIR" >&2
        exit 1
    fi
}

classify_method() {
    local method="$1"
    local upper
    upper=$(printf '%s' "$method" | tr '[:lower:]' '[:upper:]')
    if [[ -z "$upper" ]]; then
        printf 'unknown\n'
    elif [[ "$upper" == *X-RAY* ]]; then
        printf 'xray\n'
    else
        printf 'skip\n'
    fi
}

method_of_prep() {
    local pdb="$1"
    local f line
    local files=()
    shopt -s nullglob
    files=("$PREP_PDB_DIR/${pdb}_"*.pdb "$PREP_PDB_DIR/${pdb}_"*.PDB "$PREP_PDB_DIR/${pdb}.pdb" "$PREP_PDB_DIR/${pdb}.PDB")
    shopt -u nullglob
    for f in "${files[@]}"; do
        line=$(awk 'BEGIN{IGNORECASE=1} /^EXPDTA/ {
            sub(/^EXPDTA[ \t]*/, "")
            sub(/[ \t]+$/, "")
            print
            exit
        } NR>80 { exit }' "$f")
        if [[ -n "$line" ]]; then
            printf '%s\n' "$line"
            return 0
        fi
    done
    return 1
}

resolution_of_prep() {
    local pdb="$1"
    local f line
    local files=()
    shopt -s nullglob
    files=("$PREP_PDB_DIR/${pdb}_"*.pdb "$PREP_PDB_DIR/${pdb}_"*.PDB "$PREP_PDB_DIR/${pdb}.pdb" "$PREP_PDB_DIR/${pdb}.PDB")
    shopt -u nullglob
    for f in "${files[@]}"; do
        line=$(awk 'BEGIN{IGNORECASE=1} /^REMARK[ \t]+2[ \t]+RESOLUTION/ {
            if (match($0, /[0-9]+([.][0-9]+)?/)) {
                print substr($0, RSTART, RLENGTH)
                exit
            }
        } NR>80 { exit }' "$f")
        if [[ -n "$line" ]]; then
            printf '%s\n' "$line"
            return 0
        fi
    done
    return 1
}

resolution_of_cif() {
    local cif="$1"
    awk '
        function clean(v) {
            gsub(/["'\'']/, "", v)
            gsub(/[()]/, "", v)
            return v
        }
        function emit(v) {
            v = clean(v)
            if (v ~ /^[0-9]+([.][0-9]+)?$/) {
                print v
                exit
            }
        }
        $1 == "_refine.ls_d_res_high" || $1 == "_reflns.d_resolution_high" {
            if (NF >= 2) {
                emit($2)
            } else if (getline v > 0) {
                emit(v)
            }
        }
    ' "$cif"
}

valid_resolution() {
    [[ "${1:-}" =~ ^[0-9]+([.][0-9]+)?$ ]]
}

download_file() {
    local url="$1"
    local dest="$2"
    local tmp="${dest}.partial"
    if [[ -s "$dest" ]]; then
        return 0
    fi
    rm -f "$tmp"
    if ! curl -fsSL --retry 5 --retry-delay 5 --connect-timeout 30 -o "$tmp" "$url"; then
        rm -f "$tmp"
        return 1
    fi
    if [[ ! -s "$tmp" ]]; then
        rm -f "$tmp"
        return 1
    fi
    mv -f "$tmp" "$dest"
}

tail_log() {
    local path="$1"
    if [[ -s "$path" ]]; then
        tail -n 15 "$path" | tr '\n' ' '
    fi
}

# Match: gemmi sf2map --mapmask=MODEL --margin=15 SF_CIF MAP.ccp4
# Margin is wider than gemmi's 5 Å default so the map covers EDIAscorer's
# density check around atoms that sit outside the unit cell.
# The PyPI gemmi package has no CLI, so fall back to the same steps in Python.
# gemmi must not see EDIAscorer's bundled libstdc++.
sf2map() {
    local sf="$1"
    local model="$2"
    local dest="$3"
    if command -v gemmi >/dev/null 2>&1; then
        with_clean_library_path gemmi sf2map --mapmask="$model" --margin=15 "$sf" "$dest"
        return
    fi
    with_clean_library_path python3 - "$sf" "$model" "$dest" << 'PY'
import sys
import gemmi

sf_path, model_path, map_path = sys.argv[1:4]
blocks = gemmi.as_refln_blocks(gemmi.cif.read(sf_path))
if not blocks:
    sys.exit(f"No reflection data in {sf_path}")

def find_columns(block):
    labels = list(block.column_labels())
    by_lower = {label.lower(): label for label in labels}
    for f_name, phi_name in (
        ("pdbx_fwt", "pdbx_phwt"),
        ("fwt", "phwt"),
        ("2fofcwt", "ph2fofcwt"),
    ):
        if f_name in by_lower and phi_name in by_lower:
            return by_lower[f_name], by_lower[phi_name]
    return None

chosen = None
for block in blocks:
    columns = find_columns(block)
    if columns:
        chosen = (block, columns)
        break
if chosen is None:
    listed = " | ".join(", ".join(block.column_labels()) for block in blocks)
    sys.exit("2Fo-Fc columns not found. Columns: " + listed)

block, (f_col, phi_col) = chosen
grid = block.transform_f_phi_to_map(f_col, phi_col)
ccp4 = gemmi.Ccp4Map()
ccp4.grid = grid
ccp4.setup(float("nan"), gemmi.MapSetup.Full)
ccp4.update_ccp4_header(2)
structure = gemmi.read_structure(model_path)
structure.cell = ccp4.grid.unit_cell
ccp4.set_extent(structure.calculate_fractional_box(margin=15.0))
ccp4.write_ccp4_map(map_path)
PY
}

run_ediascorer() {
    local fmt="$1"
    local cif="$2"
    local ccp4="$3"
    local outdir="$4"
    local work="$5"
    local resolution="$6"
    local -a cmd
    rm -rf "$outdir"
    mkdir -p "$outdir"
    cmd=("$EDIA_BIN" -t "$cif" -d "$ccp4" --outputFileFormat "$fmt" -o "${outdir}/")
    if valid_resolution "$resolution"; then
        cmd+=(-u "$resolution")
    fi
    "${cmd[@]}" >"${work}/stdout.log" 2>"${work}/stderr.log"
}

score_one() {
    local pdb="${1,,}"
    local dest_struct="${STRUCT_DIR}/${pdb}structurescores.csv"
    local work="${CACHE_DIR}/${pdb}"
    local cif="${work}/${pdb}.cif"
    local sf_gz="${work}/${pdb}_validation_2fo-fc_map_coef.cif.gz"
    local sf_cif="${work}/${pdb}_validation_2fo-fc_map_coef.cif"
    local ccp4="${work}/${pdb}.ccp4"
    local outdir="${work}/out"
    local mid url method class resolution fmt
    local struct_src atom_src annotated

    if [[ ! "$pdb" =~ ^[0-9][a-z0-9]{3}$ ]]; then
        log_error "Error processing ${pdb}: not a 4-character PDB code"
        return 1
    fi
    mkdir -p "$STRUCT_DIR" "$ATOM_DIR" "$CIF_DIR" "$work"

    if [[ -s "$dest_struct" ]]; then
        echo "Skipping ${pdb}, results already exist."
        return 0
    fi

    method=""
    method=$(method_of_prep "$pdb" || true)
    class=$(classify_method "$method")
    if [[ "$class" == "skip" ]]; then
        echo "Skipping ${pdb} (${method})."
        if [[ -n "$ONLY_PDB" ]]; then
            log_skip "$pdb" "$method"
        fi
        return 0
    fi

    echo "Scoring ${pdb}"
    mid="${pdb:1:2}"
    url="https://files.rcsb.org/download/${pdb}.cif"
    if ! download_file "$url" "$cif"; then
        log_error "Error processing ${pdb}: failed to download ${url}"
        return 1
    fi

    url="https://files.rcsb.org/pub/pdb/validation_reports/${mid}/${pdb}/${pdb}_validation_2fo-fc_map_coef.cif.gz"
    if ! download_file "$url" "$sf_gz"; then
        log_error "Error processing ${pdb}: failed to download ${url}"
        return 1
    fi

    if [[ ! -s "$sf_cif" ]]; then
        if ! gzip -dc "$sf_gz" > "${sf_cif}.partial"; then
            rm -f "${sf_cif}.partial"
            log_error "Error processing ${pdb}: failed to decompress ${sf_gz}"
            return 1
        fi
        mv -f "${sf_cif}.partial" "$sf_cif"
    fi

    if [[ ! -s "$ccp4" ]]; then
        if ! sf2map "$sf_cif" "$cif" "$ccp4" >"${work}/gemmi.log" 2>&1; then
            rm -f "$ccp4"
            log_error "Error processing ${pdb}: gemmi sf2map failed. $(tail_log "${work}/gemmi.log")"
            return 1
        fi
    fi
    if [[ ! -s "$ccp4" ]]; then
        log_error "Error processing ${pdb}: gemmi sf2map did not write ${ccp4}"
        return 1
    fi

    resolution=""
    resolution=$(resolution_of_cif "$cif" || true)
    if ! valid_resolution "$resolution"; then
        resolution=$(resolution_of_prep "$pdb" || true)
    fi
    if ! valid_resolution "$resolution"; then
        resolution=""
    fi

    fmt="cif"
    run_ediascorer "$fmt" "$cif" "$ccp4" "$outdir" "$work" "$resolution" || true
    if [[ ! -s "${outdir}/${pdb}structurescores.csv" ]] && grep -Eiq 'outputFileFormat|invalid|unrecognised|unrecognized' "${work}/stderr.log"; then
        fmt="1"
        run_ediascorer "$fmt" "$cif" "$ccp4" "$outdir" "$work" "$resolution" || true
    fi

    struct_src="${outdir}/${pdb}structurescores.csv"
    atom_src="${outdir}/${pdb}atomscores.csv"
    annotated="${outdir}/${pdb}EDIA.cif"
    if [[ ! -s "$annotated" ]]; then
        annotated=$(find "$outdir" -maxdepth 1 -type f -iname '*EDIA.cif' -print -quit)
    fi
    if [[ ! -s "$struct_src" || ! -s "$atom_src" || ! -s "$annotated" ]] || [[ "$(wc -l < "$struct_src")" -lt 2 ]]; then
        log_error "Error processing ${pdb}: EDIAscorer finished without the expected CSV and annotated CIF outputs. $(tail_log "${work}/stderr.log")"
        return 1
    fi

    cp -f "$atom_src" "${ATOM_DIR}/${pdb}atomscores.csv"
    cp -f "$annotated" "${CIF_DIR}/${pdb}EDIA.cif"
    cp -f "$struct_src" "${dest_struct}.partial"
    mv -f "${dest_struct}.partial" "$dest_struct"
    rm -f "$ccp4"
    rm -rf "$outdir"
    echo "Finished ${pdb}"
    return 0
}

scan_prep_pdbs() {
    local scan="$1"
    local -a files=()
    shopt -s nullglob
    files=("$PREP_PDB_DIR"/*.pdb "$PREP_PDB_DIR"/*.PDB)
    shopt -u nullglob
    if [[ ${#files[@]} -eq 0 ]]; then
        echo "Error: no PDB files in ${PREP_PDB_DIR}" >&2
        exit 1
    fi
    awk '
        BEGIN { IGNORECASE = 1 }
        FNR == 1 {
            n = split(FILENAME, parts, "/")
            base = parts[n]
            sub(/\.pdb$/, "", base)
            split(base, bits, "_")
            id = tolower(bits[1])
            seen[id] = 1
            have = ((id in hdr) && hdr[id] != "")
        }
        have == 0 && /^EXPDTA/ {
            line = $0
            sub(/^EXPDTA[ \t]*/, "", line)
            sub(/[ \t]+$/, "", line)
            if (line != "") {
                hdr[id] = line
            }
            nextfile
        }
        FNR > 80 { nextfile }
        END {
            for (id in seen) {
                printf "%s\t%s\n", id, ((id in hdr) ? hdr[id] : "")
            }
        }
    ' "${files[@]}" | sort -t $'\t' -k1,1 > "$scan"
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -pdb|--pdb)
            if [[ $# -lt 2 ]]; then
                echo "Error: -pdb requires a PDB code." >&2
                exit 1
            fi
            ONLY_PDB="${2,,}"
            shift 2
            ;;
        -jobs|--jobs)
            if [[ $# -lt 2 ]]; then
                echo "Error: -jobs requires a number." >&2
                exit 1
            fi
            JOBS="$2"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

if [[ ! "$JOBS" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: --jobs must be a positive integer, got: ${JOBS}" >&2
    exit 1
fi

require_tools
mkdir -p "$STRUCT_DIR" "$ATOM_DIR" "$CIF_DIR" "$CACHE_DIR"

if [[ -n "$ONLY_PDB" ]]; then
    score_one "$ONLY_PDB"
    exit $?
fi

scan_file=$(mktemp)
trap 'rm -f "$scan_file"' EXIT
scan_prep_pdbs "$scan_file"

cut -f1 "$scan_file" > "$ID_LIST"
n_ids=$(wc -l < "$ID_LIST" | tr -d ' ')
echo "Wrote ${n_ids} unique PDB IDs to ${ID_LIST}"

skip_tmp=$(mktemp)
todo=()
n_skip=0
while IFS=$'\t' read -r pdb method; do
    [[ -n "$pdb" ]] || continue
    class=$(classify_method "$method")
    if [[ "$class" == "skip" ]]; then
        printf '%s\t%s\n' "$pdb" "$method" >> "$skip_tmp"
        n_skip=$((n_skip + 1))
        continue
    fi
    if [[ -s "${STRUCT_DIR}/${pdb}structurescores.csv" ]]; then
        echo "Skipping ${pdb}, results already exist."
        continue
    fi
    todo+=("$pdb")
done < "$scan_file"
mv -f "$skip_tmp" "$SKIP_LOG"

echo "Non-X-ray skipped: ${n_skip} (see ${SKIP_LOG})"
echo "To score: ${#todo[@]}"

if [[ ${#todo[@]} -eq 0 ]]; then
    echo "Nothing to score."
    exit 0
fi

failed=0
if [[ "$JOBS" -eq 1 ]]; then
    for pdb in "${todo[@]}"; do
        if ! score_one "$pdb"; then
            failed=$((failed + 1))
        fi
    done
else
    printf '%s\n' "${todo[@]}" | xargs -r -P "$JOBS" -n 1 "$0" --pdb
    for pdb in "${todo[@]}"; do
        if [[ ! -s "${STRUCT_DIR}/${pdb}structurescores.csv" ]]; then
            failed=$((failed + 1))
        fi
    done
fi

echo "Finished. Failed: ${failed}. Error log: ${ERROR_LOG}"
if [[ "$failed" -gt 0 ]]; then
    exit 1
fi
exit 0
