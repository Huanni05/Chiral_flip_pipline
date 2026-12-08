#!/usr/bin/env python3
"""Look up EDIAm for each paired-enantiomer user id.

Reads the group CSVs used to build ``s_user_ID``, matches ligand, chain, and
residue in ``{pdb}structurescores.csv``, and writes
``Data/EDIA_analysis/user_id_ediam.csv``. The Maestro property script reads
that table; it does not open the score files itself.

Run from the project root:

    python3 EDIA_analysis/lookup_edia_scores.py
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

_EDIA_DIR = Path(__file__).resolve().parent
_MAESTRO_DIR = _EDIA_DIR.parent / "Maestro_property"
if str(_MAESTRO_DIR) not in sys.path:
    sys.path.insert(0, str(_MAESTRO_DIR))

import paths
from editing_meastro_property_new import load_user_ids_by_group

_NO_SCORE_FILE = "no_EDIA_result_for_this_PDB_structure"
_NO_MATCHING_LIGAND = "no matching ligand"
_TAG_SUFFIX = re.compile(r"^(?:m\d+|S\d+E\d+(?:;S\d+E\d+)*)$")
_COLUMNS = (
    "user_id",
    "pdb_id",
    "ligand_id",
    "chain_id",
    "residue_number",
    "EDIAm",
)


def ligand_fields_from_user_id(user_id: str) -> tuple[str, str, str, str] | None:
    """Return ``(pdb_id, ligand_id, chain_id, residue_number)``.

    A user id is ``{uniprot}_{pdb}_{ligand}_{chain}_{residue}`` with an
    optional trailing tag (``m0``, ``m1``, or ``S1E1``). The UniProt prefix
    may contain commas. The last four ``_`` fields after the tag are PDB,
    ligand, chain, and residue.
    """
    parts = user_id.split("_")
    if parts and _TAG_SUFFIX.match(parts[-1]):
        parts = parts[:-1]
    if len(parts) < 4:
        return None
    residue_number = parts[-1]
    chain_id = parts[-2]
    ligand_id = parts[-3]
    pdb_id = parts[-4].lower()
    if not all((pdb_id, ligand_id, chain_id, residue_number)):
        return None
    return pdb_id, ligand_id, chain_id, residue_number


class EdiaScoreIndex:
    """Cache ``{pdb}structurescores.csv`` rows keyed by ligand, chain, and residue."""

    def __init__(self, scores_dir: Path) -> None:
        self.scores_dir = scores_dir
        self._cache: dict[str, dict[tuple[str, str, str], str] | None] = {}

    def value_for(
        self,
        pdb_id: str,
        ligand_id: str,
        chain_id: str,
        residue_number: str,
    ) -> str:
        table = self._load(pdb_id.lower())
        if table is None:
            return _NO_SCORE_FILE
        key = (str(ligand_id), str(chain_id), str(residue_number))
        return table.get(key, _NO_MATCHING_LIGAND)

    def _load(self, pdb_id: str) -> dict[tuple[str, str, str], str] | None:
        if pdb_id in self._cache:
            return self._cache[pdb_id]
        path = self.scores_dir / f"{pdb_id}structurescores.csv"
        if not path.is_file():
            self._cache[pdb_id] = None
            return None
        table: dict[tuple[str, str, str], str] = {}
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                key = (
                    (row.get("Name") or "").strip(),
                    (row.get("Chain") or "").strip(),
                    (row.get("ID") or "").strip(),
                )
                if key not in table:
                    table[key] = (row.get("EDIAm") or "").strip()
        self._cache[pdb_id] = table
        return table


def distinct_user_ids(ids_by_group: dict) -> list[str]:
    seen: set[str] = set()
    ordered: list[str] = []
    for user_ids in ids_by_group.values():
        for user_id in user_ids:
            if user_id not in seen:
                seen.add(user_id)
                ordered.append(user_id)
    return ordered


def lookup_rows(user_ids: list[str], index: EdiaScoreIndex) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for user_id in user_ids:
        fields = ligand_fields_from_user_id(user_id)
        if fields is None:
            rows.append(
                {
                    "user_id": user_id,
                    "pdb_id": "",
                    "ligand_id": "",
                    "chain_id": "",
                    "residue_number": "",
                    "EDIAm": _NO_MATCHING_LIGAND,
                }
            )
            continue
        pdb_id, ligand_id, chain_id, residue_number = fields
        rows.append(
            {
                "user_id": user_id,
                "pdb_id": pdb_id,
                "ligand_id": ligand_id,
                "chain_id": chain_id,
                "residue_number": residue_number,
                "EDIAm": index.value_for(pdb_id, ligand_id, chain_id, residue_number),
            }
        )
    return rows


def write_lookup(rows: list[dict[str, str]], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def run(
    *,
    paired_enantiomers_dir: Path,
    structure_scores: Path,
    output: Path,
) -> None:
    ids_by_group = load_user_ids_by_group(paired_enantiomers_dir)
    user_ids = distinct_user_ids(ids_by_group)
    index = EdiaScoreIndex(structure_scores)
    rows = lookup_rows(user_ids, index)
    write_lookup(rows, output)

    n_score = sum(
        1
        for row in rows
        if row["EDIAm"] not in (_NO_SCORE_FILE, _NO_MATCHING_LIGAND)
    )
    n_missing_file = sum(1 for row in rows if row["EDIAm"] == _NO_SCORE_FILE)
    n_missing_ligand = sum(1 for row in rows if row["EDIAm"] == _NO_MATCHING_LIGAND)
    print(f"Wrote {len(rows)} user id(s) to {output}")
    print(f"  scored: {n_score}")
    print(f"  no score file: {n_missing_file}")
    print(f"  no matching ligand: {n_missing_ligand}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Match paired-enantiomer user ids to EDIAm in structure-score CSVs "
            "and write user_id_ediam.csv."
        )
    )
    parser.add_argument(
        "--paired-enantiomers-dir",
        type=Path,
        default=Path(paths.PAIRED_ENANTIOMERS_DIR),
        help="Directory of paired-enantiomer group CSVs.",
    )
    parser.add_argument(
        "--structure-scores",
        type=Path,
        default=Path(paths.EDIA_STRUCTURE_SCORES_DIR),
        help="Directory of {pdb}structurescores.csv files.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(paths.EDIA_USER_ID_TABLE),
        help="CSV written for the Maestro property script.",
    )
    args = parser.parse_args()
    run(
        paired_enantiomers_dir=args.paired_enantiomers_dir,
        structure_scores=args.structure_scores,
        output=args.output,
    )


if __name__ == "__main__":
    main()
