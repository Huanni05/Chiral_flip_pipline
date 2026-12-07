#!/usr/bin/env python3
"""
Alignment steps 2.1 and 2.2:

  2.1  Convert PrepWizard MAE files to PDB for the grouped one-chiral-flip PDB ids
  2.2  Extract protein chains for enantiomer and epimer groups

Grouping is done earlier by Data_preprocess/group_one_chiral_flip.py.
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import subprocess
import sys
from collections import defaultdict
from typing import List, Optional, Set, Tuple

from Bio.PDB import PDBIO, PDBParser

import paths


def load_group_csvs(directory: str) -> List[dict]:
    if not os.path.isdir(directory):
        return []
    members = []
    for path in sorted(glob.glob(os.path.join(directory, "*.csv"))):
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                members.append(row)
    return members


def find_prep_mae(pdb_id: str) -> Optional[str]:
    mae_path = os.path.join(paths.PREPWIZARD_OUTPUT_DIR, f"{pdb_id}_prepped.mae")
    if os.path.isfile(mae_path):
        return mae_path
    return None


def find_prep_pdb(pdb_id: str) -> Optional[str]:
    matches = sorted(glob.glob(os.path.join(paths.PREP_PDB_DIR, f"{pdb_id}_prepped*.pdb")))
    return matches[0] if matches else None


def convert_mae_to_pdb(pdb_ids: Set[str], schrodinger: Optional[str]) -> Tuple[int, int, int]:
    """Convert PrepWizard MAE to PDB for chain parsing. Returns converted, skipped, failed."""
    if not schrodinger:
        schrodinger = os.environ.get("SCHRODINGER")
    if not schrodinger:
        print("Warning: SCHRODINGER not set; skipping MAE to PDB conversion.")
        return 0, 0, len(pdb_ids)

    structconvert = os.path.join(schrodinger, "utilities", "structconvert")
    if not os.path.isfile(structconvert):
        print(f"Warning: structconvert not found at {structconvert}")
        return 0, 0, len(pdb_ids)

    paths.ensure_dir(paths.PREP_PDB_DIR)
    converted = skipped = failed = 0

    for pdb_id in sorted(pdb_ids):
        pdb_out = os.path.join(paths.PREP_PDB_DIR, f"{pdb_id}_prepped.pdb")
        if os.path.isfile(pdb_out) and os.path.getsize(pdb_out) > 0:
            skipped += 1
            continue
        mae_in = find_prep_mae(pdb_id)
        if not mae_in:
            print(f"Warning: MAE not found for {pdb_id}")
            failed += 1
            continue
        print(f"Converting {mae_in} -> {pdb_out}")
        result = subprocess.run(
            [structconvert, mae_in, pdb_out],
            capture_output=True,
            text=True,
        )
        if result.returncode != 0 or not os.path.isfile(pdb_out):
            print(f"Failed to convert {pdb_id}: {result.stderr.strip()}")
            failed += 1
        else:
            converted += 1

    print(f"MAE->PDB: converted={converted}, skipped={skipped}, failed={failed}")
    return converted, skipped, failed


def parse_chains(members: List[dict], output_dir: str, list_path: str) -> Set[Tuple]:
    """Extract chains from prepped PDB files. Returns written (uniprot, hash, pdb, chain, group)."""
    paths.ensure_dir(output_dir)
    parser = PDBParser(QUIET=True)
    io = PDBIO()

    pdb_requests = defaultdict(set)
    for member in members:
        pdb_requests[member["pdb_id"]].add(
            (
                member["uniprot_id"],
                member["pdb_id"],
                member["inchi_hash"],
                member["chain_id"],
                member["group_id"],
            )
        )

    list_entries: set[tuple[str, str, str, str, str]] = set()
    missing_chain = 0
    missing_pdb = 0

    for pdb_id, requests in sorted(pdb_requests.items()):
        pdb_path = find_prep_pdb(pdb_id)
        if not pdb_path:
            print(f"Warning: prepped PDB not found for {pdb_id}")
            missing_pdb += len(requests)
            continue
        try:
            structure = parser.get_structure(pdb_id, pdb_path)
            model = next(structure.get_models())
        except Exception as exc:
            print(f"Failed to parse {pdb_path}: {exc}")
            missing_pdb += len(requests)
            continue

        for uniprot_id, pdb_id_val, inchi_hash, chain_id, group_id in requests:
            out_name = f"{group_id}_{inchi_hash}_{pdb_id_val}_chain_{chain_id}.pdb"
            out_path = os.path.join(output_dir, out_name)
            if not model.has_id(chain_id):
                print(f"Chain {chain_id} not found in {pdb_path}")
                missing_chain += 1
                continue
            if not os.path.isfile(out_path):
                chain = model[chain_id]
                io.set_structure(chain)
                io.save(out_path)
            list_entries.add((uniprot_id, inchi_hash, pdb_id_val, chain_id, group_id))

    with open(list_path, "w") as handle:
        for uniprot_id, inchi_hash, pdb_id, chain_id, group_id in sorted(list_entries):
            handle.write(f"{uniprot_id}\t{inchi_hash}\t{pdb_id}\t{chain_id}\t{group_id}\n")

    print(f"Parsed chain PDBs in {output_dir}: {len(list_entries)}")
    print(f"Missing PDB: {missing_pdb}, missing chain: {missing_chain}")
    print(f"Wrote {list_path}")
    return list_entries


def run(skip_mae_convert: bool = False) -> None:
    members = load_group_csvs(paths.PAIRED_ENANTIOMERS_DIR)
    if not members:
        print("No enantiomer or epimer groups; nothing to convert or parse.")
        return

    pdb_ids = {member["pdb_id"] for member in members}

    if not skip_mae_convert:
        print("=== Step 2.1: Convert PrepWizard MAE to PDB ===")
        convert_mae_to_pdb(pdb_ids, os.environ.get("SCHRODINGER"))
    else:
        print("Skipped MAE to PDB (--skip-mae-convert)")

    print("\n=== Step 2.2: Parse chains from prepped PDB ===")
    parse_chains(members, paths.PARSED_CHAIN_DIR, paths.LIST_WITH_UNIPROT_ID)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Alignment steps 2.1-2.2: convert grouped MAE files to PDB and parse chains"
    )
    parser.add_argument(
        "--skip-mae-convert",
        action="store_true",
        help="Skip Schrödinger MAE to PDB conversion (PDB must already exist)",
    )
    args = parser.parse_args()
    run(skip_mae_convert=args.skip_mae_convert)


if __name__ == "__main__":
    main()
