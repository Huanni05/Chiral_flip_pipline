#!/usr/bin/env python3
"""
Steps 1.2–1.3 of the Data Preprocess pipeline.

Drug-likeness is scored once per connectivity group, on the representative
structure. Passing groups are written to filtered_one_chiral_flip.txt.
UniProt IDs are mapped for that set.
"""

import argparse
import os
import time
from datetime import timedelta

from rdkit import Chem
from rdkit.Chem import SDWriter

import paths
from utils import filter_molecules, get_uniprotID


def parse_stereo_groups(txt_path):
    """Each group is the header lines and member lines from one block."""
    if not os.path.isfile(txt_path):
        print(f"Group file not found: {txt_path}")
        return []

    groups = []
    current = []
    with open(txt_path, "r") as handle:
        for line in handle:
            if not line.strip():
                if current:
                    groups.append(current)
                    current = []
                continue
            current.append(line.rstrip("\n"))
    if current:
        groups.append(current)
    return groups


def representative_name(group):
    for line in group:
        if line.startswith("Group representative:"):
            return line.split(":", 1)[1].strip()
    return ""


def member_fields(line):
    """identifier, InChI, and the tag. The tag is m0/m1 or S1E1; the label is column 4."""
    parts = line.split("\t")
    if len(parts) < 2 or not parts[1].startswith("InChI"):
        return None
    tag = parts[2].strip() if len(parts) > 2 else ""
    return parts[0].strip(), parts[1].strip(), tag


def load_named_mols(sdf_path):
    lookup = {}
    if not os.path.isfile(sdf_path):
        print(f"SDF file not found: {sdf_path}")
        return lookup
    for mol in Chem.SDMolSupplier(sdf_path, removeHs=False):
        if mol is None or not mol.HasProp("_Name"):
            continue
        name = mol.GetProp("_Name").strip()
        if name and name not in lookup:
            lookup[name] = mol
    return lookup


def _write_mols(mols, out_path):
    paths.ensure_parent_dir(out_path)
    if not mols:
        print(f"No molecules to write: {out_path}")
        return
    with SDWriter(out_path) as writer:
        for mol in mols:
            writer.write(mol)
    print(f"Wrote {len(mols)} molecules to {out_path}")


def passing_representative_names(groups, rep_lookup, passed_sdf):
    """Score each representative once. A missing structure does not pass."""
    rep_mols = []
    seen = set()
    for group in groups:
        name = representative_name(group)
        mol = rep_lookup.get(name)
        if mol is None or name in seen:
            continue
        seen.add(name)
        rep_mols.append(mol)

    passed, rejected_count = filter_molecules(rep_mols, passed_sdf)
    passed_names = {
        mol.GetProp("_Name").strip()
        for mol in passed
        if mol is not None and mol.HasProp("_Name")
    }
    missing_reps = sum(
        1 for group in groups if rep_lookup.get(representative_name(group)) is None
    )
    return passed_names, len(rep_mols), rejected_count, missing_reps


def copy_group_structures(groups, passed_names, structure_lookup, passed_sdf):
    """Copy every loaded member of a passing group."""
    passed_mols = []
    missing_members = 0
    for group in groups:
        if representative_name(group) not in passed_names:
            continue
        for line in group:
            fields = member_fields(line)
            if not fields:
                continue
            mol = structure_lookup.get(fields[0])
            if mol is None:
                missing_members += 1
                continue
            passed_mols.append(Chem.RemoveHs(mol))

    _write_mols(passed_mols, passed_sdf)
    if missing_members:
        print(f"Group members missing from the structure SDF: {missing_members}")
    return len(passed_mols), missing_members


def write_kept_groups(kept, output_txt):
    """Write each passing group unchanged, including the enantiomer or epimer label."""
    paths.ensure_parent_dir(output_txt)
    with open(output_txt, "w") as handle:
        for index, group in enumerate(kept):
            for line in group:
                handle.write(line + "\n")
            if index != len(kept) - 1:
                handle.write("\n")
    print(f"Wrote {len(kept)} one-chiral-flip groups to {output_txt}")
    return kept


def map_uniprot_ids(filtered_txt, output_txt):
    """Five columns: identifier, PDB ID, InChI, UniProt IDs, chain."""
    paths.ensure_parent_dir(output_txt)
    rows = []
    with open(filtered_txt, "r") as handle:
        for line in handle:
            fields = member_fields(line.rstrip("\n"))
            if fields:
                rows.append(fields)

    identifiers = {name for name, _inchi, _tag in rows}
    print(f"Querying UniProt IDs for {len(identifiers)} identifiers...")
    results = get_uniprotID(identifiers)

    unique_lines = set()
    count_without_uniprot = 0
    with open(output_txt, "w") as out_f:
        for identifier, inchi, _tag in rows:
            pdb_id = identifier.split("_")[0]
            record = results.get(identifier, {})
            uniprot_ids = record.get("uniprot_ids", [])
            chain_id = record.get("chain_id", [])
            uniprot_str = ",".join(uniprot_ids) if uniprot_ids else "NO_UNIPROT_INFO"
            chain_str = ",".join(chain_id) if chain_id else ""
            if uniprot_str == "NO_UNIPROT_INFO":
                count_without_uniprot += 1
            unique_line = f"{identifier}\t{pdb_id}\t{inchi}\t{uniprot_str}\t{chain_str}\n"
            if unique_line not in unique_lines:
                out_f.write(unique_line)
                unique_lines.add(unique_line)

    print(f"Wrote UniProt mapping to {output_txt}")
    print(f"Entries without UniProt info: {count_without_uniprot}")
    return len(identifiers), len(unique_lines), count_without_uniprot


def _pdb_id_from_uniprot_row(parts):
    return (parts[1].strip() or parts[0].split("_")[0]).lower()


def count_unique_pdbs_with_uniprot(uniprot_txt):
    """How many PDB ids have at least one real UniProt id."""
    pdb_ids = set()
    if not os.path.isfile(uniprot_txt):
        return 0
    with open(uniprot_txt, "r") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            uniprot = parts[3].strip()
            if not uniprot or uniprot == "NO_UNIPROT_INFO":
                continue
            pdb_id = _pdb_id_from_uniprot_row(parts)
            if pdb_id:
                pdb_ids.add(pdb_id)
    print(f"Unique PDBs with UniProt (at least one ligand-specific chain with a Uniprot id): {len(pdb_ids)}")
    return len(pdb_ids)


def count_unique_pdbs_without_uniprot(uniprot_txt):
    """How many PDB ids have at least one row marked NO_UNIPROT_INFO."""
    pdb_ids = set()
    if not os.path.isfile(uniprot_txt):
        return 0
    with open(uniprot_txt, "r") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or parts[3].strip() != "NO_UNIPROT_INFO":
                continue
            pdb_id = _pdb_id_from_uniprot_row(parts)
            if pdb_id:
                pdb_ids.add(pdb_id)
    print(f"Unique PDBs without UniProt (at least one ligand-specific chain without a Uniprot id): {len(pdb_ids)}")
    return len(pdb_ids)


def _member_count(groups):
    return sum(1 for group in groups for line in group if member_fields(line))


def _unique_pdb_count(groups):
    """Distinct PDB ids among member ligands. Case is ignored."""
    pdb_ids = set()
    for group in groups:
        for line in group:
            fields = member_fields(line)
            if not fields:
                continue
            pdb_id = fields[0].split("_")[0].lower()
            if pdb_id:
                pdb_ids.add(pdb_id)
    return len(pdb_ids)


def _kept_groups(groups, passed_names):
    return [group for group in groups if representative_name(group) in passed_names]


def write_summary(summary_lines):
    """Replace the drug-likeness section in the Data Preprocess summary."""
    print("\n=== Summary ===")
    for line in summary_lines:
        print(line)
    written = paths.write_summary_section(summary_lines)
    print(f"\nSummary written to: {written}")


def run_all(skip_uniprot=False):
    start_time = time.time()
    os.makedirs(paths.DRUG_LIKENESS_DIR, exist_ok=True)
    groups = parse_stereo_groups(paths.ONE_CHIRAL_FLIP_PAIRS_TXT)

    print("=== Step 1.2: Score each group from its representative structure ===")
    passed_names, *_ = passing_representative_names(
        groups,
        load_named_mols(paths.ONE_CHIRAL_FLIP_PAIR_REPRESENTATIVE_SDF),
        paths.FILTERED_ONE_CHIRAL_FLIP_REPRESENTATIVE_SDF,
    )

    print("=== Step 1.2: Copy passing groups into the one_chiral_flip SDF ===")
    passed_structures, missing_members = copy_group_structures(
        groups,
        passed_names,
        load_named_mols(paths.ONE_CHIRAL_FLIP_PAIR_STRUCTURE_SDF),
        paths.FILTERED_ONE_CHIRAL_FLIP_STRUCTURE_SDF,
    )

    print("=== Step 1.2: Write the one_chiral_flip group index ===")
    kept = _kept_groups(groups, passed_names)
    write_kept_groups(kept, paths.FILTERED_ONE_CHIRAL_FLIP_TXT)

    uniprot_path = paths.FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT
    if skip_uniprot:
        print("=== Step 1.3: Skipped (--skip-uniprot) ===")
        uniprot_note = "UniProt mapping: skipped (--skip-uniprot)"
        uniprot_queried = uniprot_rows = uniprot_missing = None
    elif os.path.isfile(uniprot_path):
        print(f"=== Step 1.3: Skipped, UniProt file already exists: {uniprot_path} ===")
        uniprot_note = (
            "UniProt mapping: skipped "
            f"({os.path.basename(uniprot_path)} already exists)"
        )
        uniprot_queried = uniprot_rows = uniprot_missing = None
    else:
        print("=== Step 1.3: Map UniProt IDs ===")
        uniprot_queried, uniprot_rows, uniprot_missing = map_uniprot_ids(
            paths.FILTERED_ONE_CHIRAL_FLIP_TXT,
            uniprot_path,
        )
        uniprot_note = None
    if os.path.isfile(uniprot_path):
        unique_pdbs_with = count_unique_pdbs_with_uniprot(uniprot_path)
        unique_pdb_count = count_unique_pdbs_without_uniprot(uniprot_path)
    else:
        unique_pdbs_with = unique_pdb_count = None

    readable_time = str(timedelta(seconds=int(time.time() - start_time)))
    summary_lines = [
        "=== One-chiral-flip drug-likeness filter, Uniprot ID mapping ===",
        "",
        f"One-chiral-flip groups read: {len(groups)} ({_member_count(groups)} entries)",
        "",
        f"One-chiral-flip groups kept: {len(kept)} ({_member_count(kept)} entries)",
        f"Groups filtered out: {len(groups) - len(kept)} ({_member_count(groups) - _member_count(kept)} entries)",
        f"Structures written to the passed SDF: {passed_structures}",
        f"Group members missing from the structure SDF: {missing_members}",
        f"Unique PDBs after drug-likeness: {_unique_pdb_count(kept)}",
        "",
    ]
    if uniprot_note:
        summary_lines.append(uniprot_note)
    else:
        summary_lines.extend([
            f"UniProt identifiers queried: {uniprot_queried}",
            f"UniProt mapping rows: {uniprot_rows}",
            f"Entries without UniProt info: {uniprot_missing}",
        ])
    if unique_pdbs_with is not None:
        summary_lines.append(
            f"Unique PDBs with UniProt (at least one ligand-specific chain with a Uniprot id): {unique_pdbs_with}"
        )
    if unique_pdb_count is not None:
        summary_lines.append(
            "Unique PDBs without UniProt (at least one ligand-specific chain without a Uniprot id): "
            f"{unique_pdb_count}"
        )
    summary_lines.extend([
        "",
        f"Total script execution time: {readable_time}",
    ])
    write_summary(summary_lines)


def main():
    parser = argparse.ArgumentParser(
        description="Filter drug-like one-chiral-flip groups and map UniProt IDs"
    )
    parser.add_argument(
        "--skip-uniprot",
        action="store_true",
        help="Skip RCSB UniProt API queries (useful for offline testing)",
    )
    args = parser.parse_args()
    run_all(skip_uniprot=args.skip_uniprot)


if __name__ == "__main__":
    main()
