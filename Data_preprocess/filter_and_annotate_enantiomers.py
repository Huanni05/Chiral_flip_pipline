#!/usr/bin/env python3
"""
Steps 1.2–1.3b of the Data Preprocess pipeline.

Drug-likeness is scored once per connectivity group, on the representative
structure. Passing groups are written to filtered_one_chiral_flip.txt.
UniProt IDs are mapped for that set. grouped_one_chiral_flip_ligand_ids.txt keeps only
ligands that are written into a one-chiral-flip group.
"""

import argparse
import os
import time
from datetime import timedelta

from rdkit import Chem
from rdkit.Chem import SDWriter

import paths
from group_one_chiral_flip import collect_groups, load_uniprot_rows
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


def member_label(line):
    parts = line.split("\t")
    if len(parts) < 2 or not parts[1].startswith("InChI"):
        return ""
    return parts[3].strip() if len(parts) > 3 else ""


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
            pdb_id = (parts[1].strip() or parts[0].split("_")[0]).lower()
            if pdb_id:
                pdb_ids.add(pdb_id)
    print(f"Unique PDBs without UniProt: {len(pdb_ids)}")
    return len(pdb_ids)


def identifiers_with_uniprot(uniprot_txt):
    """Identifiers that have a real UniProt id on at least one row."""
    found = set()
    if not os.path.isfile(uniprot_txt):
        return found
    with open(uniprot_txt, "r") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            uniprot = parts[3].strip()
            if uniprot and uniprot != "NO_UNIPROT_INFO":
                found.add(parts[0].strip())
    return found


def grouped_identifiers(kept, uniprot_txt):
    """Identifiers that form a one-chiral-flip group: UniProt plus a real pair."""
    if not os.path.isfile(uniprot_txt):
        return set()
    blocks = []
    for group in kept:
        block = []
        for line in group:
            fields = member_fields(line)
            if not fields:
                continue
            block.append((fields[0], fields[1], fields[2], member_label(line)))
        if block:
            blocks.append(block)
    uniprot_rows, _skipped = load_uniprot_rows(uniprot_txt)
    grouped = collect_groups(blocks, uniprot_rows)
    return {member["identifier"] for group in grouped for member in group["members"]}


def generate_one_chiral_flip_ids(filtered_sdf_path, groups, grouped_names, uniprot_names, output_txt):
    """One id per passed structure that belongs to a one-chiral-flip group."""
    paths.ensure_parent_dir(output_txt)
    tags = {}
    for group in groups:
        for line in group:
            fields = member_fields(line)
            if fields and fields[0] not in tags:
                tags[fields[0]] = fields[2]

    if not grouped_names:
        print("No grouped ligands; writing an empty id list")

    if not os.path.isfile(filtered_sdf_path):
        print(f"Filtered structure SDF not found: {filtered_sdf_path}")
        open(output_txt, "w").close()
        return 0, 0, 0, 0, 0

    flip_ids = []
    unique_pdbids = set()
    missing_tag = 0
    skipped_no_uniprot = 0
    skipped_not_grouped = 0
    for mol in Chem.SDMolSupplier(filtered_sdf_path, removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        if name not in grouped_names:
            if name in uniprot_names:
                skipped_not_grouped += 1
            else:
                skipped_no_uniprot += 1
            continue
        suffix = tags.get(name, "")
        if suffix:
            flip_ids.append(f"{name}_{suffix}")
        else:
            missing_tag += 1
            print(f"No identifier tag for {name}")
            flip_ids.append(name)
        unique_pdbids.add(name.split("_")[0])

    with open(output_txt, "w") as handle:
        for flip_id in flip_ids:
            handle.write(f"{flip_id}\n")

    print(f"Wrote {len(flip_ids)} IDs to {output_txt}")
    print(f"Unique PDB IDs: {len(unique_pdbids)}")
    print(f"Identifiers left out (no UniProt): {skipped_no_uniprot}")
    print(f"Identifiers left out (not grouped): {skipped_not_grouped}")
    if missing_tag:
        print(f"Structures missing an identifier tag: {missing_tag}")
    return len(flip_ids), len(unique_pdbids), missing_tag, skipped_no_uniprot, skipped_not_grouped


def _member_count(groups):
    return sum(1 for group in groups for line in group if member_fields(line))


def _label_counts(groups):
    enantiomer = epimer = 0
    for group in groups:
        for line in group:
            if not member_fields(line):
                continue
            if member_label(line) == "epimer":
                epimer += 1
            else:
                enantiomer += 1
    return enantiomer, epimer


def _kept_groups(groups, passed_names):
    return [group for group in groups if representative_name(group) in passed_names]


def write_summary(summary_lines, summary_path):
    print("\n=== Summary ===")
    for line in summary_lines:
        print(line)
    paths.ensure_parent_dir(summary_path)
    with open(summary_path, "w") as handle:
        handle.write("\n".join(summary_lines))
        handle.write("\n")
    print(f"\nSummary written to: {summary_path}")


def run_all(skip_uniprot=False):
    start_time = time.time()
    os.makedirs(paths.DRUG_LIKENESS_DIR, exist_ok=True)
    groups = parse_stereo_groups(paths.ONE_CHIRAL_FLIP_PAIRS_TXT)
    read_enantiomer, read_epimer = _label_counts(groups)

    print("=== Step 1.2: Score each group from its representative structure ===")
    passed_names, scored_reps, rejected_reps, missing_reps = passing_representative_names(
        groups,
        load_named_mols(paths.ONE_CHIRAL_FLIP_PAIR_REPRESENTATIVE_SDF),
        paths.FILTERED_ENANTIOMER_REPRESENTATIVE_SDF,
    )

    print("=== Step 1.2: Copy passing groups into the one_chiral_flip SDF ===")
    passed_structures, missing_members = copy_group_structures(
        groups,
        passed_names,
        load_named_mols(paths.ONE_CHIRAL_FLIP_PAIR_STRUCTURE_SDF),
        paths.FILTERED_ENANTIOMER_STRUCTURE_SDF,
    )

    print("=== Step 1.2: Write the one_chiral_flip group index ===")
    kept = _kept_groups(groups, passed_names)
    write_kept_groups(kept, paths.FILTERED_ENANTIOMERS_TXT)
    kept_enantiomer, kept_epimer = _label_counts(kept)

    uniprot_path = paths.FILTERED_ENANTIOMER_WITH_UNIPROT_TXT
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
            paths.FILTERED_ENANTIOMERS_TXT,
            uniprot_path,
        )
        uniprot_note = None
    unique_pdb_count = (
        count_unique_pdbs_without_uniprot(uniprot_path)
        if os.path.isfile(uniprot_path)
        else None
    )

    print("=== Step 1.3b: Generate grouped_one_chiral_flip_ligand_ids.txt ===")
    n_ids, n_pdb, missing_tags, skipped_no_uniprot, skipped_not_grouped = generate_one_chiral_flip_ids(
        paths.FILTERED_ENANTIOMER_STRUCTURE_SDF,
        kept,
        grouped_identifiers(kept, uniprot_path),
        identifiers_with_uniprot(uniprot_path),
        paths.DB_IDS_WITH_M_LAYER,
    )

    readable_time = str(timedelta(seconds=int(time.time() - start_time)))
    summary_lines = [
        "=== One-chiral-flip drug-likeness summary ===",
        "",
        f"One-chiral-flip groups read: {len(groups)} ({_member_count(groups)} entries)",
        f"Enantiomer entries read: {read_enantiomer}",
        f"Epimer entries read: {read_epimer}",
        "",
        f"Representatives scored: {scored_reps}",
        f"Representatives passed: {len(passed_names)}",
        f"Representatives filtered out: {rejected_reps}",
        f"Representatives missing from the SDF: {missing_reps}",
        "",
        f"One-chiral-flip groups kept: {len(kept)} ({_member_count(kept)} entries)",
        f"Enantiomer entries kept: {kept_enantiomer}",
        f"Epimer entries kept: {kept_epimer}",
        f"Groups filtered out: {len(groups) - len(kept)} ({_member_count(groups) - _member_count(kept)} entries)",
        f"Structures written to the passed SDF: {passed_structures}",
        f"Group members missing from the structure SDF: {missing_members}",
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
    if unique_pdb_count is not None:
        summary_lines.append(f"Unique PDBs without UniProt: {unique_pdb_count}")
    summary_lines.extend([
        "",
        f"grouped_one_chiral_flip_ligand_ids.txt lines: {n_ids}",
        f"Unique PDB IDs: {n_pdb}",
        f"Identifiers left out (no UniProt): {skipped_no_uniprot}",
        f"Identifiers left out (not grouped): {skipped_not_grouped}",
        f"Structures missing an identifier tag: {missing_tags}",
        "",
        f"Total script execution time: {readable_time}",
    ])
    write_summary(
        summary_lines,
        os.path.join(paths.DRUG_LIKENESS_DIR, "summary.txt"),
    )


def main():
    parser = argparse.ArgumentParser(
        description="Filter drug-like one-chiral-flip groups, map UniProt IDs, and generate grouped_one_chiral_flip_ligand_ids.txt"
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
