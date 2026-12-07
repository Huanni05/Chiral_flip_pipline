#!/usr/bin/env python3
"""
Steps 1.2–1.3b of the Data Preprocess pipeline.

Drug-likeness is scored once per group, on the representative structure.
Passing one-chiral-center enantiomer groups and epimer groups are written
together as one_chiral_flip. UniProt IDs and one_chiral_flip_ids.txt are
built from that combined set.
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
    """identifier, InChI, and the optional m0/m1 or E tag."""
    parts = line.split("\t")
    if len(parts) < 2 or not parts[1].startswith("InChI"):
        return None
    tag = parts[2].strip() if len(parts) > 2 else ""
    return parts[0].strip(), parts[1].strip(), tag


def load_named_mols(sdf_paths):
    lookup = {}
    for path in sdf_paths:
        if not os.path.isfile(path):
            print(f"SDF file not found: {path}")
            continue
        for mol in Chem.SDMolSupplier(path, removeHs=False):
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


def passing_representative_names(groups, rep_lookup, passed_sdf, rejected_sdf):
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

    passed, rejected = filter_molecules(rep_mols, passed_sdf, rejected_sdf)
    passed_names = {
        mol.GetProp("_Name").strip()
        for mol in passed
        if mol is not None and mol.HasProp("_Name")
    }
    missing_reps = sum(
        1 for group in groups if rep_lookup.get(representative_name(group)) is None
    )
    return passed_names, len(rep_mols), len(rejected), missing_reps


def copy_group_structures(groups, passed_names, structure_lookup, passed_sdf, rejected_sdf):
    """Copy every loaded member. The representative decides the whole group."""
    passed_mols = []
    rejected_mols = []
    missing_members = 0
    kept_groups = 0
    for group in groups:
        keep = representative_name(group) in passed_names
        if keep:
            kept_groups += 1
        for line in group:
            fields = member_fields(line)
            if not fields:
                continue
            mol = structure_lookup.get(fields[0])
            if mol is None:
                missing_members += 1
                continue
            target = passed_mols if keep else rejected_mols
            target.append(Chem.RemoveHs(mol))

    _write_mols(passed_mols, passed_sdf)
    _write_mols(rejected_mols, rejected_sdf)
    print(f"Groups kept: {kept_groups}")
    print(f"Groups filtered out: {len(groups) - kept_groups}")
    if missing_members:
        print(f"Group members missing from the structure SDF: {missing_members}")
    return len(passed_mols), len(rejected_mols), missing_members


def write_kept_groups(kept, output_txt):
    """Write each passing group unchanged, enantiomer groups then epimer groups."""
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


def identifier_suffix(tag):
    """m0, m1, and epimer tags such as E1P1;E1P2 are copied as written."""
    return tag


def generate_one_chiral_flip_ids(filtered_sdf_path, groups, output_txt):
    """One id per passed structure. The suffix is that ligand's group tag."""
    paths.ensure_parent_dir(output_txt)
    tags = {}
    for group in groups:
        for line in group:
            fields = member_fields(line)
            if fields and fields[0] not in tags:
                tags[fields[0]] = fields[2]

    if not os.path.isfile(filtered_sdf_path):
        print(f"Filtered structure SDF not found: {filtered_sdf_path}")
        open(output_txt, "w").close()
        return 0, 0, 0

    flip_ids = []
    unique_pdbids = set()
    missing_tag = 0
    for mol in Chem.SDMolSupplier(filtered_sdf_path, removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        suffix = identifier_suffix(tags.get(name, ""))
        if suffix:
            flip_ids.append(f"{name}_{suffix}")
        else:
            missing_tag += 1
            print(f"No identifier tag for {name}")
            flip_ids.append(name)
        if name:
            unique_pdbids.add(name.split("_")[0])

    with open(output_txt, "w") as handle:
        for flip_id in flip_ids:
            handle.write(f"{flip_id}\n")

    print(f"Wrote {len(flip_ids)} IDs to {output_txt}")
    print(f"Unique PDB IDs: {len(unique_pdbids)}")
    if missing_tag:
        print(f"Structures missing an identifier tag: {missing_tag}")
    return len(flip_ids), len(unique_pdbids), missing_tag


def _member_count(groups):
    return sum(1 for group in groups for line in group if member_fields(line))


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
    enantiomer_groups = parse_stereo_groups(paths.ENANTIOMERS_TXT)
    epimer_groups = parse_stereo_groups(paths.EPIMERS_TXT)
    groups = enantiomer_groups + epimer_groups

    print("=== Step 1.2: Score each group from its representative structure ===")
    passed_names, scored_reps, rejected_reps, missing_reps = passing_representative_names(
        groups,
        load_named_mols([
            paths.ENANTIOMER_REPRESENTATIVE_SDF,
            paths.EPIMER_REPRESENTATIVE_SDF,
        ]),
        paths.FILTERED_ENANTIOMER_REPRESENTATIVE_SDF,
        paths.FILTERED_OUT_ENANTIOMER_REPRESENTATIVE_SDF,
    )

    print("=== Step 1.2: Copy whole groups into the one_chiral_flip SDFs ===")
    passed_structures, rejected_structures, missing_members = copy_group_structures(
        groups,
        passed_names,
        load_named_mols([
            paths.ENANTIOMER_STRUCTURE_SDF,
            paths.EPIMER_STRUCTURE_SDF,
        ]),
        paths.FILTERED_ENANTIOMER_STRUCTURE_SDF,
        paths.FILTERED_OUT_ENANTIOMER_STRUCTURE_SDF,
    )

    print("=== Step 1.2: Write the one_chiral_flip group index ===")
    kept_enantiomers = _kept_groups(enantiomer_groups, passed_names)
    kept_epimers = _kept_groups(epimer_groups, passed_names)
    kept = kept_enantiomers + kept_epimers
    write_kept_groups(kept, paths.FILTERED_ENANTIOMERS_TXT)

    uniprot_path = paths.FILTERED_ENANTIOMER_WITH_UNIPROT_TXT
    if skip_uniprot:
        print("=== Step 1.3: Skipped (--skip-uniprot) ===")
        uniprot_note = "UniProt mapping: skipped (--skip-uniprot)"
        uniprot_queried = uniprot_rows = uniprot_missing = None
    elif os.path.isfile(uniprot_path):
        print(f"=== Step 1.3: Skipped, UniProt file already exists: {uniprot_path} ===")
        uniprot_note = "UniProt mapping: skipped (one_chiral_flip_with_uniprot.txt already exists)"
        uniprot_queried = uniprot_rows = uniprot_missing = None
    else:
        print("=== Step 1.3: Map UniProt IDs ===")
        uniprot_queried, uniprot_rows, uniprot_missing = map_uniprot_ids(
            paths.FILTERED_ENANTIOMERS_TXT,
            uniprot_path,
        )
        uniprot_note = None

    print("=== Step 1.3b: Generate one_chiral_flip_ids.txt ===")
    n_ids, n_pdb, missing_tags = generate_one_chiral_flip_ids(
        paths.FILTERED_ENANTIOMER_STRUCTURE_SDF,
        kept,
        paths.DB_IDS_WITH_M_LAYER,
    )

    readable_time = str(timedelta(seconds=int(time.time() - start_time)))
    summary_lines = [
        "=== One-chiral-flip drug-likeness summary ===",
        "",
        f"One-chiral-center enantiomer groups read: {len(enantiomer_groups)} ({_member_count(enantiomer_groups)} entries)",
        f"Epimer groups read: {len(epimer_groups)} ({_member_count(epimer_groups)} entries)",
        "",
        f"Representatives scored: {scored_reps}",
        f"Representatives passed: {len(passed_names)}",
        f"Representatives filtered out: {rejected_reps}",
        f"Representatives missing from the SDF: {missing_reps}",
        "",
        f"One-chiral-center enantiomer groups kept: {len(kept_enantiomers)} ({_member_count(kept_enantiomers)} entries)",
        f"Epimer groups kept: {len(kept_epimers)} ({_member_count(kept_epimers)} entries)",
        f"Groups filtered out: {len(groups) - len(kept)} ({_member_count(groups) - _member_count(kept)} entries)",
        f"Structures written to the passed SDF: {passed_structures}",
        f"Structures written to the filtered-out SDF: {rejected_structures}",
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
    summary_lines.extend([
        "",
        f"one_chiral_flip_ids.txt lines: {n_ids}",
        f"Unique PDB IDs: {n_pdb}",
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
        description="Filter drug-like one-chiral-flip groups, map UniProt IDs, and generate one_chiral_flip_ids.txt"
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
