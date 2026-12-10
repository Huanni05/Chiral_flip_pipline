#!/usr/bin/env python3
"""
Group one-chiral-flip rows before protein preparation.

One group is the same UniProt id and the same InChI before /t, when that
slice contains at least one pair. An enantiomer pair has both m0 and m1.
An epimer pair is one E number carried by two different S numbers. Both
kinds stay in one CSV. Each row keeps its tag and its enantiomer or epimer
label.
"""

from __future__ import annotations

import csv
import hashlib
import os
import re
import sys
from collections import defaultdict

import paths

_SE_PIECE = re.compile(r"S(\d+)(?:E(\d+))?")


def inchi_before_t_layer(inchi: str) -> str:
    idx = inchi.find("/t")
    return inchi[:idx] if idx != -1 else inchi


def short_hash(text: str) -> str:
    return hashlib.sha1(text.encode()).hexdigest()[:10]


def epimer_pieces(tag: str) -> list[tuple[int, int | None]]:
    pieces = []
    for part in tag.split(";"):
        match = _SE_PIECE.fullmatch(part.strip())
        if not match:
            continue
        pair = int(match.group(2)) if match.group(2) else None
        pieces.append((int(match.group(1)), pair))
    return pieces


def is_epimer_tag(tag: str) -> bool:
    return bool(tag) and tag[0] == "S" and bool(epimer_pieces(tag))


def iter_group_blocks(path: str):
    """Yield [(identifier, inchi, tag, label), ...] for each group block."""
    block = []
    with open(path, "r") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line.strip():
                if block:
                    yield block
                block = []
                continue
            parts = line.split("\t")
            if len(parts) < 2 or not parts[1].startswith("InChI"):
                continue
            tag = parts[2] if len(parts) > 2 else ""
            label = parts[3].strip() if len(parts) > 3 else ""
            block.append((parts[0], parts[1], tag, label))
    if block:
        yield block


def load_uniprot_rows(path: str) -> tuple[dict[str, dict], int]:
    rows = {}
    skipped = 0
    with open(path, "r") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                skipped += 1
                continue
            identifier, pdb_id, inchi, uniprot_id, chain_id = parts[:5]
            if not uniprot_id or uniprot_id == "NO_UNIPROT_INFO":
                skipped += 1
                continue
            rows[identifier] = {
                "identifier": identifier,
                "pdb_id": pdb_id.lower(),
                "inchi": inchi,
                "uniprot_id": uniprot_id,
                "chain_id": chain_id,
            }
    return rows, skipped


def slice_has_pair(members: list[dict]) -> bool:
    """True when the slice has an m0/m1 pair or one E on two different S numbers."""
    m_tags = set()
    by_e = defaultdict(set)
    for member in members:
        tag = member["tag"]
        label = member["label"]
        if tag in ("m0", "m1") and label != "epimer":
            m_tags.add(tag)
        if label == "epimer" or is_epimer_tag(tag):
            for structure_id, pair_id in epimer_pieces(tag):
                if pair_id is not None:
                    by_e[pair_id].add(structure_id)
    if "m0" in m_tags and "m1" in m_tags:
        return True
    return any(len(structure_ids) >= 2 for structure_ids in by_e.values())


def collect_groups(blocks, uniprot_rows: dict[str, dict]) -> list[dict]:
    """One record per UniProt id and InChI before /t that contains a pair."""
    slices = defaultdict(list)
    seen = set()
    for block in blocks:
        for identifier, inchi, tag, label in block:
            row = uniprot_rows.get(identifier)
            if row is None:
                continue
            before_t = inchi_before_t_layer(inchi)
            key = (row["uniprot_id"], before_t, identifier)
            if key in seen:
                continue
            seen.add(key)
            member = dict(row)
            member["inchi"] = inchi
            member["tag"] = tag
            if label in ("enantiomer", "epimer"):
                member["label"] = label
            elif is_epimer_tag(tag):
                member["label"] = "epimer"
            else:
                member["label"] = "enantiomer"
            slices[(row["uniprot_id"], before_t)].append(member)

    groups = []
    for (uniprot_id, before_t), members in slices.items():
        if not slice_has_pair(members):
            continue
        inchi_hash = short_hash(before_t)
        for member in members:
            member["inchi_hash"] = inchi_hash
        groups.append(
            {
                "uniprot_id": uniprot_id,
                "before_t": before_t,
                "inchi_hash": inchi_hash,
                "members": members,
            }
        )
    groups.sort(key=lambda item: (item["uniprot_id"], item["before_t"]))
    for index, group in enumerate(groups, start=1):
        group["group_id"] = f"g{index:06d}"
    return groups


def _clear_csvs(directory: str) -> None:
    paths.ensure_parent_dir(os.path.join(directory, "placeholder"))
    os.makedirs(directory, exist_ok=True)
    for name in os.listdir(directory):
        if name.endswith(".csv"):
            os.remove(os.path.join(directory, name))


def _remove_stale_csvs(directory: str) -> None:
    if not os.path.isdir(directory):
        return
    for name in os.listdir(directory):
        if name.endswith(".csv"):
            os.remove(os.path.join(directory, name))


def write_member_csv(path: str, group: dict) -> None:
    fieldnames = [
        "group_id",
        "identifier",
        "pdb_id",
        "chain_id",
        "InChI",
        "tag",
        "stereo_label",
        "uniprot_id",
        "inchi_hash",
    ]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for member in sorted(group["members"], key=lambda item: item["identifier"]):
            writer.writerow(
                {
                    "group_id": group["group_id"],
                    "identifier": member["identifier"],
                    "pdb_id": member["pdb_id"],
                    "chain_id": member["chain_id"],
                    "InChI": member["inchi"],
                    "tag": member["tag"],
                    "stereo_label": member["label"],
                    "uniprot_id": member["uniprot_id"],
                    "inchi_hash": member["inchi_hash"],
                }
            )


def missing_tag_count(groups: list[dict]) -> int:
    """Grouped ligands that have no identifier tag."""
    seen = set()
    missing = 0
    for group in groups:
        for member in group["members"]:
            identifier = member["identifier"]
            if identifier in seen:
                continue
            seen.add(identifier)
            if not (member.get("tag") or "").strip():
                missing += 1
    return missing


def write_ligand_ids(groups: list[dict]) -> int:
    """One id per grouped ligand. The suffix is that ligand's tag."""
    seen = set()
    ligand_ids = []
    for group in groups:
        for member in group["members"]:
            identifier = member["identifier"]
            if identifier in seen:
                continue
            seen.add(identifier)
            tag = (member.get("tag") or "").strip()
            ligand_ids.append(f"{identifier}_{tag}" if tag else identifier)
    ligand_ids.sort()
    paths.ensure_parent_dir(paths.GROUPED_ONE_CHIRAL_FLIP_LIGAND_IDS)
    with open(paths.GROUPED_ONE_CHIRAL_FLIP_LIGAND_IDS, "w") as handle:
        for ligand_id in ligand_ids:
            handle.write(ligand_id + "\n")
    return len(ligand_ids)


def write_outputs(groups: list[dict]) -> None:
    _clear_csvs(paths.ONE_CHIRAL_FLIP_GROUPS_DIR)
    _remove_stale_csvs(paths.ONE_CHIRAL_FLIP_UNPAIRED_DIR)
    paths.ensure_parent_dir(paths.ONE_CHIRAL_FLIP_GROUP_MANIFEST)

    manifest_rows = []
    for group in groups:
        write_member_csv(
            os.path.join(
                paths.ONE_CHIRAL_FLIP_GROUPS_DIR,
                f"{group['group_id']}_inchi_{group['inchi_hash']}.csv",
            ),
            group,
        )
        manifest_rows.append(
            (group["group_id"], group["uniprot_id"], group["inchi_hash"])
        )

    with open(paths.ONE_CHIRAL_FLIP_GROUP_MANIFEST, "w") as handle:
        handle.write("group_id\tuniprot_id\tinchi_hash\n")
        for row in manifest_rows:
            handle.write("\t".join(row) + "\n")

    pdb_ids = {member["pdb_id"] for group in groups for member in group["members"]}
    paths.ensure_parent_dir(paths.GROUPED_ONE_CHIRAL_FLIP_PDB_IDS)
    with open(paths.GROUPED_ONE_CHIRAL_FLIP_PDB_IDS, "w") as handle:
        for pdb_id in sorted(pdb_ids):
            handle.write(pdb_id + "\n")
    n_ligand_ids = write_ligand_ids(groups)

    entries = sum(len(group["members"]) for group in groups)
    lines = [
        "=== One-chiral-flip grouping summary ===",
        f"One-chiral-flip groups after UniProt ID grouping: {len(groups)} ({entries} entries)",
        f"Unique PDB IDs after UniProt grouping (PDB ids to prepare): {len(pdb_ids)}",
        f"Structures missing an identifier tag: {missing_tag_count(groups)}",
        "",
        "Each group shares a UniProt id and the InChI before /t, and contains at least one pair.",
        "An enantiomer pair has both m0 and m1. An epimer pair is one E number on two different S numbers.",
        "Both kinds stay in one CSV. Each row keeps its tag and its enantiomer or epimer label.",
    ]
    for line in lines:
        print(line)
    print(f"Summary written to: {paths.write_summary_section(lines)}")
    print(f"Wrote {paths.GROUPED_ONE_CHIRAL_FLIP_PDB_IDS}")
    print(f"Wrote {n_ligand_ids} IDs to {paths.GROUPED_ONE_CHIRAL_FLIP_LIGAND_IDS}")


def run() -> None:
    if not os.path.isfile(paths.FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT):
        print(f"Error: input not found: {paths.FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT}", file=sys.stderr)
        sys.exit(1)
    if not os.path.isfile(paths.FILTERED_ONE_CHIRAL_FLIP_TXT):
        print(f"Error: input not found: {paths.FILTERED_ONE_CHIRAL_FLIP_TXT}", file=sys.stderr)
        sys.exit(1)

    uniprot_rows, _skipped = load_uniprot_rows(paths.FILTERED_ONE_CHIRAL_FLIP_WITH_UNIPROT_TXT)
    groups = collect_groups(
        iter_group_blocks(paths.FILTERED_ONE_CHIRAL_FLIP_TXT),
        uniprot_rows,
    )
    write_outputs(groups)


if __name__ == "__main__":
    run()
