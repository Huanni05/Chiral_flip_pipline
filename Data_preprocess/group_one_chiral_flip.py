#!/usr/bin/env python3
"""
Group one-chiral-flip rows before protein preparation.

Enantiomer rows that share a UniProt ID and the same InChI before /m are one
group. The group is an m-pair when both /m0 and /m1 are present.

Epimer rows are grouped inside one classification block. E numbers restart in
each block. Within one UniProt ID, an E number that has two different S numbers
links those ligands. Connected ligands stay in one group, including repeated tags.
A block that also contains enantiomer rows keeps those rows on the m0/m1 path.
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


def inchi_before_m_layer(inchi: str) -> str:
    idx = inchi.find("/m")
    return inchi[:idx] if idx != -1 else inchi


def inchi_before_t_layer(inchi: str) -> str:
    idx = inchi.find("/t")
    return inchi[:idx] if idx != -1 else inchi


def short_hash(text: str) -> str:
    return hashlib.sha1(text.encode()).hexdigest()[:10]


def get_m_layer(inchi: str) -> str:
    match = re.search(r"/m(\d+)", inchi)
    return f"m{match.group(1)}" if match else ""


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


def split_block(block):
    """Enantiomer rows stay on the m0/m1 path. Epimer rows stay in this block."""
    enantiomer_ids = []
    epimer_members = []
    for identifier, inchi, tag, label in block:
        if label == "epimer" or (label != "enantiomer" and is_epimer_tag(tag)):
            epimer_members.append((identifier, inchi, tag))
        else:
            enantiomer_ids.append(identifier)
    return enantiomer_ids, epimer_members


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
                "m_layer": get_m_layer(inchi),
                "inchi_before_m": inchi_before_m_layer(inchi),
            }
    return rows, skipped


def group_m_pairs(rows: list[dict]) -> tuple[dict, dict]:
    groups = defaultdict(list)
    for row in rows:
        row["inchi_hash"] = short_hash(row["inchi_before_m"])
        groups[(row["uniprot_id"], row["inchi_hash"])].append(row)
    paired = {}
    unpaired = {}
    for key, members in groups.items():
        layers = {member["m_layer"] for member in members if member["m_layer"]}
        if "m0" in layers and "m1" in layers:
            paired[key] = members
        else:
            unpaired[key] = members
    return paired, unpaired


def epimer_components(ligands: list[dict]) -> list[list[dict]]:
    """Ligands already share one classification block and one UniProt ID."""
    by_pair = defaultdict(list)
    for index, ligand in enumerate(ligands):
        for structure_id, pair_id in ligand["pieces"]:
            if pair_id is not None:
                by_pair[pair_id].append((index, structure_id))

    parent = list(range(len(ligands)))

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    linked = set()
    for items in by_pair.values():
        structure_ids = {structure_id for _, structure_id in items}
        if len(structure_ids) < 2:
            continue
        first = items[0][0]
        for index, _structure_id in items[1:]:
            union(first, index)
        for index, _structure_id in items:
            linked.add(index)

    buckets = defaultdict(list)
    for index in linked:
        buckets[find(index)].append(ligands[index])
    return [members for members in buckets.values() if len(members) >= 2]


def group_epimers(blocks, uniprot_rows: dict[str, dict]) -> list[dict]:
    grouped = []
    for block_index, members in enumerate(blocks):
        by_uniprot = defaultdict(list)
        for identifier, inchi, tag in members:
            row = uniprot_rows.get(identifier)
            if row is None:
                continue
            ligand = dict(row)
            ligand["epimer_tag"] = tag
            ligand["pieces"] = epimer_pieces(tag)
            by_uniprot[row["uniprot_id"]].append(ligand)
        for uniprot_id, ligands in by_uniprot.items():
            by_connectivity = defaultdict(list)
            for ligand in ligands:
                by_connectivity[inchi_before_t_layer(ligand["inchi"])].append(ligand)
            for before_t, subset in by_connectivity.items():
                for component in epimer_components(subset):
                    signature = "\t".join(
                        [
                            str(block_index),
                            uniprot_id,
                            before_t,
                            "|".join(sorted(item["identifier"] for item in component)),
                        ]
                    )
                    inchi_hash = short_hash(signature)
                    for item in component:
                        item["inchi_hash"] = inchi_hash
                    grouped.append(
                        {
                            "uniprot_id": uniprot_id,
                            "inchi_hash": inchi_hash,
                            "members": component,
                        }
                    )
    return grouped


def assign_group_ids(paired: dict, epimer_groups: list[dict], unpaired: dict) -> dict:
    mapping = {}
    index = 1
    for key in sorted(paired):
        mapping[("m",) + key] = f"g{index:06d}"
        index += 1
    for group in sorted(epimer_groups, key=lambda item: (item["uniprot_id"], item["inchi_hash"])):
        mapping[("epimer", group["uniprot_id"], group["inchi_hash"])] = f"g{index:06d}"
        index += 1
    for key in sorted(unpaired):
        mapping[("unpaired",) + key] = f"g{index:06d}"
        index += 1
    return mapping


def _clear_csvs(directory: str) -> None:
    paths.ensure_parent_dir(os.path.join(directory, "placeholder"))
    os.makedirs(directory, exist_ok=True)
    for name in os.listdir(directory):
        if name.endswith(".csv"):
            os.remove(os.path.join(directory, name))


def write_member_csv(path: str, group_id: str, members: list[dict], pair_type: str) -> None:
    fieldnames = [
        "group_id",
        "pair_type",
        "identifier",
        "pdb_id",
        "chain_id",
        "InChI",
        "m_layer",
        "uniprot_id",
        "inchi_hash",
    ]
    if pair_type == "epimer":
        fieldnames.append("epimer_tag")
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for member in sorted(members, key=lambda item: item["identifier"]):
            row = {
                "group_id": group_id,
                "pair_type": pair_type,
                "identifier": member["identifier"],
                "pdb_id": member["pdb_id"],
                "chain_id": member["chain_id"],
                "InChI": member["inchi"],
                "m_layer": member["m_layer"],
                "uniprot_id": member["uniprot_id"],
                "inchi_hash": member["inchi_hash"],
            }
            if pair_type == "epimer":
                row["epimer_tag"] = member.get("epimer_tag", "")
            writer.writerow(row)


def write_outputs(paired, epimer_groups, unpaired, group_ids, skipped: int) -> None:
    _clear_csvs(paths.ONE_CHIRAL_FLIP_GROUPS_DIR)
    _clear_csvs(paths.ONE_CHIRAL_FLIP_UNPAIRED_DIR)
    paths.ensure_parent_dir(paths.ONE_CHIRAL_FLIP_GROUP_MANIFEST)

    manifest_rows = []
    for key, members in sorted(paired.items()):
        group_id = group_ids[("m",) + key]
        uniprot_id, inchi_hash = key
        write_member_csv(
            os.path.join(paths.ONE_CHIRAL_FLIP_GROUPS_DIR, f"{group_id}_inchi_{inchi_hash}.csv"),
            group_id,
            members,
            pair_type="enantiomer",
        )
        manifest_rows.append((group_id, "enantiomer", uniprot_id, inchi_hash))

    for group in sorted(epimer_groups, key=lambda item: (item["uniprot_id"], item["inchi_hash"])):
        group_id = group_ids[("epimer", group["uniprot_id"], group["inchi_hash"])]
        write_member_csv(
            os.path.join(
                paths.ONE_CHIRAL_FLIP_GROUPS_DIR,
                f"{group_id}_inchi_{group['inchi_hash']}.csv",
            ),
            group_id,
            group["members"],
            pair_type="epimer",
        )
        manifest_rows.append((group_id, "epimer", group["uniprot_id"], group["inchi_hash"]))

    for key, members in sorted(unpaired.items()):
        group_id = group_ids[("unpaired",) + key]
        uniprot_id, inchi_hash = key
        write_member_csv(
            os.path.join(paths.ONE_CHIRAL_FLIP_UNPAIRED_DIR, f"{group_id}_inchi_{inchi_hash}.csv"),
            group_id,
            members,
            pair_type="unpaired",
        )
        manifest_rows.append((group_id, "unpaired", uniprot_id, inchi_hash))

    with open(paths.ONE_CHIRAL_FLIP_GROUP_MANIFEST, "w") as handle:
        handle.write("group_id\tkind\tuniprot_id\tinchi_hash\n")
        for row in sorted(manifest_rows):
            handle.write("\t".join(row) + "\n")

    pdb_ids = {
        member["pdb_id"]
        for members in paired.values()
        for member in members
    }
    pdb_ids.update(
        member["pdb_id"] for group in epimer_groups for member in group["members"]
    )
    paths.ensure_parent_dir(paths.ONE_CHIRAL_FLIP_PDB_IDS)
    with open(paths.ONE_CHIRAL_FLIP_PDB_IDS, "w") as handle:
        for pdb_id in sorted(pdb_ids):
            handle.write(pdb_id + "\n")

    paired_entries = sum(len(members) for members in paired.values())
    epimer_entries = sum(len(group["members"]) for group in epimer_groups)
    unpaired_entries = sum(len(members) for members in unpaired.values())
    lines = [
        "=== One-chiral-flip grouping summary ===",
        f"M-pair groups: {len(paired)} ({paired_entries} entries)",
        f"Epimer groups: {len(epimer_groups)} ({epimer_entries} entries)",
        f"Unpaired groups: {len(unpaired)} ({unpaired_entries} entries)",
        f"PDB ids to prepare: {len(pdb_ids)}",
        f"Skipped (no UniProt): {skipped}",
        "",
        "Enantiomer and epimer groups are written together in one_chiral_flip_groups/.",
        "pair_type is enantiomer or epimer. Alignment aligns both.",
        "Enantiomer groups share a UniProt ID and the InChI before /m, and contain both m0 and m1.",
        "Epimer groups share a classification block, a UniProt ID, and the InChI before /t.",
        "An E number links ligands when two different S numbers carry that E.",
    ]
    with open(paths.ONE_CHIRAL_FLIP_GROUPING_SUMMARY, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    for line in lines:
        print(line)
    print(f"Wrote {paths.ONE_CHIRAL_FLIP_PDB_IDS}")


def run() -> None:
    if not os.path.isfile(paths.FILTERED_ENANTIOMER_WITH_UNIPROT_TXT):
        print(f"Error: input not found: {paths.FILTERED_ENANTIOMER_WITH_UNIPROT_TXT}", file=sys.stderr)
        sys.exit(1)
    if not os.path.isfile(paths.FILTERED_ENANTIOMERS_TXT):
        print(f"Error: input not found: {paths.FILTERED_ENANTIOMERS_TXT}", file=sys.stderr)
        sys.exit(1)

    uniprot_rows, skipped = load_uniprot_rows(paths.FILTERED_ENANTIOMER_WITH_UNIPROT_TXT)
    epimer_blocks = []
    enantiomer_ids = set()
    for block in iter_group_blocks(paths.FILTERED_ENANTIOMERS_TXT):
        block_enantiomers, block_epimers = split_block(block)
        enantiomer_ids.update(block_enantiomers)
        if block_epimers:
            epimer_blocks.append(block_epimers)

    m_rows = [row for identifier, row in uniprot_rows.items() if identifier in enantiomer_ids]
    paired, unpaired = group_m_pairs(m_rows)
    epimer_groups = group_epimers(epimer_blocks, uniprot_rows)
    group_ids = assign_group_ids(paired, epimer_groups, unpaired)
    write_outputs(paired, epimer_groups, unpaired, group_ids, skipped)


if __name__ == "__main__":
    run()
