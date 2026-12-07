import json
import os
import re
import time
from collections import defaultdict
from datetime import timedelta

from rdkit import Chem

import paths

inchi_path = paths.ALL_INCHIS_DICT
output_dir = paths.CHIRAL_RESULTS_DIR
sdf_path = paths.MERGED_LIGANDS_SDF
sdf_output_dir = paths.CHIRAL_SDF_DIR


def load_mol_lookup(sdf_file):
    if not os.path.exists(sdf_file):
        print(f"SDF file not found: {sdf_file}")
        return {}
    lookup = {}
    for mol in Chem.SDMolSupplier(sdf_file, removeHs=False):
        if mol is None or not mol.HasProp("_Name"):
            continue
        name = mol.GetProp("_Name")
        if name:
            lookup[name] = mol
    print(f"Loaded {len(lookup)} molecules into lookup from {sdf_file}")
    return lookup


def write_structures(entries, mol_lookup, out_path, key_props=None, label="structures"):
    writer = Chem.SDWriter(out_path)
    written = 0
    missing = 0
    for key, inchi_val in entries:
        mol = mol_lookup.get(key)
        if mol is None:
            missing += 1
            continue
        if inchi_val:
            mol.SetProp("InChI", inchi_val)
        if key_props and key in key_props:
            for prop, val in key_props[key].items():
                mol.SetProp(prop, str(val))
        writer.write(mol)
        written += 1
    writer.close()
    print(f"{label} written: {written} (missing: {missing}) -> {out_path}")


def extract_t_layer(inchi):
    match = re.search(r"/t([^/]+)", inchi)
    return match.group(1) if match else None


def extract_m_layer(inchi):
    match = re.search(r"/m([^/]+)", inchi)
    return match.group(1) if match else None


def extract_s_layer(inchi):
    match = re.search(r"/s([^/]+)", inchi)
    return match.group(1) if match else None


def has_only_absolute_stereo(inchi):
    """/s1, or a missing /s layer, is absolute. /s2 and /s3 are not compared."""
    s_layer = extract_s_layer(inchi)
    if s_layer is None:
        return True
    parts = [part for part in s_layer.split(";") if part != ""]
    return bool(parts) and all(part == "1" for part in parts)


def parse_t_signs(t_layer):
    """(atom, sign) pairs, or None when /t is not one simple sign list."""
    if not t_layer or ";" in t_layer:
        return None
    signs = []
    for token in t_layer.split(","):
        token = token.strip()
        if not token:
            continue
        match = re.fullmatch(r"(\d+)([+-])", token)
        if not match:
            return None
        signs.append((int(match.group(1)), match.group(2)))
    return signs or None

def normalized_sign_map(inchi):
    """Tetrahedral signs after /m. /m1 flips every sign; /m0 or a missing /m does not."""
    signs = parse_t_signs(extract_t_layer(inchi))
    if signs is None:
        return None
    m_layer = extract_m_layer(inchi)
    if m_layer not in (None, "0", "1"):
        return None
    if m_layer == "1":
        signs = [(atom, "-" if sign == "+" else "+") for atom, sign in signs]
    return dict(signs)


def normalized_diff_count(inchi_a, inchi_b):
    """Centers that differ after /m, or None when the atom sets cannot be compared."""
    signs_a = normalized_sign_map(inchi_a)
    signs_b = normalized_sign_map(inchi_b)
    if signs_a is None or signs_b is None or set(signs_a) != set(signs_b):
        return None
    return sum(1 for atom in signs_a if signs_a[atom] != signs_b[atom])

def one_center_links(reps):
    """Indexes linked by exactly one center, and those link pairs."""
    links = []
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if normalized_diff_count(reps[i]["inchi"], reps[j]["inchi"]) == 1:
                links.append((i, j))

    parent = list(range(len(reps)))

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    for left, right in links:
        root_left, root_right = find(left), find(right)
        if root_left != root_right:
            parent[root_right] = root_left

    components = defaultdict(list)
    for index in range(len(reps)):
        components[find(index)].append(index)

    grouped = []
    for members in components.values():
        if len(members) < 2:
            continue
        root = find(members[0])
        component_links = [(left, right) for left, right in links if find(left) == root]
        grouped.append((members, component_links))
    return grouped

def collect_flip_groups(inchi_dict):
    """One group per connectivity. One center is an enantiomer; more centers are an epimer."""
    print("\n=== Collecting one-chiral-flip groups ===")
    by_connectivity = defaultdict(list)
    no_stereo = undefined = 0
    for key, inchi in inchi_dict.items():
        if "/t" not in inchi:
            no_stereo += 1
            continue
        t_layer = extract_t_layer(inchi)
        if t_layer and "?" in t_layer:
            undefined += 1
            continue
        by_connectivity[inchi.split("/t")[0]].append((key, inchi))

    groups = []
    for members in by_connectivity.values():
        by_inchi = defaultdict(list)
        for key, inchi in members:
            by_inchi[inchi].append(key)
        if len(by_inchi) < 2:
            continue
        if not all(has_only_absolute_stereo(inchi) for inchi in by_inchi):
            continue

        reps = []
        comparable = True
        for inchi, keys in by_inchi.items():
            signs = normalized_sign_map(inchi)
            if signs is None:
                comparable = False
                break
            reps.append({"inchi": inchi, "keys": keys, "n_centers": len(signs)})
        if not comparable:
            continue

        linked = one_center_links(reps)
        if not linked:
            continue

        member_indexes = []
        link_indexes = []
        for component, links in linked:
            member_indexes.extend(component)
            link_indexes.extend(links)
        group_members = []
        for index in member_indexes:
            for key in reps[index]["keys"]:
                group_members.append((key, reps[index]["inchi"]))
        groups.append(
            {
                "members": group_members,
                "links": [(reps[a]["inchi"], reps[b]["inchi"]) for a, b in link_indexes],
                "center_counts": {
                    reps[index]["inchi"]: reps[index]["n_centers"] for index in member_indexes
                },
            }
        )

    print(f"One-chiral-flip groups: {len(groups)}")
    return groups, no_stereo, undefined, len(inchi_dict) - no_stereo - undefined

def sorted_groups(groups):
    return sorted(groups, key=lambda group: sorted(key for key, _ in group["members"])[0])

def epimer_tags_for(group):
    """S numbers are stereoisomers. E numbers are one-center links: S2E1, or S1E1;S1E2."""
    counts = group["center_counts"]
    inchis = sorted(
        inchi for inchi in {member_inchi for _key, member_inchi in group["members"]} if counts[inchi] > 1
    )
    structure_ids = {inchi: f"S{index}" for index, inchi in enumerate(inchis, start=1)}
    epimer_inchis = set(inchis)

    pairs = []
    seen = set()
    for inchi_a, inchi_b in group["links"]:
        if inchi_a not in epimer_inchis or inchi_b not in epimer_inchis:
            continue
        pair = tuple(sorted((inchi_a, inchi_b)))
        if pair not in seen:
            seen.add(pair)
            pairs.append(pair)
    pairs.sort()

    pieces = defaultdict(list)
    for index, (inchi_a, inchi_b) in enumerate(pairs, start=1):
        pieces[inchi_a].append(f"{structure_ids[inchi_a]}E{index}")
        pieces[inchi_b].append(f"{structure_ids[inchi_b]}E{index}")
    return {
        inchi: ";".join(pieces[inchi]) if pieces[inchi] else structure_ids[inchi]
        for inchi in structure_ids
    }

def m_tag(inchi):
    m_layer = extract_m_layer(inchi)
    if m_layer in ("0", "1"):
        return f"m{m_layer}"
    return ""

def write_pairs(groups, out_path):
    ordered = sorted_groups(groups)
    with open(out_path, "w") as handle:
        for index, group in enumerate(ordered):
            members = sorted(group["members"])
            handle.write(f"Group representative: {members[0][0]}\n")
            handle.write(f"Number of entries in group: {len(members)}\n")
            epimer_tags = epimer_tags_for(group)
            for key, inchi in members:
                if group["center_counts"][inchi] > 1:
                    tag, kind = epimer_tags.get(inchi, ""), "epimer"
                else:
                    tag, kind = m_tag(inchi), "enantiomer"
                handle.write(f"{key}\t{inchi}\t{tag}\t{kind}\n")
            if index != len(ordered) - 1:
                handle.write("\n")
    print(f"One-chiral-flip groups written: {len(groups)} -> {out_path}")

def write_pair_sdf(groups, mol_lookup, out_path):
    entries = []
    seen = set()
    for group in sorted_groups(groups):
        for key, inchi in sorted(group["members"]):
            if key not in seen:
                seen.add(key)
                entries.append((key, inchi))
    write_structures(entries, mol_lookup, out_path, label="One-chiral-flip structures")

def write_representative_sdf(groups, mol_lookup, out_path):
    entries = []
    props = {}
    for group in sorted_groups(groups):
        members = dict(sorted(group["members"]))
        if not members:
            continue
        rep_key = sorted(members)[0]
        entries.append((rep_key, members[rep_key]))
        props[rep_key] = {"group_size": len(members)}
    write_structures(
        entries, mol_lookup, out_path, key_props=props, label="One-chiral-flip representatives"
    )

def write_summary(total, no_stereo, undefined, processed, groups, seconds):
    enantiomer = epimer = 0
    for group in groups:
        for _key, inchi in group["members"]:
            if group["center_counts"][inchi] > 1:
                epimer += 1
            else:
                enantiomer += 1

    def share(count):
        return "0.00%" if total == 0 else f"{count / total * 100:.2f}%"

    lines = [
        "=== Chiral Compound Classification Summary ===",
        "",
        f"Total entries: {total}",
        f"Entries without stereochemistry: {no_stereo}, {share(no_stereo)}",
        f"Entries with undefined stereo: {undefined}, {share(undefined)}",
        f"Entries processed for grouping: {processed}, {share(processed)}",
        "",
        f"One-chiral-flip groups: {len(groups)} ({enantiomer + epimer} entries)",
        f"Enantiomer entries: {enantiomer}",
        f"Epimer entries: {epimer}",
        "",
        f"Total script execution time: {timedelta(seconds=int(seconds))}",
    ]
    print("\n=== Summary ===")
    for line in lines:
        print(line)
    summary_path = os.path.join(output_dir, "summary.txt")
    with open(summary_path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print(f"\nSummary written to: {summary_path}")


def main():
    start_time = time.time()
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(sdf_output_dir, exist_ok=True)
    print(f"Output directory: {output_dir}")
    print(f"SDF output directory: {sdf_output_dir}")

    mol_lookup = load_mol_lookup(sdf_path)
    print("Loading InChI dictionary...")
    with open(inchi_path, "r") as handle:
        inchi_dict = json.load(handle)
    print(f"Total entries: {len(inchi_dict)}")

    groups, no_stereo, undefined, processed = collect_flip_groups(inchi_dict)
    print("\n=== Writing results ===")
    write_pairs(groups, paths.ONE_CHIRAL_FLIP_PAIRS_TXT)
    write_pair_sdf(groups, mol_lookup, paths.ONE_CHIRAL_FLIP_PAIR_STRUCTURE_SDF)
    write_representative_sdf(groups, mol_lookup, paths.ONE_CHIRAL_FLIP_PAIR_REPRESENTATIVE_SDF)
    write_summary(
        len(inchi_dict),
        no_stereo,
        undefined,
        processed,
        groups,
        time.time() - start_time,
    )


if __name__ == "__main__":
    main()
