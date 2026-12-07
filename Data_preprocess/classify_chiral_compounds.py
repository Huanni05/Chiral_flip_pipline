import json
import re
import os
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
    suppl = Chem.SDMolSupplier(sdf_file, removeHs=False)
    lookup = {}
    for mol in suppl:
        if mol is None:
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else None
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
    return out_path


def extract_t_layer(inchi):
    t_match = re.search(r'/t([^/]+)', inchi)
    return t_match.group(1) if t_match else None


def extract_m_layer(inchi):
    m_match = re.search(r'/m([^/]+)', inchi)
    return m_match.group(1) if m_match else None


def get_base_structure(inchi):
    return inchi.split('/t')[0]


def filter_entries(inchi_dict):
    no_stereo_count = 0
    undefined_stereo_entries = []
    remaining_entries = {}

    print("\n=== Step 1: Filtering entries ===")
    for key, inchi in inchi_dict.items():
        if '/t' not in inchi:
            no_stereo_count += 1
            continue
        t_layer = extract_t_layer(inchi)
        if t_layer and '?' in t_layer:
            undefined_stereo_entries.append((key, inchi))
            continue
        remaining_entries[key] = inchi
    
    print(f"Entries without stereochemistry: {no_stereo_count}")
    print(f"Entries with undefined stereo: {len(undefined_stereo_entries)}")
    print(f"Entries remaining for grouping: {len(remaining_entries)}")
    
    return no_stereo_count, undefined_stereo_entries, remaining_entries


def group_by_structure(remaining_entries):
    print("\n=== Step 2: Grouping by structure ===")
    structure_groups = defaultdict(list)
    
    for key, inchi in remaining_entries.items():
        base_structure = get_base_structure(inchi)
        structure_groups[base_structure].append((key, inchi))
    
    print(f"Number of structure groups: {len(structure_groups)}")
    return structure_groups


def extract_s_layer(inchi):
    s_match = re.search(r'/s([^/]+)', inchi)
    return s_match.group(1) if s_match else None


def has_only_absolute_stereo(inchi):
    """/s1, or a missing /s layer, is absolute. /s2 and /s3 are not compared."""
    s_layer = extract_s_layer(inchi)
    if s_layer is None:
        return True
    parts = [part for part in s_layer.split(';') if part != '']
    return bool(parts) and all(part == '1' for part in parts)


def parse_t_signs(t_layer):
    """(atom, sign) pairs, or None when /t is not one simple sign list."""
    if not t_layer or ';' in t_layer:
        return None
    signs = []
    for token in t_layer.split(','):
        token = token.strip()
        if not token:
            continue
        match = re.fullmatch(r'(\d+)([+-])', token)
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
    if m_layer not in (None, '0', '1'):
        return None
    if m_layer == '1':
        signs = [(atom, '-' if sign == '+' else '+') for atom, sign in signs]
    return dict(signs)


def normalized_diff_count(inchi_a, inchi_b):
    """Centers that differ after /m, or None when the atom sets cannot be compared."""
    signs_a = normalized_sign_map(inchi_a)
    signs_b = normalized_sign_map(inchi_b)
    if signs_a is None or signs_b is None or set(signs_a) != set(signs_b):
        return None
    return sum(1 for atom in signs_a if signs_a[atom] != signs_b[atom])


def center_count(inchi):
    signs = normalized_sign_map(inchi)
    if signs is None:
        return None
    return len(signs)


def _new_result():
    return {
        "identical": [],
        "one_center_enantiomer_groups": [],
        "epimer_groups": [],
        "multi_center_enantiomer_groups": [],
        "other_diastereomer_groups": [],
        "non_absolute_groups": [],
        "unparsed_groups": [],
    }


def _member_record(reps, member_indexes, links):
    members = []
    for index in member_indexes:
        rep = reps[index]
        for key in rep["keys"]:
            members.append((key, rep["inchi"]))
    return {
        "members": members,
        "links": [(reps[a]["inchi"], reps[b]["inchi"]) for a, b in links],
    }


def _classify_distinct_reps(reps):
    """One-center differences are links. A full sign flip is a mirror pair.

    Unequal stereocenter sets are left unlinked and become diastereomers.
    """
    link_set = set()
    mirror_pairs = set()
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            diff = normalized_diff_count(reps[i]["inchi"], reps[j]["inchi"])
            if diff is None:
                # Different stereocenter sets: diastereomers, no link.
                continue
            n_centers = reps[i]["n_centers"]
            if diff == 1:
                link_set.add((i, j))
            elif n_centers >= 2 and diff == n_centers:
                mirror_pairs.add((i, j))

    parent = list(range(len(reps)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        root_a, root_b = find(a), find(b)
        if root_a != root_b:
            parent[root_b] = root_a

    for a, b in link_set:
        union(a, b)

    components = defaultdict(list)
    for i in range(len(reps)):
        components[find(i)].append(i)

    linked_groups = []
    leftovers = []
    for members in components.values():
        if len(members) == 1:
            leftovers.append(members[0])
        else:
            root = find(members[0])
            component_links = [(a, b) for a, b in link_set if find(a) == root]
            linked_groups.append((members, component_links))

    return linked_groups, leftovers, mirror_pairs


def classify_structure_groups(structure_groups):
    """Identical, one-center enantiomer, epimer, mirror pair, or other diastereomer."""
    print("\n=== Step 3: Classifying within groups ===")
    result = _new_result()
    compared = 0

    for group in structure_groups.values():
        by_inchi = defaultdict(list)
        for key, inchi in group:
            by_inchi[inchi].append(key)

        if len(by_inchi) == 1:
            result["identical"].extend(group)
            continue

        if not all(has_only_absolute_stereo(inchi) for inchi in by_inchi):
            result["non_absolute_groups"].append({"members": list(group)})
            continue

        reps = []
        unparsed = False
        for inchi, keys in by_inchi.items():
            n_centers = center_count(inchi)
            if n_centers is None:
                unparsed = True
                break
            reps.append({"inchi": inchi, "keys": keys, "n_centers": n_centers})
        if unparsed:
            result["unparsed_groups"].append({"members": list(group)})
            continue

        compared += 1
        if compared % 500 == 0:
            print(f"Compared {compared} stereoisomer groups...")

        linked_groups, leftovers, mirror_pairs = _classify_distinct_reps(reps)

        for members, links in linked_groups:
            n_centers = max(reps[i]["n_centers"] for i in members)
            record = _member_record(reps, members, links)
            if n_centers <= 1:
                result["one_center_enantiomer_groups"].append(record)
            else:
                record["n_centers"] = n_centers
                result["epimer_groups"].append(record)

        if not leftovers:
            continue

        paired = set()
        for a, b in sorted(mirror_pairs):
            if a in leftovers and b in leftovers and a not in paired and b not in paired:
                paired.update((a, b))
                record = _member_record(reps, [a, b], [(a, b)])
                result["multi_center_enantiomer_groups"].append(record)

        remaining = [i for i in leftovers if i not in paired]
        if remaining:
            result["other_diastereomer_groups"].append(
                _member_record(reps, remaining, [])
            )

    print(f"Identical entries: {len(result['identical'])}")
    print(f"One-chiral-center enantiomer groups: {len(result['one_center_enantiomer_groups'])}")
    print(f"Epimer groups: {len(result['epimer_groups'])}")
    print(f"Multi-center enantiomer groups: {len(result['multi_center_enantiomer_groups'])}")
    print(f"Other diastereomer groups: {len(result['other_diastereomer_groups'])}")
    print(f"Non-absolute stereo groups: {len(result['non_absolute_groups'])}")
    print(f"Groups with stereo layers that could not be compared: {len(result['unparsed_groups'])}")
    return result


def write_undefined_stereo(undefined_stereo_entries, output_dir):
    undefined_stereo_path = os.path.join(output_dir, 'undefined_stereo.txt')
    with open(undefined_stereo_path, 'w') as f:
        for key, inchi in undefined_stereo_entries:
            f.write(f"{key}\t{inchi}\n")


def _sorted_groups(groups):
    def rep_key(group):
        keys = [key for key, _ in group["members"]]
        return sorted(keys)[0] if keys else ""
    return sorted(groups, key=rep_key)


def expand_inchi_links(group):
    """Expand each InChI link to every ligand key of those InChIs."""
    keys_by_inchi = defaultdict(list)
    for key, inchi in group["members"]:
        keys_by_inchi[inchi].append(key)
    pairs = []
    seen = set()
    for inchi_a, inchi_b in group["links"]:
        if inchi_a > inchi_b:
            inchi_a, inchi_b = inchi_b, inchi_a
        for key_a in sorted(keys_by_inchi.get(inchi_a, [])):
            for key_b in sorted(keys_by_inchi.get(inchi_b, [])):
                pair_key = (key_a, key_b)
                if pair_key in seen:
                    continue
                seen.add(pair_key)
                pairs.append((key_a, inchi_a, key_b, inchi_b))
    return pairs


def write_pair_groups(groups, out_path, label):
    """Two lines per ligand-key pair, with a blank line between pairs."""
    written = 0
    with open(out_path, 'w') as handle:
        for group in _sorted_groups(groups):
            for key_a, inchi_a, key_b, inchi_b in expand_inchi_links(group):
                handle.write(f"{key_a}\t{inchi_a}\n")
                handle.write(f"{key_b}\t{inchi_b}\n")
                handle.write("\n")
                written += 1
    print(f"{label} pairs written: {written} -> {out_path}")


def epimer_pair_labels(group):
    """Each stereoisomer is En. Each pair adds Pn: E2P1, or E1P1;E1P2."""
    inchis = sorted({inchi for _key, inchi in group["members"]})
    structure_ids = {inchi: f"E{index}" for index, inchi in enumerate(inchis, start=1)}

    ordered_pairs = []
    seen = set()
    for inchi_a, inchi_b in group["links"]:
        pair = tuple(sorted((inchi_a, inchi_b)))
        if pair in seen:
            continue
        seen.add(pair)
        ordered_pairs.append(pair)
    ordered_pairs.sort()

    pieces = defaultdict(list)
    for index, (inchi_a, inchi_b) in enumerate(ordered_pairs, start=1):
        pair_tag = f"P{index}"
        pieces[inchi_a].append(f"{structure_ids[inchi_a]}{pair_tag}")
        pieces[inchi_b].append(f"{structure_ids[inchi_b]}{pair_tag}")

    labels = {}
    for inchi, structure_id in structure_ids.items():
        if pieces[inchi]:
            labels[inchi] = ";".join(pieces[inchi])
        else:
            labels[inchi] = structure_id
    return labels


def _m_tag(inchi):
    m_layer = extract_m_layer(inchi)
    if m_layer in ("0", "1"):
        return f"m{m_layer}"
    return ""


def _entry_line(key, inchi, tag):
    if tag:
        return f"{key}\t{inchi}\t{tag}\n"
    return f"{key}\t{inchi}\n"


def write_stereo_groups(groups, out_path, label, with_center_count=False):
    """Group header, then each ligand. Enantiomers are tagged m0/m1; epimers E1P1."""
    ordered = _sorted_groups(groups)
    with open(out_path, 'w') as handle:
        for index, group in enumerate(ordered):
            members = sorted(group["members"])
            handle.write(f"Group representative: {members[0][0]}\n")
            handle.write(f"Number of entries in group: {len(members)}\n")
            labels = epimer_pair_labels(group) if with_center_count else None
            if with_center_count:
                handle.write(f"Number of chiral center: {group['n_centers']}\n")
            for key, inchi in members:
                if labels is None:
                    tag = _m_tag(inchi)
                else:
                    tag = labels.get(inchi, "")
                handle.write(_entry_line(key, inchi, tag))
            if index != len(ordered) - 1:
                handle.write("\n")
    print(f"{label} groups written: {len(groups)} -> {out_path}")


def write_member_groups(groups, out_path, label):
    with open(out_path, 'w') as handle:
        ordered = _sorted_groups(groups)
        for index, group in enumerate(ordered):
            for key, inchi in sorted(group["members"]):
                handle.write(f"{key}\t{inchi}\n")
            if index != len(ordered) - 1:
                handle.write("\n")
    print(f"{label} groups written: {len(groups)} -> {out_path}")


def write_group_structures(groups, mol_lookup, out_path, label):
    entries = []
    seen = set()
    for group in _sorted_groups(groups):
        for key, inchi in sorted(group["members"]):
            if key in seen:
                continue
            seen.add(key)
            entries.append((key, inchi))
    return write_structures(entries, mol_lookup, out_path, label=label)


def write_representatives(groups, txt_path, sdf_path, mol_lookup, label):
    """One structure per group: the lexicographically first ligand key."""
    rep_entries = []
    rep_props = {}
    with open(txt_path, 'w') as handle:
        for group in _sorted_groups(groups):
            members = dict(sorted(group["members"]))
            if not members:
                continue
            rep_key = sorted(members)[0]
            rep_inchi = members[rep_key]
            group_size = len(members)
            handle.write(f"Group representative: {rep_key}\n")
            handle.write(f"Number of entries in group: {group_size}\n")
            handle.write(f"InChI: {rep_inchi}\n")
            handle.write("\n")
            rep_entries.append((rep_key, rep_inchi))
            props = {"group_size": group_size}
            if "n_centers" in group:
                props["number of chiral center"] = group["n_centers"]
            rep_props[rep_key] = props
    write_structures(
        rep_entries, mol_lookup, sdf_path, key_props=rep_props, label=label
    )


def write_identical_entries(identical_entries, output_dir):
    identical_path = os.path.join(output_dir, 'identical.txt')
    with open(identical_path, 'w') as handle:
        for key, inchi in identical_entries:
            handle.write(f"{key}\t{inchi}\n")


def _entry_count(groups):
    return sum(len(group["members"]) for group in groups)


def write_summary(inchi_dict, no_stereo_count, undefined_stereo_entries,
                remaining_entries, classification, execution_time, output_dir):
    print("\n=== Summary ===")

    readable_time = str(timedelta(seconds=int(execution_time)))
    total = len(inchi_dict)
    one_center_entries = _entry_count(classification["one_center_enantiomer_groups"])
    epimer_entries = _entry_count(classification["epimer_groups"])
    multi_entries = _entry_count(classification["multi_center_enantiomer_groups"])
    other_entries = _entry_count(classification["other_diastereomer_groups"])
    non_absolute_entries = _entry_count(classification["non_absolute_groups"])
    unparsed_entries = _entry_count(classification["unparsed_groups"])

    def share(count):
        if total == 0:
            return "0.00%"
        return f"{count / total * 100:.2f}%"

    summary_lines = [
        "=== Chiral Compound Classification Summary ===",
        "",
        f"Total entries: {total}",
        f"Entries without stereochemistry: {no_stereo_count}, {share(no_stereo_count)}",
        f"Entries with undefined stereo: {len(undefined_stereo_entries)}, {share(len(undefined_stereo_entries))}",
        f"Entries processed for grouping: {len(remaining_entries)}, {share(len(remaining_entries))}",
        "",
        f"Identical entries: {len(classification['identical'])}",
        f"One-chiral-center enantiomer groups: {len(classification['one_center_enantiomer_groups'])} ({one_center_entries} entries)",
        f"Epimer groups: {len(classification['epimer_groups'])} ({epimer_entries} entries)",
        f"Multi-center enantiomer groups: {len(classification['multi_center_enantiomer_groups'])} ({multi_entries} entries)",
        f"Other diastereomer groups: {len(classification['other_diastereomer_groups'])} ({other_entries} entries)",
        f"Non-absolute stereo groups: {len(classification['non_absolute_groups'])} ({non_absolute_entries} entries)",
        f"Groups with stereo layers that could not be compared: {len(classification['unparsed_groups'])} ({unparsed_entries} entries)",
        "",
        f"Total script execution time: {readable_time}",
    ]

    for line in summary_lines:
        print(line)

    summary_path = os.path.join(output_dir, 'summary.txt')
    with open(summary_path, 'w') as handle:
        handle.write("\n".join(summary_lines))
        handle.write("\n")

    print(f"\nSummary written to: {summary_path}")


def main():
    start_time = time.time()
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(sdf_output_dir, exist_ok=True)
    print(f"Output directory: {output_dir}")
    print(f"SDF output directory: {sdf_output_dir}")

    # SDF is used only to copy structures into the output files.
    # Stereochemistry comes from the InChI dictionary written by step 1.1b.
    mol_lookup = load_mol_lookup(sdf_path)
    
    # Load the InChI dictionary
    print("Loading InChI dictionary...")
    with open(inchi_path, 'r') as f:
        inchi_dict = json.load(f)
    
    print(f"Total entries: {len(inchi_dict)}")
    
    # Step 1: Filter entries
    no_stereo_count, undefined_stereo_entries, remaining_entries = filter_entries(inchi_dict)
    
    write_undefined_stereo(undefined_stereo_entries, output_dir)

    # Step 2: Group by structure
    structure_groups = group_by_structure(remaining_entries)
    
    # Step 3: Classify within groups by single-center links
    classification = classify_structure_groups(structure_groups)

    # Step 4: Write results
    print("\n=== Step 4: Writing results ===")

    write_identical_entries(classification["identical"], output_dir)
    write_structures(
        classification["identical"],
        mol_lookup,
        os.path.join(sdf_output_dir, "identical_structure.sdf"),
        label="Identical structures",
    )

    one_center_groups = classification["one_center_enantiomer_groups"]
    write_stereo_groups(one_center_groups, paths.ENANTIOMERS_TXT, "One-chiral-center enantiomer")
    write_group_structures(
        one_center_groups,
        mol_lookup,
        paths.ENANTIOMER_STRUCTURE_SDF,
        "One-chiral-center enantiomer structures",
    )
    write_representatives(
        one_center_groups,
        os.path.join(output_dir, "one_chiral_center_enantiomer_representative.txt"),
        paths.ENANTIOMER_REPRESENTATIVE_SDF,
        mol_lookup,
        "One-chiral-center enantiomer representatives",
    )

    epimer_groups = classification["epimer_groups"]
    write_stereo_groups(epimer_groups, os.path.join(output_dir, "epimers.txt"), "Epimer", with_center_count=True)
    write_group_structures(
        epimer_groups,
        mol_lookup,
        os.path.join(sdf_output_dir, "epimer_structure.sdf"),
        "Epimer structures",
    )
    write_representatives(
        epimer_groups,
        os.path.join(output_dir, "epimer_representative.txt"),
        os.path.join(sdf_output_dir, "epimer_representative.sdf"),
        mol_lookup,
        "Epimer representatives",
    )

    multi_groups = classification["multi_center_enantiomer_groups"]
    write_pair_groups(
        multi_groups,
        os.path.join(output_dir, "multi_center_enantiomers.txt"),
        "Multi-center enantiomer",
    )
    write_group_structures(
        multi_groups,
        mol_lookup,
        os.path.join(sdf_output_dir, "multi_center_enantiomer_structure.sdf"),
        "Multi-center enantiomer structures",
    )

    other_groups = classification["other_diastereomer_groups"]
    write_member_groups(
        other_groups,
        os.path.join(output_dir, "other_diastereomers.txt"),
        "Other diastereomer",
    )
    write_group_structures(
        other_groups,
        mol_lookup,
        os.path.join(sdf_output_dir, "other_diastereomer_structure.sdf"),
        "Other diastereomer structures",
    )

    if classification["non_absolute_groups"]:
        write_member_groups(
            classification["non_absolute_groups"],
            os.path.join(output_dir, "non_absolute_stereo.txt"),
            "Non-absolute stereo",
        )
    if classification["unparsed_groups"]:
        write_member_groups(
            classification["unparsed_groups"],
            os.path.join(output_dir, "unparsed_stereo.txt"),
            "Unparsed stereo",
        )

    end_time = time.time()
    execution_time = end_time - start_time

    write_summary(
        inchi_dict, no_stereo_count, undefined_stereo_entries, remaining_entries,
        classification, execution_time, output_dir
    )


if __name__ == "__main__":
    main()