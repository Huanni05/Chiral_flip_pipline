#!/usr/bin/env python3
"""
Maestro property editing for aligned enantiomer structures.

1. Convert aligned PDBs to MAE format (Schrödinger structconvert).
2. Assign Maestro user properties from the paired-enantiomer group CSVs.

   Properties written:
   - s_user_ID: ``{uniprot_id}_{identifier}_{m_layer}`` from the group CSV
     rows for this group, PDB, and chain. The UniProt field is kept whole,
     including commas when several accessions are listed.
    - s_user_group: group token + InChI hash from the aligned filename
    - s_user_previous_category: ``category_manual_check`` for matching
        instance ids in the manual-curation table, or ``new_entries``
    - s_user_EDIAm: EDIAm from ``Data/EDIA_analysis/user_id_ediam.csv`` for
        each ligand in ``s_user_ID``. An entry whose title is only a PDB code
        is left empty. Run ``EDIA_analysis/lookup_edia_scores.py`` before this script.
"""

from __future__ import annotations

import argparse
import ast
import csv
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

_MAESTRO_PROPERTY_DIR = Path(__file__).resolve().parent
if str(_MAESTRO_PROPERTY_DIR) not in sys.path:
    sys.path.insert(0, str(_MAESTRO_PROPERTY_DIR))

import paths

_PREVIOUS_CATEGORY_KEY = "s_user_previous_category"
_NEW_ENTRIES_CATEGORY = "new_entries"
_EDIAM_KEY = "s_user_EDIAm"
_NO_EDIA_ROW = "no matching ligand"


@dataclass(frozen=True)
class StructureIdentity:
    """Parsed structure identity. ``uniprot_id`` holds the short ``group_id`` token."""

    uniprot_id: str
    inchi_hash: str
    pdb_id: str
    chain_id: str

    @property
    def group_id(self) -> str:
        return f"{self.uniprot_id}_{self.inchi_hash}"

    @property
    def has_group_token(self) -> bool:
        return bool(self.uniprot_id and self.inchi_hash)

    @property
    def is_pdb_only(self) -> bool:
        return bool(self.pdb_id) and not self.has_group_token


def normalize_structure_stem(name: str) -> str:
    """Return basename without extension and without leading ``rot-``."""
    base = Path(name).name
    for ext in (".mae", ".pdb"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    if base.startswith("rot-"):
        base = base[4:]
    return base


def is_prepped_copied_stem(stem: str) -> bool:
    parts = stem.split("_")
    return len(parts) >= 3 and parts[1] == "prepped" and parts[2] == "copied"


def is_reference_prepped_stem(stem: str) -> bool:
    parts = stem.split("_")
    return len(parts) >= 2 and parts[1] == "prepped" and not is_prepped_copied_stem(stem)


def parse_structure_name(name: str) -> StructureIdentity | None:
    """
    Parse aligned structure names such as:

    - ``<group_id>_<inchi>_<pdb>_chain_<chain>``
    - ``<group_id>_<inchi>_<pdb>_chain_<chain>_copied``
    - ``<pdb>_prepped`` / ``rot-<pdb>_prepped`` (reference aligned structure)
    - ``<pdb>_prepped_copied`` (whole prepped protein copy)
    """
    base = normalize_structure_stem(name)
    if base.endswith("_copied") and not is_prepped_copied_stem(base):
        base = base[: -len("_copied")]

    parts = base.split("_")

    if len(parts) >= 5 and parts[3] == "chain":
        return StructureIdentity(
            uniprot_id=parts[0],
            inchi_hash=parts[1],
            pdb_id=parts[2],
            chain_id=parts[4],
        )
    if len(parts) >= 2 and parts[1] == "prepped":
        return StructureIdentity(
            uniprot_id="",
            inchi_hash="",
            pdb_id=parts[0],
            chain_id="",
        )
    return None


def is_chain_copied_stem(stem: str) -> bool:
    """True for per-chain copies such as ``g000612_..._9fa6_chain_A_copied``."""
    return stem.endswith("_copied") and not is_prepped_copied_stem(stem)


def find_sibling_stems_for_pdb_only(
    structure_name: str,
    aligned_dir: Path,
) -> list[str]:
    """
    Find aligned structure stems that share a PDB ID with a reference / copied file.

    ``rot-<pdb>_prepped`` matches per-chain aligned files without ``_copied``.
    ``<pdb>_prepped_copied`` matches per-chain ``*_copied`` files. When none
    exist, it uses the non-copied ``rot-`` chain files for the same PDB.
    """
    identity = parse_structure_name(structure_name)
    if identity is None or identity.has_group_token:
        return []

    query_stem = normalize_structure_stem(structure_name)
    pdb_key = identity.pdb_id.lower()
    query_is_prepped_copied = is_prepped_copied_stem(query_stem)
    query_is_reference_prepped = is_reference_prepped_stem(query_stem)
    if not query_is_prepped_copied and not query_is_reference_prepped:
        return []

    copied_matches: list[str] = []
    chain_matches: list[str] = []
    for path in sorted(aligned_dir.glob("*.pdb")):
        sibling_stem = path.stem
        if sibling_stem == Path(structure_name).stem:
            continue
        sibling_identity = parse_structure_name(path.name)
        if sibling_identity is None or not sibling_identity.has_group_token:
            continue
        if sibling_identity.pdb_id.lower() != pdb_key:
            continue

        if is_chain_copied_stem(sibling_stem):
            copied_matches.append(sibling_stem)
        else:
            chain_matches.append(sibling_stem)

    if query_is_prepped_copied:
        return copied_matches or chain_matches
    return chain_matches


# group token, inchi hash, pdb id (lower), chain id
GroupStructureKey = tuple[str, str, str, str]

_GROUP_CSV_COLUMNS = (
    "group_id",
    "identifier",
    "pdb_id",
    "chain_id",
    "m_layer",
    "uniprot_id",
    "inchi_hash",
)


def load_user_ids_by_group(paired_dir: Path) -> dict[GroupStructureKey, list[str]]:
    """
    Index ``{uniprot_id}_{identifier}_{m_layer}`` by group, InChI hash, PDB, and chain.

    Only enantiomer rows in ``one_chiral_flip_groups/*.csv`` are included. PDB ids are
    matched case-insensitively. Row order is kept and duplicate ids are dropped.
    """
    if not paired_dir.is_dir():
        raise FileNotFoundError(f"Paired enantiomer directory not found: {paired_dir}")

    csv_paths = sorted(paired_dir.glob("*.csv"))
    if not csv_paths:
        raise FileNotFoundError(f"No group CSV files found in {paired_dir}")

    by_key: dict[GroupStructureKey, list[str]] = {}
    n_skipped = 0
    for csv_path in csv_paths:
        with csv_path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            missing = [name for name in _GROUP_CSV_COLUMNS if name not in fieldnames]
            if missing:
                print(
                    f"[WARNING] Skipping {csv_path.name}: missing columns {missing}"
                )
                continue
            for row in reader:
                if (row.get("pair_type") or "enantiomer").strip() == "epimer":
                    continue
                group_id = (row.get("group_id") or "").strip()
                inchi_hash = (row.get("inchi_hash") or "").strip()
                pdb_id = (row.get("pdb_id") or "").strip().lower()
                chain_id = (row.get("chain_id") or "").strip()
                identifier = (row.get("identifier") or "").strip()
                m_layer = (row.get("m_layer") or "").strip()
                uniprot_id = (row.get("uniprot_id") or "").strip()
                if not all((group_id, inchi_hash, pdb_id, chain_id, identifier, uniprot_id)):
                    n_skipped += 1
                    continue
                user_id = f"{uniprot_id}_{identifier}"
                if m_layer:
                    user_id = f"{user_id}_{m_layer}"
                key = (group_id, inchi_hash, pdb_id, chain_id)
                bucket = by_key.setdefault(key, [])
                if user_id not in bucket:
                    bucket.append(user_id)
    if n_skipped:
        print(f"[WARNING] Skipped {n_skipped} group CSV row(s) with missing fields")
    return by_key


def load_previous_category_by_id(category_file: Path) -> dict[str, str]:
    """
    Map each curated instance id to ``category_manual_check``.

    The file is tab-separated. ``ID`` cells are Python lists of instance ids.
    Cells that are not lists, such as ``original protein structure``, are skipped.
    """
    if not category_file.is_file():
        raise FileNotFoundError(f"Previous-category file not found: {category_file}")

    lookup: dict[str, str] = {}
    n_skipped = 0
    with category_file.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        missing = [name for name in ("ID", "category_manual_check") if name not in fieldnames]
        if missing:
            raise ValueError(
                f"Previous-category file missing columns {missing} in {category_file}"
            )
        for row in reader:
            raw_id = (row.get("ID") or "").strip()
            category = (row.get("category_manual_check") or "").strip()
            if not raw_id or not category:
                n_skipped += 1
                continue
            try:
                parsed = ast.literal_eval(raw_id)
            except (SyntaxError, ValueError):
                n_skipped += 1
                continue
            if not isinstance(parsed, list):
                n_skipped += 1
                continue
            for item in parsed:
                instance_id = str(item).strip()
                if not instance_id:
                    continue
                existing = lookup.get(instance_id)
                if existing is not None and existing != category:
                    print(
                        f"[WARNING] Instance id {instance_id} has categories "
                        f"{existing!r} and {category!r}; keeping {category!r}"
                    )
                lookup[instance_id] = category
    if n_skipped:
        print(f"[INFO] Skipped {n_skipped} curation row(s) without a usable ID list")
    return lookup


def previous_category_for_user_ids(
    user_id_literal: str,
    category_by_id: dict[str, str],
) -> str:
    """
    Category shared by the instance ids in ``s_user_ID``.

    Ids missing from the curation table are ignored. No matches yield
    ``new_entries``. Disagreeing matches are joined in sorted order.
    """
    try:
        parsed = ast.literal_eval(user_id_literal)
    except (SyntaxError, ValueError):
        return _NEW_ENTRIES_CATEGORY
    if not isinstance(parsed, list):
        return _NEW_ENTRIES_CATEGORY

    categories: list[str] = []
    for item in parsed:
        category = category_by_id.get(str(item))
        if category and category not in categories:
            categories.append(category)
    if not categories:
        return _NEW_ENTRIES_CATEGORY
    if len(categories) == 1:
        return categories[0]
    ordered = sorted(categories)
    print(
        f"[WARNING] s_user_ID matches multiple previous categories {ordered}; "
        f"writing {','.join(ordered)!r}"
    )
    return ",".join(ordered)


def _attach_previous_category(
    outputs: list[tuple[str, dict[str, str]]],
    category_by_id: dict[str, str],
) -> list[tuple[str, dict[str, str]]]:
    annotated: list[tuple[str, dict[str, str]]] = []
    for stem, props in outputs:
        props[_PREVIOUS_CATEGORY_KEY] = previous_category_for_user_ids(
            props["s_user_ID"],
            category_by_id,
        )
        annotated.append((stem, props))
    return annotated


def load_ediam_by_user_id(lookup_file: Path) -> dict[str, str]:
    """Load ``user_id -> EDIAm`` written by ``lookup_edia_scores.py``."""
    if not lookup_file.is_file():
        raise FileNotFoundError(
            f"EDIA lookup table not found: {lookup_file}. "
            "Run EDIA_analysis/lookup_edia_scores.py first."
        )
    lookup: dict[str, str] = {}
    with lookup_file.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            user_id = (row.get("user_id") or "").strip()
            if not user_id:
                continue
            lookup[user_id] = (row.get("EDIAm") or "").strip() or _NO_EDIA_ROW
    return lookup


def ediam_for_user_ids(user_id_literal: str, ediam_by_user_id: dict[str, str]) -> str:
    """EDIAm list aligned with the instance ids in ``s_user_ID``."""
    try:
        parsed = ast.literal_eval(user_id_literal)
    except (SyntaxError, ValueError):
        return str([])
    if not isinstance(parsed, list):
        return str([])
    values: list[str] = []
    for item in parsed:
        user_id = str(item)
        ediam = ediam_by_user_id.get(user_id)
        if ediam is None:
            print(f"[WARNING] No EDIAm row for {user_id}")
            ediam = _NO_EDIA_ROW
        values.append(ediam)
    return str(values)


def title_is_pdb_code(title: str) -> bool:
    """True when ``structure.title`` is only a PDB code, such as ``4TYB``."""
    title = str(title).strip()
    return len(title) == 4 and title.isalnum() and title.isupper()


def _attach_ediam(
    outputs: list[tuple[str, dict[str, str]]],
    ediam_by_user_id: dict[str, str],
) -> list[tuple[str, dict[str, str]]]:
    annotated: list[tuple[str, dict[str, str]]] = []
    for stem, props in outputs:
        props[_EDIAM_KEY] = ediam_for_user_ids(props["s_user_ID"], ediam_by_user_id)
        annotated.append((stem, props))
    return annotated


def build_property_values(
    identity: StructureIdentity,
    ids_by_group: dict[GroupStructureKey, list[str]],
) -> dict[str, str] | None:
    """Build Maestro properties for one group-token structure."""
    if not identity.has_group_token:
        return None
    key = (
        identity.uniprot_id,
        identity.inchi_hash,
        identity.pdb_id.lower(),
        identity.chain_id,
    )
    instance_ids = ids_by_group.get(key)
    if not instance_ids:
        print(
            f"[WARNING] No group CSV rows for group {identity.group_id!r}, "
            f"pdb_id={identity.pdb_id!r}, chain_id={identity.chain_id!r}"
        )
        return None
    return {
        "s_user_ID": str(list(instance_ids)),
        "s_user_group": str({identity.group_id}),
    }


def _props_for_sibling_stem(
    stem: str,
    props_by_stem: dict[str, dict[str, str]],
    ids_by_group: dict[GroupStructureKey, list[str]],
) -> dict[str, str] | None:
    cached = props_by_stem.get(stem)
    if cached is not None:
        return cached
    sibling_identity = parse_structure_name(f"{stem}.pdb")
    if sibling_identity is None:
        return None
    return build_property_values(sibling_identity, ids_by_group)


def group_copy_stem(structure_name: str, group_id: str) -> str:
    """
    Name one per-group copy of a shared prepped structure.

    ``rot-<pdb>_prepped`` becomes ``rot-<group_id>_<pdb>_prepped``.
    ``<pdb>_prepped_copied`` becomes ``<group_id>_<pdb>_prepped_copied``.
    A leading ``rot-`` is kept. ``group_id`` is ``g000001_<inchi_hash>``.
    """
    raw = Path(structure_name).name
    for ext in (".mae", ".pdb"):
        if raw.endswith(ext):
            raw = raw[: -len(ext)]
            break
    prefix = ""
    if raw.startswith("rot-"):
        prefix = "rot-"
        raw = raw[len(prefix) :]
    return f"{prefix}{group_id}_{raw}"


def combine_group_properties(props_list: list[dict[str, str]]) -> dict[str, str] | None:
    """Union ``s_user_ID`` values that belong to one group. The group id stays one value."""
    if not props_list:
        return None
    if len(props_list) == 1:
        return props_list[0]

    instance_ids: list[str] = []
    group_keys: set[str] = set()
    for props in props_list:
        for raw_id in ast.literal_eval(props["s_user_ID"]):
            if raw_id not in instance_ids:
                instance_ids.append(raw_id)
        group_keys.update(ast.literal_eval(props["s_user_group"]))
    if not instance_ids:
        return None
    return {
        "s_user_ID": str(instance_ids),
        "s_user_group": str(group_keys),
    }


def _stems_by_group(sibling_stems: list[str]) -> dict[str, list[str]]:
    stems_by_group: dict[str, list[str]] = {}
    for stem in sibling_stems:
        sibling_identity = parse_structure_name(f"{stem}.pdb")
        if sibling_identity is None:
            continue
        stems_by_group.setdefault(sibling_identity.group_id, []).append(stem)
    return stems_by_group


def _props_for_one_group(
    stems: list[str],
    props_by_stem: dict[str, dict[str, str]],
    ids_by_group: dict[GroupStructureKey, list[str]],
    *,
    structure_name: str,
    group_id: str,
    aggregate_chains: bool,
) -> dict[str, str] | None:
    """
    Properties for one group of a prepped structure.

    ``aggregate_chains`` unions every chain in the group. Otherwise several
    chains keep the first sibling, which is the single-group prepped rule.
    """
    if not aggregate_chains:
        first_stem = stems[0]
        if len(stems) > 1:
            print(
                f"[INFO] Multiple aligned-folder siblings for '{structure_name}' "
                f"in group {group_id}; using '{first_stem}'"
            )
        else:
            print(
                f"[INFO] Resolved '{structure_name}' group {group_id} from "
                f"aligned-folder sibling '{first_stem}'"
            )
        sibling_props = _props_for_sibling_stem(
            first_stem,
            props_by_stem,
            ids_by_group,
        )
        if sibling_props is None:
            print(
                f"[WARNING] Sibling '{first_stem}' has no properties for "
                f"'{structure_name}' group {group_id}"
            )
        return sibling_props

    collected: list[dict[str, str]] = []
    for stem in stems:
        stem_props = _props_for_sibling_stem(stem, props_by_stem, ids_by_group)
        if stem_props is not None:
            collected.append(stem_props)
    if not collected:
        print(
            f"[WARNING] No properties for group {group_id} siblings of '{structure_name}'"
        )
        return None
    if len(collected) > 1:
        print(
            f"[INFO] '{structure_name}' group {group_id} combines "
            f"{len(collected)} chain(s)"
        )
    return combine_group_properties(collected)


def property_outputs_for_pdb_only(
    structure_name: str,
    sibling_stems: list[str],
    props_by_stem: dict[str, dict[str, str]],
    ids_by_group: dict[GroupStructureKey, list[str]],
) -> list[tuple[str, dict[str, str]]]:
    """
    Return ``(output_stem, properties)`` for any reference or copied structure.

    Sibling chains are partitioned by group id. One group keeps the original
    stem. Two or more groups each get a copy named
    ``[rot-]<group_id>_<original_stem>``, with the properties of every chain
    in that group. This applies to every PDB, not to a fixed list.
    """
    stems_by_group = _stems_by_group(sibling_stems)
    if not stems_by_group:
        return []

    if len(stems_by_group) == 1:
        group_id, stems = next(iter(stems_by_group.items()))
        props = _props_for_one_group(
            stems,
            props_by_stem,
            ids_by_group,
            structure_name=structure_name,
            group_id=group_id,
            aggregate_chains=False,
        )
        return [(structure_name, props)] if props is not None else []

    print(
        f"[INFO] '{structure_name}' is shared by {len(stems_by_group)} groups; "
        f"writing one MAE per group"
    )
    outputs: list[tuple[str, dict[str, str]]] = []
    for group_id in sorted(stems_by_group):
        props = _props_for_one_group(
            stems_by_group[group_id],
            props_by_stem,
            ids_by_group,
            structure_name=structure_name,
            group_id=group_id,
            aggregate_chains=True,
        )
        if props is None:
            continue
        out_stem = group_copy_stem(structure_name, group_id)
        print(f"[INFO] '{structure_name}' -> '{out_stem}'")
        outputs.append((out_stem, props))
    return outputs


def property_outputs_for_structure(
    structure_name: str,
    ids_by_group: dict[GroupStructureKey, list[str]],
    *,
    aligned_dir: Path | None = None,
    props_by_stem: dict[str, dict[str, str]] | None = None,
    category_by_id: dict[str, str] | None = None,
    ediam_by_user_id: dict[str, str] | None = None,
) -> list[tuple[str, dict[str, str]]]:
    """
    Maestro properties to write for one input MAE.

    Group-token structures yield one output under the original stem.
    A prepped structure whose chains belong to several groups yields one
    output per group.
    """
    identity = parse_structure_name(structure_name)
    if identity is None:
        return []

    cached = props_by_stem if props_by_stem is not None else {}
    if identity.has_group_token:
        props = cached.get(structure_name)
        if props is None:
            props = build_property_values(identity, ids_by_group)
        outputs = [(structure_name, props)] if props is not None else []
    elif aligned_dir is None:
        outputs = []
    else:
        sibling_stems = find_sibling_stems_for_pdb_only(structure_name, aligned_dir)
        if not sibling_stems:
            outputs = []
        else:
            outputs = property_outputs_for_pdb_only(
                structure_name,
                sibling_stems,
                cached,
                ids_by_group,
            )
    if category_by_id is not None:
        outputs = _attach_previous_category(outputs, category_by_id)
    if ediam_by_user_id is not None:
        outputs = _attach_ediam(outputs, ediam_by_user_id)
    return outputs


def compute_properties_for_stem(
    structure_name: str,
    ids_by_group: dict[GroupStructureKey, list[str]],
    *,
    aligned_dir: Path | None = None,
    props_by_stem: dict[str, dict[str, str]] | None = None,
    category_by_id: dict[str, str] | None = None,
    ediam_by_user_id: dict[str, str] | None = None,
) -> dict[str, str] | None:
    """
    Properties for one output that keeps the input stem.

    Group-token structures are resolved from the db-id index by PDB id and
    chain. A prepped structure in a single group inherits that group's
    properties. A prepped structure shared by several groups has no single
    property set; use ``property_outputs_for_structure`` to write one copy
    per group.
    """
    outputs = property_outputs_for_structure(
        structure_name,
        ids_by_group,
        aligned_dir=aligned_dir,
        props_by_stem=props_by_stem,
        category_by_id=category_by_id,
        ediam_by_user_id=ediam_by_user_id,
    )
    if len(outputs) == 1 and outputs[0][0] == structure_name:
        return outputs[0][1]
    return None


def structconvert(pdb_path: Path, mae_path: Path, schrodinger: str) -> None:
    structconvert_bin = os.path.join(schrodinger, "utilities", "structconvert")
    if not os.path.isfile(structconvert_bin):
        raise FileNotFoundError(f"structconvert not found: {structconvert_bin}")
    mae_path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [structconvert_bin, str(pdb_path), str(mae_path)],
        check=True,
    )


def convert_aligned_pdbs(
    aligned_dir: Path,
    converted_dir: Path,
    *,
    schrodinger: str,
    overwrite: bool = False,
) -> tuple[list[Path], int, int]:
    """
    Convert aligned PDBs to MAE.

    Existing ``.mae`` files are left unchanged unless ``overwrite`` is True.
    Returns ``(mae_paths, n_converted, n_skipped)``.
    """
    converted_dir.mkdir(parents=True, exist_ok=True)
    converted_files: list[Path] = []
    n_converted = 0
    n_skipped = 0
    for pdb_path in sorted(aligned_dir.glob("*.pdb")):
        mae_path = converted_dir / f"{pdb_path.stem}.mae"
        if mae_path.exists() and not overwrite:
            print(f"[skip convert] {mae_path.name} already exists")
            n_skipped += 1
        else:
            print(f"[convert] {pdb_path.name} -> {mae_path.name}")
            structconvert(pdb_path, mae_path, schrodinger)
            n_converted += 1
        converted_files.append(mae_path)
    return converted_files, n_converted, n_skipped


def _require_structure_module():
    try:
        from schrodinger import structure
    except ImportError as exc:
        raise SystemExit(
            "schrodinger Python module not found. Run with Schrödinger's Python, e.g.\n"
            "  $SCHRODINGER/run python3 Maestro_property/editing_meastro_property_new.py"
        ) from exc
    return structure


def _unassigned_reason(
    structure_name: str,
    identity: StructureIdentity | None,
) -> str:
    if identity is None:
        return "Could not parse structure name"
    return "No properties assigned"


def edit_mae_properties(
    converted_mae_files: list[Path],
    edited_dir: Path,
    combined_output: Path,
    unassigned_log: Path,
    *,
    aligned_dir: Path,
    ids_by_group: dict[GroupStructureKey, list[str]],
    category_by_id: dict[str, str],
    ediam_by_user_id: dict[str, str],
) -> tuple[int, int]:
    structure = _require_structure_module()
    edited_dir.mkdir(parents=True, exist_ok=True)
    combined_output.parent.mkdir(parents=True, exist_ok=True)
    unassigned_log.parent.mkdir(parents=True, exist_ok=True)

    props_by_stem: dict[str, dict[str, str]] = {}
    for mae_path in converted_mae_files:
        if not mae_path.is_file():
            continue
        identity = parse_structure_name(mae_path.stem)
        if identity is None or not identity.has_group_token:
            continue
        props = compute_properties_for_stem(
            mae_path.stem,
            ids_by_group,
            category_by_id=category_by_id,
            ediam_by_user_id=ediam_by_user_id,
        )
        if props is not None:
            props_by_stem[mae_path.stem] = props

    writer = structure.StructureWriter(str(combined_output))
    edited_count = 0
    skipped_count = 0

    with open(unassigned_log, "w", encoding="utf-8") as log_f:
        log_f.write("structure_name\treason\n")

        for mae_path in converted_mae_files:
            if not mae_path.is_file():
                continue

            structure_name = mae_path.stem
            reader = structure.StructureReader(str(mae_path))
            structures = list(reader)
            if not structures:
                reason = "No structures in MAE file"
                log_f.write(f"{structure_name}\t{reason}\n")
                print(f"[SKIP] {structure_name}: {reason}")
                skipped_count += 1
                continue

            identity = parse_structure_name(structure_name)
            outputs = property_outputs_for_structure(
                structure_name,
                ids_by_group,
                aligned_dir=aligned_dir,
                props_by_stem=props_by_stem,
                category_by_id=category_by_id,
                ediam_by_user_id=ediam_by_user_id,
            )

            if not outputs:
                reason = _unassigned_reason(structure_name, identity)
                log_f.write(f"{structure_name}\t{reason}\n")
                print(f"[SKIP] {structure_name}: {reason} (logged to {unassigned_log})")
                skipped_count += 1
                continue

            for out_stem, props in outputs:
                out_path = edited_dir / f"{out_stem}.mae"
                file_writer = structure.StructureWriter(str(out_path))
                for st in structures:
                    for key, value in props.items():
                        if key == _EDIAM_KEY and title_is_pdb_code(st.title):
                            st.property[key] = ""
                        else:
                            st.property[key] = value
                    file_writer.append(st)
                    writer.append(st)
                    edited_count += 1
                file_writer.close()

    writer.close()
    return edited_count, skipped_count


def run(
    *,
    aligned_dir: Path,
    converted_dir: Path,
    edited_dir: Path,
    combined_output: Path,
    unassigned_log: Path,
    paired_enantiomers_dir: Path,
    previous_category_file: Path,
    edia_lookup: Path,
    schrodinger: str,
    overwrite: bool = False,
    skip_convert: bool = False,
) -> None:
    if not aligned_dir.is_dir():
        raise FileNotFoundError(f"Aligned structures directory not found: {aligned_dir}")

    ids_by_group = load_user_ids_by_group(paired_enantiomers_dir)
    n_ids = sum(len(values) for values in ids_by_group.values())
    print(
        f"Indexed {n_ids} user id(s) for {len(ids_by_group)} group+PDB+chain "
        f"key(s) from {paired_enantiomers_dir}"
    )
    category_by_id = load_previous_category_by_id(previous_category_file)
    print(
        f"Loaded previous categories for {len(category_by_id)} instance id(s) "
        f"from {previous_category_file}"
    )
    ediam_by_user_id = load_ediam_by_user_id(edia_lookup)
    print(f"Loaded EDIAm for {len(ediam_by_user_id)} user id(s) from {edia_lookup}")

    if skip_convert:
        converted_files = sorted(converted_dir.glob("*.mae"))
        if not converted_files:
            raise FileNotFoundError(
                f"--skip-convert enabled, but no MAE files found in {converted_dir}"
            )
        print(f"[skip convert] Using {len(converted_files)} existing MAE files.")
    else:
        converted_files, n_converted, n_skipped = convert_aligned_pdbs(
            aligned_dir,
            converted_dir,
            schrodinger=schrodinger,
            overwrite=overwrite,
        )
        if n_skipped:
            print(
                f"MAE conversion: {n_converted} converted, {n_skipped} skipped "
                f"(already in {converted_dir})"
            )
        else:
            print(f"MAE conversion: {n_converted} converted in {converted_dir}")

    edited_count, skipped_count = edit_mae_properties(
        converted_files,
        edited_dir,
        combined_output,
        unassigned_log,
        aligned_dir=aligned_dir,
        ids_by_group=ids_by_group,
        category_by_id=category_by_id,
        ediam_by_user_id=ediam_by_user_id,
    )
    print(f"Assigned user properties to {edited_count} structure(s)")
    if skipped_count:
        print(f"Skipped {skipped_count} structure(s) without properties: {unassigned_log}")
    print(f"Edited MAE files: {edited_dir}")
    print(f"Combined output: {combined_output}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Convert aligned PDBs to MAE and assign Maestro user properties "
            "from db ids and a UniProt classification file."
        )
    )
    parser.add_argument(
        "--aligned-dir",
        type=Path,
        default=Path(paths.ALIGNED_STRUCTURES_DIR),
        help="Aligned receptor PDB directory (Alignment step 2.3).",
    )
    parser.add_argument(
        "--converted-mae-dir",
        type=Path,
        default=Path(paths.CONVERTED_MAE_DIR),
        help="Output directory for PDB -> MAE conversion.",
    )
    parser.add_argument(
        "--edited-mae-dir",
        type=Path,
        default=Path(paths.EDITED_MAE_NEW_DIR),
        help="Output directory for per-structure MAE files with properties.",
    )
    parser.add_argument(
        "--combined-output",
        type=Path,
        default=Path(paths.COMBINED_MAE_NEW_OUTPUT),
        help="Combined MAE output with all edited structures.",
    )
    parser.add_argument(
        "--unassigned-log",
        type=Path,
        default=Path(paths.UNASSIGNED_STRUCTURES_NEW_LOG),
        help="Log file for structures skipped from edited output (no properties).",
    )
    parser.add_argument(
        "--paired-enantiomers-dir",
        type=Path,
        default=Path(paths.PAIRED_ENANTIOMERS_DIR),
        help=(
            "Directory of paired-enantiomer group CSVs "
            "(default: Data/chiral_classification_results/Uniprot_grouping/one_chiral_flip_groups)."
        ),
    )
    parser.add_argument(
        "--previous-category-csv",
        type=Path,
        default=Path(paths.PREVIOUS_CATEGORY_CSV),
        help=(
            "Tab-separated manual curation table. ID lists are matched to "
            "s_user_ID; category_manual_check is written as s_user_previous_category."
        ),
    )
    parser.add_argument(
        "--edia-lookup",
        type=Path,
        default=Path(paths.EDIA_USER_ID_TABLE),
        help=(
            "CSV of user_id and EDIAm written by EDIA_analysis/lookup_edia_scores.py "
            "(default: Data/EDIA_analysis/user_id_ediam.csv)."
        ),
    )
    parser.add_argument(
        "--schrodinger",
        type=str,
        default=os.environ.get("SCHRODINGER", ""),
        help="Schrödinger installation root (default: $SCHRODINGER).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Re-run structconvert even when converted MAE files already exist.",
    )
    parser.add_argument(
        "--skip-convert",
        action="store_true",
        help="Skip PDB->MAE conversion; requires existing converted MAE files.",
    )
    args = parser.parse_args()

    if not args.schrodinger:
        raise SystemExit(
            "SCHRODINGER is not set. Export SCHRODINGER or pass --schrodinger."
        )

    run(
        aligned_dir=args.aligned_dir,
        converted_dir=args.converted_mae_dir,
        edited_dir=args.edited_mae_dir,
        combined_output=args.combined_output,
        unassigned_log=args.unassigned_log,
        paired_enantiomers_dir=args.paired_enantiomers_dir,
        previous_category_file=args.previous_category_csv,
        edia_lookup=args.edia_lookup,
        schrodinger=args.schrodinger,
        overwrite=args.overwrite,
        skip_convert=args.skip_convert,
    )


if __name__ == "__main__":
    main()
