#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import traceback
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

import gemmi
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
    "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
    "THR", "TRP", "TYR", "VAL", "MSE", "SEC", "PYL",
}

ALL_METALS = {
    "FE", "ZN", "MN", "MG", "CU", "CO", "NI", "MO", "W", "V",
    "CA", "NA", "K", "CD", "HG", "PB", "CR", "AL", "GA", "SR",
    "BA", "CS", "RB", "LI",
}

TRANSITION_COFACTOR_METALS = {
    "FE", "ZN", "MN", "CU", "CO", "NI", "MO", "W", "V",
}

INTERFACE_CONTACT_A = 5.0
INTERFACE_NEAR_A = 8.0
METAL_ADJACENT_PRIMARY_A = 8.0
METAL_ADJACENT_SENSITIVITY_A = 10.0
MAX_ASSEMBLY_PROTEIN_ATOMS = 750000


def write_tsv_gz(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(
        temporary,
        sep="\t",
        index=False,
        compression="gzip",
    )
    os.replace(temporary, path)


def write_tsv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, sep="\t", index=False)
    os.replace(temporary, path)


def is_polymer_residue(residue: gemmi.Residue) -> bool:
    return (
        residue.entity_type == gemmi.EntityType.Polymer
        or residue.name.upper() in AMINO_ACIDS
    )


def heavy_atom(atom: gemmi.Atom) -> bool:
    element = atom.element.name.upper()
    return element not in {"H", "D", ""}


def position_array(position: gemmi.Position) -> np.ndarray:
    return np.asarray(
        [position.x, position.y, position.z],
        dtype=np.float64,
    )


def transformed_position(
    atom: gemmi.Atom,
    transform: gemmi.Transform | None,
) -> np.ndarray:
    position = (
        transform.apply(atom.pos)
        if transform is not None
        else atom.pos
    )
    return position_array(position)


def seqid_fields(residue: gemmi.Residue) -> tuple[int, str]:
    number = int(residue.seqid.num)
    insertion = str(residue.seqid.icode).strip()
    if insertion in {"\x00", "?", "."}:
        insertion = ""
    return number, insertion


def model_chain_lookup(
    model: gemmi.Model,
) -> dict[str, gemmi.Chain]:
    lookup = {}
    for chain in model:
        lookup[str(chain.name)] = chain
    return lookup


def subchain_lookup(
    model: gemmi.Model,
) -> dict[str, list[tuple[str, gemmi.Residue]]]:
    lookup: dict[
        str,
        list[tuple[str, gemmi.Residue]],
    ] = defaultdict(list)
    for chain in model:
        for residue in chain:
            subchain = str(residue.subchain).strip()
            if subchain:
                lookup[subchain].append(
                    (str(chain.name), residue)
                )
    return lookup


def iter_generator_residues(
    model: gemmi.Model,
    generator: gemmi.Assembly.Gen,
) -> list[tuple[str, gemmi.Residue]]:
    chain_lookup = model_chain_lookup(model)
    subchains = subchain_lookup(model)

    selected: list[tuple[str, gemmi.Residue]] = []
    if len(generator.chains) > 0:
        for chain_name in generator.chains:
            name = str(chain_name)
            chain = chain_lookup.get(name)
            if chain is None:
                continue
            selected.extend(
                (name, residue) for residue in chain
            )
    else:
        for subchain_name in generator.subchains:
            selected.extend(
                subchains.get(str(subchain_name), [])
            )

    unique = []
    seen = set()
    for chain_name, residue in selected:
        marker = (
            chain_name,
            int(residue.seqid.num),
            str(residue.seqid.icode),
            residue.name,
            str(residue.subchain),
        )
        if marker in seen:
            continue
        seen.add(marker)
        unique.append((chain_name, residue))
    return unique


def build_assembly_copies(
    structure: gemmi.Structure,
) -> tuple[
    dict[str, dict[str, Any]],
    str,
    int,
    str,
]:
    model = structure[0]
    copies: dict[str, dict[str, Any]] = {}

    if len(structure.assemblies) > 0:
        assembly = structure.assemblies[0]
        assembly_name = str(assembly.name)
        assembly_count = len(structure.assemblies)
        assembly_source = "preferred_annotated_assembly"

        for generator_index, generator in enumerate(
            assembly.generators
        ):
            selected = iter_generator_residues(
                model,
                generator,
            )
            for operator_index, operator in enumerate(
                generator.operators
            ):
                operator_name = (
                    str(operator.name)
                    or f"operator_{operator_index + 1}"
                )
                transform = operator.transform
                grouped: dict[
                    str,
                    list[gemmi.Residue],
                ] = defaultdict(list)
                for chain_name, residue in selected:
                    grouped[chain_name].append(residue)

                for chain_name, residues in grouped.items():
                    copy_id = (
                        f"{chain_name}|g{generator_index + 1}|"
                        f"{operator_name}"
                    )
                    copy = copies.setdefault(
                        copy_id,
                        {
                            "copy_id": copy_id,
                            "source_chain": chain_name,
                            "generator_index": (
                                generator_index + 1
                            ),
                            "operator_name": operator_name,
                            "residues": [],
                        },
                    )
                    for residue in residues:
                        copy["residues"].append(
                            materialize_residue(
                                residue,
                                transform,
                            )
                        )
    else:
        assembly_name = "asu"
        assembly_count = 0
        assembly_source = "asu_fallback_no_assembly_annotation"
        for chain in model:
            chain_name = str(chain.name)
            copy_id = f"{chain_name}|asu|identity"
            copies[copy_id] = {
                "copy_id": copy_id,
                "source_chain": chain_name,
                "generator_index": 0,
                "operator_name": "identity",
                "residues": [
                    materialize_residue(residue, None)
                    for residue in chain
                ],
            }

    # Remove exact duplicate residues that can occur when assembly
    # generators include overlapping subchains.
    for copy in copies.values():
        deduplicated = []
        seen = set()
        for residue in copy["residues"]:
            marker = (
                residue["residue_number"],
                residue["insertion_code"],
                residue["residue_name"],
                residue["subchain"],
            )
            if marker in seen:
                continue
            seen.add(marker)
            deduplicated.append(residue)
        copy["residues"] = deduplicated

    return (
        copies,
        assembly_name,
        assembly_count,
        assembly_source,
    )


def materialize_residue(
    residue: gemmi.Residue,
    transform: gemmi.Transform | None,
) -> dict[str, Any]:
    number, insertion = seqid_fields(residue)
    atoms = []
    metal_atoms = []
    for atom in residue:
        if not heavy_atom(atom):
            continue
        element = atom.element.name.upper()
        record = {
            "atom_name": str(atom.name).strip(),
            "element": element,
            "coord": transformed_position(
                atom,
                transform,
            ),
        }
        atoms.append(record)
        if element in ALL_METALS:
            metal_atoms.append(record)
    return {
        "residue_number": number,
        "insertion_code": insertion,
        "residue_name": residue.name.upper(),
        "subchain": str(residue.subchain),
        "entity_type": str(residue.entity_type),
        "is_polymer": is_polymer_residue(residue),
        "atoms": atoms,
        "metal_atoms": metal_atoms,
    }


def flatten_assembly(
    copies: dict[str, dict[str, Any]],
) -> tuple[
    dict[str, dict[str, Any]],
    np.ndarray,
    list[dict[str, Any]],
    np.ndarray,
    list[dict[str, Any]],
    np.ndarray,
    list[dict[str, Any]],
]:
    residue_lookup: dict[str, dict[str, Any]] = {}
    protein_coords = []
    protein_meta = []
    all_metal_coords = []
    all_metal_meta = []
    transition_coords = []
    transition_meta = []

    for copy_id, copy in copies.items():
        for residue in copy["residues"]:
            residue_key = (
                f"{copy_id}|{residue['residue_number']}|"
                f"{residue['insertion_code']}|"
                f"{residue['residue_name']}"
            )
            enriched = {
                **residue,
                "residue_key": residue_key,
                "copy_id": copy_id,
                "source_chain": copy["source_chain"],
                "operator_name": copy["operator_name"],
            }
            residue_lookup[residue_key] = enriched

            if residue["is_polymer"]:
                for atom in residue["atoms"]:
                    protein_coords.append(atom["coord"])
                    protein_meta.append({
                        "copy_id": copy_id,
                        "source_chain": copy[
                            "source_chain"
                        ],
                        "residue_key": residue_key,
                        "residue_number": residue[
                            "residue_number"
                        ],
                        "insertion_code": residue[
                            "insertion_code"
                        ],
                        "residue_name": residue[
                            "residue_name"
                        ],
                        "atom_name": atom["atom_name"],
                        "element": atom["element"],
                    })

            for atom in residue["metal_atoms"]:
                all_metal_coords.append(atom["coord"])
                metadata = {
                    "copy_id": copy_id,
                    "source_chain": copy["source_chain"],
                    "residue_key": residue_key,
                    "residue_number": residue[
                        "residue_number"
                    ],
                    "residue_name": residue[
                        "residue_name"
                    ],
                    "atom_name": atom["atom_name"],
                    "element": atom["element"],
                }
                all_metal_meta.append(metadata)
                if atom["element"] in (
                    TRANSITION_COFACTOR_METALS
                ):
                    transition_coords.append(atom["coord"])
                    transition_meta.append(metadata)

    def stack(values: list[np.ndarray]) -> np.ndarray:
        return (
            np.vstack(values).astype(np.float64)
            if values
            else np.empty((0, 3), dtype=np.float64)
        )

    return (
        residue_lookup,
        stack(protein_coords),
        protein_meta,
        stack(all_metal_coords),
        all_metal_meta,
        stack(transition_coords),
        transition_meta,
    )


def minimum_distance(
    coords: np.ndarray,
    tree: cKDTree | None,
    metadata: list[dict[str, Any]],
) -> tuple[float, dict[str, Any] | None]:
    if tree is None or coords.size == 0:
        return math.nan, None
    distances, indices = tree.query(coords, k=1)
    distances = np.asarray(distances).reshape(-1)
    indices = np.asarray(indices).reshape(-1)
    index = int(np.argmin(distances))
    metadata_index = int(indices[index])
    return float(distances[index]), metadata[metadata_index]


def analyze_selected_chain(
    pdb_id: str,
    selected_chain: str,
    copies: dict[str, dict[str, Any]],
    residue_lookup: dict[str, dict[str, Any]],
    protein_coords: np.ndarray,
    protein_meta: list[dict[str, Any]],
    all_metal_coords: np.ndarray,
    all_metal_meta: list[dict[str, Any]],
    transition_coords: np.ndarray,
    transition_meta: list[dict[str, Any]],
    assembly_name: str,
    assembly_source: str,
) -> pd.DataFrame:
    selected_copies = [
        copy for copy in copies.values()
        if copy["source_chain"] == selected_chain
    ]
    if not selected_copies:
        # Case-insensitive fallback for older PDB chain naming.
        selected_copies = [
            copy for copy in copies.values()
            if copy["source_chain"].upper()
            == selected_chain.upper()
        ]
    if not selected_copies:
        return pd.DataFrame()

    all_metal_tree = (
        cKDTree(all_metal_coords)
        if len(all_metal_coords) else None
    )
    transition_tree = (
        cKDTree(transition_coords)
        if len(transition_coords) else None
    )

    per_copy_rows = []
    for selected_copy in selected_copies:
        copy_id = selected_copy["copy_id"]

        other_mask = np.asarray(
            [
                item["copy_id"] != copy_id
                for item in protein_meta
            ],
            dtype=bool,
        )
        other_coords = protein_coords[other_mask]
        other_meta = [
            item for item, keep in zip(
                protein_meta,
                other_mask,
            )
            if keep
        ]
        other_tree = (
            cKDTree(other_coords)
            if len(other_coords) else None
        )

        for residue in selected_copy["residues"]:
            if not residue["is_polymer"]:
                continue
            residue_atoms = np.asarray(
                [
                    atom["coord"]
                    for atom in residue["atoms"]
                    if atom["element"] not in {"H", "D"}
                ],
                dtype=np.float64,
            )
            if residue_atoms.size == 0:
                continue

            (
                interface_distance,
                nearest_partner,
            ) = minimum_distance(
                residue_atoms,
                other_tree,
                other_meta,
            )
            (
                all_metal_distance,
                nearest_all_metal,
            ) = minimum_distance(
                residue_atoms,
                all_metal_tree,
                all_metal_meta,
            )
            (
                transition_distance,
                nearest_transition,
            ) = minimum_distance(
                residue_atoms,
                transition_tree,
                transition_meta,
            )

            partner_keys = set()
            if (
                other_tree is not None
                and math.isfinite(interface_distance)
                and interface_distance
                <= INTERFACE_CONTACT_A
            ):
                neighborhoods = other_tree.query_ball_point(
                    residue_atoms,
                    r=INTERFACE_CONTACT_A,
                )
                for indices in neighborhoods:
                    for index in indices:
                        partner_keys.add(
                            other_meta[index]["residue_key"]
                        )

            partner_transition_distance = math.nan
            partner_transition_element = ""
            if partner_keys and transition_tree is not None:
                partner_atoms = []
                for partner_key in partner_keys:
                    partner = residue_lookup.get(partner_key)
                    if partner is None:
                        continue
                    partner_atoms.extend(
                        atom["coord"]
                        for atom in partner["atoms"]
                        if atom["element"] not in {"H", "D"}
                    )
                if partner_atoms:
                    (
                        partner_transition_distance,
                        partner_transition,
                    ) = minimum_distance(
                        np.asarray(
                            partner_atoms,
                            dtype=np.float64,
                        ),
                        transition_tree,
                        transition_meta,
                    )
                    if partner_transition:
                        partner_transition_element = (
                            partner_transition["element"]
                        )

            finite_context = [
                value for value in [
                    transition_distance,
                    partner_transition_distance,
                ]
                if math.isfinite(value)
            ]
            metal_interface_context = (
                min(finite_context)
                if finite_context else math.nan
            )

            number = int(residue["residue_number"])
            insertion = residue["insertion_code"]
            per_copy_rows.append({
                "pdb_id": pdb_id,
                "assembly_name": assembly_name,
                "assembly_source": assembly_source,
                "selected_chain_id": selected_chain,
                "assembly_copy_id": copy_id,
                "assembly_copy_count_for_selected_chain": (
                    len(selected_copies)
                ),
                "pdb_residue_number": number,
                "insertion_code": insertion,
                "residue_name": residue["residue_name"],
                "mutation_to_interface_distance_a": (
                    interface_distance
                ),
                "interface_contact_5a": int(
                    math.isfinite(interface_distance)
                    and interface_distance
                    <= INTERFACE_CONTACT_A
                ),
                "interface_near_8a": int(
                    math.isfinite(interface_distance)
                    and interface_distance
                    <= INTERFACE_NEAR_A
                ),
                "interface_partner_residue_count_5a": (
                    len(partner_keys)
                ),
                "nearest_partner_copy_id": (
                    nearest_partner["copy_id"]
                    if nearest_partner else ""
                ),
                "nearest_partner_source_chain": (
                    nearest_partner["source_chain"]
                    if nearest_partner else ""
                ),
                "nearest_partner_residue_number": (
                    nearest_partner["residue_number"]
                    if nearest_partner else np.nan
                ),
                "nearest_partner_residue_name": (
                    nearest_partner["residue_name"]
                    if nearest_partner else ""
                ),
                "mutation_to_any_metal_distance_a": (
                    all_metal_distance
                ),
                "nearest_any_metal_element": (
                    nearest_all_metal["element"]
                    if nearest_all_metal else ""
                ),
                "mutation_to_transition_cofactor_metal_distance_a": (
                    transition_distance
                ),
                "nearest_transition_cofactor_metal_element": (
                    nearest_transition["element"]
                    if nearest_transition else ""
                ),
                "interface_partner_to_transition_cofactor_metal_distance_a": (
                    partner_transition_distance
                ),
                "interface_partner_nearest_transition_cofactor_metal_element": (
                    partner_transition_element
                ),
                "interface_metal_context_distance_a": (
                    metal_interface_context
                ),
                "metal_adjacent_interface_8a": int(
                    math.isfinite(interface_distance)
                    and interface_distance
                    <= INTERFACE_CONTACT_A
                    and math.isfinite(
                        metal_interface_context
                    )
                    and metal_interface_context
                    <= METAL_ADJACENT_PRIMARY_A
                ),
                "metal_adjacent_interface_10a": int(
                    math.isfinite(interface_distance)
                    and interface_distance
                    <= INTERFACE_CONTACT_A
                    and math.isfinite(
                        metal_interface_context
                    )
                    and metal_interface_context
                    <= METAL_ADJACENT_SENSITIVITY_A
                ),
            })

    if not per_copy_rows:
        return pd.DataFrame()

    copy_frame = pd.DataFrame(per_copy_rows)
    grouping = [
        "pdb_id",
        "assembly_name",
        "assembly_source",
        "selected_chain_id",
        "pdb_residue_number",
        "insertion_code",
        "residue_name",
    ]

    rows = []
    for _, group in copy_frame.groupby(
        grouping,
        dropna=False,
    ):
        group = group.copy()
        interface_index = (
            group["mutation_to_interface_distance_a"]
            .fillna(np.inf)
            .idxmin()
        )
        representative = group.loc[interface_index]
        row = {
            column: representative[column]
            for column in grouping
        }
        row.update({
            "assembly_copy_count_for_selected_chain": int(
                group[
                    "assembly_copy_count_for_selected_chain"
                ].max()
            ),
            "mapped_assembly_copy_count": int(
                group["assembly_copy_id"].nunique()
            ),
            "mutation_to_interface_distance_a": float(
                group[
                    "mutation_to_interface_distance_a"
                ].min(skipna=True)
            ),
            "interface_contact_5a": int(
                group["interface_contact_5a"].max()
            ),
            "interface_near_8a": int(
                group["interface_near_8a"].max()
            ),
            "interface_partner_residue_count_5a": int(
                group[
                    "interface_partner_residue_count_5a"
                ].max()
            ),
            "nearest_partner_copy_id": representative[
                "nearest_partner_copy_id"
            ],
            "nearest_partner_source_chain": representative[
                "nearest_partner_source_chain"
            ],
            "nearest_partner_residue_number": representative[
                "nearest_partner_residue_number"
            ],
            "nearest_partner_residue_name": representative[
                "nearest_partner_residue_name"
            ],
            "mutation_to_any_metal_distance_a": float(
                group[
                    "mutation_to_any_metal_distance_a"
                ].min(skipna=True)
            ),
            "nearest_any_metal_element": (
                group.loc[
                    group[
                        "mutation_to_any_metal_distance_a"
                    ].fillna(np.inf).idxmin(),
                    "nearest_any_metal_element",
                ]
            ),
            "mutation_to_transition_cofactor_metal_distance_a": float(
                group[
                    "mutation_to_transition_cofactor_metal_distance_a"
                ].min(skipna=True)
            ),
            "nearest_transition_cofactor_metal_element": (
                group.loc[
                    group[
                        "mutation_to_transition_cofactor_metal_distance_a"
                    ].fillna(np.inf).idxmin(),
                    "nearest_transition_cofactor_metal_element",
                ]
            ),
            "interface_partner_to_transition_cofactor_metal_distance_a": float(
                group[
                    "interface_partner_to_transition_cofactor_metal_distance_a"
                ].min(skipna=True)
            ),
            "interface_partner_nearest_transition_cofactor_metal_element": (
                group.loc[
                    group[
                        "interface_partner_to_transition_cofactor_metal_distance_a"
                    ].fillna(np.inf).idxmin(),
                    "interface_partner_nearest_transition_cofactor_metal_element",
                ]
            ),
            "interface_metal_context_distance_a": float(
                group[
                    "interface_metal_context_distance_a"
                ].min(skipna=True)
            ),
            "metal_adjacent_interface_8a": int(
                group["metal_adjacent_interface_8a"].max()
            ),
            "metal_adjacent_interface_10a": int(
                group["metal_adjacent_interface_10a"].max()
            ),
        })
        rows.append(row)

    result = pd.DataFrame(rows)
    numeric_columns = [
        "mutation_to_interface_distance_a",
        "mutation_to_any_metal_distance_a",
        "mutation_to_transition_cofactor_metal_distance_a",
        "interface_partner_to_transition_cofactor_metal_distance_a",
        "interface_metal_context_distance_a",
    ]
    for column in numeric_columns:
        result[column] = pd.to_numeric(
            result[column],
            errors="coerce",
        ).replace([np.inf, -np.inf], np.nan)
    return result


def analyze_pdb(
    pdb_row: dict[str, Any],
    sites: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    pdb_id = str(pdb_row["pdb_id"]).upper()
    coordinate_path = Path(
        str(pdb_row["local_coordinate_path"])
    )
    qc = {
        "pdb_id": pdb_id,
        "coordinate_path": str(coordinate_path),
        "status": "fail",
        "assembly_name": "",
        "assembly_source": "",
        "annotated_assembly_count": 0,
        "assembly_copy_count": 0,
        "assembly_protein_atom_count": 0,
        "assembly_all_metal_atom_count": 0,
        "assembly_transition_cofactor_metal_atom_count": 0,
        "selected_chain_count": int(
            sites["selected_chain_id"].nunique()
        ),
        "site_rows_requested": int(len(sites)),
        "site_rows_mapped": 0,
        "residue_universe_rows": 0,
        "failure_reason": "",
    }

    try:
        if not coordinate_path.is_file():
            raise FileNotFoundError(coordinate_path)

        structure = gemmi.read_structure(
            str(coordinate_path)
        )
        if len(structure) == 0:
            raise RuntimeError("No coordinate model in structure.")

        (
            copies,
            assembly_name,
            assembly_count,
            assembly_source,
        ) = build_assembly_copies(structure)
        (
            residue_lookup,
            protein_coords,
            protein_meta,
            all_metal_coords,
            all_metal_meta,
            transition_coords,
            transition_meta,
        ) = flatten_assembly(copies)

        qc.update({
            "assembly_name": assembly_name,
            "assembly_source": assembly_source,
            "annotated_assembly_count": int(
                assembly_count
            ),
            "assembly_copy_count": int(len(copies)),
            "assembly_protein_atom_count": int(
                len(protein_coords)
            ),
            "assembly_all_metal_atom_count": int(
                len(all_metal_coords)
            ),
            "assembly_transition_cofactor_metal_atom_count": int(
                len(transition_coords)
            ),
        })

        if len(protein_coords) > MAX_ASSEMBLY_PROTEIN_ATOMS:
            raise RuntimeError(
                "assembly_too_large:"
                f"{len(protein_coords)}>"
                f"{MAX_ASSEMBLY_PROTEIN_ATOMS}"
            )

        chain_frames = []
        for selected_chain in sorted(
            sites["selected_chain_id"]
            .astype(str)
            .unique()
        ):
            chain_frame = analyze_selected_chain(
                pdb_id=pdb_id,
                selected_chain=selected_chain,
                copies=copies,
                residue_lookup=residue_lookup,
                protein_coords=protein_coords,
                protein_meta=protein_meta,
                all_metal_coords=all_metal_coords,
                all_metal_meta=all_metal_meta,
                transition_coords=transition_coords,
                transition_meta=transition_meta,
                assembly_name=assembly_name,
                assembly_source=assembly_source,
            )
            if not chain_frame.empty:
                chain_frames.append(chain_frame)

        residue_universe = (
            pd.concat(chain_frames, ignore_index=True)
            if chain_frames else pd.DataFrame()
        )

        mutation_features = sites.merge(
            residue_universe,
            on=[
                "pdb_id",
                "selected_chain_id",
                "pdb_residue_number",
            ],
            how="left",
            suffixes=("", "_assembly"),
        )
        mutation_features["assembly_residue_mapped"] = (
            mutation_features[
                "mutation_to_interface_distance_a"
            ].notna()
            | mutation_features[
                "mutation_to_any_metal_distance_a"
            ].notna()
            | mutation_features[
                "residue_name"
            ].notna()
        ).astype(int)

        qc["site_rows_mapped"] = int(
            mutation_features[
                "assembly_residue_mapped"
            ].sum()
        )
        qc["residue_universe_rows"] = int(
            len(residue_universe)
        )
        qc["status"] = (
            "pass"
            if qc["site_rows_mapped"] == len(sites)
            else "pass_with_warning"
            if qc["site_rows_mapped"] > 0
            else "fail"
        )
        if qc["status"] != "pass":
            qc["failure_reason"] = (
                "partial_or_zero_mutation_residue_mapping"
            )
        return mutation_features, residue_universe, qc

    except Exception as error:
        qc["failure_reason"] = (
            f"{error.__class__.__name__}: {error}"
        )
        qc["traceback_tail"] = traceback.format_exc()[-3000:]
        return pd.DataFrame(), pd.DataFrame(), qc


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--shard-id", type=int, required=True)
    args = parser.parse_args()

    run_dir = Path(args.run_dir).resolve()
    shard_id = int(args.shard_id)
    input_dir = run_dir / "inputs"
    output_dir = run_dir / "shards" / f"shard_{shard_id:03d}"
    output_dir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(
        input_dir / "stage8f1_pdb_shard_manifest.tsv",
        sep="\t",
        low_memory=False,
    )
    sites = pd.read_csv(
        input_dir / "stage8f1_mapped_mutation_sites.tsv",
        sep="\t",
        low_memory=False,
    )
    selected = manifest[
        manifest["shard_id"].astype(int) == shard_id
    ].copy()
    if selected.empty:
        raise SystemExit(
            f"No PDB rows assigned to shard {shard_id}"
        )

    mutation_frames = []
    residue_frames = []
    qc_rows = []

    for pdb_row in selected.to_dict("records"):
        pdb_id = str(pdb_row["pdb_id"]).upper()
        pdb_sites = sites[
            sites["pdb_id"].astype(str).str.upper()
            == pdb_id
        ].copy()
        (
            mutation_features,
            residue_universe,
            qc,
        ) = analyze_pdb(pdb_row, pdb_sites)
        qc["shard_id"] = shard_id
        qc_rows.append(qc)
        if not mutation_features.empty:
            mutation_frames.append(mutation_features)
        if not residue_universe.empty:
            residue_frames.append(residue_universe)

    mutation_output = (
        pd.concat(mutation_frames, ignore_index=True)
        if mutation_frames else pd.DataFrame()
    )
    residue_output = (
        pd.concat(residue_frames, ignore_index=True)
        if residue_frames else pd.DataFrame()
    )
    qc_output = pd.DataFrame(qc_rows)

    write_tsv_gz(
        output_dir / "mutation_interface_features.tsv.gz",
        mutation_output,
    )
    write_tsv_gz(
        output_dir / "residue_interface_universe.tsv.gz",
        residue_output,
    )
    write_tsv(
        output_dir / "pdb_qc.tsv",
        qc_output,
    )

    shard_summary = {
        "shard_id": shard_id,
        "pdb_rows": int(len(selected)),
        "pdb_pass": int(
            qc_output["status"].eq("pass").sum()
        ),
        "pdb_pass_with_warning": int(
            qc_output["status"]
            .eq("pass_with_warning").sum()
        ),
        "pdb_fail": int(
            qc_output["status"].eq("fail").sum()
        ),
        "mutation_feature_rows": int(
            len(mutation_output)
        ),
        "residue_universe_rows": int(
            len(residue_output)
        ),
        "gemmi_version": gemmi.__version__,
    }
    with (
        output_dir / "summary.json"
    ).open("w", encoding="utf-8") as handle:
        json.dump(
            shard_summary,
            handle,
            indent=2,
            sort_keys=True,
        )
        handle.write("\n")
    print(json.dumps(shard_summary, indent=2, sort_keys=True))

    # The final aggregate job is intentionally afterany. Preserve
    # diagnostics rather than failing the complete array because one
    # deposited structure is malformed or exceptionally large.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
