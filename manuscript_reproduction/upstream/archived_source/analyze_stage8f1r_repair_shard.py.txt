#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import sys
import traceback
from collections import defaultdict
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd


def load_base_module(repo_root: Path):
    path = (
        repo_root
        / "scripts/analysis/analyze_stage8f1_assembly_shard.py"
    )
    if not path.is_file():
        raise FileNotFoundError(path)
    spec = importlib.util.spec_from_file_location(
        "gps2m_stage8f1_base",
        path,
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def deduplicate_copies(copies: dict[str, dict[str, Any]]) -> None:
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


def build_specific_assembly(
    base,
    structure: gemmi.Structure,
    assembly_index: int,
) -> dict[str, dict[str, Any]]:
    model = structure[0]
    assembly = structure.assemblies[assembly_index]
    copies: dict[str, dict[str, Any]] = {}

    for generator_index, generator in enumerate(
        assembly.generators
    ):
        selected = base.iter_generator_residues(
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
            grouped: dict[str, list[gemmi.Residue]] = defaultdict(list)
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
                        "generator_index": generator_index + 1,
                        "operator_name": operator_name,
                        "residues": [],
                    },
                )
                for residue in residues:
                    copy["residues"].append(
                        base.materialize_residue(
                            residue,
                            operator.transform,
                        )
                    )

    deduplicate_copies(copies)
    return copies


def build_asu(
    base,
    structure: gemmi.Structure,
) -> dict[str, dict[str, Any]]:
    model = structure[0]
    copies = {}
    for chain in model:
        chain_name = str(chain.name)
        copy_id = f"{chain_name}|asu|identity"
        copies[copy_id] = {
            "copy_id": copy_id,
            "source_chain": chain_name,
            "generator_index": 0,
            "operator_name": "identity",
            "residues": [
                base.materialize_residue(residue, None)
                for residue in chain
            ],
        }
    deduplicate_copies(copies)
    return copies


def chain_set(copies: dict[str, dict[str, Any]]) -> set[str]:
    return {
        str(copy["source_chain"])
        for copy in copies.values()
    }


def contains_chain(
    available: set[str],
    required: str,
) -> bool:
    required_upper = required.upper()
    return any(
        value.upper() == required_upper
        for value in available
    )


def select_assembly(
    base,
    structure: gemmi.Structure,
    required_chains: list[str],
) -> tuple[
    dict[str, dict[str, Any]],
    str,
    int,
    str,
    dict[str, Any],
]:
    required = sorted(set(str(value) for value in required_chains))
    assembly_count = len(structure.assemblies)
    candidates = []

    for index in range(assembly_count):
        copies = build_specific_assembly(
            base,
            structure,
            index,
        )
        available = chain_set(copies)
        matched = sum(
            contains_chain(available, chain)
            for chain in required
        )
        protein_copy_count = sum(
            any(residue["is_polymer"] for residue in copy["residues"])
            for copy in copies.values()
        )
        candidates.append({
            "assembly_index": index,
            "assembly_name": str(
                structure.assemblies[index].name
            ),
            "copies": copies,
            "available_chains": sorted(available),
            "matched_required_chains": matched,
            "required_chain_count": len(required),
            "protein_copy_count": protein_copy_count,
        })

    complete = [
        candidate for candidate in candidates
        if candidate["matched_required_chains"] == len(required)
        and len(required) > 0
    ]
    if complete:
        # Predeclared selection rule: first annotated assembly that
        # contains every mapped target chain. Prefer a multichain
        # biological assembly only when multiple complete candidates
        # share the same earliest index cannot occur.
        selected = sorted(
            complete,
            key=lambda item: item["assembly_index"],
        )[0]
        return (
            selected["copies"],
            selected["assembly_name"],
            assembly_count,
            (
                "annotated_assembly_selected_for_target_chain_coverage"
            ),
            {
                "selected_assembly_index": selected[
                    "assembly_index"
                ],
                "required_chains": required,
                "available_chains": selected[
                    "available_chains"
                ],
                "matched_required_chains": selected[
                    "matched_required_chains"
                ],
                "assembly_candidates": [
                    {
                        key: value
                        for key, value in candidate.items()
                        if key != "copies"
                    }
                    for candidate in candidates
                ],
            },
        )

    # No annotated assembly contains all mapped chains. The ASU is
    # retained as an explicit recovery fallback so the mutation
    # residue and null chain can still be audited. It is not silently
    # described as a biological assembly.
    copies = build_asu(base, structure)
    available = chain_set(copies)
    matched = sum(
        contains_chain(available, chain)
        for chain in required
    )
    return (
        copies,
        "asu",
        assembly_count,
        "asu_recovery_no_annotated_assembly_contains_all_target_chains",
        {
            "selected_assembly_index": None,
            "required_chains": required,
            "available_chains": sorted(available),
            "matched_required_chains": matched,
            "assembly_candidates": [
                {
                    key: value
                    for key, value in candidate.items()
                    if key != "copies"
                }
                for candidate in candidates
            ],
        },
    )


def empty_residue_universe() -> pd.DataFrame:
    return pd.DataFrame(
        columns=[
            "pdb_id",
            "assembly_name",
            "assembly_source",
            "selected_chain_id",
            "pdb_residue_number",
            "insertion_code",
            "residue_name",
            "assembly_copy_count_for_selected_chain",
            "mapped_assembly_copy_count",
            "mutation_to_interface_distance_a",
            "interface_contact_5a",
            "interface_near_8a",
            "interface_partner_residue_count_5a",
            "nearest_partner_copy_id",
            "nearest_partner_source_chain",
            "nearest_partner_residue_number",
            "nearest_partner_residue_name",
            "mutation_to_any_metal_distance_a",
            "nearest_any_metal_element",
            "mutation_to_transition_cofactor_metal_distance_a",
            "nearest_transition_cofactor_metal_element",
            "interface_partner_to_transition_cofactor_metal_distance_a",
            "interface_partner_nearest_transition_cofactor_metal_element",
            "interface_metal_context_distance_a",
            "metal_adjacent_interface_8a",
            "metal_adjacent_interface_10a",
        ]
    )


def analyze_pdb_repair(
    base,
    pdb_row: dict[str, Any],
    sites: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    pdb_id = str(pdb_row["pdb_id"]).upper()
    coordinate_path = Path(str(pdb_row["local_coordinate_path"]))
    required_chains = sorted(
        sites["selected_chain_id"].astype(str).unique()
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
        "selected_chain_count": len(required_chains),
        "site_rows_requested": int(len(sites)),
        "site_rows_mapped": 0,
        "residue_universe_rows": 0,
        "failure_reason": "",
        "repair_version": "target-chain-assembly-v1",
        "repair_assembly_diagnostics": "",
    }

    try:
        if not coordinate_path.is_file():
            raise FileNotFoundError(coordinate_path)

        structure = gemmi.read_structure(str(coordinate_path))
        if len(structure) == 0:
            raise RuntimeError("No coordinate model in structure.")

        (
            copies,
            assembly_name,
            assembly_count,
            assembly_source,
            diagnostics,
        ) = select_assembly(
            base,
            structure,
            required_chains,
        )
        (
            residue_lookup,
            protein_coords,
            protein_meta,
            all_metal_coords,
            all_metal_meta,
            transition_coords,
            transition_meta,
        ) = base.flatten_assembly(copies)

        qc.update({
            "assembly_name": assembly_name,
            "assembly_source": assembly_source,
            "annotated_assembly_count": int(assembly_count),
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
            "repair_assembly_diagnostics": json.dumps(
                diagnostics,
                sort_keys=True,
            ),
        })

        if len(protein_coords) > base.MAX_ASSEMBLY_PROTEIN_ATOMS:
            raise RuntimeError(
                "assembly_too_large:"
                f"{len(protein_coords)}>"
                f"{base.MAX_ASSEMBLY_PROTEIN_ATOMS}"
            )

        chain_frames = []
        for selected_chain in required_chains:
            frame = base.analyze_selected_chain(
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
            if not frame.empty:
                chain_frames.append(frame)

        residue_universe = (
            pd.concat(chain_frames, ignore_index=True)
            if chain_frames else empty_residue_universe()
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
            mutation_features["residue_name"].notna()
        ).astype(int)

        qc["site_rows_mapped"] = int(
            mutation_features["assembly_residue_mapped"].sum()
        )
        qc["residue_universe_rows"] = int(len(residue_universe))
        qc["status"] = (
            "pass"
            if qc["site_rows_mapped"] == len(sites)
            else "pass_with_warning"
            if qc["site_rows_mapped"] > 0
            else "fail"
        )
        if qc["status"] != "pass":
            qc["failure_reason"] = (
                "partial_or_zero_mutation_residue_mapping_after_repair"
            )
        return mutation_features, residue_universe, qc

    except Exception as error:
        qc["failure_reason"] = (
            f"{error.__class__.__name__}: {error}"
        )
        qc["traceback_tail"] = traceback.format_exc()[-4000:]
        return pd.DataFrame(), empty_residue_universe(), qc


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", required=True)
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--shard-id", type=int, required=True)
    args = parser.parse_args()

    repo = Path(args.repo_root).resolve()
    run_dir = Path(args.run_dir).resolve()
    shard_id = int(args.shard_id)
    base = load_base_module(repo)

    inputs = run_dir / "inputs"
    output = run_dir / "repair_shards" / f"shard_{shard_id:03d}"
    output.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(
        inputs / "stage8f1r_repair_pdb_manifest.tsv",
        sep="\t",
        low_memory=False,
    )
    sites = pd.read_csv(
        inputs / "stage8f1r_repair_mutation_sites.tsv",
        sep="\t",
        low_memory=False,
    )
    selected = manifest[
        manifest["repair_shard_id"].astype(int) == shard_id
    ].copy()
    if selected.empty:
        raise SystemExit(f"No repair PDBs in shard {shard_id}")

    mutation_frames = []
    residue_frames = []
    qc_rows = []

    for pdb_row in selected.to_dict("records"):
        pdb_id = str(pdb_row["pdb_id"]).upper()
        pdb_sites = sites[
            sites["pdb_id"].astype(str).str.upper().eq(pdb_id)
        ].copy()
        mutation, residues, qc = analyze_pdb_repair(
            base,
            pdb_row,
            pdb_sites,
        )
        qc["repair_shard_id"] = shard_id
        qc_rows.append(qc)
        if not mutation.empty:
            mutation_frames.append(mutation)
        if not residues.empty:
            residue_frames.append(residues)

    mutation_output = (
        pd.concat(mutation_frames, ignore_index=True)
        if mutation_frames else pd.DataFrame()
    )
    residue_output = (
        pd.concat(residue_frames, ignore_index=True)
        if residue_frames else empty_residue_universe()
    )
    qc_output = pd.DataFrame(qc_rows)

    base.write_tsv_gz(
        output / "mutation_interface_features.tsv.gz",
        mutation_output,
    )
    base.write_tsv_gz(
        output / "residue_interface_universe.tsv.gz",
        residue_output,
    )
    base.write_tsv(
        output / "pdb_qc.tsv",
        qc_output,
    )

    summary = {
        "repair_shard_id": shard_id,
        "pdb_rows": len(selected),
        "pdb_pass": int(qc_output["status"].eq("pass").sum()),
        "pdb_pass_with_warning": int(
            qc_output["status"].eq("pass_with_warning").sum()
        ),
        "pdb_fail": int(qc_output["status"].eq("fail").sum()),
        "mutation_feature_rows": len(mutation_output),
        "residue_universe_rows": len(residue_output),
        "gemmi_version": gemmi.__version__,
    }
    with (output / "summary.json").open(
        "w",
        encoding="utf-8",
    ) as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")

    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
