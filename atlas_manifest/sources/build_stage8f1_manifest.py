#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd


def write_tsv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, sep="\t", index=False)
    os.replace(temporary, path)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--preflight-run", required=True)
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--n-shards", type=int, default=128)
    args = parser.parse_args()

    preflight = Path(args.preflight_run).resolve()
    run_dir = Path(args.run_dir).resolve()
    output_dir = run_dir / "inputs"
    output_dir.mkdir(parents=True, exist_ok=True)

    candidates_path = (
        preflight
        / "outputs/stage8f0_experimental_assembly_candidates.tsv"
    )
    pdb_inventory_path = (
        preflight / "outputs/stage8f0_pdb_inventory.tsv"
    )
    if not candidates_path.is_file():
        raise SystemExit(
            f"Missing Stage 8F.0 candidate table: {candidates_path}"
        )
    if not pdb_inventory_path.is_file():
        raise SystemExit(
            f"Missing Stage 8F.0 PDB inventory: {pdb_inventory_path}"
        )

    candidates = pd.read_csv(
        candidates_path,
        sep="\t",
        low_memory=False,
    )
    pdb_inventory = pd.read_csv(
        pdb_inventory_path,
        sep="\t",
        low_memory=False,
    )

    mapped = candidates[
        candidates["coverage_status"].astype(str).eq("mapped")
        & candidates["pdb_id"].notna()
        & candidates["selected_chain_id"].notna()
        & pd.to_numeric(
            candidates["pdb_residue_number"],
            errors="coerce",
        ).notna()
    ].copy()

    mapped["pdb_id"] = mapped["pdb_id"].astype(str).str.upper()
    mapped["selected_chain_id"] = (
        mapped["selected_chain_id"].astype(str)
    )
    mapped["pdb_residue_number"] = pd.to_numeric(
        mapped["pdb_residue_number"],
        errors="raise",
    ).astype(int)
    mapped["residue_position"] = pd.to_numeric(
        mapped["residue_position"],
        errors="raise",
    ).astype(int)

    # Correct the Stage 8F.0 direct-ligand preflight parsing. The source
    # column is numeric (0.0/1.0), not a boolean string.
    mapped["direct_metal_ligand_corrected"] = (
        pd.to_numeric(
            mapped.get(
                "direct_metal_ligand",
                pd.Series(0, index=mapped.index),
            ),
            errors="coerce",
        ).fillna(0) > 0
    ).astype(int)

    inventory = pdb_inventory.copy()
    inventory["pdb_id"] = (
        inventory["pdb_id"].astype(str).str.upper()
    )
    inventory = inventory.drop_duplicates("pdb_id")

    mapped = mapped.merge(
        inventory[
            [
                "pdb_id",
                "local_coordinate_available",
                "local_coordinate_path",
            ]
        ],
        on="pdb_id",
        how="left",
    )
    mapped["local_coordinate_available"] = (
        mapped["local_coordinate_available"]
        .fillna(False)
        .astype(bool)
    )

    site_id_columns = [
        "uniprot_accession",
        "residue_position",
        "pdb_id",
        "selected_chain_id",
        "pdb_residue_number",
    ]
    mapped["stage8f1_site_id"] = (
        mapped[site_id_columns]
        .astype(str)
        .agg("|".join, axis=1)
    )

    pdb_manifest = (
        mapped.groupby(
            [
                "pdb_id",
                "local_coordinate_available",
                "local_coordinate_path",
            ],
            dropna=False,
        )
        .agg(
            mapped_site_rows=("stage8f1_site_id", "size"),
            unique_mutation_sites=(
                "stage8f1_site_id",
                "nunique",
            ),
            selected_chain_count=(
                "selected_chain_id",
                "nunique",
            ),
            direct_ligand_site_rows=(
                "direct_metal_ligand_corrected",
                "sum",
            ),
            maximum_priority_score=(
                "preflight_priority_score",
                "max",
            ),
        )
        .reset_index()
        .sort_values(
            [
                "direct_ligand_site_rows",
                "maximum_priority_score",
                "unique_mutation_sites",
                "pdb_id",
            ],
            ascending=[False, False, False, True],
        )
        .reset_index(drop=True)
    )
    if pdb_manifest.empty:
        raise SystemExit("No mapped representative PDB structures found.")

    n_shards = max(
        1,
        min(args.n_shards, len(pdb_manifest)),
    )
    # Greedy load balancing by mutation-site count.
    loads = [0 for _ in range(n_shards)]
    assignments = []
    for row in pdb_manifest.to_dict("records"):
        shard = min(
            range(n_shards),
            key=lambda index: (loads[index], index),
        )
        assignments.append(shard)
        loads[shard] += int(row["unique_mutation_sites"])
    pdb_manifest["shard_id"] = assignments
    pdb_manifest["shard_load_after_assignment"] = [
        loads[shard] for shard in assignments
    ]

    missing_coordinates = mapped[
        ~mapped["local_coordinate_available"]
        | mapped["local_coordinate_path"].isna()
        | mapped["local_coordinate_path"].astype(str).eq("")
    ].copy()

    write_tsv(
        output_dir / "stage8f1_mapped_mutation_sites.tsv",
        mapped,
    )
    write_tsv(
        output_dir / "stage8f1_pdb_shard_manifest.tsv",
        pdb_manifest,
    )
    write_tsv(
        output_dir / "stage8f1_missing_coordinate_register.tsv",
        missing_coordinates,
    )

    summary = {
        "mapped_site_rows": int(len(mapped)),
        "unique_site_ids": int(
            mapped["stage8f1_site_id"].nunique()
        ),
        "representative_pdb_ids": int(
            pdb_manifest["pdb_id"].nunique()
        ),
        "selected_chains": int(
            mapped[
                ["pdb_id", "selected_chain_id"]
            ].drop_duplicates().shape[0]
        ),
        "corrected_direct_ligand_site_rows": int(
            mapped["direct_metal_ligand_corrected"].sum()
        ),
        "missing_coordinate_site_rows": int(
            len(missing_coordinates)
        ),
        "n_shards": int(n_shards),
        "maximum_shard_site_load": int(max(loads)),
        "minimum_shard_site_load": int(min(loads)),
    }
    with (
        output_dir / "stage8f1_manifest_summary.json"
    ).open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")

    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
