#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import sys
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path

import gemmi
import numpy as np

EXPECTED_ENV = Path("/work_beegfs/sukem113/micromamba/envs/gps2m")
RESIDUE_PATTERN = re.compile(r"^(-?\d+)([A-Za-z]?)$")


def now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat()


def clean(value: object) -> str:
    text = str(value or "").strip()
    return "" if text in {"", ".", "?", "null", "None"} else text


def parse_residue_number(value: object) -> tuple[int, str] | None:
    text = clean(value).replace(" ", "")
    match = RESIDUE_PATTERN.match(text)
    if not match:
        return None
    return int(match.group(1)), match.group(2).upper()


def residue_key(chain: object, number: object, insertion: object = "") -> tuple[str, int, str] | None:
    parsed = parse_residue_number(f"{clean(number)}{clean(insertion)}")
    if parsed is None:
        parsed = parse_residue_number(number)
    if parsed is None:
        return None
    return clean(chain).upper(), parsed[0], parsed[1]


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_structure(path: Path) -> gemmi.Structure:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        document = gemmi.cif.read_string(handle.read())
    return gemmi.make_structure_from_block(document.sole_block())


def build_residue_index(structure: gemmi.Structure):
    index: dict[tuple[str, int, str], gemmi.Residue] = {}
    if len(structure) == 0:
        return index
    model = structure[0]
    for chain in model:
        chain_id = clean(chain.name).upper()
        for residue in chain:
            insertion = clean(str(residue.seqid.icode)).upper()
            if insertion == "\x00":
                insertion = ""
            key = (chain_id, int(residue.seqid.num), insertion)
            index.setdefault(key, residue)
    return index


def atom_coordinates(residue: gemmi.Residue) -> tuple[np.ndarray, np.ndarray | None]:
    heavy: list[list[float]] = []
    ca: np.ndarray | None = None
    for atom in residue:
        element = clean(atom.element.name).upper()
        if element in {"", "H", "D"}:
            continue
        coord = [float(atom.pos.x), float(atom.pos.y), float(atom.pos.z)]
        heavy.append(coord)
        if clean(atom.name).upper() == "CA" and ca is None:
            ca = np.asarray(coord, dtype=float)
    return np.asarray(heavy, dtype=float), ca


def nearest(
    atom_coords: np.ndarray,
    ca_coord: np.ndarray | None,
    sites: list[dict[str, str]],
) -> dict[str, object]:
    empty = {
        "heavy_distance": "",
        "ca_distance": "",
        "site_id": "",
        "site_element": "",
        "site_tier": "",
        "site_chain": "",
        "site_residue_number": "",
        "site_metalpdb_supported": "",
    }
    if atom_coords.size == 0 or not sites:
        return empty

    site_coords = np.asarray(
        [[float(row["x"]), float(row["y"]), float(row["z"])] for row in sites],
        dtype=float,
    )
    delta = atom_coords[:, None, :] - site_coords[None, :, :]
    distances = np.sqrt(np.sum(delta * delta, axis=2))
    flat_index = int(np.argmin(distances))
    _, site_index = np.unravel_index(flat_index, distances.shape)
    site = sites[site_index]
    heavy_distance = float(distances.ravel()[flat_index])

    ca_distance: float | str = ""
    if ca_coord is not None:
        ca_delta = site_coords - ca_coord[None, :]
        ca_all = np.sqrt(np.sum(ca_delta * ca_delta, axis=1))
        ca_distance = float(np.min(ca_all))

    return {
        "heavy_distance": f"{heavy_distance:.6f}",
        "ca_distance": f"{ca_distance:.6f}" if isinstance(ca_distance, float) else "",
        "site_id": site["metal_site_id"],
        "site_element": site["element"],
        "site_tier": site["confidence_tier"],
        "site_chain": site["chain_id"],
        "site_residue_number": f'{site["residue_number"]}{site["insertion_code"]}',
        "site_metalpdb_supported": site["metalpdb_supported"],
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--shard-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    # The original cluster-specific environment guard is removed for portability.

    shard_dir = args.shard_dir.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    started = now()

    structures = load_tsv(shard_dir / "structures.tsv")
    sifts = load_tsv(shard_dir / "sifts.tsv")
    sites = load_tsv(shard_dir / "metal_sites.tsv")
    ligands = load_tsv(shard_dir / "metal_ligands.tsv")

    structures_by_pdb: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in structures:
        structures_by_pdb[clean(row["pdb_id"]).upper()].append(row)

    sifts_by_pair: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in sifts:
        key = (clean(row["pdb_id"]).upper(), clean(row["uniprot_accession"]).upper())
        sifts_by_pair[key].append(row)

    sites_by_pdb: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in sites:
        sites_by_pdb[clean(row["pdb_id"]).upper()].append(row)

    ligand_keys_by_pdb: dict[str, set[tuple[str, int, str]]] = defaultdict(set)
    for row in ligands:
        key = residue_key(
            row.get("ligand_chain_id"),
            row.get("ligand_residue_number"),
            row.get("ligand_insertion_code"),
        )
        if key is not None:
            ligand_keys_by_pdb[clean(row["pdb_id"]).upper()].add(key)

    output_fields = [
        "uniprot_accession", "uniprot_residue_number", "uniprot_residue_name",
        "pdb_id", "selected_chain_id", "pdb_residue_number", "pdb_residue_name",
        "coordinate_status", "direct_metal_ligand",
        "nearest_primary_heavy_distance", "nearest_primary_ca_distance",
        "nearest_primary_site_id", "nearest_primary_element", "nearest_primary_tier",
        "nearest_primary_site_chain", "nearest_primary_site_residue",
        "nearest_primary_metalpdb_supported",
        "nearest_high_heavy_distance", "nearest_high_ca_distance",
        "nearest_high_site_id", "nearest_high_element",
        "nearest_supported_heavy_distance", "nearest_supported_ca_distance",
        "nearest_supported_site_id", "nearest_supported_element",
        "nearest_all_heavy_distance", "nearest_all_ca_distance",
        "nearest_all_site_id", "nearest_all_element",
    ]
    failure_fields = ["pdb_id", "uniprot_accession", "failure_type", "detail"]

    rows_written = 0
    coordinate_failures = 0
    structure_failures = 0
    processed_pairs = 0

    with (
        (output_dir / "residue_distance_atlas.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as output_handle,
        (output_dir / "failures.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as failure_handle,
    ):
        writer = csv.DictWriter(
            output_handle, fieldnames=output_fields, delimiter="\t", lineterminator="\n"
        )
        failure_writer = csv.DictWriter(
            failure_handle, fieldnames=failure_fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        failure_writer.writeheader()

        for pdb_id in sorted(structures_by_pdb):
            pdb_rows = structures_by_pdb[pdb_id]
            source_file = Path(clean(pdb_rows[0]["source_file"]))
            try:
                structure = build_structure(source_file)
                residue_index = build_residue_index(structure)
            except Exception as error:
                structure_failures += 1
                for row in pdb_rows:
                    failure_writer.writerow({
                        "pdb_id": pdb_id,
                        "uniprot_accession": clean(row["uniprot_accession"]).upper(),
                        "failure_type": "structure_parse_failure",
                        "detail": f"{type(error).__name__}: {error}",
                    })
                continue

            all_sites = sites_by_pdb.get(pdb_id, [])
            primary_sites = [
                row for row in all_sites
                if clean(row["confidence_tier"]) in {"candidate_high", "candidate_medium"}
            ]
            high_sites = [
                row for row in all_sites
                if clean(row["confidence_tier"]) == "candidate_high"
            ]
            supported_sites = [
                row for row in primary_sites
                if clean(row["metalpdb_supported"]) == "1"
            ]

            for structure_row in pdb_rows:
                accession = clean(structure_row["uniprot_accession"]).upper()
                pair_rows = sifts_by_pair.get((pdb_id, accession), [])
                processed_pairs += 1
                if not pair_rows:
                    failure_writer.writerow({
                        "pdb_id": pdb_id,
                        "uniprot_accession": accession,
                        "failure_type": "no_sifts_rows",
                        "detail": "",
                    })
                    continue

                chain_positions: dict[str, set[int]] = defaultdict(set)
                for row in pair_rows:
                    chain = clean(row["pdb_chain_id"]).upper()
                    pos = clean(row["uniprot_residue_number"])
                    if chain and pos.isdigit():
                        chain_positions[chain].add(int(pos))

                if not chain_positions:
                    failure_writer.writerow({
                        "pdb_id": pdb_id,
                        "uniprot_accession": accession,
                        "failure_type": "no_usable_chain",
                        "detail": "",
                    })
                    continue

                selected_chain = sorted(
                    chain_positions,
                    key=lambda chain: (-len(chain_positions[chain]), chain),
                )[0]

                by_position: dict[int, list[dict[str, str]]] = defaultdict(list)
                for row in pair_rows:
                    if clean(row["pdb_chain_id"]).upper() != selected_chain:
                        continue
                    position = clean(row["uniprot_residue_number"])
                    if position.isdigit():
                        by_position[int(position)].append(row)

                for position in sorted(by_position):
                    mapping_rows = sorted(
                        by_position[position],
                        key=lambda row: (
                            clean(row["pdb_residue_number"]),
                            clean(row["pdb_residue_name"]),
                        ),
                    )
                    chosen: dict[str, str] | None = None
                    residue: gemmi.Residue | None = None
                    chosen_key: tuple[str, int, str] | None = None

                    for mapping in mapping_rows:
                        key = residue_key(
                            mapping["pdb_chain_id"],
                            mapping["pdb_residue_number"],
                        )
                        if key is not None and key in residue_index:
                            chosen = mapping
                            residue = residue_index[key]
                            chosen_key = key
                            break

                    if chosen is None or residue is None or chosen_key is None:
                        coordinate_failures += 1
                        continue

                    atom_coords, ca_coord = atom_coordinates(residue)
                    if atom_coords.size == 0:
                        coordinate_failures += 1
                        continue

                    primary = nearest(atom_coords, ca_coord, primary_sites)
                    high = nearest(atom_coords, ca_coord, high_sites)
                    supported = nearest(atom_coords, ca_coord, supported_sites)
                    all_result = nearest(atom_coords, ca_coord, all_sites)

                    writer.writerow({
                        "uniprot_accession": accession,
                        "uniprot_residue_number": position,
                        "uniprot_residue_name": clean(chosen["uniprot_residue_name"]).upper(),
                        "pdb_id": pdb_id,
                        "selected_chain_id": selected_chain,
                        "pdb_residue_number": clean(chosen["pdb_residue_number"]),
                        "pdb_residue_name": clean(chosen["pdb_residue_name"]),
                        "coordinate_status": "mapped",
                        "direct_metal_ligand": int(
                            chosen_key in ligand_keys_by_pdb.get(pdb_id, set())
                        ),
                        "nearest_primary_heavy_distance": primary["heavy_distance"],
                        "nearest_primary_ca_distance": primary["ca_distance"],
                        "nearest_primary_site_id": primary["site_id"],
                        "nearest_primary_element": primary["site_element"],
                        "nearest_primary_tier": primary["site_tier"],
                        "nearest_primary_site_chain": primary["site_chain"],
                        "nearest_primary_site_residue": primary["site_residue_number"],
                        "nearest_primary_metalpdb_supported": primary["site_metalpdb_supported"],
                        "nearest_high_heavy_distance": high["heavy_distance"],
                        "nearest_high_ca_distance": high["ca_distance"],
                        "nearest_high_site_id": high["site_id"],
                        "nearest_high_element": high["site_element"],
                        "nearest_supported_heavy_distance": supported["heavy_distance"],
                        "nearest_supported_ca_distance": supported["ca_distance"],
                        "nearest_supported_site_id": supported["site_id"],
                        "nearest_supported_element": supported["site_element"],
                        "nearest_all_heavy_distance": all_result["heavy_distance"],
                        "nearest_all_ca_distance": all_result["ca_distance"],
                        "nearest_all_site_id": all_result["site_id"],
                        "nearest_all_element": all_result["site_element"],
                    })
                    rows_written += 1

    status = "pass" if rows_written > 0 and structure_failures == 0 else "partial"
    summary = {
        "started_at_utc": started,
        "completed_at_utc": now(),
        "structures": len(structures_by_pdb),
        "selected_pairs": len(structures),
        "processed_pairs": processed_pairs,
        "residue_rows": rows_written,
        "coordinate_failures": coordinate_failures,
        "structure_failures": structure_failures,
        "status": status,
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2), flush=True)
    return 0 if status in {"pass", "partial"} and rows_written > 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
