#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path

EXPECTED_ENV = Path("/work_beegfs/sukem113/micromamba/envs/gps2m")
SHARD_COUNT = 64


def now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat()


def clean(value: object) -> str:
    text = str(value or "").strip()
    return "" if text in {"", ".", "?", "null", "None"} else text


def as_int(value: object, default: int = 10**9) -> int:
    try:
        return int(float(clean(value)))
    except (TypeError, ValueError):
        return default


def as_float(value: object, default: float = float("-inf")) -> float:
    try:
        return float(clean(value))
    except (TypeError, ValueError):
        return default


def shard_for(pdb_id: str) -> int:
    digest = hashlib.sha1(pdb_id.upper().encode("utf-8")).hexdigest()
    return int(digest[:8], 16) % SHARD_COUNT


def norm_residue(number: object, insertion: object = "") -> str:
    number_text = clean(number).upper().replace(" ", "")
    insertion_text = clean(insertion).upper().replace(" ", "")
    if not number_text:
        return ""
    if insertion_text and not number_text.endswith(insertion_text):
        return f"{number_text}{insertion_text}"
    return number_text


def norm_atom(value: object) -> str:
    return clean(value).upper().replace(" ", "")


def norm_chain(value: object) -> str:
    return clean(value).upper()


def read_mutated_accessions(path: Path) -> set[str]:
    accessions: set[str] = set()
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if clean(row.get("gps2m_mapping_status")).lower() != "unique":
                continue
            if clean(row.get("mutation_class")).lower() != "amino_acid_substitution":
                continue
            accession = clean(row.get("uniprot_accession")).upper()
            position = clean(row.get("residue_position"))
            if accession and position.isdigit():
                accessions.add(accession)
    return accessions


def select_representatives(
    candidates_path: Path,
    mutated_accessions: set[str],
) -> dict[str, dict[str, str]]:
    selected: dict[str, dict[str, str]] = {}
    with candidates_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            accession = clean(row.get("uniprot_accession")).upper()
            pdb_id = clean(row.get("pdb_id")).upper()
            if accession not in mutated_accessions or not pdb_id:
                continue
            candidate_key = (
                as_int(row.get("representative_rank")),
                -as_float(row.get("selection_score")),
                pdb_id,
            )
            current = selected.get(accession)
            if current is None:
                row["_candidate_key"] = json.dumps(candidate_key)
                selected[accession] = row
                continue
            current_key = tuple(json.loads(current["_candidate_key"]))
            if candidate_key < current_key:
                row["_candidate_key"] = json.dumps(candidate_key)
                selected[accession] = row
    return selected


def load_structure_sources(path: Path) -> dict[str, dict[str, str]]:
    result: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            pdb_id = clean(row.get("pdb_id")).upper()
            if pdb_id and pdb_id not in result:
                result[pdb_id] = row
    return result


def load_metalpdb_keys(path: Path) -> tuple[dict[tuple[str, ...], set[str]], dict[tuple[str, ...], set[str]]]:
    atom_keys: dict[tuple[str, ...], set[str]] = defaultdict(set)
    residue_keys: dict[tuple[str, ...], set[str]] = defaultdict(set)
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            pdb_id = clean(row.get("pdb_id")).upper()
            element = clean(row.get("element")).upper()
            chain = norm_chain(row.get("chain_id"))
            residue = norm_residue(row.get("residue_number"))
            atom = norm_atom(row.get("atom_name"))
            metal_id = clean(row.get("metalpdb_metal_id"))
            if not (pdb_id and element and residue and metal_id):
                continue
            residue_keys[(pdb_id, element, chain, residue)].add(metal_id)
            if atom:
                atom_keys[(pdb_id, element, chain, residue, atom)].add(metal_id)
    return atom_keys, residue_keys


def open_sharded_writers(root: Path, filename: str, fields: list[str]):
    handles = []
    writers = []
    for shard_id in range(SHARD_COUNT):
        shard_dir = root / f"shard_{shard_id:03d}"
        shard_dir.mkdir(parents=True, exist_ok=True)
        handle = (shard_dir / filename).open("w", encoding="utf-8", newline="")
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        handles.append(handle)
        writers.append(writer)
    return handles, writers


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutations", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--sifts", type=Path, required=True)
    parser.add_argument("--metal-sites", type=Path, required=True)
    parser.add_argument("--metal-ligands", type=Path, required=True)
    parser.add_argument("--metalpdb-metals", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    # The original cluster-specific environment guard is removed for portability.

    output_dir = args.output_dir.resolve()
    shard_root = output_dir / "shards"
    output_dir.mkdir(parents=True, exist_ok=True)
    started = now()

    mutated_accessions = read_mutated_accessions(args.mutations.resolve())
    selected = select_representatives(args.candidates.resolve(), mutated_accessions)
    structures = load_structure_sources(args.structures.resolve())

    structure_fields = [
        "uniprot_accession", "pdb_id", "source_file", "representative_rank",
        "selection_score", "metal_sites", "metal_elements",
        "high_confidence_sites", "medium_confidence_sites",
        "experimental_method", "resolution_angstrom", "deposition_date", "title",
    ]
    sifts_fields = [
        "pdb_id", "uniprot_accession", "pdb_chain_id", "pdb_residue_number",
        "pdb_residue_name", "uniprot_residue_number", "uniprot_residue_name",
    ]
    site_fields = [
        "metal_site_id", "pdb_id", "chain_id", "residue_name", "residue_number",
        "insertion_code", "atom_name", "element", "x", "y", "z",
        "confidence_tier", "metalpdb_supported", "metalpdb_match_tier",
        "metalpdb_candidate_count", "metalpdb_metal_ids",
    ]
    ligand_fields = [
        "metal_site_id", "pdb_id", "ligand_chain_id", "ligand_residue_name",
        "ligand_residue_number", "ligand_insertion_code",
    ]

    structure_handles, structure_writers = open_sharded_writers(
        shard_root, "structures.tsv", structure_fields
    )
    sifts_handles, sifts_writers = open_sharded_writers(
        shard_root, "sifts.tsv", sifts_fields
    )
    site_handles, site_writers = open_sharded_writers(
        shard_root, "metal_sites.tsv", site_fields
    )
    ligand_handles, ligand_writers = open_sharded_writers(
        shard_root, "metal_ligands.tsv", ligand_fields
    )

    selected_pairs: set[tuple[str, str]] = set()
    selected_pdbs: set[str] = set()
    missing_structure_files = 0

    for accession, row in sorted(selected.items()):
        pdb_id = clean(row.get("pdb_id")).upper()
        structure = structures.get(pdb_id, {})
        source_file = clean(structure.get("source_file"))
        if not source_file or not Path(source_file).is_file():
            missing_structure_files += 1
            continue
        selected_pairs.add((pdb_id, accession))
        selected_pdbs.add(pdb_id)
        shard_id = shard_for(pdb_id)
        structure_writers[shard_id].writerow({
            "uniprot_accession": accession,
            "pdb_id": pdb_id,
            "source_file": source_file,
            "representative_rank": clean(row.get("representative_rank")),
            "selection_score": clean(row.get("selection_score")),
            "metal_sites": clean(row.get("metal_sites")),
            "metal_elements": clean(row.get("metal_elements")),
            "high_confidence_sites": clean(row.get("high_confidence_sites")),
            "medium_confidence_sites": clean(row.get("medium_confidence_sites")),
            "experimental_method": clean(row.get("experimental_method")),
            "resolution_angstrom": clean(row.get("resolution_angstrom")),
            "deposition_date": clean(row.get("deposition_date")),
            "title": clean(row.get("title")),
        })

    atom_keys, residue_keys = load_metalpdb_keys(args.metalpdb_metals.resolve())

    selected_site_ids: set[str] = set()
    primary_site_count = 0
    supported_site_count = 0
    site_count = 0

    with args.metal_sites.resolve().open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            pdb_id = clean(row.get("pdb_id")).upper()
            if pdb_id not in selected_pdbs:
                continue
            site_id = clean(row.get("metal_site_id"))
            element = clean(row.get("element")).upper()
            chain = norm_chain(row.get("chain_id"))
            residue = norm_residue(row.get("residue_number"), row.get("insertion_code"))
            atom = norm_atom(row.get("atom_name"))

            atom_matches = atom_keys.get((pdb_id, element, chain, residue, atom), set())
            residue_matches = residue_keys.get((pdb_id, element, chain, residue), set())

            if atom_matches:
                match_tier = "exact_atom"
                matches = atom_matches
            elif residue_matches:
                match_tier = "exact_residue"
                matches = residue_matches
            else:
                match_tier = "none"
                matches = set()

            supported = int(bool(matches))
            tier = clean(row.get("confidence_tier"))
            if tier in {"candidate_high", "candidate_medium"}:
                primary_site_count += 1
            if supported:
                supported_site_count += 1

            selected_site_ids.add(site_id)
            site_count += 1
            shard_id = shard_for(pdb_id)
            site_writers[shard_id].writerow({
                "metal_site_id": site_id,
                "pdb_id": pdb_id,
                "chain_id": clean(row.get("chain_id")),
                "residue_name": clean(row.get("residue_name")),
                "residue_number": clean(row.get("residue_number")),
                "insertion_code": clean(row.get("insertion_code")),
                "atom_name": clean(row.get("atom_name")),
                "element": element,
                "x": clean(row.get("x")),
                "y": clean(row.get("y")),
                "z": clean(row.get("z")),
                "confidence_tier": tier,
                "metalpdb_supported": supported,
                "metalpdb_match_tier": match_tier,
                "metalpdb_candidate_count": len(matches),
                "metalpdb_metal_ids": ";".join(sorted(matches)),
            })

    ligand_count = 0
    with args.metal_ligands.resolve().open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            site_id = clean(row.get("metal_site_id"))
            if site_id not in selected_site_ids:
                continue
            pdb_id = clean(row.get("pdb_id")).upper()
            ligand_writers[shard_for(pdb_id)].writerow({
                "metal_site_id": site_id,
                "pdb_id": pdb_id,
                "ligand_chain_id": clean(row.get("ligand_chain_id")),
                "ligand_residue_name": clean(row.get("ligand_residue_name")),
                "ligand_residue_number": clean(row.get("ligand_residue_number")),
                "ligand_insertion_code": clean(row.get("ligand_insertion_code")),
            })
            ligand_count += 1

    sifts_rows = 0
    pair_rows: dict[tuple[str, str], int] = defaultdict(int)
    with args.sifts.resolve().open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if clean(row.get("residue_observed")) != "1":
                continue
            pdb_id = clean(row.get("pdb_id")).upper()
            accession = clean(row.get("uniprot_accession")).upper()
            pair = (pdb_id, accession)
            if pair not in selected_pairs:
                continue
            pdb_residue_number = clean(row.get("pdb_residue_number"))
            uniprot_position = clean(row.get("uniprot_residue_number"))
            if not pdb_residue_number or not uniprot_position.isdigit():
                continue
            sifts_writers[shard_for(pdb_id)].writerow({
                "pdb_id": pdb_id,
                "uniprot_accession": accession,
                "pdb_chain_id": clean(row.get("pdb_chain_id")),
                "pdb_residue_number": pdb_residue_number,
                "pdb_residue_name": clean(row.get("pdb_residue_name")),
                "uniprot_residue_number": uniprot_position,
                "uniprot_residue_name": clean(row.get("uniprot_residue_name")).upper(),
            })
            sifts_rows += 1
            pair_rows[pair] += 1

    for handle in structure_handles + sifts_handles + site_handles + ligand_handles:
        handle.close()

    coverage_path = output_dir / "selected_structure_coverage.tsv"
    with coverage_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["pdb_id", "uniprot_accession", "sifts_rows", "usable"])
        for pdb_id, accession in sorted(selected_pairs):
            count = pair_rows.get((pdb_id, accession), 0)
            writer.writerow([pdb_id, accession, count, int(count > 0)])

    usable_pairs = sum(count > 0 for count in pair_rows.values())
    status = "pass" if selected_pairs and sifts_rows and primary_site_count else "fail"
    summary = {
        "started_at_utc": started,
        "completed_at_utc": now(),
        "mutation_accessions": len(mutated_accessions),
        "selected_accessions": len(selected_pairs),
        "selected_pdb_ids": len(selected_pdbs),
        "usable_selected_pairs": usable_pairs,
        "missing_structure_files": missing_structure_files,
        "selected_metal_sites": site_count,
        "primary_metal_sites": primary_site_count,
        "metalpdb_supported_sites": supported_site_count,
        "selected_ligands": ligand_count,
        "selected_sifts_rows": sifts_rows,
        "shard_count": SHARD_COUNT,
        "status": status,
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2), flush=True)
    return 0 if status == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
