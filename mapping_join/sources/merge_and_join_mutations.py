#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path

EXPECTED_ENV = Path(sys.prefix)
SHARD_COUNT = 64


def now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat()


def clean(value: object) -> str:
    text = str(value or "").strip()
    return "" if text in {"", ".", "?", "null", "None"} else text


def merge_files(sources: list[Path], destination: Path) -> tuple[int, list[str]]:
    header: list[str] | None = None
    rows = 0
    with destination.open("w", encoding="utf-8", newline="") as output_handle:
        writer: csv.DictWriter | None = None
        for source in sources:
            with source.open(encoding="utf-8", newline="") as input_handle:
                reader = csv.DictReader(input_handle, delimiter="\t")
                fields = reader.fieldnames or []
                if header is None:
                    header = fields
                    writer = csv.DictWriter(
                        output_handle,
                        fieldnames=header,
                        delimiter="\t",
                        lineterminator="\n",
                    )
                    writer.writeheader()
                elif fields != header:
                    raise RuntimeError(f"Header mismatch: {source}")
                assert writer is not None
                for row in reader:
                    writer.writerow(row)
                    rows += 1
    return rows, header or []


def valid_aa(value: object) -> str:
    text = clean(value).upper()
    return text if len(text) == 1 and text.isalpha() else ""


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--mutations", type=Path, required=True)
    args = parser.parse_args()

    if Path(sys.prefix).resolve() != EXPECTED_ENV.resolve():
        raise RuntimeError(f"Wrong environment: {sys.prefix}")

    run_dir = args.run_dir.resolve()
    merged_dir = run_dir / "merged"
    merged_dir.mkdir(parents=True, exist_ok=True)

    shard_dirs = [run_dir / "distance_shards" / f"shard_{i:03d}" for i in range(SHARD_COUNT)]
    missing = [
        str(path)
        for path in shard_dirs
        if not (path / "summary.json").is_file()
        or not (path / "residue_distance_atlas.tsv").is_file()
    ]
    if missing:
        raise RuntimeError(f"Missing {len(missing)} completed distance shards")

    summaries = [
        json.loads((path / "summary.json").read_text(encoding="utf-8"))
        for path in shard_dirs
    ]

    atlas_path = merged_dir / "residue_distance_atlas.tsv"
    atlas_rows, atlas_header = merge_files(
        [path / "residue_distance_atlas.tsv" for path in shard_dirs],
        atlas_path,
    )
    failure_rows, _ = merge_files(
        [path / "failures.tsv" for path in shard_dirs],
        merged_dir / "failures.tsv",
    )

    atlas: dict[tuple[str, int], dict[str, str]] = {}
    duplicate_atlas_keys = 0
    with atlas_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            accession = clean(row.get("uniprot_accession")).upper()
            position = clean(row.get("uniprot_residue_number"))
            if not accession or not position.isdigit():
                continue
            key = (accession, int(position))
            if key in atlas:
                duplicate_atlas_keys += 1
                continue
            atlas[key] = row

    distance_fields = [
        "pdb_id", "selected_chain_id", "pdb_residue_number",
        "uniprot_residue_name", "direct_metal_ligand",
        "nearest_primary_heavy_distance", "nearest_primary_ca_distance",
        "nearest_primary_site_id", "nearest_primary_element", "nearest_primary_tier",
        "nearest_primary_metalpdb_supported",
        "nearest_high_heavy_distance", "nearest_high_ca_distance",
        "nearest_high_site_id", "nearest_high_element",
        "nearest_supported_heavy_distance", "nearest_supported_ca_distance",
        "nearest_supported_site_id", "nearest_supported_element",
        "nearest_all_heavy_distance", "nearest_all_ca_distance",
        "nearest_all_site_id", "nearest_all_element",
    ]

    event_fields = [
        "source_record_id", "source_dataset", "source_sheet", "source_row",
        "gene_name", "locus_tag", "mutation_detail", "mutation_class",
        "reference_amino_acid", "residue_position", "alternate_amino_acid",
        "uniprot_accession", "uniprot_entry_name", "uniprot_primary_gene",
        "mapping_status", "coverage_status", "coverage_reason",
    ] + distance_fields

    site_aggregates: dict[tuple[str, int, str], dict[str, object]] = {}
    valid_events = 0
    mapped_events = 0
    reference_mismatches = 0
    no_structure_coverage = 0
    invalid_events = 0

    event_path = merged_dir / "mutation_event_distance.tsv"
    with (
        args.mutations.resolve().open(encoding="utf-8", newline="") as input_handle,
        event_path.open("w", encoding="utf-8", newline="") as output_handle,
    ):
        reader = csv.DictReader(input_handle, delimiter="\t")
        writer = csv.DictWriter(
            output_handle,
            fieldnames=event_fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()

        for row in reader:
            if clean(row.get("gps2m_mapping_status")).lower() != "unique":
                continue
            if clean(row.get("mutation_class")).lower() != "amino_acid_substitution":
                continue

            accession = clean(row.get("uniprot_accession")).upper()
            position_text = clean(row.get("residue_position"))
            reference = valid_aa(row.get("reference_amino_acid"))
            alternate = valid_aa(row.get("alternate_amino_acid"))

            if not (accession and position_text.isdigit() and reference and alternate):
                invalid_events += 1
                continue

            position = int(position_text)
            valid_events += 1
            atlas_row = atlas.get((accession, position))
            coverage_status = "unmapped"
            coverage_reason = "no_representative_structure_coordinate"

            protein_sequence = clean(row.get("protein_sequence")).upper()
            if protein_sequence and (
                position < 1
                or position > len(protein_sequence)
                or protein_sequence[position - 1] != reference
            ):
                coverage_reason = "reference_sequence_mismatch"
                reference_mismatches += 1
                atlas_row = None

            if atlas_row is not None:
                sifts_reference = valid_aa(atlas_row.get("uniprot_residue_name"))
                if sifts_reference and sifts_reference != reference:
                    coverage_reason = "sifts_reference_mismatch"
                    reference_mismatches += 1
                    atlas_row = None

            if atlas_row is not None:
                coverage_status = "mapped"
                coverage_reason = ""
                mapped_events += 1
            else:
                no_structure_coverage += 1

            output = {
                "source_record_id": clean(row.get("source_record_id")),
                "source_dataset": clean(row.get("source_dataset")),
                "source_sheet": clean(row.get("source_sheet")),
                "source_row": clean(row.get("source_row")),
                "gene_name": clean(row.get("gene_name")),
                "locus_tag": clean(row.get("locus_tag")),
                "mutation_detail": clean(row.get("mutation_detail")),
                "mutation_class": clean(row.get("mutation_class")),
                "reference_amino_acid": reference,
                "residue_position": position,
                "alternate_amino_acid": alternate,
                "uniprot_accession": accession,
                "uniprot_entry_name": clean(row.get("uniprot_entry_name")),
                "uniprot_primary_gene": clean(row.get("uniprot_primary_gene")),
                "mapping_status": clean(row.get("gps2m_mapping_status")),
                "coverage_status": coverage_status,
                "coverage_reason": coverage_reason,
            }
            for field in distance_fields:
                output[field] = clean(atlas_row.get(field)) if atlas_row else ""
            writer.writerow(output)

            site_key = (accession, position, reference)
            aggregate = site_aggregates.get(site_key)
            if aggregate is None:
                aggregate = {
                    "uniprot_accession": accession,
                    "residue_position": position,
                    "reference_amino_acid": reference,
                    "alternate_amino_acids": set(),
                    "source_datasets": set(),
                    "source_record_ids": set(),
                    "mutation_event_count": 0,
                    "coverage_status": coverage_status,
                    "coverage_reason": coverage_reason,
                    "atlas_row": atlas_row,
                    "gene_names": set(),
                    "locus_tags": set(),
                }
                site_aggregates[site_key] = aggregate

            aggregate["alternate_amino_acids"].add(alternate)
            aggregate["source_datasets"].add(clean(row.get("source_dataset")))
            aggregate["source_record_ids"].add(clean(row.get("source_record_id")))
            aggregate["gene_names"].add(clean(row.get("gene_name")))
            aggregate["locus_tags"].add(clean(row.get("locus_tag")))
            aggregate["mutation_event_count"] = int(aggregate["mutation_event_count"]) + 1

            if aggregate["atlas_row"] is None and atlas_row is not None:
                aggregate["atlas_row"] = atlas_row
                aggregate["coverage_status"] = "mapped"
                aggregate["coverage_reason"] = ""

    site_fields = [
        "uniprot_accession", "residue_position", "reference_amino_acid",
        "alternate_amino_acids", "gene_names", "locus_tags",
        "source_datasets", "source_record_ids", "mutation_event_count",
        "coverage_status", "coverage_reason",
    ] + distance_fields

    site_path = merged_dir / "mutation_site_distance.tsv"
    mapped_sites = 0
    with site_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=site_fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for key in sorted(site_aggregates):
            aggregate = site_aggregates[key]
            atlas_row = aggregate["atlas_row"]
            if atlas_row is not None:
                mapped_sites += 1
            output = {
                "uniprot_accession": aggregate["uniprot_accession"],
                "residue_position": aggregate["residue_position"],
                "reference_amino_acid": aggregate["reference_amino_acid"],
                "alternate_amino_acids": ";".join(sorted(aggregate["alternate_amino_acids"])),
                "gene_names": ";".join(sorted(v for v in aggregate["gene_names"] if v)),
                "locus_tags": ";".join(sorted(v for v in aggregate["locus_tags"] if v)),
                "source_datasets": ";".join(sorted(v for v in aggregate["source_datasets"] if v)),
                "source_record_ids": ";".join(sorted(v for v in aggregate["source_record_ids"] if v)),
                "mutation_event_count": aggregate["mutation_event_count"],
                "coverage_status": aggregate["coverage_status"],
                "coverage_reason": aggregate["coverage_reason"],
            }
            for field in distance_fields:
                output[field] = clean(atlas_row.get(field)) if atlas_row else ""
            writer.writerow(output)

    status = "pass" if atlas_rows > 0 and mapped_sites > 0 else "fail"
    summary = {
        "completed_at_utc": now(),
        "distance_shards": SHARD_COUNT,
        "residue_atlas_rows": atlas_rows,
        "atlas_unique_keys": len(atlas),
        "atlas_duplicate_keys": duplicate_atlas_keys,
        "failure_rows": failure_rows,
        "valid_mutation_events": valid_events,
        "invalid_mutation_events": invalid_events,
        "mapped_mutation_events": mapped_events,
        "unmapped_mutation_events": no_structure_coverage,
        "reference_mismatch_events": reference_mismatches,
        "unique_mutation_sites": len(site_aggregates),
        "mapped_unique_mutation_sites": mapped_sites,
        "mapped_site_fraction": mapped_sites / len(site_aggregates) if site_aggregates else 0.0,
        "status": status,
    }
    (merged_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    print(json.dumps(summary, indent=2), flush=True)
    return 0 if status == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
