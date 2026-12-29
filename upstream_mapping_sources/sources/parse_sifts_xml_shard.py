#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

from lxml import etree

EXPECTED_ENV = Path(
    "/work_beegfs/sukem113/micromamba/envs/gps2m"
)


def now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat()


def local_name(tag: object) -> str:
    if not isinstance(tag, str):
        return ""
    return tag.rsplit("}", 1)[-1]


def clean(value: object) -> str:
    text = " ".join(str(value or "").replace("\x00", "").split())
    return "" if text in {"", ".", "?"} else text


def attribute(element: etree._Element, name: str) -> str:
    for key, value in element.attrib.items():
        if local_name(key) == name:
            return clean(value)
    return ""


def ancestor_attribute(
    element: etree._Element,
    ancestor_name: str,
    attribute_name: str,
) -> str:
    for ancestor in element.iterancestors():
        if local_name(ancestor.tag) == ancestor_name:
            return attribute(ancestor, attribute_name)
    return ""


def detail_text(element: etree._Element) -> str:
    return clean(" ".join(element.itertext()))


def parse_file(
    path: Path,
    writer: csv.DictWriter,
) -> dict[str, int | str]:
    pdb_id = path.name.split(".", 1)[0].upper()

    residues_seen = 0
    mapping_rows = 0
    observed_rows = 0
    unobserved_rows = 0

    with gzip.open(path, "rb") as source:
        context = etree.iterparse(
            source,
            events=("end",),
            recover=False,
            huge_tree=True,
        )

        for _, residue in context:
            if local_name(residue.tag) != "residue":
                continue

            residues_seen += 1

            pdb_refs: list[etree._Element] = []
            uniprot_refs: list[etree._Element] = []
            details: list[str] = []

            for child in residue:
                child_name = local_name(child.tag)

                if child_name == "crossRefDb":
                    source_name = attribute(
                        child,
                        "dbSource",
                    ).upper()

                    if source_name == "PDB":
                        pdb_refs.append(child)
                    elif source_name == "UNIPROT":
                        uniprot_refs.append(child)

                elif child_name == "residueDetail":
                    text = detail_text(child)

                    if text:
                        details.append(text)

            normalized_details = " | ".join(details)
            normalized_lower = normalized_details.lower()

            not_observed = (
                "not_observed" in normalized_lower
                or "not observed" in normalized_lower
            )

            if not pdb_refs or not uniprot_refs:
                residue.clear()
                continue

            entity_id = ancestor_attribute(
                residue,
                "entity",
                "entityId",
            )

            segment_id = ancestor_attribute(
                residue,
                "segment",
                "segId",
            )

            pdbe_number = attribute(residue, "dbResNum")
            pdbe_name = (
                attribute(residue, "dbResName")
                or attribute(residue, "dbResMon")
            )

            for pdb_ref in pdb_refs:
                pdb_chain = attribute(
                    pdb_ref,
                    "dbChainId",
                )

                pdb_number = attribute(
                    pdb_ref,
                    "dbResNum",
                )

                pdb_name = (
                    attribute(pdb_ref, "dbResName")
                    or attribute(pdb_ref, "dbResMon")
                )

                for uniprot_ref in uniprot_refs:
                    accession = attribute(
                        uniprot_ref,
                        "dbAccessionId",
                    )

                    uniprot_number = attribute(
                        uniprot_ref,
                        "dbResNum",
                    )

                    if not accession or not uniprot_number:
                        continue

                    writer.writerow(
                        {
                            "pdb_id": pdb_id,
                            "entity_id": entity_id,
                            "segment_id": segment_id,
                            "pdbe_residue_number": pdbe_number,
                            "pdbe_residue_name": pdbe_name,
                            "pdb_chain_id": pdb_chain,
                            "pdb_residue_number": pdb_number,
                            "pdb_residue_name": pdb_name,
                            "uniprot_accession": accession,
                            "uniprot_residue_number": uniprot_number,
                            "uniprot_residue_name": (
                                attribute(
                                    uniprot_ref,
                                    "dbResName",
                                )
                                or attribute(
                                    uniprot_ref,
                                    "dbResMon",
                                )
                            ),
                            "residue_observed": (
                                "0" if not_observed else "1"
                            ),
                            "residue_details": normalized_details,
                            "mapping_source": "SIFTS_XML",
                        }
                    )

                    mapping_rows += 1

                    if not_observed:
                        unobserved_rows += 1
                    else:
                        observed_rows += 1

            residue.clear()
            parent = residue.getparent()

            if parent is not None:
                while residue.getprevious() is not None:
                    del parent[0]

    return {
        "pdb_id": pdb_id,
        "residues_seen": residues_seen,
        "mapping_rows": mapping_rows,
        "observed_rows": observed_rows,
        "unobserved_rows": unobserved_rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--task-id", type=int, required=True)
    parser.add_argument("--task-count", type=int, required=True)
    args = parser.parse_args()

    # The original cluster-specific environment guard is removed for portability.

    input_dir = args.input_dir.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    files = sorted(input_dir.glob("*.xml.gz"))

    selected = [
        path
        for index, path in enumerate(files)
        if index % args.task_count == args.task_id
    ]

    mapping_fields = [
        "pdb_id",
        "entity_id",
        "segment_id",
        "pdbe_residue_number",
        "pdbe_residue_name",
        "pdb_chain_id",
        "pdb_residue_number",
        "pdb_residue_name",
        "uniprot_accession",
        "uniprot_residue_number",
        "uniprot_residue_name",
        "residue_observed",
        "residue_details",
        "mapping_source",
    ]

    status_fields = [
        "pdb_id",
        "source_file",
        "status",
        "residues_seen",
        "mapping_rows",
        "observed_rows",
        "unobserved_rows",
        "error",
    ]

    mapping_rows = 0
    observed_rows = 0
    unobserved_rows = 0
    mapped_files = 0
    files_without_mapping = 0
    parse_failures = 0
    started = now()

    with (
        (output_dir / "residue_uniprot_map.tsv").open(
            "w",
            encoding="utf-8",
            newline="",
        ) as mapping_handle,
        (output_dir / "file_status.tsv").open(
            "w",
            encoding="utf-8",
            newline="",
        ) as status_handle,
    ):
        mapping_writer = csv.DictWriter(
            mapping_handle,
            fieldnames=mapping_fields,
            delimiter="\t",
            lineterminator="\n",
        )

        status_writer = csv.DictWriter(
            status_handle,
            fieldnames=status_fields,
            delimiter="\t",
            lineterminator="\n",
        )

        mapping_writer.writeheader()
        status_writer.writeheader()

        for completed, path in enumerate(selected, start=1):
            pdb_id = path.name.split(".", 1)[0].upper()

            try:
                result = parse_file(path, mapping_writer)

                file_mapping_rows = int(result["mapping_rows"])
                mapping_rows += file_mapping_rows
                observed_rows += int(result["observed_rows"])
                unobserved_rows += int(result["unobserved_rows"])

                if file_mapping_rows:
                    mapped_files += 1
                    file_status = "mapped"
                else:
                    files_without_mapping += 1
                    file_status = "no_pdb_uniprot_mapping"

                status_writer.writerow(
                    {
                        "pdb_id": pdb_id,
                        "source_file": str(path),
                        "status": file_status,
                        "residues_seen": result["residues_seen"],
                        "mapping_rows": file_mapping_rows,
                        "observed_rows": result["observed_rows"],
                        "unobserved_rows": result["unobserved_rows"],
                        "error": "",
                    }
                )

            except Exception as error:
                parse_failures += 1

                status_writer.writerow(
                    {
                        "pdb_id": pdb_id,
                        "source_file": str(path),
                        "status": "parse_failure",
                        "residues_seen": 0,
                        "mapping_rows": 0,
                        "observed_rows": 0,
                        "unobserved_rows": 0,
                        "error": (
                            f"{type(error).__name__}: {error}"
                        ),
                    }
                )

            if completed % 25 == 0 or completed == len(selected):
                print(
                    f"task={args.task_id} "
                    f"files={completed}/{len(selected)} "
                    f"mapped_files={mapped_files} "
                    f"rows={mapping_rows} "
                    f"failures={parse_failures}",
                    flush=True,
                )

    status = (
        "pass"
        if parse_failures == 0 and mapping_rows > 0
        else "fail"
    )

    summary = {
        "task_id": args.task_id,
        "task_count": args.task_count,
        "started_at_utc": started,
        "completed_at_utc": now(),
        "files_available": len(files),
        "files_selected": len(selected),
        "mapped_files": mapped_files,
        "files_without_mapping": files_without_mapping,
        "mapping_rows": mapping_rows,
        "observed_rows": observed_rows,
        "unobserved_rows": unobserved_rows,
        "parse_failures": parse_failures,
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
