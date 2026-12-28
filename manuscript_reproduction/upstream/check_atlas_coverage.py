"""Count assembly-source coverage in the frozen public cohorts. Read-only, no IDs printed."""
import argparse
import collections
import csv
import gzip
from pathlib import Path
import sys

ATLAS = "data/interim/experimental_assembly_atlas/20260730T190758Z_stage8f1r/outputs"
ALE = "audits/gps2m_stage2/binhuan_matched_v1_20261121T202904Z/case_strata.tsv"
LTEE = "audits/gps2m_stage3/ltee_structural_v1_20261121T204002Z_lH57Qz/ltee_population_protein_sites.tsv"

def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")

def category(s):
    if s == "annotated_assembly_selected_for_target_chain_coverage":
        return "annotated_target_coverage"
    if s in ("asu_recovery_no_annotated_assembly_contains_all_target_chains",
             "asu_fallback_no_assembly_annotation"):
        return "asu_fallback"
    if s == "preferred_annotated_assembly":
        return "original_preferred_annotated"
    return "missing" if not s else "other"

def main(root):
    ale = {r["stratum_id"] for r in rows(root / ALE) if r["tier"] == "primary_candidate"}
    ltee = {r["stratum_id"] for r in rows(root / LTEE)}
    if (len(ale), len(ltee)) != (553, 1359):
        print("[STOP] Cohort sizes differ:", len(ale), len(ltee))
        return 2
    cohorts = {"Public ALE": ale, "LTEE": ltee}
    seen = collections.Counter()
    counts = collections.defaultdict(collections.Counter)
    for r in rows(root / ATLAS / "stage8f1_mutation_interface_features.tsv.gz"):
        sid = r["stage8f1_site_id"]
        if sid not in ale and sid not in ltee:
            continue
        seen[sid] += 1
        for cohort, ids in cohorts.items():
            if sid not in ids:
                continue
            c = counts[(cohort, category((r.get("assembly_source") or "").strip()))]
            c["rows"] += 1
            if (r.get("assembly_residue_mapped") or "").strip() in ("1", "1.0", "True"):
                c["mapped"] += 1
            if (r.get("insertion_code") or "").strip().lower() not in ("", ".", "?", "nan", "none", "\x00"):
                c["insertion_code_present"] += 1
            for key, label in [("interface_contact_5a", "interface_5"),
                               ("interface_near_8a", "interface_8")]:
                if (r.get(key) or "").strip() in ("1", "1.0", "True"):
                    c[label] += 1
            try:
                d = float(r.get("mutation_to_transition_cofactor_metal_distance_a") or "nan")
                if 0 <= d <= 8:
                    c["metal_8"] += 1
            except ValueError:
                pass
    bad = False
    print("=== GPS2M cohort assembly coverage ===")
    for cohort, ids in cohorts.items():
        missing = len(ids - set(seen))
        duplicate = sum(seen[s] > 1 for s in ids)
        print("[COHORT]", cohort, "sites", len(ids), "missing", missing, "duplicate IDs", duplicate)
        if missing or duplicate:
            bad = True
        for (c, label), values in sorted(counts.items()):
            if c == cohort:
                print("[SOURCE]", label, dict(values))
    print("[LIMIT] Counts use atlas rows linked by site ID; no control distributions recomputed.")
    print("[STATUS]", "REVIEW_REQUIRED" if bad else "COUNTS_COMPLETE")
    return 2 if bad else 0

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    args = p.parse_args()
    sys.exit(main(args.root))
