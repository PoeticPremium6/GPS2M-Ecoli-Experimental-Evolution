"""Check author-reported HPC source aggregates against frozen Table S4."""
import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
report = json.loads((root / "provenance/ATLAS_COHORT_COVERAGE_REPORTED.json").read_text())
with (root / "tables/Table_S4_Matched_structural_outcomes.tsv").open(newline="") as f:
    table = {(r["selection"], r["outcome"]): r for r in csv.DictReader(f, delimiter="\t")}
for cohort, data in report["cohorts"].items():
    assert data["missing_ids"] == data["duplicate_ids"] == 0
    sources = list(data["sources"].values())
    assert sum(s["rows"] for s in sources) == data["sites"]
    assert sum(s["mapped"] for s in sources) == data["sites"]
    for field, outcome in [("interface_5", "interface_contact_5a"),
                           ("interface_8", "interface_near_8a"),
                           ("metal_8", "transition_metal_near_8a")]:
        row = table[(cohort, outcome)]
        assert int(row["sites"]) == data["sites"]
        assert sum(s.get(field, 0) for s in sources) == int(row["observed"]), (cohort, field)
print("[PASS] Reported cohort coverage and six observed counts match Table S4")
