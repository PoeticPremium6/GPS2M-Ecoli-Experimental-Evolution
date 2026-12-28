"""Verify historical atlas source snapshots without executing them."""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
review = json.loads((root / "provenance/ATLAS_SOURCE_REVIEW.json").read_text())
for name in ("analyze_stage8f1_assembly_shard.py", "analyze_stage8f1r_repair_shard.py",
             "run_stage8f2_matched_null_statistics.py"):
    p = root / "upstream/archived_source" / (name + ".txt")
    if not p.is_file():
        raise SystemExit("[FAIL] Missing " + name)
    actual = hashlib.sha256(p.read_bytes()).hexdigest()
    if actual != review["captured_source_sha256"][name]:
        raise SystemExit("[FAIL] Changed " + name)
print("[PASS] Three archived atlas and matching source snapshots verified")
