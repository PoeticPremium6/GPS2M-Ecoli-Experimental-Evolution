#!/usr/bin/env python3
"""Validate the recorded scope and figure comparison of a completed replay."""
import argparse
import json
from pathlib import Path


def validate(report, require_pixels=False, require_deposited_counts=False):
    errors = []
    expected = {"checks": "PASS", "figures": "rendered", "primary_tests": 12,
                "exploratory_tests": 66, "additional_tests": 24,
                "grouped_intervals": 64, "support_tables_checked": 7,
                "rpob_glucose_derived": "PASS"}
    for key, value in expected.items():
        if report.get(key) != value:
            errors.append(f"{key}: expected {value!r}, got {report.get(key)!r}")
    for key, keys in (("pixel_identical_png", set(map(str, range(1, 6))) |
                       {f"S{i}" for i in range(1, 9)}),
                      ("S8_panel_pixel_identical_png", set("ABCD"))):
        observed = report.get(key)
        if not isinstance(observed, dict) or set(observed) != keys or any(
                type(value) is not bool for value in observed.values()):
            errors.append(f"{key}: missing, extra, or invalid comparison entries")
        elif require_pixels and not all(observed.values()):
            errors.append(f"{key}: non-identical images: " +
                          ", ".join(sorted(k for k, v in observed.items() if not v)))
    if report.get("rpob_deposited_counts") not in ("PASS", "not requested"):
        errors.append("rpob_deposited_counts: invalid status")
    if require_deposited_counts and report.get("rpob_deposited_counts") != "PASS":
        errors.append("deposited-count replay was not run")
    selection = report.get("control_reselection", {})
    if not isinstance(selection, dict) or selection.get("assignments") != 38240 or \
       selection.get("matched_primary_counts") is not True:
        errors.append("control_reselection: expected 38,240 matched assignments")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--require-pixel-identical", action="store_true")
    parser.add_argument("--require-deposited-counts", action="store_true")
    args = parser.parse_args()
    try:
        report = json.loads(args.report.read_text(encoding="utf-8"))
        if not isinstance(report, dict):
            raise ValueError("report must be a JSON object")
        errors = validate(report, args.require_pixel_identical, args.require_deposited_counts)
    except (OSError, ValueError) as exc:
        raise SystemExit(f"[FAIL] Cannot read replay report: {exc}") from exc
    if errors:
        raise SystemExit("[FAIL] " + "\n[FAIL] ".join(errors))
    for key in ("pixel_identical_png", "S8_panel_pixel_identical_png"):
        data = report[key]
        print(f"[CHECK] {key}: {sum(data.values())}/{len(data)} pixel-identical")
    print("[PASS] Replay report is complete; deposited-count status:", report["rpob_deposited_counts"])
    print("[SCOPE] Derived-input replay; not an atlas rebuild, raw expression processing, or model optimization.")


if __name__ == "__main__":
    main()
