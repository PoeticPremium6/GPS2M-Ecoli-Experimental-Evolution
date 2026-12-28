import importlib.util
import unittest
from pathlib import Path

path = Path(__file__).resolve().parents[1] / "scripts/check_replay_report.py"
spec = importlib.util.spec_from_file_location("check_replay_report", path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def complete():
    return {"checks": "PASS", "figures": "rendered", "primary_tests": 12,
            "exploratory_tests": 66, "additional_tests": 24, "grouped_intervals": 64,
            "support_tables_checked": 7, "rpob_glucose_derived": "PASS",
            "rpob_deposited_counts": "not requested",
            "control_reselection": {"assignments": 38240, "matched_primary_counts": True},
            "pixel_identical_png": {k: True for k in list(map(str, range(1, 6))) +
                                    [f"S{i}" for i in range(1, 9)]},
            "S8_panel_pixel_identical_png": {k: True for k in "ABCD"}}


class ReportTests(unittest.TestCase):
    def test_complete_report(self):
        self.assertEqual(module.validate(complete(), require_pixels=True), [])

    def test_missing_figure_fails(self):
        report = complete()
        del report["pixel_identical_png"]["S8"]
        self.assertTrue(module.validate(report))

    def test_pixel_drift_is_optional_gate(self):
        report = complete()
        report["pixel_identical_png"]["3"] = False
        self.assertEqual(module.validate(report), [])
        self.assertTrue(module.validate(report, require_pixels=True))

    def test_rawer_replay_is_not_assumed(self):
        self.assertTrue(module.validate(complete(), require_deposited_counts=True))

    def test_bad_control_reselection_fails(self):
        report = complete()
        report["control_reselection"]["matched_primary_counts"] = False
        self.assertTrue(module.validate(report))


if __name__ == "__main__":
    unittest.main()
