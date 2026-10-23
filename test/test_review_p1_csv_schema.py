"""CSV input regressions using saved history/77 tables; never run Julia."""
from pathlib import Path
import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import shutil
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / Path(__file__).stem
sys.dont_write_bytecode = True
SPEC = importlib.util.spec_from_file_location(
    "cycling_csv_audit", ROOT / "tools/validate_cycling_csv_outputs.py")
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)
OLD = ROOT / "output/czm_cycling/csv_timeline_candidate_equal"
MANIFEST = ROOT / "output/test_cycling_csv_timeline/czm_cycling_n20/candidate_equal/case1/case_manifest.csv"
CURRENT = ROOT / "output/test_czm_output77"


class CsvSchemaTests(unittest.TestCase):
    def setUp(self):
        self.counter = 0

    def fixture(self, source, changes=(), header_only=False):
        """Change a copy of a real CSV; retain the original saved evidence."""
        self.counter += 1
        directory = OUT / self._testMethodName / str(self.counter)
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / source.name
        with source.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.reader(stream))
        for row, column, value in changes:
            rows[row - 1][column - 1] = value
        with path.open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerows(rows[:1] if header_only else rows)
        return path

    def assert_bad(self, path, row, column, label):
        with self.assertRaises(ValueError) as caught:
            AUDIT.table(path)
        message = str(caught.exception)
        for text in (str(path), f"row {row}", f"column {column}", label):
            self.assertIn(text, message)

    def test_real_main_rejects_numeric_text_pollution(self):
        source = OLD / "cohesive_damage.csv"
        polluted = self.fixture(source, [(2, 5, "BROKEN_DAMAGE")])
        original_table = AUDIT.table
        # Redirect exactly one input read to its corrupted copy; all other
        # history/log/metric comparisons remain the real main() path.
        with patch.object(AUDIT, "table", side_effect=lambda path: original_table(
                polluted if path == source else path)), patch.object(
                AUDIT, "OUT", polluted.parent / "audit"), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(ValueError) as caught:
                AUDIT.main()
        self.assertIn("BROKEN_DAMAGE", str(caught.exception))

    def test_real_main_rejects_manifest_infinity(self):
        polluted = self.fixture(MANIFEST, [(10, 2, "Inf")])  # D_max
        original_table = AUDIT.table
        with patch.object(AUDIT, "table", side_effect=lambda path: original_table(
                polluted if path == MANIFEST else path)), patch.object(
                AUDIT, "OUT", polluted.parent / "audit"), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(ValueError) as caught:
                AUDIT.main()
        self.assertIn("D_max", str(caught.exception))

    def test_numeric_text_empty_infinite_and_nan(self):
        for value in ("BROKEN_DAMAGE", "", " ", "Inf", "-Inf", "NaN"):
            with self.subTest(value=value):
                path = self.fixture(OLD / "cohesive_damage.csv", [(2, 5, value)])
                self.assert_bad(path, 2, 5, "D")

    def test_text_columns_must_be_nonempty(self):
        path = self.fixture(OLD / "cohesive_damage.csv", [(2, 2, "")])
        self.assert_bad(path, 2, 2, "phase")

    def test_current_bool_columns_are_not_numeric(self):
        for source, column, label in (
                (CURRENT / "valid/fractured_history_cyc1.csv", 2, "e1"),
                (CURRENT / "valid/cohesive_damage.csv", 11, "fractured"),
                (CURRENT / "valid/cohesive_gp_history.csv", 19, "plasticity_enabled")):
            for value in ("0", "1", "TRUE", "garbage", "", "NaN"):
                with self.subTest(source=source.name, value=value):
                    path = self.fixture(source, [(2, column, value)])
                    self.assert_bad(path, 2, column, label)

    def test_current_gp_and_bulk_numeric_pollution(self):
        for source, column, label in (
                (CURRENT / "valid/cohesive_gp_history.csv", 9, "D_visc"),
                (CURRENT / "plastic/bulk_plastic_history.csv", 7, "kappa")):
            path = self.fixture(source, [(2, column, "bad")])
            self.assert_bad(path, 2, column, label)

    def test_manifest_nan_only_for_absent_onset(self):
        AUDIT.table(MANIFEST)  # actual no-onset NaNs are valid
        for row, key in ((2, "case_id"), (7, "L_mm"), (10, "D_max"), (16, "T_max_K")):
            path = self.fixture(MANIFEST, [(row, 2, "NaN")])
            self.assert_bad(path, row, 2, key)
        for changes, row, key in (
                ([(13, 2, "1"), (12, 2, "discharge")], 11, "t_init_s"),
                ([(11, 2, "Inf")], 11, "t_init_s"),
                ([(13, 2, "1")], 12, "phase_init")):
            path = self.fixture(MANIFEST, changes)
            self.assert_bad(path, row, 2, key)

    def test_manifest_onset_and_multiple_angles(self):
        path = self.fixture(MANIFEST, [
            (5, 2, "1.0;2.0"), (11, 2, "0.5"), (12, 2, "discharge"),
            (13, 2, "1"), (14, 2, "0.001"), (15, 2, "0.002")])
        AUDIT.table(path)
        for value in ("1.0;bad", "1.0;", "NaN", "Inf"):
            bad = self.fixture(MANIFEST, [(5, 2, value)])
            self.assert_bad(bad, 5, 2, "theta_pos_over_pi")

    def test_manifest_unknown_and_duplicate_keys(self):
        for row, value in ((10, "unknown_quantity"), (10, "case_id")):
            path = self.fixture(MANIFEST, [(row, 1, value)])
            self.assert_bad(path, row, 1, value)

    def test_header_and_width_failures_locate_column(self):
        path = self.fixture(OLD / "cohesive_damage.csv", [(1, 5, "unknown_quantity")])
        self.assert_bad(path, 1, 5, "unknown_quantity")
        path = self.fixture(OLD / "cohesive_damage.csv", [(1, 5, "time_s")])
        self.assert_bad(path, 1, 5, "time_s")
        path = self.fixture(OLD / "cohesive_damage.csv")
        rows = list(csv.reader(path.open(encoding="utf-8", newline="")))
        rows[1].pop()
        with path.open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerows(rows)
        self.assert_bad(path, 2, 9, "traction_t_Pa")

    def test_header_only_bulk_requires_j2_off_evidence(self):
        off = self.fixture(CURRENT / "valid/bulk_plastic_history.csv")
        shutil.copyfile(CURRENT / "valid/cohesive_gp_history.csv",
                        off.with_name("cohesive_gp_history.csv"))
        AUDIT.table(off)
        on = self.fixture(CURRENT / "plastic/bulk_plastic_history.csv", header_only=True)
        shutil.copyfile(CURRENT / "plastic/cohesive_gp_history.csv",
                        on.with_name("cohesive_gp_history.csv"))
        self.assert_bad(on, 2, 7, "kappa")
        no_evidence = self.fixture(CURRENT / "valid/bulk_plastic_history.csv")
        self.assert_bad(no_evidence, 2, 7, "plasticity_enabled")

    def test_saved_77_tables_and_bytes(self):
        paths = sorted(CURRENT.glob("valid/*.csv")) + sorted(CURRENT.glob("plastic/*.csv"))
        self.assertEqual(len(paths), 21)
        before = {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
        for path in paths:
            with self.subTest(path=path):
                AUDIT.table(path)
        self.assertEqual(before, {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(CsvSchemaTests)
    buffer = io.StringIO()
    result = unittest.TextTestRunner(stream=buffer, verbosity=2).run(suite)
    print(buffer.getvalue(), end="")
    (OUT / "tests.log").write_text(buffer.getvalue(), encoding="utf-8")
    (OUT / "tests.json").write_text(json.dumps({
        "tests": result.testsRun, "failures": len(result.failures),
        "errors": len(result.errors), "passed": result.wasSuccessful(),
    }, indent=2) + "\n", encoding="utf-8")
    raise SystemExit(0 if result.wasSuccessful() else 1)
