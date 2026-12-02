"""Corrupt saved production CSVs to exercise the actual schema validator."""
import argparse
import contextlib
import csv
import hashlib
import importlib.util
import io
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
SPEC = importlib.util.spec_from_file_location(
    "cycling_csv_audit", ROOT / "tools/validate_cycling_csv_outputs.py")
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)


class CsvSchemaTests(unittest.TestCase):
    def setUp(self):
        workspace = TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.counter = 0

    def fixture(self, source, *, changes=(), rename=None, remove_last=None,
                header_only=False, directory=None):
        """Edit a copy of a real table using its column labels."""
        self.counter += 1
        path = (directory or self.root / str(self.counter)) / source.name
        path.parent.mkdir(parents=True, exist_ok=True)
        with source.open(encoding="utf-8-sig", newline="") as stream:
            header, *rows = csv.reader(stream)
        for row, label, value in changes:
            if source.name == "case_manifest.csv":
                index = next(i for i, record in enumerate(rows) if record[0] == row)
            else:
                index = row - 2
            rows[index][header.index(label)] = value
        if rename:
            before, after = rename
            header[header.index(before)] = after
        if remove_last is not None:
            rows[remove_last - 2].pop()
        with path.open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerows([header] if header_only else [header, *rows])
        steps_file = source.parent / "mechanical_steps.csv"
        steps_copy = path.parent / steps_file.name
        if source.name in AUDIT.MECHANICAL and path != steps_copy and not steps_copy.exists():
            shutil.copyfile(steps_file, steps_copy)
        return path

    def assert_invalid(self, path, *needles, row=None):
        with self.assertRaises(ValueError) as caught:
            AUDIT.table(path)
        message = str(caught.exception)
        self.assertIn(f"{path}:{row}" if row else str(path), message)
        for needle in needles:
            self.assertIn(needle, message)

    def test_validator_run_rejects_corrupted_damage(self):
        directory = self.root / "polluted"
        shutil.copytree(OFF, directory)
        bad = self.fixture(OFF / "cohesive_damage.csv", directory=directory,
                           changes=[(2, "D", "BROKEN_DAMAGE")])
        with self.assertRaisesRegex(ValueError, "BROKEN_DAMAGE"):
            AUDIT.validate_run(directory)
        self.assert_invalid(bad, "D", row=2)

    def test_numeric_text_empty_whitespace_infinite_and_nan(self):
        for value in ("BROKEN_DAMAGE", "", " ", "Inf", "-Inf", "NaN"):
            with self.subTest(value=value):
                bad = self.fixture(OFF / "cohesive_damage.csv", changes=[(2, "D", value)])
                self.assert_invalid(bad, "D", row=2)

    def test_text_columns_require_a_value(self):
        bad = self.fixture(OFF / "mechanical_steps.csv", changes=[(2, "phase", "")])
        self.assert_invalid(bad, "phase", row=2)

    def test_mechanical_booleans_are_exact_tokens(self):
        for filename, label in (("cohesive_damage.csv", "fractured"),
                                ("cohesive_gp_history.csv", "plasticity_enabled")):
            for value in ("0", "1", "TRUE", "garbage", "", "NaN"):
                with self.subTest(filename=filename, value=value):
                    bad = self.fixture(ON / filename, changes=[(2, label, value)])
                    self.assert_invalid(bad, label, row=2)

    def test_gp_and_bulk_reject_pollution(self):
        for filename, label in (("cohesive_gp_history.csv", "D_visc"),
                                ("bulk_plastic_history.csv", "kappa")):
            bad = self.fixture(ON / filename, changes=[(2, label, "bad")])
            self.assert_invalid(bad, label, row=2)

    def test_manifest_nan_only_for_absent_onset(self):
        AUDIT.table(MANIFEST)
        for label in ("case_id", "L_mm", "D_max", "T_max_K"):
            bad = self.fixture(MANIFEST, changes=[(label, "value", "NaN")])
            self.assert_invalid(bad, label)
        bad = self.fixture(MANIFEST, changes=[("t_init_s", "value", "Inf")])
        self.assert_invalid(bad, "t_init_s")
        bad = self.fixture(MANIFEST, changes=[("init_coh_id", "value", "1")])
        self.assert_invalid(bad, "phase must agree with onset ID")
        bad = self.fixture(MANIFEST, changes=[("init_coh_id", "value", "1"),
                                              ("phase_init", "value", "discharge")])
        self.assert_invalid(bad, "t_init_s")

    def test_manifest_onset_and_multiple_angles(self):
        onset = [("theta_pos_over_pi", "1.0;2.0"), ("t_init_s", "0.5"),
                 ("phase_init", "discharge"), ("init_coh_id", "1"),
                 ("init_x_m", "0.001"), ("init_y_m", "0.002")]
        path = self.fixture(MANIFEST, changes=[(field, "value", value) for field, value in onset])
        AUDIT.table(path)
        for value in ("1.0;bad", "1.0;", "NaN", "Inf"):
            bad = self.fixture(MANIFEST, changes=[("theta_pos_over_pi", "value", value)])
            self.assert_invalid(bad, "theta_pos_over_pi")

    def test_manifest_unknown_and_duplicate_keys(self):
        for value in ("unknown_quantity", "case_id"):
            bad = self.fixture(MANIFEST, changes=[("D_max", "key", value)])
            self.assert_invalid(bad, "invalid manifest keys")

    def test_header_and_width_failures(self):
        source = OFF / "cohesive_damage.csv"
        for replacement in ("unknown_quantity", "time_s"):
            bad = self.fixture(source, rename=("D", replacement))
            self.assert_invalid(bad, "unexpected schema", replacement)
        bad = self.fixture(source, remove_last=2)
        self.assert_invalid(bad, "row width differs from header", row=2)

    def test_header_only_bulk_requires_j2_off(self):
        with contextlib.redirect_stdout(io.StringIO()):
            AUDIT.validate_run(OFF)
        directory = self.root / "missing_j2"
        shutil.copytree(ON, directory)
        self.fixture(ON / "bulk_plastic_history.csv", header_only=True, directory=directory)
        with self.assertRaisesRegex(ValueError, "J2 states disagree with step 1"):
            AUDIT.validate_run(directory)

    def test_real_tables_are_unchanged_by_validation(self):
        paths = [directory / name for directory in (OFF, ON) for name in AUDIT.MECHANICAL]
        paths.append(MANIFEST)
        before = {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
        with contextlib.redirect_stdout(io.StringIO()):
            for directory in (OFF, ON):
                AUDIT.validate_run(directory)
        AUDIT.table(MANIFEST)
        self.assertEqual(before, {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("j2_off", type=Path, help="production directory with J2 disabled")
    parser.add_argument("j2_on", type=Path, help="production directory with accepted J2 states")
    parser.add_argument("manifest", type=Path, help="real n20 cycling manifest with no damage onset")
    inputs, unittest_args = parser.parse_known_args()
    OFF, ON, MANIFEST = inputs.j2_off, inputs.j2_on, inputs.manifest
    unittest.main(argv=[sys.argv[0], *unittest_args], verbosity=2)
