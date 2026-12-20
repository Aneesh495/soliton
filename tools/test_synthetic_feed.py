import csv
import tempfile
import unittest
from pathlib import Path

from synthetic_feed import generate_synthetic_data


class SyntheticFeedCsvTest(unittest.TestCase):
    fields = [
        "time_nanos", "sym", "price", "size", "side",
        "bestBid", "bestAsk", "midPrice",
    ]

    def test_cli_can_generate_a_fixture_outside_the_source_tree(self):
        import subprocess
        import sys

        with tempfile.TemporaryDirectory() as directory:
            script = Path(__file__).with_name("synthetic_feed.py").resolve()
            destination = Path(directory) / "fixture folder" / "ticks.csv"
            result = subprocess.run(
                [sys.executable, str(script), "--seed", "17", "--output", str(destination)],
                cwd=directory, text=True, capture_output=True, timeout=10,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with destination.open(newline="", encoding="utf-8") as handle:
                rows = csv.DictReader(handle)
                self.assertEqual(rows.fieldnames, self.fields)
                self.assertEqual(sum(1 for _ in rows), 5000)

    def test_zero_events_writes_a_header_only_fixture(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "nested" / "empty.csv"
            self.assertEqual(generate_synthetic_data(num_events=0, output_csv=path), [])
            with path.open(newline="", encoding="utf-8") as stream:
                reader = csv.DictReader(stream)
                self.assertEqual(reader.fieldnames, self.fields)
                self.assertEqual(list(reader), [])

    def test_negative_count_does_not_overwrite_existing_fixture(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ticks.csv"
            path.write_bytes(b"existing fixture")
            try:
                with self.assertRaisesRegex(ValueError, "non-negative"):
                    generate_synthetic_data(num_events=-1, output_csv=path)
            finally:
                self.assertEqual(path.read_bytes(), b"existing fixture")

    def test_invalid_starting_prices_do_not_overwrite_existing_fixture(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ticks.csv"
            path.write_bytes(b"existing fixture")
            for price in (float("nan"), float("inf"), -float("inf"), 0, -1):
                with self.subTest(price=price):
                    with self.assertRaisesRegex(ValueError, "initial_price"):
                        generate_synthetic_data(2, price, path, seed=7)
            self.assertEqual(path.read_bytes(), b"existing fixture")

    def test_failed_csv_write_preserves_existing_fixture_and_cleans_up(self):
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            destination = root / "ticks.csv"
            destination.write_bytes(b"existing fixture")

            def write_partial_then_fail(writer, rows):
                writer.writerow(rows[0])
                raise OSError("disk full")

            with patch.object(csv.DictWriter, "writerows", write_partial_then_fail):
                with self.assertRaisesRegex(OSError, "disk full"):
                    generate_synthetic_data(2, output_csv=destination, seed=17)

            self.assertEqual(destination.read_bytes(), b"existing fixture")
            self.assertEqual(list(root.iterdir()), [destination])

    def test_successful_csv_replacement_preserves_file_permissions(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ticks.csv"
            path.write_bytes(b"old")
            path.chmod(0o640)
            generate_synthetic_data(1, output_csv=path, seed=17)
            self.assertEqual(path.stat().st_mode & 0o777, 0o640)
            self.assertNotEqual(path.read_bytes(), b"old")

    def test_nonempty_output_keeps_the_same_order_and_values(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "one.csv"
            [event] = generate_synthetic_data(num_events=1, output_csv=path)
            with path.open(newline="", encoding="utf-8") as stream:
                reader = csv.DictReader(stream)
                self.assertEqual(reader.fieldnames, self.fields)
                self.assertEqual(list(reader), [
                    {key: str(event[key]) for key in self.fields},
                ])

    def test_seed_replays_exact_csv_without_consuming_global_random_state(self):
        import random
        state = random.getstate()
        with tempfile.TemporaryDirectory() as directory:
            first = Path(directory) / "one.csv"
            second = Path(directory) / "two.csv"
            a = generate_synthetic_data(num_events=32, output_csv=first, seed=17)
            b = generate_synthetic_data(num_events=32, output_csv=second, seed=17)
            self.assertEqual(random.getstate(), state)
            self.assertEqual(a, b)
            self.assertEqual(first.read_bytes(), second.read_bytes())
            self.assertNotEqual(a, generate_synthetic_data(num_events=32, seed=18))

    def test_unavailable_stream_exits_nonzero_and_keeps_the_csv(self):
        from contextlib import redirect_stderr, redirect_stdout
        from io import StringIO
        import sys
        from unittest.mock import patch

        from synthetic_feed import main

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ticks.csv"
            stderr = StringIO()
            with patch.object(sys, "argv", ["feed", "--output", str(path), "--stream"]), \
                 patch("socket.socket.connect", side_effect=ConnectionRefusedError("refused")), \
                 patch("socket.create_connection", side_effect=ConnectionRefusedError("refused")), \
                 redirect_stderr(stderr), redirect_stdout(StringIO()):
                self.assertEqual(main(), 1)
            self.assertIn("Could not stream to 127.0.0.1:5001", stderr.getvalue())
            with path.open(newline="", encoding="utf-8") as stream:
                self.assertEqual(sum(1 for _ in csv.DictReader(stream)), 5000)
