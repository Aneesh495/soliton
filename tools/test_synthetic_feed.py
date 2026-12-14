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
