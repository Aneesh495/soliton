import subprocess
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "bin" / "soliton"


def evaluate(expr):
    return subprocess.run([str(BIN), "-e", expr], text=True, capture_output=True)


class ScientificNotationTests(unittest.TestCase):
    def test_exponent_forms(self):
        cases = {
            "1e3": "1000.000000",
            "1e-3": "0.001000",
            "1.0e-5": "0.000010",
            "1E+2": "100.000000",
            "2*1e-3": "0.002000",
        }
        for expr, expected in cases.items():
            with self.subTest(expr=expr):
                result = evaluate(expr)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.strip(), expected)


if __name__ == "__main__":
    unittest.main()
