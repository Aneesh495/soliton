import subprocess
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "bin" / "soliton"


class MissingOperandTests(unittest.TestCase):
    def test_trailing_binary_operator_is_syntax_error(self):
        for expr in ("1+", "1*", "2*", "(1+)"):
            with self.subTest(expr=expr):
                result = subprocess.run([str(BIN), "-e", expr], text=True, capture_output=True)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stderr.strip(), "'syntax")
                self.assertEqual(result.stdout, "")

    def test_complete_binary_expressions_still_evaluate(self):
        result = subprocess.run([str(BIN), "-e", "1+2"], text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), "3")


if __name__ == "__main__":
    unittest.main()
