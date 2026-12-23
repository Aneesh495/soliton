import pathlib
import shutil
import subprocess
import sys
import tempfile
import unittest


class HygieneTest(unittest.TestCase):
    def test_invalid_utf8_is_reported_as_failure(self):
        with tempfile.TemporaryDirectory() as temp:
            root = pathlib.Path(temp)
            (root / "tools").mkdir()
            script = root / "tools" / "verify_clean.py"
            shutil.copyfile(pathlib.Path(__file__).with_name("verify_clean.py"), script)
            invalid = root / "source.py"
            invalid.write_bytes(b"abc\xff")
            result = subprocess.run([sys.executable, str(script)], capture_output=True,
                                    text=True, timeout=5)
            self.assertEqual(result.returncode, 1, result.stdout)
            self.assertIn(str(invalid), result.stdout)
            self.assertIn("UTF-8", result.stdout)
            invalid.write_bytes(b"valid UTF-8")
            self.assertEqual(subprocess.run([sys.executable, str(script)],
                             capture_output=True, timeout=5).returncode, 0)

    def test_only_exact_generated_directory_names_are_skipped(self):
        with tempfile.TemporaryDirectory() as temp:
            root = pathlib.Path(temp)
            (root / "tools").mkdir()
            script = root / "tools" / "verify_clean.py"
            shutil.copyfile(pathlib.Path(__file__).with_name("verify_clean.py"), script)
            for directory in ("combined", "objects", "bin", "obj", ".git"):
                (root / directory).mkdir()
            for directory in ("bin", "obj", ".git"):
                (root / directory / "ignored.py").write_text("\u2014", encoding="utf-8")
            self.assertEqual(subprocess.run([sys.executable, str(script)], capture_output=True).returncode, 0)
            for directory in ("combined", "objects"):
                with self.subTest(directory=directory):
                    path = root / directory / "source.py"
                    path.write_text("\u2014", encoding="utf-8")
                    result = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)
                    self.assertEqual(result.returncode, 1, result.stdout)
                    self.assertIn(str(path), result.stdout)
                    path.unlink()


if __name__ == "__main__":
    unittest.main()
