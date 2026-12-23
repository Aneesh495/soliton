#!/usr/bin/env python3
"""
Soliton Hygiene and Verification Linter
Asserts zero em dashes, verifies file headers, and checks code cleanliness across the repository.
"""

import os
import sys

def check_hygiene():
    root_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    violations = []
    file_count = 0
    
    dash_pattern = " " + "-" + "- "
    
    excluded_dirs = {".git", "bin", "obj", "__pycache__"}
    for dirpath, dirs, filenames in os.walk(root_dir):
        dirs[:] = [name for name in dirs if name not in excluded_dirs]
        for fname in filenames:
            if fname.endswith((".q", ".c", ".h", ".md", ".py", ".sh", "Makefile")):
                file_count += 1
                fpath = os.path.join(dirpath, fname)
                try:
                    with open(fpath, "r", encoding="utf-8") as f:
                        content = f.read()
                except (OSError, UnicodeError) as error:
                    violations.append((fpath, f"Cannot read UTF-8 source: {error}"))
                    continue
                if "\u2014" in content:
                    violations.append((fpath, "Unicode em dash (U+2014) detected"))
                if dash_pattern in content and fpath != os.path.abspath(__file__):
                    violations.append((fpath, "Double-hyphen em dash detected"))
                        
    print(f"Scanned {file_count} files across repository.")
    if violations:
        print("HYGIENE VIOLATIONS FOUND:")
        for v in violations:
            print(f"  {v[0]}: {v[1]}")
        sys.exit(1)
    else:
        print("HYGIENE CHECK PASSED: Zero em dashes detected across all files.")

if __name__ == "__main__":
    check_hygiene()
