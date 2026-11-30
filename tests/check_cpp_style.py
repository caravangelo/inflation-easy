"""Check the C++ line-length ceiling, indentation tabs, and blank-line spacing."""

from pathlib import Path
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    passed = True
    for directory in (root / "src", root / "tests"):
        for path in sorted(directory.rglob("*")):
            if path.suffix not in {".cpp", ".cc", ".cxx", ".h", ".hh", ".hpp", ".hxx"}:
                continue
            previous_blank = False
            for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
                width = len(line.expandtabs(4))
                blank = not line.strip()
                if "\t" in line[:len(line) - len(line.lstrip())]:
                    print(f"{path.relative_to(root)}:{number}: use spaces for indentation")
                    passed = False
                if width > 120:
                    print(f"{path.relative_to(root)}:{number}: {width} columns (maximum 120)")
                    passed = False
                if blank and previous_blank:
                    print(f"{path.relative_to(root)}:{number}: consecutive blank lines")
                    passed = False
                previous_blank = blank
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
