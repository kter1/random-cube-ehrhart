"""Check the release manifest and run the finite tests in isolated interpreters."""
import argparse
from difflib import unified_diff
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TESTS = (
    "check_finite", "check_eulerian", "check_window", "check_cube",
    "check_chambers", "check_degenerate", "check_rates", "check_joint",
)
FILES = {
    ".gitattributes", ".gitignore", ".github/ISSUE_TEMPLATE/review.md",
    ".github/workflows/verify.yml", "CITATION.cff", "README.md", "REVIEW.md",
    "verify.py", "paper/random-cube-ehrhart.tex", "paper/random-cube-ehrhart.pdf",
    "paper/fixed-size.tex", "paper/fixed-size.pdf",
    *(f"verification/{name}.py" for name in TESTS),
    *(f"verification/expected/{name}.txt" for name in TESTS),
}


def check_manifest():
    remaining = FILES.copy()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, separator, name = line.partition("  ")
        if not separator or name not in remaining or not re.fullmatch("[a-f0-9]{64}", digest):
            raise ValueError(f"malformed, unexpected or duplicate manifest entry {line!r}")
        remaining.remove(name)
        path = ROOT / name
        if path.resolve() != path or not path.is_file():
            raise ValueError(f"missing or indirect path {name}")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
    if remaining:
        raise ValueError("missing manifest entries for " + ", ".join(sorted(remaining)))
    print(f"PASS  SHA-256 for all {len(FILES)} listed files", flush=True)


def run_test(name):
    script = ROOT / "verification" / f"{name}.py"
    reference = ROOT / "verification" / "expected" / f"{name}.txt"
    expected = reference.read_text(encoding="utf-8")
    result = subprocess.run(
        [sys.executable, "-I", "-B", str(script)], cwd=ROOT, stdout=subprocess.PIPE,
        text=True, encoding="utf-8", check=True,
    )
    if result.stdout != expected:
        diff = unified_diff(expected.splitlines(True), result.stdout.splitlines(True),
                            fromfile=reference.name, tofile=script.name)
        sys.stderr.writelines(diff)
        raise ValueError(f"unexpected output from {script.name}")
    print(f"PASS  {script.name} matched {reference.name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--integrity-only", action="store_true",
                        help="check the release manifest without running the programs")
    args = parser.parse_args()
    if sys.version_info < (3, 10):
        raise ValueError("Python 3.10 or later is required")
    if not __debug__:
        raise ValueError("Run without -O so the assertions execute.")
    check_manifest()
    if not args.integrity_only:
        for name in TESTS:
            run_test(name)
        print(f"All {len(TESTS)} finite checks passed. The asymptotic proofs require review.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"FAIL  {error}")
