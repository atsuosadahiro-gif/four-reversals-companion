"""Recompute the finite certificate and compare all reference bytes and table values."""
from pathlib import Path
from subprocess import check_output, check_call
import sys

root = Path(__file__).resolve().parent
if __name__ == "__main__":
    data = check_output([sys.executable, "-I", "verify.py"], cwd=root)
    if data.replace(b"\r\n", b"\n") != (root / "bounds.csv").read_bytes().replace(b"\r\n", b"\n"):
        raise SystemExit("Generated bounds differ from bounds.csv")
    print("All 38 rows agree with bounds.csv.", flush=True)
    check_call([sys.executable, "-I", "check_tables.py"], cwd=root)
