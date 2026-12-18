"""Verify the repository from a clean checkout, without network access or local project files."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_file(root, rel, expected):
    path = (root / rel).resolve()
    if not path.is_relative_to(ROOT) or not path.is_file() or digest(path) != expected:
        raise ValueError(f"Missing or modified file {rel}")
    return path


def inventory():
    manifest = ROOT / "SHA256SUMS"
    names = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        if name in names:
            raise ValueError(f"Repeated entry {name}")
        names.add(name)
        check_file(ROOT, name, expected)
    build = json.loads((ROOT / "review/BUILD.json").read_bytes())
    for volume, details in build["volumes"].items():
        for suffix in ("pdf", "tex"):
            check_file(ROOT, volume + "." + suffix, details[suffix + "_sha256"])
    count = 0
    files = [
        ("evidence/core", "package", ROOT),
        ("evidence/history", "file", None),
        ("repro/companion", "package_relative_to_this_file", None),
        ("repro/sensitivity", "table", ROOT / "repro/sensitivity/data"),
        ("review/supp", "packaged file", None),
    ]
    for folder, key, parent in files:
        path = ROOT / folder / "SOURCES.tsv"
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                q = check_file(parent or path.parent, row[key], row["sha256"])
                if "bytes" in row and int(row["bytes"]) != q.stat().st_size:
                    raise ValueError(f"Size mismatch for {q.name}")
                count += 1
    print(f"PASS {len(names)} file hashes, four volume pairs, {count} source records", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also replay the archived orders and recompute the dense curve")
    parser.add_argument("--hashes", action="store_true", help="run only the standard-library integrity checks")
    args = parser.parse_args()
    inventory()
    if args.hashes:
        return
    jobs = [["verify_master.py"], ["checks/k/check.py"], ["checks/independent/check.py"], ["checks/budget/check.py"], ["checks/curve/check.py"], ["checks/order/check.py"]]
    if args.full:
        jobs[-1].append("--replay")
        jobs.append(["evidence/core/reproduce_dense.py"])
    with tempfile.TemporaryDirectory(prefix="paper_a_") as scratch:
        for entry, *flags in jobs:
            print(f"\nRunning {entry}", flush=True)
            subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(ROOT / entry), *flags],
                           cwd=scratch, check=True)
    print("PASS selected scientific checks")


if __name__ == "__main__":
    main()
