"""Run all six independent entry points offline; compare with the published records.

Python 3.12, NumPy 2.5.1 and python-flint 0.9.0 are the reference environment.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def read(file):
    return json.loads(file.read_bytes())


def match(got, reference, label):
    if isinstance(reference, dict):
        if set(got) != set(reference):
            raise ValueError(f"{label}: keys differ")
        for key, value in reference.items():
            match(got[key], value, f"{label}.{key}")
    elif isinstance(reference, list):
        if len(got) != len(reference):
            raise ValueError(f"{label}: list length differs")
        for index, value in enumerate(reference):
            match(got[index], value, f"{label}[{index}]")
    elif isinstance(reference, float):
        if not math.isclose(got, reference, abs_tol=2e-12, rel_tol=3e-10):
            raise ValueError(f"{label}: {got} versus {reference}")
    elif got != reference:
        raise ValueError(f"{label}: {got!r} versus {reference!r}")


def main():
    checks = [
        ("monotonicity/check_monotonicity.py", "monotonicity/CERTIFICATE.json"),
        ("monotonicity/check_bernstein.py", "monotonicity/BERNSTEIN.json"),
        ("paper_a/verify.py", "paper_a/verified.json"),
        ("order_sieve/verify.py", "order_sieve/verified.json"),
        ("sensitivity/verify.py", "sensitivity/verified.json"),
        ("companion/verify.py", "companion/verified.json"),
    ]
    with tempfile.TemporaryDirectory() as work:
        for script, receipt in checks:
            cmd = [sys.executable, "-I", "-B", "-X", "utf8", str(ROOT/script)]
            result = subprocess.run(cmd, cwd=work, capture_output=True, check=False)
            if result.returncode:
                raise RuntimeError(script+"\n"+result.stderr.decode("utf8", errors="replace"))
            reference, actual = read(ROOT/receipt), json.loads(result.stdout)
            if script.endswith("check_bernstein.py"):
                # These two metadata fields are recorded for provenance and vary by platform.
                for field in ("platform", "python"):
                    reference["verification"].pop(field, None)
                    actual["verification"].pop(field, None)
            match(actual, reference, script)
            print("PASS", script, flush=True)


if __name__ == "__main__":
    main()
