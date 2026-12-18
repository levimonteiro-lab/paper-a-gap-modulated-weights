"""Run the Paper A certificates and compare the three master-document audit readers offline."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent
def run(script, work):
    proc=subprocess.run([sys.executable,"-I","-B","-X","utf8",str(ROOT/script)],cwd=work,capture_output=True)
    if proc.returncode:
        raise RuntimeError(script+"\n"+proc.stderr.decode("utf8","replace"))
    return proc.stdout.decode("utf8")

def main():
    with tempfile.TemporaryDirectory(prefix="paper_a_checks_") as work:
        print(run("repro/verify_all.py",work),end="")
        pairs=[
            ("review/core/verify_records.py","review/core/NUMERIC_CHECKS.json"),
            ("review/supp/check_records.py","review/supp/NUMERICAL_CHECKS.json"),
            ("evidence/history/verify_history.py","evidence/history/VERIFIED.json"),
        ]
        for script, receipt in pairs:
            output=json.loads(run(script,work))
            reference=json.loads((ROOT/receipt).read_bytes())
            if output!=reference:
                raise ValueError("Archived numerical record differs: "+receipt)
            print("PASS",script,flush=True)

if __name__=="__main__":
    main()
