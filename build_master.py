"""Build the four reading volumes, resolving cross-document references.

Run from anywhere with Python 3.12 and Tectonic. Supply --cached to forbid downloads.
Intermediate files are kept in a temporary build tree. Legacy reference PDFs are inputs.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import runpy

ROOT = Path(__file__).resolve().parent
LINKED = ("PaperA_core", "PaperA_supp", "Dynamical_companion")
VOLUMES = (*LINKED, "Historical_companion")

def digest(data):
    return hashlib.sha256(data).hexdigest()

def main():
    options = argparse.ArgumentParser()
    options.add_argument("--cached", action="store_true")
    args = options.parse_args()
    receipt = {}
    with tempfile.TemporaryDirectory(prefix="paper-a-master-") as tmp:
        work = Path(tmp)
        for path in [*ROOT.glob("*.tex"), ROOT / "references.bib"]:
            shutil.copy2(path, work / path.name)
        shutil.copytree(ROOT / "Figures", work / "Figures")
        shutil.copytree(ROOT / "companion_figures", work / "companion_figures")
        env = dict(os.environ, SOURCE_DATE_EPOCH="1796342400")
        def build(name):
            command = ["tectonic", "--untrusted", "--keep-intermediates", "--keep-logs"]
            if args.cached:
                command.append("-C")
            run = subprocess.run([*command, name + ".tex"], cwd=work, env=env, capture_output=True)
            if run.returncode:
                print(run.stdout.decode(errors="replace")[-2400:])
                raise RuntimeError(run.stderr.decode(errors="replace")[-3500:])
        # Resolve labels after moving dynamic sections across the volume boundary.
        old = None
        for pass_number in range(1, 6):
            for name in LINKED:
                build(name)
            state = tuple(digest((work / (name+".aux")).read_bytes()) for name in LINKED)
            if state == old:
                break
            old = state
        else:
            raise RuntimeError("Cross-volume labels did not settle after five passes")
        build("Historical_companion")
        for name in VOLUMES:
            text = (work/(name+".log")).read_text(encoding="utf-8", errors="replace")
            errors = re.findall(r"^.*(?:undefined (?:citations|references)|(?:Reference|Citation) .+? undefined).*$",text,re.M|re.I)
            if errors:
                raise RuntimeError(f"{name}: {errors[:10]}")
            receipt[name] = {"pdf_sha256":digest((work/(name+".pdf")).read_bytes()),"tex_sha256":digest((work/(name+".tex")).read_bytes())}
        runpy.run_path(str(ROOT/"review"/"index_labels.py"))["write"](ROOT,work,VOLUMES)
        for name in VOLUMES:
            shutil.copy2(work/(name+".pdf"),ROOT/(name+".pdf"))
        inputs = {p.name: digest(p.read_bytes()) for p in sorted(work.glob("toy_*.tex"))}
    (ROOT/"review"/"BUILD.json").write_text(json.dumps(
        {"linked_passes":pass_number,"volumes":receipt,"included_sources_sha256":inputs},
        indent=2)+"\n",encoding="utf8")

if __name__ == "__main__":
    main()
