#!/usr/bin/env python3
"""
hashlock.py (v2, 2026-09-26: caminhos gravados em «/» e check tolerante a «\\»; v1 = 9a8edc74 guardada em hashlock.py.v1_9a8edc74)
hashlock.py — file integrity and archival checks.

    python hashlock.py freeze  <pasta_exp> <ficheiros de input...>   -> FREEZE_MANIFEST.json + inputs só-leitura
    python hashlock.py outputs <pasta_exp> <pasta_de_saida>           -> OUTPUT_MANIFEST.json (sha de cada ficheiro de saída)
    python hashlock.py check   <pasta_exp>                            -> confere os dois manifestos contra o disco; código 0 = LIMPO, 1 = RASCUNHO

Regras que o script materializa:
- ninguém cola sha à mão: os manifestos são escritos pelo script, a partir do disco;
- nenhum ficheiro contém o próprio sha; o RESULT cita os manifestos (e o sha dos manifestos), nunca a si mesmo;
- o freeze não edita o pré-registo (o estatuto «CONGELADO» vive no manifesto, não numa linha do .md);
- emenda = ficheiro novo + manifesto novo (FREEZE_MANIFEST_2.json ...); os antigos ficam.
"""
from __future__ import annotations
import hashlib, json, os, stat, sys, time
from pathlib import Path


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def next_name(d: Path, base: str) -> Path:
    p = d / f"{base}.json"; k = 2
    while p.exists():
        p = d / f"{base}_{k}.json"; k += 1
    return p


def freeze(d: Path, files: list[str]):
    ent = {}
    for f in files:
        p = (d / f).resolve(); ent[Path(os.path.relpath(p, d)).as_posix()] = sha(p)
        p.chmod(p.stat().st_mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))      # só-leitura
    m = next_name(d, "FREEZE_MANIFEST"); m.write_text(json.dumps(dict(kind="freeze", utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), files=ent), indent=1), encoding="utf-8")
    print(f"{m.name}  sha {sha(m)[:16]}"); [print(f"  {k}  {v[:16]}") for k, v in ent.items()]


def outputs(d: Path, out: str):
    o = (d / out).resolve(); ent = {Path(os.path.relpath(p, d)).as_posix(): sha(p) for p in sorted(o.rglob("*")) if p.is_file()}
    m = next_name(d, "OUTPUT_MANIFEST"); m.write_text(json.dumps(dict(kind="outputs", utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), n=len(ent), files=ent), indent=1), encoding="utf-8")
    print(f"{m.name}  sha {sha(m)[:16]}  ({len(ent)} ficheiros)")


def check(d: Path) -> int:
    bad = 0
    for m in sorted(d.glob("*_MANIFEST*.json")):
        for k, v in json.loads(m.read_text(encoding="utf-8"))["files"].items():
            p = d / k.replace("\\", "/")                             # v2: aceita manifestos antigos com «\\» (Windows)
            if not p.exists() or sha(p) != v:
                bad += 1; print(f"DIVERGE  {m.name}: {k}")
    print("LIMPO" if bad == 0 else f"RASCUNHO ({bad} divergências) — não se decide ramo")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    cmd, d = sys.argv[1], Path(sys.argv[2])
    if cmd == "freeze":
        freeze(d, sys.argv[3:])
    elif cmd == "outputs":
        outputs(d, sys.argv[3])
    elif cmd == "check":
        sys.exit(check(d))
