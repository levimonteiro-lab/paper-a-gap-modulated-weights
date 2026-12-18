#!/usr/bin/env python3
"""
Braço 2 — R2/R3: catálogo A2 (endereços log de ordem 2) sob S1 canónico.

Reproduz a mesma geometria que R_delta_triad (mode=log):
  ω = ln p, targets = ω_i+ω_j (i≤j), nearest k, δ = DELTA_TRIAD.
Amplitudes iguais às do índice: a = w / (√p + 1) após S1-normalise.

Não redefine R_δ — exporta linha-a-linha o livro A2 e compara se acresce
estrutura além do escalar 0.225 / 0.391.

Saída: braco2_A2_out/
  catalog_{gap,uni,shuf}.csv
  summary.json
  RESULT_BRACO2_A2.md

Uso:
  python run_braco2_A2_catalog.py
  python run_braco2_A2_catalog.py --n-shuf 10
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import spectral_audit_skeleton as sk

OUT = Path(__file__).resolve().parent / "braco2_A2_out"
OUT.mkdir(exist_ok=True)

EPS = sk.EPS
DELTA = float(sk.DELTA_TRIAD)
N_P = 100
K = float(sk.K_DESIGN)
FLOOR = float(sk.FLOOR)
SEED = int(sk.SEED)


def s1_norm(w: np.ndarray, primes: np.ndarray, s1_ref: float) -> np.ndarray:
    return sk.S1_normalize(w, s1_ref, primes_arr=primes)


def amplitudes(w: np.ndarray, primes: np.ndarray) -> np.ndarray:
    return w / (np.sqrt(primes) + 1.0)


def build_catalog(
    primes: np.ndarray,
    w: np.ndarray,
    scheme: str,
) -> tuple[list[dict], float]:
    """Line-by-line A2 rows + scalar R_δ reconstructed from the same hits."""
    a = amplitudes(w, primes)
    omega = np.log(primes.astype(float))
    E = float(np.sum(a * a) + EPS)
    n = len(primes)
    ii, jj = np.triu_indices(n)
    targets = omega[ii] + omega[jj]
    amp_ij = np.abs(a[ii] * a[jj])
    best, best_d = sk._nearest_mode_indices(omega, targets)
    tol = DELTA + EPS
    hit = best_d <= tol

    rows: list[dict] = []
    triad_sum = 0.0
    for m in range(ii.size):
        i, j = int(ii[m]), int(jj[m])
        k = int(best[m])
        d = float(best_d[m])
        p_i, p_j, p_k = int(primes[i]), int(primes[j]), int(primes[k])
        n_comp = p_i * p_j  # product address (harmonic when i=j → p^2)
        in_band = bool(d <= tol)
        Wd = float(np.exp(-((d / tol) ** 2))) if in_band else 0.0
        contrib = Wd * float(amp_ij[m] * abs(a[k])) if in_band else 0.0
        if in_band:
            triad_sum += contrib
        g_i = int(primes[i] - primes[i - 1]) if i > 0 else 1
        g_j = int(primes[j] - primes[j - 1]) if j > 0 else 1
        rows.append(
            {
                "scheme": scheme,
                "i": i,
                "j": j,
                "p_i": p_i,
                "p_j": p_j,
                "n_product": n_comp,
                "ln_product": float(targets[m]),
                "p_k_nearest": p_k,
                "ln_pk": float(omega[k]),
                "abs_dln": d,
                "in_band_delta": int(in_band),
                "W_delta": Wd,
                "amp_ij": float(amp_ij[m]),
                "abs_ak": float(abs(a[k])),
                "contrib": contrib,
                "is_harmonic": int(i == j),
                "gap_i": g_i,
                "gap_j": g_j,
                "gap_sum": g_i + g_j,
            }
        )
    Rd = float(triad_sum / (E ** 1.5))
    return rows, Rd


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def family_stats(rows: list[dict]) -> dict:
    """Structure beyond scalar: band hits by harmonic / gap_sum buckets."""
    hits = [r for r in rows if r["in_band_delta"]]
    n_hit = len(hits)
    if n_hit == 0:
        return {"n_hit": 0}
    harm = sum(1 for r in hits if r["is_harmonic"])
    # top composites by contrib
    top = sorted(hits, key=lambda r: -r["contrib"])[:15]
    # bucket gap_sum
    buckets: dict[str, list[float]] = defaultdict(list)
    for r in hits:
        gs = r["gap_sum"]
        if gs <= 4:
            key = "gap_sum<=4"
        elif gs <= 10:
            key = "gap_sum_5_10"
        elif gs <= 30:
            key = "gap_sum_11_30"
        else:
            key = "gap_sum>30"
        buckets[key].append(r["contrib"])
    bucket_share = {
        k: float(sum(v) / (sum(r["contrib"] for r in hits) + EPS))
        for k, v in buckets.items()
    }
    # collisions where product is itself prime? never; nearest != factors
    exact_prime_hit = sum(1 for r in hits if r["n_product"] == r["p_k_nearest"])
    return {
        "n_hit": n_hit,
        "n_pairs": len(rows),
        "hit_rate": n_hit / len(rows),
        "harmonic_share_of_hits": harm / n_hit,
        "exact_n_equals_pk": exact_prime_hit,
        "contrib_sum": float(sum(r["contrib"] for r in hits)),
        "bucket_contrib_share": bucket_share,
        "top15": [
            {
                "p_i": r["p_i"],
                "p_j": r["p_j"],
                "n": r["n_product"],
                "p_k": r["p_k_nearest"],
                "dln": r["abs_dln"],
                "contrib": r["contrib"],
            }
            for r in top
        ],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-shuf", type=int, default=10)
    args = ap.parse_args()

    # Module N_P may differ; force first 100 primes via local arrays
    primes = sk.first_primes(N_P)
    # rebuild gaps for these primes (module gaps tied to module N_P)
    gaps = np.empty_like(primes, dtype=float)
    gaps[0] = 1.0
    gaps[1:] = primes[1:] - primes[:-1]
    logp = np.log(primes.astype(float))

    def w_gap_raw(k: float = K) -> np.ndarray:
        return np.maximum(1.0 + k * (gaps / logp), FLOOR)

    def w_shuf_raw(seed: int) -> np.ndarray:
        rng = np.random.default_rng(seed)
        g = rng.permutation(gaps)
        return np.maximum(1.0 + K * (g / logp), FLOOR)

    s1_ref = float(sk.S1_budget(w_gap_raw(), primes_arr=primes))

    schemes = {
        "gap": s1_norm(w_gap_raw(), primes, s1_ref),
        "uni": s1_norm(np.ones(N_P), primes, s1_ref),
    }
    # one representative shuffle + mean Rd over ensemble
    shuf_rds = []
    shuf_rows_last = None
    for s in range(args.n_shuf):
        w = s1_norm(w_shuf_raw(SEED + 1000 + s), primes, s1_ref)
        rows, Rd = build_catalog(primes, w, f"shuf_{s}")
        shuf_rds.append(Rd)
        if s == 0:
            shuf_rows_last = rows
            write_csv(OUT / "catalog_shuf0.csv", rows)
    schemes_rd = {}
    fam = {}
    for name, w in schemes.items():
        rows, Rd = build_catalog(primes, w, name)
        write_csv(OUT / f"catalog_{name}.csv", rows)
        schemes_rd[name] = Rd
        fam[name] = family_stats(rows)
        # cross-check skeleton
        Rd_sk = sk.R_delta_triad(w, primes_arr=primes, mode="log")
        schemes_rd[f"{name}_skeleton"] = float(Rd_sk)

    fam["shuf0"] = family_stats(shuf_rows_last or [])
    schemes_rd["shuf_mean"] = float(np.mean(shuf_rds))
    schemes_rd["shuf_std"] = float(np.std(shuf_rds))

    # R3: does catalog add structure beyond scalar?
    # Heuristic: if bucket shares and top composites are nearly proportional
    # across gap/uni (same ranking of collision types), scalar Rd already
    # captures the story. If gap concentrates contrib in different buckets
    # or different (p,q) families, open C path.
    bg = fam["gap"]["bucket_contrib_share"]
    bu = fam["uni"]["bucket_contrib_share"]
    keys = sorted(set(bg) | set(bu))
    bucket_l1 = sum(abs(bg.get(k, 0.0) - bu.get(k, 0.0)) for k in keys)

    top_g = {(t["p_i"], t["p_j"]) for t in fam["gap"]["top15"]}
    top_u = {(t["p_i"], t["p_j"]) for t in fam["uni"]["top15"]}
    jaccard_top = len(top_g & top_u) / max(1, len(top_g | top_u))

    # Decision sketch (documented in RESULT md)
    adds_structure = bool(bucket_l1 > 0.15 or jaccard_top < 0.5)

    summary = {
        "N_p": N_P,
        "k": K,
        "floor": FLOOR,
        "delta": DELTA,
        "S1_REF": s1_ref,
        "Rd": {
            "gap": schemes_rd["gap"],
            "uni": schemes_rd["uni"],
            "shuf_mean": schemes_rd["shuf_mean"],
            "shuf_std": schemes_rd["shuf_std"],
            "gap_skeleton": schemes_rd["gap_skeleton"],
            "uni_skeleton": schemes_rd["uni_skeleton"],
            "locked_targets": {"gap": 0.225, "uni": 0.391},
            "match_gap": abs(schemes_rd["gap"] - 0.225) < 0.002,
            "match_uni": abs(schemes_rd["uni"] - 0.391) < 0.002,
        },
        "family": fam,
        "R3": {
            "bucket_L1_gap_vs_uni": bucket_l1,
            "jaccard_top15_pairs": jaccard_top,
            "adds_structure_beyond_scalar_Rd": adds_structure,
            "rule": "adds_structure if bucket_L1>0.15 OR jaccard_top15<0.5",
        },
        "note": (
            "R_delta uses a=w/(sqrt(p)+1); S1 uses |w|p^{-1/2}. "
            "Catalog matches R_delta geometry (Braço 2 §1–3)."
        ),
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2, default=float), encoding="utf-8"
    )

    # Markdown result
    md = []
    md.append("# RESULT — Braço 2 A₂ catalog (R1–R3)\n")
    md.append(f"**Out:** `{OUT}`  \n")
    md.append(f"**N_p={N_P}**, k={K}, δ={DELTA}, S1_REF={s1_ref:.6f}\n\n")
    md.append("## R1 — R_δ scalar (lock)\n\n")
    md.append("| scheme | Rd (catalog) | Rd (skeleton) | target |\n")
    md.append("|--------|-------------:|--------------:|-------:|\n")
    md.append(
        f"| gap | {schemes_rd['gap']:.6f} | {schemes_rd['gap_skeleton']:.6f} | 0.225 |\n"
    )
    md.append(
        f"| uni | {schemes_rd['uni']:.6f} | {schemes_rd['uni_skeleton']:.6f} | 0.391 |\n"
    )
    md.append(
        f"| shuf mean±std (n={args.n_shuf}) | "
        f"{schemes_rd['shuf_mean']:.6f}±{schemes_rd['shuf_std']:.6f} | — | ~0.12 |\n"
    )
    md.append(
        f"\n**MATCH gap:** {summary['Rd']['match_gap']}  "
        f"**MATCH uni:** {summary['Rd']['match_uni']}\n\n"
    )
    md.append("## R2 — Catalog files\n\n")
    md.append("- `catalog_gap.csv`, `catalog_uni.csv`, `catalog_shuf0.csv`\n")
    md.append(
        f"- pairs per scheme: {N_P*(N_P+1)//2}; "
        f"hits gap={fam['gap']['n_hit']}, uni={fam['uni']['n_hit']}\n\n"
    )
    md.append("## R3 — Structure beyond scalar?\n\n")
    md.append(f"- bucket L1 (gap vs uni): **{bucket_l1:.4f}**\n")
    md.append(f"- Jaccard top-15 pairs: **{jaccard_top:.4f}**\n")
    md.append(
        f"- **adds_structure_beyond_scalar_Rd:** "
        f"**{adds_structure}** (rule: L1>0.15 or Jaccard<0.5)\n\n"
    )
    md.append("### Bucket contrib share\n\n")
    md.append("| bucket | gap | uni |\n|--------|----:|----:|\n")
    for k in keys:
        md.append(f"| {k} | {bg.get(k,0):.4f} | {bu.get(k,0):.4f} |\n")
    md.append("\n### Top 5 contrib (gap)\n\n```\n")
    for t in fam["gap"]["top15"][:5]:
        md.append(f"{t}\n")
    md.append("```\n\n### Top 5 contrib (uni)\n\n```\n")
    for t in fam["uni"]["top15"][:5]:
        md.append(f"{t}\n")
    md.append("```\n\n## R4 — provisional\n\n")
    if adds_structure:
        md.append(
            "Catalog suggests structure beyond the scalar → "
            "consider decoder prereg (nível D) after review.\n"
        )
    else:
        md.append(
            "Catalog does **not** clearly add structure beyond "
            "`R_δ` gap/uni → **do not inflate Paper C**; cite "
            "`par:C-address` on A and keep C as placement note.\n"
        )
    (OUT / "RESULT_BRACO2_A2.md").write_text("".join(md), encoding="utf-8")
    print(json.dumps(summary["Rd"], indent=2))
    print("R3", summary["R3"])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
