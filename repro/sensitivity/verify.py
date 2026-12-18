"""Recalculate the finite-scale and sensitivity tables from primes and archived inputs."""
import csv
import json
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
BASE = HERE.parent / "paper_a" / "data"


def rows(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def first_primes():
    sieve = np.ones(105000, dtype=bool)
    sieve[:2] = False
    for p in range(2, isqrt(len(sieve)) + 1):
        if sieve[p]:
            sieve[p*p::p] = False
    return np.flatnonzero(sieve)[:10000]


def weights(primes, k):
    normalized_gaps = np.diff(primes, prepend=1) / np.log(primes)
    return np.maximum(0.05, 1 + k * normalized_gaps)


def scores(primes, w, delta):
    # Each unordered pair, squares included. Compare integer products to the
    # geometric mean of their two nearest candidates on the logarithmic axis.
    i, j = np.triu_indices(len(primes))
    t = primes[i] * primes[j]
    right = np.minimum(np.searchsorted(primes, t), len(primes) - 1)
    left = np.maximum(0, right - 1)
    h = np.where(t*t <= primes[left] * primes[right], left, right)
    distance = np.abs(np.log(t / primes[h]))
    keep = distance <= delta
    i, j, h = i[keep], j[keep], h[keep]
    taper = np.exp(-(distance[keep] / delta)**2)
    c = 1 / (np.sqrt(primes) + 1)

    def leakage(a):
        return np.dot(taper, a[i]*a[j]*a[h]) / np.linalg.norm(a)**3

    return float(leakage(w*c)), float(leakage(c))


def energy(primes, w, ordinates):
    c = 1 / np.sqrt(primes)
    phases = np.exp(-1j * ordinates[:, None] * np.log(primes))
    uniform = np.abs(phases @ c)**2
    natural = np.abs(phases @ (w*c))**2
    raw = uniform.sum() / natural.sum()
    match = ((w*c).sum() / c.sum())**2
    return float(raw), float(raw*match)


def equal(found, stored):
    np.testing.assert_allclose(found, np.asarray(stored, dtype=float),
                               rtol=2e-9, atol=3e-11)


def run():
    primes = first_primes()
    zeros = np.loadtxt(BASE / "zeros_500.txt")
    scale = []
    leak = {}
    for row in rows(DATA / "stepD_scale_Np.csv"):
        if float(row["k"]) != -0.5:
            continue
        n, m = int(row["N_p"]), int(row["N_z"])
        p = primes[:n]
        w = weights(p, -0.5)
        if n not in leak:
            leak[n] = scores(p, w, .1)
        g, u = leak[n]
        raw, matched = energy(p, w, zeros[:m])
        floor_pct = 100 * np.mean(w == .05)
        equal((g, u, raw, matched, floor_pct),
              [row[t] for t in ("Rd_gap", "Rd_uni", "RE_raw", "RE_S1", "floor_pct")])
        scale.append(dict(N=n, probes=m, rho=g/u, gap=g, uniform=u,
                          energy_raw=raw, energy_matched=matched, floor_pct=floor_pct))
    row = rows(DATA / "validation_RE_Np10000.csv")[0]
    w = weights(primes, -.5)
    raw, matched = energy(primes, w, zeros[:30])
    equal((raw, matched, 100*np.mean(w == .05)),
          [row[t] for t in ("RE_raw_gap", "RE_S1_gap", "floor_pct")])
    scale.append(dict(N=len(primes), probes=30, rho=None, energy_raw=raw,
                      energy_matched=matched, floor_pct=100*np.mean(w == .05)))
    delta_rows = []
    for r in rows(DATA / "stepB_Rdelta_delta_sweep_log.csv"):
        if float(r["k"]) == -.5 and r["mode"] == "log":
            delta = float(r["delta"])
            g, u = scores(primes[:100], weights(primes[:100], -.5), delta)
            equal((g, u), [r["Rd_gap"], r["Rd_uni"]])
            delta_rows.append(dict(delta=delta, rho=g/u))
    k_rows = []
    for r in rows(DATA / "ksweep_canonical_Rdelta.csv"):
        k = float(r["k"])
        w = weights(primes[:100], k)
        g, u = scores(primes[:100], w, .1)
        equal([g, 100*np.mean(w == .05)], [r["Rd_S1"], r["floor_pct"]])
        k_rows.append(dict(k=k, gap=g, rho=g/u, floor_pct=100*np.mean(w == .05)))
    trials = rows(BASE / "s3_trials.csv")
    s3 = []
    for n in [100, 500]:
        group = [r for r in trials if int(r["Np"]) == n and r["alfabeto"] == "S3"]
        ratios = np.array([float(r["Rd_gap"]) / float(r["Rd_uni"]) for r in group])
        p = primes[:n]
        g, u = scores(p, weights(p, -.5), .1)
        if len(group) != 200 or not np.all(ratios < 1):
            raise ValueError("S3 success count changed")
        s3.append(dict(N=n, successes=int(sum(ratios < 1)), draws=len(group),
                       lower_one_sided_95_per_size=.05**(1/len(group)),
                       prime_ratio=g/u, draws_strictly_below_prime=int(sum(ratios < g/u)),
                       mean=float(np.mean(ratios)), sd_sample=float(np.std(ratios, ddof=1)),
                       empirical_q05_q95=np.quantile(ratios, [.05, .95]).tolist()))
    if [r["draws_strictly_below_prime"] for r in s3] != [133, 131]:
        raise ValueError("S3 comparison to primes changed")
    return dict(scale=scale, tolerance=delta_rows, k_grid=k_rows, s3=s3)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
