from __future__ import annotations

import cmath
import csv
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent.parent
RECORDS = HERE / "records"


def rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def report_table(name, header):
    lines = (RECORDS / name).read_text(encoding="utf-8").splitlines()
    start = next(index for index, line in enumerate(lines) if line.startswith(header + "\t"))
    return list(csv.DictReader(lines[start:], delimiter="\t"))


def grouped_medians(data, keys, value):
    cells = defaultdict(list)
    for row in data:
        cells[tuple(row[key] for key in keys)].append(float(row[value]))
    return {cell: statistics.median(vals) for cell, vals in cells.items()}


def verify():
    sources = rows(HERE / "SOURCES.tsv", "\t")
    for source in sources:
        digest = hashlib.sha256((HERE / source["packaged file"]).read_bytes()).hexdigest()
        assert digest == source["sha256"], source
    result = {"source_hashes_checked": len(sources)}
    angles = json.loads((RECORDS / "phase_at_zeros.json").read_text(encoding="utf-8"))
    result["resultant_lengths"] = {}
    for arm in ("gap", "uniform", "shuffle"):
        pairs = list(zip(angles[arm]["arg"], angles["theta_at_zeros"], strict=True))
        assert len(pairs) == 30
        result["resultant_lengths"][arm] = [
            abs(sum(cmath.exp(1j * (angle + apply_theta * theta)) for angle, theta in pairs)) / len(pairs)
            for apply_theta in (0, 1)
        ]
    offsets = defaultdict(dict)
    for row in rows(RECORDS / "rd_rows.csv"):
        offsets[row["shift"], row["seed"]][row["scheme"]] = float(row["R_delta"])
    wins = defaultdict(int)
    for (shift, seed), values in offsets.items():
        wins[shift] += values["gap"] < values["uniform"]
    assert list(wins.values()) == [40, 40]
    result["all_targets_three_delta_gap_below_uniform"] = wins
    result["smallest_height_jitter_amplitude_count_of_40"] = min(
        round(40 * float(row["frac_amp_gap_gt_shuf"])) for row in rows(RECORDS / "height_grid.csv")
    )
    assert result["smallest_height_jitter_amplitude_count_of_40"] == 36
    h = {row["scheme"]:float(row["H"]) for row in report_table("05_spectral_entropy_np500_g100_zeros.txt", "scheme")}
    result["entropy_gap_minus_uniform"] = h["primes_gap_k"] - h["primes_uniform"]
    assert round(result["entropy_gap_minus_uniform"],6) == -0.034718
    ratios = [float(row["ratio"]) for row in rows(RECORDS / "RE_vonMangoldt_z100_max30000.csv")]
    assert len(ratios) == 6
    result["lambda_vs_prime_energy"] = {"ratios":ratios, "mean":statistics.mean(ratios), "population_sd":statistics.pstdev(ratios)}
    stress = report_table("02h_critical_line_stress.txt", "test")
    result["M2_seed_to_ratio"] = {row["seed"]:float(row["E_rand_over_gap"]) for row in stress if row["test"] == "M2"}
    assert sum(v>1 for v in result["M2_seed_to_ratio"].values()) == 3
    result["H2_mean_argmin"] = [round(float(row["sigma_star_gap"]),8) for row in stress if row["test"] == "H2"]
    assert result["H2_mean_argmin"] == [0.8,0.7,0.9]
    t = rows(PACKAGE / "repro/companion/data/thomson/thomson_FNT_bandmatched.csv")
    assert len(t) == 864
    medians = grouped_medians(t,("F","N","T","drive"),"KE_ratio")
    scores = defaultdict(dict)
    for (f,n,horizon,drive), energy in medians.items():
        scores[f,n,horizon][drive] = energy
    assert len(scores) == 36
    cold = [r["riemann_zeros"] == min(r.values()) for r in scores.values()]
    hot = [r["dirichlet"] == max(r.values()) for r in scores.values()]
    result["thomson_cells"] = {
        "zeros_coldest":sum(cold), "dirichlet_hottest":sum(hot),
        "both":sum(a and b for a,b in zip(cold,hot)),
        "zeros_below_random":sum(r["riemann_zeros"] < r["random_band"] for r in scores.values())
    }
    assert list(result["thomson_cells"].values()) == [31,31,29,32]
    result["thomson_packed_at_0.25"] = sum(float(row["pinned_late"]) >= 0.25 for row in t)
    assert result["thomson_packed_at_0.25"] == 158
    controls = rows(RECORDS / "desc.csv")
    m = grouped_medians(controls,("kind","a","b"),"M1")
    assert len(controls) == 2400 and len(m) == 48
    assert len({float(row["sum_a2"]) for row in controls}) == 1
    result["desc_03_min_max_ratio"] = [min(m.values()),max(m.values()),max(m.values())/min(m.values())]
    assert round(result["desc_03_min_max_ratio"][2],2) == 5.86
    census = rows(PACKAGE / "repro/paper_a/data/s3_trials.csv")
    result["s3"] = {}
    for n in ("100","500"):
        prime, = [r for r in census if r["Np"]==n and r["alfabeto"]=="P"]
        s3 = [r for r in census if r["Np"]==n and r["alfabeto"]=="S3"]
        rel = lambda r: float(r["Rd_gap"])/float(r["Rd_uni"])
        result["s3"][n] = {"below_one":sum(rel(r)<1 for r in s3),"below_prime":sum(rel(r)<rel(prime) for r in s3),"n":len(s3)}
    assert [result["s3"][n]["below_prime"] for n in ("100","500")] == [133,131]
    assert all(v["below_one"] == v["n"] == 200 for v in result["s3"].values())
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), ensure_ascii=False, indent=2))
