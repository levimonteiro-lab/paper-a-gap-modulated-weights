"""Check source identities and recompute published summaries from archived runs."""
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path
import statistics
from math import isclose

HERE = Path(__file__).resolve().parent


def read(relative, delimiter=","):
    with (HERE/relative).open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source, delimiter=delimiter))


def recount(family):
    raw = read(f"data/{family}/raw_full_s1_zeros.csv")
    groups = read(f"data/{family}/summary_full_s1_zeros.csv")
    by = [k for k in ("pass", "scheme", "regime", "norm", "k", "amp_scale") if k in raw[0]]
    for row in groups:
        members = [r for r in raw if all(r[k]==row[k] for k in by)]
        x = [float(r[row["metric"]]) for r in members]
        if len(set(r["seed"] for r in members)) != len(x) or len(x) != int(row["n"]):
            raise ValueError(f"{family} group membership: {row}")
        for stat, value in (("mean",statistics.mean(x)),("std",statistics.stdev(x))):
            if not isclose(value, float(row[stat]), abs_tol=2e-12, rel_tol=1e-11):
                raise ValueError(f"{family} {stat}: {row}")
    return {"seed_rows":len(raw), "summary_rows_recomputed":len(groups)}


def run():
    sources = read("SOURCES.tsv", "\t")
    for row in sources:
        f = HERE/row["package_relative_to_this_file"]
        if sha256(f.read_bytes()).hexdigest()!=row["sha256"]:
            raise ValueError(f"Source bytes changed: {f}")
    trials = read("data/thomson/thomson_FNT_bandmatched.csv")
    wall = [r for r in trials if float(r["pinned_late"]) >= .25]
    by_n = Counter(int(r["N"]) for r in wall)
    by_drive = Counter(r["drive"] for r in wall)
    if (len(trials),len(wall),[by_n[n] for n in [8,16,30]]) != (864,158,[0,10,148]):
        raise ValueError("Amended wall-fraction classification changed")
    if by_drive != {"dirichlet":45,"von_mangoldt":36,"riemann_zeros":36,"random_band":41}:
        raise ValueError("Counts by drive changed")
    grid = read("data/grid_class/grid_class_vs_instance.csv")
    reference = next(float(r["KE_ratio"]) for r in grid if r["family"] == "zeta")
    grid_counts = {}
    for family in ("random", "gue", "blue_noise"):
        values = [float(r["KE_ratio"]) for r in grid if r["family"] == family]
        if len(values) != 100:
            raise ValueError(f"{family}: number of grids changed")
        grid_counts[family] = sum(v < reference for v in values)
    params = json.loads((HERE/"data/grid_class/grid_class_vs_instance_meta.json").read_bytes())
    if grid_counts != {"random": 23, "gue": 18, "blue_noise": 1} or (params["n_seeds"], params["F"]) != (10, .8):
        raise ValueError("Grid control comparison changed")
    long_run = read("data/stability/results.csv")
    if len(long_run)!=315:
        raise ValueError("Long stability panel changed")
    maps = {n:len(read(f"data/maps/{n}.csv")) for n in
            ("mandelbrot_dual_panel","continuum_logistic_forcing_min",
             "rev2_discrete_design","rev2_discrete_second_var")}
    return {"source_files":len(sources),"seeded_julia":recount("julia"),
            "seeded_nbody":recount("nbody"),"band_matched_runs":len(trials),
            "wall_fraction_at_least_one_quarter":len(wall),
            "wall_by_N":{n:by_n[n] for n in [8,16,30]},"wall_by_drive":dict(sorted(by_drive.items())),
            "grids_below_fixed_zeta":grid_counts,
            "long_stability_status_counts":dict(sorted(Counter(r["status"] for r in long_run).items())),
            "rows_in_discrete_map_records":maps,
            "five_seed_emission_correlations":"Documentary source; original report in archive/PaperA_supp.pdf."}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
