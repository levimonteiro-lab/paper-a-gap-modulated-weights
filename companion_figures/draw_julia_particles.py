"""Rebuild Figure 1 from the distributed per-seed records. Requires matplotlib."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "repro" / "companion" / "data"
ARMS = ["gap_floor", "uniform", "shuffle"]


def load_panel(dataset, metric, factor):
    with (DATA / dataset / "raw_full_s1_zeros.csv").open(newline="") as stream:
        rows = [
            row for row in csv.DictReader(stream)
            if row["norm"] == "S1" and float(row["amp_scale"]) == 1
            and row["scheme"] in ARMS and row.get("pass", "1") == "1"
        ]
    values = {
        (row["scheme"], int(row["seed"])): factor * float(row[metric])
        for row in rows
    }
    seeds = sorted({int(row["seed"]) for row in rows})
    if len(seeds) != 5 or len(values) != 15 or len(rows) != 15:
        raise ValueError(f"Unexpected number of rows for {dataset}")
    return [[values[arm, seed] for arm in ARMS] for seed in seeds]


def draw_panel(axis, data, title, ylabel):
    for series in data:
        axis.plot(range(3), series, lw=0.8, color="#88A8B5", marker="o", ms=4,
                  alpha=0.85)
    means = [sum(values) / len(values) for values in zip(*data)]
    axis.plot(range(3), means, lw=1.5, color="#803B27", marker="D", ms=4.5,
              label="Five-seed mean")
    axis.set(xticks=[0, 1, 2], xticklabels=["Gap", "Flat", "Shuffled"],
             ylabel=ylabel, title=title, xlim=(-0.24, 2.24))
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", lw=0.4, alpha=0.45)
    axis.yaxis.set_major_locator(MaxNLocator(nbins=4))
    axis.tick_params(labelsize=9)
    axis.legend(loc="lower right", frameon=False, fontsize=8)


if __name__ == "__main__":
    figure, axes = plt.subplots(1, 2, figsize=(7, 2.42), layout="constrained")
    draw_panel(axes[0], load_panel("julia", "escape_frac", 100),
               "Julia map", "Escaped pixels (%)")
    draw_panel(axes[1], load_panel("nbody", "KE_late", 1),
               "Soft-gravity particles", "Late kinetic energy (model units)")
    figure.savefig(HERE / "julia_particles.pdf", metadata={
        "CreationDate": None,
        "ModDate": None,
        "Title": "Julia and soft-gravity response in five matched seeds",
    })
