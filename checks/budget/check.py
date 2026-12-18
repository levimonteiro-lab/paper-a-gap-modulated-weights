"""Worked S1 examples, plus the separate plate overlap check. No simulation."""
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def require(condition, label):
    if not condition:
        raise ValueError(label)


def two_modes():
    for a, b, target, limit in [(3, 1, 4, 10), (2, 2, 0, 8)]:
        # Units of 1/4. At pi/log(3/2), the second phase is the negative of the first.
        require(a + b == 4 and (a - b)**2 == target and a*a + b*b == limit, "two modes")
    print("PASS two positive profiles at common S1 = 1")


def probe_panel():
    p = np.array([v for v in range(2, 542) if all(v % r for r in range(2, math.isqrt(v)+1))])
    require(len(p) == 100 and p[-1] == 541, "catalogue")
    w = np.maximum(.05, 1 - .5*np.diff(p, prepend=1)/np.log(p))
    profiles = np.array([np.ones(len(p)), w]) / np.sqrt(p)
    t = np.loadtxt(ROOT/"repro/paper_a/data/zeros_500.txt")[:30]
    require(len(t) == 30 and (w == .05).sum() == 10, "panel or floor")
    phases = np.exp(-1j*np.outer(np.log(p), t))
    raw = np.mean(abs(profiles @ phases)**2, axis=1)
    budget = profiles[1].sum()
    a = profiles * (budget/profiles.sum(axis=1))[:, None]
    require(np.max(abs(a.sum(axis=1) - budget)) < 1e-12, "budget")
    finite = np.mean(abs(a @ phases)**2, axis=1)
    long = (a*a).sum(axis=1)
    # Independently sum each unordered pair of distinct frequencies.
    i, j = np.triu_indices(len(p), 1)
    beats = np.cos(np.outer(np.log(p[j]/p[i]), t)).mean(axis=1)
    cross = 2*(a[:, i]*a[:, j]) @ beats
    require(np.max(abs(finite - long - cross)) < 1e-11, "cross terms")
    ratios = [e[0]/e[1] for e in (raw, finite, long)]
    print("Energy ratios (raw probes, matched probes, matched long time)", *ratios)
    print("Matched long-time means", *long, "cross terms", *cross)
    require(ratios[1] < 1 < ratios[2], "ordering")
    for x,y in zip([*ratios, *long, *cross],
                   [4.35824060, .91364257, 1.01223980, .44156438, .43622508, .30377511, .37956385],
                   strict=True):
        require(abs(x-y) < 5e-9, f"rounding {x} vs {y}")
    print("PASS matched-budget probe panel")


def plate():
    root = ROOT/"evidence/history/plate"
    report = json.loads((root/"fase0_controlador_out.json").read_bytes())
    rows = report["linhas"]
    # Preserve the distinction between phase-zero crests, Schroeder crests
    # and statistics aggregated across the ten random grids.
    tilts = (0.0, -0.5, -1.0)
    grids = ("A", "E", "G") + tuple(f"C{i}" for i in range(10))
    def panel(metric):
        return np.array([[rows[f"{grid}|k={k}|psi=0"][metric] for grid in grids]
                         for k in tilts])
    crest = panel("crista")
    area = panel("area")
    for samples, lo, hi in [
        (crest[:, 0], .955, .970), (crest[:, 1], .786, .839),
        (crest[:, 2], .844, .892), (crest[:, 3:].mean(axis=1), .932, .953),
        (crest[:, 3:], .875, .973)
    ]:
        require(abs(samples.min()-lo) < .0005 and abs(samples.max()-hi) < .0005,
                "zero-phase crest range")
    require(np.all(area[:, 1:3].min(axis=1) > np.maximum(area[:,0], area[:,3:].mean(axis=1))),
            "rest area ordering")
    bounds = np.percentile(crest[:,3:], [10,90], axis=1)
    inside = (bounds[0] <= crest[:,0]) & (crest[:,0] <= bounds[1])
    require(inside.tolist() == [False, True, True], "Cramer band")
    for grid, column, sign in [("E",1,-1), ("G",2,1)]:
        for ix, tilt in enumerate(tilts):
            sch = rows[f"{grid}|k={tilt}|psi=sch"]["crista"]
            require(sign*(sch - crest[ix,column]) > 0, "Schroeder shift")
    require(abs(rows["G|k=-1.0|psi=sch"]["crista"]-.908) < .0005 and
            abs(crest[-1,2]-.891) < .0005, "Golomb crest by phase")
    for freq in report["frequencias"].values():
        require(min(freq) == 15 and max(freq) == 75, "mapped endpoints")
    print("PASS all 39 zero-phase crests, six Schroeder shifts and mapped endpoints")
    counts = {}
    direct = []
    with np.load(root/"fase0_R.npz", allow_pickle=False) as masks:
        for name, similarity in report["jaccard_k0_vs_km1"].items():
            grid, phase = name.split("|psi=")
            # The masks have 41 x 41 pixels. Recover compatible integer counts
            # from the two area fractions and reported J, before rounding for print.
            areas = [rows[f"{grid}|k={k}|psi={phase}"]["area"]*41**2 for k in (0.0, -1.0)]
            require(all(abs(x-round(x)) < 1e-10 for x in areas), "area count")
            m,n = map(round, areas)
            options = [(i,m+n-i) for i in range(max(0,m+n-41**2),min(m,n)+1)
                       if m+n-i and abs(i/(m+n-i) - similarity) < 1e-14]
            require(len(options) == 1, "intersection/union")
            counts[name] = options[0]
            keys = [f"{grid}_{k}_{phase}" for k in (0.0, -1.0)]
            if all(key in masks for key in keys):
                a,b = (masks[key].astype(bool) for key in keys)
                require(a.shape == b.shape == (41,41), "grid size")
                require((a.sum(), b.sum()) == (m,n), "mask area")
                require(((a & b).sum(), (a | b).sum()) == counts[name], "mask overlap")
                direct.append(name)
    failed = {key:pair for key,pair in counts.items() if Fraction(*pair) > Fraction(9,10)}
    require(len(counts) == 15 and failed == {"C3|psi=0":(498,553)}, "Jaccard ceiling")
    require(len(direct) == 6 and "C3|psi=0" not in direct, "mask coverage")
    require(report["P1"]["passa"] is False, "all configurations required")
    print("PASS 14/15 meet J <= 0.90. C3 at zero phase has 498/553. Six direct mask checks.")


if __name__ == "__main__":
    two_modes()
    probe_panel()
    plate()
