"""Read-only checks for the historical companion. Python standard library."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median, pstdev

HERE = Path(__file__).resolve().parent
MASTER = HERE.parents[1]


def read_table(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def read_json(name):
    return json.loads((HERE / name).read_text(encoding="utf-8-sig"))


def check(condition, name):
    if not condition:
        raise ValueError(name)


def slope_rows():
    groups = defaultdict(list)
    for row in read_table(HERE / "slope/attractor_test_results.csv"):
        groups[float(row["k_corr"])].append(row)
    result = []
    for k, rows in sorted(groups.items()):
        check(len(rows) == len({r["IC"] for r in rows}) == 7, "slope: families")
        y = [float(row["a_infinity"]) for row in rows]
        result.append([round(value, 3) for value in (mean(y), pstdev(y), min(y), max(y))])
    expected = [
        [-5.386,.171,-5.753,-5.200],[-5.429,.182,-5.835,-5.255],
        [-5.292,.115,-5.484,-5.089],[-5.199,.101,-5.335,-5.021],
        [-5.097,.076,-5.195,-4.944],[-4.968,.086,-5.131,-4.833],
        [-4.822,.066,-4.941,-4.740],[-4.690,.099,-4.829,-4.515],
        [-4.640,.056,-4.721,-4.530],[-4.389,.059,-4.474,-4.267],
        [-4.397,.047,-4.457,-4.323]]
    check(result == expected, "slope: eleven printed rows")
    primes = [p for p in range(2, 150) if all(p % q for q in range(2, math.isqrt(p) + 1))][:30]
    tones = primes[1:]
    aliases = [(a,b) for i,a in enumerate(tones) for b in tones[i+1:] if (a+b)%192 == 0]
    check(aliases == [(79,113),(83,109),(89,103)], "sampled forcing: folded tone pairs")
    return result


def plant_summary(plant):
    arms = defaultdict(list)
    for row in read_table(HERE / f"campaign/out/campaign2d_{plant}_full.csv"):
        check(row["status"] == "OK", f"{plant}: instability")
        arms[row["arm"]].append(float(row["M1"]))
    check(len(arms) == 4 and all(len(x) == 40 for x in arms.values()), f"{plant}: coverage")
    centers = {arm: median(sample) for arm, sample in arms.items()}
    shuffled = sorted(arms["shuffle-gaps"])
    pos = (len(shuffled) - 1) * .05
    p5 = shuffled[math.floor(pos)] * (1 - pos % 1) + shuffled[math.ceil(pos)] * (pos % 1)
    tail = sum(x <= centers["gap"] for x in shuffled) / len(shuffled)
    receipt = read_json(f"campaign/out/campaign2d_{plant}_full_meta.json")
    check(math.isclose(p5, receipt["H1"]["shuffle_p5"], rel_tol=1e-12), f"{plant}: percentile")
    check(centers["gap"] > p5 and tail == {"P1":.85, "P2":.975}[plant], f"{plant}: decision")
    for arm, value in centers.items():
        check(math.isclose(value, receipt["summary"][arm]["M1_median"], rel_tol=1e-12), f"{plant}: median")
    return {"arm_medians":centers, "shuffle_p05":p5, "empirical_tail_fraction":tail}


def thomson_counts():
    path = MASTER / "repro/companion/data/thomson/thomson_FNT_bandmatched.csv"
    groups = defaultdict(lambda:defaultdict(list))
    rows = read_table(path)
    for row in rows:
        key = row["F"], row["N"], row["T"]
        groups[key][row["drive"]].append(float(row["KE_ratio"]))
    counts = Counter()
    for arms in groups.values():
        check(len(arms) == 4 and all(len(x) == 6 for x in arms.values()), "Thomson: six phases")
        values = {arm: median(y) for arm, y in arms.items()}
        lo = values["riemann_zeros"] == min(values.values())
        hi = values["dirichlet"] == max(values.values())
        counts["zero_lowest"] += lo
        counts["dirichlet_highest"] += hi
        counts["both"] += lo and hi
        counts["zero_below_random"] += values["riemann_zeros"] < values["random_band"]
    check(len(groups)==36 and list(counts.values()) == [31,31,29,32], "Thomson: ranking")
    check(sum(float(r["pinned_late"]) >= .25 for r in rows)==158, "corrected wall count")
    stable = read_table(MASTER / "repro/companion/data/stability/results.csv")
    check(Counter(r["status"] for r in stable) == {"BLOW_WALL":205,"STABLE":110}, "long stability")
    return dict(counts)


def gate_and_plate():
    base = HERE / "receivers/scripts"
    policy = {int(r["burst"]):r for r in read_table(base / "delta_policy_out/delta_policy_summary.csv")}
    check(float(policy[0]["TV_sh"]) == float(policy[0]["TV_su"]) == 0., "trapped TV")
    check(round(float(policy[2]["TV_sh"]),3)==.453 and round(float(policy[2]["TV_su"]),3)==.708, "burst TV")
    soft = read_table(base / "softness_sweep_out/softness_sweep_summary.csv")
    r = next(x for x in soft if x["burst"]=="0" and float(x["p_soft"])==.5)
    check(round(float(r["T"]),3)==.602 and round(float(r["L"]),3)==.398 and float(r["U"])==0., "soft gate")
    phase = read_json("plate/fase0_controlador_out.json")
    sims = list(phase["jaccard_k0_vs_km1"].values())
    check(len(sims)==15 and sum(x<=.9 for x in sims)==14, "phase-zero cutoff")
    calibration = read_json("plate/chl01/chl01_out/calibracao.json")["S_por_celula"]
    check(round(min(calibration),4)==-.4215 and round(max(calibration),4)==-.3691,"grain calibration")
    tones = read_json("plate/areia_multitom_c1463/areia_out/leitura_out.json")["celulas"]
    check([round(x["S_R"],3) for _,x in sorted(tones.items())] == [.755,.405,.723,-.317,-.396], "five grain cells")


def main():
    verified = 0
    for row in read_table(HERE / "SOURCES.tsv","\t"):
        data = (HERE / row["file"]).read_bytes()
        check(len(data)==int(row["bytes"]) and hashlib.sha256(data).hexdigest()==row["sha256"],row["file"])
        verified += 1
    output = {"verified_sources":verified,"slope":slope_rows(),"plants":{p:plant_summary(p) for p in ("P1","P2")},"thomson_cells":thomson_counts()}
    gate_and_plate()
    pm01 = read_json("mobius/pm01_out/pm01_meta.json")["summary"]
    for scale, ref in [("Np100_Nz30", .052), ("Np500_Nz100", .036)]:
        m = pm01[scale]
        check(round(1-m["med_z"]/m["pooled"]["rand_dens"],3)==ref, "PM-01 contrast in " + scale)
    check(round(pm01["Np100_Nz30"]["med_A"],2)==3.41, "PM-01 absolute residual")
    pm = read_json("mobius/pm03_out/adjudicacao.json")
    check(pm["P1"] and not pm["P2"] and all(s["alpha_star"]==.25 for s in pm["escalas"].values()), "PM-03")
    print(json.dumps(output,indent=2))


if __name__ == "__main__":
    main()

