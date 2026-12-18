"""Check the numerical records quoted in the master against its packaged inputs."""
from pathlib import Path
from statistics import mean, stdev
import csv
import hashlib
import json
import math


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "repro/paper_a/data"


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def main():
    with (ROOT/"evidence/core/SOURCES.tsv").open(encoding="utf-8", newline="") as stream:
        identities = list(csv.DictReader(stream,delimiter="\t"))
    for entry in identities:
        data = (ROOT/entry["package"]).read_bytes()
        assert len(data) == int(entry["bytes"])
        assert hashlib.sha256(data).hexdigest() == entry["sha256"]
    results = {"primary_source_copies":len(identities),"S3":{},"ORDEM01":{},"P2":{}}
    records = read_rows(DATA/"s3_trials.csv")
    for n, rank, upper in [(100,134,.79034),(500,132,.67426)]:
        subset = [r for r in records if int(r["Np"]) == n]
        prime = next(r for r in subset if r["alfabeto"]=="P")
        observed = float(prime["Rd_gap"])/float(prime["Rd_uni"])
        ratios = [float(r["Rd_gap"])/float(r["Rd_uni"]) for r in subset if r["alfabeto"]=="S3"]
        assert len(ratios)==200 and max(ratios)<1 and ratios.count(observed)==0
        assert sum(x<observed for x in ratios)+1==rank
        assert round(max(ratios),5)==upper
        results["S3"][n] = {"trials":len(ratios),"maximum":max(ratios),"rank_in_201":rank,
                             "mean_plus_3_sample_SDs":mean(ratios)+3*stdev(ratios)}
    draws = read_rows(ROOT/"evidence/core/order_draws.csv")
    for n, expected in [(1000,18),(500,41)]:
        rows = [r for r in draws if int(r["N_p"])==n]
        obs = next(float(r["R_delta"]) for r in rows if r["perm_id"]=="GAP")
        ensemble = [float(r["R_delta"]) for r in rows if r["perm_id"].isdigit()]
        hits = sum(v<=obs for v in ensemble)
        assert len(ensemble)==1000 and hits==expected
        assert len({r["frac_piso"] for r in rows})==1
        results["ORDEM01"][n]={"hits":hits,"draws":1000,"p_add_one":(hits+1)/1001}
    p2=load(DATA/"p2.json")
    for n, expected in [(100,.699),(1000,.683)]:
        obj=p2[f"NP{n}"]
        point=obj["a_como_esta"]; perm=obj["d_permuta_pesos"]; gaps=obj["e_shuffle_gaps"]
        share=(point["uni"]-perm["media"])/(point["uni"]-point["gap"])
        assert abs(share-expected)<.0005
        results["P2"][n]={"uniform":point["uni"],"natural":point["gap"],"finished_mean":perm["media"],
                           "rebuilt_mean":gaps["media"],"portion_of_uniform_to_natural":share}
    a=read_rows(DATA/"validation_anchor.csv")[0]
    raw,equal,budget=(float(a[k]) for k in ["RE_raw_gap","RE_S1_gap","S1_REF_floored"])
    assert math.isclose(raw/equal,(10.165686181/budget)**2,rel_tol=2.e-9)
    results["anchor"]={"raw":raw,"equalized":equal,"squared_budget_ratio":raw/equal,
                       "shuffle_50_mean":float(a["Rd_S1_shuf_mean"])}
    mono=load(ROOT/"repro/monotonicity/CERTIFICATE.json")["prefixes"]
    bern=load(ROOT/"repro/monotonicity/BERNSTEIN.json")["prefixes"]
    for leaf,cell in zip(mono,bern):
        assert leaf["n"]==cell["n"]
        assert leaf["accepted_unordered_pairs"]==cell["retained_pairs"]
        assert 4*cell["floor_cells"]==cell["positive_Bernstein_coefficients"]
    results["monotonicity"]=[{k:v for k,v in x.items() if k in ["n","retained_pairs","floor_cells","positive_Bernstein_coefficients","R_derivative_strict_lower"]} for x in bern]
    sieve=load(ROOT/"repro/order_sieve/sieve/RESULTADO.json")["paineis"]["100"]["estatistica"]
    assert (sieve["posto_crescente"],sieve["maiores_ou_iguais"],sieve["iguais"],sieve["controles_positivos"])==(82,19,0,100)
    results["sieve_pairing"]={k:sieve[k] for k in ["primos","mediana","posto_crescente","maiores_ou_iguais"]}
    print(json.dumps(results,indent=2))


if __name__=="__main__":
    main()
