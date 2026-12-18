"""Reproduce the selected Paper A comparisons with the Python standard library."""
from array import array
from bisect import bisect_left
import cmath
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations_with_replacement
import json
import math
from pathlib import Path
from statistics import fmean, median, pstdev, stdev
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FLOOR, K, DELTA = .05, -.5, .1
EPS = sys.float_info.epsilon


def check(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, ref, label):
    check(math.isclose(x, float(ref), abs_tol=5e-11, rel_tol=3e-10), f"{label}: {x} vs {ref}")


def read_json(name):
    return json.loads((DATA / name).read_bytes())


def read_csv(name):
    with (DATA / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def primes(n):
    bound = math.ceil(n * (math.log(n) + math.log(math.log(n)))) + 10
    sieve = bytearray([1]) * (bound + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, math.isqrt(bound)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((bound-p*p)//p + 1)
    result = array("I", (p for p, present in enumerate(sieve) if present))[:n]
    check(len(result) == n, "Sieve too short")
    return result


class PcgIndices:
    """PCG XSL-RR 128/64 then NumPy's masked Fisher–Yates for these small arrays."""
    def __init__(self, record):
        self.state = int(record["state"])
        self.inc = int(record["inc"])
        self.pending = None

    def next_uint32(self):
        if self.pending is not None:
            word, self.pending = self.pending, None
            return word
        self.state = (self.state*47026247687942121848144207491837523525 + self.inc) % (1 << 128)
        high = self.state >> 64
        low = self.state % (1 << 64)
        rotation = high >> 58
        mixed = high ^ low
        raw = ((mixed >> rotation) | (mixed << ((-rotation) % 64))) % (1 << 64)
        self.pending = raw >> 32
        return raw % (1 << 32)

    def permutation(self, n):
        indices = list(range(n))
        for i in range(n-1, 0, -1):
            mask = (1 << i.bit_length()) - 1
            j = self.next_uint32() & mask
            while j > i:
                j = self.next_uint32() & mask
            indices[i], indices[j] = indices[j], indices[i]
        return indices


def gap_weights(logs, gaps):
    return [max(FLOOR, 1 + K*g/lp) for g,lp in zip(gaps, logs)]


def add_indices_to_hash(digest, indices):
    binary = array("H", indices)
    if sys.byteorder != "little":
        binary.byteswap()
    check(binary.itemsize == 2, "uint16 size")
    digest.update(binary.tobytes())


class Triads:
    def __init__(self, p, amplitude_offset=1):
        self.c = [1/(math.sqrt(x)+amplitude_offset) for x in p]
        self.terms = []
        logs = list(map(math.log,p))
        for i,j in combinations_with_replacement(range(len(p)),2):
            target = logs[i]+logs[j]
            if target > logs[-1]+DELTA+EPS:
                continue
            right = min(bisect_left(logs,target),len(logs)-1)
            left = max(0,right-1)
            t = min((left,right),key=lambda n: abs(logs[n]-target))
            d = abs(logs[t]-target)
            if d <= DELTA+EPS:
                base = math.exp(-(d/(DELTA+EPS))**2)*self.c[i]*self.c[j]*self.c[t]
                self.terms.append((i,j,t,base))

    def metric(self,w):
        num = sum(b*w[i]*w[j]*w[t] for i,j,t,b in self.terms)
        norm = sum((c*u)**2 for c,u in zip(self.c,w))
        return num / norm**1.5


def matched_energy(p, weights, probes):
    amps = [w/math.sqrt(x) for w,x in zip(weights,p)]
    budget = sum(map(abs,amps))
    # Unit budget on both sides gives the same ratio as any common positive S1.
    field = [sum(a*phase for a,phase in zip(amps,row))/budget for row in probes]
    return fmean(abs(v)**2 for v in field)


def check_amplitude_conventions(p, w, summary):
    """At the anchor, use a full nearest-mode search and sum modal products directly."""
    logs = list(map(math.log, p))
    direct = []
    for i,j in combinations_with_replacement(range(len(p)),2):
        target = logs[i]+logs[j]
        t = min(range(len(p)), key=lambda t: abs(logs[t]-target))
        distance = abs(logs[t]-target)
        if distance <= DELTA+EPS:
            direct.append((i,j,t,math.exp(-(distance/(DELTA+EPS))**2)))
    check(len(direct)==summary["identical_selected_pairs"],"Independent nearest-mode search")
    for label,offset in (("sqrt_p_plus_1",1),("sqrt_p",0)):
        for arm,weights in (("natural",w),("uniform",[1]*len(w))):
            a = [weight/(math.sqrt(mode)+offset) for weight,mode in zip(weights,p)]
            numerator = math.fsum(kernel*a[i]*a[j]*a[t] for i,j,t,kernel in direct)
            value = numerator / math.fsum(x*x for x in a)**1.5
            close(value,summary[label][arm],f"Independent {label} {arm}")


def p2_and_anchor(p, pcg):
    p2, anchor = read_json("p2.json"), read_csv("validation_anchor.csv")[0]
    zeros = list(map(float,(DATA/"zeros_500.txt").read_text().split()))[:30]
    rng = PcgIndices(pcg["states"]["20261005"])
    p2_result = {}
    for n in (100,1000):
        ref = p2[f"NP{n}"]
        q = p[:n]
        logs = list(map(math.log,q))
        gaps = [1] + [b-a for a,b in zip(q,q[1:])]
        w = gap_weights(logs,gaps)
        tri = Triads(q)
        uniform, natural = tri.metric([1]*n), tri.metric(w)
        close(uniform,ref["a_como_esta"]["uni"],"R uniform")
        close(natural,ref["a_como_esta"]["gap"],"R natural")
        means = {}
        for control,field in (("weights","d_permuta_pesos"),("gaps","e_shuffle_gaps")):
            digest, values = sha256(), []
            for _ in range(p2["nperm"]):
                order = rng.permutation(n)
                add_indices_to_hash(digest,order)
                v = [w[ix] for ix in order] if control == "weights" else gap_weights(logs,[gaps[ix] for ix in order])
                values.append(tri.metric(v))
            check(digest.hexdigest()==pcg["stream_sha256_uint16le"][f"{n}_{control}"],f"Permutation stream {n} {control}")
            means[control] = fmean(values)
            close(means[control],ref[field]["media"],f"Mean {control}")
            close(pstdev(values),ref[field]["sd"],f"Population SD {control}")
            close(sum(v<=natural for v in values)/len(values),ref[field]["p_emp_"+("perm" if control=="weights" else "shuf")+"_le_gap"],"empirical tail")
        p2_result[n] = {"uniform":uniform,"natural":natural,"means_1000":means,
                        "fraction":(uniform-means["weights"])/(uniform-natural)}
        if n!=100:
            continue
        plain = Triads(q, amplitude_offset=0)
        triples = [row[:3] for row in tri.terms]
        check(len(triples)==181 and triples==[row[:3] for row in plain.terms],
              "The amplitude conventions must use the same 181 pairs and nearest modes")
        denominators = {"identical_selected_pairs": len(triples),
                        "sqrt_p_plus_1": {"natural": natural, "uniform": uniform},
                        "sqrt_p": {"natural": plain.metric(w), "uniform": plain.metric([1]*n)}}
        check_amplitude_conventions(q,w,denominators)
        probes = [[cmath.exp(-1j*t*lp) for lp in logs] for t in zeros]
        eu = matched_energy(q,[1]*n,probes)
        re = eu/matched_energy(q,w,probes)
        close(re,anchor["RE_S1_gap"],"30-probe matched energy")
        archived = read_csv("shuffle50.csv")
        check([int(row["seed"]) for row in archived]==list(range(42,92)),"50 ordered seeds")
        shuffle, energies = [], []
        for row in archived:
            indices = PcgIndices(pcg["states"][row["seed"]]).permutation(n)
            ws = gap_weights(logs,[gaps[i] for i in indices])
            rd, er = tri.metric(ws), eu/matched_energy(q,ws,probes)
            close(rd,row["Rd_S1"],"canonical shuffle R")
            close(er,row["RE_S1"],"canonical shuffle E ratio")
            shuffle.append(rd)
            energies.append(er)
        close(fmean(shuffle),anchor["Rd_S1_shuf_mean"],"50-seed R")
        close(fmean(energies),anchor["RE_S1_shuf_mean"],"mean of 50 ratios")
        anchor_result = {"shuffle50_R_mean":fmean(shuffle),"shuffle50_R_pop_sd":pstdev(shuffle),
                         "E_uniform_over_natural":re,"mean_E_uniform_over_shuffle":fmean(energies),
                         "amplitude_denominator_comparison": denominators}
        moment_result = moments(tri,w,natural,pcg)
    return p2_result,anchor_result,moment_result


def moments(tri,w,ordered,pcg):
    ref = read_json("c1411.json")["-0.5"]["primos"]
    n = len(w)
    s1,s2,s3 = (sum(x**exponent for x in w) for exponent in (1,2,3))
    m3 = (s1**3-3*s1*s2+2*s3)/(n*(n-1)*(n-2))
    m21 = (s1*s2-s3)/(n*(n-1))
    check(all(k not in (i,j) for i,j,k,b in tri.terms),"Unexpected repeated nearest-mode index")
    num_mean = sum(b*(m3 if i!=j else m21) for i,j,k,b in tri.terms)
    energy_mean = s2/n * sum(c*c for c in tri.c)
    ratio = num_mean/energy_mean**1.5
    num_ord = sum(b*w[i]*w[j]*w[k] for i,j,k,b in tri.terms)
    energy_ord = sum((c*v)**2 for c,v in zip(tri.c,w))
    num_neighbor = sum(b*w[i]*w[j]*(s1/n) for i,j,k,b in tri.terms)
    for val,field in ((ratio,"R_perm_formula"),(num_ord/num_neighbor,"f_viz"),
                      (num_neighbor/num_mean,"f_par"),((energy_mean/energy_ord)**1.5,"f_E"),
                      (ordered/ratio,"rho_formula"),(len(tri.terms),"n_triades")):
        close(val,ref[field],field)
    rng, digest, values = PcgIndices(pcg["states"]["1411"]), sha256(), []
    for _ in range(2000):
        indices = rng.permutation(n)
        add_indices_to_hash(digest,indices)
        values.append(tri.metric([w[ix] for ix in indices]))
    check(digest.hexdigest()==pcg["stream_sha256_uint16le"]["100_C1411"], "C1411 permutation stream")
    close(fmean(values),ref["R_perm_MC"],"C1411 mean of ratios")
    close(pstdev(values),ref["sd_perm"],"C1411 population SD")
    return {"triads":len(tri.terms),"moment_three_distinct":m3,"moment_two_equal":m21,
            "ratio_of_moments":ratio,"mean_of_ratios_2000_permutations":fmean(values)}


def count_floors(p):
    small,large = read_json("floor_small.json")["s1"],read_json("floor_large.json")
    output = {}
    for n in (100,1000,10000,100000,1000000):
        previous = 1
        scores = []
        for mode in p[:n]:
            scores.append((mode-previous)/math.log(mode))
            previous = mode
        scores.sort(reverse=True)
        # For inclusive hits this rank is the first point to fail f<=0.20.
        boundary = (FLOOR-1)/scores[n//5]
        floor_count = sum(1+K*x<=FLOOR+100*EPS for x in scores)
        if n in (100,1000):
            rec = small["A100" if n==100 else "N1000"]
            k_ref, f_ref = rec["piso_exacto"],rec["f_floor"]["-0.50"]
        else:
            rec = large[str(n)]
            k_ref, f_ref = rec["piso"],rec["-0.5"]
        close(boundary,k_ref,"boundary")
        close(floor_count/n,f_ref,"floor fraction")
        count_boundary = sum(1+boundary*x<=FLOOR+100*EPS for x in scores)
        check(count_boundary > n//5,"Inclusive boundary must fail")
        output[n] = {"hits":floor_count,"total_modes":n,"lower_boundary":boundary,"hits_at_boundary":count_boundary}
    return output


def alphabet():
    d, ref = read_csv("s3_trials.csv"),read_json("s3_result.json")["por_Np"]
    check(read_json("s3_meta.json")["smoke"] is False,"Smoke inputs")
    out = {}
    for n in ("100","500"):
        rows = [r for r in d if r["Np"]==n]
        prime, = [r for r in rows if r["alfabeto"]=="P"]
        draws = [r for r in rows if r["alfabeto"]=="S3"]
        check(sorted(int(r["draw"]) for r in draws)==list(range(200)),"S3 completeness")
        ratio = lambda r: float(r["Rd_gap"])/float(r["Rd_uni"])
        samples = list(map(ratio,draws))
        prime_ratio = ratio(prime)
        collision_counts = [int(r["colisoes"]) for r in draws]
        collision_summary = {"mean": fmean(collision_counts), "median": median(collision_counts),
                             "min": min(collision_counts), "max": max(collision_counts)}
        below_prime = sum(x < prime_ratio for x in samples)
        check(below_prime==ref[n]["rank"], "Strict S3 count below the prime ratio")
        expected = (27.5,6,55) if n=="100" else (125.5,29,214)
        check(tuple(collision_summary[k] for k in ("median","min","max"))==expected, "S3 C21 summary")
        mean,sd = fmean(samples),stdev(samples)
        for x,k in ((prime_ratio,"rho_P"),(mean,"rho_S3_mean"),(sd,"rho_S3_sd"),
                    (collision_summary["mean"],"colisoes_mean")):
            close(x,ref[n][k],k)
        below = sum(x<1 for x in samples)
        check(below==200 and mean+3*sd<1,"S3 separation")
        out[n] = {"below_one":below,"draws":len(draws),"prime_ratio":prime_ratio,
                  "strictly_below_prime_ratio":below_prime,"equal_to_prime_ratio":samples.count(prime_ratio),
                  "mean_of_200_ratios":mean,"mean_plus_three_sample_sd":mean+3*sd,
                  "mean_exact_pair_product_equals_member":collision_summary["mean"],
                  "C21_pair_product_equals_member":collision_summary}
    return out


def sidon_examples():
    out = []
    for alphabet_ in ((4,6,8,12),(6,10,15,25),(2,4)):
        products = [x*y for x,y in combinations_with_replacement(alphabet_,2)]
        collision_pairs = sum(m*(m-1)//2 for m in Counter(products).values())
        out.append({"alphabet":alphabet_,"C21":sum(x in alphabet_ for x in products),"C22":collision_pairs})
    check([(r["C21"],r["C22"]) for r in out]==[(0,1),(0,1),(1,0)],"Sidon predicates")
    return out


def main():
    manifest = json.loads((HERE/"MANIFEST.json").read_bytes())
    for name,r in manifest["data"].items():
        b = (DATA/name).read_bytes()
        check(len(b)==r["bytes"] and sha256(b).hexdigest()==r["sha256"],name)
    pcg = read_json("pcg64_initial.json")
    for rec in pcg["states"].values():
        check(PcgIndices(rec).permutation(100)[:8]==rec["test_first_8_of_100"],"RNG fixture")
    p = primes(1_000_000)
    p2,anchor,cm = p2_and_anchor(p,pcg)
    print(json.dumps({"checks":"passed","p2":p2,"canonical":anchor,"C1411":cm,
                      "floor":count_floors(p),"S3":alphabet(),"Sidon":sidon_examples()},indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
