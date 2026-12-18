"""Verify the archived A-06 summaries. Add --replay for deterministic playback."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "03c4e4591e7eca93792661d69a8c7cf45159b9317257ebafec68dfadc31d6df9"


def close(actual, expected, label):
    if not isclose(actual, expected, rel_tol=0, abs_tol=5e-12):
        raise ValueError(f"{label} differs ({actual} vs {expected})")


def split(values):
    d = values["R_weights"] - values["R_gaps"]
    close(d, values["D"], "paired contrast")
    # Both paths G -> W, changing either U or Z first.
    a, b = values["numerator_at_Zg"], values["numerator_at_Zw"]
    c, e = values["normalization_at_Uw"], values["normalization_at_Ug"]
    close(a+c, d, "numerator first")
    close(b+e, d, "normalization first")
    close((a+b)/2, values["numerator"], "symmetric numerator")
    close((c+e)/2, values["normalization"], "symmetric normalization")
    close(values["small_large_num"]+values["small_large_norm"],
          values["small_large_total"], "receiver contribution")


def check_prefix(n, ref, m):
    scores = ref["separate_streams"]
    for key, value in ref["historical_floor"].items():
        close(scores["floor"][key], value, "historical floor "+key)
    for key, row in scores.items():
        close(row["weights"]-row["gaps"], row["contrast"], "separate "+key)
    for key, change in ref["changes"].items():
        start, end = (scores[k] for k in key.split("_"))
        for arm in ("weights", "gaps"):
            close(end[arm]-start[arm], change[arm], key+" "+arm)
        diff = end["contrast"]-start["contrast"]
        close(diff, change["difference"], key+" change")
        close(diff, change["weights"]-change["gaps"], key+" arm changes")
        close(diff/start["contrast"], change["relative_change_from_start"], key+" fraction")
    print(f"N={n}  W-G on the original streams")
    for key in ("signed", "zero"):
        d, f = scores[key]["contrast"], scores["floor"]["contrast"]
        se = ref["changes"][key+"_floor"]["mc_se"]
        print(f"  {key:6s} to 0.05   {d:.6f} -> {f:.6f}   reduction {100*(1-f/d):.2f}%   change SE {se:.6f}")

    streams = ref["streams"]
    for arm, stream in streams.items():
        paired = stream["paired_D"]
        values = {k: v["mean"] for k, v in stream["signed"].items()}
        close(values["R_"+arm], scores["signed"][arm], "signed own stream")
        close(values["D"], paired["signed"], "same-order signed")
        close(paired["floor"]-paired["signed"], stream["signed_floor_change"], "same-order floor")
        split(values)

    w, g = streams["weights"]["signed"], streams["gaps"]["signed"]
    # Average all cross-stream pairings algebraically. The cross-products
    # factor, whereas E[UZ] within one stream is already E[R].
    d = scores["signed"]["contrast"]
    cross = (w["U_weights"]["mean"]*g["Z_gaps"]["mean"]
             - g["U_gaps"]["mean"]*w["Z_weights"]["mean"])
    for key, value in (("D", d), ("numerator", (d+cross)/2), ("normalization", (d-cross)/2)):
        close(value, ref["signed_cross"][key], key+" cross-stream")

    pooled = {}
    for key, record in ref["signed_pooled"].items():
        a, b = w[key], g[key]
        mu = (a["mean"]+b["mean"])/2
        # Each sample variance is m times the squared standard error.
        ss = sum(m*((m-1)*row["mc_se"]**2 + (row["mean"]-mu)**2) for row in (a, b))
        close(mu, record["mean"], key+" pooled mean")
        close(sqrt(ss/(2*m*(2*m-1))), record["mc_se"], key+" pooled SE")
        pooled[key] = mu
    split(pooled)
    check = ref["receiver_crosscheck"]
    close(pooled["small_large_slots"]*2*m, check["count"], "receiver count")
    for key, short in (("numerator","num"), ("normalization","norm"), ("total","total")):
        close(pooled["small_large_"+short], check[key], key+" receiver cross-check")
    fraction = pooled["small_large_total"]/pooled["D"]
    close(fraction, check["share"], "receiver share")
    print(f"  Same orders, signed   {pooled['numerator']:+.6f} {pooled['normalization']:+.6f}"
          f" = {pooled['D']:+.6f}   SE {ref['signed_pooled']['D']['mc_se']:.6f}")
    print(f"  Selected receivers    {check['count']:,} of {12*m:,} slots   net share {100*fraction:.2f}%")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="also replay all four archived streams")
    args = parser.parse_args()
    raw = (HERE/"records.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("The supplied numerical extract differs from the recorded SHA-256")
    data = json.loads(raw)
    for n in ("100", "1000"):
        check_prefix(n, data["prefixes"][n], data["orders_per_stream"])
    print("Archived summary checks passed.")
    if args.replay:
        run_path(str(HERE/"replay.py"))["replay"](data, close)


if __name__ == "__main__":
    main()
