"""Independent piecewise-cubic certificate for the two finite Paper A prefixes.

Requires Python 3 and python-flint 0.9.0. Run
    python -B check_bernstein.py --output BERNSTEIN.json
from any directory. The script generates the primes and reconstructs all
retained pairs from integer products. It reads no files containing weights,
experimental outcomes, fitted values or output of the dyadic certificate.
"""
from argparse import ArgumentParser
from bisect import bisect_left
from hashlib import sha256
import json
from math import floor, isqrt
from pathlib import Path
import platform

import flint
from flint import arb, ctx

ctx.prec = 160
ONE = arb(1)
ZERO = arb(0)
FLOOR = ONE / 20
START, END = -ONE / 2, ZERO
EPS = ONE / 2**52
DELTA = (ONE/10).union(ONE/10 + 2*EPS)
OFFSET = ZERO.union(EPS)


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def lower_decimal(values, places):
    """Propose a lower decimal via float; prove each strict inequality in Arb."""
    values = tuple(values)
    scale = 10**places
    candidate = floor(min(float(v.mid()) for v in values) * scale)
    while not all(v > arb(candidate)/scale for v in values):
        candidate -= 1
    return f"{candidate//scale}.{candidate%scale:0{places}d}"


def geometry(n):
    primes = [p for p in range(2, 8000)
              if all(p % d for d in range(2, isqrt(p)+1))][:n]
    require(len(primes) == n, "Prime prefix incomplete")
    logs = [arb(p).log() for p in primes]
    c = [ONE / (ONE + arb(p).sqrt()) for p in primes]
    gaps = [(p - prev)/logp for p, prev, logp in zip(primes, [1] + primes[:-1], logs)]
    require(arb(2).log() > DELTA, "Far-product exclusion failed")
    retained = []
    rejected = 0
    for i, p in enumerate(primes):
        for j in range(i, n):
            z = p * primes[j]
            if z >= 2*primes[-1]:
                rejected += n-j
                break
            h = bisect_left(primes, z)
            if h == n:
                h = n-1
            else:
                require(h > 0 and primes[h] != z, "Unexpected boundary or product hit")
                # Closest in log space; the boundary is the geometric mean.
                border = primes[h-1]*primes[h]
                require(z*z != border, "Nearest-target tie")
                if z*z < border:
                    h -= 1
            d = abs(arb(z).log() - logs[h])
            if d > DELTA:
                rejected += 1
            else:
                require(d < DELTA, "Ambiguous cutoff")
                B = (-(d/DELTA)**2).exp() * c[i] * c[j] * c[h]
                require(B > 0, "Nonpositive factor")
                retained.append((i, j, h, B))
    require(len(retained)+rejected == n*(n+1)//2, "Pair count mismatch")
    return gaps, [b*b for b in c], retained


def evaluate(k, slopes, c2, retained):
    """Value and derivative of D, using the affine branches of this interval."""
    w = [ONE+k*s if s else FLOOR for s in slopes]
    E = sum(c*a*a for c, a in zip(c2, w)) + OFFSET
    dE = 2*sum(c*a*s for c, a, s in zip(c2, w, slopes))
    ddE = 2*sum(c*s*s for c, s in zip(c2, slopes))
    U = dU = ddU = ZERO
    for i, j, h, B in retained:
        a, b, c = w[i], w[j], w[h]
        sa, sb, sc = slopes[i], slopes[j], slopes[h]
        U += B*a*b*c
        dU += B*(sa*b*c + a*sb*c + a*b*sc)
        ddU += 2*B*(sa*sb*c + sa*b*sc + a*sb*sc)
    D = 2*dU*E - 3*U*dE
    dD = 2*ddU*E - dU*dE - 3*U*ddE
    require(E > 0, "Positive energy required")
    return D, dD, U/(E*E.sqrt())


def certify(n):
    x, c2, retained = geometry(n)
    floor_crossings = [(FLOOR-ONE)/s for s in x]
    inside = []
    for corner in floor_crossings:
        if START < corner < END:
            inside.append(corner)
        else:
            require(corner < START or corner > END, "Unresolved endpoint cut")
    # Floating keys propose the order; directed interval comparisons verify it.
    knots = [START] + sorted(inside, key=float) + [END]
    require(all(a < b for a,b in zip(knots, knots[1:])), "Unresolved order of floor knots")
    coefficients = []
    for idx, (a,b) in enumerate(zip(knots, knots[1:])):
        mid = (a+b)/2
        require(all(mid < knot or mid > knot for knot in floor_crossings),
                "Unresolved affine branch")
        slopes = [s if mid > knot else 0 for s, knot in zip(x, floor_crossings)]
        left, dl, rleft = evaluate(a, slopes, c2, retained)
        right, dr, rright = evaluate(b, slopes, c2, retained)
        h = b-a
        # U is cubic and E is quadratic on the cell. In 2U'E - 3UE'
        # the two quartic coefficients cancel exactly. These four values
        # are the cubic Bernstein coefficients on t=(k-a)/(b-a).
        coefficients.extend((left, left+h*dl/3, right-h*dr/3, right))
        if idx == 0:
            natural = rleft
        if idx == len(knots)-2:
            uniform = rright
    require(all(v > 0 for v in coefficients), "Bernstein positivity failed")
    bound = lower_decimal(coefficients, 9)
    # E(k) <= E(0); every weight is nonnegative and at most one on this interval.
    max_energy = sum(c2) + OFFSET
    slope_bound = arb(bound)/(2*max_energy**2*max_energy.sqrt())
    return {"n": n, "retained_pairs": len(retained), "floor_cells": len(knots)-1,
            "positive_Bernstein_coefficients": len(coefficients),
            "D_strict_lower": bound, "R_derivative_strict_lower": lower_decimal([slope_bound], 6),
            "R_at_minus_one_half_ball": str(natural), "R_uniform_ball": str(uniform),
            "R_uniform_minus_R_natural_ball": str(uniform-natural)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = {
        "claim": "For each listed prefix R(k) is strictly increasing on [-1/2,0]. "
                 "The derivative bounds apply on each open floor cell, with one-sided "
                 "limits at the endpoints. R is continuous at each knot.",
        "parameters": {
            "gap": "preceding prime, g_2=1, x_i=g_i/log(p_i)",
            "weight": "max(1/20,1+k*x_i), amplitude w_i/(sqrt(p_i)+1)",
            "delta": "[1/10, 1/10 + 2*2^-52], a common fixed choice in cutoff and Gaussian",
            "energy": "sum(a_i^2) + eta, with any constant eta in [0, 2^-52]",
            "scope": "Mathematical delta=1/10, eta=0 is included. Tolerance enclosures "
                     "also cover the indicated guards for this formula on unrescaled weights. "
                     "They do not represent an unrestricted floating-point error analysis."},
        "verification": {
            "method": "Exact integer nearest neighbours, outward Arb balls, cubic Bernstein "
                      "coefficients on each separately verified floor cell.",
            "precision_bits": ctx.prec, "python": platform.python_version(),
            "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
            "platform": [platform.system(), platform.machine()],
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest()},
        "prefixes": [certify(n) for n in (100, 1000)]}
    report = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_bytes(report.encode("utf-8"))
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
