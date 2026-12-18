"""Certify monotonicity of the finite Paper A index on -1/2 <= k <= 0.

Run with Python 3 and python-flint 0.9.0: python check_monotonicity.py
All logarithms are natural. The readout is the exact formula in the paper,
using delta = 1/10 and no machine-epsilon guard in the energy denominator.
"""
from bisect import bisect_left
from fractions import Fraction
import json
from math import isqrt
from flint import arb, ctx

ctx.prec = 160
zero, one = arb(0), arb(1)
floor = one / 20
delta = one / 10


def geometry(n):
    primes = [p for p in range(2, 8000) if all(p % q for q in range(2, isqrt(p) + 1))][:n]
    assert len(primes) == n
    x = [(p - prev) / arb(p).log() for p, prev in zip(primes, [1] + primes[:-1])]
    c = [one / (one + arb(p).sqrt()) for p in primes]
    terms = []
    for i, p in enumerate(primes):
        for j in range(i, n):
            t = p * primes[j]
            if t >= 2 * primes[-1]:
                assert arb(2).log() > delta
                break
            right = bisect_left(primes, t)
            assert right > 0
            if right == n:
                h = n - 1
            else:
                assert primes[right] != t and t*t != primes[right-1]*primes[right]
                h = right-1 if t*t < primes[right-1]*primes[right] else right
            distance = abs((arb(t) / primes[h]).log())
            if distance > delta:
                continue
            assert distance < delta
            b = (-(distance/delta)**2).exp() * c[i]*c[j]*c[h]
            assert b > 0
            terms.append((i, j, h, b))
    return x, [v*v for v in c], terms


def as_ball(k):
    return arb(k.numerator) / k.denominator


def endpoints(k, x):
    raw = [one + as_ball(k)*v for v in x]
    w = [a.max(floor) for a in raw]
    # At a knot both one-sided derivatives are covered by these bounds.
    slope_low = [v if a > floor else zero for a, v in zip(raw, x)]
    slope_high = [zero if a < floor else v for a, v in zip(raw, x)]
    return w, slope_low, slope_high


def cubic(w, terms):
    return sum(b*w[i]*w[j]*w[h] for i, j, h, b in terms)


def certify(n):
    from functools import lru_cache
    x, c2, terms = geometry(n)

    @lru_cache(None)
    def values(k):
        w, lo, hi = endpoints(k, x)
        energy = sum(c*a*a for c, a in zip(c2, w))
        de_high = 2*sum(c*a*v for c, a, v in zip(c2, w, hi))
        du_low = sum(b*(lo[i]*w[j]*w[h] + w[i]*lo[j]*w[h] + w[i]*w[j]*lo[h])
                     for i, j, h, b in terms)
        return cubic(w, terms), energy, du_low, de_high

    def score(k):
        u, e, _, _ = values(Fraction(k))
        return u/(e*e.sqrt())

    stack = [(Fraction(-1, 2), Fraction(0), 0)]
    leaves = []
    while stack:
        l, r, depth = stack.pop()
        _, e_low, du_low, _ = values(l)
        u_high, _, _, de_high = values(r)
        # All factors and one-sided slopes are nonnegative and nondecreasing.
        lower = 2*du_low*e_low - 3*u_high*de_high
        if lower > 0:
            leaves.append((l, r, depth, lower))
        else:
            if depth >= 20:
                raise ArithmeticError(f'No sign certificate in {l}, {r}.')
            mid = (l+r)/2
            stack.extend([(l, mid, depth+1), (mid, r, depth+1)])
    leaves.sort(key=lambda z:z[0])
    assert leaves[0][0] == Fraction(-1, 2) and leaves[-1][1] == 0
    assert all(a[1] == b[0] for a, b in zip(leaves, leaves[1:]))
    assert all(v[3] > 0 for v in leaves)
    u, g = score(0), score(Fraction(-1,2))
    return {'n': n, 'accepted_unordered_pairs': len(terms),
            'certified_intervals':len(leaves), 'max_bisection_depth':max(z[2] for z in leaves),
            'score_at_zero':str(u),'score_at_minus_one_half':str(g),
            'gap_over_uniform_at_minus_one_half':str(g/u),
            'certified_lower_bound_by_interval':[
                [str(l),str(r), str(bound)] for l,r,_,bound in leaves]}


if __name__ == '__main__':
    print(json.dumps({'precision_bits':ctx.prec, 'prefixes':[certify(100),certify(1000)]},indent=2))
