"""Rebuild the finite derivative bounds from the definitions in sections 15 and 15.1.

Run with Python 3.12 and python-flint 0.9.0. No file or network inputs.
"""
from functools import cmp_to_key
from math import isqrt
import json

from flint import arb, arb_poly, ctx


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def primes(n):
    ps = []
    p = 2
    while len(ps) < n:
        if all(p % q for q in range(2, isqrt(p) + 1)):
            ps.append(p)
        p += 1
    return ps


def triads(ps):
    # Across each row, products increase. Move h past each geometric
    # midpoint just once. At exactly a midpoint the smaller index wins.
    entries = []
    incident = [[] for _ in ps]
    for i, p in enumerate(ps):
        h = i
        for j in range(i, len(ps)):
            z = p * ps[j]
            if z >= 2 * ps[-1]:  # log(2) > 1/10
                break
            while h + 1 < len(ps) and z*z > ps[h]*ps[h+1]:
                h += 1
            r = (arb(z) / ps[h]).log() * 10
            if abs(r) < 1:
                for v in {i, j, h}:
                    incident[v].append(len(entries))
                entries.append((i, j, h, (-r*r).exp()))
            else:
                require(abs(r) > 1, "unresolved address cutoff")
    return entries, incident


def bound(D, left, right, threshold, depth=0):
    # Compose with t = midpoint + radius*u, |u| <= 1. Keep even the
    # residual quartic coefficient produced by interval roundoff.
    m = (left + right) / 2
    local = D(arb_poly([m, (right - left) / 2]))
    low = local[0] - sum(abs(local[j]) for j in range(1, 5))
    if all(low > b for b in threshold):
        return 1
    require(depth < 60 and left < m and m < right, "Taylor bound unresolved")
    return (bound(D, left, m, threshold, depth+1)
            + bound(D, m, right, threshold, depth+1))


def verify(n, twentieths, pairs, cell_count, dmin, rmin):
    ps = primes(n)
    g = [p-q for p, q in zip(ps, [1]+ps[:-1])]
    end = arb(twentieths) / 20
    c = [1/(arb(p).sqrt()+1) for p in ps]
    x = [gap / arb(p).log() for gap, p in zip(g, ps)]
    knots = [(arb(19)/20)/v for v in x]
    # Order log(p_i)/g_i via integer powers, with a separate ball check.
    def compare(i, j):
        v = ps[i]**g[j] - ps[j]**g[i]
        return (v > 0) - (v < 0)
    indices = sorted(range(n), key=cmp_to_key(compare))
    require(all(knots[i] < knots[j] for i, j in zip(indices, indices[1:])),
            "floor order unresolved")
    require(all(u < end or u > end for u in knots), "unresolved endpoint")
    inside = [i for i in indices if knots[i] < end]
    require(len(inside)+1 == cell_count, "unexpected cell count")
    entries, incident = triads(ps)
    require(len(entries) == pairs, "unexpected number of retained pairs")

    # In t = -k every mode starts on its free affine branch.
    a = [arb_poly([ci, -ci*xi]) for ci, xi in zip(c, x)]
    def term(row):
        i, j, h, factor = entries[row]
        return a[i]*a[j]*a[h]*factor
    U = sum((term(r) for r in range(pairs)), arb_poly())
    E = sum((ai*ai for ai in a), arb_poly())
    e0 = E[0]
    # R'(k) = D/(2 E^(5/2)). E is positive and at most E(0).
    denominator = 2*e0*e0*e0.sqrt()
    target = arb(dmin)
    require(target > 0, "nonpositive bound")
    threshold = arb(rmin)*denominator

    def score(t):
        return U(t)/(E(t)*E(t).sqrt())

    probes = [(arb(0), "0.390822821"), (arb(1)/2, "0.224610921"),
              (arb(11)/20, "0.190797667")] if n == 100 and twentieths == 11 else []
    tested = 0
    start = arb(0)
    leaves = 0
    for v in inside + [None]:
        stop = end if v is None else knots[v]
        require(start < stop, "empty or uncertain cell")
        D = 3*U*E.derivative() - 2*U.derivative()*E
        require(D.degree() <= 4 and D[4].contains(0), "quartic cancellation")
        leaves += bound(D, start, stop, (target, threshold))
        for t, expected in probes:
            if start <= t and (v is None or t < stop):
                require(abs(score(t)-arb(expected)) < arb(1)/2000000000,
                        "nine-place score mismatch")
                tested += 1
        if v is None:
            break
        # Pairs with repeated indices occur just once in incident[v].
        # Take out the old products, clamp v, then add the new products.
        u_before, e_before = U(stop), E(stop)
        require(a[v](stop).overlaps(c[v]/20), "knot mismatch")
        for row in incident[v]:
            U -= term(row)
        E -= a[v]*a[v]
        a[v] = arb_poly([c[v]/20])
        E += a[v]*a[v]
        for row in incident[v]:
            U += term(row)
        require(U(stop).overlaps(u_before) and E(stop).overlaps(e_before),
                "one-sided evaluation mismatch")
        start = stop
    require(tested == len(probes), "incomplete probe coverage")
    return dict(n=n, k_left=f"-{twentieths}/20", k_right=0, pairs=pairs,
                cells=cell_count, taylor_leaves=leaves,
                D_above=dmin, derivative_above=rmin, scores_checked=tested)


if __name__ == "__main__":
    ctx.prec = 224
    tests = [
        (100, 10, 181, 11, "0.047029370", "0.015634"),
        (1000, 10, 2320, 114, "0.141072760", "0.025098"),
        (100, 11, 181, 15, "0.030867978", "0.0102616"),
        (500, 11, 1081, 70, "0.074746902", "0.0154922"),
        (1000, 11, 2320, 144, "0.098025784", "0.0174397"),
    ]
    rows = [verify(*test) for test in tests]
    print(json.dumps(dict(bits=ctx.prec, checks=rows), indent=2))
