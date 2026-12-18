"""Replay only the archived orders. Called by check.py --replay."""
from bisect import bisect_left
from hashlib import sha256
from math import exp, log, sqrt
from statistics import mean, stdev
from struct import Struct
from sys import float_info

EPS = float_info.epsilon


class Orders:
    """Archived PCG64 state, low 32 bits first, masked Fisher-Yates."""
    def __init__(self, record):
        self.state = int(record["state"])
        self.inc = int(record["inc"])
        self.pending = None

    def word(self):
        if self.pending is not None:
            word, self.pending = self.pending, None
            return word
        self.state = (47026247687942121848144207491837523525 * self.state
                      + self.inc) % (1 << 128)
        r = self.state >> 122
        x = (self.state >> 64) ^ (self.state % (1 << 64))
        result = ((x >> r) | (x << ((-r) % 64))) % (1 << 64)
        self.pending = result >> 32
        return result % (1 << 32)

    def read(self, n, count, expected):
        digest, pack = sha256(), Struct("<%dH" % n).pack
        bank = []
        for _ in range(count):
            order = list(range(n))
            for i in range(n-1, 0, -1):
                mask = (1 << i.bit_length()) - 1
                j = self.word() & mask
                while j > i:
                    j = self.word() & mask
                order[i], order[j] = order[j], order[i]
            bank.append(order)
            digest.update(pack(*order))
        if digest.hexdigest() != expected:
            raise ValueError("Order stream failed SHA-256 before scoring")
        return bank


def geometry(n, delta):
    primes = []
    for p in range(2, 7920):
        if all(p % q for q in primes if q*q <= p):
            primes.append(p)
        if len(primes) == n:
            break
    gaps = [1] + [b-a for a, b in zip(primes, primes[1:])]
    logs = list(map(log, primes))
    terms = []
    for i, u in enumerate(logs):
        for j in range(i, n):
            target = u + logs[j]
            if target > logs[-1] + delta + EPS:
                break
            right = min(bisect_left(logs, target), n-1)
            t = min((right-1, right), key=lambda k: abs(logs[k]-target))
            d = abs(logs[t]-target)
            if d <= delta + EPS:
                terms.append((i, j, t, exp(-(d/(delta+EPS))**2)))
    return logs, gaps, [1/(1+sqrt(p)) for p in primes], terms


def measure(a, terms):
    u = sum(c*a[i]*a[j]*a[t] for i, j, t, c in terms)
    e = sum(x*x for x in a) + EPS
    z = e**(-1.5)
    return u, e, z, u*z


def receiver_credit(w, g, selected, slots, uw, ug, ew, eg, zw, zg):
    # Integrate each selected derivative on the straight path G -> W.
    # The other factors form a quadratic, so Simpson's rule is exact.
    du = de = 0.0
    for i in selected:
        part = 0.0
        for j, t, c in slots[i]:
            part += c*(g[j]*g[t] + (g[j]+w[j])*(g[t]+w[t]) + w[j]*w[t])/6
        du += (w[i]-g[i])*part
        de += (w[i]-g[i])*(w[i]+g[i])
    x, y = sqrt(ew), sqrt(eg)
    secant = -(ew+x*y+eg)/((x*y)**3*(x+y))
    return du*(zw+zg)/2, de*secant*(uw+ug)/2


def replay(data, close):
    rng = Orders(data["pcg64"])
    m = data["orders_per_stream"]
    for n in (100, 1000):
        ref = data["prefixes"][str(n)]
        logs, gaps, scale, terms = geometry(n, data["delta"])
        close(len(terms), ref["retained_pairs"], "retained pairs")
        slots = [[] for _ in range(6)]
        for i, j, t, c in terms:
            for a, b, h in ((i, j, t), (j, i, t), (t, i, j)):
                if a < 6:
                    slots[a].append((b, h, c))

        def evaluate(raw):
            a = [s*abs(x) for s, x in zip(scale, raw)]
            base = measure(a, terms)
            scores = {"signed": base[-1]}
            for name, limit in (("zero", 0.0), ("floor", data["floor"])):
                b = [s*(x if x > limit else limit) for s, x in zip(scale, raw)]
                scores[name] = measure(b, terms)[-1]
            return a, base, scores

        raw = [1+data["k"]*h/lp for h, lp in zip(gaps, logs)]
        natural = evaluate(raw)[2]
        for key, score in natural.items():
            close(score, ref["separate_streams"][key]["natural"], key+" natural")
        separate = {}
        for name in ("weights", "gaps"):
            stream = ref["streams"][name]
            orders = rng.read(n, m, stream["sha256_uint16le"])
            if n == 100 and name == "weights" and orders[0][:8] != data["pcg64"]["test_first_8_of_100"]:
                raise ValueError("First archived order differs")
            rows, d, own = [], {key: [] for key in natural}, {key: [] for key in natural}
            for order in orders:
                w, (uw, ew, zw, rw), sw = evaluate([raw[j] for j in order])
                new = [1+data["k"]*gaps[j]/lp for j, lp in zip(order, logs)]
                g, (ug, eg, zg, rg), sg = evaluate(new)
                for key in natural:
                    d[key].append(sw[key]-sg[key])
                    own[key].append((sw if name == "weights" else sg)[key])
                sel = [i for i in range(6) if new[i] < 0]
                a, b = receiver_credit(w, g, sel, slots, uw, ug, ew, eg, zw, zg)
                du, dz = uw-ug, zw-zg
                rows.append(dict(U_weights=uw, U_gaps=ug, E_weights=ew, E_gaps=eg,
                                 Z_weights=zw, Z_gaps=zg, R_weights=rw, R_gaps=rg,
                                 D=rw-rg, numerator=du*(zw+zg)/2, normalization=dz*(uw+ug)/2,
                                 numerator_at_Zg=du*zg, numerator_at_Zw=du*zw,
                                 normalization_at_Ug=dz*ug, normalization_at_Uw=dz*uw,
                                 small_large_slots=len(sel), small_large_num=a,
                                 small_large_norm=b, small_large_total=a+b))
            for key in natural:
                close(mean(own[key]), ref["separate_streams"][key][name], key+" "+name)
                close(mean(d[key]), stream["paired_D"][key], key+" paired")
            diff = [x-y for x, y in zip(d["floor"], d["signed"])]
            close(stdev(diff)/sqrt(m), stream["signed_floor_mc_se"], "paired SE")
            for key, record in stream["signed"].items():
                values = [row[key] for row in rows]
                close(mean(values), record["mean"], key+" mean")
                close(stdev(values)/sqrt(m), record["mc_se"], key+" SE")
            separate[name] = own
        for key, record in ref["changes"].items():
            start, end = key.split("_")
            variance = sum(stdev(x-y for x, y in zip(own[end], own[start]))**2
                           for own in separate.values())
            close(sqrt(variance/m), record["mc_se"], key+" SE")
        print(f"Replay N={n} passed for both archived streams, {m} orders each.")
