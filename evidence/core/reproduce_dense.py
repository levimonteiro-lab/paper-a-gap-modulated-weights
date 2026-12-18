"""Recompute all archived dense-scan rows using the packaged probe ordinates.

Usage: python reproduce_dense.py
Requires NumPy. Reads inputs alongside this script and writes only to stdout.
"""
from pathlib import Path
import json
import numpy as np


def calculate():
    here = Path(__file__).resolve().parent
    rows = np.loadtxt(here / "dense_scan.csv", delimiter=",", skiprows=1)
    probes = np.loadtxt(here / "dense_ordinates.txt")
    probes = np.unique(probes[probes > 0])[:1000]
    assert len(probes) == 1000
    limit = 999_983
    mask = np.ones(limit + 1, dtype=bool)
    mask[:2] = False
    for k in range(2, int(limit**0.5) + 1):
        if mask[k]:
            mask[k*k::k] = False
    primes = np.flatnonzero(mask)
    logp = np.log(primes)
    gaps = np.diff(primes, prepend=1)
    weights = np.maximum(.05, 1 - .5 * (gaps / logp))
    assert np.array_equal(primes[1:], rows[:, 1])
    assert np.array_equal(np.arange(2, len(primes) + 1), rows[:, 0])
    prior = np.zeros((4,len(probes)), dtype=complex)
    max_errors = np.zeros(9)
    mean_weight = np.cumsum(weights) / np.arange(1,len(weights) + 1)
    for start in range(0, len(primes), 64):
        stop = min(start+64,len(primes))
        logs = logp[start:stop,None]
        w = weights[start:stop,None]
        phase = logs * probes[None,:]
        sample = np.exp(-.5*logs) * (np.cos(phase) - 1j*np.sin(phase))
        pieces = [w*sample, sample, w*(-logs)*sample, (-logs)*sample]
        ts = []
        for channel, values in enumerate(pieces):
            values[0] += prior[channel]
            sums = np.cumsum(values,axis=0)
            prior[channel] = sums[-1]
            ts.append(sums)
        energies = [np.abs(q)**2 for q in ts[:2]]
        means = [e.mean(axis=1) for e in energies]
        slopes = [np.abs(2*np.real(q.conj()*qprime)).mean(axis=1)
                  for q,qprime in zip(ts[:2],ts[2:])]
        result = np.column_stack([*means, means[1]/means[0], *slopes,
                                  slopes[1]/slopes[0], mean_weight[start:stop],
                                  *(e.std(axis=1) for e in energies)])
        first = max(start, 1)
        err = np.abs(result[first-start:] - rows[first-1:stop-1,2:])
        max_errors = np.maximum(max_errors,err.max(axis=0))
        np.testing.assert_allclose(result[first-start:],rows[first-1:stop-1,2:],
                                   rtol=5.e-11,atol=5.e-11)
    lowest = rows[np.argmin(rows[:,4])]
    print(json.dumps({"rows":len(rows),"probes":len(probes),
        "min_energy_ratio":{"N":int(lowest[0]),"p":int(lowest[1]),"value":lowest[4]},
        "last_row":rows[-1,:].tolist(),"column_order":
        ["E_gap","E_uniform","R_E","grad_gap","grad_uniform","R_grad","mean_w","std_E_gap","std_E_uniform"],
        "max_absolute_difference_by_column":max_errors.tolist(),
        "rtol":5.e-11,"atol":5.e-11},indent=2))


if __name__ == "__main__":
    calculate()
