#!/usr/bin/env python3
"""
PM-01 structural check — why "prime-Mobius cancellation" is an identity.

Since mu(p) = -1 for every prime p, the Mobius field with unit prime weights
contains the prime field with a minus sign, term for term:

    T_p(t; k=0) + T_mu(t)
      = sum_{p<=X} p^{-1/2} e^{-it ln p}  +  sum_{n<=X} mu(n) n^{-1/2} e^{-it ln n}
      = sum_{n<=X, n not prime, mu(n)!=0} mu(n) n^{-1/2} e^{-it ln n}

This holds for ALL t. It is not a property of the zeta zeros.
Run: python3 check_mobius_identity.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_prime_mobius_cancellation import (  # noqa: E402
    first_primes, preceding_gaps, mobius_upto, field, weights_gap, metrics, load_zeros
)

N_P = 100
primes = first_primes(N_P)
logp = np.log(primes)
gaps = preceding_gaps(primes)
X = int(primes[-1])

mu = mobius_upto(X)
n = np.arange(1, X + 1)
keep = mu[1:] != 0
amp = mu[1:][keep].astype(float) * n[keep] ** -0.5
lam = np.log(n[keep].astype(float))

print(f"X = {X}  (N_p = {N_P})")
print("mu(p) over all primes p <= X :", sorted(set(mu[primes.astype(int)].tolist())))

is_prime = np.zeros(X + 1, dtype=bool)
is_prime[primes.astype(int)] = True
sel_prime = is_prime[n[keep]]

t = np.linspace(10.0, 300.0, 4001)
Tp0, _, _ = field(t, np.ones(N_P) * primes**-0.5, logp)
Tm, _, _ = field(t, amp, lam)
Tcomposite, _, _ = field(t, amp[~sel_prime], lam[~sel_prime])

err = float(np.max(np.abs((Tp0 + Tm) - Tcomposite)))
print(f"max_t | (T_p(k=0) + T_mu) - T_squarefree_composite |  =  {err:.3e}")
print("  -> exact to machine precision: the cancellation is algebraic, t-independent.")

w = weights_gap(gaps, logp, -0.5)
m_all = metrics(t, w, primes, amp, lam)
z, _ = load_zeros()
m_z = metrics(z[:30], w, primes, amp, lam)

print()
print("Cancellation index C and residual |T_p+T_mu| at design k = -0.5:")
print(f"  4001 t in [10,300] : med C = {np.median(m_all['C']):.4f}   "
      f"med cos(dtheta) = {np.median(m_all['cosd']):+.4f}   med |resid| = {np.median(m_all['A']):.3f}")
print(f"  first 30 zeros     : med C = {np.median(m_z['C']):.4f}   "
      f"med cos(dtheta) = {np.median(m_z['cosd']):+.4f}   med |resid| = {np.median(m_z['A']):.3f}")
print()
print("Draft's literal claim: residual < 0.07-0.1 at gamma_n")
print(f"  fraction of zeros with |T_p+T_mu| < 0.1 : {np.mean(m_z['A'] < 0.1):.3f}")
print(f"  fraction of all t   with |T_p+T_mu| < 0.1 : {np.mean(m_all['A'] < 0.1):.3f}")
print("  -> the residual at the zeros is LARGER than at generic t, not smaller.")
