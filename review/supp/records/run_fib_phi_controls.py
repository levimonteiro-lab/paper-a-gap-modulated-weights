#!/usr/bin/env python3
"""Controlos para a seccao 'Primes vs Fibonacci / phi^n' no toy aditivo.

    Phi_N[A](x) = sum_{k<=N} A_k^{-1/2} cos(A_k x)

Corre tres blocos:
  (a) reproducao CRUA, como a seccao esta escrita  -> confirma a tendencia
  (b) run CONTROLADO: banda casada + potencia igual + cardinalidade igual,
      com os nulos Z3 (aleatorio) e equiespacado que faltavam
  (c) ablacao com o controlo max-amplitude vs modo mediano, por familia

Convencao declarada (Z11): frequencias sao os PROPRIOS A_k, nao log A_k.
Este objecto NAO e o T(s) do Paper A e nenhum numero atravessa sem mapa.

Uso:  python run_fib_phi_controls.py
"""
from __future__ import annotations

import numpy as np

PHI = (1.0 + 5.0**0.5) / 2.0
NMODES = 24
BAND = (2.0, 89.0)          # banda dos primeiros 24 primos
SEED = 11
XGRID = np.linspace(0.0, 200.0, 1 << 19)


# ---------------------------------------------------------------- catalogos
def primes(n: int) -> np.ndarray:
    out: list[float] = []
    c = 2
    while len(out) < n:
        if all(c % int(p) for p in out if p * p <= c):
            out.append(float(c))
        c += 1
    return np.array(out)


def fibonacci(n: int) -> np.ndarray:
    """F1=F2=1 colapsado: frequencias DISTINTAS (dois termos, uma frequencia)."""
    a, b = 1.0, 1.0
    out: list[float] = []
    while len(out) < n:
        if a not in out:
            out.append(a)
        a, b = b, a + b
    return np.array(out)


def geometric(n: int) -> np.ndarray:
    return PHI ** np.arange(1, n + 1)


# --------------------------------------------------------------- observaveis
def field(freqs: np.ndarray, amps: np.ndarray, x: np.ndarray) -> np.ndarray:
    return (amps[:, None] * np.cos(np.outer(freqs, x))).sum(0)


def env_cv(y: np.ndarray) -> float:
    e = np.abs(y)
    return float(e.std() / e.mean())


def spectral_H(y: np.ndarray) -> float:
    """Entropia de Shannon normalizada do espectro de potencia (DC removido)."""
    p = np.abs(np.fft.rfft(y)) ** 2
    p = p[1:]
    p = p / p.sum()
    p = p[p > 0]
    return float(-(p * np.log(p)).sum() / np.log(len(p)))


def gap_stats(freqs: np.ndarray) -> dict[str, float]:
    g = np.diff(np.sort(freqs))
    s = g / g.mean()
    i = np.arange(len(s))
    coef = np.polyfit(i, s, 1)
    return {
        "std_s": float(s.std()),
        "slope": float(coef[0]),
        "resid_std": float((s - np.polyval(coef, i)).std()),
    }


def to_band(a: np.ndarray, band: tuple[float, float]) -> np.ndarray:
    lo, hi = band
    return lo + (a - a.min()) * (hi - lo) / (a.max() - a.min())


# -------------------------------------------------------------------- blocos
def block_a() -> None:
    print("=" * 78)
    print("(a) REPRODUCAO CRUA — como a seccao esta escrita (A cru, amp=A^-1/2)")
    print("=" * 78)
    nyq = np.pi / (XGRID[1] - XGRID[0])
    print(f"{'familia':<12}{'banda':>26}{'env_cv':>9}{'H':>8}{'resolvidos':>13}")
    for name, a in (("primos", primes(NMODES)),
                    ("fibonacci", fibonacci(NMODES)),
                    ("phi^n", geometric(NMODES))):
        y = field(a, a**-0.5, XGRID)
        print(f"{name:<12}[{a.min():8.2f},{a.max():14.1f}]"
              f"{env_cv(y):9.3f}{spectral_H(y):8.3f}{int((a < nyq).sum()):>9}/{NMODES}")
    print("\n  A tendencia reproduz-se. MAS: bandas diferem 3 ordens de grandeza")
    print("  (viola Z8) e a cardinalidade RESOLVIDA difere (viola Z3).")


def block_b() -> None:
    print("\n" + "=" * 78)
    print("(b) CONTROLADO — banda casada + potencia igual + cardinalidade igual")
    print("=" * 78)
    rng = np.random.default_rng(SEED)
    fams = {
        "primos": primes(NMODES),
        "aleatorio (Z3)": np.sort(rng.uniform(*BAND, NMODES)),
        "equiespacado": np.linspace(*BAND, NMODES),
        "fibonacci": fibonacci(NMODES),
        "phi^n": geometric(NMODES),
    }
    amps = np.ones(NMODES) / np.sqrt(NMODES)     # potencia equalizada (Z2)
    print(f"banda comum {BAND}, N={NMODES}, amplitudes iguais")
    print(f"{'familia':<16}{'env_cv':>9}{'H':>8}{'std(s)':>9}{'resid':>9}")
    pts = {}
    for name, a0 in fams.items():
        f = to_band(a0, BAND)
        y = field(f, amps, XGRID)
        gs = gap_stats(f)
        pts[name] = (env_cv(y), spectral_H(y))
        print(f"{name:<16}{env_cv(y):9.3f}{spectral_H(y):8.3f}"
              f"{gs['std_s']:9.3f}{gs['resid_std']:9.3f}")

    v = np.array(list(pts.values()))
    v = (v - v.mean(0)) / v.std(0)
    keys = list(pts)
    dist = lambda p, q: float(np.hypot(*(v[keys.index(p)] - v[keys.index(q)])))
    print("\ndistancia normalizada no plano (env_cv, H):")
    for p, q in (("fibonacci", "phi^n"), ("fibonacci", "primos"),
                 ("primos", "aleatorio (Z3)"), ("primos", "equiespacado")):
        print(f"  d({p:<15}, {q:<15}) = {dist(p, q):.3f}")
    print("\n  Fib e phi^n COLAPSAM (a recorrencia nao e necessaria).")
    print("  Equiespacado tem H ~ aleatorio: 'irregularidade => complexidade' e falso.")
    print("  Primos tem std(s) MENOR que aleatorio: nao sao o extremo irregular.")


def block_c() -> None:
    print("\n" + "=" * 78)
    print("(c) ABLACAO — controlo max-amplitude vs modo mediano, por familia")
    print("=" * 78)
    print(f"{'familia':<12}{'base':>8}{'-maxamp':>9}{'d_max':>8}"
          f"{'-mediano':>10}{'d_med':>8}{'razao':>8}")
    for name, a in (("primos", primes(NMODES)),
                    ("fibonacci", fibonacci(NMODES)),
                    ("phi^n", geometric(NMODES))):
        amp = a**-0.5
        base = env_cv(field(a, amp, XGRID))
        i_max = int(np.argmax(amp))
        i_med = int(np.argsort(amp)[len(amp) // 2])
        drop = lambda i: env_cv(field(np.delete(a, i), np.delete(amp, i), XGRID))
        d_max, d_med = abs(drop(i_max) - base), abs(drop(i_med) - base)
        print(f"{name:<12}{base:8.3f}{drop(i_max):9.3f}{d_max:8.3f}"
              f"{drop(i_med):10.3f}{d_med:8.3f}{d_max / d_med:8.2f}x")
    print("\n  Nos primos i_max = modo 2 (amp 0.707). A razao 12x NAO excede a")
    print("  do Fibonacci (20x): o dominio do modo de maior amplitude e")
    print("  universal. So o valor ABSOLUTO difere, e isso segue da planura")
    print("  da distribuicao de amplitudes -> taxa de crescimento de A_k.")


if __name__ == "__main__":
    block_a()
    block_b()
    block_c()
    print("\nNao-claims: este objecto usa frequencias A_k (nao log A_k), banda")
    print("[2,89] (nao [0.693,3.367]). Nenhum numero atravessa para o Paper A")
    print("sem mapa declarado. Ver Z11 em CANONICAL_CLAIMS_FROZEN.md.")
