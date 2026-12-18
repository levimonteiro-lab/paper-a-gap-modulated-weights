#!/usr/bin/env python3
"""
Formula explicita truncada:

    psi(x) ~ x - sum_rho x^rho/rho - log(2pi) - 1/2 log(1 - x^-2),
    rho = 1/2 + i*gamma

-------------------------------------------------------------------------------
CORRECAO 2026-08-10 — a tabela de ordenadas estava corrompida
-------------------------------------------------------------------------------
A lista GAMMAS embutida na versao anterior tinha 100 entradas mas NAO eram os
100 primeiros zeros. Comparada com mpmath:

  * 16 ordenadas verdadeiras EM FALTA — a primeira e gamma_14 = 60.831779,
    seguida de 65.112544, 69.546402, ...
  * 14 valores presentes que NAO sao zeros (67.525520, 69.603221, ...)
  * primeira divergencia no indice 14; a partir dai a lista fica desalinhada
  * a ultima entrada era 237.899482, mas o 100o zero e 236.524230

A FORMULA estava correcta. O que faltava eram dados correctos.

Confirmacao: com a tabela corrompida, 100 zeros davam melhoria 3.23x; com os
zeros certos dao 4.06x — e o residuo passa a DESCER monotonamente ao acrescentar
zeros, que e o unico teste que distingue "formula incompleta" de "truncagem".

Os zeros vem agora de mpmath (`zetazero`), com cache em disco.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path("explicit_formula_check")
OUT.mkdir(parents=True, exist_ok=True)
CACHE = OUT / "zeta_zeros.json"
N_ZEROS = 300


def load_gammas(n: int = N_ZEROS) -> np.ndarray:
    """Ordenadas verdadeiras via mpmath, com cache. Sem fallback silencioso (Z4)."""
    if CACHE.exists():
        cached = json.loads(CACHE.read_text())
        if len(cached) >= n:
            return np.array(cached[:n], dtype=float)
    try:
        from mpmath import zetazero
    except ImportError as exc:                                      # Z4
        raise RuntimeError(
            "mpmath necessario para as ordenadas. `pip install mpmath`. "
            "Nao ha proxy: uma tabela errada foi exactamente o bug de 2026-08-10."
        ) from exc
    g = [float(zetazero(j).imag) for j in range(1, n + 1)]
    CACHE.write_text(json.dumps(g))
    return np.array(g, dtype=float)


def sieve_lambda_psi(n_max: int) -> tuple[np.ndarray, np.ndarray]:
    comp = np.zeros(n_max + 1, dtype=bool)
    comp[:2] = True
    for i in range(2, int(n_max**0.5) + 1):
        if not comp[i]:
            comp[i * i :: i] = True
    lam = np.zeros(n_max + 1)
    for p in np.nonzero(~comp)[0]:
        pk, p = int(p), int(p)
        while pk <= n_max:
            lam[pk] = float(np.log(p))
            if pk > n_max // p:
                break
            pk *= p
    return lam, np.cumsum(lam)


def osc_sum(x: float, gammas: np.ndarray) -> float:
    """2 Re sum_{gamma>0} x^(1/2+i gamma)/(1/2 + i gamma)."""
    d2 = 0.25 + gammas * gammas
    ang = gammas * np.log(x)
    return float(2.0 * np.sqrt(x) * ((np.cos(ang) * 0.5 + np.sin(ang) * gammas) / d2).sum())


def approx_psi(x: float, gammas: np.ndarray) -> float:
    return x - osc_sum(x, gammas) - np.log(2 * np.pi) - 0.5 * np.log(1.0 - x ** (-2))


def main() -> None:
    n_max = 150
    _, psi_c = sieve_lambda_psi(n_max)
    gammas = load_gammas()
    print(f"psi(100) = {psi_c[100]:.4f}   (valor correcto: 94.0453)")
    print(f"#zeros = {len(gammas)}   gamma_max = {gammas[-1]:.1f}\n")

    for x in (15.0, 40.0, 100.0):
        psi = float(psi_c[int(np.floor(x))])
        ap = approx_psi(x, gammas)
        print(f"  x={x:6.1f}  psi={psi:8.3f}  approx={ap:8.3f}  "
              f"residuo={psi-ap:+7.3f}   psi-x={psi-x:+7.3f}")

    xg = np.linspace(10, n_max, 300)
    psi_g = np.array([float(psi_c[int(np.floor(v))]) for v in xg])
    base = float(np.sqrt(np.mean((psi_g - xg) ** 2)))

    print("\n  TESTE DE CONVERGENCIA — o residuo tem de DESCER com mais zeros.")
    print("  (e o unico teste que separa 'formula incompleta' de 'truncagem')\n")
    print(f"    {'#zeros':>7}{'gamma_max':>11}{'rms(psi-approx)':>18}{'melhoria':>11}")
    prev, ok = np.inf, True
    for k in (10, 25, 50, 100, 200, 300):
        if k > len(gammas):
            break
        ap = np.array([approx_psi(v, gammas[:k]) for v in xg])
        r = float(np.sqrt(np.mean((psi_g - ap) ** 2)))
        print(f"    {k:>7}{gammas[k-1]:>11.1f}{r:>18.4f}{base/r:>10.2f}x")
        ok &= r < prev
        prev = r
    print(f"\n    rms(psi - x) sem zeros = {base:.4f}")
    print(f"    monotonamente decrescente: {'SIM — formula validada' if ok else 'NAO'}")

    ap_g = np.array([approx_psi(v, gammas) for v in xg])
    fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    ax[0].plot(xg, psi_g, "k", label=r"$\psi$")
    ax[0].plot(xg, xg, "gray", ls="--", label=r"$x$")
    ax[0].plot(xg, ap_g, "darkred", label=f"explicita, {len(gammas)} zeros")
    ax[0].set_title("Formula explicita truncada")
    ax[1].plot(xg, psi_g - xg, "gray", label=r"$\psi-x$")
    ax[1].plot(xg, psi_g - ap_g, "darkred", label=r"$\psi-$approx")
    ax[1].axhline(0, color="k", lw=0.4)
    ax[1].set_xlabel(r"$x$")
    for a in ax:
        a.legend()
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "explicit_check.png", dpi=140)
    print(f"\n-> {OUT}/explicit_check.png")


if __name__ == "__main__":
    main()
# [2026-09-05 C106] movido para 03.Spectral_Number_Theory/prime_powers/ junto com explicit_formula_check/ (OUT e' relativo ao cwd: correr de dentro desta pasta).
