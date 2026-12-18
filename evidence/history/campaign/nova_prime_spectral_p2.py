"""
CAMPAIGN-2D planta P2 — NovaPrimeSpectral ETDRK4 (live, fixed).

Provenance: Original DRAFT/para verificar/NovaPrimeSpectral_v7.py
Fixes (required before EXP-2D-0):
  1. fftfreq(N, d=1/N) so |K| reaches ~N/sqrt(2), not 0.707
  2. dealias mask in wave-number units (|kx| < N/3)
  3. forcing replaced by C1 w_n(k) on band-mapped ln p, equal-σ modes
  4. support + shuffle non-invariance helpers for EXP-2D-0

Does NOT alter Paper A claims. P2 is replica plant only after EXP-2D-0 green.
"""
from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.ndimage import gaussian_filter

from common_weights import (
    K_DESIGN,
    W_FLOOR,
    S1_ref_gap,
    arm_weights,
    first_primes,
    preceding_gaps,
)


class NovaPrimeSpectralP2:
    """ETDRK4 φ/ψ plant with campaign forcing."""

    def __init__(
        self,
        N: int = 128,
        mu: float = 1.25,
        alpha: float = 3.2,  # retained for provenance; unused by new force
        beta: float = 1.55,
        gamma: float = 0.35,
        lambda_prime: float = 0.22,
        dt: float = 0.04,
        D: float = 0.6,
        Gamma: float = 0.38,
        GammaLandau: float = 0.85,
        AlphaPsi: float = 1.8,
        M_primes: int = 45,
        seed: Optional[int] = None,
        arm: str = "gap",
        k_design: float = K_DESIGN,
        w_floor: float = W_FLOOR,
        band_lo_frac: float = 0.15,
        band_hi_frac: float = 0.55,
        sigma_frac: float = 0.02,
        force_smooth: float = 0.75,
    ):
        self.rng = np.random.default_rng(seed)
        self.N = int(N)
        self.mu = mu
        self.alpha = alpha
        self.beta = beta
        self.gamma = gamma
        self.lambda_prime = lambda_prime
        self.dt = dt
        self.D = D
        self.Gamma = Gamma
        self.GammaLandau = GammaLandau
        self.AlphaPsi = AlphaPsi
        self.M_primes = M_primes
        self.arm = arm
        self.k_design = k_design
        self.w_floor = w_floor
        self.band_lo_frac = band_lo_frac
        self.band_hi_frac = band_hi_frac
        self.sigma_frac = sigma_frac
        self.force_smooth = force_smooth
        self.seed = seed

        self.phi = self.rng.standard_normal((N, N)) * 0.05
        self.psi = np.zeros((N, N))

        self._saturation = 0.0
        self._resonance = 0.0
        self._dilution = 0.0
        self._spectral_energy = 0.0
        self._high_k_energy_ratio = 0.0

        self.history = {
            "phi_mean": [],
            "psi_mean": [],
            "resonance": [],
            "spectral_energy": [],
            "high_k_energy_ratio": [],
            "steps": [],
        }

        self.primes = first_primes(M_primes)
        self.S1_ref = S1_ref_gap(self.primes, k=k_design, floor=w_floor)

        # FIX 1: physical wave-number grid (was fftfreq(N) → |K|≤0.707)
        kx = np.fft.fftfreq(N, d=1.0 / N)
        ky = np.fft.fftfreq(N, d=1.0 / N)
        self.KX, self.KY = np.meshgrid(kx, ky, indexing="xy")
        self.K = np.sqrt(self.KX ** 2 + self.KY ** 2 + 1e-12)
        self.K_max = float(np.max(self.K))

        # FIX 2: dealias in wave-number units (2/3 rule)
        self.dealias = (np.abs(self.KX) < N / 3.0) & (np.abs(self.KY) < N / 3.0)
        self.k_high_cut = 0.5 * self.K_max

        self.band_lo = band_lo_frac * self.K_max
        self.band_hi = band_hi_frac * self.K_max
        # prereg: if band_hi exceeds safe dealias diagonal, drop to 0.45
        K_dealias_max = float(np.max(self.K[self.dealias])) if np.any(self.dealias) else self.K_max
        if self.band_hi > K_dealias_max:
            self.band_hi = 0.45 * self.K_max
            self.band_hi_frac_effective = 0.45
        else:
            self.band_hi_frac_effective = band_hi_frac

        self.sigma0 = sigma_frac * self.K_max

        self.w, self.gaps_used, self.weight_meta = arm_weights(
            arm, self.primes, self.S1_ref, seed=seed or 0,
            k=k_design, floor=w_floor, rng=self.rng,
        )
        self.a = self.w / np.sqrt(self.primes)
        self.k_targets = self._map_frequencies(arm=arm, seed=seed or 0)

        self.prime_force_base, self.force_info = self._build_forcing(
            self.k_targets, self.a
        )
        self._precompute_etdrk4()

    def _map_frequencies(self, arm: str, seed: int) -> np.ndarray:
        """Affine map of ln p onto [band_lo, band_hi]; random-band scrambles k_n."""
        lnp = np.log(self.primes)
        lo, hi = self.band_lo, self.band_hi
        if arm == "random-band":
            rng = np.random.default_rng(seed + 91_001)
            return rng.uniform(lo, hi, size=len(self.primes))
        span = float(lnp.max() - lnp.min())
        if span <= 0:
            return np.full(len(self.primes), 0.5 * (lo + hi))
        u = (lnp - lnp.min()) / span
        return lo + u * (hi - lo)

    def _build_forcing(
        self, k_targets: np.ndarray, a: np.ndarray
    ) -> tuple[np.ndarray, dict]:
        """Equal-σ annular Gaussians on the K-grid (campaign force, not legacy)."""
        forcing = np.zeros((self.N, self.N), dtype=float)
        sigma = self.sigma0
        hit = np.zeros((self.N, self.N), dtype=bool)
        for kn, amp in zip(k_targets, a):
            mask = np.abs(self.K - kn) < 4.0 * sigma
            hit |= mask
            forcing[mask] += float(amp) * np.exp(
                -((self.K[mask] - kn) ** 2) / (2.0 * sigma ** 2)
            )
        if self.force_smooth and self.force_smooth > 0:
            forcing = gaussian_filter(forcing, sigma=self.force_smooth)
        info = {
            "n_cells_hit": int(np.count_nonzero(hit)),
            "norm_F": float(np.linalg.norm(forcing)),
            "band_lo": float(self.band_lo),
            "band_hi": float(self.band_hi),
            "K_max": float(self.K_max),
            "K_min": float(np.min(self.K)),
            "sigma0": float(sigma),
            "sum_a2": float(np.sum(a ** 2)),
            "max_abs_a": float(np.max(np.abs(a))),
            "k_targets_min": float(np.min(k_targets)),
            "k_targets_max": float(np.max(k_targets)),
            "band_hi_frac_effective": float(self.band_hi_frac_effective),
        }
        return forcing, info

    # ---- EXP-2D-0 helpers (no dynamics) ----
    @staticmethod
    def build_force_static(
        N: int = 128,
        M_primes: int = 45,
        arm: str = "gap",
        seed: int = 0,
        k_design: float = K_DESIGN,
        w_floor: float = W_FLOOR,
        band_lo_frac: float = 0.15,
        band_hi_frac: float = 0.55,
        sigma_frac: float = 0.02,
        force_smooth: float = 0.75,
    ) -> tuple[np.ndarray, dict]:
        """Build F without integrating; used by EXP-2D-0."""
        plant = NovaPrimeSpectralP2(
            N=N, M_primes=M_primes, seed=seed, arm=arm,
            k_design=k_design, w_floor=w_floor,
            band_lo_frac=band_lo_frac, band_hi_frac=band_hi_frac,
            sigma_frac=sigma_frac, force_smooth=force_smooth,
        )
        return plant.prime_force_base.copy(), {
            **plant.force_info,
            **plant.weight_meta,
            "arm": arm,
            "seed": seed,
            "S1_ref": plant.S1_ref,
            "primes_hash": __import__("common_weights").primes_hash(plant.primes),
            "M_primes": M_primes,
            "N": N,
        }

    def _precompute_etdrk4(self):
        L_phi = -self.D * self.K ** 2
        L_psi = -0.5 * self.K ** 2 - 0.65
        h = self.dt
        self.exp_diff_phi = np.exp(L_phi * h)
        self.exp_diff_psi = np.exp(L_psi * h)
        self.phi1_phi = self._phi1(L_phi * h)
        self.phi2_phi = self._phi2(L_phi * h)
        self.phi3_phi = self._phi3(L_phi * h)
        self.phi1_psi = self._phi1(L_psi * h)
        self.phi2_psi = self._phi2(L_psi * h)
        self.phi3_psi = self._phi3(L_psi * h)

    def _phi1(self, z):
        return np.where(np.abs(z) < 1e-8, 1 + z / 2, (np.exp(z) - 1) / z)

    def _phi2(self, z):
        return np.where(np.abs(z) < 1e-8, 0.5 + z / 6, (np.exp(z) - 1 - z) / z ** 2)

    def _phi3(self, z):
        return np.where(
            np.abs(z) < 1e-8,
            1 / 6 + z / 24,
            (np.exp(z) - 1 - z - 0.5 * z ** 2) / z ** 3,
        )

    def _apply_dealias(self, field_hat):
        field_hat = field_hat.copy()
        field_hat[~self.dealias] = 0
        return field_hat

    def _modulate_forcing(self, psi):
        g = 1.0 / (1.0 + self.mu * np.abs(psi) + 1e-8)
        return self.prime_force_base * g

    def _nonlinear_terms(self, phi, psi):
        modulated_force = self._modulate_forcing(psi)
        force_hat = self._apply_dealias(np.fft.fft2(modulated_force))

        phi_mag = np.abs(phi)
        gamma_L = (
            self.GammaLandau
            * (phi_mag / (1 + phi_mag))
            * (1 + self.AlphaPsi * np.abs(psi))
        )
        landau_hat = self._apply_dealias(np.fft.fft2(-gamma_L * phi))
        nonlinear_hat = self._apply_dealias(np.fft.fft2(-self.Gamma * phi ** 3))
        psi_rhs = self._apply_dealias(
            np.fft.fft2(0.45 * phi_mag * (1 - np.abs(psi)))
        )
        return nonlinear_hat + self.lambda_prime * force_hat + landau_hat, psi_rhs

    def step(self):
        h = self.dt
        phi_hat0 = np.fft.fft2(self.phi)
        psi_hat0 = np.fft.fft2(self.psi)

        f_phi_A, f_psi_A = self._nonlinear_terms(self.phi, self.psi)

        E_half_phi = np.sqrt(self.exp_diff_phi)
        E_half_psi = np.sqrt(self.exp_diff_psi)
        phi_hat_B = E_half_phi * phi_hat0 + (h / 2) * self.phi1_phi * f_phi_A
        psi_hat_B = E_half_psi * psi_hat0 + (h / 2) * self.phi1_psi * f_psi_A
        phi_B = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_B)))
        psi_B = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_B)))
        f_phi_B, f_psi_B = self._nonlinear_terms(phi_B, psi_B)

        phi_hat_C = E_half_phi * phi_hat0 + (h / 2) * self.phi1_phi * f_phi_B
        psi_hat_C = E_half_psi * psi_hat0 + (h / 2) * self.phi1_psi * f_psi_B
        phi_C = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_C)))
        psi_C = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_C)))
        f_phi_C, f_psi_C = self._nonlinear_terms(phi_C, psi_C)

        phi_hat_D = self.exp_diff_phi * phi_hat0 + h * self.phi1_phi * f_phi_C
        psi_hat_D = self.exp_diff_psi * psi_hat0 + h * self.phi1_psi * f_psi_C
        phi_D = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_D)))
        psi_D = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_D)))
        f_phi_D, f_psi_D = self._nonlinear_terms(phi_D, psi_D)

        phi_hat_new = self.exp_diff_phi * phi_hat0 + h * (
            f_phi_A * (self.phi1_phi - 3 * self.phi2_phi + 4 * self.phi3_phi)
            + 2 * (f_phi_B + f_phi_C) * (2 * self.phi2_phi - 4 * self.phi3_phi)
            + f_phi_D * (-self.phi2_phi + 4 * self.phi3_phi)
        )
        psi_hat_new = self.exp_diff_psi * psi_hat0 + h * (
            f_psi_A * (self.phi1_psi - 3 * self.phi2_psi + 4 * self.phi3_psi)
            + 2 * (f_psi_B + f_psi_C) * (2 * self.phi2_psi - 4 * self.phi3_psi)
            + f_psi_D * (-self.phi2_psi + 4 * self.phi3_psi)
        )

        self.phi = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_new)))
        self.psi = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_new)))
        self.psi = 0.5 * (1 + np.tanh(self.psi))

        phi_hat = np.fft.fft2(self.phi)
        phi_hat[0, 0] = 0
        self.phi = np.real(np.fft.ifft2(phi_hat))

        self._update_internal_signals()
        self.history["phi_mean"].append(float(np.mean(np.abs(self.phi))))
        self.history["psi_mean"].append(float(np.mean(self.psi)))
        self.history["resonance"].append(self._resonance)
        self.history["spectral_energy"].append(self._spectral_energy)
        self.history["high_k_energy_ratio"].append(self._high_k_energy_ratio)
        self.history["steps"].append(len(self.history["phi_mean"]))

    def _update_internal_signals(self):
        self._saturation = float(np.mean(self.psi))
        self._resonance = float(np.mean(np.abs(self.phi) * self.psi))
        self._dilution = float(np.var(self.psi))
        phi_hat = np.fft.fft2(self.phi)
        power = np.abs(phi_hat) ** 2
        total = np.sum(power)
        high_k = np.sum(power[self.K > self.k_high_cut])
        self._spectral_energy = float(total)
        self._high_k_energy_ratio = float(high_k / (total + 1e-12))

    def run(self, steps: int = 4000, verbose: bool = False):
        for i in range(steps):
            self.step()
            if verbose and i % 400 == 0:
                print(
                    f"Step {i:4d} | φ: {np.mean(np.abs(self.phi)):.4f} | "
                    f"ψ: {np.mean(self.psi):.4f} | Res: {self._resonance:.4f}"
                )

    def phi_late(self, frac: float = 0.20) -> float:
        arr = np.asarray(self.history["phi_mean"], dtype=float)
        if arr.size == 0:
            return float("nan")
        n = max(1, int(round(frac * arr.size)))
        return float(np.mean(arr[-n:]))

    def max_abs_phi(self) -> float:
        return float(np.max(np.abs(self.phi)))
