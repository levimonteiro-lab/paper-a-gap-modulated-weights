"""
Prime-Modulated Cascade Phase Transition Simulator v4
======================================================
- Supports both single-run and ensemble mode
- Calculates response metrics for the cascade model
- Includes Coefficient of Variation (CV) from ensemble
- Clean, modular, and well-documented code

Author: Levi Monteiro de Carvalho
Date: June 2026
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import laplace
from typing import Dict, List
from dataclasses import dataclass, field

# ============================================================
# CONFIGURATION
# ============================================================
@dataclass
class CascadeConfig:
    N: int = 200
    L: float = 100.0
    dx: float = field(init=False)
    dt: float = 0.05
    T_final: float = 500.0
    steps: int = field(init=False)

    # Primary field
    r: float = 0.90
    D: float = 0.80
    mu: float = 1.0

    # Auxiliary field ψ
    D_psi: float = 0.35
    gamma: float = 0.10
    beta: float = 0.65
    eta: float = 0.35
    lambda_psi: float = 0.85
    k0: float = -0.5

    # Perturbation
    t_pert: float = 180.0
    pert_strength: float = 1.30
    pert_sigma: float = 5.5

    # Prime forcing
    primes: np.ndarray = field(default_factory=lambda: np.array([2, 3, 5, 7, 11, 13, 17, 19, 23, 29]))

    def __post_init__(self):
        self.dx = self.L / self.N
        self.steps = int(self.T_final / self.dt)


# ============================================================
# SIMULATOR CLASS
# ============================================================
class CascadeSimulator:
    def __init__(self, config: CascadeConfig, use_adaptive_psi: bool = True):
        self.cfg = config
        self.use_adaptive_psi = use_adaptive_psi
        self.reset()

    def reset(self):
        cfg = self.cfg
        self.phi = np.random.randn(cfg.N, cfg.N) * 0.08 + 0.15
        self.psi = np.zeros((cfg.N, cfg.N))
        self.forcing = self._generate_prime_forcing()
        self.current_time = 0.0

    def _generate_prime_forcing(self) -> np.ndarray:
        cfg = self.cfg
        forcing = np.zeros((cfg.N, cfg.N))
        primes = cfg.primes[:6]

        for i, p in enumerate(primes):
            gap = primes[i] - primes[i-1] if i > 0 else 2.0
            amp = np.exp(-0.45 * gap / 8.0)
            forcing += amp * np.sin(2 * np.pi * p * self.X / cfg.L) * \
                       np.cos(2 * np.pi * p * self.Y / cfg.L)
        return forcing

    @property
    def X(self):
        return np.linspace(0, self.cfg.L, self.cfg.N)[:, None]

    @property
    def Y(self):
        return np.linspace(0, self.cfg.L, self.cfg.N)[None, :]

    def compute_laplacian(self, field):
        return laplace(field) / self.cfg.dx**2

    def compute_resonance(self, phi):
        gx, gy = np.gradient(phi, self.cfg.dx)
        return np.sqrt(gx**2 + gy**2) + 0.05 * np.abs(phi)

    def step(self):
        cfg = self.cfg

        if self.use_adaptive_psi:
            R = self.compute_resonance(self.phi)
            E = 0.5 * self.phi**2 + 0.25 * self.phi**4

            lap_psi = self.compute_laplacian(self.psi)
            dpsi = cfg.D_psi * lap_psi - cfg.gamma * self.psi + cfg.beta * R - cfg.eta * E
            self.psi += cfg.dt * dpsi
            self.psi = np.clip(self.psi, -2.5, 2.5)

            k_local = cfg.k0 + cfg.lambda_psi * self.psi
            L_eff = self.forcing * (1 + k_local * 0.25)
        else:
            L_eff = self.forcing * (1 + cfg.k0 * 0.25)

        lap_phi = self.compute_laplacian(self.phi)
        dphi = cfg.r * self.phi - cfg.mu * self.phi**3 + cfg.D * lap_phi + L_eff

        # External perturbation
        if abs(self.current_time - cfg.t_pert) < cfg.dt / 2:
            dist2 = (self.X - cfg.L/2)**2 + (self.Y - cfg.L/2)**2
            pert = cfg.pert_strength * np.exp(-dist2 / (2 * cfg.pert_sigma**2))
            dphi += pert

        self.phi += cfg.dt * dphi
        self.current_time += cfg.dt

    def run(self, record_metrics: bool = True):
        cfg = self.cfg
        metrics = {'interface': [], 'energy': [], 'resonance': [], 'radius': []}

        for t in range(cfg.steps):
            self.step()

            if record_metrics:
                gx, gy = np.gradient(self.phi, cfg.dx)
                metrics['interface'].append(np.sum(np.sqrt(gx**2 + gy**2)))
                metrics['energy'].append(np.mean(0.5 * self.phi**2 + 0.25 * self.phi**4))
                metrics['resonance'].append(np.mean(self.compute_resonance(self.phi)))

                dist = np.sqrt((self.X - cfg.L/2)**2 + (self.Y - cfg.L/2)**2)
                mask = np.abs(self.phi) > 0.4
                radius = np.max(dist[mask]) if np.any(mask) else 0.0
                metrics['radius'].append(radius)

        return metrics if record_metrics else None


# ============================================================
# METRICS CALCULATION
# ============================================================
def calculate_metrics(metrics: Dict[str, List[float]], t_pert: float, dt: float):
    t_pert_step = int(t_pert / dt)
    interface = np.array(metrics['interface'])
    post = interface[t_pert_step:]

    if len(post) == 0:
        return {}

    peak_idx = np.argmax(post)
    time_to_peak = peak_idx * dt
    relaxation_time = np.nan
    for i in range(peak_idx, len(post)):
        if post[i] <= post[peak_idx] * 0.25:
            relaxation_time = (i - peak_idx) * dt
            break

    return {
        'time_to_peak': time_to_peak,
        'relaxation_time': relaxation_time,
        'propagation_speed': np.mean(np.diff(metrics['radius']) / dt),
    }


# ============================================================
# MAIN EXECUTION
# ============================================================
if __name__ == "__main__":
    config = CascadeConfig()
    n_ensemble = 12  # Number of realizations for CV calculation

    results = {'adaptive': [], 'fixed': []}

    print("Running ensemble simulations...\n")

    for i in range(n_ensemble):
        print(f"Run {i+1}/{n_ensemble}...", end=" ")

        # Adaptive
        sim_ad = CascadeSimulator(config, use_adaptive_psi=True)
        m_ad = sim_ad.run()
        results['adaptive'].append(calculate_metrics(m_ad, config.t_pert, config.dt))

        # Fixed
        sim_fx = CascadeSimulator(config, use_adaptive_psi=False)
        m_fx = sim_fx.run()
        results['fixed'].append(calculate_metrics(m_fx, config.t_pert, config.dt))

        print("done")

    # Compute averages
    def avg(key):
        return {
            'adaptive': np.nanmean([r[key] for r in results['adaptive']]),
            'fixed': np.nanmean([r[key] for r in results['fixed']])
        }

    avg_results = {
        'time_to_peak': avg('time_to_peak'),
        'relaxation_time': avg('relaxation_time'),
        'propagation_speed': avg('propagation_speed'),
    }

    # Coefficient of Variation (CV)
    cv_time_to_peak = {
        'adaptive': np.nanstd([r['time_to_peak'] for r in results['adaptive']]) /
                    np.nanmean([r['time_to_peak'] for r in results['adaptive']]),
        'fixed': np.nanstd([r['time_to_peak'] for r in results['fixed']]) /
                 np.nanmean([r['time_to_peak'] for r in results['fixed']])
    }

    print("\n" + "="*80)
    print("FINAL RESULTS (Ensemble Average)")
    print("="*80)
    print(f"{'Metric':<45} {'With ψ (Adaptive)':<20} {'Without ψ (Fixed)':<20}")
    print("-"*80)
    print(f"{'Time to Peak of Cascade':<45} {avg_results['time_to_peak']['adaptive']:<20.2f} {avg_results['time_to_peak']['fixed']:<20.2f}")
    print(f"{'Relaxation Time after Peak':<45} {avg_results['relaxation_time']['adaptive']:<20.2f} {avg_results['relaxation_time']['fixed']:<20.2f}")
    print(f"{'Propagation Speed':<45} {avg_results['propagation_speed']['adaptive']:<20.4f} {avg_results['propagation_speed']['fixed']:<20.4f}")
    print(f"{'Coefficient of Variation (Time to Peak)':<45} {cv_time_to_peak['adaptive']:<20.4f} {cv_time_to_peak['fixed']:<20.4f}")
    print("="*80)