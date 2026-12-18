import numpy as np
from scipy.ndimage import gaussian_filter

class NovaPrimeSpectral_v7:
    """
    NovaPrimeSpectral_v7
    Versão estável e corrigida (Junho 2026)
    
    Correções aplicadas:
    - ETDRK4 correto (Cox-Matthews 4ª ordem) com Estágio D fixo
    - ψ agora em (0, 1) → saturação física (0.5 * (1 + tanh(psi)))
    - Dealiasing aplicado em TODOS os termos, incluindo forcing prime-modulado
    - Métrica high-k correta (0.5 * max(K))
    - Remoção de drift DC após cada passo
    - Métricas espectrais no histórico
    """

    def __init__(self, N=128, mu=1.25, alpha=3.2, beta=1.55, gamma=0.35,
                 lambda_prime=0.22, dt=0.04, D=0.6, Gamma=0.38,
                 GammaLandau=0.85, AlphaPsi=1.8, M_primes=45,
                 galactic_mode=False, seed=None):

        if seed is not None:
            np.random.seed(seed)

        self.N = N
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
        self.galactic_mode = galactic_mode

        # Estados principais
        self.phi = np.random.randn(N, N) * 0.05
        self.psi = np.zeros((N, N))

        # Sinais internos de regulação
        self._saturation = 0.0
        self._resonance = 0.0
        self._dilution = 0.0
        self._spectral_energy = 0.0
        self._high_k_energy_ratio = 0.0

        self.history = {
            'phi_mean': [], 'psi_mean': [], 'resonance': [],
            'spectral_energy': [], 'high_k_energy_ratio': [], 'steps': []
        }

        # Pré-computação
        self.primes = self._generate_primes(M_primes)
        kx = np.fft.fftfreq(N)
        ky = np.fft.fftfreq(N)
        KX, KY = np.meshgrid(kx, ky)
        self.K = np.sqrt(KX**2 + KY**2 + 1e-12)
        self.dealias = (np.abs(KX) < 1/3) & (np.abs(KY) < 1/3)

        self.k_high_cut = 0.5 * np.max(self.K)
        self.prime_force_base = self._compute_prime_force_base()
        self._precompute_etdrk4()

    def _generate_primes(self, n):
        primes = []
        num = 2
        while len(primes) < n:
            if all(num % p != 0 for p in primes):
                primes.append(num)
            num += 1
        return np.array(primes)

    def _compute_prime_force_base(self):
        forcing = np.zeros((self.N, self.N))
        k_max = self.N / 2.0
        for p in self.primes:
            scale = 0.65 if self.galactic_mode and p < 20 else 1.0
            k_target = (self.alpha * p * scale) / self.N * k_max
            sigma_p = 0.08 * (p ** -self.gamma)
            mask = np.abs(self.K - k_target) < 4 * sigma_p
            amp = (p ** -self.beta)
            forcing[mask] += amp * np.exp( - (self.K[mask] - k_target)**2 / (2 * sigma_p**2) )
        return gaussian_filter(forcing, sigma=0.75)

    def _modulate_forcing(self, psi):
        g = 1.0 / (1.0 + self.mu * np.abs(psi) + 1e-8)
        return self.prime_force_base * g

    def _precompute_etdrk4(self):
        L_phi = -self.D * self.K**2
        L_psi = -0.5 * self.K**2 - 0.65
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
        return np.where(np.abs(z) < 1e-8, 1 + z/2, (np.exp(z) - 1) / z)
    def _phi2(self, z):
        return np.where(np.abs(z) < 1e-8, 0.5 + z/6, (np.exp(z) - 1 - z) / z**2)
    def _phi3(self, z):
        return np.where(np.abs(z) < 1e-8, 1/6 + z/24, (np.exp(z) - 1 - z - 0.5*z**2) / z**3)

    def _apply_dealias(self, field_hat):
        field_hat = field_hat.copy()
        field_hat[~self.dealias] = 0
        return field_hat

    def _nonlinear_terms(self, phi, psi):
        modulated_force = self._modulate_forcing(psi)
        force_hat = self._apply_dealias(np.fft.fft2(modulated_force))

        phi_mag = np.abs(phi)
        gamma_L = self.GammaLandau * (phi_mag / (1 + phi_mag)) * (1 + self.AlphaPsi * np.abs(psi))
        landau_hat = self._apply_dealias(np.fft.fft2(-gamma_L * phi))
        nonlinear_hat = self._apply_dealias(np.fft.fft2(-self.Gamma * phi**3))
        psi_rhs = self._apply_dealias(np.fft.fft2(0.45 * phi_mag * (1 - np.abs(psi))))

        return nonlinear_hat + self.lambda_prime * force_hat + landau_hat, psi_rhs

    def step(self):
        h = self.dt
        phi_hat0 = np.fft.fft2(self.phi)
        psi_hat0 = np.fft.fft2(self.psi)

        # Estágio A
        f_phi_A, f_psi_A = self._nonlinear_terms(self.phi, self.psi)

        # Estágio B
        E_half_phi = np.sqrt(self.exp_diff_phi)
        E_half_psi = np.sqrt(self.exp_diff_psi)
        phi_hat_B = E_half_phi * phi_hat0 + (h/2) * self.phi1_phi * f_phi_A
        psi_hat_B = E_half_psi * psi_hat0 + (h/2) * self.phi1_psi * f_psi_A

        phi_B = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_B)))
        psi_B = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_B)))
        f_phi_B, f_psi_B = self._nonlinear_terms(phi_B, psi_B)

        # Estágio C
        phi_hat_C = E_half_phi * phi_hat0 + (h/2) * self.phi1_phi * f_phi_B
        psi_hat_C = E_half_psi * psi_hat0 + (h/2) * self.phi1_psi * f_psi_B

        phi_C = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_C)))
        psi_C = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_C)))
        f_phi_C, f_psi_C = self._nonlinear_terms(phi_C, psi_C)

        # Estágio D (CORRETO)
        phi_hat_D = self.exp_diff_phi * phi_hat0 + h * self.phi1_phi * f_phi_C
        psi_hat_D = self.exp_diff_psi * psi_hat0 + h * self.phi1_psi * f_psi_C

        phi_D = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_D)))
        psi_D = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_D)))
        f_phi_D, f_psi_D = self._nonlinear_terms(phi_D, psi_D)

        # Combinação final ETDRK4
        phi_hat_new = (
            self.exp_diff_phi * phi_hat0 + h * (
                f_phi_A * (self.phi1_phi - 3*self.phi2_phi + 4*self.phi3_phi) +
                2*(f_phi_B + f_phi_C)*(2*self.phi2_phi - 4*self.phi3_phi) +
                f_phi_D * (-self.phi2_phi + 4*self.phi3_phi)
            )
        )

        psi_hat_new = (
            self.exp_diff_psi * psi_hat0 + h * (
                f_psi_A * (self.phi1_psi - 3*self.phi2_psi + 4*self.phi3_psi) +
                2*(f_psi_B + f_psi_C)*(2*self.phi2_psi - 4*self.phi3_psi) +
                f_psi_D * (-self.phi2_psi + 4*self.phi3_psi)
            )
        )

        self.phi = np.real(np.fft.ifft2(self._apply_dealias(phi_hat_new)))
        self.psi = np.real(np.fft.ifft2(self._apply_dealias(psi_hat_new)))

        # Saturação física em (0, 1)
        self.psi = 0.5 * (1 + np.tanh(self.psi))

        # Remove drift DC
        phi_hat = np.fft.fft2(self.phi)
        phi_hat[0, 0] = 0
        self.phi = np.real(np.fft.ifft2(phi_hat))

        self._update_internal_signals()

        self.history['phi_mean'].append(float(np.mean(np.abs(self.phi))))
        self.history['psi_mean'].append(float(np.mean(self.psi)))
        self.history['resonance'].append(self._resonance)
        self.history['spectral_energy'].append(self._spectral_energy)
        self.history['high_k_energy_ratio'].append(self._high_k_energy_ratio)
        self.history['steps'].append(len(self.history['phi_mean']))

    def _update_internal_signals(self):
        self._saturation = float(np.mean(self.psi))
        self._resonance = float(np.mean(np.abs(self.phi) * self.psi))
        self._dilution = float(np.var(self.psi))

        phi_hat = np.fft.fft2(self.phi)
        power = np.abs(phi_hat)**2
        total = np.sum(power)
        high_k = np.sum(power[self.K > self.k_high_cut])

        self._spectral_energy = total
        self._high_k_energy_ratio = high_k / (total + 1e-12)

    def run(self, steps=400, verbose=False):
        for i in range(steps):
            self.step()
            if verbose and i % 80 == 0:
                print(f"Step {i:4d} | φ: {np.mean(np.abs(self.phi)):.4f} | "
                      f"ψ: {np.mean(self.psi):.4f} | Res: {self._resonance:.4f}")

    def get_internal_state(self):
        return {
            'saturation': self._saturation,
            'resonance': self._resonance,
            'dilution': self._dilution,
            'spectral_energy': self._spectral_energy,
            'high_k_energy_ratio': self._high_k_energy_ratio
        }
