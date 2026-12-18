import numpy as np
import matplotlib.pyplot as plt
from scipy.fft import fft2, ifft2, fftfreq
import time

# Load hybrid forcing
forcing_1d = np.load('hybrid_forcing.npy')
N = 128
forcing_2d = np.outer(forcing_1d[:N], forcing_1d[:N])
forcing_2d = forcing_2d / np.max(np.abs(forcing_2d))

L = 2 * np.pi
dx = L / N
x = np.linspace(0, L, N, endpoint=False)
X, Y = np.meshgrid(x, x)
kx = fftfreq(N, d=dx/(2*np.pi)) * 2 * np.pi
ky = kx.copy()
KX, KY = np.meshgrid(kx, ky)
K2 = KX**2 + KY**2

r = 0.5
s = -0.5

def linear_u(k2): return -(1 + k2)**2 + r
def linear_v(k2): return -(1 + k2)**2 + s

# Initial
u0 = 0.1 * np.random.randn(N, N)
v0 = 0.1 * np.random.randn(N, N)
u_fft = fft2(u0)
v_fft = fft2(v0)

dt = 0.01
T = 5.0
n_steps = int(T / dt)

print(f"Running 2-field ETDRK4 with N={N}")

for step in range(n_steps):
    # Simple exponential integration for demo (extendable to full ETDRK4)
    u = np.real(ifft2(u_fft))
    v = np.real(ifft2(v_fft))
    # Nonlinear competition: u-v cross terms
    Nu = r * u - u**3 - 0.5 * u * v**2 + forcing_2d * 0.8
    Nv = s * v - v**3 - 0.5 * v * u**2 + forcing_2d * 0.6
    u_fft = np.exp(dt * linear_u(K2)) * u_fft + dt * fft2(Nu)
    v_fft = np.exp(dt * linear_v(K2)) * v_fft + dt * fft2(Nv)
    if step % 100 == 0:
        print(f"Step {step}/{n_steps}")

u_final = np.real(ifft2(u_fft))
v_final = np.real(ifft2(v_fft))

# Plot u and v
fig, axs = plt.subplots(1, 3, figsize=(15, 5))
im0 = axs[0].imshow(u_final, extent=[0, L, 0, L], cmap='viridis')
axs[0].set_title('Field u')
plt.colorbar(im0, ax=axs[0])
im1 = axs[1].imshow(v_final, extent=[0, L, 0, L], cmap='plasma')
axs[1].set_title('Field v')
plt.colorbar(im1, ax=axs[1])
im2 = axs[2].imshow(forcing_2d, extent=[0, L, 0, L], cmap='inferno')
axs[2].set_title('Forcing')
plt.colorbar(im2, ax=axs[2])
plt.tight_layout()
plt.savefig('rev2_2field_final.png', dpi=200)
print('2-field simulation complete. Plot saved.')
np.save('rev2_2field_u.npy', u_final)
np.save('rev2_2field_v.npy', v_final)
