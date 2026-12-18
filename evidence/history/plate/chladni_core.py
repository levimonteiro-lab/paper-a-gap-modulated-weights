#!/usr/bin/env python3
"""
Núcleo da bancada Chladni (C1081).
  1. membrana quadrada com bordos fixos, Laplaciano de 5 pontos (régua exacta: λ = π²(m² + n²) no quadrado unitário);
  2. placa quadrada com bordos livres (Kirchhoff), Ritz com Legendre ortonormais em ξ, η ∈ [−1, 1]
     (as condições de bordo livre são naturais: não se impõem). λ = ω a² √(ρh/D), com a = lado;
  3. partícula sobre superfície vibrante h(x, t) = A φ(x) cos ωt:
     (a) contacto exacto (conta no fio móvel, 1D, sem atrito) — Lagrangiano L = ½(ẋ² + ż²) − g z, z = h(x, t);
     (b) contacto por penalidade (mola–amortecedor normal + atrito de Coulomb regularizado), 1D e 2D, para o regime com saltos.
"""
import numpy as np
from numpy.polynomial import legendre as L
import scipy.sparse as sp
import scipy.sparse.linalg as sla


# ---------------------------------------------------------------- 1. membrana
def membrana_fd(n, k=6):
    """n pontos interiores por lado, quadrado unitário, Dirichlet. Devolve os k menores autovalores de −Δ."""
    hgrid = 1.0 / (n + 1)
    T = sp.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]) / hgrid ** 2
    I = sp.identity(n)
    A = (sp.kron(T, I) + sp.kron(I, T)).tocsc()
    w = sla.eigsh(A, k=k, sigma=0, which="LM", return_eigenvectors=False)
    return np.sort(w)


# ---------------------------------------------------------------- 2. placa livre (Ritz)
def _leg_tables(N, nq):
    xq, wq = L.leggauss(nq)
    P = np.zeros((N + 1, nq)); P1 = np.zeros_like(P); P2 = np.zeros_like(P)
    for i in range(N + 1):
        c = np.zeros(i + 1); c[i] = np.sqrt((2 * i + 1) / 2.0)
        P[i] = L.legval(xq, c); P1[i] = L.legval(xq, L.legder(c, 1)); P2[i] = L.legval(xq, L.legder(c, 2))
    return xq, wq, P, P1, P2


def placa_livre_ritz(N, nu=0.3, nmodes=12):
    """Ritz com Legendre de grau ≤ N em cada direcção. Devolve λ (com os 3 modos rígidos), coeficientes C[k] (N+1 × N+1)."""
    xq, wq, P, P1, P2 = _leg_tables(N, 2 * N + 4)
    A0 = (P * wq) @ P.T; A1 = (P1 * wq) @ P1.T; A2 = (P2 * wq) @ P2.T; B = (P2 * wq) @ P.T
    K = np.kron(A2, A0) + np.kron(A0, A2) + nu * (np.kron(B, B.T) + np.kron(B.T, B)) + 2 * (1 - nu) * np.kron(A1, A1)
    M = np.kron(A0, A0)
    K = 0.5 * (K + K.T); M = 0.5 * (M + M.T)
    import scipy.linalg as la
    mu, V = la.eigh(K, M)
    lam = 4.0 * np.sqrt(np.clip(mu, 0, None))  # x = (a/2) ξ  ⇒  λ² = ω² a⁴ ρh/D = 16 μ
    C = [V[:, k].reshape(N + 1, N + 1) for k in range(min(nmodes, len(mu)))]
    return lam[:nmodes], C


def modo_em_grelha(C, ng=401):
    """φ, φ_ξ, φ_η numa grelha ng × ng em [−1, 1]², normalizados a max|φ| = 1. Índices [iξ, iη]."""
    N = C.shape[0] - 1; x = np.linspace(-1, 1, ng)
    P = np.zeros((N + 1, ng)); P1 = np.zeros_like(P)
    for i in range(N + 1):
        c = np.zeros(i + 1); c[i] = np.sqrt((2 * i + 1) / 2.0)
        P[i] = L.legval(x, c); P1[i] = L.legval(x, L.legder(c, 1))
    phi = P.T @ C @ P; px = P1.T @ C @ P; py = P.T @ C @ P1
    s = np.abs(phi).max(); return x, phi / s, px / s, py / s


# ---------------------------------------------------------------- 3a. contacto exacto 1D
def conta_rhs(t, x, v, A, k, w, g):
    c, s = np.cos(k * x), np.sin(k * x); cw, sw = np.cos(w * t), np.sin(w * t)
    hx = A * k * c * cw; hxx = -A * k * k * s * cw; htt = -A * w * w * s * cw; hxt = -A * k * w * c * sw
    acc = -hx * (g + htt + 2 * hxt * v + hxx * v * v) / (1 + hx * hx)
    return v, acc


def conta_rk4(x, v, t, dt, A, k, w, g, gam=0.0):
    def f(tt, xx, vv):
        a, b = conta_rhs(tt, xx, vv, A, k, w, g); return a, b - gam * vv
    k1x, k1v = f(t, x, v)
    k2x, k2v = f(t + dt / 2, x + dt / 2 * k1x, v + dt / 2 * k1v)
    k3x, k3v = f(t + dt / 2, x + dt / 2 * k2x, v + dt / 2 * k2v)
    k4x, k4v = f(t + dt, x + dt * k3x, v + dt * k3v)
    return x + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x), v + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)


def contacto_normal_ok(x, v, t, A, k, w, g):
    """força normal ∝ g + z̈ ao longo do contacto (> 0 ⇒ fica em contacto)."""
    _, acc = conta_rhs(t, x, v, A, k, w, g)
    c, s = np.cos(k * x), np.sin(k * x); cw, sw = np.cos(w * t), np.sin(w * t)
    hx = A * k * c * cw; hxx = -A * k * k * s * cw; htt = -A * w * w * s * cw; hxt = -A * k * w * c * sw
    return g + htt + 2 * hxt * v + hxx * v * v + hx * acc


# ---------------------------------------------------------------- 3b. penalidade (1D e 2D)
class Superficie1D:
    def __init__(s, A, k, w): s.A, s.k, s.w = A, k, w
    def campos(s, x, t):
        c, sn = np.cos(s.k * x), np.sin(s.k * x); cw, sw = np.cos(s.w * t), np.sin(s.w * t)
        return s.A * sn * cw, s.A * s.k * c * cw, -s.A * s.w * sn * sw  # h, h_x, h_t


class Superficie2D:
    """h = A φ(ξ, η) cos ωt, φ interpolado bilinearmente numa grelha (modo da placa livre)."""
    def __init__(s, A, w, x, phi, px, py, scale=1.0):
        s.A, s.w, s.x, s.phi, s.px, s.py = A, w, x, phi, px, py; s.n = len(x); s.dx = x[1] - x[0]
    def _interp(s, F, X, Y):
        fx = np.clip((X + 1) / s.dx, 0, s.n - 1.000001); fy = np.clip((Y + 1) / s.dx, 0, s.n - 1.000001)
        i = fx.astype(int); j = fy.astype(int); a = fx - i; b = fy - j
        return (1 - a) * (1 - b) * F[i, j] + a * (1 - b) * F[i + 1, j] + (1 - a) * b * F[i, j + 1] + a * b * F[i + 1, j + 1]
    def campos(s, X, Y, t):
        cw, sw = np.cos(s.w * t), np.sin(s.w * t)
        f = s._interp(s.phi, X, Y); fx = s._interp(s.px, X, Y); fy = s._interp(s.py, X, Y)
        return s.A * f * cw, s.A * fx * cw, s.A * fy * cw, -s.A * s.w * f * sw


def passo_penalidade_1d(st, t, dt, sup, g, Kc, Cc, mu, ct, gam, tilt=None):
    """st = (x, z, vx, vz). Euler semi-implícito. Devolve novo estado e máscara de contacto.
    tilt: inclinação aleatória da normal por grão (rugosidade; sorteada fora, a cada novo contacto)."""
    x, z, vx, vz = st
    h, hx, ht = sup.campos(x, t)
    gap = z - h; on = gap < 0
    hxe = hx if tilt is None else hx + tilt
    nrm = np.sqrt(1 + hxe * hxe); nx, nz = -hxe / nrm, 1 / nrm; tx, tz = 1 / nrm, hxe / nrm
    rvx, rvz = vx, vz - ht
    vn = rvx * nx + rvz * nz; vt = rvx * tx + rvz * tz
    Fn = np.where(on, np.maximum(0.0, -Kc * gap * nz - Cc * vn), 0.0)
    Ft = -np.sign(vt) * np.minimum(mu * Fn, ct * np.abs(vt)); Ft = np.where(on, Ft, 0.0)
    ax = Fn * nx + Ft * tx - gam * vx; az = Fn * nz + Ft * tz - g
    vx = vx + dt * ax; vz = vz + dt * az
    return (x + dt * vx, z + dt * vz, vx, vz), on


def passo_penalidade_2d(st, t, dt, sup, g, Kc, Cc, mu, ct, gam, tilt=None):
    X, Y, Z, VX, VY, VZ = st
    h, hx, hy, ht = sup.campos(X, Y, t)
    if tilt is not None: hx = hx + tilt[0]; hy = hy + tilt[1]
    gap = Z - h; on = gap < 0
    nrm = np.sqrt(1 + hx * hx + hy * hy); nx, ny, nz = -hx / nrm, -hy / nrm, 1 / nrm
    rx, ry, rz = VX, VY, VZ - ht
    vn = rx * nx + ry * ny + rz * nz
    tx, ty, tz = rx - vn * nx, ry - vn * ny, rz - vn * nz; vt = np.sqrt(tx * tx + ty * ty + tz * tz) + 1e-300
    Fn = np.where(on, np.maximum(0.0, -Kc * gap * nz - Cc * vn), 0.0)
    Ft = np.where(on, np.minimum(mu * Fn, ct * vt), 0.0)
    ax = Fn * nx - Ft * tx / vt - gam * VX; ay = Fn * ny - Ft * ty / vt - gam * VY; az = Fn * nz - Ft * tz / vt - g
    VX = VX + dt * ax; VY = VY + dt * ay; VZ = VZ + dt * az
    X = X + dt * VX; Y = Y + dt * VY
    # paredes reflectoras no bordo da placa (a areia real cai; aqui fica)
    for P_, V_ in ((X, VX), (Y, VY)):
        o = P_ > 1; P_[o] = 2 - P_[o]; V_[o] = -np.abs(V_[o])
        o = P_ < -1; P_[o] = -2 - P_[o]; V_[o] = np.abs(V_[o])
    return (X, Y, Z + dt * VZ, VX, VY, VZ), on
