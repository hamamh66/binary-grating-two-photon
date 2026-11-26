"""Rigorous scattering of photons by a lamellar dielectric grating (Fourier modal method).

Lengths are in units of the vacuum wavelength at which the call is made. One centred ridge of width w per
period d and depth h, index n, on a semi-infinite substrate of the same index, photons incident from vacuum.
TE: electric field parallel to the ridges. TM: magnetic field parallel to the ridges (inverse factorization).
"""
import numpy as np
from scipy.linalg import eigh

K = 2*np.pi
N_MAT = 1.4536          # fused silica at 785 nm, as in Feng et al., Appl. Opt. 47, 6638 (2008)
PORTS = (-1, 0, 1)


def fourier_matrix(d, w, M, n, inverse=False):
    """Toeplitz matrix of the Fourier coefficients of eps(x), or of 1/eps(x), orders -M..M."""
    a, b = (1/n**2, 1.0) if inverse else (n**2, 1.0)
    p = np.arange(-2*M, 2*M+1)
    c = (w/d)*np.sinc(p*w/d)*(a-b)+0j
    c[2*M] += b
    i = np.arange(2*M+1)
    return c[(i[:, None]-i[None, :])+2*M]


def default_orders(d):
    return int(np.ceil(6*d))+14


def scatter(d, w, h, pol, inputs=PORTS, M=None, n=N_MAT, q=0.0):
    """Flux-normalised amplitudes for photons arriving from vacuum along the orders `inputs`.

    q is the Bloch offset of the transverse wavevector (units of k): order m has kx = q + m/d.
    Returns T[m, j] (into substrate order m) and R[m, j] (into vacuum order m) for all orders -M..M;
    rows of evanescent orders are zero.
    """
    if M is None:
        M = default_orders(d)
    m = np.arange(-M, M+1); kx = q+m/d; N = 2*M+1; I = np.eye(N); Kx = np.diag(kx)
    kz1 = np.sqrt((1-kx**2).astype(complex)); kz3 = np.sqrt((n**2-kx**2).astype(complex))
    E = fourier_matrix(d, w, M, n)
    if pol == "TE":
        ev, W = eigh(Kx@Kx-E); Q = np.sqrt(ev.astype(complex)); V = W*Q; Y1, Y3 = kz1, kz3
    else:
        Ai = fourier_matrix(d, w, M, n, inverse=True); B = Kx@np.linalg.solve(E, Kx)-I
        ev, W = eigh(0.5*(B+B.conj().T), Ai); Q = np.sqrt(ev.astype(complex)); V = Ai@W*Q; Y1, Y3 = kz1, kz3/n**2
    X = np.exp(-K*Q*h)
    A = np.block([[-I, W, W*X, 0*I], [1j*np.diag(Y1), -V, V*X, 0*I],
                  [0*I, W*X, W, -I], [0*I, -V*X, V, -1j*np.diag(Y3)]])
    rhs = np.zeros((4*N, len(inputs)), complex)
    for c_, j in enumerate(inputs):
        rhs[M+j, c_] = 1; rhs[N+M+j, c_] = 1j*Y1[M+j]
    sol = np.linalg.solve(A, rhs); fin = np.array([Y1[M+j].real for j in inputs])
    T = sol[3*N:]*np.sqrt(Y3.real[:, None]/fin[None, :]); R = sol[:N]*np.sqrt(kz1.real[:, None]/fin[None, :])
    return {"T": T, "R": R, "M": M, "m": m, "kx": kx}


def block(S, key="T", ports=PORTS):
    return S[key][[S["M"]+i for i in ports]]


# ---------- two-photon statistics, configuration A (one photon per input direction, same polarization)
IDEAL = {(i, j): (2/9 if i == j else 1/9) for i in range(3) for j in range(i, 3)}
PAIRS = ((0, 2), (0, 1), (1, 2))


def two_photon(T, a, b, indistinguishable=True):
    P = {}
    for i in range(3):
        for j in range(i, 3):
            if i == j:
                P[(i, j)] = (2 if indistinguishable else 1)*abs(T[i, a]*T[i, b])**2
            elif indistinguishable:
                P[(i, j)] = abs(T[i, a]*T[j, b]+T[j, a]*T[i, b])**2
            else:
                P[(i, j)] = abs(T[i, a]*T[j, b])**2+abs(T[j, a]*T[i, b])**2
    return P


def fresnel_exit(d, pol, m, n=N_MAT):
    """Single-pass power transmission of substrate order m through an uncoated plane exit face."""
    if m == 0:
        return 1-((n-1)/(n+1))**2
    si = abs(m)/(n*d); ci = np.sqrt(1-si**2); co = np.sqrt(1-(abs(m)/d)**2)
    r = (n*ci-co)/(n*ci+co) if pol == "TE" else (ci-n*co)/(ci+n*co)
    return 1-r**2


def tv_stats(T, pol=None, d=None, external=False):
    """Worst-pair total-variation distance to the Fourier tritter (lost pairs counted as error),
    minimum pair survival K, worst-pair distance conditioned on survival, and the per-pair results."""
    f = [fresnel_exit(d, pol, m) if external else 1.0 for m in PORTS]
    D, Dc, Ks = [], [], []
    for a, b in PAIRS:
        P = two_photon(T, a, b); P = {k: v*f[k[0]]*f[k[1]] for k, v in P.items()}; Kp = sum(P.values())
        D.append(0.5*(sum(abs(P[k]-IDEAL[k]) for k in IDEAL)+1-Kp)); Ks.append(Kp)
        Dc.append(0.5*sum(abs(P[k]/Kp-IDEAL[k]) for k in IDEAL))
    return {"D": max(D), "K_min": min(Ks), "D_conditioned": max(Dc)}


def distance(T):
    return tv_stats(T)["D"]


def contrasts(T):
    """Visibility V and absolute contrast dP = P_dis - P_ind for every input pair and distinct output pair."""
    out = []
    for a, b in PAIRS:
        q, c = two_photon(T, a, b), two_photon(T, a, b, False)
        for i in range(3):
            for j in range(i+1, 3):
                out.append({"inputs": (PORTS[a], PORTS[b]), "outputs": (PORTS[i], PORTS[j]),
                            "V": 1-q[(i, j)]/c[(i, j)], "dP": c[(i, j)]-q[(i, j)]})
    return out


def order_probs(d, w, h, M=None, n=N_MAT):
    """Normal incidence: transmitted P_m (m = -1, 0, +1), totals transmitted and reflected, and leakage
    into transmitted orders other than -1, 0, +1, for TE and TM."""
    out = {}
    for pol in ("TE", "TM"):
        S = scatter(d, w, h, pol, inputs=(0,), M=M, n=n); P = np.abs(block(S)[:, 0])**2
        Tt = float((np.abs(S["T"])**2).sum()); out[pol] = P; out[pol+"_T"] = Tt
        out[pol+"_R"] = float((np.abs(S["R"])**2).sum()); out[pol+"_leak"] = Tt-float(P.sum())
    return out
