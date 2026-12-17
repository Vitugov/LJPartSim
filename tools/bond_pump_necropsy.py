# Float64 host reference of the bonddrift micro-systems, with ablations.
# Mimics the sim: kick-drift leapfrog, dt=1e-3, 10 narrow iterations per
# update, bond force = WCA(eps_wall) + Morse (bond_book_math formulas),
# positions QUANTIZED to the int16 window grid before EVERY force eval
# (bond_interaction_operation.cuh:64 — sh_positions is lj_pos_t).
import numpy as np

DT = 1e-3
NARROW = 10
M = 12.0
SIGMA_JSON = 3.0          # what the spawn lattice uses (float sigma)
EPS_WALL = 40.0
Q_WIN = 116.3 / 65536.0   # lj_pos_t quantum ~0.001774

# sigma_half int8 quantization (ScalarFP over [SIGMA_MIN/2, SIGMA_MAX/2])
SH_MIN, SH_MAX = 2.556 / 2.0, 4.4888 / 2.0
def quant_sigma_half(v):
    code = round((v - SH_MIN) / (SH_MAX - SH_MIN) * 255.0)
    return SH_MIN + code / 255.0 * (SH_MAX - SH_MIN)

def build_chain(n, a):
    pos = np.array([[i * a, 0.0] for i in range(n)])
    bonds = [(i, i + 1) for i in range(n - 1)]
    return pos, bonds

def build_patch(cols, rows, a):
    dy = a * 0.8660254038
    pts = []
    for j in range(rows):
        for i in range(cols):
            pts.append([i * a + (0.5 * a if (j & 1) else 0.0), j * dy])
    pos = np.array(pts)
    bonds = []
    lo, hi = SIGMA_JSON, np.sqrt(2.0) * SIGMA_JSON
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            r = np.linalg.norm(pos[i] - pos[j])
            if lo <= r <= hi:
                bonds.append((i, j))
    return pos, bonds

def forces_and_U(pos_eval, bonds, eps_b, alpha_abs, r_e):
    F = np.zeros_like(pos_eval)
    U = 0.0
    sig_ab = r_e / 1.122462048
    for (i, j) in bonds:
        d = pos_eval[i] - pos_eval[j]
        r = np.sqrt(d @ d)
        e = np.exp(-alpha_abs * (r - r_e))
        g = 1.0 - e
        f_m = -2.0 * alpha_abs * eps_b * e * g      # -U_M'
        U += eps_b * (g * g - 1.0)
        s = f_m / r
        # WCA(eps_wall) below r_e
        if r < r_e:
            sr = (sig_ab / r) ** 6
            s += 24.0 * EPS_WALL * (2.0 * sr * sr - sr) / (r * r)
            U += 4.0 * EPS_WALL * (sr * sr - sr) + EPS_WALL
        F[i] += s * d
        F[j] -= s * d
    return F, U

def run(pos0, bonds, eps_b, abar, updates, mode, q=Q_WIN, seed_sigma_mismatch=True):
    # mode: 'cont' = continuous positions; 'per_iter' = quantize before every
    # force eval; 'per_update' = quantize once per update, reuse for 10 iters
    sig_half_q = quant_sigma_half(SIGMA_JSON / 2.0) if seed_sigma_mismatch else SIGMA_JSON / 2.0
    sig_ab = 2.0 * sig_half_q
    r_e = 1.122462048 * sig_ab
    alpha_abs = abar / SIGMA_JSON
    pos = pos0.copy().astype(np.float64)
    vel = np.zeros_like(pos)
    def H(p, v):
        _, U = forces_and_U(p, bonds, eps_b, alpha_abs, r_e)
        return 0.5 * M * np.sum(v * v) + U
    H0 = H(pos, vel)
    out = [0.0]
    for u in range(updates):
        pq_frozen = np.round(pos / q) * q if mode == 'per_update' else None
        for it in range(NARROW):
            if mode == 'cont':
                pe = pos
            elif mode == 'per_iter':
                pe = np.round(pos / q) * q
            else:
                pe = pq_frozen
            F, _ = forces_and_U(pe, bonds, eps_b, alpha_abs, r_e)
            vel += F / M * DT
            pos += vel * DT
        if (u + 1) % 250 == 0:
            out.append(H(pos, vel) - H0)
    return out

A = 1.122462048 * SIGMA_JSON
chain3, bonds3 = build_chain(3, A)
patch33, bonds33 = build_patch(3, 3, A)
print(f"3x3 bonds = {len(bonds33)} (sim: 16)")

EPS, ABAR = 16700.0, 6.0
UPD = 2500
print(f"\n{'variant':34s} dH(2500), u   [sim targets: 3x1 = +23.4, 3x3 = +799.6]")
for name, posb, bb, mode, kw in [
    ("3x1 continuous (control)",      chain3, bonds3, 'cont',      {}),
    ("3x1 quant PER ITER q=0.00177",  chain3, bonds3, 'per_iter',  {}),
    ("3x1 quant PER UPDATE",          chain3, bonds3, 'per_update',{}),
    ("3x1 per-iter, q/4",             chain3, bonds3, 'per_iter',  {'q': Q_WIN/4}),
    ("3x1 per-iter, q/16",            chain3, bonds3, 'per_iter',  {'q': Q_WIN/16}),
    ("3x1 per-iter, q/65536 = int32", chain3, bonds3, 'per_iter',  {'q': Q_WIN/65536}),
    ("3x1 per-iter, no sigma seed",   chain3, bonds3, 'per_iter',  {'seed_sigma_mismatch': False}),
    ("3x3 continuous (control)",      patch33, bonds33, 'cont',    {}),
    ("3x3 quant PER ITER",            patch33, bonds33, 'per_iter',{}),
]:
    r = run(posb, bb, EPS, ABAR, UPD, mode, **kw)
    print(f"{name:34s} {r[-1]:+10.3f}   (250upd steps: {' '.join(f'{x:+.2f}' for x in r[1:5])} ...)")
