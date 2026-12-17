# Necropsy v2: vectorized 24x24 hex body, position-representation ablations.
# Modes: 'f64' control; 'f32' = positions pass through float32 in the WINDOW
# frame (offset ~ +37.5 — the sim's float2 staging, nonuniform ulp grid);
# 'i32' = int32 quantization q = 2^-24 with INTEGER deltas (the owner's
# proposal). Measures dH per update over 2500 updates, v0 = 0 (the floor).
import numpy as np

DT = 1e-3
NARROW = 10
M = 12.0
EPS_WALL = 40.0
SH_MIN, SH_MAX = 2.556 / 2.0, 4.4888 / 2.0
Q32 = 2.0 ** -24

def quant_sigma_half(v):
    code = round((v - SH_MIN) / (SH_MAX - SH_MIN) * 255.0)
    return SH_MIN + code / 255.0 * (SH_MAX - SH_MIN)

def build_patch(cols, rows, a, cx=37.5, cy=37.5):
    dy = a * 0.8660254038
    pts = []
    for j in range(rows):
        for i in range(cols):
            pts.append([i * a + (0.5 * a if (j & 1) else 0.0), j * dy])
    pos = np.array(pts, dtype=np.float64)
    pos -= pos.mean(axis=0)
    pos += np.array([cx, cy])
    lo, hi = a / 1.122462048, np.sqrt(2.0) * a / 1.122462048
    bonds = []
    n = len(pts)
    for i in range(n):
        d = np.linalg.norm(pos[i] - pos[i+1:], axis=1)
        for k in np.nonzero((d >= lo * 0.99) & (d <= hi * 1.01))[0]:
            bonds.append((i, i + 1 + k))
    return pos, np.array(bonds, dtype=np.int64)

def run(sigma, eps_b, abar, mode, updates=2500, cols=24, rows=24,
        v0=0.0, settle=300, seed=0xD21F):
    a = 1.122462048 * sigma
    pos, bonds = build_patch(cols, rows, a)
    nb = len(bonds)
    sig_ab = 2.0 * quant_sigma_half(sigma / 2.0)
    r_e = 1.122462048 * sig_ab
    alpha = abar / sigma
    bi, bj = bonds[:, 0], bonds[:, 1]
    vel = np.zeros_like(pos)
    if v0 > 0.0:
        rng = np.random.default_rng(seed)
        ang = rng.uniform(0.0, 2.0 * np.pi, len(pos))
        vel = v0 * np.stack([np.cos(ang), np.sin(ang)], axis=1)
        vel -= vel.mean(axis=0)

    def eval_pos(p):
        if mode == 'f64':
            return p
        if mode == 'f32':
            return p.astype(np.float32).astype(np.float64)
        # i32: round to the uniform 2^-24 grid, keep as float64 multiples
        return np.round(p / Q32) * Q32

    def forces_U(pe):
        # deltas: i32 mode subtracts EXACT grid multiples (integer-exact in
        # f64 since coords < 2^7 and q = 2^-24 => 31 significant bits)
        if mode == 'ff32':
            # the SIM's regime: float32 positions AND float32 force chain
            # (1 - expf cancellation at the bottom + prefactor-scale
            # intermediate roundings), float64 only in the integrator state.
            p32 = pe.astype(np.float32)
            d32 = p32[bi] - p32[bj]
            r32 = np.sqrt(np.einsum('ij,ij->i', d32, d32,
                dtype=np.float32).astype(np.float32))
            e32 = np.exp((np.float32(-alpha)
                * (r32 - np.float32(r_e))).astype(np.float32)).astype(np.float32)
            g32 = (np.float32(1.0) - e32).astype(np.float32)
            f32_m = (np.float32(-2.0 * alpha * eps_b) * e32 * g32).astype(np.float32)
            s32 = (f32_m / r32).astype(np.float32)
            U = eps_b * np.sum((g32 * g32).astype(np.float64) - 1.0)
            F = np.zeros_like(pos)
            fv = (s32[:, None] * d32).astype(np.float64)
            np.add.at(F, bi, fv)
            np.add.at(F, bj, -fv)
            return F, U
        d = pe[bi] - pe[bj]
        r = np.sqrt(np.einsum('ij,ij->i', d, d))
        e = np.exp(-alpha * (r - r_e))
        g = 1.0 - e
        f_m = -2.0 * alpha * eps_b * e * g
        U = eps_b * np.sum(g * g - 1.0)
        s = f_m / r
        inside = r < r_e
        if np.any(inside):
            sr = (sig_ab / r[inside]) ** 6
            s[inside] += 24.0 * EPS_WALL * (2.0 * sr * sr - sr) / (r[inside] ** 2)
            U += np.sum(4.0 * EPS_WALL * (sr * sr - sr) + EPS_WALL)
        F = np.zeros_like(pos)
        fv = s[:, None] * d
        np.add.at(F, bi, fv)
        np.add.at(F, bj, -fv)
        return F, U

    def H():
        _, U = forces_U(pos)
        return 0.5 * M * np.sum(vel * vel) + U

    for u in range(settle):
        for it in range(NARROW):
            F, _ = forces_U(eval_pos(pos))
            vel += F / M * DT
            pos += vel * DT
    H0 = H()
    for u in range(updates):
        for it in range(NARROW):
            F, _ = forces_U(eval_pos(pos))
            vel += F / M * DT
            pos += vel * DT
    return (H() - H0) / updates, nb

CASES = [
    ("eb2000  (s3.0, ab6)",  3.0,   2000.0, 6.0),
    ("eb16700 (s3.0, ab6)",  3.0,  16700.0, 6.0),
    ("a10     (s3.0, ab1)",  3.0,  72000.0, 1.0),
    ("sig449  (s4.488,ab6)", 4.488, 37374.9, 6.0),
]
KICK = [
    ("eb2000  kicked",  3.0,  2000.0, 6.0),
    ("eb16700 kicked",  3.0, 16700.0, 6.0),
    ("a10     kicked",  3.0, 72000.0, 1.0),
]
print(f"{'case':22s} {'mode':5s} {'dH u/upd':>12s}   [sim beta->0 kicked: xk2k 0.031 / xk16k 0.029 / xka10 0.253]")
for name, s, e, ab in KICK:
    for mode in ['f64']:
        r, nb = run(s, e, ab, mode, updates=10000, v0=2.0)
        print(f"{name:22s} {mode:5s} {r:+12.5f}   ({nb} bonds, %kick/360k = {r/13824*100*360000:+.1f})")
