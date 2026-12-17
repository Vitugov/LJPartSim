# Bond thermodynamics calibration stands (design: docs/bond_links_design.md)
# Standalone 2D toy MD implementing the bond model end-to-end with an EXACT
# energy ledger: per-molecule s(E_buf), universal (1-s) attraction weighting,
# Morse bond wells, KE<->buffer exchange (E2-like, sign rule), formation gate
# ("nobody hot, someone in window"), rupture with T-weakened threshold and
# paid energy, forced cut at r_bond_cut, ds bookkeeping charged to own buffer.
#
# Reduced units: sigma=1, m=1, eps_M=1. dt=0.004, 10 substeps per update.
# Usage: py bond_calib.py [ledger|freeze|hotcold|drscan|pairstiff|all]

import os, sys, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
os.makedirs(OUT, exist_ok=True)

def save_data(tag, **arrays):
    """Every stand persists its raw arrays — a run must never survive only
    as printed summaries (lesson of 2026-07-11)."""
    path = os.path.join(OUT, f"{tag}.npz")
    np.savez(path, **arrays)
    return path

RMIN = 2.0 ** (1.0 / 6.0)   # LJ minimum = WCA split point = bond r_e
RCUT = 2.5                  # attraction cutoff
RSW  = 2.0                  # attraction switch start
RB   = 2.0                  # bond forced-cut radius (Morse shifted to 0 here)
RCONTACT = 1.12 * 1.45      # contact (exchange/wall-list) radius ~1.62

# ---------------------------------------------------------------- potentials
def wall_UF(r):
    """WCA repulsive part: U=4(r^-12-r^-6)+1 for r<RMIN, else 0. F = -dU/dr."""
    U = np.zeros_like(r); F = np.zeros_like(r)
    m = r < RMIN
    rr = r[m]
    inv6 = rr ** -6; inv12 = inv6 * inv6
    U[m] = 4.0 * (inv12 - inv6) + 1.0
    F[m] = 24.0 * (2.0 * inv12 - inv6) / rr
    return U, F

def attr_UF(r):
    """Attractive branch: -1 inside RMIN, LJ outside, switched to 0 at RCUT."""
    U = np.full_like(r, -1.0); F = np.zeros_like(r)
    m = (r >= RMIN) & (r < RCUT)
    rr = r[m]
    inv6 = rr ** -6; inv12 = inv6 * inv6
    u = 4.0 * (inv12 - inv6)
    f = 24.0 * (2.0 * inv12 - inv6) / rr          # -du/dr
    t = np.clip((rr - RSW) / (RCUT - RSW), 0.0, 1.0)
    S = 1.0 - 3.0 * t * t + 2.0 * t ** 3
    dS = (-6.0 * t + 6.0 * t * t) / (RCUT - RSW)
    U[m] = u * S
    F[m] = f * S - u * dS
    U[r >= RCUT] = 0.0; F[r >= RCUT] = 0.0
    return U, F

def morse_UF(r, eB, al):
    """Bond well, shifted so U(RB)=0 exactly (forced cut is free)."""
    e = np.exp(-al * (r - RMIN))
    shift = eB * ((1.0 - np.exp(-al * (RB - RMIN))) ** 2 - 1.0)
    U = eB * ((1.0 - e) ** 2 - 1.0) - shift
    F = -2.0 * eB * al * e * (1.0 - e)            # -dU/dr
    return U, F

# ---------------------------------------------------------------- engine
class P:  # default parameters
    dt = 0.004; sub = 10
    c = 5.0                    # buffer heat capacity (E_buf = c*T)
    T_low = 0.30; T_high = 0.50
    eB = 3.0; al = 4.6
    dr = 0.12                  # formation |r - r_e| window
    K_form = 5
    E_break0 = 1.5; b_tan = 0.2
    beta_ex = 0.5
    cap = 6

class Sim:
    def __init__(self, pos, vel, ebuf, L, p=P):
        self.pos = pos.astype(np.float64); self.vel = vel.astype(np.float64)
        self.ebuf = ebuf.astype(np.float64)
        self.N = len(pos); self.L = np.asarray(L, dtype=np.float64); self.p = p
        self.I, self.J = np.triu_indices(self.N, 1)
        self.bonds = set()                       # {(i,j) i<j}
        self.bcount = np.zeros(self.N, dtype=np.int32)
        self.extracted = 0.0
        self.drag_slip = 0.0
        self.la_skips = 0
        self.upd = 0
        T = self.ebuf / p.c
        self.s = np.clip((p.T_high - T) / (p.T_high - p.T_low), 0.0, 1.0)

    # -- geometry helpers
    def _pairs_r(self):
        d = self.pos[self.I] - self.pos[self.J]
        d -= self.L * np.round(d / self.L)
        return d, np.sqrt((d * d).sum(1))

    def _bond_arrays(self):
        if not self.bonds:
            return np.empty(0, int), np.empty(0, int)
        b = np.array(sorted(self.bonds), int)
        return b[:, 0], b[:, 1]

    def _rvec(self, i, j):
        d = self.pos[i] - self.pos[j]
        d -= self.L * np.round(d / self.L)
        r = np.sqrt((d * d).sum(-1))
        return d, r

    # -- forces & energy (superposition: wall + (1-w)*attr + w*bond)
    def forces(self):
        d, r = self._pairs_r()
        Uw, Fw = wall_UF(r); Ua, Fa = attr_UF(r)
        w = 0.5 * (self.s[self.I] + self.s[self.J])
        phi = Fw + (1.0 - w) * Fa
        F = np.zeros_like(self.pos)
        fx = (phi / r)[:, None] * d
        np.add.at(F, self.I, fx); np.add.at(F, self.J, -fx)
        bi, bj = self._bond_arrays()
        if len(bi):
            db, rb = self._rvec(bi, bj)
            Um, Fm = morse_UF(rb, self.p.eB, self.p.al)
            wb = 0.5 * (self.s[bi] + self.s[bj])
            fb = (wb * Fm / rb)[:, None] * db
            np.add.at(F, bi, fb); np.add.at(F, bj, -fb)
        return F

    def upot(self):
        d, r = self._pairs_r()
        Uw, _ = wall_UF(r); Ua, _ = attr_UF(r)
        w = 0.5 * (self.s[self.I] + self.s[self.J])
        U = (Uw + (1.0 - w) * Ua).sum()
        bi, bj = self._bond_arrays()
        if len(bi):
            _, rb = self._rvec(bi, bj)
            Um, _ = morse_UF(rb, self.p.eB, self.p.al)
            U += (0.5 * (self.s[bi] + self.s[bj]) * Um).sum()
        return U

    def ke(self): return 0.5 * (self.vel * self.vel).sum()
    def etotal(self): return self.ke() + self.upot() + self.ebuf.sum() + self.extracted

    # -- mutual-nearest contact pairing (shared by the impulse exchange and
    #    the drag formulation; the engine analog is the K1 note substrate)
    def _mutual_contacts(self):
        empty = (np.empty(0, int), np.empty(0, int))
        d, r = self._pairs_r()
        m = r < RCONTACT
        if not m.any(): return empty
        pi, pj, pr = self.I[m], self.J[m], r[m]
        best = np.full(self.N, np.inf); np.minimum.at(best, pi, pr); np.minimum.at(best, pj, pr)
        mut = (pr <= best[pi]) & (pr <= best[pj])
        pi, pj = pi[mut], pj[mut]
        if not len(pi): return empty
        seen = np.zeros(self.N, bool); keep = np.zeros(len(pi), bool)
        for k in range(len(pi)):                      # de-dup ties
            if not seen[pi[k]] and not seen[pj[k]]:
                keep[k] = True; seen[pi[k]] = seen[pj[k]] = True
        return pi[keep], pj[keep]

    # -- E2-like pair exchange: mutual-nearest contact, relax to 1:c:c, sign rule
    def exchange(self):
        pi, pj = self._mutual_contacts()
        if not len(pi): return
        dv, rr = self._rvec(pi, pj)
        u = dv / rr[:, None]
        vrel = self.vel[pi] - self.vel[pj]
        vrad = (vrel * u).sum(1)                      # <0 = approaching
        KE = 0.25 * vrad * vrad                       # mu = 1/2
        # equilibrium: KE_rad = theta/2 (1 dof), each buffer = c*theta (toy
        # convention E_buf = c*T) -> KE share = 1/(1+4c), NOT 1/(1+2c)
        pool = KE + self.ebuf[pi] + self.ebuf[pj]
        dE = self.p.beta_ex * (KE - pool / (1.0 + 4.0 * self.p.c))
        ok = ((dE > 0) & (vrad < 0)) | ((dE < 0) & (vrad > 0))  # sign rule
        dE = np.where(ok, dE, 0.0)
        dE = np.minimum(dE, 0.999 * KE)
        lo = -2.0 * 0.999 * np.minimum(self.ebuf[pi], self.ebuf[pj])
        dE = np.maximum(dE, lo)
        KE2 = KE - dE
        vrad2 = np.sign(vrad) * 2.0 * np.sqrt(np.maximum(KE2, 0.0))
        dvr = 0.5 * (vrad2 - vrad)
        self.vel[pi] += dvr[:, None] * u
        self.vel[pj] -= dvr[:, None] * u
        np.add.at(self.ebuf, pi, dE / 2); np.add.at(self.ebuf, pj, dE / 2)

    # -- s latch with exact ds bookkeeping charged to own buffer
    def latch_s(self):
        p = self.p
        T = self.ebuf / p.c
        s_new = np.clip((p.T_high - T) / (p.T_high - p.T_low), 0.0, 1.0)
        ds = s_new - self.s
        if np.abs(ds).max() < 1e-15:
            return
        d, r = self._pairs_r()
        m = r < RCUT
        Ua, _ = attr_UF(r[m])
        G = np.zeros(self.N)
        np.add.at(G, self.I[m], -Ua); np.add.at(G, self.J[m], -Ua)
        bi, bj = self._bond_arrays()
        if len(bi):
            _, rb = self._rvec(bi, bj)
            Um, _ = morse_UF(rb, p.eB, p.al)
            np.add.at(G, bi, Um); np.add.at(G, bj, Um)
        cost = 0.5 * ds * G
        bad = cost > self.ebuf                        # can't afford -> scale ds
        f = np.where(bad & (cost > 0), self.ebuf / np.maximum(cost, 1e-300), 1.0)
        ds *= f
        self.ebuf -= 0.5 * ds * G
        self.s += ds

    # -- formation: gate "nobody hot, someone in window" + dr + capacity + mutual argmin
    def formation(self):
        p = self.p
        d, r = self._pairs_r()
        score = np.abs(r - RMIN)
        gate = ((self.s[self.I] > 1e-12) & (self.s[self.J] > 1e-12) &
                (np.minimum(self.s[self.I], self.s[self.J]) < 1.0 - 1e-12) &
                (score < p.dr) &
                (self.bcount[self.I] < p.cap) & (self.bcount[self.J] < p.cap))
        idx = np.nonzero(gate)[0]
        idx = np.array([k for k in idx
                        if (self.I[k], self.J[k]) not in self.bonds], int)
        if not len(idx): return 0
        pi, pj, sc = self.I[idx], self.J[idx], score[idx]
        best = np.full(self.N, np.inf); np.minimum.at(best, pi, sc); np.minimum.at(best, pj, sc)
        mut = (sc <= best[pi]) & (sc <= best[pj])
        formed = 0
        seen = np.zeros(self.N, bool)
        for k in np.nonzero(mut)[0]:
            i, j = pi[k], pj[k]
            if seen[i] or seen[j]: continue
            seen[i] = seen[j] = True
            _, rr = self._rvec(i, j)
            Um, _ = morse_UF(np.array([rr]), p.eB, p.al)
            w = 0.5 * (self.s[i] + self.s[j])
            dU = w * Um[0]                            # < 0: latent heat released
            self.ebuf[i] -= dU / 2; self.ebuf[j] -= dU / 2
            self.bonds.add((i, j)); self.bcount[i] += 1; self.bcount[j] += 1
            formed += 1
        return formed

    # -- rupture (paid) + forced cut at RB (free by shift)
    def rupture(self):
        p = self.p
        cut = 0; broke = 0
        for (i, j) in list(self.bonds):
            dv, r = self._rvec(i, j)
            w = 0.5 * (self.s[i] + self.s[j])
            Um, _ = morse_UF(np.array([r]), p.eB, p.al); Um = Um[0]
            if r >= RB:                               # forced cut, |dU| ~ 0
                dU = -w * Um
                self.ebuf[i] -= dU / 2; self.ebuf[j] -= dU / 2
                self._drop(i, j); cut += 1; continue
            u = dv / r
            vrel = self.vel[i] - self.vel[j]
            vrad = (vrel * u).sum(); vtan = vrel - vrad * u
            Erad = 0.25 * vrad * vrad
            Etan = 0.25 * (vtan * vtan).sum()
            Ua, _ = attr_UF(np.array([r]))
            Um_min = -p.eB - (p.eB * ((1 - np.exp(-p.al * (RB - RMIN))) ** 2 - 1))
            Estr = (1 - w) * (Ua[0] + 1.0) + w * (Um - Um_min)
            Tp = 0.5 * (self.ebuf[i] + self.ebuf[j]) / p.c
            Ebr = p.E_break0 * max(0.0, 1.0 - (Tp / p.T_high) ** 2)
            if Estr + Erad + p.b_tan * Etan <= Ebr: continue
            dU = -w * Um                              # energy needed to remove the well
            if dU > 0:
                avail = 0.999 * Erad + self.ebuf[i] + self.ebuf[j]
                if avail < dU: continue               # can't afford -> stays loaded
                a = min(0.999 * Erad, dU)
                KE2 = Erad - a
                vrad2 = np.sign(vrad) * 2.0 * np.sqrt(max(KE2, 0.0))
                dvr = 0.5 * (vrad2 - vrad)
                self.vel[i] += dvr * u; self.vel[j] -= dvr * u
                rem = dU - a
                tot = self.ebuf[i] + self.ebuf[j]
                if rem > 0 and tot > 0:
                    self.ebuf[i] -= rem * self.ebuf[i] / tot
                    self.ebuf[j] -= rem * self.ebuf[j] / tot
            else:
                self.ebuf[i] -= dU / 2; self.ebuf[j] -= dU / 2
            self._drop(i, j); broke += 1
        return broke, cut

    def _drop(self, i, j):
        self.bonds.discard((i, j))
        self.bcount[i] -= 1; self.bcount[j] -= 1

    # -- one update = [sync] exchange -> extract -> latch -> formation(K) ->
    #    rupture [unsync] -> 10 substeps.  Velocity-touching events run in a
    #    SYNCHRONIZED frame (half-kick in/out with the same F): kick-drift
    #    velocities live on half-steps, and impulses applied there correlate
    #    with the contact force via the sign rule -> systematic O(dt) pump.
    def step(self, extract_q=0.0, do_ex=True, do_latch=True, do_form=True, do_rup=True):
        p = self.p
        Fs = self.forces()
        self.vel += 0.5 * p.dt * Fs
        if do_ex: self.exchange()
        if extract_q > 0.0:
            take = np.minimum(self.ebuf, extract_q)
            self.ebuf -= take; self.extracted += take.sum()
        if do_latch: self.latch_s()
        if do_form and self.upd % p.K_form == 0:
            self.formation()
        if do_rup: self.rupture()
        self.vel -= 0.5 * p.dt * Fs
        for _ in range(p.sub):
            F = self.forces()
            self.vel += F * p.dt
            self.pos += self.vel * p.dt
            self.pos %= self.L
        self.upd += 1

    # -- LOWE-ANDERSEN formulation (FD class test): with probability beta a
    #    contact pair's RADIAL relative velocity is REDRAWN from Maxwell at
    #    the pair's buffer temperature; the kinetic delta is charged to the
    #    buffers exactly (instantaneous transaction). The draw's sign is
    #    random by construction -> no sign-rule correlation -> the A*beta
    #    pump should die. No sign rule, no caps needed (draws are thermal).
    def la_exchange(self, beta, rng):
        pi, pj = self._mutual_contacts()
        if not len(pi): return
        fire = rng.random(len(pi)) < beta
        if not fire.any(): return
        pi, pj = pi[fire], pj[fire]
        dv, rr = self._rvec(pi, pj)
        u = dv / rr[:, None]
        vrel = self.vel[pi] - self.vel[pj]
        vrad = (vrel * u).sum(1)
        T_pair = (self.ebuf[pi] + self.ebuf[pj]) / (2.0 * self.p.c)
        vnew = rng.normal(0.0, 1.0, len(pi)) * np.sqrt(2.0 * np.maximum(T_pair, 0.0))
        dK = 0.25 * (vnew * vnew - vrad * vrad)   # mu = 1/2
        ok = (self.ebuf[pi] >= dK / 2) & (self.ebuf[pj] >= dK / 2)
        self.la_skips += int((~ok).sum())
        if not ok.any(): return
        pi, pj = pi[ok], pj[ok]
        u, vrad, vnew, dK = u[ok], vrad[ok], vnew[ok], dK[ok]
        dvr = 0.5 * (vnew - vrad)
        self.vel[pi] += dvr[:, None] * u
        self.vel[pj] -= dvr[:, None] * u
        self.ebuf[pi] -= dK / 2
        self.ebuf[pj] -= dK / 2

    def step_la(self, beta, rng):
        p = self.p
        Fs = self.forces()
        self.vel += 0.5 * p.dt * Fs          # sync frame, parity with step()
        self.la_exchange(beta, rng)
        self.vel -= 0.5 * p.dt * Fs
        for _ in range(p.sub):
            F = self.forces()
            self.vel += F * p.dt
            self.pos += self.vel * p.dt
            self.pos %= self.L
        self.upd += 1

    # -- DRAG formulation of the exchange (drag_stand_plan.md): pairing fixed
    #    per update (K1-note analog), per-substep relaxation with beta/sub
    #    APPLIED AS A FORCE through the kick; bookkeeping either 'est'
    #    (decide-time estimate) or 'trap' (exact per-kick trapezoidal work
    #    attribution — dKE decomposes additively per force).
    def step_drag(self, beta, scheme):
        p = self.p
        pi, pj = self._mutual_contacts()
        b_sub = beta / p.sub
        for _ in range(p.sub):
            F = self.forces()
            A = np.zeros_like(self.vel)
            dE = None
            if len(pi):
                dv, rr = self._rvec(pi, pj)
                u = dv / rr[:, None]
                vrel = self.vel[pi] - self.vel[pj]
                vrad = (vrel * u).sum(1)
                KE = 0.25 * vrad * vrad
                pool = KE + self.ebuf[pi] + self.ebuf[pj]
                dE = b_sub * (KE - pool / (1.0 + 4.0 * p.c))
                ok = ((dE > 0) & (vrad < 0)) | ((dE < 0) & (vrad > 0))
                dE = np.where(ok, dE, 0.0)
                dE = np.minimum(dE, 0.999 * KE)
                lo = -2.0 * 0.999 * np.minimum(self.ebuf[pi], self.ebuf[pj])
                dE = np.maximum(dE, lo)
                KE2 = np.maximum(KE - dE, 0.0)
                vrad2 = np.sign(vrad) * 2.0 * np.sqrt(KE2)
                dvr = 0.5 * (vrad2 - vrad)
                ai = (dvr / p.dt)[:, None] * u
                A[pi] += ai; A[pj] -= ai        # disjoint pairs, momentum-safe
            v_old = self.vel.copy()
            self.vel += (F + A) * p.dt
            self.pos += self.vel * p.dt
            self.pos %= self.L
            if len(pi):
                if scheme == "est":
                    half = dE / 2.0
                else:   # 'trap': exact drag work share of this kick
                    Wi = (A[pi] * p.dt * 0.5 * (v_old[pi] + self.vel[pi])).sum(1)
                    Wj = (A[pj] * p.dt * 0.5 * (v_old[pj] + self.vel[pj])).sum(1)
                    half = -(Wi + Wj) / 2.0
                nb_i = self.ebuf[pi] + half
                nb_j = self.ebuf[pj] + half
                self.drag_slip += float(-(np.minimum(nb_i, 0).sum()
                                          + np.minimum(nb_j, 0).sum()))
                self.ebuf[pi] = np.maximum(nb_i, 0.0)
                self.ebuf[pj] = np.maximum(nb_j, 0.0)
        self.upd += 1

# ---------------------------------------------------------------- init helpers
def hex_lattice(nx, ny, a, jitter=0.0, rng=None):
    xs = []
    for row in range(ny):
        for col in range(nx):
            xs.append(((col + 0.5 * (row % 2)) * a, row * a * np.sqrt(3) / 2))
    pos = np.array(xs)
    if jitter and rng is not None:
        pos += rng.normal(0, jitter, pos.shape)
    L = np.array([nx * a, ny * a * np.sqrt(3) / 2])
    return pos % L, L

def maxwell(n, T, rng):
    v = rng.normal(0, np.sqrt(T), (n, 2))
    return v - v.mean(0)

# ---------------------------------------------------------------- stands
def stand_ledger():
    rng = np.random.default_rng(1)
    pos, L = hex_lattice(15, 14, 1.25, jitter=0.04, rng=rng)
    N = len(pos)
    T0 = 0.40                                          # mid-window: everything active
    sim = Sim(pos, maxwell(N, T0, rng), np.full(N, P.c * T0), L)
    n_upd = 1200
    rec = np.zeros((n_upd, 5))
    t0 = time.time()
    for k in range(n_upd):
        sim.step()
        rec[k] = (sim.ke(), sim.upot(), sim.ebuf.sum(), sim.etotal(), len(sim.bonds))
    E0 = rec[0, 3]
    drift = np.abs(rec[:, 3] - E0).max()
    scale = abs(rec[0, 0]) + abs(rec[0, 1]) + abs(rec[0, 2])
    print(f"[ledger] N={N} upd={n_upd} bonds_end={int(rec[-1,4])} "
          f"max|dE|={drift:.3e} rel={drift/scale:.3e} ({time.time()-t0:.0f}s)")
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    t = np.arange(n_upd)
    ax[0].plot(t, rec[:, 0], label="KE"); ax[0].plot(t, rec[:, 1], label="U_pot")
    ax[0].plot(t, rec[:, 2], label="sum E_buf"); ax[0].plot(t, rec[:, 3], "k", lw=2, label="TOTAL")
    ax[0].legend(); ax[0].set_ylabel("energy"); ax[0].set_title(
        f"Ledger stand (NVE, mid-window): N={N}, bonds live {int(rec[:,4].min())}..{int(rec[:,4].max())}")
    ax[1].plot(t, rec[:, 3] - E0, "r")
    ax[1].set_ylabel("E_total - E0"); ax[1].set_xlabel("update")
    ax[1].set_title(f"total drift, max {drift:.2e} (rel {drift/scale:.1e})")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "ledger.png"), dpi=110); plt.close(fig)

def stand_freeze(dr=None, tag="freeze", n_upd=3200, nx=15, ny=14, plot=True):
    rng = np.random.default_rng(2)
    pos, L = hex_lattice(nx, ny, 1.25, jitter=0.04, rng=rng)
    N = len(pos)
    T0 = 0.62                                          # above window
    p = P()
    if dr is not None: p.dr = dr
    sim = Sim(pos, maxwell(N, T0, rng), np.full(N, P.c * T0), L, p)
    q = 0.0035; stop_T = 0.18
    rec = np.zeros((n_upd, 5))
    t0 = time.time()
    for k in range(n_upd):
        sim.step(extract_q=(q if sim.ebuf.mean() / P.c > stop_T else 0.0))
        rec[k] = (sim.ebuf.mean() / P.c, len(sim.bonds) * 2.0 / N,
                  sim.etotal(), sim.s.mean(), sim.ke() / N)
    E0 = rec[0, 2]; drift = np.abs(rec[:, 2] - E0).max()
    reach = np.argmax(rec[:, 1] >= 1.5) if (rec[:, 1] >= 1.5).any() else -1
    print(f"[{tag} dr={sim.p.dr:.2f}] N={N} bonds/prt={rec[-1,1]:.2f} "
          f"T_end={rec[-1,0]:.3f} reach1.5@{reach} |dE|max={drift:.2e} ({time.time()-t0:.0f}s)")
    if plot:
        fig, ax = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
        t = np.arange(n_upd)
        ax[0].axhspan(P.T_low, P.T_high, color="0.9")
        ax[0].plot(t, rec[:, 0], label="mean T_buf")
        ax[0].plot(t, 2 * rec[:, 4] / 2, "--", label="T_kin (=KE/N)")
        ax[0].legend(); ax[0].set_ylabel("T"); ax[0].set_title(
            "Freeze stand: uniform heat extraction, window shaded (latent plateau expected)")
        ax[1].plot(t, rec[:, 1], "g"); ax[1].set_ylabel("bonds / particle")
        ax1b = ax[1].twinx(); ax1b.plot(t, rec[:, 3], "0.6"); ax1b.set_ylabel("mean s")
        ax[2].plot(t, rec[:, 2] - E0, "r"); ax[2].set_ylabel("ledger drift")
        ax[2].set_xlabel("update"); ax[2].set_title(f"E_total + E_extracted - const, max {drift:.2e}")
        fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{tag}.png"), dpi=110); plt.close(fig)
    return rec[-1, 1], reach, drift

def stand_hotcold():
    rng = np.random.default_rng(3)
    # cold pre-bonded crystal slab in the middle, hot gas around it
    nx, ny = 16, 6
    slab, _ = hex_lattice(nx, ny, RMIN)
    L = np.array([nx * RMIN, 18.0])
    slab[:, 1] += (L[1] - slab[:, 1].max()) / 2       # center vertically
    Ns = len(slab)
    gxy = []
    gx = np.arange(1.0, L[0] - 0.5, 1.9)
    gy = np.concatenate([np.arange(1.0, slab[:, 1].min() - 1.6, 1.9),
                         np.arange(slab[:, 1].max() + 1.6, L[1] - 0.5, 1.9)])
    for y in gy:
        for x in gx:
            gxy.append((x, y))
    gas = np.array(gxy); Ng = len(gas)
    pos = np.vstack([slab, gas]); N = len(pos)
    T_cold, T_hot = 0.10, 0.80
    ebuf = np.concatenate([np.full(Ns, P.c * T_cold), np.full(Ng, P.c * T_hot)])
    vel = np.vstack([maxwell(Ns, T_cold, rng), maxwell(Ng, T_hot, rng)])
    vel -= vel.mean(0)
    sim = Sim(pos, vel, ebuf, L)
    d, r = sim._pairs_r()                              # stamp slab bonds (1st shell)
    for k in np.nonzero((r < 1.4) & (sim.I < Ns) & (sim.J < Ns))[0]:
        i, j = sim.I[k], sim.J[k]
        sim.bonds.add((i, j)); sim.bcount[i] += 1; sim.bcount[j] += 1
    n_upd = 2600
    rec = np.zeros((n_upd, 4))
    t0 = time.time()
    for k in range(n_upd):
        sim.step()
        gas_bonds = sum(1 for (i, j) in sim.bonds if i >= Ns or j >= Ns)
        rec[k] = (sim.ebuf[Ns:].mean() / P.c, sim.ebuf[:Ns].mean() / P.c,
                  gas_bonds, sim.etotal())
    E0 = rec[0, 3]; drift = np.abs(rec[:, 3] - E0).max()
    first = np.argmax(rec[:, 2] > 0) if (rec[:, 2] > 0).any() else -1
    cross = np.argmax(rec[:, 0] < P.T_high) if (rec[:, 0] < P.T_high).any() else -1
    print(f"[hotcold] Ns={Ns} Ng={Ng} first_gas_bond@{first} gasT<Th@{cross} "
          f"gas_bonds_end={int(rec[-1,2])} |dE|max={drift:.2e} ({time.time()-t0:.0f}s)")
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    t = np.arange(n_upd)
    ax[0].axhspan(P.T_low, P.T_high, color="0.9")
    ax[0].plot(t, rec[:, 0], "r", label="gas T_buf")
    ax[0].plot(t, rec[:, 1], "b", label="slab T_buf")
    ax[0].legend(); ax[0].set_ylabel("T_buf"); ax[0].set_title(
        "Hot gas vs cold bonded slab: NO flypaper until gas cools into window")
    ax[1].plot(t, rec[:, 2], "g")
    if first >= 0: ax[1].axvline(first, color="g", ls=":")
    if cross >= 0: ax[1].axvline(cross, color="r", ls=":")
    ax[1].set_ylabel("bonds touching gas"); ax[1].set_xlabel("update")
    ax[1].set_title(f"first gas bond @ upd {first}; gas enters window @ {cross}; ledger |dE| {drift:.1e}")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "hotcold.png"), dpi=110); plt.close(fig)

def stand_drscan():
    drs = [0.06, 0.12, 0.20, 0.30]
    res = []
    for dr in drs:
        bpp, reach, drift = stand_freeze(dr=dr, tag=f"freeze_dr{dr:.2f}",
                                         n_upd=1800, nx=15, ny=10, plot=False)
        res.append((dr, bpp, reach, drift))
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].plot([r[0] for r in res], [r[1] for r in res], "o-")
    ax[0].set_xlabel("dr"); ax[0].set_ylabel("final bonds/particle")
    ax[1].plot([r[0] for r in res], [r[2] if r[2] >= 0 else np.nan for r in res], "s-")
    ax[1].set_xlabel("dr"); ax[1].set_ylabel("updates to 1.5 bonds/prt")
    fig.suptitle("Formation window dr scan (freeze protocol)")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "drscan.png"), dpi=110); plt.close(fig)

def stand_pairstiff():
    dt = P.dt
    xs, ys = [], []
    for eB in [1, 3, 10, 30, 100, 300]:
        for al in [3.0, 4.6, 7.0, 10.0, 14.0]:
            k = 2 * eB * al * al
            x = dt * dt * k
            p1 = np.array([0.0, 0.0]); p2 = np.array([RMIN + 0.06, 0.0])
            v1 = np.zeros(2); v2 = np.zeros(2)
            def U(r): return morse_UF(np.array([r]), eB, al)[0][0]
            def F(r): return morse_UF(np.array([r]), eB, al)[1][0]
            E0 = U(p2[0] - p1[0])
            worst = 0.0; blown = False
            for _ in range(20000):
                r = p2[0] - p1[0]
                f = F(r)                               # φ=-dU/dr; on p2 (at +x): +φ
                v2[0] += f * dt; v1[0] -= f * dt
                p1[0] += v1[0] * dt; p2[0] += v2[0] * dt
                r = p2[0] - p1[0]
                if not (0.2 < r < 5.0): blown = True; break
                E = U(r) + 0.5 * (v1[0] ** 2 + v2[0] ** 2)
                worst = max(worst, abs(E - E0))
            ys.append(3.0 if blown else min(worst / eB, 3.0)); xs.append(x)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.loglog(xs, np.maximum(ys, 1e-12), "o")
    ax.axvline(0.04, color="r", ls="--", label="dt^2*2*eB*al^2 = 0.04")
    ax.set_xlabel("dt^2 * 2*eB*al^2"); ax.set_ylabel("max |dE| / eB (3.0 = blown)")
    ax.set_title("Bonded-pair stiffness budget: drift vs stiffness criterion")
    ax.legend(); fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pairstiff.png"), dpi=110); plt.close(fig)
    print("[pairstiff] done")

def stand_dispcap():
    """Displacement-per-step regimes vs energy drift.
    A: two-body head-on — exact per-collision |dE| vs closing displacement/step.
    B: NVE gas + buffers + exchange at speeds 0.8*cap for caps 0.025/0.0375/0.05
       sigma/step (+ thermal control), total-energy drift traces.
    Toy caveats: no velocity/force caps (engine clamps convert part of this
    into clamp losses); all-pairs each substep (no Verlet staleness) — this
    measures PURE collision-sampling error."""
    dt = P.dt

    def fullU(r):
        Uw, Fw = wall_UF(np.array([r])); Ua, Fa = attr_UF(np.array([r]))
        return Uw[0] + Ua[0], Fw[0] + Fa[0]

    # ---- A: head-on collision scan
    closing = np.linspace(0.012, 0.13, 31)
    err = np.zeros_like(closing); thru = np.zeros_like(closing, bool)
    for i, w in enumerate(closing):
        vrel = w / dt
        x1, x2 = 0.0, 2.6
        v1, v2 = +vrel / 2, -vrel / 2
        U0, _ = fullU(x2 - x1)
        E0 = 0.5 * (v1 * v1 + v2 * v2) + U0
        for _ in range(200000):
            r = x2 - x1
            if r <= 0.05:
                thru[i] = True; break
            _, f = fullU(r)                    # phi: force on p2 (at +x) = +phi
            v2 += f * dt; v1 -= f * dt
            x1 += v1 * dt; x2 += v2 * dt
            if x2 - x1 > 2.65 and v2 - v1 > 0:
                break
        U1, _ = fullU(max(x2 - x1, 0.05))
        E1 = 0.5 * (v1 * v1 + v2 * v2) + U1
        KE_rel = 0.25 * vrel * vrel
        err[i] = abs(E1 - E0) / KE_rel

    # ---- B: gas + buffers + exchange at 0.8*cap
    caps = [(0.0125, "control 0.0125"), (0.025, "cap 0.025"),
            (0.0375, "cap 0.0375"), (0.05, "cap 0.05")]
    traces = []
    for dmax, label in caps:
        rng = np.random.default_rng(11)
        pos, L = hex_lattice(15, 14, 1.7, jitter=0.05, rng=rng)   # rho ~ 0.40
        N = len(pos)
        v0 = 0.8 * dmax / dt
        ang = rng.uniform(0, 2 * np.pi, N)
        vel = v0 * np.stack([np.cos(ang), np.sin(ang)], 1)
        vel -= vel.mean(0)
        T = 0.5 * v0 * v0
        sim = Sim(pos, vel, np.full(N, P.c * T), L)                # s=0: hot
        E0 = sim.etotal(); KE0 = sim.ke()
        tr = np.zeros(500)
        for k in range(500):
            sim.step()
            tr[k] = (sim.etotal() - E0) / KE0
        slope = np.polyfit(np.arange(500), tr, 1)[0]
        traces.append((label, tr, slope))
        print(f"[dispcap gas {label}] v0={v0:.2f} rel_drift_end={tr[-1]:+.2e} "
              f"slope={slope:+.2e}/upd")

    fig, ax = plt.subplots(2, 1, figsize=(9, 8))
    ok = ~thru
    ax[0].semilogy(closing[ok], np.maximum(err[ok], 1e-9), "o-", label="|dE| / KE_rel")
    if thru.any():
        ax[0].semilogy(closing[thru], np.full(thru.sum(), 1.0), "rx", ms=10,
                       label="passed through")
    for x, c in [(0.05, "g"), (0.075, "orange"), (0.10, "r")]:
        ax[0].axvline(x, color=c, ls="--", alpha=0.7)
    ax[0].set_xlabel("closing displacement per step, sigma (head-on = 2*cap)")
    ax[0].set_ylabel("per-collision energy error / KE_rel")
    ax[0].set_title("A: two-body head-on; dashed = caps 0.025 / 0.0375 / 0.05")
    ax[0].legend()
    for label, tr, slope in traces:
        ax[1].plot(tr, label=f"{label} (slope {slope:+.1e}/upd)")
    ax[1].set_xlabel("update"); ax[1].set_ylabel("(E_total - E0) / KE0")
    ax[1].set_title("B: NVE gas + buffers + exchange at 0.8*cap speeds")
    ax[1].legend()
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "dispcap.png"), dpi=110)
    plt.close(fig)

def stand_dispcap2():
    """Refined head-on scan: PHASE-AVERAGED per-collision error.
    At fixed start distance the wall-crossing phase vs the step grid is
    deterministic -> single-run points scatter by luck (the 0.075 dip).
    Here: 33 start-offset phases per closing speed; report median + max."""
    dt = P.dt

    def fullU(r):
        Uw, Fw = wall_UF(np.array([r])); Ua, Fa = attr_UF(np.array([r]))
        return Uw[0] + Ua[0], Fw[0] + Fa[0]

    def one(vrel, gap):
        x1, x2 = 0.0, gap
        v1, v2 = +vrel / 2, -vrel / 2
        U0, _ = fullU(x2 - x1)
        E0 = 0.5 * (v1 * v1 + v2 * v2) + U0
        for _ in range(200000):
            r = x2 - x1
            if r <= 0.05:
                return np.nan
            _, f = fullU(r)
            v2 += f * dt; v1 -= f * dt
            x1 += v1 * dt; x2 += v2 * dt
            if x2 - x1 > gap + 0.05 and v2 - v1 > 0:
                break
        U1, _ = fullU(x2 - x1)
        E1 = 0.5 * (v1 * v1 + v2 * v2) + U1
        return abs(E1 - E0) / (0.25 * vrel * vrel)

    closings = np.concatenate([np.linspace(0.02, 0.09, 29),
                               np.linspace(0.095, 0.13, 8)])
    phases = np.linspace(0.0, 1.0, 33, endpoint=False)
    med = np.zeros_like(closings); mx = np.zeros_like(closings)
    for i, w in enumerate(closings):
        vals = np.array([one(w / dt, 2.6 + ph * w) for ph in phases])
        vals = vals[~np.isnan(vals)]
        med[i] = np.median(vals); mx[i] = vals.max()
        print(f"[dispcap2] closing={w:.4f}  median={med[i]:.3e}  max={mx[i]:.3e}")
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.semilogy(closings, med, "o-", label="median over 33 phases")
    ax.semilogy(closings, mx, "s--", color="0.5", label="max (envelope)")
    for cap, c in [(0.025, "g"), (0.0325, "c"), (0.035, "b"),
                   (0.0375, "orange"), (0.04, "m"), (0.05, "r")]:
        ax.axvline(2 * cap, color=c, ls=":", alpha=0.8, label=f"cap {cap}")
    ax.set_xlabel("closing displacement per step, sigma (head-on = 2*cap)")
    ax.set_ylabel("per-collision |dE| / KE_rel")
    ax.set_title("Phase-averaged head-on collision error (33 phases per point)")
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "dispcap2.png"), dpi=110)
    plt.close(fig)

def stand_dispcap3():
    """The 2D surface: error(w, KE/eps). Each slice fixes Pi2 = KE_rel/eps
    (collision heat in well depths) and scans w = closing displacement/step;
    v = 2*sqrt(Pi2) (toy units), dt = w/v per point. Engine points (from
    substances.json + physics_config): Solid Pi2~11 @ w=0.05; H ~224 @ 0.05;
    CH4 ~530 @ 0.034; Water ~1130 @ 0.040."""
    def fullU(r):
        Uw, Fw = wall_UF(np.array([r])); Ua, Fa = attr_UF(np.array([r]))
        return Uw[0] + Ua[0], Fw[0] + Fa[0]

    def one(vrel, dt, gap):
        x1, x2 = 0.0, gap
        v1, v2 = +vrel / 2, -vrel / 2
        U0, _ = fullU(x2 - x1)
        E0 = 0.5 * (v1 * v1 + v2 * v2) + U0
        for _ in range(400000):
            r = x2 - x1
            if r <= 0.05:
                return np.nan
            _, f = fullU(r)
            v2 += f * dt; v1 -= f * dt
            x1 += v1 * dt; x2 += v2 * dt
            if x2 - x1 > gap + 0.05 and v2 - v1 > 0:
                break
        U1, _ = fullU(x2 - x1)
        E1 = 0.5 * (v1 * v1 + v2 * v2) + U1
        return abs(E1 - E0) / (0.25 * vrel * vrel)

    ws = np.concatenate([np.linspace(0.02, 0.09, 15), [0.10, 0.11, 0.12, 0.13]])
    phases = np.linspace(0.0, 1.0, 33, endpoint=False)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for Pi2, col in [(8, "#2a78d6"), (32, "#1baf7a"), (128, "#eda100"),
                     (1024, "#e34948")]:
        vrel = 2.0 * np.sqrt(Pi2)
        med = np.zeros_like(ws)
        for i, w in enumerate(ws):
            dt = w / vrel
            vals = np.array([one(vrel, dt, 2.6 + ph * w) for ph in phases])
            vals = vals[~np.isnan(vals)]
            med[i] = np.median(vals)
        print(f"[dispcap3 Pi2={Pi2:5d}] " +
              " ".join(f"{w:.3f}:{m:.1e}" for w, m in zip(ws[::3], med[::3])))
        ax.semilogy(ws, np.maximum(med, 1e-10), "o-", color=col, ms=3,
                    label=f"KE/eps = {Pi2}")
    for x, c in [(0.05, "g"), (0.075, "orange"), (0.10, "r")]:
        ax.axvline(x, color=c, ls=":", alpha=0.6)
    ax.set_xlabel("closing displacement per step, sigma")
    ax.set_ylabel("median per-collision |dE| / KE_rel")
    ax.set_title("Error surface slices: does collision heat (KE/eps) move the knee?")
    ax.legend()
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "dispcap3.png"), dpi=110)
    plt.close(fig)

def stand_dispcap4():
    """Shelf robustness: is the ragged 0.02-0.06 shelf initial-data noise or
    structure? 257 phases x 3 start gaps = 771 configs per point (vectorized
    over phases); report min/median/max envelope."""
    dt = P.dt

    def batch(vrel, gap, phases):
        n = len(phases)
        x1 = np.zeros(n); x2 = gap + phases * (vrel * dt)
        v1 = np.full(n, +vrel / 2); v2 = np.full(n, -vrel / 2)
        Uw, Fw = wall_UF(x2 - x1); Ua, Fa = attr_UF(x2 - x1)
        E0 = 0.5 * (v1 * v1 + v2 * v2) + Uw + Ua
        res = np.full(n, np.nan)
        act = np.ones(n, bool)
        lim = x2.copy() + 0.05
        for _ in range(400000):
            if not act.any():
                break
            r = x2 - x1
            Uw, Fw = wall_UF(r); Ua, Fa = attr_UF(r)
            f = (Fw + Fa) * act
            v2 += f * dt; v1 -= f * dt
            x1 += v1 * dt * act; x2 += v2 * dt * act
            r = x2 - x1
            done = act & (r > lim) & (v2 - v1 > 0)
            if done.any():
                Uw2, _ = wall_UF(r[done]); Ua2, _ = attr_UF(r[done])
                E1 = 0.5 * (v1[done] ** 2 + v2[done] ** 2) + Uw2 + Ua2
                res[done] = np.abs(E1 - E0[done]) / (0.25 * vrel * vrel)
                act &= ~done
        return res

    ws = np.linspace(0.02, 0.075, 23)
    phases = np.linspace(0.0, 1.0, 257, endpoint=False)
    lo = np.zeros_like(ws); md = np.zeros_like(ws); hi = np.zeros_like(ws)
    for i, w in enumerate(ws):
        vals = np.concatenate([batch(w / dt, g, phases)
                               for g in (2.6, 2.83, 3.07)])
        vals = vals[~np.isnan(vals)]
        lo[i], md[i], hi[i] = vals.min(), np.median(vals), vals.max()
        print(f"[dispcap4] w={w:.4f} min={lo[i]:.2e} med={md[i]:.2e} max={hi[i]:.2e}")
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.fill_between(ws, np.maximum(lo, 1e-10), hi, alpha=0.25, color="#2a78d6",
                    label="min..max over 771 configs")
    ax.semilogy(ws, md, "o-", color="#2a78d6", ms=3, label="median")
    ax.axvline(0.05, color="g", ls=":"); ax.axvline(0.06, color="orange", ls=":")
    ax.set_yscale("log")
    ax.set_xlabel("closing displacement per step, sigma")
    ax.set_ylabel("per-collision |dE| / KE_rel")
    ax.set_title("Shelf robustness: 257 phases x 3 start gaps per point")
    ax.legend()
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "dispcap4.png"), dpi=110)
    plt.close(fig)

def stand_driftlaw():
    """Is long-run drift linear (bias) or sqrt (random walk)? Pure NVE gas
    (no buffers machinery: exchange/latch/form/rup off), three speed regimes,
    4000 updates; fit dE = b*t and dE = s*sqrt(t), compare residuals."""
    for v0 in [1.25, 2.5, 5.0]:
        rng = np.random.default_rng(21)
        pos, L = hex_lattice(15, 14, 1.7, jitter=0.05, rng=rng)
        N = len(pos)
        ang = rng.uniform(0, 2 * np.pi, N)
        vel = v0 * np.stack([np.cos(ang), np.sin(ang)], 1)
        vel -= vel.mean(0)
        sim = Sim(pos, vel, np.full(N, P.c * 0.5 * v0 * v0), L)
        E0 = sim.etotal(); KE0 = sim.ke()
        n_upd = 4000
        tr = np.zeros(n_upd)
        for k in range(n_upd):
            sim.step(do_ex=0, do_latch=0, do_form=0, do_rup=0)
            tr[k] = (sim.etotal() - E0) / KE0
        t = np.arange(1, n_upd + 1, dtype=float)
        b = (tr * t).sum() / (t * t).sum()
        s = (tr * np.sqrt(t)).sum() / t.sum()
        r_lin = np.sqrt(((tr - b * t) ** 2).mean())
        r_sqr = np.sqrt(((tr - s * np.sqrt(t)) ** 2).mean())
        save_data(f"driftlaw_v{v0:g}", trace=tr, v0=np.array([v0]),
                  KE0=np.array([KE0]), E0=np.array([E0]))
        print(f"[driftlaw v0={v0:4.2f}] end={tr[-1]:+.2e} b={b:+.2e}/upd "
              f"s={s:+.2e}/sqrt(upd) resid lin={r_lin:.1e} sqrt={r_sqr:.1e} "
              f"-> {'LINEAR (bias)' if r_lin < r_sqr else 'SQRT (walk)'}")

def stand_dragexchange(n_upd=2500):
    """Drag formulation vs the impulse exchange (drag_stand_plan.md).
    Hot gas, one seed; schemes {impulse, drag_est, drag_trap} x beta grid;
    metric = ledger slope of (etotal-E0)/KE0. Plus: trap micro-exactness,
    relaxation k and stationary share at beta=0.5 (physics equivalence)."""
    def make(beta):
        rng = np.random.default_rng(11)
        pos, L = hex_lattice(15, 14, 1.7, jitter=0.05, rng=rng)
        N = len(pos)
        v0 = 5.0
        ang = rng.uniform(0, 2 * np.pi, N)
        vel = v0 * np.stack([np.cos(ang), np.sin(ang)], 1)
        vel -= vel.mean(0)
        T = 0.5 * v0 * v0
        p = P()
        p.beta_ex = beta
        return Sim(pos, vel, np.full(N, P.c * T), L, p)

    # micro: trap bookkeeping exactness — one approaching pair, one update;
    # the beta=0 run isolates the integrator's own ledger noise, so the
    # difference is the bookkeeping error of the drag charge.
    def micro(beta):
        simm = Sim(np.array([[10.0, 10.0], [11.3, 10.0]]),
                   np.array([[0.5, 0.0], [-0.5, 0.0]]),
                   np.array([2.0, 2.0]), np.array([50.0, 50.0]))
        E0 = simm.etotal()
        simm.step_drag(beta, "trap")
        return simm.etotal() - E0, simm.drag_slip
    d0, _ = micro(0.0)
    d5, sl = micro(0.5)
    print(f"[drag micro trap] ledger dE: beta=0 {d0:+.3e} (integrator noise), "
          f"beta=0.5 {d5:+.3e} (bookkeeping excess {d5-d0:+.1e}, slip {sl:.1e})")

    print(f"  {'scheme':10s} {'beta':>5s} {'slope rel/upd':>14s} "
          f"{'end drift':>10s} {'oscRMS':>8s} {'share':>6s} {'slip':>8s}")
    slopes = {}
    for scheme in ("impulse", "drag_est", "drag_trap"):
        for beta in (0.25, 0.5, 1.0):
            sim = make(beta)
            E0 = sim.etotal(); KE0 = sim.ke()
            tr = np.zeros(n_upd)
            for k in range(n_upd):
                if scheme == "impulse":
                    sim.step()
                else:
                    sim.step_drag(beta, scheme.split("_")[1])
                tr[k] = (sim.etotal() - E0) / KE0
            t = np.arange(1, n_upd + 1, dtype=float)
            b = ((tr - tr.mean()) * (t - t.mean())).sum() \
                / ((t - t.mean()) ** 2).sum()
            rms = np.sqrt(((tr - (tr.mean() + b * (t - t.mean()))) ** 2).mean())
            share = sim.ebuf.sum() / (sim.ke() + sim.ebuf.sum())
            slopes[(scheme, beta)] = b
            save_data(f"drag_{scheme}_b{beta:g}", trace=tr,
                      KE0=np.array([KE0]))
            print(f"  {scheme:10s} {beta:5.2f} {b:+14.3e} {tr[-1]:+10.2e} "
                  f"{rms:8.1e} {share:6.3f} {sim.drag_slip:8.1e}")
    for beta in (0.25, 0.5, 1.0):
        i = slopes[("impulse", beta)]
        print(f"  INFO beta={beta:4.2f}: est/impulse = "
              f"{slopes[('drag_est', beta)] / i:+.2f}x, "
              f"trap/impulse = {slopes[('drag_trap', beta)] / i:+.2f}x")
    # relaxation k at beta=0.5 per scheme: hot-seed buffers x50, log-linear fit
    for scheme in ("impulse", "drag_est", "drag_trap"):
        sim = make(0.5)
        sim.ebuf *= 5.0
        e_curve = []
        for t_ in range(100):
            e_curve.append(sim.ebuf.sum())
            for _ in range(10):
                if scheme == "impulse":
                    sim.step()
                else:
                    sim.step_drag(0.5, scheme.split("_")[1])
        e_inf = np.mean(e_curve[-15:])
        ks = []
        for t_ in range(60):
            ex0 = e_curve[t_] - e_inf; ex1 = e_curve[t_ + 1] - e_inf
            if ex0 > 0 and ex1 > 0 and ex0 > 0.1 * (e_curve[0] - e_inf):
                ks.append(np.log(ex0 / ex1) / 10.0)
        k = np.mean(ks) if len(ks) >= 3 else 0.0
        print(f"  INFO relax {scheme:10s}: k={k:.5f}/upd "
              f"tau={1/k if k > 0 else -1:.0f} (fit n={len(ks)})")

def stand_laexchange(n_upd=1200):
    """SHORT class test: Lowe-Andersen (fluctuation-dissipation family) vs the
    impulse scheme's recorded reference on the SAME scene/seed. Verdict gate:
    the ledger slope must drop to the NVE noise band (<= few e-6/upd) if the
    sign-rule correlation is indeed the pump."""
    REF = {0.25: 1.375e-5, 0.5: 3.500e-5, 1.0: 6.340e-5}   # impulse, drag stand
    def make(beta):
        rng = np.random.default_rng(11)
        pos, L = hex_lattice(15, 14, 1.7, jitter=0.05, rng=rng)
        N = len(pos)
        v0 = 5.0
        ang = rng.uniform(0, 2 * np.pi, N)
        vel = v0 * np.stack([np.cos(ang), np.sin(ang)], 1)
        vel -= vel.mean(0)
        p = P(); p.beta_ex = beta
        return Sim(pos, vel, np.full(N, P.c * 0.5 * v0 * v0), L, p)

    print(f"  {'beta':>5s} {'slope rel/upd':>14s} {'impulse ref':>12s} "
          f"{'ratio':>7s} {'share':>6s} {'skips':>6s}")
    for beta in (0.25, 0.5, 1.0):
        sim = make(beta)
        rng = np.random.default_rng(77)
        E0 = sim.etotal(); KE0 = sim.ke()
        tr = np.zeros(n_upd)
        for k in range(n_upd):
            sim.step_la(beta, rng)
            tr[k] = (sim.etotal() - E0) / KE0
        t = np.arange(1, n_upd + 1, dtype=float)
        b = ((tr - tr.mean()) * (t - t.mean())).sum() / ((t - t.mean()) ** 2).sum()
        share = sim.ebuf.sum() / (sim.ke() + sim.ebuf.sum())
        save_data(f"la_b{beta:g}", trace=tr, KE0=np.array([KE0]))
        print(f"  {beta:5.2f} {b:+14.3e} {REF[beta]:12.3e} "
              f"{b / REF[beta]:+7.2f} {share:6.3f} {sim.la_skips:6d}")
    # relaxation strength at beta=0.5 (comparability map vs impulse k=0.067)
    sim = make(0.5); rng = np.random.default_rng(77)
    sim.ebuf *= 5.0
    e_curve = []
    for t_ in range(60):
        e_curve.append(sim.ebuf.sum())
        for _ in range(10):
            sim.step_la(0.5, rng)
    e_inf = np.mean(e_curve[-10:])
    ks = []
    for t_ in range(40):
        ex0 = e_curve[t_] - e_inf; ex1 = e_curve[t_ + 1] - e_inf
        if ex0 > 0 and ex1 > 0 and ex0 > 0.1 * (e_curve[0] - e_inf):
            ks.append(np.log(ex0 / ex1) / 10.0)
    k = np.mean(ks) if len(ks) >= 3 else 0.0
    print(f"  INFO relax LA beta=0.5: k={k:.5f}/upd (impulse ref 0.0667) "
          f"(fit n={len(ks)})")

def stand_micro():
    """Two-particle exact transaction checks: exchange / formation / latch."""
    L = np.array([50.0, 50.0])
    # exchange: approaching pair in contact
    pos = np.array([[10.0, 10.0], [11.3, 10.0]])
    vel = np.array([[0.5, 0.0], [-0.5, 0.0]])
    sim = Sim(pos, vel, np.array([2.0, 2.0]), L)
    E0 = sim.ke() + sim.ebuf.sum()
    sim.exchange()
    E1 = sim.ke() + sim.ebuf.sum()
    print(f"[micro exchange] dE={E1-E0:+.3e}")
    # exchange repeated with random states
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(200):
        pos = np.array([[10.0, 10.0], [10.0 + 1.2 + 0.3 * rng.random(), 10.0]])
        vel = rng.normal(0, 0.7, (2, 2))
        sim = Sim(pos, vel, rng.random(2) * 4, L)
        E0 = sim.ke() + sim.ebuf.sum()
        sim.exchange()
        worst = max(worst, abs(sim.ke() + sim.ebuf.sum() - E0))
    print(f"[micro exchange x200] worst dE={worst:.3e}")
    # formation
    pos = np.array([[10.0, 10.0], [10.0 + RMIN + 0.03, 10.0]])
    sim = Sim(pos, np.zeros((2, 2)), np.array([2.0, 2.0]), L)
    E0 = sim.etotal(); sim.formation(); E1 = sim.etotal()
    print(f"[micro formation] dE={E1-E0:+.3e} bonds={len(sim.bonds)}")
    # latch: heat buffer of one particle, latch s
    sim.ebuf[0] += 1.5
    E0 = sim.etotal(); sim.latch_s(); E1 = sim.etotal()
    print(f"[micro latch] dE={E1-E0:+.3e}")
    # rupture: stretch the bonded pair and pull
    sim.vel[1, 0] = 1.5
    E0 = sim.etotal(); sim.rupture(); E1 = sim.etotal()
    print(f"[micro rupture] dE={E1-E0:+.3e} bonds={len(sim.bonds)}")

def stand_debug2():
    """(1) exactness of one vectorized exchange on N=210; (2) component traces."""
    rng = np.random.default_rng(1)
    pos, L = hex_lattice(15, 14, 1.25, jitter=0.04, rng=rng)
    N = len(pos)
    sim = Sim(pos, maxwell(N, 0.40, rng), np.full(N, P.c * 0.40), L)
    for _ in range(20):                      # thermalize a bit (NVE only)
        sim.step(do_ex=0, do_latch=0, do_form=0, do_rup=0)
    E0 = sim.ke() + sim.ebuf.sum()
    sim.exchange()
    print(f"[debug2 one-exchange] dE={sim.ke()+sim.ebuf.sum()-E0:+.3e}")
    for mode, kw in [("nve", dict(do_ex=0, do_latch=0, do_form=0, do_rup=0)),
                     ("ex",  dict(do_ex=1, do_latch=0, do_form=0, do_rup=0))]:
        rng = np.random.default_rng(1)
        pos, L = hex_lattice(15, 14, 1.25, jitter=0.04, rng=rng)
        sim = Sim(pos, maxwell(N, 0.40, rng), np.full(N, P.c * 0.40), L)
        E0 = sim.etotal()
        print(f"--- {mode}: upd  dE      KE      U       Ebuf    vmax   rmin")
        for k in range(300):
            sim.step(**kw)
            if (k + 1) % 50 == 0:
                d, r = sim._pairs_r()
                print(f"    {k+1:4d} {sim.etotal()-E0:+8.3f} {sim.ke():7.1f} "
                      f"{sim.upot():8.1f} {sim.ebuf.sum():7.1f} "
                      f"{np.abs(sim.vel).max():5.2f} {r.min():.3f}")

def stand_debug():
    """Binary-search the ledger leak: enable head phases one by one."""
    modes = [("nve",   dict(do_ex=0, do_latch=0, do_form=0, do_rup=0)),
             ("ex",    dict(do_ex=1, do_latch=0, do_form=0, do_rup=0)),
             ("latch", dict(do_ex=1, do_latch=1, do_form=0, do_rup=0)),
             ("form",  dict(do_ex=1, do_latch=1, do_form=1, do_rup=0)),
             ("full",  dict(do_ex=1, do_latch=1, do_form=1, do_rup=1))]
    for name, kw in modes:
        rng = np.random.default_rng(1)
        pos, L = hex_lattice(15, 14, 1.25, jitter=0.04, rng=rng)
        N = len(pos)
        sim = Sim(pos, maxwell(N, 0.40, rng), np.full(N, P.c * 0.40), L)
        E0 = sim.etotal(); worst = 0.0
        for k in range(300):
            sim.step(**kw)
            worst = max(worst, abs(sim.etotal() - E0))
        print(f"[debug {name:6s}] max|dE|={worst:.4e}  bonds={len(sim.bonds)}")

ALL = {"ledger": stand_ledger, "freeze": stand_freeze, "hotcold": stand_hotcold,
       "drscan": stand_drscan, "pairstiff": stand_pairstiff, "debug": stand_debug,
       "micro": stand_micro, "dispcap": stand_dispcap, "dispcap2": stand_dispcap2,
       "dispcap3": stand_dispcap3, "dispcap4": stand_dispcap4,
       "driftlaw": stand_driftlaw, "dragexchange": stand_dragexchange,
       "laexchange": stand_laexchange}

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "all":
        stand_pairstiff(); stand_ledger(); stand_freeze(); stand_hotcold(); stand_drscan()
    else:
        ALL[which]()
    print("output ->", OUT)
