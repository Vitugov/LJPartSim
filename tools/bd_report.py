# bd_report.py — offline re-analysis of bonddrift meter files (schema 2).
# Recomputes the closed NVE drift Delta(E_total) - Delta(sources) per leg,
# normalizes to %kick/360k (the stand's convention), decomposes the drift by
# meter column (kin / e_buf / u_lj / chem) and prints half-window slopes
# (stationarity). Runs on existing test_out/bd_<leg>_meter.txt — no GPU.
#
# Usage: python tools/bd_report.py [dump_dir] [leg_substr,leg_substr,...]

import glob
import os
import sys

Q = 1.0 / 16777216.0     # 2^-24
EBQ = 1.0 / 128.0        # e_buf native 2^-7

# column indices in the "W; ..." line (after the W token)
COLS = {
    "update": 0, "layer": 1, "n_mol": 9,
    "kin": 15, "rot": 16, "e_buf": 17, "chem": 18, "u_ext": 19, "u_lj": 20,
    "u_grav": 21, "u_coul": 22,
    "w_thermo": 25, "w_hand": 26, "w_mech": 27, "de_tun": 28, "shortfall": 29,
}
STOCK_Q = ["kin", "rot", "chem", "u_ext", "u_lj", "u_grav", "u_coul"]
SRC_Q = ["w_thermo", "w_hand", "w_mech", "de_tun", "shortfall"]


def load(path):
    recs = []
    with open(path) as f:
        for line in f:
            if not line.startswith("W; "):
                continue
            v = [int(t) for t in line[2:].split(";")]
            if v[COLS["layer"]] != 0:
                continue
            recs.append(v)
    return recs


def e_total(r):
    return sum(r[COLS[c]] for c in STOCK_Q) * Q + r[COLS["e_buf"]] * EBQ


def sources(r):
    return sum(r[COLS[c]] for c in SRC_Q) * Q


def closed(recs, i0, i1):
    return (e_total(recs[i1]) - e_total(recs[i0])) \
         - (sources(recs[i1]) - sources(recs[i0]))


def leg_v0(tag):
    if tag.startswith(("v0_", "vq_", "x0_", "d1_", "micro_", "bis")):
        return 0.0
    return 8.0 if "hot" in tag else 2.0


def leg_mass(tag):
    return 1.0 if tag.startswith("ctrl_m1") else 12.0


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "x64/Release/test_out"
    filt = sys.argv[2].split(",") if len(sys.argv) > 2 else None
    print(f"{'leg':<16} {'upd':>6} {'drift_u':>9} {'%k/360k':>9} "
          f"{'h1':>8} {'h2':>8}  {'dKin':>9} {'dEbuf':>9} {'dUlj':>9} {'dRot':>8}")
    for p in sorted(glob.glob(os.path.join(d, "bd_*_meter.txt"))):
        tag = os.path.basename(p)[3:-10]
        if filt and not any(s in tag for s in filt):
            continue
        recs = load(p)
        if len(recs) < 3:
            print(f"{tag:<16}   (too few records)")
            continue
        n = len(recs)
        upd = recs[-1][COLS["update"]] - recs[0][COLS["update"]]
        drift = closed(recs, 0, n - 1)
        mid = n // 2
        updh1 = recs[mid][COLS["update"]] - recs[0][COLS["update"]]
        updh2 = recs[-1][COLS["update"]] - recs[mid][COLS["update"]]
        h1 = closed(recs, 0, mid) / updh1 if updh1 else 0.0
        h2 = closed(recs, mid, n - 1) / updh2 if updh2 else 0.0
        nm = recs[0][COLS["n_mol"]]
        ek = 0.5 * leg_mass(tag) * leg_v0(tag) ** 2 * nm
        pk360 = 100.0 * drift / ek * 360000.0 / upd if ek > 0 else float("nan")
        dkin = (recs[-1][COLS["kin"]] - recs[0][COLS["kin"]]) * Q
        debuf = (recs[-1][COLS["e_buf"]] - recs[0][COLS["e_buf"]]) * EBQ
        dulj = (recs[-1][COLS["u_lj"]] - recs[0][COLS["u_lj"]]) * Q
        drot = (recs[-1][COLS["rot"]] - recs[0][COLS["rot"]]) * Q
        pk = f"{pk360:+9.1f}" if ek > 0 else "      n/a"
        print(f"{tag:<16} {upd:>6} {drift:>+9.2f} {pk} "
              f"{h1:>+8.5f} {h2:>+8.5f}  {dkin:>+9.2f} {debuf:>+9.2f} "
              f"{dulj:>+9.2f} {drot:>+8.2f}")


if __name__ == "__main__":
    main()
