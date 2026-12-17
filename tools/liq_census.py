# liq_census.py — Zond №1 of the drift hunt (handoff №3 §2): re-read the
# persistent liq coordinate from LBND v2 bond-catalog dumps. In a COLD world
# (e far below the melt window, f(e) = 0) liq must be identically zero for
# every molecule; any nonzero quantum is unbooked weight motion caught red-
# handed (the (1-liq) machinery, suspect #1).
#
# Usage: python tools/liq_census.py [dump_dir]
# Scans bd_*_{0,1}.lbnd pairs and prints per-leg nonzero counts / max / sum.

import glob
import os
import struct
import sys

ROW_SLOTS = 12


def read_lbnd(path):
    """Return list of (mol_count, liq_list) per domain."""
    out = []
    with open(path, "rb") as f:
        magic, version, dc = struct.unpack("<iii", f.read(12))
        if magic != 0x444E424C or version != 2:
            raise ValueError(f"{path}: bad header magic={magic:#x} v={version}")
        for _ in range(dc):
            ox, oy, mol_count = struct.unpack("<iiI", f.read(12))
            if mol_count == 0:
                out.append((0, []))
                continue
            f.read(4 * mol_count)                       # bond_tag
            liq = struct.unpack(f"<{mol_count}H", f.read(2 * mol_count))
            f.read(4 * mol_count)                       # mol_to_sites
            (total_rows,) = struct.unpack("<I", f.read(4))
            if total_rows:
                f.read(4 * total_rows)                  # site_to_mol
                f.read(1 * total_rows)                  # partner_count
                f.read(4 * total_rows * ROW_SLOTS)      # partner_tag
                f.read(1 * total_rows * ROW_SLOTS)      # partner_ord
            out.append((mol_count, list(liq)))
    return out


def census(path):
    doms = read_lbnd(path)
    n = nz = mx = s = 0
    for mol_count, liq in doms:
        n += mol_count
        for v in liq:
            if v:
                nz += 1
                s += v
                if v > mx:
                    mx = v
    return n, nz, mx, s


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "x64/Release/test_out"
    legs = sorted(
        os.path.basename(p)[3:-7]
        for p in glob.glob(os.path.join(d, "bd_*_1.lbnd"))
    )
    print(f"{'leg':<16} {'mols':>5}  {'nz0':>5} {'max0':>6} {'sum0':>8}   "
          f"{'nz1':>5} {'max1':>6} {'sum1':>8}")
    dirty = []
    for leg in legs:
        p0 = os.path.join(d, f"bd_{leg}_0.lbnd")
        p1 = os.path.join(d, f"bd_{leg}_1.lbnd")
        n0 = nz0 = mx0 = s0 = 0
        if os.path.exists(p0):
            n0, nz0, mx0, s0 = census(p0)
        n1, nz1, mx1, s1 = census(p1)
        print(f"{leg:<16} {n1:>5}  {nz0:>5} {mx0:>6} {s0:>8}   "
              f"{nz1:>5} {mx1:>6} {s1:>8}")
        if nz0 or nz1:
            dirty.append(leg)
    print()
    if dirty:
        print(f"NONZERO liq in {len(dirty)} legs: {', '.join(dirty)}")
    else:
        print("liq identically ZERO everywhere — suspect #1 (weight machinery) "
              "has no unbooked motion in these stands.")


if __name__ == "__main__":
    main()
