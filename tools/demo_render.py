#!/usr/bin/env python3
"""Offline renderer for the showcase demo recordings (SimTests.exe demo ...).

Reads the LMOL v3 (molecules) and LBND v2 (bond rows) frame dumps written by
`demo_test.cu` and renders either a contact sheet (the owner's eyes gate) or the
full frame sequence of a clip.

  demo_render.py sheet  <rundir> <out.png> [--cols 8] [--branches slow,quench]
  demo_render.py frames <rundir> <outdir>  [--branches slow,quench] [--dpi 100]

<rundir> holds one directory per branch with fNNNNN.lmol / fNNNNN.lbnd and a
timeline.csv (frame, update, phase). Colour = the molecule's energy buffer
(temperature proxy), bonds are drawn as thin segments between partners.
"""
import argparse
import csv
import os
import struct
import sys

import numpy as np

DOMAIN = 75.0
ROW_SLOTS = 12
E_QUANTUM = 1.0 / 128.0   # e_buf native 2^-7 (CLAUDE.md, energymeter)


# ---------------------------------------------------------------------------
# dump readers
# ---------------------------------------------------------------------------
def _read(f, dtype, count):
    arr = np.frombuffer(f.read(int(count) * np.dtype(dtype).itemsize), dtype=dtype)
    if arr.size != count:
        raise IOError("short read")
    return arr


def load_lmol(path):
    """-> dict(pos=(N,2) world coords, type=(N,), e_int=(N,), dom=(N,) domain index)"""
    with open(path, "rb") as f:
        magic, version, dc = struct.unpack("<iii", f.read(12))
        if magic != 0x4C4F4D4C or version != 3:
            raise IOError(f"{path}: not LMOL v3")
        pos, typ, eint, dom = [], [], [], []
        for d in range(dc):
            ox, oy, count = struct.unpack("<iiI", f.read(12))
            if count == 0:
                continue
            p = _read(f, "<f4", 2 * count).reshape(count, 2).astype(np.float64)
            _read(f, "<f4", 2 * count)            # vel
            t = _read(f, "<u2", count)
            _read(f, "<u4", count)                # orient
            _read(f, "<u4", count)                # angvel
            _read(f, "<u1", count)                # lambda
            _read(f, "<u2", count)                # tracked
            e = _read(f, "<u4", count)
            p = p + np.array([ox * DOMAIN, oy * DOMAIN])
            pos.append(p); typ.append(t); eint.append(e); dom.append(np.full(count, d, np.int32))
    if not pos:
        z = np.zeros((0, 2))
        return dict(pos=z, type=np.zeros(0, np.uint16), e_int=np.zeros(0, np.uint32), dom=np.zeros(0, np.int32))
    return dict(pos=np.concatenate(pos), type=np.concatenate(typ),
                e_int=np.concatenate(eint), dom=np.concatenate(dom))


def load_lbnd_segments(path, mol):
    """-> (M,2,2) array of bond segments in world coords (each bond once).

    The LBND domains are index-aligned with the LMOL domains of the same
    snapshot (bondphys_test.cu relies on this), so molecule i of domain d in
    LBND is molecule i of domain d in LMOL.
    """
    with open(path, "rb") as f:
        magic, version, dc = struct.unpack("<iii", f.read(12))
        if magic != 0x444E424C or version != 2:
            raise IOError(f"{path}: not LBND v2")
        # per-domain start offsets into the flat LMOL arrays
        dom_start = {}
        acc = 0
        for d in np.unique(mol["dom"]):
            dom_start[int(d)] = acc
            acc += int((mol["dom"] == d).sum())
        tag_to_idx = {}
        rows = []   # (global mol idx, partner tags list)
        for d in range(dc):
            ox, oy, mol_count = struct.unpack("<iiI", f.read(12))
            if mol_count == 0:
                continue
            tags = _read(f, "<u4", mol_count)
            _read(f, "<u2", mol_count)                                   # liq
            m2s = _read(f, "<u2", 2 * mol_count).reshape(mol_count, 2)   # {first row, sites}
            (total_rows,) = struct.unpack("<I", f.read(4))
            if total_rows == 0:
                base = dom_start.get(d, None)
                if base is not None:
                    for i in range(mol_count):
                        tag_to_idx[int(tags[i])] = base + i
                continue
            _read(f, "<u2", 2 * total_rows)                              # site_to_mol
            pcount = _read(f, "<u1", total_rows)
            ptag = _read(f, "<u4", total_rows * ROW_SLOTS).reshape(total_rows, ROW_SLOTS)
            _read(f, "<u1", total_rows * ROW_SLOTS)                      # partner_ord
            base = dom_start.get(d, None)
            if base is None:
                continue
            for i in range(mol_count):
                gi = base + i
                tag_to_idx[int(tags[i])] = gi
                first, nsites = int(m2s[i, 0]), int(m2s[i, 1])
                partners = []
                for k in range(nsites):
                    r = first + k
                    c = int(pcount[r])
                    if c:
                        partners.extend(int(x) for x in ptag[r, :c])
                if partners:
                    rows.append((gi, int(tags[i]), partners))
    segs = []
    pos = mol["pos"]
    typ = mol["type"]
    for gi, mytag, partners in rows:
        if typ[gi] == WALL_TYPE:    # the vessel's birth bonds are not the subject
            continue
        for pt in partners:
            j = tag_to_idx.get(pt)
            if j is None or j == gi or typ[j] == WALL_TYPE:
                continue
            if mytag < pt:          # draw each bond once
                segs.append((pos[gi], pos[j]))
    if not segs:
        return np.zeros((0, 2, 2))
    return np.array(segs)


def load_timeline(branch_dir):
    rows = []
    with open(os.path.join(branch_dir, "timeline.csv"), newline="") as f:
        for r in csv.DictReader(f):
            rows.append((int(r["frame"]), int(r["update"]), r["phase"]))
    return rows


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------
HEAT_C = float(os.environ.get("DEMO_C", "8"))   # catalog heat capacity (bondphys gas 8, bondbody material 10)


def temperature(mol, c=None):
    """Buffer temperature proxy T = E_buf / c in catalog units."""
    return mol["e_int"].astype(np.float64) * E_QUANTUM / (HEAT_C if c is None else c)


WALL_TYPE = 1   # demo catalogs put the vessel material at type 1
R_EQ = 1.1224620483093730 * 3.0   # LJ equilibrium distance of the demo gas (σ = 3)


def psi6(pos, r_cut=1.35 * R_EQ, chunk=1000):
    """Local hexatic order |ψ6| per molecule (0 = disordered, 1 = perfect hex)
    and the neighbour count within r_cut. Brute force in row chunks (10k ok)."""
    n = pos.shape[0]
    out = np.zeros(n)
    cnt = np.zeros(n, np.int32)
    for a in range(0, n, chunk):
        b = min(n, a + chunk)
        dx = pos[a:b, 0][:, None] - pos[None, :, 0]
        dy = pos[a:b, 1][:, None] - pos[None, :, 1]
        r2 = dx * dx + dy * dy
        ii, jj = np.nonzero((r2 < r_cut * r_cut) & (r2 > 1e-6))
        ang = np.arctan2(dy[ii, jj], dx[ii, jj])      # neighbour pairs only
        c = np.bincount(ii, minlength=b - a)
        zr = np.bincount(ii, weights=np.cos(6.0 * ang), minlength=b - a)
        zi = np.bincount(ii, weights=np.sin(6.0 * ang), minlength=b - a)
        cnt[a:b] = c
        out[a:b] = np.where(c > 0, np.hypot(zr, zi) / np.maximum(c, 1), 0.0)
    return out, cnt


def order_stats(mol):
    """Fraction of gas molecules sitting in a good hex environment (|ψ6| > 0.8
    with 5..6 neighbours) — the one-number crystal quality for the sheet titles."""
    gas = mol["type"] != WALL_TYPE
    p, c = psi6(mol["pos"][gas])
    good = (p > 0.8) & (c >= 5) & (c <= 6)
    return float(good.mean()) if good.size else 0.0, p, c


def draw_frame(ax, mol, segs, view, tmax, title=None, dot=6.0, color="temp", cx=0.0, cy=0.0):
    import matplotlib.cm as cm
    ax.set_facecolor("#0b0e14")
    gas = mol["type"] != WALL_TYPE
    wall = ~gas
    if segs.shape[0]:
        from matplotlib.collections import LineCollection
        lc = LineCollection(segs, colors="#9fd3ff", linewidths=0.6, alpha=0.9, zorder=1)
        ax.add_collection(lc)
    pos = mol["pos"]
    if wall.any():
        ax.scatter(pos[wall, 0], pos[wall, 1], s=dot * 1.6, c="#8a9099", marker="s",
                   linewidths=0, zorder=2)
    if color == "psi6":
        # lattice quality: ordered hex sites bright/cool, defects warm/red
        p, c = psi6(pos[gas])
        ax.scatter(pos[gas, 0], pos[gas, 1], s=dot, c=p, cmap=cm.RdYlBu, vmin=0.0, vmax=1.0,
                   linewidths=0, zorder=3)
    else:
        T = temperature(mol)[gas]
        # dormant buffers (T = 0) stay visible as cool grey; the colour scale is the
        # catalog melt window (0 .. tmax), not an auto-range of the frame
        ax.scatter(pos[gas, 0], pos[gas, 1], s=dot, c="#4a5260", linewidths=0, zorder=2)
        hot = T > 0.02
        if hot.any():
            ax.scatter(pos[gas][hot, 0], pos[gas][hot, 1], s=dot, c=T[hot], cmap=cm.plasma,
                       vmin=0.0, vmax=tmax, linewidths=0, zorder=3)
    ax.set_xlim(cx - view / 2, cx + view / 2)
    ax.set_ylim(cy - view / 2, cy + view / 2)
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color("#333a48")
    if title:
        ax.set_title(title, color="#dddddd", fontsize=9, pad=3)


def pick_frames(timeline, n):
    if len(timeline) <= n:
        return timeline
    idx = np.linspace(0, len(timeline) - 1, n).round().astype(int)
    return [timeline[i] for i in idx]


def cmd_sheet(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    branches = args.branches.split(",")
    tls = {b: load_timeline(os.path.join(args.rundir, b)) for b in branches}
    cols = args.cols
    if args.updates:
        # explicit update list: the same columns for every branch (nearest frame)
        want = [int(u) for u in args.updates.split(",")]
        cols = len(want)
        picks = {b: [min(tls[b], key=lambda r: abs(r[1] - u)) for u in want] for b in branches}
    else:
        picks = {b: pick_frames([r for r in tls[b] if r[1] >= args.tmin], cols) for b in branches}
    tmax = args.vmax

    fig, axes = plt.subplots(len(branches), cols, figsize=(2.3 * cols, 2.5 * len(branches)),
                             squeeze=False)
    fig.patch.set_facecolor("#0b0e14")
    for r, b in enumerate(branches):
        for cidx, (frame, update, phase) in enumerate(picks[b]):
            mpath = os.path.join(args.rundir, b, "f%05d.lmol" % frame)
            bpath = os.path.join(args.rundir, b, "f%05d.lbnd" % frame)
            mol = load_lmol(mpath)
            segs = load_lbnd_segments(bpath, mol) if os.path.exists(bpath) else np.zeros((0, 2, 2))
            nb = segs.shape[0]
            title = f"{b} · t={update} · {phase} · bonds {nb}"
            if args.stats:
                frac, _, _ = order_stats(mol)
                title = f"{b} · t={update} · {phase} · hex {100 * frac:.0f}%"
            draw_frame(axes[r][cidx], mol, segs, args.view, tmax, title=title, dot=args.dot,
                       color=args.color, cx=args.cx, cy=args.cy)
    fig.suptitle(args.title or os.path.basename(os.path.normpath(args.rundir)),
                 color="#eeeeee", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(args.out, dpi=args.dpi, facecolor=fig.get_facecolor())
    print("wrote", args.out)


def cmd_frames(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    branches = args.branches.split(",")
    tls = {b: load_timeline(os.path.join(args.rundir, b)) for b in branches}
    n = min(len(t) for t in tls.values())
    os.makedirs(args.outdir, exist_ok=True)
    tmax = args.vmax
    for k in range(n):
        fig, axes = plt.subplots(1, len(branches), figsize=(6.0 * len(branches), 6.3), squeeze=False)
        fig.patch.set_facecolor("#0b0e14")
        for cidx, b in enumerate(branches):
            frame, update, phase = tls[b][k]
            mol = load_lmol(os.path.join(args.rundir, b, "f%05d.lmol" % frame))
            bpath = os.path.join(args.rundir, b, "f%05d.lbnd" % frame)
            segs = load_lbnd_segments(bpath, mol) if os.path.exists(bpath) else np.zeros((0, 2, 2))
            draw_frame(axes[0][cidx], mol, segs, args.view, tmax,
                       title=f"{b} · t={update} · {phase} · bonds {segs.shape[0]}", dot=args.dot * 2,
                       color=args.color, cx=args.cx, cy=args.cy)
        fig.tight_layout()
        fig.savefig(os.path.join(args.outdir, "frame%05d.png" % k), dpi=args.dpi,
                    facecolor=fig.get_facecolor())
        plt.close(fig)
        if k % 20 == 0:
            print(f"  frame {k}/{n}")
    print("wrote", n, "frames to", args.outdir)


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sheet"); s.add_argument("rundir"); s.add_argument("out")
    s.add_argument("--cols", type=int, default=8); s.add_argument("--branches", default="slow,quench")
    s.add_argument("--view", type=float, default=370.0); s.add_argument("--dot", type=float, default=4.0)
    s.add_argument("--vmax", type=float, default=4.0, help="colour scale top in T units (catalog T_hi)")
    s.add_argument("--dpi", type=int, default=130); s.add_argument("--title", default="")
    s.add_argument("--tmin", type=int, default=0, help="pick frames from this update on")
    s.add_argument("--updates", default="", help="explicit comma list of updates (overrides --cols/--tmin)")
    s.add_argument("--stats", action="store_true", help="append the hex-order fraction (|ψ6|>0.8, 5..6 nb) to titles")
    s.set_defaults(fn=cmd_sheet)
    fr = sub.add_parser("frames"); fr.add_argument("rundir"); fr.add_argument("outdir")
    fr.add_argument("--branches", default="slow,quench"); fr.add_argument("--view", type=float, default=370.0)
    fr.add_argument("--vmax", type=float, default=4.0)
    fr.add_argument("--dot", type=float, default=4.0); fr.add_argument("--dpi", type=int, default=100)
    fr.set_defaults(fn=cmd_frames)
    for p in (s, fr):
        p.add_argument("--color", choices=("temp", "psi6"), default="temp",
                       help="temp = buffer temperature (plasma), psi6 = local hex order (RdYlBu)")
        p.add_argument("--cx", type=float, default=0.0); p.add_argument("--cy", type=float, default=0.0)
    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]) or 0)
