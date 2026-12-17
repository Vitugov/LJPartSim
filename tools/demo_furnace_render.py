#!/usr/bin/env python3
"""Contact sheet / frames for the `demo furnace` recording (SimTests.exe demo furnace).

  demo_furnace_render.py sheet  <rundir> <out.png> [--updates 0,2000,...] [--cols 6]
  demo_furnace_render.py frames <rundir> <outdir>  [--step 1]

<rundir> holds run/fNNNNN.lmol + run/timeline.csv, layout.csv (zone rects) and
census.csv. Colours: coal = tan, oxygen = blue, exhaust = heat scale by its
kinetic energy (dark red = cooled smoke, yellow-white = fresh from the flame).
Zone outlines: sources dashed, chimney dotted, igniter drawn while it is on.
"""
import argparse
import csv
import os
import struct
import sys

import numpy as np

DOMAIN = 75.0
MASS = np.array([12.0, 16.0, 28.0])
COAL, OXY, EXH = 0, 1, 2


def load(path):
    out = []
    with open(path, "rb") as f:
        magic, ver, dc = struct.unpack("<iii", f.read(12))
        if magic != 0x4C4F4D4C or ver != 3:
            raise IOError(f"{path}: not LMOL v3")
        for _ in range(dc):
            ox, oy, n = struct.unpack("<iiI", f.read(12))
            if n == 0:
                continue
            p = np.frombuffer(f.read(8 * n), "<f4").reshape(n, 2) + np.array([ox * DOMAIN, oy * DOMAIN])
            v = np.frombuffer(f.read(8 * n), "<f4").reshape(n, 2)
            t = np.frombuffer(f.read(2 * n), "<u2")
            f.read(4 * n + 4 * n + n + 2 * n + 4 * n)
            out.append(np.column_stack([p, v, t]))
    return np.concatenate(out) if out else np.zeros((0, 5))


def load_timeline(rundir):
    rows = []
    with open(os.path.join(rundir, "run", "timeline.csv"), newline="") as f:
        for r in csv.DictReader(f):
            rows.append((int(r["frame"]), int(r["update"]), r["phase"]))
    return rows


def load_layout(rundir):
    rects = []
    p = os.path.join(rundir, "layout.csv")
    if os.path.exists(p):
        with open(p, newline="") as f:
            for r in csv.DictReader(f):
                rects.append((r["name"], float(r["x1"]), float(r["y1"]), float(r["x2"]), float(r["y2"])))
    return rects


def draw(ax, a, layout, phase, title, dot, kemax):
    import matplotlib.cm as cm
    from matplotlib.patches import Rectangle
    ax.set_facecolor("#07090d")
    t = a[:, 4].astype(int).copy()
    ke = 0.5 * MASS[np.clip(t, 0, 2)] * (a[:, 2] ** 2 + a[:, 3] ** 2)
    # molecules that entered the frozen skin are pinned there (their stored
    # velocity is stale): draw them as the wall's crust, not as hot gas
    for name, x1, y1, x2, y2 in layout:
        if name == "chamber":
            crust = (a[:, 0] < x1) | (a[:, 0] > x2) | (a[:, 1] < y1) | (a[:, 1] > y2)
            ax.scatter(a[crust, 0], a[crust, 1], s=dot * 0.7, c="#59616e", linewidths=0, zorder=2)
            t[crust] = -1
    m = t == OXY
    ax.scatter(a[m, 0], a[m, 1], s=dot * 0.6, c="#3d8bfd", linewidths=0, alpha=0.9, zorder=2)
    m = t == EXH
    if m.any():
        order = np.argsort(ke[m])
        heat = np.clip(ke[m][order] / kemax, 0.0, 1.0)
        ax.scatter(a[m, 0][order], a[m, 1][order], s=dot * (0.9 + 1.6 * heat), c=0.18 + 0.82 * heat,
                   cmap=cm.hot, vmin=0.0, vmax=1.0, linewidths=0, zorder=3)
    m = t == COAL
    ax.scatter(a[m, 0], a[m, 1], s=dot, c="#c9a27a", linewidths=0, zorder=4)
    chamber = None
    for name, x1, y1, x2, y2 in layout:
        if name == "chamber":
            chamber = (x1, y1, x2, y2)
            ax.add_patch(Rectangle((x1, y1), x2 - x1, y2 - y1, fill=False, ec="#5a6270", lw=1.2, zorder=1))
        elif name == "igniter":
            if phase == "ignite":
                ax.add_patch(Rectangle((x1, y1), x2 - x1, y2 - y1, fill=True, fc="#ff5a1f", alpha=0.18,
                                       ec="#ff8c4a", lw=1.0, zorder=1))
        else:
            ec = {"coal": "#c9a27a", "oxygen": "#3d8bfd", "chimney": "#b0b6c0"}.get(name, "#888888")
            ls = ":" if name == "chimney" else "--"
            ax.add_patch(Rectangle((x1, y1), x2 - x1, y2 - y1, fill=False, ec=ec, lw=0.9, ls=ls, zorder=5))
    if chamber:
        pad = 6.0
        ax.set_xlim(chamber[0] - pad, chamber[2] + pad)
        ax.set_ylim(chamber[1] - pad, chamber[3] + pad)
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    if title:
        ax.set_title(title, color="#dddddd", fontsize=9, pad=3)


def cmd_sheet(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tl = load_timeline(args.rundir)
    layout = load_layout(args.rundir)
    if args.updates:
        want = [int(u) for u in args.updates.split(",")]
        picks = [min(tl, key=lambda r: abs(r[1] - u)) for u in want]
    else:
        idx = np.linspace(0, len(tl) - 1, args.cols * args.rows).round().astype(int)
        picks = [tl[i] for i in idx]
    cols = args.cols
    rows = int(np.ceil(len(picks) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(3.4 * cols, 3.6 * rows), squeeze=False)
    fig.patch.set_facecolor("#07090d")
    for ax in axes.flat:
        ax.set_visible(False)
    for k, (frame, update, phase) in enumerate(picks):
        ax = axes[k // cols][k % cols]
        ax.set_visible(True)
        a = load(os.path.join(args.rundir, "run", "f%05d.lmol" % frame))
        t = a[:, 4].astype(int)
        title = f"t={update} · {phase} · coal {int((t == COAL).sum())} · O2 {int((t == OXY).sum())} · exhaust {int((t == EXH).sum())}"
        draw(ax, a, layout, phase, title, args.dot, args.kemax)
    fig.suptitle(args.title or os.path.basename(os.path.normpath(args.rundir)), color="#eeeeee", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(args.out, dpi=args.dpi, facecolor=fig.get_facecolor())
    print("wrote", args.out)


def cmd_frames(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tl = load_timeline(args.rundir)[:: args.step]
    layout = load_layout(args.rundir)
    os.makedirs(args.outdir, exist_ok=True)
    for k, (frame, update, phase) in enumerate(tl):
        fig, ax = plt.subplots(1, 1, figsize=(7.2, 7.2))
        fig.patch.set_facecolor("#07090d")
        a = load(os.path.join(args.rundir, "run", "f%05d.lmol" % frame))
        draw(ax, a, layout, phase, None, args.dot * 2.2, args.kemax)
        fig.subplots_adjust(0, 0, 1, 1)
        fig.savefig(os.path.join(args.outdir, "frame%05d.png" % k), dpi=args.dpi, facecolor=fig.get_facecolor())
        plt.close(fig)
    print("wrote", len(tl), "frames to", args.outdir)


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sheet"); s.add_argument("rundir"); s.add_argument("out")
    s.add_argument("--updates", default=""); s.add_argument("--cols", type=int, default=6)
    s.add_argument("--rows", type=int, default=1); s.add_argument("--title", default="")
    s.set_defaults(fn=cmd_sheet)
    fr = sub.add_parser("frames"); fr.add_argument("rundir"); fr.add_argument("outdir")
    fr.add_argument("--step", type=int, default=1)
    fr.set_defaults(fn=cmd_frames)
    for p in (s, fr):
        p.add_argument("--dot", type=float, default=9.0)
        p.add_argument("--kemax", type=float, default=300.0, help="exhaust kinetic energy at the top of the heat scale")
        p.add_argument("--dpi", type=int, default=120)
    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]) or 0)
