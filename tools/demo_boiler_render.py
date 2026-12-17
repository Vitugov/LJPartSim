#!/usr/bin/env python3
"""Contact sheet / frames / census plot for the `demo boiler` recording.

  demo_boiler_render.py sheet  <rundir> <out.png> [--updates 0,1500,...] [--cols 6]
  demo_boiler_render.py frames <rundir> <outdir>  [--step 1]
  demo_boiler_render.py census <rundir> <out.png>

<rundir>: run/fNNNNN.lmol + run/timeline.csv, layout.csv, types.csv, census.csv.
Colour = the molecule's buffer temperature T = e_int / (128 c) on a heat scale
per class: solids (housing, plate) dark -> glowing, water blue -> white,
exhaust red -> white; coal tan and oxygen blue are drawn plain.
"""
import argparse
import csv
import os
import struct
import sys

import numpy as np

DOMAIN = 75.0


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
            f.read(4 * n + 4 * n + n + 2 * n)
            e = np.frombuffer(f.read(4 * n), "<u4")
            out.append(np.column_stack([p, v, t, e]))
    return np.concatenate(out) if out else np.zeros((0, 6))


def load_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def load_run(rundir):
    tl = [(int(r["frame"]), int(r["update"]), r["phase"]) for r in load_csv(os.path.join(rundir, "run", "timeline.csv"))]
    layout = [(r["name"], float(r["x1"]), float(r["y1"]), float(r["x2"]), float(r["y2"]))
              for r in load_csv(os.path.join(rundir, "layout.csv"))]
    types = {r["name"]: (int(r["id"]), float(r["c"])) for r in load_csv(os.path.join(rundir, "types.csv"))}
    return tl, layout, types


def draw(ax, a, layout, types, title, dot, tsolid, twater, tgas):
    import matplotlib.cm as cm
    from matplotlib.patches import Rectangle
    ax.set_facecolor("#07090d")
    t = a[:, 4].astype(int)
    e = a[:, 5] / 128.0

    def sel(name):
        if name not in types:
            return np.zeros(len(t), bool), np.zeros(0)
        tid, c = types[name]
        m = t == tid
        return m, e[m] / c

    for name, cmap, lo in (("brick", cm.afmhot, 0.22), ("plate", cm.afmhot, 0.30)):
        m, T = sel(name)
        heat = np.clip(T / tsolid, 0, 1)
        ax.scatter(a[m, 0], a[m, 1], s=dot * 0.9, c=lo + (0.95 - lo) * heat, cmap=cmap, vmin=0, vmax=1,
                   marker="s" if name == "brick" else "o", linewidths=0, zorder=2)
    m, T = sel("lid")
    if m.any():
        ax.scatter(a[m, 0], a[m, 1], s=dot * 1.2, c="#c8d0da", linewidths=0, zorder=3)
    for name, col in (("nail", "#2f3640"), ("electrode", "#ffe066")):
        m, _ = sel(name)
        ax.scatter(a[m, 0], a[m, 1], s=dot * 3.0, c=col, linewidths=0, zorder=3)
    m, T = sel("water")
    if m.any():
        heat = np.clip(T / twater, 0, 1)
        from matplotlib.colors import LinearSegmentedColormap
        wmap = LinearSegmentedColormap.from_list("water", ["#1f5fbf", "#6fb1ff", "#ffffff"])   # cold blue -> hot white
        ax.scatter(a[m, 0], a[m, 1], s=dot * 1.1, c=heat, cmap=wmap, vmin=0, vmax=1, linewidths=0, zorder=4)
    m, _ = sel("oxygen")
    ax.scatter(a[m, 0], a[m, 1], s=dot * 0.6, c="#3d8bfd", linewidths=0, zorder=4)
    m, T = sel("exhaust")
    if m.any():
        heat = np.clip(T / tgas, 0, 1)
        o = np.argsort(heat)
        ax.scatter(a[m, 0][o], a[m, 1][o], s=dot * (0.8 + 1.2 * heat[o]), c=0.2 + 0.8 * heat[o], cmap=cm.hot,
                   vmin=0, vmax=1, linewidths=0, zorder=5)
    m, _ = sel("coal")
    ax.scatter(a[m, 0], a[m, 1], s=dot, c="#c9a27a", linewidths=0, zorder=6)
    for name, x1, y1, x2, y2 in layout:
        if name == "frame":
            ax.set_xlim(x1, x2); ax.set_ylim(y1, y2)
        elif name in ("coal", "oxygen", "sink"):
            ec = {"coal": "#c9a27a", "oxygen": "#3d8bfd", "sink": "#b0b6c0"}[name]
            ax.add_patch(Rectangle((x1, y1), x2 - x1, y2 - y1, fill=False, ec=ec, lw=0.8,
                                   ls=":" if name == "sink" else "--", zorder=7))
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
    tl, layout, types = load_run(args.rundir)
    if args.updates:
        picks = [min(tl, key=lambda r: abs(r[1] - int(u))) for u in args.updates.split(",")]
    else:
        idx = np.linspace(0, len(tl) - 1, args.cols * args.rows).round().astype(int)
        picks = [tl[i] for i in idx]
    cols = min(args.cols, len(picks))
    rows = int(np.ceil(len(picks) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.4 * rows), squeeze=False)
    fig.patch.set_facecolor("#07090d")
    for ax in axes.flat:
        ax.set_visible(False)
    for k, (frame, update, phase) in enumerate(picks):
        ax = axes[k // cols][k % cols]
        ax.set_visible(True)
        a = load(os.path.join(args.rundir, "run", "f%05d.lmol" % frame))
        draw(ax, a, layout, types, f"t={update} · {phase}", args.dot, args.tsolid, args.twater, args.tgas)
    fig.suptitle(args.title or os.path.basename(os.path.normpath(args.rundir)), color="#eeeeee", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(args.out, dpi=args.dpi, facecolor=fig.get_facecolor())
    print("wrote", args.out)


def cmd_frames(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tl, layout, types = load_run(args.rundir)
    os.makedirs(args.outdir, exist_ok=True)
    for k, (frame, update, phase) in enumerate(tl[:: args.step]):
        fig, ax = plt.subplots(1, 1, figsize=(7.2, 7.2))
        fig.patch.set_facecolor("#07090d")
        a = load(os.path.join(args.rundir, "run", "f%05d.lmol" % frame))
        draw(ax, a, layout, types, None, args.dot * 2.0, args.tsolid, args.twater, args.tgas)
        fig.subplots_adjust(0, 0, 1, 1)
        fig.savefig(os.path.join(args.outdir, "frame%05d.png" % k), dpi=args.dpi, facecolor=fig.get_facecolor())
        plt.close(fig)
    print("wrote frames to", args.outdir)


def cmd_census(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = load_csv(os.path.join(args.rundir, "census.csv"))
    u = np.array([int(r["update"]) for r in rows])
    has = lambda k: k in rows[0]
    g = lambda k: np.array([float(r[k]) for r in rows])
    fig, ax = plt.subplots(4, 1, figsize=(9.5, 11.5), sharex=True)
    ax[0].plot(u, g("T_exhaust"), color="#d1495b", label="exhaust")
    ax[0].plot(u, g("T_web"), color="#b87333", label="plate web")
    ax[0].plot(u, g("T_wall"), color="#8d5524", ls="--", label="flue / tank wall")
    ax[0].plot(u, g("T_brick"), color="#6b7280", label="housing")
    ax[0].set_yscale("symlog", linthresh=1.0); ax[0].set_ylabel("buffer temperature"); ax[0].legend(fontsize=8, ncol=4); ax[0].grid(alpha=.3)
    ax[1].plot(u, g("T_water"), color="#2a78d6", label="water, buffer T")
    ax[1].plot(u, g("kT_water"), color="#2a78d6", ls="--", label="water, kinetic kT")
    ax[1].axhline(26.0, color="#888888", lw=0.8); ax[1].text(u[0], 26.5, "melting, about 0.4 eps", fontsize=8, color="#666666")
    ax[1].set_ylabel("water temperature"); ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)
    ax[2].plot(u, g("vapor"), color="#2a78d6", label="water molecules above the pool (+8)")
    if has("steam_out"):
        ax[2].plot(u, g("steam_out"), color="#6b7280", label="steam left past the lids (cumulative)")
    if has("lidL_y"):
        base = np.median(g("lidL_y")[: max(2, len(u) // 6)])
        ax2 = ax[2].twinx()
        ax2.plot(u, g("lidL_y") - base, color="#e8731a", lw=1.0, label="left lid lift")
        ax2.plot(u, g("lidR_y") - base, color="#b5179e", lw=1.0, label="right lid lift")
        ax2.set_ylabel("lid lift, units"); ax2.legend(fontsize=8, loc="upper right")
    ax[2].set_ylabel("steam"); ax[2].legend(fontsize=8, loc="upper left"); ax[2].grid(alpha=.3)
    rate = lambda k: np.gradient(g(k), u) * 1000
    ax[3].plot(u, rate("events"), color="#d1495b", label="burn events / 1000 upd")
    if has("fed_left"):   # engine zones (v3): births per strip, both species
        ax[3].plot(u, rate("fed_left") + rate("fed_right"), color="#a67c52", label="molecules fed (both strips) / 1000 upd")
    else:
        ax[3].plot(u, rate("fed_coal"), color="#a67c52", label="coal fed / 1000 upd")
    ax[3].plot(u, rate("removed"), color="#6b7280", label="exhaust out of the flue / 1000 upd")
    ax[3].plot(u, g("exhaust"), color="#e8731a", ls=":", label="exhaust in the box")
    ax[3].set_ylabel("fire"); ax[3].set_xlabel("update"); ax[3].legend(fontsize=8); ax[3].grid(alpha=.3)
    fig.suptitle(args.title or os.path.basename(os.path.normpath(args.rundir)))
    fig.tight_layout(); fig.savefig(args.out, dpi=110)
    print("wrote", args.out)


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sheet"); s.add_argument("rundir"); s.add_argument("out")
    s.add_argument("--updates", default=""); s.add_argument("--cols", type=int, default=4)
    s.add_argument("--rows", type=int, default=1); s.add_argument("--title", default="")
    s.set_defaults(fn=cmd_sheet)
    fr = sub.add_parser("frames"); fr.add_argument("rundir"); fr.add_argument("outdir")
    fr.add_argument("--step", type=int, default=1)
    fr.set_defaults(fn=cmd_frames)
    c = sub.add_parser("census"); c.add_argument("rundir"); c.add_argument("out"); c.add_argument("--title", default="")
    c.set_defaults(fn=cmd_census)
    for p in (s, fr):
        p.add_argument("--dot", type=float, default=5.0)
        p.add_argument("--tsolid", type=float, default=300.0, help="solid buffer T at the top of the glow scale")
        p.add_argument("--twater", type=float, default=30.0)
        p.add_argument("--tgas", type=float, default=300.0)
        p.add_argument("--dpi", type=int, default=120)
    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]) or 0)
