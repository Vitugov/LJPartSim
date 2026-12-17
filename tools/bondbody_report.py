# bondbody_report.py — the Б′ gameplay-body report (owner order 2026-07-27).
#
# Reads the raw CSVs the `SimTests.exe bondbody` legs persist in test_out/:
#   bb_c{10,25,50}_final.csv  — tag,x,y,e,liq,nb per molecule (final state)
#   bb_c{10,25,50}_series.csv — update,target,n_body,tbuf,halves,above,band,
#                               ramp,floor (the cooling trajectory)
# Classifies interior vs surface GEOMETRICALLY (neighbor count within 1.35σ),
# excludes the wall/skin margin, and renders per-leg: the body map colored by
# n_b (defects/cracks visible directly), the interior/surface n_b histograms,
# and the cooling trajectory (T̄_buf + target + bonds/mol + phase census).
# Persists the raw arrays as bondbody_report.npz (the experiment-data rule)
# and renders bondbody_report.png.
#
# Usage: python tools/bondbody_report.py [test_out_dir=x64/Release/test_out]

import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SIGMA = 3.0
R_NEI = 1.35 * SIGMA        # geometric-neighbor cut (between r_e and sqrt(2)σ)
WALL_MARGIN = 30.0          # exclude the frozen-skin margin (2 chunks + slack)


def discover_legs(root):
    tags = []
    for p in sorted(glob.glob(os.path.join(root, "bb_*_final.csv"))):
        m = re.match(r"bb_(.+)_final\.csv$", os.path.basename(p))
        if m:
            tags.append(m.group(1))
    return tags


def load_leg(root, tag):
    out = {}
    fin = os.path.join(root, f"bb_{tag}_final.csv")
    ser = os.path.join(root, f"bb_{tag}_series.csv")
    if os.path.exists(fin):
        d = np.genfromtxt(fin, delimiter=",",
                          names=["tag", "x", "y", "e", "liq", "nb"])
        if d.size:
            out["final"] = d
    if os.path.exists(ser):
        d = np.genfromtxt(ser, delimiter=",", names=True)
        if d.size:
            out["series"] = d
    return out


def neighbor_counts(x, y, r_cut):
    """Grid-hashed neighbor count within r_cut (O(N), no scipy needed)."""
    cell = r_cut
    ix = np.floor(x / cell).astype(np.int64)
    iy = np.floor(y / cell).astype(np.int64)
    key = (ix - ix.min()) * (iy.max() - iy.min() + 3) + (iy - iy.min())
    order = np.argsort(key, kind="stable")
    ks = key[order]
    starts = np.searchsorted(ks, np.unique(ks))
    cells = {}
    uk = np.unique(ks)
    for i, k in enumerate(uk):
        j0 = starts[i]
        j1 = starts[i + 1] if i + 1 < len(starts) else len(ks)
        cells[k] = order[j0:j1]
    ny = (iy.max() - iy.min() + 3)
    counts = np.zeros(len(x), dtype=np.int32)
    r2 = r_cut * r_cut
    for i in range(len(x)):
        k0 = (ix[i] - ix.min()) * ny + (iy[i] - iy.min())
        acc = 0
        for dx in (-ny, 0, ny):
            for dy in (-1, 0, 1):
                idx = cells.get(k0 + dx + dy)
                if idx is None:
                    continue
                ddx = x[idx] - x[i]
                ddy = y[idx] - y[i]
                acc += int(np.count_nonzero(ddx * ddx + ddy * ddy < r2))
        counts[i] = acc - 1          # minus self
    return counts


def classify(final):
    """Returns (mask_body, mask_interior, geo_counts). The BODY is the dense
    blob below the ceiling remnant: molecules with >= 1 geometric neighbor,
    inside the wall margin."""
    x, y = final["x"], final["y"]
    geo = neighbor_counts(x, y, R_NEI)
    x0, x1 = x.min() + WALL_MARGIN, x.max() - WALL_MARGIN
    y0 = y.min() + WALL_MARGIN
    # the ceiling remnant (pinned skin at the very top) sits above the vacuum
    # gap: exclude everything in the top margin band of the box.
    y1 = y.max() - WALL_MARGIN
    in_frame = (x > x0) & (x < x1) & (y > y0) & (y < y1)
    body = in_frame & (geo >= 1)
    interior = body & (geo >= 6)
    return body, interior, geo


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        "x64", "Release", "test_out")
    legs = discover_legs(root)
    if not legs:
        print(f"no bb_*_final.csv legs under {root}")
        return
    data = {tag: load_leg(root, tag) for tag in legs}

    npz = {}
    fig, axes = plt.subplots(len(legs), 4, figsize=(22, 5 * len(legs)),
                             squeeze=False)
    rows = []
    for li, tag in enumerate(legs):
        leg = data[tag]
        fin = leg.get("final")
        ser = leg.get("series")
        if fin is None:
            for ax in axes[li]:
                ax.set_axis_off()
            continue
        body, interior, geo = classify(fin)
        surface = body & ~interior
        nb = fin["nb"].astype(int)
        npz[f"{tag}_x"] = fin["x"]; npz[f"{tag}_y"] = fin["y"]
        npz[f"{tag}_nb"] = nb; npz[f"{tag}_geo"] = geo
        npz[f"{tag}_e"] = fin["e"]; npz[f"{tag}_liq"] = fin["liq"]
        npz[f"{tag}_interior"] = interior; npz[f"{tag}_body"] = body
        if ser is not None:
            for k in ser.dtype.names:
                npz[f"{tag}_ser_{k}"] = ser[k]

        # --- the body map colored by n_b (defects visible directly)
        ax = axes[li][0]
        sel = body
        sc = ax.scatter(fin["x"][sel], fin["y"][sel], c=np.clip(nb[sel], 0, 7),
                        s=2.2, cmap="viridis", vmin=0, vmax=7, linewidths=0)
        ax.set_aspect("equal")
        ax.set_title(f"{tag}: body map (color = n_b)")
        plt.colorbar(sc, ax=ax, fraction=0.046)

        # --- the defect map: interior molecules with n_b < 6
        ax = axes[li][1]
        ax.scatter(fin["x"][body], fin["y"][body], s=1.2, color="#dddddd",
                   linewidths=0)
        dmask = interior & (nb < 6)
        ax.scatter(fin["x"][dmask], fin["y"][dmask], s=4.0, c=nb[dmask],
                   cmap="autumn", vmin=0, vmax=5, linewidths=0)
        ax.set_aspect("equal")
        n_int = int(interior.sum())
        n_def = int(dmask.sum())
        ax.set_title(f"{tag}: interior defects n_b<6 — {n_def}/{n_int} "
                     f"({100.0 * n_def / max(n_int, 1):.1f}%)")

        # --- n_b histograms, interior vs surface
        ax = axes[li][2]
        for mask, label, color in ((interior, "interior (geo>=6)", "#2c7fb8"),
                                   (surface, "surface", "#e6550d")):
            if mask.sum() == 0:
                continue
            vals, counts = np.unique(nb[mask], return_counts=True)
            ax.bar(vals + (0.0 if label.startswith("int") else 0.38),
                   counts / counts.sum(), width=0.38, color=color, label=label)
        ax.axvline(6, color="k", ls="--", lw=1)
        ax.set_xlabel("n_b"); ax.set_ylabel("fraction")
        ax.set_title(f"{tag}: n_b distribution")
        ax.legend(fontsize=8)

        # --- the cooling trajectory
        ax = axes[li][3]
        if ser is not None:
            upd = ser["update"]
            ax.plot(upd, ser["tbuf"], color="#2c7fb8", lw=1.4, label="T̄_buf")
            tgt = np.where(ser["target"] > 0, ser["target"], np.nan)
            ax.plot(upd, tgt, color="#999999", lw=1.0, ls="--", label="target")
            ax.axhline(12, color="k", lw=0.6, ls=":")
            ax.axhline(4, color="k", lw=0.6, ls=":")
            ax.set_xlabel("update"); ax.set_ylabel("T")
            ax2 = ax.twinx()
            bpm = np.where(ser["n_body"] > 0,
                           0.5 * ser["halves"] / np.maximum(ser["n_body"], 1), 0)
            ax2.plot(upd, bpm, color="#31a354", lw=1.4, label="bonds/mol")
            ax2.set_ylabel("bonds/mol")
            ax.set_title(f"{tag}: cooling trajectory")
            ax.legend(fontsize=8, loc="upper right")
            ax2.legend(fontsize=8, loc="center right")

        med_int = int(np.median(nb[interior])) if interior.sum() else -1
        rows.append((tag, int(body.sum()), n_int,
                     float(np.mean(nb[interior])) if interior.sum() else 0.0,
                     med_int, n_def,
                     100.0 * n_def / max(n_int, 1),
                     float(np.mean(nb[surface])) if surface.sum() else 0.0))

    fig.tight_layout()
    out_png = os.path.join(root, "bondbody_report.png")
    fig.savefig(out_png, dpi=130)
    out_npz = os.path.join(root, "bondbody_report.npz")
    np.savez(out_npz, **npz)

    print(f"{'leg':<5} {'body':>7} {'interior':>9} {'nb_int_mean':>12} "
          f"{'nb_int_med':>11} {'defects':>8} {'def_%':>7} {'nb_surf_mean':>13}")
    for r in rows:
        print(f"{r[0]:<5} {r[1]:>7} {r[2]:>9} {r[3]:>12.3f} {r[4]:>11} "
              f"{r[5]:>8} {r[6]:>7.2f} {r[7]:>13.3f}")
    print(f"saved: {out_npz}")
    print(f"saved: {out_png}")


if __name__ == "__main__":
    main()
