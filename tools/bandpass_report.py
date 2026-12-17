# bandpass_report.py — the Б′ band-passport report (Ф6).
#
# Reads the raw CSV series the `SimTests.exe bondheat` bandpass leg persists
# in test_out/ (per-molecule residency/n_b rows + the per-update in-band
# census), for up to three quench modes:
#   bp_mode_N60_*  — BAND 0.3, N_MIN 60 (the production mode)
#   bp_mode_N1_*   — BAND 0.3, N_MIN 1  (cap disarmed — fast quench)
#   bp_mode_B0_*   — BAND 0.0           (no band — the Ф4 behavior)
# Persists the raw arrays as bandpass_report.npz (the experiment-data rule)
# and renders bandpass_report.png (residency + n_b distributions + census).
#
# Usage: python tools/bandpass_report.py [test_out_dir=x64/Release/test_out]

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MODES = [
    ("N60", "BAND 0.3, N_MIN 60 (prod)", "#2c7fb8"),
    ("N1",  "BAND 0.3, N_MIN 1 (no cap)", "#e6550d"),
    ("B0",  "BAND 0 (no band)", "#756bb1"),
]


def load_mode(root, tag):
    mols = os.path.join(root, f"bp_mode_{tag}_molecules.csv")
    census = os.path.join(root, f"bp_mode_{tag}_census.csv")
    out = {}
    if os.path.exists(mols):
        d = np.genfromtxt(mols, delimiter=",", names=True)
        if d.size:
            out["residency"] = np.atleast_1d(d["residency"])
            out["nb_exit"] = np.atleast_1d(d["nb_exit"])
    if os.path.exists(census):
        d = np.genfromtxt(census, delimiter=",", names=True)
        if d.size:
            out["census_upd"] = np.atleast_1d(d["update"])
            out["census"] = np.atleast_1d(d["in_band"])
    return out


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        "x64", "Release", "test_out")
    data = {tag: load_mode(root, tag) for tag, _, _ in MODES}

    # Persist the raw arrays (npz — the experiment-data delivery rule).
    npz = {}
    for tag, _, _ in MODES:
        for k, v in data[tag].items():
            npz[f"{tag}_{k}"] = v
    out_npz = os.path.join(root, "bandpass_report.npz")
    np.savez(out_npz, **npz)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    for tag, label, color in MODES:
        r = data[tag].get("residency")
        if r is None or r.size == 0:
            continue
        ax.hist(r, bins=60, range=(0, 400), histtype="step",
                color=color, label=label, density=True)
    ax.axvline(60, color="k", ls="--", lw=1, label="N_MIN = 60")
    ax.set_xlabel("updates in band")
    ax.set_ylabel("density")
    ax.set_title("Band residency per molecule")
    ax.legend(fontsize=8)

    ax = axes[1]
    width = 0.35
    for i, (tag, label, color) in enumerate(MODES):
        nb = data[tag].get("nb_exit")
        if nb is None or nb.size == 0:
            continue
        vals, counts = np.unique(nb.astype(int), return_counts=True)
        ax.bar(vals + (i - 0.5) * width, counts / counts.sum(), width=width,
               color=color, label=label, alpha=0.85)
    ax.axvline(4, color="k", ls="--", lw=1, label="z/R = 4 (kappa_exo floor)")
    ax.set_xlabel("n_b at band exit")
    ax.set_ylabel("fraction")
    ax.set_title("Bonds welded before the fade")
    ax.legend(fontsize=8)

    ax = axes[2]
    for tag, label, color in MODES:
        c = data[tag].get("census")
        if c is None or c.size == 0:
            continue
        ax.plot(data[tag]["census_upd"], c, color=color, label=label, lw=1.2)
    ax.set_xlabel("quench update")
    ax.set_ylabel("molecules in band")
    ax.set_title("Band census over the quench")
    ax.legend(fontsize=8)

    fig.tight_layout()
    out_png = os.path.join(root, "bandpass_report.png")
    fig.savefig(out_png, dpi=140)

    # The console table.
    print(f"{'mode':<6} {'N':>7} {'res min':>8} {'res p50':>8} {'res p90':>8} "
          f"{'nb p10':>7} {'nb p50':>7} {'nb p90':>7}")
    for tag, label, _ in MODES:
        r = data[tag].get("residency")
        nb = data[tag].get("nb_exit")
        if r is None or r.size == 0:
            print(f"{tag:<6} {'—':>7}  (no band / no exits)")
            continue
        print(f"{tag:<6} {r.size:>7} {int(r.min()):>8} "
              f"{int(np.percentile(r, 50)):>8} {int(np.percentile(r, 90)):>8} "
              f"{int(np.percentile(nb, 10)):>7} {int(np.percentile(nb, 50)):>7} "
              f"{int(np.percentile(nb, 90)):>7}")
    print(f"saved: {out_npz}")
    print(f"saved: {out_png}")


if __name__ == "__main__":
    main()
