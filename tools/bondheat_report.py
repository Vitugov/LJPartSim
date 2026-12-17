# bondheat_report.py — the Ф′-2 delivery step (experiment-data rule): reads
# the bondheat stands' meter files (schema 2) from test_out/, persists the raw
# series as ONE npz, renders the plot PNG and prints the summary table
# (markdown). Usage:
#   py tools/bondheat_report.py [test_out_dir] [out_prefix]
# Defaults: x64/Release/test_out, x64/Release/test_out/bondheat_report.

import sys
import os
import numpy as np

CLASSES = {"A_extreme": 8.0, "B_normal": 32.0}   # name -> heat capacity c
WINDOWS = {"A_extreme": (8.0, 9.0), "B_normal": (4.0, 12.0)}
# stand -> the series tags actually written by the scene (leg variants incl.)
STAND_LEGS = {
    "s1": ["A_extreme", "B_normal"],
    "s2": ["A_extreme", "B_normal", "B_normal_th"],
    "s3": ["A_extreme_slam", "B_normal_gentle", "B_normal_slam"],
}
STANDS = list(STAND_LEGS)
STAND_TITLES = {
    "s1": "S1 standing lattice (NVE, pump passport)",
    "s2": "S2 reheat cycles ×3 (+ thermal-ON addendum)",
    "s3": "S3 quench-to-dust (gentle/slam rates)",
}


def leg_class(leg):
    return "A_extreme" if leg.startswith("A_extreme") else "B_normal"
Q = 1.0 / 16777216.0        # 2^-24
EBUF_Q = 1.0 / 128.0        # 2^-7

# Column order of the schema-2 W line (after "W; update; layer;").
COLS = ("sys_flags stride layers beta g gx gy n_molecules n_domains "
        "zone_x0 zone_y0 zone_x1 zone_y1 e_kin_trans e_kin_rot e_buf e_chem "
        "u_ext u_lj u_grav u_coulomb n_events saturations w_thermostat "
        "w_forcehand w_mech de_tunnel u_fade_shortfall").split()


def load_meter(path):
    rows = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("# energymeter"):
                if "schema=2" not in line:
                    raise RuntimeError(f"{path}: unknown schema: {line}")
            if not line.startswith("W; "):
                continue
            v = [int(t) for t in line[2:].split(";")]
            if len(v) != 2 + len(COLS):
                raise RuntimeError(f"{path}: bad column count {len(v)}")
            rows.append(v)
    if not rows:
        raise RuntimeError(f"{path}: no W records")
    a = np.array(rows, dtype=np.int64)
    d = {"update": a[:, 0], "layer": a[:, 1]}
    for i, name in enumerate(COLS):
        d[name] = a[:, 2 + i]
    return d


def derive(d, c):
    e_total = (d["e_kin_trans"] + d["e_kin_rot"] + d["e_chem"] + d["u_ext"]
               + d["u_lj"] + d["u_grav"] + d["u_coulomb"]) * Q \
              + d["e_buf"] * EBUF_Q
    sources = (d["w_thermostat"] + d["w_forcehand"] + d["w_mech"]
               + d["de_tunnel"] + d["u_fade_shortfall"]) * Q
    closed = (e_total - e_total[0]) - (sources - sources[0])
    shortfall = (d["u_fade_shortfall"] - d["u_fade_shortfall"][0]) * Q
    n = np.maximum(d["n_molecules"], 1)
    tbuf = d["e_buf"] * EBUF_Q / n / c
    return e_total, closed, shortfall, tbuf


def main():
    test_out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        "x64", "Release", "test_out")
    prefix = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        test_out, "bondheat_report")

    npz = {}
    summary = []
    series = {}
    for stand in STANDS:
        for leg in STAND_LEGS[stand]:
            cname = leg_class(leg)
            c = CLASSES[cname]
            path = os.path.join(test_out, f"bh_{stand}_{leg}.txt")
            if not os.path.exists(path):
                print(f"  (missing: {path})")
                continue
            d = load_meter(path)
            e_total, closed, shortfall, tbuf = derive(d, c)
            key = f"{stand}_{leg}"
            series[key] = (d, closed, shortfall, tbuf)
            for arr_name, arr in (("update", d["update"]),
                                  ("e_total", e_total), ("closed", closed),
                                  ("shortfall", shortfall), ("tbuf", tbuf),
                                  ("n_molecules", d["n_molecules"]),
                                  ("e_buf_q", d["e_buf"]),
                                  ("shortfall_q", d["u_fade_shortfall"]),
                                  ("w_thermostat_q", d["w_thermostat"])):
                npz[f"{key}_{arr_name}"] = arr
            du = float(d["update"][-1] - d["update"][0])
            row = {
                "stand": stand, "cls": leg, "updates": du,
                "closed": float(closed[-1]), "shortfall": float(shortfall[-1]),
                "rate": float(closed[-1]) / du if du else 0.0,
                "tb_min": float(tbuf.min()), "tb_max": float(tbuf.max()),
            }
            if stand == "s1":     # segment band of the pump rate
                idx = np.linspace(0, len(closed) - 1, 11).astype(int)
                rates = []
                for k in range(10):
                    i0, i1 = idx[k], idx[k + 1]
                    dd = float(d["update"][i1] - d["update"][i0])
                    if dd > 0:
                        rates.append((closed[i1] - closed[i0]) / dd)
                row["band_lo"], row["band_hi"] = min(rates), max(rates)
            summary.append(row)

    np.savez_compressed(prefix + ".npz", **npz)
    print(f"\nraw series -> {prefix}.npz ({len(npz)} arrays)")

    # ---- table ----
    print("\n| stand | class | updates | closed drift | u_fade_shortfall | "
          "rate u/upd | T̄_buf range |")
    print("|---|---|---|---|---|---|---|")
    for r in summary:
        band = (f" [{r['band_lo']:+.3f}, {r['band_hi']:+.3f}]"
                if "band_lo" in r else "")
        print(f"| {r['stand']} | {r['cls']} | {r['updates']:.0f} "
              f"| {r['closed']:+.1f} | {r['shortfall']:+.1f} "
              f"| {r['rate']:+.4f}{band} | [{r['tb_min']:.2f}, {r['tb_max']:.2f}] |")

    # the (а)−(б) difference — how much «problem» sat in the catalog settings
    for stand, la, lb in (("s2", "A_extreme", "B_normal"),
                          ("s3", "A_extreme_slam", "B_normal_slam")):
        a = next((r for r in summary
                  if r["stand"] == stand and r["cls"] == la), None)
        b = next((r for r in summary
                  if r["stand"] == stand and r["cls"] == lb), None)
        if a and b:
            print(f"| {stand} | (а)−(б) shortfall | | | "
                  f"{a['shortfall'] - b['shortfall']:+.1f} | | |")

    # ---- plot ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 2, figsize=(13, 11), sharex=False)
    LEG_COLOR = {"A_extreme": "tab:red", "A_extreme_slam": "tab:red",
                 "B_normal": "tab:blue", "B_normal_th": "tab:cyan",
                 "B_normal_gentle": "tab:blue", "B_normal_slam": "tab:purple"}
    for row_i, stand in enumerate(STANDS):
        ax_c, ax_t = axes[row_i]
        for leg in STAND_LEGS[stand]:
            key = f"{stand}_{leg}"
            if key not in series:
                continue
            color = LEG_COLOR[leg]
            d, closed, shortfall, tbuf = series[key]
            u = d["update"]
            ax_c.plot(u, closed, color=color, label=f"{leg} closed")
            ax_c.plot(u, shortfall, color=color, linestyle="--", alpha=0.6,
                      label=f"{leg} shortfall")
            ax_t.plot(u, tbuf, color=color, label=leg)
            lo, hi = WINDOWS[leg_class(leg)]
            ax_t.axhline(lo, color=color, alpha=0.25, linestyle=":")
            ax_t.axhline(hi, color=color, alpha=0.25, linestyle=":")
        ax_c.set_title(f"{STAND_TITLES[stand]} — closed drift / shortfall (u)")
        ax_t.set_title(f"{STAND_TITLES[stand]} — mean T̄_buf (window dotted)")
        ax_c.grid(alpha=0.3); ax_t.grid(alpha=0.3)
        ax_c.legend(fontsize=7); ax_t.legend(fontsize=7)
        ax_c.set_xlabel("update"); ax_t.set_xlabel("update")
    fig.tight_layout()
    fig.savefig(prefix + ".png", dpi=110)
    print(f"plot -> {prefix}.png")


if __name__ == "__main__":
    main()
