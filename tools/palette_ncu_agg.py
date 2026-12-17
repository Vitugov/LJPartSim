#!/usr/bin/env python3
"""Aggregate the type-palette ncu campaign (ncu_reports/palette_ncu.ps1 captures).

Input : ncu_reports/palette_<label>_<scene>_r<i>_raw.csv  (ncu --csv long format,
        one row per kernel launch x metric; locale decimal comma / NBSP thousands).
Output: per-kernel table per scene: Duration = SUM over the kernel's launches
        inside ONE SimAPI_Update, MEAN over runs (min..max spread), registers,
        dynamic shared bytes, blocks/SM (min of the occupancy limits), local-memory
        sectors (ld+st). With --b a second label is diffed against the first.

Usage: python -I tools/palette_ncu_agg.py --a base [--b pal] [--scenes benzene water]
"""
import argparse
import csv
import glob
import os
import re
import statistics
import sys

DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ncu_reports")
DUR = "gpu__time_duration.sum"
UNIT_TO_US = {"ns": 1e-3, "us": 1.0, "usecond": 1.0, "ms": 1e3, "s": 1e6, "msecond": 1e3, "nsecond": 1e-3}


def num(s):
    s = re.sub(r"[^\d,.\-]", "", s or "")
    s = s.replace(",", ".")
    try:
        return float(s)
    except ValueError:
        return float("nan")


def short_op(name):
    m = re.search(r"(\w+)Operation", name)
    if m:
        return m.group(1)
    m = re.search(r"<([\w:]+)>", name)
    if m:
        return m.group(1).split("::")[-1]
    return re.sub(r"\(.*", "", name).split()[-1]


def load_run(path):
    """-> {op: {dur_us, n, regs, dyn, blk, local}} for one capture."""
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        lines = [ln for ln in f if not ln.startswith("==")]
    start = next((i for i, ln in enumerate(lines) if ln.startswith('"ID"')), None)
    if start is None:
        return None
    rows = list(csv.DictReader(lines[start:]))
    launches = {}
    for r in rows:
        lid = r.get("ID")
        if lid is None or not r.get("Kernel Name"):
            continue
        launches.setdefault(lid, {"name": r["Kernel Name"]})[r["Metric Name"]] = (r["Metric Unit"], r["Metric Value"])
    ops = {}
    for lid, m in launches.items():
        op = short_op(m["name"])
        unit, val = m.get(DUR, ("ns", "nan"))
        dur_us = num(val) * UNIT_TO_US.get(unit, 1e-3)
        lim = [num(m.get(k, ("", "nan"))[1]) for k in (
            "launch__occupancy_limit_shared_mem", "launch__occupancy_limit_registers",
            "launch__occupancy_limit_warps", "launch__occupancy_limit_blocks")]
        local = num(m.get("l1tex__t_sectors_pipe_lsu_mem_local_op_ld.sum", ("", "0"))[1]) \
              + num(m.get("l1tex__t_sectors_pipe_lsu_mem_local_op_st.sum", ("", "0"))[1])
        e = ops.setdefault(op, {"dur_us": 0.0, "n": 0, "local": 0.0,
                                "regs": int(num(m.get("launch__registers_per_thread", ("", "0"))[1])),
                                "dyn": int(num(m.get("launch__shared_mem_per_block_dynamic", ("", "0"))[1])),
                                "blk": int(min(lim))})
        e["dur_us"] += dur_us
        e["n"] += 1
        e["local"] += local
    return ops


def load_label(label, scene):
    files = sorted(glob.glob(os.path.join(DIR, f"palette_{label}_{scene}_r*_raw.csv")))
    runs = [r for r in (load_run(p) for p in files) if r]
    if not runs:
        return None
    ops = set().union(*(r.keys() for r in runs))
    out = {}
    for op in ops:
        vals = [r[op]["dur_us"] for r in runs if op in r]
        loc = [r[op]["local"] for r in runs if op in r]
        ref = next(r[op] for r in runs if op in r)
        out[op] = {"dur": statistics.mean(vals), "min": min(vals), "max": max(vals), "runs": len(vals),
                   "n": ref["n"], "regs": ref["regs"], "dyn": ref["dyn"], "blk": ref["blk"],
                   "local": statistics.mean(loc)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", default="base")
    ap.add_argument("--b", default="")
    ap.add_argument("--scenes", nargs="+", default=["benzene", "water"])
    args = ap.parse_args()
    for scene in args.scenes:
        ra = load_label(args.a, scene)
        if not ra:
            print(f"[{scene}] no captures for label {args.a}")
            continue
        rb = load_label(args.b, scene) if args.b else None
        print(f"\n==== {scene.upper()}: {args.a}{' vs ' + args.b if rb else ''} "
              f"(Duration = sum over launches in one Update, mean of runs; us) ====")
        hdr = f"{'kernel':34s} {'n':>3s} {'dur':>9s} {'spread':>7s} {'regs':>4s} {'dynB':>6s} {'blk':>3s} {'local':>8s}"
        if rb:
            hdr += f" | {'dur':>9s} {'delta':>8s} {'regs':>4s} {'dynB':>6s} {'blk':>3s} {'local':>8s}"
        print(hdr)
        tot_a = tot_b = 0.0
        for op in sorted(ra, key=lambda k: -ra[k]["dur"]):
            x = ra[op]
            tot_a += x["dur"]
            line = (f"{op:34s} {x['n']:3d} {x['dur']:9.1f} {x['max'] - x['min']:7.1f} {x['regs']:4d} "
                    f"{x['dyn']:6d} {x['blk']:3d} {x['local']:8.0f}")
            if rb:
                if op in rb:
                    y = rb[op]
                    tot_b += y["dur"]
                    line += (f" | {y['dur']:9.1f} {y['dur'] - x['dur']:+8.1f} {y['regs']:4d} {y['dyn']:6d} "
                             f"{y['blk']:3d} {y['local']:8.0f}")
                else:
                    line += " | (absent)"
            print(line)
        if rb:
            for op in sorted(set(rb) - set(ra)):
                y = rb[op]
                tot_b += y["dur"]
                print(f"{op:34s} (new) | {y['dur']:9.1f} {y['regs']:4d} {y['dyn']:6d} {y['blk']:3d} {y['local']:8.0f}")
        print(f"TOTAL {args.a}: {tot_a:.1f} us" + (f"   TOTAL {args.b}: {tot_b:.1f} us   delta = {tot_b - tot_a:+.1f} us" if rb else ""))


if __name__ == "__main__":
    sys.exit(main())
