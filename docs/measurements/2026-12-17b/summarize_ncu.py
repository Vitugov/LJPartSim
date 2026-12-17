# -*- coding: utf-8 -*-
"""Summary of Nsight Compute CSV output (metric gpu__time_duration.sum) per kernel.

Usage:  python summarize_ncu.py bonded_run0.csv [more.csv ...] [--top N] [--match REGEX]
Prints, for every kernel: number of launches, median, minimum, maximum and sum (microseconds),
and the sum over all kernels. Standard library only.
"""
import csv
import io
import re
import statistics
import sys


def read_rows(path):
    with io.open(path, encoding="utf-8", errors="replace", newline="") as f:
        lines = [ln for ln in f if ln.startswith('"')]
    for row in csv.DictReader(lines):
        if row.get("Metric Name") != "gpu__time_duration.sum":
            continue
        digits = re.sub(r"[^0-9.]", "", row["Metric Value"])
        if not digits:
            continue
        name = row["Kernel Name"]
        m = re.search(r"<(.+)>\(", name)
        short = m.group(1) if m else name
        yield short, float(digits) / 1000.0, row.get("Grid Size", ""), row.get("Block Size", "")


def main(argv):
    top, match, files = 0, None, []
    i = 0
    while i < len(argv):
        if argv[i] == "--top":
            top = int(argv[i + 1]); i += 2
        elif argv[i] == "--match":
            match = re.compile(argv[i + 1]); i += 2
        else:
            files.append(argv[i]); i += 1
    per, shape, total = {}, {}, 0.0
    for path in files:
        for short, us, grid, block in read_rows(path):
            total += us
            if match and not match.search(short):
                continue
            per.setdefault(short, []).append(us)
            shape[short] = (grid, block)
    rows = sorted(per.items(), key=lambda kv: -sum(kv[1]))
    if top:
        rows = rows[:top]
    print("files: %d; all kernels, all launches: %.1f us" % (len(files), total))
    print("%-58s %5s %9s %9s %9s %10s  %s" % ("kernel", "n", "median", "min", "max", "sum", "grid / block"))
    for short, v in rows:
        print("%-58s %5d %9.1f %9.1f %9.1f %10.1f  %s %s" % (
            short[-58:], len(v), statistics.median(v), min(v), max(v), sum(v), shape[short][0], shape[short][1]))


if __name__ == "__main__":
    main(sys.argv[1:])
