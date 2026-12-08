#!/usr/bin/env python3
"""Sum chunk outputs of ehrhart_all exactly: merge_parts.py outdir out_file"""
import glob, sys
acc = {}
parts = sorted(glob.glob(sys.argv[1] + "/part_*.txt"))
for p in parts:
    lines = open(p).read().split("\n")
    for i in range(0, len(lines) - 1, 2):
        if not lines[i].startswith("sig "):
            continue
        sig = lines[i][4:]
        num = [int(x) for x in lines[i + 1].split()[1:]]
        v = acc.setdefault(sig, [])
        if len(v) < len(num):
            v.extend([0] * (len(num) - len(v)))
        for h, c in enumerate(num):
            v[h] += c
with open(sys.argv[2], "w") as fh:
    for sig in sorted(acc):
        fh.write(f"sig {sig}\nnum " + " ".join(str(c) for c in acc[sig]) + "\n")
print(f"merged {len(parts)} parts, {len(acc)} signatures")
