#!/usr/bin/env python3
"""A map of the distinct rows (dedup_fsb.py) back to every row: each copy takes its distinct row's position.

usage: expand_layout.py DEDUP.rep.tsv DEDUP_MAP.tsv OUT.tsv
"""
import sys

rep_f, map_f, out_f = sys.argv[1:4]
pos = [l.rstrip("\n").split("\t")[1:3] for l in list(open(map_f))[1:]]
with open(rep_f) as r, open(out_f, "w") as o:
    next(r); o.write("id\tlon\tlat\n")
    for line in r:
        i, u = line.rstrip("\n").split("\t")
        lo, la = pos[int(u)]
        o.write(f"{i}\t{lo}\t{la}\n")
