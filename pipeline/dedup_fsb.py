#!/usr/bin/env python3
"""Drop repeated feature rows from an FSB file, for a t-SNE map of the distinct rows only.

Identical rows are all at distance 0, so the k-nearest-neighbour graph splits a large set of copies into arbitrary
cliques. A clique that no other row lists gets no attraction in the t-SNE and its members are scattered over the
map, into empty space and into other taxa. SILVA 144 SSURef has 4.5M distinct sequences among 9.2M, and groups of
up to 89k copies. Mapping the distinct rows and giving every copy its row's position keeps copies together.

  OUT.fsb        the distinct rows (first occurrence order), same format (FSB1 float32 or FSB2 uint16), their ids
  OUT.rep.tsv    id<TAB>row in OUT.fsb, for every input row in input order (expand_layout.py reads it)
  --anchor IN=OUT  for an fastsne --anchor-file in input row order: OUT gets, for each distinct row, the anchor line
                 most of its copies carry (copies can be labelled differently)

usage: dedup_fsb.py IN.fsb OUT [--anchor IN.anchor=OUT.anchor ...]
"""
import argparse, collections, hashlib, struct
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("fsb"); ap.add_argument("out")
ap.add_argument("--anchor", action="append", default=[])
a = ap.parse_args()

f = open(a.fsb, "rb")
magic = f.read(4); d, n = struct.unpack("<iq", f.read(12))
vb = {b"FSB1": 4, b"FSB2": 2}[magic]
row = d * vb
f.seek(16 + n * row); ids = f.read().decode().split("\n")[:n]
if len(ids) != n: raise SystemExit(f"{a.fsb}: {len(ids)} ids for {n} rows")
f.seek(16)
seen, rep, first = {}, np.empty(n, np.int64), []
out = open(a.out + ".fsb", "wb"); out.write(magic + struct.pack("<iq", d, 0))
CH = 65536
for s in range(0, n, CH):
    buf = f.read(row * min(CH, n - s))
    for k in range(len(buf) // row):
        b = buf[k * row:(k + 1) * row]
        h = hashlib.blake2b(b, digest_size=16).digest()
        u = seen.get(h)
        if u is None:
            u = seen[h] = len(first); first.append(s + k); out.write(b)
        rep[s + k] = u
U = len(first)
out.write("\n".join(ids[i] for i in first).encode())
out.seek(8); out.write(struct.pack("<q", U)); out.close()
with open(a.out + ".rep.tsv", "w") as o:
    o.write("id\trep\n")
    for i, u in zip(ids, rep): o.write(f"{i}\t{u}\n")
for spec in a.anchor:
    src, dst = spec.split("=", 1)
    lines = open(src).read().split("\n")[:n]
    votes = [collections.Counter() for _ in range(U)]
    for line, u in zip(lines, rep): votes[u][line] += 1
    with open(dst, "w") as o:
        for v in votes: o.write(v.most_common(1)[0][0] + "\n")
    mixed = sum(len(v) > 1 for v in votes)
    print(f"{dst}: {mixed} distinct rows whose copies carry more than one anchor (most common kept)")
print(f"{n} rows, {U} distinct -> {a.out}.fsb, {a.out}.rep.tsv")
