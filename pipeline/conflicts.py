#!/usr/bin/env python3
"""Sequences whose label disagrees with their sequence neighbours (likely annotation errors).

A sequence is flagged when at most 20% of its 15 nearest neighbours (fastsne --write-knn graph) share its label and
at least 60% share one other label: domain conflicts first, then group (phylum, or eukaryote major clade).
Writes id, flag (0 none, 1 group, 2 domain), neighbours' majority domain and group.

With --skip-same-accession, neighbours from the sequence's own accession (the id up to its first ".", e.g. SILVA's
HG345195 in HG345195.864.2657) are passed over and the next ones in the graph taken instead: SILVA gives every SSU
gene of one INSDC record the same taxonomy, so such neighbours always agree and are no evidence (#11). A sequence
with fewer than 5 other-accession neighbours among the K is not flagged.

usage: conflicts.py OUT.tax.tsv graph.knn K out.tsv [--skip-same-accession]
"""
import sys
import numpy as np

args = [a for a in sys.argv[1:] if a != "--skip-same-accession"]
skip_acc = len(args) < len(sys.argv) - 1
taxf, knnf, K, out = args[0], args[1], int(args[2]), args[3]
with open(taxf) as tf:
    rows = [l.rstrip("\n").split("\t") for l in tf][1:]
N = len(rows)
G = np.fromfile(knnf, np.int32).reshape(N, K)
if skip_acc:
    _, acc = np.unique([r[0].split(".", 1)[0] for r in rows], return_inverse=True)
    acc = acc.astype(np.int32)
# the neighbours used, I (V marks real ones): the first 15 valid ones in graph order, other-accession only with
# --skip-same-accession; in chunks, so the K-wide temporaries stay small
I = np.zeros((N, 15), np.int32)
V = np.zeros((N, 15), bool)
for s in range(0, N, 1 << 20):
    g = G[s:s + (1 << 20)]
    v = g >= 0
    if skip_acc:
        v &= acc[np.maximum(g, 0)] != acc[s:s + len(g), None]
    col = np.argsort(~v, axis=1, kind="stable")[:, :15]
    V[s:s + len(g)] = np.take_along_axis(v, col, 1)
    I[s:s + len(g)] = np.maximum(np.take_along_axis(g, col, 1), 0)
del G
NV = V.sum(1)

def check(labels):
    names = sorted(set(labels) - {""})
    ix = {n: i for i, n in enumerate(names)}
    L = np.array([ix.get(x, -1) for x in labels])
    NL = np.where(V, L[I], -2)
    n = np.maximum(NV, 1)
    same = (NL == L[:, None]).sum(1) / n
    maj = np.array([np.bincount(r[r >= 0]).argmax() if (r >= 0).any() else -1 for r in NL])
    majf = (NL == maj[:, None]).sum(1) / n
    has_maj = (maj >= 0) & (majf >= 0.6) & (NV >= 5)
    return (L >= 0) & (same <= 0.2) & has_maj, [names[m] if m >= 0 else "" for m in maj], has_maj

dom = [r[1] for r in rows]
cd, md, _ = check(dom)
cg, mg, _ = check([r[1] + ";" + r[2] if r[2] else "" for r in rows])
_, mgu, hgu = check([r[1] + ";" + (r[2] or "?") if r[1] else "" for r in rows])
flag = np.where(cd, 2, np.where(cg, 1, 0))
with open(out, "w") as f:
    f.write("id\tflag\tneighbour_domain\tneighbour_group\n")
    for r, fl, a, b, bu, hu in zip(rows, flag, md, mg, mgu, hgu):
        d, _, g = b.partition(";")
        du, _, gu = bu.partition(";")
        nd = d if fl == 1 else (a or d)
        if fl == 1:
            ng = g
        elif fl == 2:
            ng = gu if (hu and du == a) else ""
        else:
            ng = g if d == a else ""
        f.write(f"{r[0]}\t{fl}\t{nd}\t{ng}\n")
print(f"{(flag == 2).sum()} domain and {(flag == 1).sum()} group conflicts of {N}")
