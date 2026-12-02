#!/usr/bin/env python3
"""LTP entries -> traits on another SSU reference's globe (for pack_globe.py --traits), matched by INSDC accession.

  traits.tsv   id (the other reference's row id), ltp, ltp_type_strain, ltp_type_species: 1 when the row's
               accession is an LTP entry, a type strain, the type species of its genus
  matches.tsv  LTP id, accession, reference id: one line per match

A SILVA id is ACCESSION.VERSION.START.STOP, so the accession is the text before the first dot. Several SILVA rows
can share an accession (one per rRNA gene or region); all of them are marked. An LTP accession that carries a
version or a prefix (NZ_ ... 000000) is matched on the part before the first dot. Only rows that match are
written: pack_globe.py gives the others no traits. A type strain that is not an NR99 representative has no row on
an NR99 globe and is counted as unmatched.

usage: ltp_traits.py OUT.xref.tsv REFERENCE.fasta[.gz] traits.tsv matches.tsv
"""
import gzip, sys

xref, ref, out, mout = sys.argv[1:5]
ltp = {}  # accession -> (ids, type_strain, type_species), any entry sharing the accession
with open(xref) as f:
    next(f)
    for line in f:
        i, acc, _, _, ts, tsp = line.rstrip("\n").split("\t")
        acc = acc.split(".")[0]
        if not acc: continue
        e = ltp.setdefault(acc, [[], 0, 0])
        e[0].append(i); e[1] |= int(ts); e[2] |= int(tsp)
hit, n = set(), 0
op = gzip.open if ref.endswith(".gz") else open
with op(ref, "rt") as f, open(out, "w") as o, open(mout, "w") as m:
    o.write("id\tltp\tltp_type_strain\tltp_type_species\n"); m.write("ltp_id\taccession\treference_id\n")
    for line in f:
        if line[0] != ">": continue
        n += 1
        rid = line[1:].split(None, 1)[0]
        acc = rid.split(".")[0]
        if acc in ltp:
            ids, ts, tsp = ltp[acc]
            o.write(f"{rid}\t1\t{ts}\t{tsp}\n")
            for i in ids: m.write(f"{i}\t{acc}\t{rid}\n")
            hit.add(acc)
print(f"{n} reference rows; {len(hit)} of {len(ltp)} LTP accessions matched "
      f"({sum(ltp[a][1] for a in hit)} of {sum(e[1] for e in ltp.values())} type strains) -> {out}")
