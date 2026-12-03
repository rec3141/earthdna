#!/usr/bin/env python3
"""Check which cell compartment SILVA's organelle-labelled SSU genes come from, and relabel the ones in the wrong place.

SILVA gives every INSDC record one taxonomy path for all the SSU genes in it. A plant chromosome assembly holds
hundreds of nuclear 18S copies and a few chloroplast- or mitochondrion-derived genes (organelle DNA inserted into the
nucleus). When the record's path is an organelle, every 18S copy carries it: in SILVA 144 SSURef about 75,000 nuclear
18S are labelled Chloroplast and 60,000 Mitochondria. This script calls each gene's compartment from its sequence,
by blastn against a panel whose compartment comes from the submitter's record, not from SILVA's taxonomy:

  plastid   EMBL division PLN, /organelle plastid*
  mito      EMBL division PLN, /organelle mitochondrion (genes that look plastid or nuclear removed: plant
            mitochondrial genomes carry plastid DNA)
  nuclear   EMBL division PLN, no /organelle, a submitter-annotated 18S rRNA (not an RNAmmer prediction)

Queried: every gene labelled Chloroplast or Mitochondria, and every eukaryote-labelled gene from a PLN record whose
length is unlike nuclear 18S (< 1560 or > 1880 nt). A gene's call is its best hit's compartment, given >= 85% identity
over >= 60% of the gene; genes with no such hit keep SILVA's label. Relabelled genes take SILVA's own path for their
new compartment: nuclear genes the most common eukaryote path of their host genus in the same fasta (else the path of
their best nuclear hit), plastid and mitochondrial genes SILVA's Chloroplast or Mitochondria path.

  OUT.organelle.tsv  every queried gene: id, silva_label, length, call, pident, hit, relabel (path;organism or empty)
  OUT.relabel.tsv    id, new header taxonomy, for silva_prep.py --relabel
  OUT.notes.tsv      id, note, for pack_globe.py --notes (the viewer shows the note on hover)
  OUT.panel.tsv      the cleaned reference panel: id, compartment

needs blastn and makeblastdb on PATH.
usage: organelle_check.py SILVA_..._trunc.fasta.gz SILVA_....full_metadata.gz OUT [--threads 16] [--per 1500]
"""
import argparse, collections, gzip, os, random, re, subprocess, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("fasta"); ap.add_argument("metadata"); ap.add_argument("out")
ap.add_argument("--threads", type=int, default=16)
ap.add_argument("--per", type=int, default=1500, help="panel genes per compartment")
ap.add_argument("--min-ident", type=float, default=85.0); ap.add_argument("--min-cover", type=float, default=0.6)
a = ap.parse_args()

# ---- metadata: panel candidates and PLN records
cand, pln = collections.defaultdict(list), set()
with gzip.open(a.metadata, "rt", errors="replace") as f:
    ix = {c: j for j, c in enumerate(next(f).rstrip("\n").split("\t"))}
    for line in f:
        r = line.rstrip("\n").split("\t")
        if r[ix["embl_division"]] != "PLN": continue
        k = f"{r[0]}.{r[1]}.{r[2]}"
        pln.add(k)
        o, src = r[ix["organelle"]].lower(), r[ix["ann_src_slv"]]
        if o.startswith("plastid"): cand["plastid"].append(k)
        elif o == "mitochondrion": cand["mito"].append(k)
        elif not o and r[ix["embl_class"]] == "STD" and "EMBL-EBI/ENA" in src and "RNAmmer" not in src \
                and "18S" in r[ix["description"]]:
            cand["nuclear"].append(k)
rng = random.Random(1)
panel = {k: c for c, ks in cand.items() for k in rng.sample(ks, min(a.per, len(ks)))}
print(" ".join(f"{c} {len(ks)} candidates," for c, ks in cand.items()), f"panel {len(panel)}")

# ---- fasta: panel and query sequences, eukaryote paths by genus
LABEL = lambda path: ("Chloroplast" if ";Chloroplast;" in path else "Mitochondria" if ";Mitochondria;" in path
                      else "Eukaryota" if path.startswith("Eukaryota;") else "")
def genus(org):
    w = org.replace("[", "").replace("]", "").split()
    if w and w[0] == "Candidatus": w = w[1:]
    return w[0] if w and re.fullmatch(r"[A-Z][a-z]+", w[0]) else ""
tmp = tempfile.mkdtemp(prefix="organelle_", dir=os.path.dirname(os.path.abspath(a.out)) or ".")
P = lambda n: os.path.join(tmp, n)
by_genus = collections.defaultdict(collections.Counter)
organelle_path = collections.defaultdict(collections.Counter)
info = {}  # query id -> (label, organism, length)
paths = {}  # panel id -> header path
def flush(sid, tx, seq):
    if sid is None: return
    path, _, org = tx.rpartition(";")
    lab, s = LABEL(path), "".join(seq).replace("U", "T").replace("u", "t")
    if lab == "Eukaryota": by_genus[genus(org)][path] += 1
    elif lab: organelle_path[lab][path] += 1
    q = lab in ("Chloroplast", "Mitochondria") or (lab == "Eukaryota" and sid in pln and not 1560 <= len(s) <= 1880)
    if q:
        info[sid] = (lab, org, len(s)); qf.write(f">{sid}\n{s}\n")
    if sid in panel:
        paths[sid] = path; pf.write(f">{sid}\n{s}\n")
with gzip.open(a.fasta, "rt") as f, open(P("panel.fa"), "w") as pf, open(P("queries.fa"), "w") as qf:
    sid = tx = None; seq = []
    for line in f:
        if line[0] == ">":
            flush(sid, tx, seq)
            sid, _, tx = line[1:].rstrip("\n").partition(" "); seq = []
        else:
            seq.append(line.strip())
    flush(sid, tx, seq)
print(f"{len(info)} genes queried")

def blast(query, db, out, extra=()):
    subprocess.run(["blastn", "-task", "megablast", "-query", query, "-db", db, "-outfmt",
                    "6 qseqid sseqid pident length qlen bitscore", "-max_target_seqs", "5", "-evalue", "1e-30",
                    "-num_threads", str(a.threads), "-out", out, *extra], check=True)
    for line in open(out):
        q, s, pid, ln, ql, bs = line.split("\t")
        yield q, s, float(pid), int(ln), int(ql), float(bs)
def makedb(ids, name):
    with open(P("panel.fa")) as f, open(P(name + ".fa"), "w") as o:
        keep = False
        for line in f:
            if line[0] == ">": keep = line[1:].strip() in ids
            if keep: o.write(line)
    subprocess.run(["makeblastdb", "-in", P(name + ".fa"), "-dbtype", "nucl", "-out", P(name)], check=True,
                   stdout=subprocess.DEVNULL)
    return P(name)

# ---- clean the panel: drop mitochondrial-record genes that look plastid or nuclear, nuclear genes that look plastid
ofc = lambda c: {k for k, v in panel.items() if v == c and k in paths}
drop = set()
for c, against in (("mito", "plastid"), ("nuclear", "plastid"), ("mito", "nuclear")):
    db = makedb(ofc(against), against)
    makedb(ofc(c), c + "_q")
    for q, s, pid, ln, ql, bs in blast(P(c + "_q.fa"), db, P(f"{c}_vs_{against}.tsv")):
        if pid >= 90 and ln >= 0.7 * ql: drop.add(q)
clean = {k: v for k, v in panel.items() if k in paths and k not in drop}
print("clean panel:", dict(collections.Counter(clean.values())))
with open(a.out + ".panel.tsv", "w") as o:
    o.write("id\tcompartment\n"); o.writelines(f"{k}\t{v}\n" for k, v in clean.items())
db = makedb(set(clean), "clean")

# ---- call every query
best, nuc_hit = {}, {}
for q, s, pid, ln, ql, bs in blast(P("queries.fa"), db, P("hits.tsv")):
    if pid < a.min_ident or ln < a.min_cover * ql: continue
    if q not in best or bs > best[q][2]: best[q] = (clean[s], s, bs, pid)
    if clean[s] == "nuclear" and (q not in nuc_hit or bs > nuc_hit[q][1]): nuc_hit[q] = (s, bs)

TOP = lambda c: c.most_common(1)[0][0] if c else ""
target = {"plastid": TOP(organelle_path["Chloroplast"]), "mito": TOP(organelle_path["Mitochondria"])}
CALLED = {"plastid": "chloroplast 16S rRNA", "mito": "mitochondrial SSU rRNA", "nuclear": "nuclear 18S rRNA"}
SAYS = {"Chloroplast": "Chloroplast", "Mitochondria": "Mitochondria", "Eukaryota": "nuclear (eukaryote)"}
matches = {"Chloroplast": "plastid", "Mitochondria": "mito", "Eukaryota": "nuclear"}
n = collections.Counter()
with open(a.out + ".organelle.tsv", "w") as o, open(a.out + ".relabel.tsv", "w") as rl, open(a.out + ".notes.tsv", "w") as nt:
    o.write("id\tsilva_label\tlength\tcall\tpident\thit\trelabel\n"); rl.write("id\ttaxonomy\n"); nt.write("id\tnote\n")
    for q, (lab, org, length) in info.items():
        c, hit, _, pid = best.get(q, ("none", "", 0, 0))
        new = ""
        if c != "none" and c != matches[lab]:
            if c == "nuclear":
                path = TOP(by_genus.get(genus(org), collections.Counter())) or paths.get(nuc_hit.get(q, ("",))[0], "")
            else:
                path = target[c]
            if path:
                new = f"{path};{org}"
                rl.write(f"{q}\t{new}\n")
                nt.write(f"{q}\tSILVA 144 labels this {SAYS[lab]}, but its sequence is {CALLED[c]}: relabelled\n")
        n[(lab, c, bool(new))] += 1
        o.write(f"{q}\t{lab}\t{length}\t{c}\t{pid:g}\t{hit}\t{new}\n")
print("silva_label, call, relabelled: count")
for k, v in sorted(n.items(), key=lambda t: -t[1]): print(f"  {k[0]:12s} {k[1]:8s} {'yes' if k[2] else 'no ':3s} {v}")
print(f"{sum(v for k, v in n.items() if k[2])} relabelled -> {a.out}.relabel.tsv, {a.out}.notes.tsv; work files in {tmp}")
