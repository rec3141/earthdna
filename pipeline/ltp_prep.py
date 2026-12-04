#!/usr/bin/env python3
"""LTP / LTPlus (All-Species Living Tree) sequences -> inputs for the globe, same outputs as silva_prep.py.

  OUT.fsb         k-mer counts (uint16, fastsne's FSB2 binary input; rows in fasta order)
  OUT.tax.tsv     id, domain, group, phylum, class, order, family, genus, species, lineage_rank, lineage, organism
  OUT.anchor      group ids for fastsne --anchor-file: domain, group, class, order (-1 = rank missing)
  OUT.traits.tsv  id, type_strain, type_species: for pack_globe.py --traits on this globe
  OUT.xref.tsv    id, accession, name, full_name, type_strain, type_species: the INSDC accession of every row
                  (ltp_traits.py joins it to another reference's ids)

Two input layouts are read, chosen by the table's first line:

  LTPlus table  (ltplus_*.csv: ';'-separated with a header name;full_name;acc;taxonomy LTP;fullname_ltp;tax_ltp;
                type species;type strain;nuc) with ltplus_*_compressed.fasta (">NAME  1460 bp  rna", sequence in
                blocks of ten, U, no gaps). The row id is `name`, the ARB name, which is unique; `acc` is not (one
                accession can carry several rRNA genes). The file mixes encodings (UTF-8, cp1252, a Mac Roman
                no-break space), is CRLF, and pads some names with a trailing no-break space; every line is decoded
                on its own and names are stripped.
  LTP table     (LTP_10_2024.csv: tab-separated, no header: accession, name, lineage Domain;Phylum;Class;Order;
                Family;Genus, a flag, "type sp." or empty) with LTP_*_compressed.fasta(.gz) (">ACC<TAB>name<TAB>
                lineage"). Every entry is a type strain; the id is the accession.

LTPlus ranks. `tax_ltp` holds the nomenclatural lineage Domain;Phylum;Class;Order;Family;Genus for the rows that
carry a validly published name (all type strains); it is used when it has exactly those six levels. The other rows
(sequences from uncultured or unnamed organisms) are placed by `taxonomy LTP`, the tree path, which is not one rank
per position: `~N` after a name is a disambiguation number, `noname~N` a placeholder, `p__`/`c__`/`o__`/`f__`/`g__`
prefixes name the rank, and names joined by `_` or `~` or `-` in one element are collapsed nodes (lowest rank first).
Clean elements take their rank from their position; collapsed ones, and everything after them, from a name -> rank
table learnt from the clean elements of the same file, then from the name's ending (-aceae, -ales, -ota).

Species come from `fullname_ltp` when it is a binomial, otherwise from the source organism (`full_name`) under
silva_prep.py's rule: kept only when its genus matches the row's genus.

usage: ltp_prep.py TABLE.csv FASTA[.gz] OUT [--k 5]
"""
import argparse, collections, csv, gzip, io, re, struct, sys
import numpy as np

RANKS = ("domain", "phylum", "class", "order", "family", "genus")
PREFIX = {"p": 1, "c": 2, "o": 3, "f": 4, "g": 5}
BAD = re.compile(r"^(uncultured|unidentified|unclassified|metagenome|environmental|bacterium|archaeon|eukaryote|"
                 r"marine|soil|freshwater|human|mouse|gut)$", re.I)


def decode(b):
    try:
        return b.decode("utf-8")
    except UnicodeDecodeError:
        # in these lines 0xCA is a Mac Roman no-break space (cp1252 would read it as E-circumflex)
        return b.replace(b"\xca", b" ").decode("cp1252", errors="replace")


def tidy(s):
    return s.strip("  Ê\r\n\t").replace(" ", " ")


def opener(path):
    return gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")


def read_table(path):
    """-> list of dicts: id, accession, name, full_name, type_strain, type_species, path, tax_ltp, species_ltp"""
    with open(path, "rb") as f:
        lines = [decode(l.rstrip(b"\r\n")) for l in f.read().split(b"\n") if l.strip()]
    if lines[0].startswith("name;"):
        out = []
        for r in csv.DictReader(io.StringIO("\n".join(lines)), delimiter=";"):
            out.append(dict(id=tidy(r["name"]), accession=tidy(r["acc"]), name=tidy(r["fullname_ltp"]) or tidy(r["full_name"]),
                            full_name=tidy(r["full_name"]), type_strain=int(r["type strain"].strip() == "T"),
                            type_species=int(r["type species"].strip() == "T"), path=tidy(r["taxonomy LTP"]),
                            tax_ltp=tidy(r["tax_ltp"]), species_ltp=tidy(r["fullname_ltp"])))
        return out
    out = []
    for l in lines:
        c = [tidy(x) for x in l.split("\t")] + [""] * 5
        out.append(dict(id=c[0], accession=c[0], name=c[1], full_name=c[1], type_strain=1, type_species=int(c[4] == "type sp."),
                        path="", tax_ltp=c[2], species_ltp=c[1]))
    return out


def split_names(el):
    """one path element -> (names lowest rank first as written, collapsed?, explicit rank or None)"""
    el = el.strip()
    m = re.match(r"^([a-z0-9])__(.+)$", el)
    if m:  # a prefixed name is one name, whatever punctuation it carries
        return [re.sub(r"~\d+$", "", m.group(2)).replace('"', "")], False, PREFIX.get(m.group(1))
    el = re.sub(r"~\d+$", "", el)
    if el.startswith('"Candidatus') and not re.search(r'"[_~]|[_~]"', el):
        return [el.replace('"', "")], False, None
    parts = [p for p in re.split(r"_|~|-(?=[A-Z\"])", el) if p]
    names = [re.sub(r"~\d+$", "", p).replace('"', "").strip() for p in parts if not p.isdigit()]
    return names, len(names) > 1, None


def suffix_rank(n):
    n = n.replace("Candidatus ", "")
    if n.endswith("aceae"): return 4
    if n.endswith("ales"): return 3
    if n.endswith("ota"): return 1
    return None


def walk(path, lut=None, learn=None):
    """tree path -> {rank index: name}. learn collects name -> rank from clean positions; lut resolves collapsed ones."""
    els = [e for e in path.split("/") if e]
    R, ptr = {}, 0
    for i, el in enumerate(els):
        last = i == len(els) - 1
        names, collapsed, rank = split_names(el)
        if not names: continue
        if names[0].startswith("noname"):
            if ptr is not None: ptr += 1
            continue
        if not collapsed and rank is None and ptr is not None and ptr < len(RANKS):
            r = ptr
            sr = suffix_rank(names[0])
            if sr is not None and sr in (3, 4) and sr != ptr and ptr in (3, 4, 5) and sr not in R: r = sr  # -ales / -aceae off its slot
            elif sr is not None and sr > ptr: r = sr                       # a rank the tree path skipped
            elif lut and lut.get(names[0], 0) > ptr: r = lut[names[0]]
            elif ptr == 4 and last and sr is None: r = 5                   # a genus straight under its order
            R.setdefault(r, names[0])
            if learn is not None: learn[names[0]][r] += 1
            ptr = r + 1
        elif not collapsed and rank is not None:
            R.setdefault(rank, names[0]); ptr = rank + 1
        else:
            for j, n in enumerate(names):
                r = (lut or {}).get(n)
                if r is None: r = suffix_rank(n)
                if r is None and last and j == 0 and not (lut and n in lut): r = 5
                if r is None and j > 0 and 2 not in R: r = 2                   # what is left after genus, family, order, phylum
                if r is not None: R.setdefault(r, n)
            ptr = None
    return {k: v for k, v in R.items() if k < len(RANKS)}


def binomial(org):
    w = org.replace("[", "").replace("]", "").split()
    if w and w[0] == "Candidatus": w = w[1:]
    if len(w) < 2 or not re.fullmatch(r"[A-Z][a-z]+", w[0]) or not re.fullmatch(r"[a-z][a-z-]+", w[1]): return None
    if BAD.match(w[0]) or w[1] in ("sp", "bacterium", "archaeon", "endosymbiont", "symbiont", "clone", "isolate", "genomosp"): return None
    return w[0] + " " + w[1]


def clean(x):
    return "" if not x or x == "Incertae Sedis" or x.startswith("noname") else x


def taxonomy(r, lut):
    R = walk(r["path"], lut) if r["path"] else {}
    t = tidy(r["tax_ltp"])
    if len(t) > 1 and t[0] == t[-1] == '"': t = t[1:-1]  # some rows carry the whole lineage in quotes
    tl = [tidy(x).replace('"', "") for x in t.split(";")]
    while tl and not tl[-1]: tl.pop()
    if len(tl) > 6:  # a blank or a repeated name in the middle: drop it when that leaves one name per rank
        flat = [x for i, x in enumerate(tl) if x and (i == 0 or x != tl[i - 1])]
        if len(flat) == 6: tl = flat
    if len(tl) == 6 and tl[0] in ("Bacteria", "Archaea"):
        R = dict(enumerate(tl))
    dom = R.get(0, "")
    g = clean(R.get(5))
    sp = binomial(r["species_ltp"]) if r["species_ltp"] else None
    if not sp and not r["species_ltp"]:
        sp = binomial(r["full_name"])
        gw = [x.split()[0] for x in g.replace("Candidatus ", "").split("-") if x.split()]
        if sp and sp.split()[0] not in gw: sp = None
    lin_rank, lin = "", ""
    for rk, ix in (("family", 4), ("order", 3), ("class", 2), ("phylum", 1)):
        if clean(R.get(ix)): lin_rank, lin = rk, R[ix]; break
    return [dom, clean(R.get(1)), clean(R.get(1)), clean(R.get(2)), clean(R.get(3)), clean(R.get(4)), g, sp or "",
            lin_rank, lin, r["full_name"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table"); ap.add_argument("fasta"); ap.add_argument("out")
    ap.add_argument("--k", type=int, default=5)
    a = ap.parse_args()

    recs = read_table(a.table)
    by_id = {}
    for r in recs:
        if r["id"] in by_id: sys.exit(f"duplicate id {r['id']} in {a.table}")
        by_id[r["id"]] = r
    learn = collections.defaultdict(collections.Counter)
    for r in recs:
        if r["path"]: walk(r["path"], None, learn)
    lut = {n: c.most_common(1)[0][0] for n, c in learn.items()}

    k = a.k
    lut_nt = np.full(256, 255, np.uint8)
    for i, c in enumerate(b"ACGU"): lut_nt[c] = i; lut_nt[c + 32] = i
    lut_nt[ord("T")] = lut_nt[ord("t")] = 3
    pw = (4 ** np.arange(k - 1, -1, -1)).astype(np.int64)

    def counts(s):
        c = lut_nt[np.frombuffer(s, np.uint8)]
        bad = c > 3
        c = np.where(bad, 0, c).astype(np.int64)
        if len(c) < k: return np.zeros(4 ** k, np.float32)
        w = np.lib.stride_tricks.sliding_window_view(c, k) @ pw
        ok = ~np.lib.stride_tricks.sliding_window_view(bad, k).any(1)  # skip k-mers spanning ambiguity codes
        return np.bincount(w[ok], minlength=4 ** k).astype(np.float32)

    ids, rows = [], []
    fsb = open(a.out + ".fsb", "wb")
    fsb.write(b"FSB2" + struct.pack("<iq", 4 ** k, 0))  # N patched at the end

    def flush(seq):
        # alignment gaps ('.' '-') and the blanks between blocks are not bases; other IUPAC codes are skipped by counts()
        s = re.sub(rb"[\s.\-]", b"", b"".join(seq))
        c = counts(s)
        if c.max(initial=0) > 65535: raise SystemExit(f"{ids[-1]}: a k-mer count above 65535 does not fit FSB2")
        fsb.write(c.astype(np.uint16).tobytes())

    seq, seen = None, set()
    with opener(a.fasta) as f:
        for line in f:
            if line[:1] == b">":
                if seq is not None: flush(seq)
                head = decode(line[1:]).rstrip("\r\n")
                sid = tidy(re.split(r"[\s]", head, maxsplit=1)[0])
                if sid not in by_id: sys.exit(f"fasta id {sid} has no row in {a.table}")
                if sid in seen: sys.exit(f"duplicate fasta id {sid}")
                seen.add(sid)
                ids.append(sid); rows.append(taxonomy(by_id[sid], lut)); seq = []
            else:
                seq.append(line.strip())
    if seq is not None: flush(seq)
    missing = len(by_id) - len(seen)
    if missing: print(f"warning: {missing} table rows have no fasta record and are left out", file=sys.stderr)
    fsb.write("\n".join(ids).encode())
    fsb.seek(8); fsb.write(struct.pack("<q", len(ids))); fsb.close()

    cols = ["domain", "group", "phylum", "class", "order", "family", "genus", "species", "lineage_rank", "lineage", "organism"]
    with open(a.out + ".tax.tsv", "w") as f:
        f.write("id\t" + "\t".join(cols) + "\n")
        for i, r in zip(ids, rows): f.write(i + "\t" + "\t".join(x.replace("\t", " ") for x in r) + "\n")
    with open(a.out + ".traits.tsv", "w") as f:
        f.write("id\ttype_strain\ttype_species\n")
        for i in ids: f.write(f"{i}\t{by_id[i]['type_strain']}\t{by_id[i]['type_species']}\n")
    with open(a.out + ".xref.tsv", "w") as f:
        f.write("id\taccession\tname\tfull_name\ttype_strain\ttype_species\n")
        for i in ids:
            r = by_id[i]
            f.write("\t".join(x.replace("\t", " ") for x in (i, r["accession"], r["name"], r["full_name"], str(r["type_strain"]), str(r["type_species"]))) + "\n")
    codes = []
    for j, deep in ((0, 1), (1, 2), (3, 4), (4, 5)):  # domain, group, class, order; nested so names repeat safely
        ix, col = {}, []
        for r in rows:
            key = ";".join(r[:deep]) if r[j] else None
            col.append(ix.setdefault(key, len(ix)) if key else -1)
        codes.append(col)
    with open(a.out + ".anchor", "w") as f:
        for row in zip(*codes): f.write(" ".join(map(str, row)) + "\n")
    print(f"{len(ids)} sequences, {4 ** k} {k}-mer columns -> {a.out}.fsb / .tax.tsv / .anchor / .traits.tsv / .xref.tsv")


if __name__ == "__main__":
    main()
