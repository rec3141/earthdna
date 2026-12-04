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
carry a validly published name (all type strains), when it has exactly those six levels; `taxonomy LTP`, the tree
path, places every row. The path is not one rank per position: `~N` after a name is a disambiguation number,
`noname~N` and `X_incertae_sedis` placeholders, `p__`/`c__`/`o__`/`f__`/`g__` prefixes name the rank, and names joined
by `_` or `~` or `-` in one element are collapsed nodes. Clean elements take their rank from their position unless
their ending says otherwise (-aceae, -ales, -iia, -ota, -phyceae); names in collapsed ones from a name -> rank table
learnt from the clean elements of the same file, then from their ending, and an unknown one is the class.

Phylum to family come from the tree path, which has the current names (Bacteroidota, Desulfobulbia, Tissierellales),
and from the nomenclature where the path has none; the genus from the nomenclature, which spells it right where the
path has typos (Pandorea). unify() then gives each name one spelling and one parent across the table (see there).
Species come from `fullname_ltp` when it is a binomial, and its genus is the row's genus; otherwise from the source
organism (`full_name`), kept when its genus matches the row's genus or, for a row the tree places above genus, when
that genus is in the table at the row's place.

usage: ltp_prep.py TABLE.csv FASTA[.gz] OUT [--k 5]
"""
import argparse, collections, csv, difflib, gzip, io, re, struct, sys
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
    m = re.match(r"^([a-zA-Z0-9])__(.+)$", el)
    if m:  # a prefixed name is one name, whatever punctuation it carries; some prefixes are upper case (F__)
        return [re.sub(r"~\d+$", "", m.group(2)).replace('"', "")], False, PREFIX.get(m.group(1).lower())
    el = re.sub(r"~\d+$", "", el)
    if re.fullmatch(r"[^_~]+_incertae_sedis", el): return ["noname"], False, None  # a rank held open
    el = re.sub(r"[~_\]\[]+$", "", el)  # a dangling separator or bracket (...~Bacillota~])
    el, ins = re.subn(r"[_~][^_~]+_incertae_sedis$", "", el)  # Neiella_Alteromonadales_incertae_sedis: the genus alone
    if ins: return [el.replace('"', "")], True, None    # read as a collapsed node, so a last one is a genus
    if el.startswith('"Candidatus') and not re.search(r'"[_~]|[_~]"', el):
        return [el.replace('"', "")], False, None
    parts = [p for p in re.split(r"_|~|-(?=[A-Z\"])", el) if p]
    names = [re.sub(r"~\d+$", "", p).replace('"', "").strip() for p in parts if not p.isdigit()]
    return names, len(names) > 1, None


def suffix_rank(n):
    n = n.replace("Candidatus ", "")
    if n.endswith("phyceae"): return 2              # cyanobacterial classes (Chroococcophyceae)
    if re.search(r"ceae$|aceaee$", n): return 4  # with the path's misspellings (Budvicicceae, Sphaerotilaceaee)
    if n.endswith("ales"): return 3
    if n.endswith("iia"): return 2
    if n.endswith("ota"): return 1
    return None


def walk(path, lut=None, learn=None):
    """tree path -> {rank index: name}. learn collects name -> rank from clean positions; lut resolves collapsed ones."""
    els = [e for e in path.split("/") if e]
    R, ptr, prev, after = {}, 0, None, False  # after: a collapsed node came earlier, so positions are unsure
    for i, el in enumerate(els):
        last = i == len(els) - 1
        names, collapsed, rank = split_names(el)
        if not names: continue
        if names == prev or (not collapsed and names[0] in R.values()): continue  # a node repeated under itself
                                                                                 # (Chloroflexota~1/Chloroflexota~1)
        prev = names
        if names[0].startswith("noname"):
            if ptr is not None: ptr += 1
            continue
        if not collapsed and rank is None and ptr is not None and ptr < len(RANKS):
            r = ptr
            sr = suffix_rank(names[0])
            if sr is not None and sr != ptr:                               # a rank ending off its slot: the ending wins
                r = sr
                if r in R: R[r] = names[0]                                 # under a placeholder of that rank (o__S36-B12)
            elif lut and lut.get(names[0], 0) > ptr: r = lut[names[0]]
            elif last and sr is None and (ptr == 4 or after and not (lut and names[0] in lut)):
                r = 5                                                      # a genus straight under its order
            R.setdefault(r, names[0])
            if learn is not None: learn[names[0]][r] += 1
            ptr = r + 1
        elif not collapsed and rank is not None:
            R.setdefault(rank, names[0]); ptr = rank + 1
        else:
            # names of known rank first; an unknown one is the class when that is free (Mollicutes_Mycoplasmatota,
            # Thermodesulfobacteriota_Desulfobacteria, Desulfobulbales_Desulfobulbia), the others take the free ranks
            # below the highest known one
            known = {}
            for j, n in enumerate(names):
                r = (lut or {}).get(n)
                if r is None: r = suffix_rank(n)
                if r is None and last and j == 0 and not (lut and n in lut): r = 5
                known[j] = r
            for j, r in known.items():
                if r is not None: R.setdefault(r, names[j])
            above = [r for r in known.values() if r is not None]
            cur = min(above) if above else max(R, default=0)
            for j in range(len(names) - 1, -1, -1):
                if known[j] is not None: continue
                r = 2 if 2 not in R and cur < 2 or 2 not in R and min(above, default=9) > 2 else \
                    next((x for x in range(cur + 1, len(RANKS)) if x not in R), None)
                if r is not None: R[r] = names[j]; cur = r
            ptr, after = (max(R) + 1 if R else None), True
    return {k: v for k, v in R.items() if k < len(RANKS)}


def binomial(org):
    w = org.replace("[", "").replace("]", "").split()
    if w and w[0] == "Candidatus": w = w[1:]
    if len(w) < 2 or not re.fullmatch(r"[A-Z][a-z]+", w[0]) or not re.fullmatch(r"[a-z][a-z-]+", w[1]): return None
    if BAD.match(w[0]) or w[1] in ("sp", "bacterium", "archaeon", "endosymbiont", "symbiont", "clone", "isolate", "genomosp"): return None
    return w[0] + " " + w[1]


def clean(x):
    return "" if not x or x == "Incertae Sedis" or x.startswith("noname") else x


ACC = re.compile(r"^[A-Z]{1,2}_?\d{5,}(\.\d+)?$")
COL = (0, 2, 3, 4, 5, 6)  # tax.tsv column of each rank in RANKS


def taxonomy(r, lut, pairs, seen):
    """-> tax.tsv row. pairs counts (nomenclature name, tree name) that differ at one rank of one row; seen collects
    the nomenclature's and the species names' genera ("genus", by first four letters; "sp_genus") and how often each
    name is given ("count"), for unify() to pick between spellings."""
    P = walk(r["path"], lut) if r["path"] else {}
    t = tidy(r["tax_ltp"])
    if len(t) > 1 and t[0] == t[-1] == '"': t = t[1:-1]  # some rows carry the whole lineage in quotes
    tl = [tidy(x).replace('"', "") for x in t.split(";")]
    while tl and not tl[-1]: tl.pop()
    if len(tl) > 6:  # a blank or a repeated name in the middle: drop it when that leaves one name per rank
        flat = [x for i, x in enumerate(tl) if x and (i == 0 or x != tl[i - 1])]
        if len(flat) == 6: tl = flat
    T = dict(enumerate(tl)) if len(tl) == 6 and tl[0] in ("Bacteria", "Archaea") else {}
    if T.get(5):  # a genus followed by accessions (Echinimonas JX072970 JX072970)
        w = T[5].split()
        T[5] = " ".join(x for x in w if not ACC.match(x))
    sb = binomial(r["species_ltp"]) if r["species_ltp"] else None
    if sb: seen["sp_genus"].add(sb.split()[0])
    for n in (sb and sb.split()[0], T.get(5)):
        if clean(n): seen["genus"].setdefault(n[:4], set()).add(n.split()[0])
    for D in (T, P):
        for i, n in D.items():
            if clean(n): seen["count"][i][n] += 1
    for i in range(1, 6):
        if clean(T.get(i)) and clean(P.get(i)) and T[i] != P[i]: pairs[i][(T[i], P[i])] += 1
    # phylum to family from the tree (current names: Bacteroidota, Desulfobulbia, Tissierellales), the nomenclature where
    # the tree has none; the genus from the nomenclature, which spells it right where the tree has typos (Pandorea)
    R = dict(T)
    for i in range(5):
        if clean(P.get(i)): R[i] = P[i]
    if not clean(R.get(5)) and clean(P.get(5)): R[5] = P[5]
    g = clean(R.get(5))
    sp = binomial(r["species_ltp"]) if r["species_ltp"] else None
    if sp and sp.split()[0] != g.replace("Candidatus ", "").split(" ")[0]:
        g = sp.split()[0]  # the species name carries the genus (Nocardiopsis ganjiahuensis under genus Nocardioides)
    if not sp and not r["species_ltp"]:
        sp = binomial(r["full_name"])
        gw = [x.split()[0] for x in g.replace("Candidatus ", "").split("-") if x.split()]
        if sp and sp.split()[0] not in gw: sp = None
    return [R.get(0, ""), clean(R.get(1)), clean(R.get(1)), clean(R.get(2)), clean(R.get(3)), clean(R.get(4)), g, sp or "",
            "", "", r["full_name"]]


def unify(rows, pairs, seen):
    """One spelling and one parent per name across the table, so the globe's taxonomy is a tree.
    Spelling: two names the sources give at the same rank, nearly alike and standing for each other in at least 80% of
    the rows that carry either, are one name. A genus takes the spelling a species name uses, else the nomenclature's
    (Pandoraea, not the tree's Pandorea). A family, order, class or phylum takes the spelling better built on the stem
    of a genus in the table (Alcaligenaceae from Alcaligenes, not Alkaligenaceae; Anaerolineaceae from Anaerolinea, not
    Anaerolinaceae), the nomenclature's when both are equally well built, else the more common one. Two genera that
    both have species (Amphritea, Aliamphritea), and two names built on two genera (Aeromonadales, Alteromonadales),
    stay apart.
    Parent: each name, genus up to phylum, takes the parent most of its rows give, filling a missing one (the rows that
    keep stale names, Actinobacteria for Actinomycetota, follow the rest of their genus)."""
    genera, sp_genera, count = seen["genus"], seen["sp_genus"], seen["count"]
    def base(n, i):
        """how well a family, order, class or phylum name is built on a genus in the table: 2 when its stem is a genus
        less its ending (Chlorobi-um, Anaeroline-a, Alcaligen-es), 1 when it nearly is, 0 when not; and that genus"""
        n = n.replace("Candidatus ", "")
        stem = re.sub({4: r"aceae$", 3: r"ales$", 2: r"ia$|ii$|i$|es$", 1: r"ota$"}[i], "", n)
        if len(stem) < 4 or stem == n: return 0, None
        cands = genera.get(stem[:4], ())
        for g in cands:
            forms = {g, g + "i", g + "t"} | {g[:-len(e)] for e in ("ium", "um", "us", "a", "es", "is", "on", "ae") if g.endswith(e)}
            if stem in forms: return 2, g
        def lcp(g): return next((k for k, (x, y) in enumerate(zip(stem, g)) if x != y), min(len(stem), len(g)))
        g = max(cands, key=lcp, default=None)
        return (1, g) if g and lcp(g) >= len(stem) - 2 else (0, None)
    canon = {}
    for i in range(1, 6):
        byT, byP = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter)
        for (t, p), c in pairs[i].items(): byT[t][p] += c; byP[p][t] += c
        for (t, p), c in pairs[i].items():
            if difflib.SequenceMatcher(None, t, p).ratio() < 0.85: continue
            if c < 0.8 * sum(byT[t].values()) or c < 0.8 * sum(byP[p].values()): continue  # not one name spelt two ways
            if i == 5:
                if t in sp_genera and p in sp_genera: continue  # two genera with species (Amphritea, Aliamphritea)
                keep = p if p in sp_genera else t                # a species' genus, else the nomenclature's
            else:
                (st, gt), (sp_, gp) = base(t, i), base(p, i)
                if gt and gp and gt != gp: continue       # two names, each built on its own genus (Aeromonadales, Alteromonadales)
                if st != sp_: keep = t if st > sp_ else p  # the better built
                elif st: keep = t                         # equally well built: the nomenclature's
                else: keep = max((t, p), key=lambda n: (count[i][n], n == t))
            canon[(i, p if keep == t else t)] = keep
    def fix(i, n):
        while (i, n) in canon: n = canon[(i, n)]
        return n
    n_spell = 0
    for r in rows:
        for i in range(1, 6):
            n = r[COL[i]]
            if n and fix(i, n) != n: r[COL[i]] = fix(i, n); n_spell += 1
    n_parent = 0
    for i in range(5, 0, -1):  # genus -> family, ..., phylum -> domain
        c, pc = COL[i], COL[i - 1]
        votes = collections.defaultdict(collections.Counter)
        for r in rows:
            if r[c] and r[pc]: votes[r[c]][r[pc]] += 1
        best = {n: v.most_common(1)[0][0] for n, v in votes.items()}
        for r in rows:
            b = best.get(r[c])
            if b and r[pc] != b: r[pc] = b; n_parent += 1
    # a row the tree places above genus takes its organism's genus when that genus is in the table and sits where the
    # row does (Serratia ureilytica under Enterobacterales -> Serratia, Yersiniaceae)
    lineage = {}
    for r in rows:
        if r[6]: lineage.setdefault(r[6], [r[c] for c in COL[:5]])
    n_genus = 0
    for r in rows:
        b = None if r[6] else binomial(r[10])
        L = b and lineage.get(b.split()[0])
        if L and all(not r[c] or r[c] == x for c, x in zip(COL[:5], L)):
            for c, x in zip(COL[:5], L): r[c] = x
            r[6], r[7] = b.split()[0], b; n_genus += 1
    for r in rows:
        r[1] = r[2]  # group: the phylum, as for SILVA's prokaryotes
        r[8], r[9] = "", ""
        for rk, c in (("family", 5), ("order", 4), ("class", 3), ("phylum", 2)):
            if r[c]: r[8], r[9] = rk, r[c]; break
        if r[7] and r[6] and r[7].split()[0] != r[6].replace("Candidatus ", "").split(" ")[0]: r[7] = ""
    return canon, n_spell, n_parent, n_genus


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
    pairs = collections.defaultdict(collections.Counter)
    names = {"genus": {}, "sp_genus": set(), "count": collections.defaultdict(collections.Counter)}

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
                ids.append(sid); rows.append(taxonomy(by_id[sid], lut, pairs, names)); seq = []
            else:
                seq.append(line.strip())
    if seq is not None: flush(seq)
    missing = len(by_id) - len(seen)
    if missing: print(f"warning: {missing} table rows have no fasta record and are left out", file=sys.stderr)
    canon, n_spell, n_parent, n_genus = unify(rows, pairs, names)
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
    print(f"{len(canon)} spellings merged ({n_spell} names), {n_parent} parents made consistent, "
          f"{n_genus} genera from the organism name")
    print(f"{len(ids)} sequences, {4 ** k} {k}-mer columns -> {a.out}.fsb / .tax.tsv / .anchor / .traits.tsv / .xref.tsv")


if __name__ == "__main__":
    main()
