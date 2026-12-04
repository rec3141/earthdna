#!/usr/bin/env python3
"""Pack fastsne sphere layouts + taxonomy into the files viewer/globe.html loads (all served as text, since
artifact hosts and some static hosts refuse binary types):

  globe.json        names (groups, genera, lineages, species), counts, layouts
  pos.b64.txt       first layout lon, lat (uint16 each) + group (uint8), base64
  tax.b64.txt       genus, lineage (uint16; 65535 = none), species codes (uint16, or uint32 with 2^32-1 = none
                    when a release has more species than fit; globe.json speciesBytes says which), base64
  layout_NAME.b64.txt  further layouts: lon, lat
  flags.b64.txt     conflict flag (uint8) + neighbours' majority group (uint8; 255 = none), base64
  ranks.b64.txt     phylum, class, order, family codes (uint16 each; 65535 = none), base64, for drilling down
                    rank by rank (domain comes from the group, genus and species from tax.b64.txt)
  tree.b64.txt      the taxonomy as a tree: each phylum..species code's nearest named ancestor (rank uint8, then code
                    uint16), so the viewer reads a taxon's lineage instead of inferring it (globe.json tree: true)
  notes.b64.txt     with --notes: one byte per point, the index of its note in globe.json notes (0 = none), which the
                    viewer adds to the point's tooltip (e.g. organelle_check.py's relabelled SILVA genes)
  ids/              with --ids: the points' ids (OUT.tax.tsv's first column), in small files fetched on demand, so the
                    viewer can find a sequence by id and copy a clicked point's id without loading them all.
                    ids/p/NNNN.txt holds points k*per .. (k+1)*per-1, one id per line; ids/a/NNNN.txt holds
                    "id<TAB>point" lines for the accessions (the id up to its first '.', upper-cased) whose FNV-1a
                    32-bit hash modulo shards is NNNN. globe.json ids gives per and shards.
  traits.b64.txt    with --traits: one byte per point, bit k set when trait k applies (globe.json traits names them)
  color_NAME.b64.txt  with --color: one byte per point for a colour scheme (globe.json colors describes each): a number
                    scaled so 0..254 spans its min..max, or a category code; 255 = no value

Rows are shuffled once (fixed seed) so points draw in random order.

usage: pack_globe.py OUT.tax.tsv OUTDIR --layout similarity=map.tsv [--layout sculpt=map2.tsv] [--flags conflicts.tsv]
                     [--traits traits.tsv] [--notes notes.tsv] [--ids] [--color gc=gc.tsv ...] [--title "SILVA 144 SSU Ref NR99"]
                     [--layout-label "NAME=Button text|Status line"] [--about "subtitle"]
                     [--labels "KEY=Display name=labels.tsv"] [--labels-info KEY=info.tsv] [--labels-tip "KEY=Mostly in"]
                     [--default-labels KEY] [--geo-layout NAME] [--geo-labels spots.tsv]
                     [--contains contains.npz] [--tip-percent dompct.tsv] [--rank-percent rankpct.tsv]
  The first --layout is the one the viewer opens with. --layout-label names a layout's button and the line shown when
  it is chosen (the viewer has defaults for similarity and sculpt); --about replaces the viewer's subtitle, which
  otherwise describes an SSU globe.
  --labels adds a label set the viewer can switch to in place of the taxonomy (e.g. environment): labels.tsv has a
  header naming a column of OUT.tax.tsv and then one column per level, top level first, and a row per key; an empty
  value means no label at that level. Written as labels_KEY.b64.txt, one uint16 array per level (65535 = none),
  named in globe.json labelSets. --labels-info gives a label set a tooltip: info.tsv has a header naming a column of
  OUT.tax.tsv and then the columns to show (the first is the title; lat and lon are shown as coordinates), written as
  info_KEY.txt, one tab-separated line per point; --labels-tip words go before the label path in that tooltip.
  --default-labels opens the globe on that label set instead of the taxonomy. --geo-layout marks a layout whose
  lon/lat are places on Earth, which the viewer must show as they are (it otherwise turns each layout to suit it).
  --geo-labels names places on those layouts in place of the label-set names: spots.tsv has lon, lat, samples, name
  (globe.json geoLabels, biggest first).
  --contains (motus_sample_taxa.py) lets a search find every point that contains a taxon, not only those it
  labels: for each rank, contains_RANK.bin holds uint32 n, uint32 byte offsets[n + 1] (from the start of the
  list area), then each taxon's points in this globe's order as LEB128 varint gaps (first gap from -1); globe.json
  contains names the ranks and taxa. When the input has abundances, abund_RANK.bin holds uint32 n, uint32 member
  offsets[n + 1], then one byte per member in the same order: 1 + round(80 * log10(relative abundance / min))
  (contains.abund in globe.json; min is contains.min), for the tooltip of a picked taxon. --tip-percent (id, percent) adds tippct.bin, one byte per point (255 = none):
  the share of the point's named dominant taxon, for the tooltip. --rank-percent (id, then one percent column per
  rank, blank = none; motus_sample_taxa.py) adds rankpct.bin, uint16 per rank per point (rank by rank, hundredths of
  a percent, 65535 = none): the share of the point's own taxon at each rank (globe.json rankPercent names the ranks).
  --color NAME=values.tsv: a header naming a column of OUT.tax.tsv (id, organism, ...) and one value column, then a
  row per key (fsb_gc.py writes id/gc). All-numeric values make a continuous scheme, anything else a categorical
  one (at most 255 categories, the commonest first). The viewer's schemes say how each is coloured.
  traits.tsv: a header naming a column of OUT.tax.tsv (e.g. organism) and up to 8 traits, then one row per key with
  0/1 per trait (gtdb_traits.py writes one from GTDB's metadata); points whose key is missing get no traits
"""
import argparse, base64, collections, json, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("tax"); ap.add_argument("outdir")
ap.add_argument("--layout", action="append", required=True)
ap.add_argument("--flags"); ap.add_argument("--title", default="")
ap.add_argument("--traits"); ap.add_argument("--notes", help="id<TAB>note table with a header; ids not listed get none"); ap.add_argument("--color", action="append", default=[])
ap.add_argument("--layout-label", action="append", default=[]); ap.add_argument("--about", default="")
ap.add_argument("--labels", action="append", default=[])
ap.add_argument("--labels-info", action="append", default=[]); ap.add_argument("--labels-tip", action="append", default=[])
ap.add_argument("--default-labels", default="")
ap.add_argument("--geo-layout", action="append", default=[]); ap.add_argument("--geo-labels")
ap.add_argument("--ids", action="store_true"); ap.add_argument("--contains"); ap.add_argument("--tip-percent"); ap.add_argument("--rank-percent")
ap.add_argument("--models", help="models globe: KEY=label;... (layouts named <shape>[-KEY]; the first KEY is empty), e.g. \"=Evo 2 7B;kmer=5-mers\"")
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)

with open(a.tax) as tf:
    lines = [l.rstrip("\n").split("\t") for l in tf]
header, rows = lines[0], lines[1:]
N = len(rows)
perm = np.random.default_rng(3).permutation(N)
C = dict(dom=1, group=2, phylum=3, **{"class": 4}, order=5, family=6, genus=7, species=8, lrank=9, lineage=10)

def codes(values, limit=65535):
    c = collections.Counter(v for v in values if v)
    names = [k for k, _ in c.most_common()]
    if len(names) >= limit: raise SystemExit(f"{len(names)} names do not fit a {limit}-code field")
    ix = {k: i for i, k in enumerate(names)}
    return names, [c[k] for k in names], np.array([ix.get(v, limit) for v in values])

groups, gcount, gi = codes([r[C["dom"]] + " · " + (r[C["group"]] or "?") for r in rows], 255)
# a genus is coded by name, domain and phylum, so homonyms in different phyla (Graphium the fungus and the butterfly)
# stay apart, and SILVA's catch-all genera ("Clostridium--other", one in each family) also by family; globe.json
# genera repeats such a name once per code
def gkey(r):
    g = r[C["genus"]]
    if not g: return ""
    return "\t".join([g, r[C["dom"]], r[C["phylum"]]] + ([r[C["family"]]] if g.endswith("--other") else []))
gkeys, _, ge = codes([gkey(r) for r in rows])
genera = [k.split("\t", 1)[0] for k in gkeys]
lineages, _, li = codes([r[C["lrank"]][:1] + r[C["lineage"]] if r[C["lineage"]] else "" for r in rows])
sp_values = [r[C["species"]] for r in rows]
species_bytes = 2 if len(set(v for v in sp_values if v)) < 65535 else 4
species, _, sp = codes(sp_values, 65535 if species_bytes == 2 else 2 ** 32 - 1)
RANKS = ["phylum", "class", "order", "family"]
rank_names, rank_codes = {}, []
for rk in RANKS:
    rank_names[rk], _, c = codes([r[C[rk]] for r in rows])
    rank_codes.append(c)
b64 = lambda *arrs: base64.b64encode(b"".join(np.ascontiguousarray(x).tobytes() for x in arrs)).decode()

# the taxonomy as a tree: for every phylum, class, order, family, genus and species code, its nearest named ancestor
# (rank, code), at the viewer's levels domain, phylum, class, order, family, genus, species. Domain codes are the
# viewer's: domains in the order the groups first name them. A code's parent is the one its genes carry; where a few
# genes disagree (partial paths), the one most of them carry.
doms = list(dict.fromkeys(g.split(" · ")[0] for g in groups))
dom_of_group = np.array([doms.index(g.split(" · ")[0]) for g in groups])
NONE16 = 65535
sp_none = 65535 if species_bytes == 2 else 2 ** 32 - 1
K = [dom_of_group[gi]] + rank_codes + [ge, sp]
none = [None, NONE16, NONE16, NONE16, NONE16, NONE16, sp_none]
tree_rank, tree_code, tree_off = [], [], 0
for r in range(1, 7):
    named = K[r] != none[r]
    q = np.zeros(N, np.int64); pc = K[0].astype(np.int64)  # domain is always named
    for up in range(1, r):
        has = K[up] != none[up]; q = np.where(has, up, q); pc = np.where(has, K[up], pc)
    n_codes = len(genera) if r == 5 else len(species) if r == 6 else len(rank_names[RANKS[r - 1]])
    c_arr, q_arr, p_arr = K[r][named].astype(np.int64), q[named], pc[named]
    trip = np.stack([c_arr, q_arr, p_arr], 1)
    uniq, cnt = np.unique(trip, axis=0, return_counts=True)
    order = np.lexsort((-cnt, uniq[:, 0]))  # by code, most genes first
    uniq, cnt = uniq[order], cnt[order]
    first = np.r_[True, uniq[1:, 0] != uniq[:-1, 0]]
    pr = np.zeros(n_codes, np.uint8); pcode = np.full(n_codes, NONE16, np.uint16)
    pr[uniq[first, 0]] = uniq[first, 1]; pcode[uniq[first, 0]] = uniq[first, 2]
    off = int(cnt.sum() - cnt[first].sum())
    if off: print(f"tree: {RANKS[r - 1] if r <= 4 else ('genus', 'species')[r - 5]}: {off} genes under another parent than most of their taxon's")
    tree_rank.append(pr); tree_code.append(pcode)

def lonlat(path):
    ids = [r[0] for r in rows]
    pos = {}
    with open(path) as f:
        next(f)
        for line in f:
            i, lo, la = line.split("\t")[:3]
            pos[i] = (float(lo), float(la))
    M = np.array([pos[i] for i in ids])[perm]
    return (np.round((M[:, 0] + 180) / 360 * 65535).astype("<u2"), np.round((M[:, 1] + 90) / 180 * 65535).astype("<u2"))

layouts = []
for k, spec in enumerate(a.layout):
    name, path = spec.split("=", 1)
    lo, la = lonlat(path)
    if k == 0:
        with open(os.path.join(a.outdir, "pos.b64.txt"), "w") as f:
            f.write(b64(lo, la, gi[perm].astype(np.uint8)))
    else:
        with open(os.path.join(a.outdir, f"layout_{name}.b64.txt"), "w") as f:
            f.write(b64(lo, la))
    layouts.append(name)
with open(os.path.join(a.outdir, "tax.b64.txt"), "w") as f:
    f.write(b64(ge[perm].astype("<u2"), li[perm].astype("<u2"), sp[perm].astype("<u2" if species_bytes == 2 else "<u4")))
with open(os.path.join(a.outdir, "ranks.b64.txt"), "w") as f:
    f.write(b64(*(x[perm].astype("<u2") for x in rank_codes)))
# tree.b64.txt: parent ranks (uint8) for every code of phylum..species in that order, padded to an even length, then
# the parent codes (uint16) in the same order
tr = np.concatenate(tree_rank)
with open(os.path.join(a.outdir, "tree.b64.txt"), "w") as f:
    f.write(b64(tr, np.zeros(len(tr) % 2, np.uint8), np.concatenate(tree_code).astype("<u2")))
if a.flags:
    with open(a.flags) as ff:
        fr = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in list(ff)[1:]}
    gix = {g: i for i, g in enumerate(groups)}
    flag = np.array([int(fr[r[0]][1]) for r in rows], np.uint8)
    def maj_group(rid):
        rec = fr[rid]
        if not int(rec[1]):
            return 255
        grp = rec[3] if len(rec) > 3 else ""
        return gix.get(rec[2] + " · " + grp, 255) if grp else 255
    maj = np.array([maj_group(r[0]) for r in rows], np.uint8)
    with open(os.path.join(a.outdir, "flags.b64.txt"), "w") as f:
        f.write(b64(flag[perm], maj[perm]))
ids_meta = None
if a.ids:
    def fnv1a(t):
        h = 0x811C9DC5
        for b in t.encode(): h = ((h ^ b) * 0x01000193) & 0xFFFFFFFF
        return h
    pid = [rows[j][0] for j in perm]  # ids in the viewer's point order
    per, shards = 4096, 1 << max(0, round(np.log2(max(1, N / 2240))))
    for sub in ("p", "a"): os.makedirs(os.path.join(a.outdir, "ids", sub), exist_ok=True)
    for k in range(0, N, per):
        with open(os.path.join(a.outdir, "ids", "p", f"{k // per:04d}.txt"), "w") as f: f.write("\n".join(pid[k:k + per]) + "\n")
    by = [[] for _ in range(shards)]
    for i, x in enumerate(pid): by[fnv1a(x.split(".", 1)[0].upper()) % shards].append(f"{x}\t{i}")
    for k, lines in enumerate(by):
        with open(os.path.join(a.outdir, "ids", "a", f"{k:04d}.txt"), "w") as f: f.write("\n".join(lines) + ("\n" if lines else ""))
    ids_meta = dict(per=per, shards=shards)
    print(f"ids: {(N + per - 1) // per} point files, {shards} accession files")
notes = []
if a.notes:
    with open(a.notes) as nf:
        next(nf)
        note_of = dict(l.rstrip("\n").split("\t", 1) for l in nf)
    notes = [""] + sorted(set(note_of.values()))
    if len(notes) > 256: raise SystemExit(f"{len(notes) - 1} distinct notes do not fit a byte")
    nix = {t: k for k, t in enumerate(notes)}
    nc = np.array([nix[note_of.get(r[0], "")] for r in rows], np.uint8)
    with open(os.path.join(a.outdir, "notes.b64.txt"), "w") as f:
        f.write(b64(nc[perm]))
    print(f"notes: {int((nc > 0).sum())} points, {len(notes) - 1} distinct")
trait_names = []
if a.traits:
    with open(a.traits) as trf:
        tl = [l.rstrip("\n").split("\t") for l in trf]
    key, trait_names = tl[0][0], tl[0][1:]
    assert len(trait_names) <= 8, "at most 8 traits fit in a byte"
    kc = header.index(key)
    bits = {r[0]: sum(1 << k for k, v in enumerate(r[1:]) if v == "1") for r in tl[1:]}
    tr = np.array([bits.get(r[kc], 0) for r in rows], np.uint8)
    with open(os.path.join(a.outdir, "traits.b64.txt"), "w") as f:
        f.write(b64(tr[perm]))
    print("traits: " + ", ".join(f"{n} {int((tr >> k & 1).sum())}" for k, n in enumerate(trait_names)))
colors = []
for spec in a.color:
    name, path = spec.split("=", 1)
    with open(path) as cf:
        cl = [l.rstrip("\n").split("\t") for l in cf]
    kc, val = header.index(cl[0][0]), {r[0]: r[1] for r in cl[1:] if len(r) > 1 and r[1] != ""}
    v = [val.get(r[kc]) for r in rows]
    try:
        x = np.array([np.nan if t is None else float(t) for t in v])
        lo, hi = float(np.nanmin(x)), float(np.nanmax(x))
        code = np.where(np.isnan(x), 255, np.round((np.nan_to_num(x, nan=lo) - lo) / max(hi - lo, 1e-12) * 254)).astype(np.uint8)
        colors.append(dict(name=name, kind="continuous", min=lo, max=hi))
    except ValueError:
        labels = [k for k, _ in collections.Counter(t for t in v if t is not None).most_common(255)]
        ix = {k: i for i, k in enumerate(labels)}
        code = np.array([ix.get(t, 255) for t in v], np.uint8)
        colors.append(dict(name=name, kind="categorical", labels=labels))
    with open(os.path.join(a.outdir, f"color_{name}.b64.txt"), "w") as f:
        f.write(b64(code[perm]))
    print(f"color {name}: {colors[-1]['kind']}, {int((code != 255).sum())} of {N} points have a value")
label_sets = []
for spec in a.labels:
    key, name, path = spec.split("=", 2)
    with open(path) as lf:
        ll = [l.rstrip("\n").split("\t") for l in lf]
    kc, levels = header.index(ll[0][0]), ll[0][1:]
    by = {r[0]: r[1:] for r in ll[1:]}
    names, arrs = {}, []
    for k, lv in enumerate(levels):
        vals = [(by.get(r[kc]) or [""] * len(levels))[k] for r in rows]
        names[lv], _, c = codes(vals)
        arrs.append(c[perm].astype("<u2"))
    with open(os.path.join(a.outdir, f"labels_{key}.b64.txt"), "w") as f:
        f.write(b64(*arrs))
    label_sets.append(dict(key=key, name=name, levels=levels, names=names))
    print(f"labels {key}: " + ", ".join(f"{lv} {len(names[lv])}" for lv in levels) + f"; {sum(1 for r in rows if r[kc] in by)} of {N} points keyed")
for spec in a.labels_info:
    key, path = spec.split("=", 1)
    ls = next(x for x in label_sets if x["key"] == key)
    with open(path) as lf:
        il = [l.rstrip("\n").split("\t") for l in lf]
    kc, cols = header.index(il[0][0]), il[0][1:]
    by = {r[0]: r[1:] for r in il[1:]}
    empty = [""] * len(cols)
    with open(os.path.join(a.outdir, f"info_{key}.txt"), "w") as f:
        f.write("\n".join("\t".join(by.get(rows[i][kc], empty)) for i in perm) + "\n")
    ls["info"] = cols
for spec in a.labels_tip:
    key, text = spec.split("=", 1)
    next(x for x in label_sets if x["key"] == key)["tip"] = text
assert not a.default_labels or any(x["key"] == a.default_labels for x in label_sets), "--default-labels: no such --labels"
def varints(v):
    """LEB128 bytes of non-negative ints"""
    v = np.asarray(v, np.uint64); out = []
    while True:
        b = (v & 0x7F).astype(np.uint8); v = v >> np.uint64(7); more = v > 0
        out.append(np.where(more, b | 0x80, b).astype(np.uint8))
        if not more.any(): break
    nb = 1 + sum((np.asarray(x) >= 0x80).astype(int) for x in out[:-1]) if len(out) > 1 else np.ones(len(v), int)
    # interleave: value k's bytes are out[0][k], out[1][k], ... for its first nb[k] bytes
    M = np.stack(out, 1); keep = np.arange(M.shape[1])[None, :] < nb[:, None]
    return M[keep].tobytes()
contains = None
if a.contains:
    Z = np.load(a.contains, allow_pickle=False)
    row_of = {r[0]: k for k, r in enumerate(rows)}
    inv = np.empty(N, np.int64); inv[perm] = np.arange(N)       # packed position of each tax.tsv row
    pos_of = np.array([inv[row_of[s]] if s in row_of else -1 for s in Z["samples"]])
    contains = dict(min=float(Z["min"]), ranks=[], names={})
    for rk in ["phylum", "class", "order", "family", "genus", "species"]:
        names, ptr, ind = Z[f"{rk}_names"], Z[f"{rk}_indptr"], Z[f"{rk}_indices"]
        val = Z[f"{rk}_data"] if f"{rk}_data" in Z else None
        chunks, offs, kept, ab, aoffs = [], [0], [], [], [0]
        for t in range(len(names)):
            q = pos_of[ind[ptr[t]:ptr[t + 1]]]; ok = q >= 0; o = np.argsort(q[ok]); q = q[ok][o]
            if not len(q): continue
            b = varints(np.diff(np.concatenate([[-1], q])))
            chunks.append(b); offs.append(offs[-1] + len(b)); kept.append(str(names[t]))
            if val is not None:
                v = val[ptr[t]:ptr[t + 1]][ok][o]
                ab.append(np.clip(1 + np.round(80 * np.log10(np.maximum(v, float(Z["min"])) / float(Z["min"]))), 1, 255).astype(np.uint8))
                aoffs.append(aoffs[-1] + len(q))
        if val is not None:
            with open(os.path.join(a.outdir, f"abund_{rk}.bin"), "wb") as f:
                f.write(np.array([len(kept)], "<u4").tobytes()); f.write(np.array(aoffs, "<u4").tobytes()); f.write(np.concatenate(ab).tobytes())
            contains["abund"] = True
        with open(os.path.join(a.outdir, f"contains_{rk}.bin"), "wb") as f:
            f.write(np.array([len(kept)], "<u4").tobytes()); f.write(np.array(offs, "<u4").tobytes()); f.write(b"".join(chunks))
        contains["ranks"].append(rk); contains["names"][rk] = kept
        print(f"contains {rk}: {len(kept)} taxa, {offs[-1] / 1e6:.1f} MB")
if a.tip_percent:
    with open(a.tip_percent) as tf:
        next(tf); pc = {l.split("\t")[0]: float(l.split("\t")[1]) for l in tf}
    tp = np.array([min(100, round(pc[r[0]])) if r[0] in pc else 255 for r in rows], np.uint8)
    with open(os.path.join(a.outdir, "tippct.b64.txt"), "w") as f:
        f.write(b64(tp[perm]))
rank_percent = None
if a.rank_percent:
    with open(a.rank_percent) as rf:
        rank_percent = rf.readline().rstrip("\n").split("\t")[1:]
        rp = {l.split("\t", 1)[0]: l.rstrip("\n").split("\t")[1:] for l in rf}
    M = np.full((len(rank_percent), len(rows)), 65535, np.uint16)
    for j, r in enumerate(rows):
        for q, v in enumerate(rp.get(r[0], [])):
            if v: M[q, j] = min(10000, round(100 * float(v)))
    with open(os.path.join(a.outdir, "rankpct.b64.txt"), "w") as f:
        f.write(b64(M[:, perm].astype("<u2")))
geo_labels = []
if a.geo_labels:
    with open(a.geo_labels) as gf:
        next(gf)
        for l in gf:
            lo, la, n, name = l.rstrip("\n").split("\t")
            geo_labels.append(dict(lon=float(lo), lat=float(la), n=int(n), text=name))
layout_info = {}
for spec in a.layout_label:
    name, text = spec.split("=", 1)
    assert name in layouts, f"--layout-label {name}: no such --layout"
    label, _, about = text.partition("|")
    layout_info[name] = dict(label=label, about=about)
extra = dict(models=[dict(key=k, label=v) for k, v in (m.split("=", 1) for m in a.models.split(";"))]) if a.models else {}
if ids_meta: extra["ids"] = ids_meta
with open(os.path.join(a.outdir, "globe.json"), "w") as gf:
    json.dump(dict(**extra, colors=colors, n=N, title=a.title, about=a.about, layouts=layouts, layoutInfo=layout_info, labelSets=label_sets, defaultLabels=a.default_labels, geoLayouts=a.geo_layout, geoLabels=geo_labels,
                   contains=contains, tipPercent=bool(a.tip_percent), rankPercent=rank_percent, flags=bool(a.flags), notes=notes, traits=trait_names, groups=groups, groupCounts=gcount,
                   genera=genera, lineages=[x[1:] for x in lineages], lineageRank="".join(x[0] for x in lineages),
                   species=species, speciesBytes=species_bytes, ranks=dict(levels=["domain"] + RANKS + ["genus", "species"], names=rank_names), tree=True),
              gf, separators=(",", ":"))
print(f"{N} points, {len(groups)} groups, {len(genera)} genera, {len(species)} species -> {a.outdir}")
