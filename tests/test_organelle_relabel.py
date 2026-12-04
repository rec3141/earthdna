#!/usr/bin/env python3
"""Tests for organelle_check.py, silva_prep.py --relabel / --tax-only and pack_globe.py --notes."""
import base64
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "pipeline"

CHL = "Bacteria;Bacillati;Cyanobacteriota;Cyanophyceae;Chloroplast;Incertae Sedis;Incertae Sedis"
MIT = "Bacteria;Pseudomonadati;Pseudomonadota;Alphaproteobacteria;Rickettsiales;Mitochondria;Incertae Sedis"
HORD = "Eukaryota;Archaeplastida;Chloroplastida;Charophyta;Phragmoplastophyta;Streptophyta;Embryophyta;Hordeum"
RANKS = [("Bacteria;", "domain"), ("Bacteria;Bacillati;", "kingdom"), ("Bacteria;Bacillati;Cyanobacteriota;", "phylum"),
         ("Bacteria;Bacillati;Cyanobacteriota;Cyanophyceae;", "class"), (CHL.rsplit(";", 2)[0] + ";", "order"),
         ("Bacteria;Pseudomonadati;", "kingdom"), ("Bacteria;Pseudomonadati;Pseudomonadota;", "phylum"),
         ("Bacteria;Pseudomonadati;Pseudomonadota;Alphaproteobacteria;", "class"),
         ("Bacteria;Pseudomonadati;Pseudomonadota;Alphaproteobacteria;Rickettsiales;", "order"),
         (MIT.rsplit(";", 1)[0] + ";", "family"),
         ("Eukaryota;", "domain"), ("Eukaryota;Archaeplastida;", "kingdom"),
         ("Eukaryota;Archaeplastida;Chloroplastida;Charophyta;Phragmoplastophyta;", "phylum"),
         ("Eukaryota;Archaeplastida;Chloroplastida;Charophyta;Phragmoplastophyta;Streptophyta;Embryophyta;", "class"),
         (HORD + ";", "genus")]


def run(name, args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run([sys.executable, "-B", str(PIPELINE / name), *args], text=True, capture_output=True, env=env)


def mutate(s, rng, rate=0.03):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in s)


def write_ranks(path):
    with gzip.open(path, "wt") as f:
        for i, (p, r) in enumerate(RANKS):
            f.write(f"{p}\t{i + 1}\t{r}\t\t144\n")


class TestOrganelleRelabel(unittest.TestCase):
    def test_silva_prep_relabel_tax_only(self):
        with tempfile.TemporaryDirectory() as raw:
            td = Path(raw)
            fa, ranks = td / "x.fasta.gz", td / "ranks.txt.gz"
            write_ranks(ranks)
            with gzip.open(fa, "wt") as f:
                f.write(f">A.1.1800 {CHL};Hordeum vulgare\nACGUACGUACGU\n>B.1.1800 {HORD};Hordeum vulgare\nACGUACGU\n")
            rl = td / "x.relabel.tsv"
            rl.write_text(f"id\ttaxonomy\nA.1.1800\t{HORD};Hordeum vulgare\n")
            r = run("silva_prep.py", [str(fa), str(ranks), str(td / "out"), "--relabel", str(rl), "--tax-only"])
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertFalse((td / "out.fsb").exists())
            rows = [l.split("\t") for l in (td / "out.tax.tsv").read_text().splitlines()[1:]]
            self.assertEqual(rows[0][1], "Eukaryota")
            self.assertEqual(rows[0][4], "Embryophyta")
            self.assertEqual(rows[0][7], "Hordeum")
            self.assertEqual(rows[0], ["A.1.1800"] + rows[1][1:])
            rl.write_text("id\ttaxonomy\nZ.1.2\tEukaryota;x\n")
            r = run("silva_prep.py", [str(fa), str(ranks), str(td / "out2"), "--relabel", str(rl), "--tax-only"])
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("not in the fasta", r.stderr)

    def test_pack_globe_notes(self):
        with tempfile.TemporaryDirectory() as raw:
            td = Path(raw)
            n = 7
            tax = td / "t.tax.tsv"
            tax.write_text("id\tdomain\tgroup\tphylum\tclass\torder\tfamily\tgenus\tspecies\tlineage_rank\tlineage\torganism\n"
                           + "".join(f"q{i}\tEukaryota\tArchaeplastida\tP\tC\tO\tF\tG\tS\tf\tF\tOrg\n" for i in range(n)))
            lay = td / "map.tsv"
            lay.write_text("id\tlon\tlat\n" + "".join(f"q{i}\t{i}.0\t0.0\n" for i in range(n)))
            notes = td / "notes.tsv"
            notes.write_text("id\tnote\nq1\tnote b\nq4\tnote a\nq5\tnote b\n")
            r = run("pack_globe.py", [str(tax), str(td / "g"), f"--layout=similarity={lay}", f"--notes={notes}"])
            self.assertEqual(r.returncode, 0, r.stderr)
            meta = json.loads((td / "g" / "globe.json").read_text())
            self.assertEqual(meta["notes"], ["", "note a", "note b"])
            raw_codes = np.frombuffer(base64.b64decode((td / "g" / "notes.b64.txt").read_text()), np.uint8)
            perm = np.random.default_rng(3).permutation(n)
            codes = np.empty(n, np.uint8); codes[perm] = raw_codes
            self.assertEqual(codes.tolist(), [0, 2, 0, 0, 1, 2, 0])

    @unittest.skipUnless(shutil.which("blastn") and shutil.which("makeblastdb"), "needs blastn")
    def test_organelle_check_calls_and_relabels(self):
        rng = random.Random(7)
        tpl = {c: "".join(rng.choice("ACGT") for _ in range(L)) for c, L in (("plastid", 1490), ("mito", 1950), ("nuclear", 1800))}
        meta = ["acc\tstart\tstop\tembl_division\torganelle\tann_src_slv\tembl_class\tdescription"]
        fasta = []
        def add(acc, path, org, seq, organelle="", src="RNAmmer;", cls="WGS", desc="genome", div="PLN"):
            sid = f"{acc}.1.{len(seq)}"
            meta.append(f"{acc}\t1\t{len(seq)}\t{div}\t{organelle}\t{src}\t{cls}\t{desc}")
            fasta.append(f">{sid} {path};{org}\n{seq.replace('T', 'U')}\n")
            return sid
        for k in range(6):  # panel: compartment from the source record
            add(f"P{k}", CHL, "Zea mays", mutate(tpl["plastid"], rng), organelle="Plastid:chloroplast")
            add(f"M{k}", MIT, "Zea mays", mutate(tpl["mito"], rng), organelle="Mitochondrion")
            add(f"N{k}", HORD, "Hordeum vulgare", mutate(tpl["nuclear"], rng), src="EMBL-EBI/ENA;", cls="STD",
                desc="Hordeum vulgare 18S ribosomal RNA gene")
        bad_chl = add("X1", CHL, "Hordeum vulgare", mutate(tpl["nuclear"], rng))   # nuclear 18S labelled Chloroplast
        bad_mit = add("X2", MIT, "Hordeum vulgare", mutate(tpl["plastid"], rng))   # chloroplast 16S labelled Mitochondria
        bad_euk = add("X3", HORD, "Hordeum vulgare", mutate(tpl["plastid"], rng))  # chloroplast 16S labelled as a plant
        ok_chl = add("X4", CHL, "Hordeum vulgare", mutate(tpl["plastid"], rng))
        junk = add("X5", CHL, "Hordeum vulgare", "".join(rng.choice("ACGT") for _ in range(1500)))
        with tempfile.TemporaryDirectory() as raw:
            td = Path(raw)
            with gzip.open(td / "s.fasta.gz", "wt") as f: f.write("".join(fasta))
            with gzip.open(td / "s.meta.gz", "wt") as f: f.write("\n".join(meta) + "\n")
            r = run("organelle_check.py", [str(td / "s.fasta.gz"), str(td / "s.meta.gz"), str(td / "out"), "--threads", "2"])
            self.assertEqual(r.returncode, 0, r.stderr)
            calls = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in (td / "out.organelle.tsv").read_text().splitlines()[1:]}
            self.assertEqual(calls[bad_chl][3], "nuclear")
            self.assertEqual(calls[bad_mit][3], "plastid")
            self.assertEqual(calls[bad_euk][3], "plastid")
            self.assertEqual(calls[ok_chl][3], "plastid")
            self.assertEqual(calls[junk][3], "none")
            rel = dict(l.split("\t") for l in (td / "out.relabel.tsv").read_text().splitlines()[1:])
            self.assertEqual(set(rel), {bad_chl, bad_mit, bad_euk})
            self.assertEqual(rel[bad_chl], f"{HORD};Hordeum vulgare")
            self.assertEqual(rel[bad_mit], f"{CHL};Hordeum vulgare")
            self.assertEqual(rel[bad_euk], f"{CHL};Hordeum vulgare")
            notes = dict(l.split("\t") for l in (td / "out.notes.tsv").read_text().splitlines()[1:])
            self.assertIn("labels this Chloroplast, but its sequence is nuclear 18S rRNA", notes[bad_chl])


if __name__ == "__main__":
    unittest.main()
