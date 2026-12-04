#!/usr/bin/env python3
"""Tests for ltp_prep.py and ltp_traits.py: LTPlus table and fasta in, silva_prep.py-shaped outputs, traits by accession."""
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "pipeline"
PYTHON = sys.executable
COLS = ["id", "domain", "group", "phylum", "class", "order", "family", "genus", "species", "lineage_rank", "lineage", "organism"]
HEADER = b"name;full_name;acc;taxonomy LTP;fullname_ltp;tax_ltp;type species;type strain;nuc\r\n"
ROWS = [
    # type strain, type species: nomenclatural lineage in tax_ltp (quoted, as it holds ';'); a trailing cp1252 no-break space on the name
    b"EschColi;Escherichia coli DSM 30083\xa0;X80725;Bacteria/Pseudomonadota/Gammaproteobacteria/Enterobacterales~1/Enterobacteriaceae/Escherichia;"
    b'Escherichia coli;"Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia";T;T;1450',
    # type strain that is not a type species, UTF-8 in the name
    b"BcsSubti;Bacillus subtilis subsp. subtilis \xc3\xa9;AJ276351.2;Bacteria/Bacillota/Bacilli/Bacillales/Bacillaceae/Bacillus;"
    b'Bacillus subtilis;"Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Bacillus";;T;1500',
    # uncultured sequence: ranks from the tree path, a skipped family, a placeholder, no species
    b"UncGam01;uncultured bacterium;GCF_000001.1;Bacteria/Pseudomonadota/Gammaproteobacteria/Alteromonadales~3/noname~12;;;;;1400",
    # genus straight under its order; species from the source organism because the genus agrees
    b"BrvInter;Brevundimonas intermedia;MN000001;Bacteria/Pseudomonadota~8/Alphaproteobacteria/Caulobacterales/Brevundimonas~4;;;;;1380",
    # collapsed node: genus_family_class_phylum
    b"DctTherm;Dictyoglomus thermophilum;CP000000;Bacteria/Dictyoglomus_Dictyoglomeriaceae_Dictyoglomeria_Dictyoglomerota;;;;;1500",
    # no genus in the tree path: the source organism's binomial is not taken as the species
    b"TumFlag2;Tumebacillus flagellatus;MN000002;Bacteria/Pseudomonadota/Gammaproteobacteria/Enterobacterales/Enterobacteriaceae;;;;;1400",
    # Mac Roman no-break spaces (0xCA) inside the species name of a type strain
    b"AecMali2;Acetobacterium malicum;CP174122;Bacteria/Bacillota/Clostridia/Eubacteriales/Eubacteriaceae/Acetobacterium;"
    b'Acetobacterium malicum\xcasubsp.\xcadehalogenans;"Bacteria;Bacillota;Clostridia;Eubacteriales;Eubacteriaceae;Acetobacterium";;T;1500',
]
SEQ = {
    "EschColi": "AAACCCGGGUUUACGUNACGU",
    "BcsSubti": "ACGUACGUACGUACGUACGUACGUAC",
    "UncGam01": "GGGGGGGGGGCCCCCC",
    "BrvInter": "UUUUUUUUUUAAAAAA",
    "DctTherm": "ACACACACACACACACACAC",
    "TumFlag2": "ACGGACGGACGGACGGACGG",
    "AecMali2": "ACCUACCUACCUACCUACCU",
}


def fasta():
    out = []
    for k, s in SEQ.items():
        out.append(f">{k}        {len(s)} bp          rna\n")
        blocks = [s[i:i + 10] for i in range(0, len(s), 10)]
        out.append(" ".join(blocks) + "\n")
    return "".join(out)


def run(name, args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run([PYTHON, "-B", str(PIPELINE / name), *args], text=True, capture_output=True, env=env)


class TestLtpPrep(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.dir = Path(self.td.name)
        (self.dir / "t.csv").write_bytes(HEADER + b"\r\n".join(ROWS) + b"\r\n")
        (self.dir / "t.fasta").write_text(fasta())
        self.out = str(self.dir / "o")
        self.r = run("ltp_prep.py", [str(self.dir / "t.csv"), str(self.dir / "t.fasta"), self.out])
        self.assertEqual(self.r.returncode, 0, self.r.stderr)
        lines = (self.dir / "o.tax.tsv").read_text().splitlines()
        self.assertEqual(lines[0].split("\t"), COLS)
        self.tax = {l.split("\t")[0]: dict(zip(COLS, l.split("\t"))) for l in lines[1:]}

    def tearDown(self):
        self.td.cleanup()

    def test_fsb_counts_u_as_t_and_skips_ambiguity(self):
        raw = (self.dir / "o.fsb").read_bytes()
        self.assertEqual(raw[:4], b"FSB2")
        cols, n = struct.unpack("<iq", raw[4:16])
        self.assertEqual((cols, n), (1024, 7))
        rows = struct.unpack(f"<{n * 1024}H", raw[16:16 + n * 2048])
        ids = raw[16 + n * 2048:].decode().split("\n")
        self.assertEqual(ids, list(SEQ))
        # GGGGGGGGGGCCCCCC: GGGGG x6, CCCCC x2, none spanning the junction as a pure run
        gi = ids.index("UncGam01") * 1024
        self.assertEqual(rows[gi + 0b1010101010], 6)           # GGGGG = 22222 base 4 = 682
        self.assertEqual(rows[gi + 0b0101010101], 2)           # CCCCC = 11111 base 4 = 341
        # EschColi has one N: the 5-mers that span it are not counted (21 bases, 17 windows, 5 hit N)
        ei = ids.index("EschColi") * 1024
        self.assertEqual(sum(rows[ei:ei + 1024]), 12)
        # U and T are the same base: UUUUUUUUUUAAAAAA has UUUUU = TTTTT = 33333 base 4 = 1023, six windows... 6 of them
        bi = ids.index("BrvInter") * 1024
        self.assertEqual(rows[bi + 1023], 6)

    def test_ranks_names_and_types(self):
        e = self.tax["EschColi"]
        self.assertEqual([e[k] for k in COLS[1:9]], ["Bacteria", "Pseudomonadota", "Pseudomonadota", "Gammaproteobacteria",
                                                    "Enterobacterales", "Enterobacteriaceae", "Escherichia", "Escherichia coli"])
        self.assertEqual((e["lineage_rank"], e["lineage"]), ("family", "Enterobacteriaceae"))
        self.assertEqual(e["organism"], "Escherichia coli DSM 30083")          # no-break space stripped
        self.assertIn("é", self.tax["BcsSubti"]["organism"])               # a UTF-8 line decodes as UTF-8
        u = self.tax["UncGam01"]
        self.assertEqual((u["class"], u["order"], u["family"], u["genus"], u["species"]), ("Gammaproteobacteria", "Alteromonadales", "", "", ""))
        self.assertEqual((u["lineage_rank"], u["lineage"]), ("order", "Alteromonadales"))
        b = self.tax["BrvInter"]
        self.assertEqual((b["order"], b["family"], b["genus"], b["species"]), ("Caulobacterales", "", "Brevundimonas", "Brevundimonas intermedia"))
        d = self.tax["DctTherm"]
        self.assertEqual((d["phylum"], d["class"], d["family"], d["genus"]), ("Dictyoglomerota", "Dictyoglomeria", "Dictyoglomeriaceae", "Dictyoglomus"))
        t = self.tax["TumFlag2"]
        self.assertEqual((t["family"], t["genus"], t["species"]), ("Enterobacteriaceae", "", ""))
        self.assertEqual(self.tax["AecMali2"]["species"], "Acetobacterium malicum")
        self.assertNotIn("\u00ca", (self.dir / "o.xref.tsv").read_text() + (self.dir / "o.tax.tsv").read_text())
        traits = [l.split("\t") for l in (self.dir / "o.traits.tsv").read_text().splitlines()]
        self.assertEqual(traits[0], ["id", "type_strain", "type_species"])
        self.assertEqual({t[0]: t[1:] for t in traits[1:]},
                         {"EschColi": ["1", "1"], "BcsSubti": ["1", "0"], "UncGam01": ["0", "0"], "BrvInter": ["0", "0"], "DctTherm": ["0", "0"],
                          "TumFlag2": ["0", "0"], "AecMali2": ["1", "0"]})

    def test_anchor_has_a_row_per_sequence(self):
        rows = (self.dir / "o.anchor").read_text().splitlines()
        self.assertEqual(len(rows), 7)
        self.assertTrue(all(len(r.split()) == 4 for r in rows))
        self.assertEqual(rows[0].split()[0], rows[1].split()[0])      # both Bacteria

    def test_fasta_id_without_table_row_is_an_error(self):
        (self.dir / "bad.fasta").write_text(">NoSuch  10 bp  rna\nACGUACGUAC\n")
        r = run("ltp_prep.py", [str(self.dir / "t.csv"), str(self.dir / "bad.fasta"), str(self.dir / "bad")])
        self.assertNotEqual(r.returncode, 0)

    def test_traits_by_accession_and_pack_globe_accepts_tax(self):
        ref = self.dir / "ref.fasta"
        ref.write_text(">X80725.1.1450 Bacteria;Escherichia\nACGT\n>X80725.1.9 Bacteria;Escherichia\nACGT\n"
                       ">AJ276351.1.1500 Bacteria;Bacillus\nACGT\n>ZZ000000.1.100 Bacteria;Other\nACGT\n")
        r = run("ltp_traits.py", [self.out + ".xref.tsv", str(ref), str(self.dir / "tr.tsv"), str(self.dir / "m.tsv")])
        self.assertEqual(r.returncode, 0, r.stderr)
        got = [l.split("\t") for l in (self.dir / "tr.tsv").read_text().splitlines()]
        self.assertEqual(got[0], ["id", "ltp", "ltp_type_strain", "ltp_type_species"])
        self.assertEqual({g[0]: g[1:] for g in got[1:]},
                         {"X80725.1.1450": ["1", "1", "1"], "X80725.1.9": ["1", "1", "1"], "AJ276351.1.1500": ["1", "1", "0"]})
        self.assertIn("2 of 7 LTP accessions", r.stdout)
        # the tax table is what pack_globe.py reads
        for i, name in enumerate(["a.tsv"]):
            lay = self.dir / name
            lay.write_text("id\tlon\tlat\n" + "".join(f"{k}\t{(j * 37) % 300 - 150}\t{(j * 13) % 120 - 60}\n" for j, k in enumerate(SEQ)))
        pk = run("pack_globe.py", [self.out + ".tax.tsv", str(self.dir / "globe"), "--layout", f"similarity={self.dir / 'a.tsv'}",
                                   "--traits", self.out + ".traits.tsv"])
        self.assertEqual(pk.returncode, 0, pk.stderr)
        self.assertIn("type_strain 3", pk.stdout)


sys.path.insert(0, str(PIPELINE))
import ltp_prep  # noqa: E402


class TestLtpTreePath(unittest.TestCase):
    """Reading the tree path, and unify(): one spelling and one parent per name."""

    def test_collapsed_nodes_and_placeholders(self):
        w = ltp_prep.walk
        self.assertEqual(w("Bacteria/Mollicutes_Mycoplasmatota/Mycoplasma~3"),
                         {0: "Bacteria", 1: "Mycoplasmatota", 2: "Mollicutes", 5: "Mycoplasma"})
        self.assertEqual(w("Bacteria/Thermodesulfobacteriota_Desulfobacteria/Desulfobacterales/Desulfococcaceae/Desulfococcus"),
                         {0: "Bacteria", 1: "Thermodesulfobacteriota", 2: "Desulfobacteria", 3: "Desulfobacterales",
                          4: "Desulfococcaceae", 5: "Desulfococcus"})
        r = w("Bacteria/Thermotogae_Thermotogota/Thermotogae/Thermotogales/Thermotogaceae~1/Pseudothermotoga~2")
        self.assertEqual((r[2], r[3], r[4], r[5]), ("Thermotogae", "Thermotogales", "Thermotogaceae", "Pseudothermotoga"))
        r = w("Bacteria/Pseudomonadota/Gammaproteobacteria/Arsukibacterium~Gammaproteobacteria_incertae_sedis")
        self.assertEqual(r.get(5), "Arsukibacterium")
        self.assertNotIn(3, r)
        r = w('Bacteria/Actinomycetota/Actinomycetes/o__S36-B12/"Candidatus Nanopelagicales"/f__Nanopelagicaceae/g__Planctopila')
        self.assertEqual((r[3], r[4], r[5]), ("Candidatus Nanopelagicales", "Nanopelagicaceae", "Planctopila"))
        r = w("Bacteria/Cyanobacteriota/Chroococcophyceae/Nostocales~1/noname~191")
        self.assertEqual((r[2], r[3]), ("Chroococcophyceae", "Nostocales"))
        self.assertEqual(w("Bacteria/Lentisphaerota/Victivallales_Lentisphaeria/Victivallaceae/F__GWF2-50-93").get(4),
                         "Victivallaceae")

    def test_unify_spelling_and_parents(self):
        rec = lambda i, path, tax="", sp="", org="": dict(id=i, path=path, tax_ltp=tax, species_ltp=sp, full_name=org or sp)
        nom = "Bacteria;Pseudomonadota;Betaproteobacteria;Burkholderiales;Burkholderiaceae;Pandoraea"
        recs = [rec(f"P{i}", "Bacteria/Pseudomonadota/Betaproteobacteria/Burkholderiales/Burkholderiaceae/Pandorea", nom,
                    "Pandoraea apista") for i in range(3)]
        recs += [rec("U1", "Bacteria/Pseudomonadota/Betaproteobacteria/Burkholderiales/Burkholderiaceae/Pandorea")]
        stale = "Bacteria;Actinobacteria;Actinobacteria;Micrococcales;Micrococcaceae;Rothia"
        recs += [rec(f"R{i}", "Bacteria/Actinomycetota/Actinomycetes/Micrococcales/Micrococcaceae/Rothia",
                     stale if i == 0 else "", "Rothia dentocariosa") for i in range(3)]
        recs += [rec("R9", "", stale, "Rothia mucilaginosa")]  # nomenclature only, stale phylum and class
        recs += [rec("S1", "Bacteria/Pseudomonadota/Gammaproteobacteria/Enterobacterales/Yersiniaceae/Serratia",
                     sp="Serratia marcescens"),
                 rec("S2", "Bacteria/Pseudomonadota/Gammaproteobacteria/Enterobacterales~1", org="Serratia ureilytica")]
        recs += [rec("N1", "Bacteria/Actinomycetota/Actinomycetes/Streptosporangiales/Nocardiopsidaceae/Nocardiopsis",
                     "Bacteria;Actinomycetota;Actinomycetes;Streptosporangiales;Nocardiopsidaceae;Nocardioides",
                     "Nocardiopsis ganjiahuensis")]
        pairs = ltp_prep.collections.defaultdict(ltp_prep.collections.Counter)
        names = {"genus": {}, "sp_genus": set(), "count": ltp_prep.collections.defaultdict(ltp_prep.collections.Counter)}
        rows = [ltp_prep.taxonomy(r, {}, pairs, names) for r in recs]
        ltp_prep.unify(rows, pairs, names)
        by = {r["id"]: row for r, row in zip(recs, rows)}
        self.assertEqual(by["U1"][6], "Pandoraea")  # the tree's typo takes the nomenclature's spelling
        self.assertEqual(by["R9"][2:4], ["Actinomycetota", "Actinomycetes"])  # stale names follow the rest of the genus
        self.assertTrue(all(by[i][2] == "Actinomycetota" for i in ("R0", "R1", "R2")))
        self.assertEqual(by["S2"][5:8], ["Yersiniaceae", "Serratia", "Serratia ureilytica"])  # genus from the organism
        self.assertEqual(by["N1"][6], "Nocardiopsis")  # the species name carries the genus
        self.assertEqual(by["N1"][7], "Nocardiopsis ganjiahuensis")


if __name__ == "__main__":
    unittest.main()
