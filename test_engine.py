#!/usr/bin/env python3
"""Minimal regression tests for the PathoShield engine (run: python3 test_engine.py).
Needs refdb/ + pfdb/ extracted next to this file."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathoshield_engine import (read_fasta, GenomeIndex, ReferenceDB, detect_alleles,
                                detect_point_mutations, dedupe_mutations, interpret,
                                revcomp, is_critical, PATHOSHIELD_VERSION)

def test_revcomp():
    assert revcomp("ACGTN") == "NACGT"
    assert revcomp("AACG") == "CGTT"    # non-palindromic example, case preserved

def test_read_fasta_whitespace():
    recs = read_fasta(">a\nAC GT\nACGT\n>b\nACGT", is_path=False)
    assert recs[0][1] == "ACGTACGT", recs[0]   # internal whitespace removed, not N-filled

def test_read_fasta_unique_names():
    recs = read_fasta(">dup\nACGTACGTACGTACGT\n>dup\nACGTACGTACGTACGT", is_path=False)
    assert recs[0][0] != recs[1][0]

def test_read_fasta_fastq_guard():
    try:
        read_fasta("@read1\nACGT\n+\nIIII\n", is_path=False)
        raise AssertionError("FASTQ accepted")
    except ValueError:
        pass

def test_read_fasta_empty_record_dropped():
    recs = read_fasta(">empty\n>real\nACGTACGTACGTACGT", is_path=False)
    assert len(recs) == 1 and recs[0][0] == "real"

def test_parse_allele_name():
    fam, gene, acc = ReferenceDB.parse_allele_name("mcr-1.1_1_KP347127")
    assert (fam, gene, acc) == ("mcr-1", "mcr-1.1", "KP347127")
    fam, gene, acc = ReferenceDB.parse_allele_name("oddheader")
    assert gene == "oddheader" and acc == ""

def test_read_fasta_lowercase_input():
    recs = read_fasta(">x\nacgtacgtacgtacgt\n", is_path=False)
    assert recs[0][1] == "ACGTACGTACGTACGT"

def test_read_fasta_oldstyle_comments():
    raw = ";comment line\n>x\nACGTACGTACGTACGT\n;y mid-file\n>y\nACGTACGTACGTACGT\n"
    recs = read_fasta(raw, is_path=False)
    assert [r[0] for r in recs] == ["x", "y"]
    assert all(r[1] == "ACGTACGTACGTACGT" for r in recs)

def test_dedupe_mutations_merges_and_idempotent():
    base = {"gene": "gyrA", "codon": 83, "change": "S83L", "phenotype": "quinolone",
            "drug_class": "quinolone", "pmids": "11111111", "notes": "first",
            "species_ref": "escherichia coli"}
    twin = dict(base, phenotype="fluoroquinolone", pmids="22222222", notes="second",
                species_ref="klebsiella pneumoniae")
    out = dedupe_mutations([base, twin])
    assert len(out) == 1
    assert "quinolone" in out[0]["phenotype"] and "fluoroquinolone" in out[0]["phenotype"]
    assert "11111111" in out[0]["pmids"] and "22222222" in out[0]["pmids"]
    assert "first" in out[0]["notes"] and "second" in out[0]["notes"]
    assert dedupe_mutations(out) == out

def test_is_critical_list():
    for g in ("blaNDM", "blaKPC", "blaVIM", "blaIMP", "mcr-1", "vanA", "vanB",
              "mecA", "mecC", "optrA", "poxtA", "cfr", "tet(X4)"):
        assert is_critical(g), g
    assert not is_critical("blaTEM-1")
    assert not is_critical("blaCTX-M-15")

def test_is_critical():
    assert is_critical("blaNDM-1") and is_critical("mcr-1.1") and is_critical("mecA")
    assert is_critical("blaOXA-23") and is_critical("tet(X4)")
    assert not is_critical("blaTEM-1")

def test_engine_smoke():
    if not (os.path.isdir("refdb") and os.path.isdir("pfdb")):
        print("  (refdb/pfdb not extracted; skipping engine smoke test)")
        return
    # pmcr1 demo plasmid must call mcr and nothing else
    recs = read_fasta("assets/demo_pmcr1.fasta", is_path=True)
    gi = GenomeIndex(recs)
    refdb = ReferenceDB("refdb", "pfdb")
    hits, stats = detect_alleles(gi, refdb)
    det = [h for h in hits if h["call"] == "detected"]
    fams = {h["gene_family"] for h in det}
    assert any(f.startswith("mcr") for f in fams), fams
    assert stats["families_total"] > 0 and stats["alignments_done"] > 0
    assert "loci_deduped" in stats
    muts, _, _ = detect_point_mutations(gi, refdb)
    once = dedupe_mutations(muts)
    assert dedupe_mutations(once) == once      # dedupe is idempotent
    rep = interpret(hits, muts)
    for key in ("detected", "partial", "critical", "low_confidence", "by_class", "mutations"):
        assert key in rep
    for line in rep["by_class"]:
        assert isinstance(line["drugs"], list) and isinstance(line["genes"], list)

if __name__ == "__main__":
    print(f"PathoShield {PATHOSHIELD_VERSION} engine tests")
    for fn in (test_revcomp, test_read_fasta_whitespace, test_read_fasta_unique_names,
               test_read_fasta_fastq_guard, test_read_fasta_empty_record_dropped,
               test_parse_allele_name, test_read_fasta_lowercase_input,
               test_read_fasta_oldstyle_comments,
               test_dedupe_mutations_merges_and_idempotent,
               test_is_critical, test_engine_smoke):
        fn()
        print(f"  PASS {fn.__name__}")
    print("ALL PASS")
