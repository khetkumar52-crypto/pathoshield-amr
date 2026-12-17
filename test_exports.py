#!/usr/bin/env python3
"""Export-format regression tests: the CSV stays aligned and Excel-safe, the TXT stays honest."""
import os, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import app  # noqa: E402  (gradio is needed to import the UI module; no launch happens)

SAMPLE = {
    "detected": [{"gene": "blaCTX-M-15", "allele": "blaCTX-M-15_1_AB123456",
                  "accession": "AB123456", "identity_pct": 99.2, "coverage_pct": 100.0,
                  "drug_class": "beta-lactam", "phenotype": "cefotaxime, ceftriaxone",
                  "mechanism": "ESBL", "pmids": ["12345678", "87654321"],
                  "contig": "c1", "start": 10, "end": 880, "strand": "+"}],
    "partial": [],
    "low_confidence": [],
    "mutations": [{"gene": "gyrA", "codon": 83, "change": "S83L", "gene_ref": "gyrA_wt",
                   "identity_pct": 99.1, "coverage_pct": 99.9, "drug_class": "quinolone",
                   "phenotype": "ciprofloxacin", "pmids": "11223344", "notes": "specificity",
                   "contig": "c1", "start": 100, "end": 2800, "call": "detected"}],
    "critical": [],
    "by_class": [{"drug_class": "beta-lactam", "drugs": ["cefotaxime"],
                  "genes": ["blaCTX-M-15"]}],
    "tool": "PathoShield test", "generated": "2026-01-01T00:00:00+00:00",
    "generated_human": "Thu Jan 01, 2026 00:00 UTC", "source": "test",
    "genome_bp": 1000, "contigs": 1, "contig_lengths": [1000],
    "ambiguous_bases_pct": 0.0, "seconds_alleles": 1.0, "seconds_point": 1.0,
    "seconds_db": 1.0, "species_tables": ["Escherichia coli"],
    "point_scan_mode": "one", "point_stats": {"genes_mapped": 1},
    "mapped_genes": 1, "db_alleles_skipped": 0, "db_line": "test", "scan": {},
    "contigs_too_short_to_index": 0,
    "thresholds": {"min_identity": 0.90, "min_coverage": 0.90, "partial_coverage": 0.60,
                   "partial_rule": "cov>=0.60 and (id>=0.90 or cov>=0.90)"},
    "references": "test", "citations": "test", "disclaimer": "test",
}

def test_csv_row_alignment():
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(SAMPLE, SAMPLE, p)
        with open(p, encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh))
    header = rows[0]
    assert len(header) == 14, header
    for r in rows[1:]:
        assert len(r) == len(header), (header, r)
    mut_row = rows[2]
    assert mut_row[1] == "gyrA" and mut_row[4] == "99.1"   # identity in identity_pct
    assert mut_row[9] == "11223344"                        # pmids stay in the pmids column

def test_csv_formula_injection_guard():
    s = dict(SAMPLE)
    s["detected"] = [dict(SAMPLE["detected"][0], gene="=SUM(A1)")]
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(s, s, p)
        with open(p, encoding="utf-8-sig") as fh:
            body = fh.read()
    assert "'=SUM(A1)" in body

def test_csv_pmid_list_joined():
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(SAMPLE, SAMPLE, p)
        with open(p, encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh))
    assert rows[1][9] == "12345678; 87654321"

def test_txt_carries_point_scan_line():
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(SAMPLE, SAMPLE, p)
        with open(p, encoding="utf-8") as fh:
            body = fh.read()
    assert "Point-mutation scan: one (1 wild-type gene(s) mapped)" in body

def test_txt_carries_thresholds_names_and_timestamp():
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(SAMPLE, SAMPLE, p)
        with open(p, encoding="utf-8") as fh:
            body = fh.read()
    assert "90% identity" in body and "Strongest call" in body
    assert "gyrA S83L" in body and "00:00 UTC" in body

if __name__ == "__main__":
    for fn in (test_csv_row_alignment, test_csv_formula_injection_guard,
               test_csv_pmid_list_joined, test_txt_carries_point_scan_line,
               test_txt_carries_thresholds_names_and_timestamp):
        fn()
        print(f"  PASS {fn.__name__}")
    print("EXPORTS PASS")
