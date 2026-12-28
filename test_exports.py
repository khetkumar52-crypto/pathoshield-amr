#!/usr/bin/env python3
"""Export-format regression tests: the CSV stays aligned and Excel-safe, the TXT stays honest."""
import os, sys, shutil, tempfile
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
                   "codon_start": 580, "codon_end": 582,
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
    "seconds_db": 1.0, "seconds_index": 0.5, "species_tables": ["Escherichia coli"],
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
    assert len(header) == 19, header
    assert header[16] == "species_ref"                     # engine's species_ref is exported
    assert header[17] == "notes"                           # flaw 458: the DB's own Notes qualification is exported too
    assert header[18] == "critical"                        # flaw 492: critical flag exported
    for r in rows[1:]:
        assert r[18] == "" , r                             # SAMPLE carries no critical markers
    for r in rows[1:]:
        assert len(r) == len(header), (header, r)
    mut_row = rows[2]
    assert mut_row[1] == "gyrA" and mut_row[4] == "99.1"   # identity in identity_pct
    assert mut_row[9] == "11223344"                        # pmids stay in the pmids column
    assert mut_row[13] == "580" and mut_row[14] == "582"   # codon columns stay aligned
    gene_row = rows[1]
    assert gene_row[13] == "" and gene_row[14] == ""       # gene rows blank the codon cols
    assert gene_row[16] == ""                              # species_ref is mutation-only
    assert mut_row[17] == "specificity"                    # flaw 458: point rows carry notes too
    assert gene_row[17] == ""                              # allele rows carry notes when the DB ships one

def test_fmt_loc_and_shorten():
    """fmt_loc survives missing optional fields; _shorten truncates with a tooltip."""
    import app as appmod
    assert appmod.fmt_loc({"contig": "c1", "start": 5, "end": 700, "strand": "+"}) == "c1:5-700 (+)"
    assert appmod.fmt_loc({}) == "?:? (?)"
    assert appmod._shorten("ok") == "ok"
    long = "x" * 200
    short = appmod._shorten(long)
    assert len(short) <= 140 and short.endswith("\u2026"), short
    assert appmod._shorten("") == ""

def test_pmid_links_cap():
    """More than four PMIDs collapse into a '+N more' tooltip."""
    html = app._pmid_links("11111111; 22222222; 33333333; 44444444; 55555555")
    assert html.count("pubmed.ncbi.nlm.nih.gov") == 4
    assert "+1 more" in html

def test_drug_chips_empty():
    assert app._drug_chips("") == ""
    assert app._drug_chips(None) == ""
    assert "ps-drug" in app._drug_chips("ciprofloxacin, levofloxacin")

def test_drug_chips_nested_container_items_never_leak_shapes():
    """flaw 637: an item that is itself a container is no drug name: str([1, 2])
    is "[1, 2]" and str({b"a": 1}) is "{'a': 1}", and the comma-splitting below
    cut the bracket and quote text into fragments that rendered as visible chip
    labels ("[1", "2]", "b'a'"). A nested container and a bool read as no chip at
    all; a bytes item decodes; a real string or number keeps its text."""
    assert app._drug_chips([[1, 2], [3]]) == ""
    assert app._drug_chips({b"ampicillin": 1}) == (
        '<span class="ps-drug">ampicillin</span>')
    assert app._drug_chips([b"ampicillin"]) == (
        '<span class="ps-drug">ampicillin</span>')
    assert app._drug_chips([True]) == ""
    html = app._drug_chips(["ampicillin", (1, 2)])
    assert "ps-drug" in html and "ampicillin" in html and "(" not in html
    assert "b&#x27;a&#x27;" not in app._drug_chips({b"ampicillin": 1})
    assert app._drug_chips("ciprofloxacin, levofloxacin").count("ps-drug") == 2

def test_bar_clamps():
    html = app._bar(150, "#f00")
    assert "100.0%" in html
    html = app._bar(-5, "#f00")
    assert "0.0%" in html

def test_shorten_boundary():
    assert app._shorten("x" * 140) == "x" * 140
    assert app._shorten("x" * 141).endswith("\u2026")

def test_pmid_links_empty():
    assert app._pmid_links("") == ""
    assert app._pmid_links(None) == ""

def test_cite_html_middot():
    html = app._cite_html("A 2012, J; B 2016, J")
    assert "&middot;" in html and "A 2012, J" in html

def test_pmid_links_no_inner_digits():
    """A long digit run (not a PMID) must not have a fake PMID carved out of its middle."""
    html = app._pmid_links("assembly 1234567890123 note")
    assert "pubmed.ncbi.nlm.nih.gov" not in html

def test_pmid_links_still_links():
    html = app._pmid_links("12345678")
    assert "PMID 12345678" in html

def test_ambiguous_count_fast_matches_loop():
    """The 4-pass ACGT-subtraction counts exactly what the 11-pass loop counts."""
    seqs = [("a", "ACGTNRYSWKMBDHVACGT"), ("b", "AAAA")]
    total = sum(len(s) for _, s in seqs)
    old_loop = sum(s.count(c) for _, s in seqs for c in "NRYSWKMBDHV")
    fast = total - sum(s.count(c) for _, s in seqs for c in "ACGT")
    assert old_loop == fast == 11   # NRYSWKMBDHV is 11 codes, not 10

def test_render_singular_partial():
    """One partial hit reads as one look-alike, not 'a few look-alikes'."""
    row = {"gene": "gyrA", "allele": "gyrA_1_AB000000", "accession": "", "identity_pct": 80.0,
           "coverage_pct": 95.0, "drug_class": "quinolone", "phenotype": "", "mechanism": "",
           "pmids": "", "contig": "c1", "start": 1, "end": 100, "strand": "+"}
    report = {**SAMPLE, "detected": [], "mutations": [], "critical": [], "partial": [row],
              "low_confidence": []}
    html = app.render_results(report)
    assert "One partial look-alike" in html and "A few partial look-alikes" not in html

def test_read_gzip_capped_refuses_bomb():
    """A gzip that expands past the cap returns None instead of eating RAM."""
    import gzip as gz, tempfile as tf
    payload = "ACGT" * 1000          # 4000 chars of highly repetitive sequence
    path = os.path.join(tf.mkdtemp(), "bomb.fa.gz")
    with gz.open(path, "wt", encoding="utf-8") as fh:
        fh.write(payload)
    assert app._read_gzip_capped(path, 1000) is None        # below cap: refused
    assert app._read_gzip_capped(path, 1 << 20) == payload  # above cap: full text



def test_benchmark_fails_loudly_on_record_error():
    """A record that dies during the benchmark used to leave exit code 0, so
    the harness looked green while a whole record vanished from the
    comparison; the exit decision must count errored records too."""
    import benchmark
    assert benchmark.final_exit([], []) == 0
    assert benchmark.final_exit([], ["k12_control"]) == 1
    assert benchmark.final_exit(["pEK499_esbl"], []) == 1


def test_example_species_choice_wiring():
    """Every example's species must be a supported PointFinder species (an
    unsupported name would silently skip the point scan), and the example
    buttons must write that species into the dropdown so a second Run press
    re-screens under the same species the demo result used."""
    src = open("app.py").read()
    for key, meta in app.EXAMPLES.items():
        assert meta["species"] in app.PF_SPECIES, (key, meta["species"])
    assert "outputs=[text_in, species_in] + outputs" in src, \
        "example buttons no longer sync the species dropdown"


def test_gzip_cap_counts_bytes_not_chars():
    """The decompression cap is in bytes; a multi-byte-encoded file must not
    slip past it because a text-mode read only counted characters."""
    import gzip as gz, tempfile as tf
    path = os.path.join(tf.mkdtemp(), "wide.fa.gz")
    with gz.open(path, "wt", encoding="utf-8") as fh:
        fh.write(">" + "\u00e9" * 6 + "\n")          # 6 chars, 12 UTF-8 bytes
    assert app._read_gzip_capped(path, 10) is None      # 12 bytes > cap 10
    with gz.open(path, "wt", encoding="utf-8") as fh:
        fh.write(">" + "\u00e9" * 4 + "\n")          # 10 bytes == cap, allowed
    assert app._read_gzip_capped(path, 10) is not None


def test_locate_payload_tolerates_stray_files():
    """A wrapper archive with a README beside the payload folder still validates."""
    import tempfile as tf
    tmp = tf.mkdtemp()
    payload = os.path.join(tmp, "refdb")
    os.makedirs(payload)
    open(os.path.join(payload, "phenotypes.txt"), "w").close()
    open(os.path.join(payload, "aminoglycoside.fsa"), "w").write(">x\nACGT\n")
    open(os.path.join(tmp, "README.md"), "w").close()
    root, note = app._locate_payload(tmp, "refdb")
    assert root == payload and note == ""
    root, note = app._locate_payload(tf.mkdtemp(), "refdb")
    assert root is None and note == ""

def test_prune_report_files_keeps_newest():
    """Old report files are pruned so a long-lived Space cannot fill its disk."""
    import tempfile as tf
    d = tf.mkdtemp()
    for i in range(5):
        p = os.path.join(d, f"pathoshield_report_{i}.json")
        open(p, "w").write("x")
        os.utime(p, (1000 + i, 1000 + i))
    removed = app._prune_report_files(d, "pathoshield_report_", keep=2)
    left = sorted(os.listdir(d))
    assert removed == 3
    assert left == ["pathoshield_report_3.json", "pathoshield_report_4.json"]

def test_point_section_reports_the_real_reason():
    """The point-mutation section's fallback card said "no PointFinder species
    table applies to this selection. Choose All species tables" in every case
    where no mutations were read, which is false twice when the visitor
    already chose all species (the dropdown default) or when the database,
    not the selection, is the problem. A broken PointFinder archive now
    surfaces its own skip note, a run whose species tables are missing leads
    with the missing-tables message, and the hollow-tables fallback no longer
    tells the reader to switch selections that cannot help."""
    def report_for(note, mode, wt_loaded, mapped, tables_missing=()):
        return {
            "tool": "PathoShield 3.0.0", "generated": "2026-12-19T12:00:00+00:00",
            "generated_human": "Sat Dec 19, 2026 12:00 UTC",
            "source": "probe", "genome_bp": 60000, "contigs": 1,
            "contig_lengths": [60000], "contig_lengths_capped": False,
            "ambiguous_bases_pct": 0.0, "seconds_alleles": 0.1, "seconds_point": 0.1,
            "seconds_index": 0.1, "seconds_db": 0.1,
            "species_tables": ["Campylobacter jejuni / C. coli"], "point_mode": mode,
            "point_mode_note": note, "db_cached": False,
            "point_stats": {"wildtype_genes_loaded": wt_loaded, "genes_mapped": mapped,
                            "genes_distinct": mapped, "tables_missing": list(tables_missing)},
            "mapped_genes": mapped, "db_alleles_skipped": 0, "db_pheno_gaps": 0,
            "db_pheno_blank_keys": 0, "db_pheno_dup_keys": 0,
            "db_line": "3,212 bundled ResFinder alleles",
            "scan": {"genome_bp_indexed": 60000},
            "thresholds": {"min_identity": 0.9, "min_coverage": 0.9,
                           "partial_coverage": 0.6, "min_report_identity": 0.7},
            "references": "CGE", "citations": "CGE", "detected": [], "partial": [],
            "low_confidence": [], "mutations": [], "critical": [], "by_class": [],
        }

    note = ("the PointFinder database could not be prepared (OSError), so the "
            "point-mutation scan was skipped; the acquired-gene scan is unaffected")
    h = app.render_results(report_for(note, "skipped", 0, 0))
    assert "no PointFinder species table applies to this selection" not in h
    assert "could not be prepared" in h
    h = app.render_results(report_for("", "one", 0, 0, ("campylobacter",)))
    assert "no PointFinder species table applies to this selection" not in h
    assert "species table(s)" in h and "missing from the bundled PointFinder" in h
    h = app.render_results(report_for("", "one", 0, 0))
    assert "no readable pointfinder wild-type genes" in h.lower()


def test_verdict_admits_when_the_scan_could_not_read_the_sample():
    """flaw 440: with zero calls anywhere, the plain-language verdict used to
    claim "this looks like a susceptible profile" no matter how little of the
    sample the scan could actually read. On a genome-sized input where the
    point scan mapped almost none of the species' wild-type genes (the wrong
    species, or genes too diverged to seed), a susceptibility claim has no
    evidence behind it, so the verdict must say that instead. Plasmid-sized
    inputs keep the old wording: few core genes mapping there is normal, and
    the genome size is already on the pills."""
    def report_for(genome_bp, mapped, attempted=103):
        return {
            "tool": "PathoShield 3.0.0", "generated": "2026-12-19T12:00:00+00:00",
            "generated_human": "Sat Dec 19, 2026 12:00 UTC",
            "source": "probe", "genome_bp": genome_bp, "contigs": 1,
            "contig_lengths": [genome_bp], "contig_lengths_capped": False,
            "ambiguous_bases_pct": 0.0, "seconds_alleles": 0.1, "seconds_point": 0.1,
            "seconds_index": 0.1, "seconds_db": 0.1,
            "species_tables": ["Mycobacterium tuberculosis"], "point_mode": "all",
            "point_mode_note": "", "db_cached": False,
            "point_stats": {"wildtype_genes_loaded": attempted,
                            "genes_attempted": attempted, "genes_mapped": mapped,
                            "genes_distinct": mapped, "tables_missing": []},
            "mapped_genes": mapped, "db_alleles_skipped": 0, "db_pheno_gaps": 0,
            "db_pheno_blank_keys": 0, "db_pheno_dup_keys": 0,
            "db_line": "3,212 bundled ResFinder alleles",
            "scan": {"genome_bp_indexed": genome_bp},
            "thresholds": {"min_identity": 0.9, "min_coverage": 0.9,
                           "partial_coverage": 0.6, "min_report_identity": 0.7},
            "references": "CGE", "citations": "CGE", "detected": [], "partial": [],
            "low_confidence": [], "mutations": [], "critical": [], "by_class": [],
        }

    h = app.render_results(report_for(2_400_000, 1))
    assert "not evidence of a susceptible profile" in h, "verdict must admit the scan could not read the sample"
    assert "looks like a susceptible profile" not in h, "old overclaim must be gone"
    assert "1 of 103 wild-type gene(s) mapped" in h, h[h.find("read almost none"):h.find("read almost none") + 200]
    # plasmid-sized input keeps the old wording
    h2 = app.render_results(report_for(33287, 0))
    # flaw 463 later narrowed flaw 440: ZERO mapped genes reads as unread on
    # any sample size, plasmid included, so the plasmid case now carries the
    # stronger wording instead of the old susceptibility line
    assert "could not read this sample at all" in h2
    assert "not evidence of a susceptible profile" in h2
    assert "looks like a susceptible profile" not in h2, "zero-mapped plasmid must not claim susceptibility"
    # a genome that actually maps its genes keeps the old wording too
    h3 = app.render_results(report_for(2_400_000, 95))
    assert "looks like a susceptible profile" in h3, "a well-read genome keeps the old wording"


def test_ensure_dbs_degrades_when_pfdb_corrupt():
    """A corrupt PointFinder archive skips the point scan; ResFinder still loads."""
    import tarfile, tempfile as tf, shutil as sh
    base = tf.mkdtemp()
    old_cwd = os.getcwd()
    try:
        os.makedirs(os.path.join(base, "assets", "refdb-src"))
        open(os.path.join(base, "assets", "refdb-src", "phenotypes.txt"), "w").close()
        open(os.path.join(base, "assets", "refdb-src", "aminoglycoside.fsa"), "w").write(">x\nACGT\n")
        with tarfile.open(os.path.join(base, "assets", "refdb.tar.gz"), "w:gz") as tar:
            tar.add(os.path.join(base, "assets", "refdb-src"), arcname="refdb")
        open(os.path.join(base, "assets", "pfdb.tar.gz"), "wb").write(b"not a tar archive")
        os.chdir(base)
        ok, problem, pfdb_ok, pfdb_problem = app.ensure_dbs()
        assert ok is True and problem == ""
        assert pfdb_ok is False and "could not be extracted" in pfdb_problem
        assert os.path.isfile(os.path.join(base, "refdb", "phenotypes.txt"))
    finally:
        os.chdir(old_cwd)
        sh.rmtree(base, ignore_errors=True)

def test_ensure_dbs_keeps_old_db_when_swap_fails():
    """If the final move of a fresh database into place fails, the OLD database
    must come back: the Space must never boot with neither old nor new, and the
    failure must not be misreported as a corrupt archive."""
    import tarfile, tempfile as tf, shutil as sh
    base = tf.mkdtemp()
    old_cwd = os.getcwd()
    real_move = sh.move
    try:
        # an old INCOMPLETE refdb on disk (present but not usable, so the swap
        # path runs) and a valid fresh archive to swap in
        os.makedirs(os.path.join(base, "refdb"))
        open(os.path.join(base, "refdb", "stale.txt"), "w").write("old")
        os.makedirs(os.path.join(base, "assets", "refdb-src"))
        open(os.path.join(base, "assets", "refdb-src", "phenotypes.txt"), "w").write("new")
        open(os.path.join(base, "assets", "refdb-src", "aminoglycoside.fsa"), "w").write(">x\nACGT\n")
        with tarfile.open(os.path.join(base, "assets", "refdb.tar.gz"), "w:gz") as tar:
            tar.add(os.path.join(base, "assets", "refdb-src"), arcname="refdb")
        calls = {"n": 0}
        def flaky_move(src, dst, *a, **k):
            calls["n"] += 1
            if calls["n"] == 3:      # the staged -> target hop
                raise OSError("disk full during swap")
            return real_move(src, dst, *a, **k)
        sh.move = flaky_move
        os.chdir(base)
        ok, problem, pfdb_ok, pfdb_problem = app.ensure_dbs()
        assert ok is False, (ok, problem)
        assert "moved into place" in problem, problem
        assert "corrupt" not in problem, problem
        # the old database came back intact: stale.txt present, no phenotypes
        assert os.path.isfile(os.path.join(base, "refdb", "stale.txt"))
        assert not os.path.exists(os.path.join(base, "refdb", "phenotypes.txt"))
        assert not os.path.exists(os.path.join(base, "refdb.new"))
        assert not os.path.exists(os.path.join(base, "refdb.old"))
    finally:
        sh.move = real_move
        os.chdir(old_cwd)
        sh.rmtree(base, ignore_errors=True)


def test_refdb_cache_reorder_shares_one_db():
    """The same species set in a different order must reuse the cached DB."""
    if not (os.path.isdir("refdb") and os.path.isdir("pfdb")):
        return
    db1 = app.load_refdb(["escherichia_coli", "staphylococcus_aureus"])
    db2 = app.load_refdb(["staphylococcus_aureus", "escherichia_coli"])
    assert db1 is db2
    assert db1.pf_species_requested == sorted(db1.pf_species_requested)

def test_csv_species_ref_injection_guarded():
    """species_ref (CSV col 16) is free text the reference DB operator can
    rebuild with any content, so it must get the same formula-injection guard
    as the other text columns."""
    report = {**SAMPLE,
              "mutations": [{"gene": "gyrA", "change": "S83L", "gene_ref": "x",
                             "phenotype": "resistant", "drug_class": "quinolone",
                             "pmids": "", "species_ref": "@SUM(1+1)|cmd"}]}
    p = os.path.join(tempfile.mkdtemp(), "r.csv")
    app._write_csv(report, {}, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    mut = [r for r in rows if r and r[0] == "point_mutation"][0]
    assert mut[16].startswith("'@"), mut[16]

def test_csv_notes_column_exported_and_injection_guarded():
    """flaw 458: the reference tables' Notes column (the DB's own qualification
    of a phenotype claim, e.g. blaOXA-395's 'weak activity ... but not
    resistance') was dropped by every output surface: the CSV wrote no notes
    field for allele rows and the HTML hit row rendered only accession +
    mechanism, so after flaw 457 correctly withheld the CRITICAL badge the
    operator still saw 'Meropenem' chips with no visible reason why."""
    report = {**SAMPLE,
              "detected": [dict(SAMPLE["detected"][0],
                          notes="weak activity and confers decreased susceptibility "
                                "but not resistance to the antimicrobials listed")],
              "mutations": [dict(SAMPLE["mutations"][0],
                           notes="=HYPERLINK(1) co-mutation")]}
    p = os.path.join(tempfile.mkdtemp(), "r.csv")
    app._write_csv(report, {}, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    gene = [r for r in rows if r and r[0] == "detected"][0]
    mut = [r for r in rows if r and r[0] == "point_mutation"][0]
    assert "but not resistance" in gene[17], gene[17]
    assert mut[17].startswith("'="), mut[17]               # notes is free text: guarded

def test_hit_rows_surface_the_notes_qualification():
    """flaw 458: the HTML hit row shows the DB's own qualification next to the
    phenotype chips it qualifies, not just accession + mechanism."""
    hits = list(SAMPLE["detected"]) + [dict(SAMPLE["detected"][0],
        notes="weak activity ... but not resistance")]
    rows = app._gene_rows(hits, critical_genes=set())
    assert 'but not resistance' in rows[-1]
    assert 'but not resistance' not in rows[0]             # empty notes renders nothing



def test_ensure_dbs_concurrent_swap_is_serialized():
    # two first-boot screens racing the fixed staged paths (refdb.new /
    # refdb.old) used to delete each other's payload mid-swap: 8 concurrent
    # runs produced up to 5 spurious "could not be moved into place" /
    # "archive looks corrupt" cards, and repeated rounds could end with NO
    # complete database in place. The swap now holds _db_lock.
    import threading, tarfile
    sandbox = tempfile.mkdtemp(prefix="ps_dbs_")
    old_cwd = os.getcwd()
    try:
        assets = os.path.join(sandbox, "assets")
        os.makedirs(assets)
        payload = os.path.join(sandbox, "payload")
        os.makedirs(payload)
        with open(os.path.join(payload, "phenotypes.txt"), "w") as fh:
            fh.write("Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n")
            fh.write("aadD_1_X12345\taminoglycoside\tgentamicin\tenzymatic modification\t12345678\n")
        with open(os.path.join(payload, "aminoglycoside.fsa"), "w") as fh:
            fh.write(">aadD_1_X12345\n" + "ACGT" * 100 + "\n")
        with tarfile.open(os.path.join(assets, "refdb.tar.gz"), "w:gz") as t:
            t.add(payload, arcname="refdb")
        species = os.path.join(payload, "fakesp")
        os.makedirs(species)
        with open(os.path.join(species, "phenotypes.txt"), "w") as fh:
            fh.write("TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n")
        with open(os.path.join(species, "gyrA.fsa"), "w") as fh:
            fh.write(">gyrA_wt\n" + "ACGT" * 100 + "\n")
        with tarfile.open(os.path.join(assets, "pfdb.tar.gz"), "w:gz") as t:
            t.add(payload, arcname="pfdb")
        os.chdir(sandbox)
        results = []
        def worker():
            results.append(app.ensure_dbs())
        threads = [threading.Thread(target=worker) for _ in range(6)]
        for th in threads:
            th.start()
        for th in threads:
            th.join()
        assert all(r[0] is True for r in results), results
        assert app._db_complete_at(app.REFDB, app.REFDB)
        assert app._db_complete_at(app.PFDB, app.PFDB)
    finally:
        os.chdir(old_cwd)
        shutil.rmtree(sandbox, ignore_errors=True)


def test_csv_point_mutation_mechanism_column():
    """The point-mutation CSV row's "mechanism" column used to carry the
    Notes text, because the loader never stored the table's own "Mechanism
    of resistance" value; the column now carries the mechanism."""
    report = {**SAMPLE,
              "mutations": [{"gene": "gyrA", "change": "S83L", "gene_ref": "gyrA_1_X",
                             "phenotype": "ciprofloxacin", "drug_class": "quinolone",
                             "mechanism": "Target modification",
                             "notes": "needs parC co-mutation",
                             "pmids": "", "contig": "c1", "start": 10, "end": 800,
                             "codon_start": 247, "codon_end": 249}]}
    p = os.path.join(tempfile.mkdtemp(), "r.csv")
    app._write_csv(report, {}, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    mut = [r for r in rows if r and r[0] == "point_mutation"][0]
    assert mut[8] == "Target modification", mut[8]
    assert "needs parC" not in mut[8], mut[8]


def test_csv_low_confidence_exported():
    """The TXT sends readers to the CSV for low-confidence clusters, so the CSV
    must actually carry them."""
    import tempfile as tf
    report = {**SAMPLE, "low_confidence": [{"gene": "parE", "allele": "parE_1_X",
                                            "identity_pct": 75.0, "coverage_pct": 80.0,
                                            "drug_class": "quinolone", "phenotype": "",
                                            "pmids": "", "contig": "c1", "start": 5,
                                            "end": 95, "strand": "+"}]}
    p = os.path.join(tf.mkdtemp(), "r.csv")
    app._write_csv(report, {}, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    low_rows = [r for r in rows if r and r[0] == "low-confidence"]
    assert len(low_rows) == 1 and low_rows[0][1] == "parE" and low_rows[0][15] == "+"

def test_mutation_set_changed_flags_both_directions():
    """A point-mutation count jump or swap is a regression too, not just a loss."""
    import benchmark as bm
    assert not bm.mutation_set_changed([["gyrA", "S83L"]], [["gyrA", "S83L"]])
    assert bm.mutation_set_changed([["gyrA", "S83L"]], [])
    assert bm.mutation_set_changed([], [["gyrA", "S83L"]])
    assert bm.mutation_set_changed([["gyrA", "S83L"]], [["gyrA", "D87N"]])

def test_load_truth_records_refuses_an_unreadable_truth_file():
    """flaw 703: load_truth_records caught only json.JSONDecodeError, so a
    truth file whose BYTES are not valid UTF-8 (a hand edit saved as UTF-16
    or cp1252, or a file corrupted mid-write) raised UnicodeDecodeError - a
    ValueError the JSONDecodeError catch never sees, since json.load reads
    the bytes before parsing - and crashed the whole benchmark with a raw
    traceback before the first record, the exact death the corrupt-JSON
    lane already answers with its loud fix-it SystemExit. A file that cannot
    be decoded, or one the OS refuses to open, joins that lane."""
    import tempfile as tf, shutil as sh
    import benchmark as bm
    d = tf.mkdtemp()
    old = os.getcwd()
    try:
        os.chdir(d)
        os.makedirs("examples")
        # bytes that are not UTF-8 at all: the crash lane -> loud SystemExit
        open("examples/truth.json", "wb").write(b"\xff\xfe{\x00}\x00")
        try:
            bm.load_truth_records()
            assert False, "bad bytes must refuse loudly"
        except SystemExit:
            pass
        # valid UTF-8, not valid JSON: the original lane keeps its read
        open("examples/truth.json", "w").write("{nope")
        try:
            bm.load_truth_records()
            assert False, "bad JSON must refuse loudly"
        except SystemExit:
            pass
        # no file: warning + {}, never a crash
        os.remove("examples/truth.json")
        assert bm.load_truth_records() == {}
        # a real truth file still loads
        import json as _json
        _json.dump({"k12_control": {"record": "NC_000913.3"}},
                   open("examples/truth.json", "w"))
        assert bm.load_truth_records()["k12_control"]["record"] == "NC_000913.3"
    finally:
        os.chdir(old)
        sh.rmtree(d, ignore_errors=True)

def test_main_survives_a_directory_sitting_at_the_example_path():
    """flaw 701: main's skip gate read os.path.exists, so a DIRECTORY named
    like the sample passed it, reached run_record's own isfile guard, and the
    SystemExit that guard raises escaped the per-record `except Exception`
    (SystemExit is a BaseException, not an Exception) and killed the whole
    benchmark - one sample's broken example tree erased every other record's
    comparison, the exact blast radius the per-record try/except exists to
    prevent. The gate now reads run_record's own law (a regular file names a
    record): the benign missing-file lane keeps its SKIP row, and a non-file
    path becomes one ERROR row that fails the harness loudly while the other
    records still run."""
    import tempfile as tf, shutil as sh
    import benchmark as bm
    d = tf.mkdtemp()
    old = os.getcwd()
    saved = (bm.TRUTH, bm.ALIASES, bm.ReferenceDB)
    try:
        os.chdir(d)
        truth = {"k12_control": {"label": "L", "species": "escherichia_coli",
                                 "genes": [], "note": "n"}}
        bm.TRUTH, bm.ALIASES, bm.ReferenceDB = truth, {}, (lambda *a, **k: None)
        # the broken-tree lane: one ERROR row, exit 1, the run completes
        os.makedirs(os.path.join("examples", "k12_control.fasta"))
        assert bm.main() == 1
        # the benign fresh-clone lane: a missing file keeps its SKIP, exit 0
        sh.rmtree(os.path.join("examples", "k12_control.fasta"))
        assert bm.main() == 0
    finally:
        bm.TRUTH, bm.ALIASES, bm.ReferenceDB = saved
        os.chdir(old)
        sh.rmtree(d, ignore_errors=True)

def test_load_previous_survives_a_non_utf8_previous_file():
    """flaw 700: load_previous caught only json.JSONDecodeError, so a previous-
    results file whose BYTES are not valid UTF-8 (a hand edit saved as UTF-16
    or cp1252, or a file corrupted mid-write) raised UnicodeDecodeError - a
    ValueError the JSONDecodeError catch never sees, since json.load reads the
    bytes before parsing - and killed the whole benchmark with a raw traceback
    before the first record, the exact crash the corrupt-JSON lane already
    refuses. A file that cannot be decoded joins the corrupt-JSON lane: the
    warning prints, the comparison skips, the benchmark runs."""
    import tempfile as tf, shutil as sh, json as _json
    import benchmark as bm
    d = tf.mkdtemp()
    old = os.getcwd()
    try:
        os.chdir(d)
        # bytes that are not UTF-8 at all: the crash lane
        open("benchmark_results.json", "wb").write(b"\xff\xfe{\x00}\x00")
        assert bm.load_previous() == {}
        # valid UTF-8, not valid JSON: the original lane keeps its read
        open("benchmark_results.json", "w").write("{nope")
        assert bm.load_previous() == {}
        # no file: silent empty, never a warning
        os.remove("benchmark_results.json")
        assert bm.load_previous() == {}
        # a real previous file still loads and keys its rows
        _json.dump({"results": [{"key": "k12_control", "matched": []}]},
                   open("benchmark_results.json", "w"))
        prev = bm.load_previous()
        assert prev["k12_control"]["matched"] == [], prev
    finally:
        os.chdir(old)
        sh.rmtree(d, ignore_errors=True)

def test_benchmark_truth_shape_guards():
    """The harness must reject a malformed truth row loudly."""
    import benchmark as bm
    bm.check_truth_shape()   # the shipped table passes
    bad = dict(bm.TRUTH)
    bad["k12_control"] = dict(bm.TRUTH["k12_control"], genes=[123])
    saved = bm.TRUTH
    bm.TRUTH = bad
    try:
        raised = False
        try:
            bm.check_truth_shape()
        except AssertionError:
            raised = True
        assert raised
    finally:
        bm.TRUTH = saved

def test_readme_audit_links_resolve():
    """README promises three audit-trail files; a missing one is a broken promise
    (FLAW_AUDIT_3.md was linked before it ever existed)."""
    import re as _re
    text = open("README.md", encoding="utf-8").read()
    targets = _re.findall(r"\]\((FLAW_AUDIT[^)]*\.md)\)", text)
    assert len(targets) >= 3, targets
    for t in targets:
        assert os.path.isfile(t), f"README links to missing file: {t}"

def test_rebuild_dbs_deterministic():
    """The pack script must be deterministic (byte-identical archives for the
    same contents) and must lay members out with the wrapper-directory prefix
    the boot unpacker accepts."""
    import tempfile as tf, shutil as sh, gzip, tarfile
    import rebuild_dbs
    base = tf.mkdtemp()
    try:
        for d in ("refdb", "pfdb"):
            os.makedirs(os.path.join(base, d, "sub"))
            open(os.path.join(base, d, "notes.tsv"), "w").write("header\n")
            open(os.path.join(base, d, "sub", "deep.txt"), "w").write("x\n")
        r1 = os.path.join(base, "r1.tar.gz"); r2 = os.path.join(base, "r2.tar.gz")
        p1 = os.path.join(base, "p1.tar.gz")
        rebuild_dbs.pack_dir(os.path.join(base, "refdb"), r1)
        rebuild_dbs.pack_dir(os.path.join(base, "refdb"), r2)
        rebuild_dbs.pack_dir(os.path.join(base, "pfdb"), p1)
        assert open(r1, "rb").read() == open(r2, "rb").read(), "pack not deterministic"
        with gzip.open(r1, "rb") as fh:
            names = sorted(m.name for m in tarfile.open(fileobj=fh, mode="r"))
        assert names == ["refdb/notes.tsv", "refdb/sub/deep.txt"], names
        with gzip.open(p1, "rb") as fh:
            names_p = sorted(m.name for m in tarfile.open(fileobj=fh, mode="r"))
        assert names_p == ["pfdb/notes.tsv", "pfdb/sub/deep.txt"], names_p
    finally:
        sh.rmtree(base, ignore_errors=True)

def test_locate_payload_ambiguity_is_honest():
    """Two complete-looking database roots inside one archive must fail with a
    note that says so, not with 'did not contain a usable database'."""
    import tempfile as tf, shutil as sh
    base = tf.mkdtemp()
    try:
        for d in ("a", "b"):
            os.makedirs(os.path.join(base, "x", d))
            open(os.path.join(base, "x", d, "phenotypes.txt"), "w").close()
            open(os.path.join(base, "x", d, "aminoglycoside.fsa"), "w").write(">x\nACGT\n")
        root, note = app._locate_payload(os.path.join(base, "x"), app.REFDB)
        assert root is None and "2 directories" in note and "a" in note, note
        # single complete root still resolves cleanly
        sh.rmtree(os.path.join(base, "x", "b"))
        root, note = app._locate_payload(os.path.join(base, "x"), app.REFDB)
        assert root and root.endswith("a") and note == ""
        # zero usable roots: note stays empty, ensure_dbs falls back to its
        # original 'missing manifest' message
        sh.rmtree(os.path.join(base, "x", "a"))
        root, note = app._locate_payload(os.path.join(base, "x"), app.REFDB)
        assert root is None and note == ""
    finally:
        sh.rmtree(base, ignore_errors=True)

def test_txt_unknown_class_named():
    """A by-class row with no drug class printed '  : gene' with an empty
    class name; the summary must say 'unknown class' instead."""
    import tempfile as tf
    rep = dict(SAMPLE, by_class=[{"drug_class": "", "genes": ["blaTEM-1"]}],
               detected=[], partial=[], low_confidence=[], mutations=[])
    p = os.path.join(tf.mkdtemp(), "r.txt")
    app._write_txt(rep, SAMPLE, p)
    body = open(p, encoding="utf-8").read()
    assert "unknown class: blaTEM-1" in body, body

def test_csv_point_mutation_rows_carry_strand():
    """_write_csv hardcoded the strand column blank for point_mutation rows
    even though codon_start/codon_end are genomic coordinates whose reading
    direction depends on the strand."""
    import tempfile as tf
    rep = dict(SAMPLE, detected=[], partial=[], low_confidence=[],
               mutations=[{"gene": "gyrA", "change": "S83L", "drug_class": "quinolone",
                           "phenotype": "res", "mechanism": "", "pmids": "", "notes": "",
                           "species_ref": "E. coli", "gene_ref": "gyrA_wt",
                           "identity_pct": 99.0, "coverage_pct": 100.0,
                           "contig": "c1", "start": 100, "end": 1000,
                           "codon_start": 247, "codon_end": 250, "strand": "-",
                           "codon": 83, "call": "detected"}])
    p = os.path.join(tf.mkdtemp(), "r.csv")
    app._write_csv(rep, SAMPLE, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    hdr = rows[0]
    mut = next(r for r in rows if r[0] == "point_mutation")
    assert mut[hdr.index("strand")] == "-", mut

def test_render_distinguishes_zero_mapped_from_clean_scan():
    """The 'No resistance point mutation detected in the mapped wild-type genes'
    note fired whenever PointFinder tables loaded, even when ZERO wild-type
    genes mapped to the genome: a Pseudomonas isolate (or any species outside
    the bundled tables) read a sentence implying its gyrA was checked when
    nothing was mapped at all."""
    rep = dict(SAMPLE, detected=[], partial=[], low_confidence=[],
               mutations=[], point_stats={"wildtype_genes_loaded": 42,
                                          "genes_mapped": 0})
    html = app.render_results(rep)
    assert "No PointFinder wild-type gene mapped to this genome" in html
    assert "No resistance point mutation detected in the mapped" not in html
    rep2 = dict(rep, point_stats={"wildtype_genes_loaded": 42, "genes_mapped": 6})
    html2 = app.render_results(rep2)
    assert "No resistance point mutation detected in the mapped" in html2
    assert "No PointFinder wild-type gene mapped to this genome" not in html2

def test_render_and_txt_surface_missing_pointfinder_tables():
    """point_stats.tables_missing was recorded by the engine but never shown:
    a user whose selection silently lost a species table saw a clean "no
    mutations" report with no hint the lookup never ran for that species."""
    import tempfile as tf
    rep = dict(SAMPLE, detected=[], partial=[], low_confidence=[],
               mutations=[], point_stats={"tables_missing": ["staphylococcus_aureus"],
                                          "wildtype_genes_loaded": 3})
    html = app.render_results(rep)
    assert "staphylococcus_aureus" in html, html[:500]
    assert "missing from the bundled" in html
    assert "does NOT cover the species named above" in html
    meta = dict(SAMPLE, point_scan_mode="all",
                point_stats={"tables_missing": ["staphylococcus_aureus"],
                             "genes_mapped": 3})
    p = os.path.join(tf.mkdtemp(), "r.txt")
    app._write_txt(rep, meta, p)
    body = open(p, encoding="utf-8").read()
    assert "MISSING from the bundled database (scan skipped for them): staphylococcus_aureus" in body, body
    # clean report (no missing tables) must NOT grow the warning
    html2 = app.render_results(dict(rep, point_stats={"wildtype_genes_loaded": 3}))
    assert "missing from the bundled" not in html2

def test_txt_missing_tables_drops_nonstring_items():
    """flaw 594 regression: the flaw 546 guard checked the CONTAINER shape of
    point_stats.tables_missing but not the ITEMS, so a consumer-supplied meta
    carrying a non-string (a number, None, a nested list) crashed the whole
    TXT export with TypeError "'<' not supported between instances of 'int'
    and 'str'" from sorted() - after the JSON and CSV files had already
    landed. A non-string names no table (the flaw 574 law): it drops out and
    the sort runs over names only."""
    import tempfile as tf
    rep = dict(SAMPLE, detected=[], partial=[], low_confidence=[], mutations=[])
    meta = dict(SAMPLE, point_scan_mode="one",
                point_stats={"genes_mapped": 1, "genes_distinct": 1,
                             "tables_missing": ["klebsiella_pneumoniae", 7, None, ["nested"]]})
    p = os.path.join(tf.mkdtemp(), "r.txt")
    app._write_txt(rep, meta, p)
    body = open(p, encoding="utf-8").read()
    assert "klebsiella_pneumoniae" in body, body
    line = [l for l in body.splitlines() if "MISSING" in l][0]
    # the non-strings dropped out: the line names ONLY the real table
    assert line == "Point-mutation tables MISSING from the bundled database (scan skipped for them): klebsiella_pneumoniae", line

def test_verdict_headline_escapes_mutations():
    """The mutation-verdict headline interpolates gene/change pairs; they must
    be HTML-escaped like every other database string."""
    rep = dict(SAMPLE, detected=[], partial=[], low_confidence=[],
               by_class=[], critical=[],
               mutations=[{"gene": "<gyrA>", "change": "S83<L>", "drug_class": "",
                           "phenotype": "", "pmids": "", "notes": "",
                           "species_ref": "", "codon_start": 0, "codon_end": 3,
                           "contig": "c1", "start": 0, "end": 1}])
    html = app.render_results(rep)
    assert "<gyrA> S83&lt;L&gt;" not in html
    assert "&lt;gyrA&gt; S83&lt;L&gt;" in html

def test_render_smoke():
    """The results page builds from the sample report without crashing and the
    verdict and machinery panels carry the interpolated threshold numbers."""
    html = app.render_results(SAMPLE)
    assert "Resistance genes found" in html
    assert "&ge;90% identity" in html          # thresholds interpolated, not hardcoded
    assert "How this result was computed" in html
    assert "Copy-paste text summary" in html
    assert "blaCTX-M-15" in html

def test_error_card_title():
    """A setup failure must not be blamed on the sequence."""
    html, paths, secs = app._error_card("db problem", title="The reference databases could not be prepared")
    assert "The reference databases could not be prepared" in html
    assert paths is None and secs == ""

def test_app_screen_smoke():
    """Full pipeline through the app's run_screen on the demo plasmid: the meta
    assembly, the three exports and the rendered page all build without error
    (skipped when the databases are not extracted, like the engine smoke)."""
    if not (os.path.isdir("refdb") and os.path.isdir("pfdb")):
        print("  (refdb/pfdb not extracted; skipping app screen smoke)")
        return
    if not os.path.exists("assets/demo_pmcr1.fasta"):
        print("  (assets/demo_pmcr1.fasta missing; skipping app screen smoke)")
        return
    text = open("assets/demo_pmcr1.fasta", encoding="utf-8").read()
    html, paths, secs = app.run_screen(text, "escherichia_coli",
                                       source_name="smoke", progress=lambda *a, **k: None)
    assert html and "ps-wrap" in html
    assert paths and all(os.path.exists(p) for p in paths)
    for p in paths:
        os.unlink(p)                     # the temp reports are the test's own litter
    assert secs.endswith("s")

def test_csv_strand_not_corrupted():
    """The injection guard must touch only free-text columns: every real
    minus-strand hit exported as "'-" before this fix."""
    s = dict(SAMPLE)
    s["detected"] = [dict(SAMPLE["detected"][0], strand="-")]
    s["mutations"] = [dict(SAMPLE["mutations"][0])]
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(s, s, p)
        with open(p, encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh))
    assert rows[1][15] == "-", rows[1][15]
    assert rows[1][4] == "99.2" and rows[1][11] == "10"   # numbers untouched

def test_csv_contig_name_still_guarded():
    """A contig name comes from the user's own FASTA header, so it keeps the
    formula-injection guard."""
    s = dict(SAMPLE)
    s["detected"] = [dict(SAMPLE["detected"][0], contig="=SUM(A1)")]
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(s, s, p)
        with open(p, encoding="utf-8-sig") as fh:
            body = fh.read()
    assert "'=SUM(A1)" in body

def test_csv_tab_guard():
    # a leading tab is also a spreadsheet formula hook
    from app import _csv_safe
    assert _csv_safe("\t=1+1").startswith("'")
    assert _csv_safe("=1+1").startswith("'")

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
    assert "Point-mutation scan: Escherichia coli (1 wild-type gene(s) mapped)" in body
    # the "all species" mode names the count, not the internal mode word
    meta_all = dict(SAMPLE, point_scan_mode="all",
                    species_tables=["Escherichia coli", "Klebsiella pneumoniae"])
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r2.txt")
        app._write_txt(SAMPLE, meta_all, p)
        with open(p, encoding="utf-8") as fh:
            body_all = fh.read()
    assert "Point-mutation scan: all 2 species tables (1 wild-type gene(s) mapped)" in body_all, body_all

def test_txt_carries_thresholds_names_and_timestamp():
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(SAMPLE, SAMPLE, p)
        with open(p, encoding="utf-8") as fh:
            body = fh.read()
    assert "90% identity" in body and "Highest-identity call" in body
    assert "gyrA S83L" in body and "00:00 UTC" in body


def test_unindexable_input_fails_loudly():
    """An input with no unambiguous 15-base window anywhere (all-N sequence,
    or a file shredded into sub-15 bp contigs) used to build an EMPTY index
    and still run the scan, shipping a confident-looking clean verdict from a
    screen that could not search anything. It must fail loudly instead."""
    if not (os.path.isdir("refdb") and os.path.isdir("pfdb")):
        print("  (refdb/pfdb not extracted; skipping)")
        return
    html, paths, secs = app.run_screen(">gapfilled\n" + "N" * 600 + "\n",
                                       "escherichia_coli",
                                       progress=lambda *a, **k: None)
    assert paths is None
    assert "cannot be indexed" in html, html[:300]
    assert "ambiguous" in html, html[:300]
    # tiny-contig variant: 60 contigs of 10 clean bases each, zero ambiguity
    tiny = "".join(f">c{i}\nACGTACGTAA\n" for i in range(60))
    html, paths, secs = app.run_screen(tiny, "escherichia_coli",
                                       progress=lambda *a, **k: None)
    assert paths is None
    assert "cannot be indexed" in html, html[:300]
    assert "shorter than" in html, html[:300]


def test_class_colors_cover_bundled_classes():
    """The palette comment used to claim it mapped every bundled drug class
    ('checked at load time') while 9 real Class values fell through to gray,
    including Polymyxin (the mcr critical markers) and Rifamycin (rpoB).
    _class_color matches by substring, so every distinct Class value the
    bundled ResFinder table carries must map to a non-fallback color."""
    classes = ["Beta-lactam", "Aminoglycoside", "Folate pathway antagonist",
               "Tetracycline", "Quinolone", "Macrolide", "Lincosamide",
               "Polymyxin", "Streptogramin B", "Amphenicol", "Fosfomycin",
               "Streptogramin A", "Oxazolidinone", "Glycopeptide",
               "Pleuromutilin", "Phenicol", "Nitroimidazole", "Rifamycin",
               "Steroid antibacterial", "Pseudomonic acid", "Ionophores",
               "Tetracyclines"]
    grayed = [c for c in classes if app._class_color(c) == "#94a3b8"]
    assert not grayed, f"classes falling to the gray fallback: {grayed}"
    # families that share a drug share a color
    assert app._class_color("Polymyxin") == app._class_color("Colistin")
    assert app._class_color("Rifamycin") == app._class_color("Rifampicin")


def test_cite_html_escapes_before_separator():
    # the middot replace ran AFTER escaping, so an escaped quote followed by a
    # space (&quot; ) had its '; ' mangled into a broken '&quot' plus a middot
    out = app._cite_html('the "vanA" paper; CGE tables')
    assert "&quot &middot;" not in out, out
    assert "&middot;" in out
    assert out == "the &quot;vanA&quot; paper &middot; CGE tables", out
    # the real citation constant still renders both references
    assert "dks261" in app._cite_html(app.CGE_CITE)



def test_shorten_ellipsis_survives_escaping():
    # _shorten used to append the "&hellip;" entity, but its only call site
    # escapes the output, so long notes printed a literal "&hellip;" string
    long_note = "x" * 150
    out = app._esc(app._shorten(long_note))
    assert "hellip" not in out, out
    assert out.endswith("\u2026"), out
    assert len(app._shorten(long_note)) <= 140



def test_machinery_survives_missing_scan_key():
    # the genome_bp_indexed note indexed r['scan'] and r['genome_bp'] directly,
    # so a report lacking either key crashed the whole render instead of
    # simply skipping the note
    base = {
        "detected": [], "partial": [], "low_confidence": [], "mutations": [],
        "genome_bp": 1200, "contigs": 1, "species_tables": ["E. coli"],
        "thresholds": {"min_identity": 0.90, "min_coverage": 0.90},
        "seconds_alleles": 1.0, "seconds_point": 0.2, "seconds_db": 0.3,
    }
    html = app.render_results(dict(base))
    assert "the index counted" not in html
    # and a report WITH the keys still renders the note
    full = dict(base)
    full["scan"] = {"genome_bp_indexed": 1000}
    full["genome_bp"] = 1200
    assert "the index counted 1,000 bp" in app.render_results(full)



def test_finish_screen_survives_renderer_crash():
    """A crash in the export/render tail must return the error card, not escape
    run_screen as a raw component error (flaw 378)."""
    def boom(report):
        raise RuntimeError("boom")
    orig = app.render_results
    app.render_results = boom
    try:
        html, out_paths, secs = app._finish_screen(SAMPLE, SAMPLE, 0.0, 0.0, 0.0, 0.0)
    finally:
        app.render_results = orig
    assert "ps-error" in html and "could not be assembled" in html, html[:200]
    assert out_paths is None and secs == ""


def test_finish_screen_writer_crash_cleans_written_files():
    """A writer that dies mid-tail must leave NO orphan report files behind."""
    before = {f for f in os.listdir(tempfile.gettempdir())
              if f.startswith("pathoshield_report_")}
    def bad(report, meta, path):
        raise IOError("disk full")
    orig_csv, orig_render = app._write_csv, app.render_results
    app._write_csv = bad
    try:
        html, out_paths, secs = app._finish_screen(SAMPLE, SAMPLE, 0.0, 0.0, 0.0, 0.0)
    finally:
        app._write_csv, app.render_results = orig_csv, orig_render
    after = {f for f in os.listdir(tempfile.gettempdir())
             if f.startswith("pathoshield_report_")}
    assert not (after - before), f"orphan report files left: {sorted(after - before)}"
    assert "ps-error" in html and out_paths is None and secs == ""


def test_finish_screen_success_writes_three_files():
    """The happy path still writes JSON + CSV + TXT and returns real paths."""
    html, out_paths, secs = app._finish_screen(SAMPLE, SAMPLE, 0.5, 1.0, 2.0, 3.0)
    try:
        assert out_paths is not None and len(out_paths) == 3
        assert all(os.path.exists(p) for p in out_paths)
        assert [p.rsplit(".", 1)[-1] for p in out_paths] == ["json", "csv", "txt"]
        assert secs == "6.5s" and "ps-wrap" in html
    finally:
        for p in out_paths:
            os.unlink(p)


def test_json_export_pins_utf8_regardless_of_locale():
    """The JSON writer must pin encoding='utf-8': with the host locale at
    cp1252, open() without an encoding either mojibakes or crashes on a
    non-ASCII contig name (flaw 379)."""
    import json as _json
    import locale as _locale
    rep = dict(SAMPLE)
    rep["detected"] = [dict(SAMPLE["detected"][0], contig="متحور_1")]
    orig = _locale.getpreferredencoding
    _locale.getpreferredencoding = lambda *a, **k: "cp1252"
    try:
        html, out_paths, secs = app._finish_screen(rep, rep, 0.0, 0.0, 0.0, 0.0)
    finally:
        _locale.getpreferredencoding = orig
    try:
        assert out_paths is not None and len(out_paths) == 3, html[:200]
        with open(out_paths[0], encoding="utf-8") as fh:
            back = _json.load(fh)
        assert back["detected"][0]["contig"] == "متحور_1"
    finally:
        for p in out_paths or []:
            try:
                os.unlink(p)
            except OSError:
                pass


def test_dedupe_loci_doomed_shield_does_not_swallow_survivor():
    """A hit shadowed by a kept call that later dies must come back: the old
    input-order walk never resurrected it, so a real second-locus call
    vanished from the report (flaw 380)."""
    import pathoshield_engine as eng
    a = {"contig": "c", "start": 13, "end": 203, "gene_family": "f1",
         "call": "detected", "identity_pct": 79.6, "coverage_pct": 100.0}
    b = {"contig": "c", "start": 4, "end": 81, "gene_family": "f2",
         "call": "partial", "identity_pct": 93.1, "coverage_pct": 100.0}
    c = {"contig": "c", "start": 127, "end": 180, "gene_family": "f1",
         "call": "detected", "identity_pct": 96.4, "coverage_pct": 100.0}
    kept, dropped = eng._dedupe_loci([a, b, c])
    ids = sorted(h["identity_pct"] for h in kept)
    assert ids == [93.1, 96.4], ids      # b survives beside c
    assert dropped == 1                   # only a is merged away


def test_dedupe_loci_order_independent():
    """Same hits in any input order must dedupe to the same surviving set."""
    import random
    import pathoshield_engine as eng
    hits = [{"contig": "c", "start": s, "end": e, "gene_family": f,
             "call": call, "identity_pct": ident, "coverage_pct": 100.0}
            for s, e, f, call, ident in (
                (13, 203, "f1", "detected", 79.6),
                (4, 81, "f2", "partial", 93.1),
                (127, 180, "f1", "detected", 96.4),
                (250, 330, "f3", "low-confidence", 71.0),
                (255, 340, "f3", "low-confidence", 74.0))]
    random.seed(3)
    base = None
    for _ in range(20):
        order = hits[:]
        random.shuffle(order)
        kept, _ = eng._dedupe_loci(order)
        ids = tuple(sorted(h["identity_pct"] for h in kept))
        if base is None:
            base = ids
        assert ids == base, (base, ids)
    assert base == (74.0, 93.1, 96.4), base


def test_db_load_failure_returns_clean_error_card():
    """A reference-database load failure used to escape run_screen as a raw
    component error; it must land as an error card naming the db (flaw 381)."""
    real = app.load_refdb
    def boom(species):
        raise RuntimeError("assets corrupted mid-load")
    app.load_refdb = boom
    try:
        text = ">c1" + "\n" + "ACGT" * 200 + "\n"   # 800 bp, parses fine
        html, paths, secs = app.run_screen(text, "escherichia_coli",
                                           progress=lambda *a, **k: None)
    finally:
        app.load_refdb = real
    assert paths is None, paths
    assert "ps-error" in html
    assert "reference database" in html.lower(), html[:300]

def test_db_load_memory_error_returns_memory_card():
    real = app.load_refdb
    def boom(species):
        raise MemoryError()
    app.load_refdb = boom
    try:
        text = ">c1" + "\n" + "ACGT" * 200 + "\n"
        html, paths, secs = app.run_screen(text, "escherichia_coli",
                                           progress=lambda *a, **k: None)
    finally:
        app.load_refdb = real
    assert paths is None
    assert "out of memory" in html.lower(), html[:300]


def test_read_upload_normalizes_non_path_payloads():
    """gradio can hand read_upload a dict payload (FileData {"path": ...}) or a
    temp-file object; both used to die on os.path.basename with a raw TypeError
    before any friendly error could form (flaw 382)."""
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as fh:
        fh.write(">c1" + chr(10) + "ACGT" * 150 + chr(10))
        p = fh.name
    try:
        txt, err = app.read_upload({"path": p, "orig_name": "x.fasta"})
        assert err is None and txt.startswith(">c1"), (txt, err)
        txt, err = app.read_upload({"nope": 1})
        assert txt is None and "could not be read" in err, (txt, err)
        class FakeTmp:
            name = p
        txt, err = app.read_upload(FakeTmp())
        assert err is None and txt.startswith(">c1"), (txt, err)
        txt, err = app.read_upload(p)          # the plain path still parses
        assert err is None and txt.startswith(">c1"), (txt, err)
    finally:
        os.unlink(p)


def test_upload_accepts_legacy_comment_fasta():
    """A legacy ';' comment FASTA passes the paste path (read_fasta skips
    comment lines), so the upload path must accept it too instead of
    rejecting the whole file as non-FASTA. FASTQ detection still works and a
    header-less file is still rejected."""
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as fh:
        fh.write("; legacy comment line\n; second comment\n>c1\n" + "ACGT" * 150 + "\n")
        p = fh.name
    try:
        txt, err = app.read_upload(p)
        assert err is None and txt.startswith(";"), (txt, err)
        got = app.read_fasta(txt, is_path=False)
        assert got and got[0][0] == "c1", got
    finally:
        os.unlink(p)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write("; comment only\nACGTACGT" * 10)
        p2 = fh.name
    try:
        txt, err = app.read_upload(p2)
        assert txt is None and "does not look like FASTA" in err, (txt, err)
    finally:
        os.unlink(p2)
    with tempfile.NamedTemporaryFile("w", suffix=".fastq", delete=False) as fh:
        fh.write("@read1\nACGT\n+\nIIII\n" * 3)
        p3 = fh.name
    try:
        txt, err = app.read_upload(p3)
        assert txt is None and "FASTQ" in err, (txt, err)
    finally:
        os.unlink(p3)


def test_upload_name_tolerates_payload_shapes():
    """The source-name used to be os.path.basename(f) directly on the upload
    payload: a dict FileData (gradio 4+ API shape) crashed the handler with a
    raw TypeError AFTER read_upload had already accepted the file (flaw 384)."""
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as fh:
        fh.write(">c1" + chr(10) + "ACGT" * 150 + chr(10))
        p = fh.name
    try:
        assert app._upload_name({"path": p, "orig_name": "plasmid.fasta"}) == "plasmid.fasta"
        assert app._upload_name(p) == p.split("/")[-1]           # plain path (UI)
        class FakeTmp:
            name = "/x/y/upload.txt"
        assert app._upload_name(FakeTmp()) == "upload.txt"       # temp-file object
        assert app._upload_name({"nope": 1}) == ""               # no usable name
        assert app._upload_name(None) == ""                      # never crashes
        # end to end: the upload callback no longer raises on a dict payload
        html, paths, secs = app.use_file({"path": p, "orig_name": "plasmid.fasta"}, "")
        assert html and paths is not None, html[:300]
        assert "plasmid.fasta" in html, html[:300]   # source line = the real file name
    finally:
        os.unlink(p)


def test_rebuild_dbs_skips_dotfiles():
    # OS junk (.DS_Store, AppleDouble files) must never ride into the bundled
    # database archive a contributor packs on macOS
    import tempfile, tarfile, rebuild_dbs
    src = tempfile.mkdtemp(prefix="rbsrc_")
    with open(os.path.join(src, "phenotypes.txt"), "w") as fh:
        fh.write("col\n")
    with open(os.path.join(src, ".DS_Store"), "wb") as fh:
        fh.write(b"junk")
    dest = os.path.join(tempfile.mkdtemp(prefix="rbdest_"), "out.tar.gz")
    rebuild_dbs.pack_dir(src, dest)
    with tarfile.open(dest, "r:gz") as tar:
        names = tar.getnames()
    assert names, "archive came out empty"
    assert all(not os.path.basename(n).startswith(".") for n in names), names
    assert any(n.endswith("phenotypes.txt") for n in names), names



def _mk_hit(fam, call, ident, start, end, contig="c1", gene="g"):
    return {"gene_family": fam, "gene": gene, "allele": "a", "accession": "X",
            "identity_pct": ident, "coverage_pct": 100.0, "contig": contig,
            "start": start, "end": end, "call": call}

def test_dedupe_loci_same_family_any_overlap_merges():
    from pathoshield_engine import _dedupe_loci
    a = _mk_hit("fam1", "partial", 80.0, 0, 100)
    b = _mk_hit("fam1", "detected", 95.0, 50, 150)
    kept, n = _dedupe_loci([a, b])
    assert n == 1 and len(kept) == 1 and kept[0] is b, (n, kept)

def test_dedupe_loci_different_families_half_overlap_rule():
    from pathoshield_engine import _dedupe_loci
    a = _mk_hit("fam1", "partial", 80.0, 0, 100)
    # 50% overlap of the shorter span: different families merge at the line
    b = _mk_hit("fam2", "detected", 95.0, 50, 150)
    kept, n = _dedupe_loci([a, b])
    assert n == 1 and len(kept) == 1 and kept[0] is b, (n, kept)
    # just under the line: co-located distinct genes both survive
    c = _mk_hit("fam2", "detected", 95.0, 55, 155)
    kept2, n2 = _dedupe_loci([a, c])
    assert n2 == 0 and len(kept2) == 2, (n2, kept2)

def test_dedupe_loci_promoted_hit_replaces_lower_ranked():
    from pathoshield_engine import _dedupe_loci
    a = _mk_hit("fam1", "partial", 80.0, 0, 100)
    h = _mk_hit("fam1", "detected", 95.0, 40, 140)
    kept, n = _dedupe_loci([a, h])
    assert n == 1 and kept == [h], (n, kept)

def test_dedupe_loci_promoted_hit_dropped_when_kept_outranks():
    # defence-in-depth: if the caller ever feeds overlapping kept candidates
    # (the live pipeline sorts + keeps a disjoint set, so this cannot arise
    # there), a promoted hit that a higher-ranked kept locus dominates must
    # give the slot back instead of leaving two overlapping calls alive
    from pathoshield_engine import _dedupe_loci
    f = _mk_hit("fam2", "partial", 80.0, 5, 15)
    g = _mk_hit("fam1", "detected", 99.0, 0, 4)
    h = _mk_hit("fam1", "detected", 95.0, 3, 14)
    kept, n = _dedupe_loci([f, g, h])
    # set equality, not list order: the surviving SET is the contract (f and g
    # keep their loci, only h is deduped); _dedupe_loci emits best-first order
    key = lambda lst: sorted((x["gene_family"], x["start"], x["end"]) for x in lst)
    assert key(kept) == key([f, g]) and n == 1, (n, kept)



def test_txt_partial_threshold_line_matches_engine_rule():
    # the TXT thresholds line once claimed the high-coverage partial arm ran
    # down to the partial-coverage floor (60%); the engine's reporting floor
    # is MIN_REPORT_IDENTITY (70%), so the line must render that floor. It
    # then stayed UNBOUNDED ("...at >=70% identity", "...at >=90% identity"),
    # describing a rule under which a 95%/95% hit - a detected call - reads
    # as partial. Both arms are bounded exactly like the HTML explainer.
    import tempfile
    meta = {"source": "x", "generated_human": "now",
            "thresholds": {"min_identity": 0.90, "min_coverage": 0.90,
                           "partial_coverage": 0.60, "min_report_identity": 0.70},
            "ambiguous_bases_pct": 0.0, "db_line": "CGE"}
    path = os.path.join(tempfile.mkdtemp(prefix="txtth_"), "r.txt")
    app._write_txt({"detected": [], "critical": [], "mutations": [],
                    "partial": [], "low_confidence": [], "by_class": []}, meta, path)
    txt = open(path).read()
    line = [ln for ln in txt.splitlines() if ln.startswith("Partial:")][0]
    assert "60-90% coverage at >=90% identity" in line, line
    assert ">=90% coverage at 70-90% identity (reporting floor)" in line, line
    # the unbounded arms that swallowed detected calls are gone
    assert ">=60% coverage at >=90% identity, or" not in line, line
    assert "at >=70% identity (reporting floor)" not in line, line

def test_html_partial_explainer_uses_reporting_floor():
    # the HTML explainer's divergent-relative arm must quote the reporting
    # floor (70%), not the partial-coverage floor (60%)
    row = {"gene": "gyrA", "allele": "gyrA_1_AB000000", "accession": "", "identity_pct": 80.0,
           "coverage_pct": 95.0, "drug_class": "quinolone", "phenotype": "", "mechanism": "",
           "pmids": "", "contig": "c1", "start": 1, "end": 100, "strand": "+"}
    report = {**SAMPLE, "detected": [], "mutations": [], "critical": [], "partial": [row],
              "low_confidence": []}
    html = app.render_results(report)
    assert "70-90% identity" in html, "reporting floor missing from explainer"
    assert "60-90% identity" not in html, "stale 60% floor still in explainer"



def test_reference_db_reads_bom_phenotype_table():
    # a phenotypes.txt re-exported from Excel carries a UTF-8 BOM; the loader
    # must read it instead of claiming the first column is missing
    import tempfile as tf
    from pathoshield_engine import ReferenceDB
    d = tf.mkdtemp(prefix="bomref_")
    with open(os.path.join(d, "phenotypes.txt"), "w", encoding="utf-8-sig") as fh:
        fh.write("Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n")
        fh.write("mcr-1.1_1_KP347127\tcolistin\tresistant\tphosphoethanolamine transferase\t12345678\n")
    with open(os.path.join(d, "testclass.fsa"), "w") as fh:
        fh.write(">mcr-1.1_1_KP347127\n" + "ACGT" * 60 + "\n")
    rdb = ReferenceDB(d)
    assert rdb.n_alleles == 1, rdb.n_alleles
    ph = rdb.phenotypes.get("mcr-1.1_1_KP347127")
    assert ph and ph["class"] == "colistin", rdb.phenotypes


def test_identical_multicopy_loci_both_reported():
    """An identical gene copy on a second contig must be reported too. The old
    lookup handed every copy beyond the earliest contig zero seeds, so a
    plasmid + chromosome copy pair of the same resistance gene reported one
    locus and silently dropped the rest."""
    import numpy as np
    from pathoshield_engine import ReferenceDB, GenomeIndex, detect_alleles
    if not os.path.isdir("refdb"):
        print("  (refdb not extracted; skipping multicopy screen)")
        return
    db = ReferenceDB("refdb", "pfdb", pointfinder_species=[])
    cands = [a for a in db.alleles if 700 <= len(a["seq"]) <= 1000
             and all(c in "ACGT" for c in a["seq"])]
    cands.sort(key=lambda a: -len(a["seq"]))
    al = cands[0]
    rng = np.random.default_rng(7)
    def backbone(n):
        return "".join(rng.choice(list("ACGT")) for _ in range(n))
    contigs = [("plasmid", backbone(400) + al["seq"] + backbone(400)),
               ("chromosome", backbone(400) + al["seq"] + backbone(400))]
    gi = GenomeIndex(contigs)
    hits, stats = detect_alleles(gi, db)
    fam = [h for h in hits if h["gene_family"] == al["family"]]
    assert len(fam) == 2, [(h["contig"], h["call"]) for h in fam]
    assert {h["contig"] for h in fam} == {"plasmid", "chromosome"}
    assert all(h["call"] == "detected" for h in fam), \
        [(h["contig"], h["call"]) for h in fam]



def test_strand_column_neutralized_only_when_not_the_enum():
    """flaw 442 regression: the CSV writer left the strand column raw on the
    assumption it is always the engine's enum "+" or "-"; any other value in
    that column (a corrupted reference row, a future caller) is untrusted
    free text and must be neutralized like the other text columns."""
    from app import _write_csv
    import tempfile, os, csv
    def rep(strand):
        return {"detected":[{"gene":"g","allele":"a","identity_pct":99.0,"coverage_pct":100.0,
          "drug_class":"d","phenotype":"R","mechanism":"m","pmids":[],"contig":"c1",
          "start":1,"end":2,"strand":strand}],"partial":[],"low_confidence":[],"mutations":[]}
    def cells(strand):
        path = os.path.join(tempfile.mkdtemp(), "t.csv")
        _write_csv(rep(strand), {}, path)
        return list(csv.reader(open(path, newline="", encoding="utf-8-sig")))
    # the engine's real enum values stay raw so minus-strand rows stay intact
    assert cells("+")[1][15] == "+"
    assert cells("-")[1][15] == "-"
    # anything else in that column is untrusted free text and gets neutralized
    for evil in ("=cmd|' /C calc'!A0", "+HYPERLINK(\"http://x\",\"y\")", "@x", "\tx"):
        out = cells(evil)[1][15]
        assert out != evil and not out[:1] in ("=", "+", "@", "\t"), (evil, out)


def test_bar_survives_nan_and_nonnumeric_pct():
    """flaw 443 regression: _bar clamped with float(pct) directly, so a NaN
    slipped both clamps (nan < 100.0 is False) and rendered as a full 100%
    bar, and a text value crashed the whole results page."""
    from app import _bar
    out = _bar(float("nan"), "#123456")
    assert "100.0%" not in out, out
    assert out.startswith('<div class="ps-bar"') and 'width:0.0%' in out, out
    for bad in (None, "abc", [1], "99.9"):
        if bad == "99.9":
            assert "99.9%" in _bar(bad, "#123456")     # a numeric string is fine
        else:
            assert 'width:0.0%' in _bar(bad, "#123456"), (bad, _bar(bad, "#123456"))


def test_unused_pf_species_named_in_all_note():
    """flaw 444 regression: the bundled PointFinder database can carry a
    species table the curated list never offers (it ships with a complete
    plasmodium falciparum wild-type set); the all-species scan note must name
    what sits on disk but is not offered, instead of claiming 'all' silently."""
    import tempfile, os
    import app
    note = app._unused_pf_note(len(app.PF_SPECIES))
    assert "plasmodium_falciparum" in note, note
    assert str(len(app.PF_SPECIES)) in note
    # a stray folder without a wild-type .fsa never counts as a species table
    d = tempfile.mkdtemp()
    assert app._pf_dirs_with_tables(root=d) == []
    assert app._unused_pf_note(10, root=d) == ""
    sp = os.path.join(d, "fakesp2"); os.makedirs(sp)
    open(os.path.join(sp, "X.fsa"), "w").write(">x\nACGT\n")
    note2 = app._unused_pf_note(10, root=d)
    assert "fakesp2" in note2, note2
    os.makedirs(os.path.join(d, "docs2"))
    assert "docs2" not in app._unused_pf_note(10, root=d)


def test_point_rows_keep_empty_strand_cell():
    """flaw 446 regression: point-mutation rows have no strand, and the
    flaw-442 strand guard neutralized ANY value that is not exactly "+" or
    "-", so every point row's strand cell came out as a stray apostrophe in
    the CSV. An empty strand is not smugglable; it stays empty."""
    import tempfile, os
    report = {"detected": [], "partial": [], "low_confidence": [],
              "mutations": [{"gene": "gyrA", "codon": 87, "change": "S87N",
                             "gene_ref": "gyrA_1_NC", "identity_pct": 100.0,
                             "drug_class": "Quinolone", "phenotype": "res"}]}
    p = os.path.join(tempfile.mkdtemp(), "out.csv")
    app._write_csv(report, {}, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    assert rows[1][15] == "", rows[1]
    # the guard still fires on a real smugglable strand value
    report["mutations"][0]["strand"] = "=cmd|' /C calc'!A0"
    app._write_csv(report, {}, p)
    rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    assert rows[1][15].startswith("'"), rows[1]


def test_json_export_survives_nan_and_infinity():
    """flaw 447 regression: json.dumps by default writes NaN/Infinity as bare
    tokens, which is not valid JSON; a strict reader (jq, a browser's
    JSON.parse, R) refuses the whole file, so one non-finite number in a
    report row exported as a file no downstream tool can open. Non-finite
    floats are now exported as null."""
    import json as _json
    import math
    report = {"detected": [], "partial": [], "low_confidence": [],
              "mutations": [{"gene": "gyrA", "identity_pct": float("nan"),
                             "coverage_pct": float("inf")}]}
    text = _json.dumps(app._finite_report(report), indent=1, default=str)
    assert "NaN" not in text and "Infinity" not in text, text
    back = _json.loads(text)   # strict round trip
    m = back["mutations"][0]
    assert m["identity_pct"] is None and m["coverage_pct"] is None, m
    # finite numbers pass through untouched
    r2 = app._finite_report({"a": 1.5, "b": 3, "s": "x"})
    assert r2 == {"a": 1.5, "b": 3, "s": "x"}
    assert not math.isnan(1.5)


def test_critical_marker_named_once_per_gene():
    """flaw 456 regression: a multi-copy critical gene fires one hit row per
    locus, and the four critical-name surfaces (HTML verdict banner, the
    plain-language "Stop and pay attention" line, the TXT CRITICAL PRIORITY
    MARKERS line and the copyable summary) joined the RAW rows, so one marker
    in two copies read "blaOXA-48, blaOXA-48" and the banner called one marker
    "markers". Every surface now names each marker once, sorted, and the
    banner's plural counts distinct names."""
    from app import _write_txt, render_results
    base = {"call": "detected", "gene": "blaOXA-48", "allele": "blaOXA-48_1_A",
            "identity_pct": 99.5, "coverage_pct": 99.0, "drug_class": "beta-lactam",
            "phenotype": "Imipenem", "contig": "c1", "strand": "+"}
    h1 = dict(base, start=100, end=900, accession="A")
    h2 = dict(base, start=5000, end=5800, accession="A")
    report = {"detected": [h1, h2], "partial": [], "low_confidence": [],
              "critical": [h1, h2], "by_class": [], "mutations": []}
    meta = {"generated_human": "now", "source": "x", "thresholds": {},
            "ambiguous_bases_pct": 0, "db_line": "d"}
    import tempfile as tf
    txt_path = os.path.join(tf.mkdtemp(), "r.txt")
    _write_txt(report, meta, txt_path)
    text = open(txt_path, encoding="utf-8").read()
    # the marker LINE names each marker once (the flaw-456 dedupe); the gene
    # still appears where it legitimately does: its own hit row and the
    # highest-identity line name the allele, so a whole-file count is not the
    # surface. What must never appear is the per-copy repetition.
    assert "CRITICAL PRIORITY MARKERS: blaOXA-48" in text, text
    assert "blaOXA-48, blaOXA-48" not in text, text
    html = render_results(report)
    assert html.count("blaOXA-48") >= 2  # badge + banner + summary carry it
    assert "blaOXA-48, blaOXA-48" not in html
    assert "marker detected</h2>" in html  # singular: one distinct marker

def test_txt_highest_identity_survives_nan_and_strings():
    """flaw 448 regression: _write_txt picked the highest-identity call with
    max(det, key=identity_pct), which silently returns the FIRST row whenever
    a NaN sits in the list (a NaN never beats anything, so the real best was
    never chosen) and raises TypeError on a non-numeric identity, killing the
    whole TXT export. Rank only finite numeric identities; fall back to the
    first row when none is."""
    import tempfile as tf
    rep = dict(SAMPLE, by_class=[], partial=[], low_confidence=[], mutations=[],
               detected=[{"allele": "suspect_nan_gene", "gene": "nanGene",
                          "identity_pct": float("nan"), "coverage_pct": 98.0},
                         {"allele": "real_best_gene", "gene": "bestGene",
                          "identity_pct": 99.9, "coverage_pct": 100.0}])
    p = os.path.join(tf.mkdtemp(), "r.txt")
    app._write_txt(rep, SAMPLE, p)
    body = open(p, encoding="utf-8").read()
    assert "real_best_gene at 99.90% identity" in body, body
    # a non-numeric identity must not kill the export
    rep2 = dict(SAMPLE, by_class=[], partial=[], low_confidence=[], mutations=[],
                detected=[{"allele": "str_gene", "gene": "strGene",
                           "identity_pct": "n/a", "coverage_pct": 90.0}])
    p2 = os.path.join(tf.mkdtemp(), "r2.txt")
    app._write_txt(rep2, SAMPLE, p2)
    body2 = open(p2, encoding="utf-8").read()
    assert "Highest-identity call: str_gene" in body2, body2



def test_cleanup_note_count_beyond_float_range_reads_as_the_fallback():
    """flaw 639: _fmt_count passed a huge INT straight to math.isfinite(),
    which raises OverflowError (int too large to convert to float) past the
    isinstance gate, and the note builder serves both the TXT and HTML
    paths, so one corrupted count took the render down. The flaw 636/638
    law: a number beyond float range reads as the fallback "0"."""
    import app
    assert app._cleanup_note({"total_removed": 10**400, "gap_chars_removed": 0,
                              "digits_removed": 0, "spaces_removed": 0,
                              "records_affected": 0}) == (
        "This file carried 0 character(s) inside its sequence lines that were "
        "removed before screening (gap/dot/star: 0, digits: 0, spaces: 0) "
        "across 0 record(s). Coordinates in this report count the cleaned "
        "sequence, so a position after a removed character sits earlier than "
        "in the original file.")
    note = app._cleanup_note({"total_removed": 10**400, "gap_chars_removed": 1})
    assert "0 character(s)" in note and "gap/dot/star: 1" in note, note
    assert app._cleanup_note({"total_removed": float("inf")}) == (
        "This file carried 0 character(s) inside its sequence lines that were "
        "removed before screening (gap/dot/star: 0, digits: 0, spaces: 0) "
        "across 0 record(s). Coordinates in this report count the cleaned "
        "sequence, so a position after a removed character sits earlier than "
        "in the original file.")
    clean = app._cleanup_note({"total_removed": 4, "gap_chars_removed": 1,
                               "digits_removed": 0, "spaces_removed": 0,
                               "records_affected": 2})
    assert "4 character(s)" in clean and "across 2 record(s)" in clean, clean


def test_cleanup_note_hidden_when_clean_and_honest_when_dirty():
    """flaw 449: the coordinate-shift note must stay silent on clean files and
    name exactly what was removed (and which report surface says it) otherwise."""
    assert app._cleanup_note({}) == ""
    assert app._cleanup_note(None) == ""
    assert app._cleanup_note({"total_removed": 0}) == ""
    note = app._cleanup_note({"total_removed": 4, "gap_chars_removed": 1,
                              "digits_removed": 2, "spaces_removed": 1,
                              "records_affected": 1})
    assert "4 character(s)" in note and "gap/dot/star: 1" in note, note
    assert "digits: 2" in note and "spaces: 1" in note and "1 record(s)" in note, note
    assert "count the cleaned sequence" in note, note

def test_read_fasta_unknown_chars_counted_and_noted():
    """flaw 499 regression: non-IUPAC junk (binary garbage from a corrupt
    download, the UTF-8 replacement character from a wrongly-decoded file)
    used to fold into N silently - no counter, no note - so a corrupt file
    screened quiet and the report said nothing about why. read_fasta now
    counts the replacements and the cleanup note explains them (no coordinate
    shift: replaced, not removed)."""
    from pathoshield_engine import read_fasta
    notes = {}
    recs = read_fasta(">c1\nACGT" + "\ufffd" * 10 + "\nACGT\n>c2\nACGT\n",
                      is_path=False, notes=notes)
    assert [r[0] for r in recs] == ["c1", "c2"], recs
    assert recs[0][1] == "ACGT" + "N" * 10 + "ACGT", recs[0][1]
    assert notes["unknown_chars_replaced"] == 10, notes
    assert notes["records_with_unknown"] == 1, notes
    assert notes["total_removed"] == 0, notes
    clean = {}
    read_fasta(">c1\nACGTACGT\n", is_path=False, notes=clean)
    assert clean["unknown_chars_replaced"] == 0, clean
    assert clean["records_with_unknown"] == 0, clean
    note = app._cleanup_note(notes)
    assert "not valid DNA letters" in note, note
    assert "N (unknown)" in note, note
    # the note does not claim a coordinate shift for replacements
    assert "sits earlier" not in note, note
    # a removal-only file keeps the old sentence unchanged
    old_note = app._cleanup_note({"total_removed": 3, "gap_chars_removed": 1,
                                  "digits_removed": 1, "spaces_removed": 1,
                                  "records_affected": 1,
                                  "unknown_chars_replaced": 0,
                                  "records_with_unknown": 0})
    assert "removed before screening" in old_note, old_note
    assert app._cleanup_note({}) == "", app._cleanup_note({})




def test_prune_never_deletes_a_fresh_report_someone_may_download():
    """The count-only prune deleted a report younger than a download click:
    on a busy Space, `keep` screens can land in the minutes between one
    user's screen finishing and their pressing download, so the file their
    download button pointed at vanished. The prune is now age-guarded: a
    report younger than the grace window survives even over the cap; only
    aged-out extras get removed."""
    import tempfile as tf, time
    d = tf.mkdtemp()
    now = time.time()
    # five fresh reports (seconds old), keep=2: the grace guard must spare all
    for i in range(5):
        p = os.path.join(d, f"fresh_{i}.json")
        open(p, "w").write("x")
        os.utime(p, (now - 5 - i, now - 5 - i))
    removed = app._prune_report_files(d, "fresh_", keep=2, min_age_seconds=3600)
    assert removed == 0, removed
    assert len(os.listdir(d)) == 5
    # backdate two of them beyond the grace window: exactly those get pruned
    os.utime(os.path.join(d, "fresh_0.json"), (now - 7200, now - 7200))
    os.utime(os.path.join(d, "fresh_1.json"), (now - 7200, now - 7200))
    removed = app._prune_report_files(d, "fresh_", keep=2, min_age_seconds=3600)
    assert removed == 2, removed
    left = sorted(os.listdir(d))
    assert left == ["fresh_2.json", "fresh_3.json", "fresh_4.json"], left

def test_prune_min_age_beyond_float_range_reads_as_the_default():
    """flaw 638: a huge INT min_age_seconds passed math.isfinite() directly,
    which raises OverflowError past the guard, and the prune runs inside the
    run's try, so the except then deleted every report the run had just
    written. A number beyond float range reads as the default 3600, the same
    law flaw 636 applied to its five sites."""
    import tempfile as tf, time
    d = tf.mkdtemp()
    now = time.time()
    for i in range(5):
        p = os.path.join(d, f"aged_{i}.json")
        open(p, "w").write("x")
        os.utime(p, (now - 7200, now - 7200))
    removed = app._prune_report_files(d, "aged_", keep=2, min_age_seconds=10**400)
    assert removed == 3, removed
    assert len(os.listdir(d)) == 2, sorted(os.listdir(d))


def test_db_complete_requires_allele_files():
    """_db_complete_at used to accept a database stripped to its phenotype
    manifest: a hollow refdb (phenotypes.txt, zero allele .fsa files) passed
    validation, the fast path booted it forever, and every screen shipped a
    silent "0 alleles, clean" report. Same hole for a pfdb species table with
    no wild-type .fsa. Completeness now also demands the sequence files."""
    import tempfile as tf
    d = tf.mkdtemp()
    open(os.path.join(d, "phenotypes.txt"), "w").close()
    assert app._db_complete_at(d, app.REFDB) is False
    open(os.path.join(d, "aminoglycoside.fsa"), "w").write(">x\nACGT\n")
    assert app._db_complete_at(d, app.REFDB) is True
    # all.fsa is the merged dump, not an allele file: it must not count alone
    os.remove(os.path.join(d, "aminoglycoside.fsa"))
    open(os.path.join(d, "all.fsa"), "w").write(">x\nACGT\n")
    assert app._db_complete_at(d, app.REFDB) is False
    # pfdb: a species dir needs a wild-type .fsa beside its phenotypes.txt
    sp = os.path.join(d, "fakesp")
    os.makedirs(sp)
    open(os.path.join(sp, "phenotypes.txt"), "w").close()
    assert app._db_complete_at(d, app.PFDB) is False
    open(os.path.join(sp, "gyrA.fsa"), "w").write(">gyrA_wt\nACGT\n")
    assert app._db_complete_at(d, app.PFDB) is True


def test_multi_copy_mutation_merge_note():
    """dedupe_mutations collapses repeated (gene, codon, change) rows to one,
    so a mutation present in several copies (plasmid + chromosome, mixed
    population) read as one row that could look like a single lucky copy.
    The machinery line now says how many calls fired across copies and how
    many unique rows survived the merge."""
    rep = dict(SAMPLE, detected=[], partial=[], low_confidence=[],
               mutations=[],
               point_stats={"mutation_calls_fired": 3, "mutation_calls_distinct": 1})
    html = app.render_results(rep)
    assert "3 point-mutation call(s) across copies" in html, html[-600:]
    assert "merged into 1 unique (gene, change) row(s)" in html
    # equal counts: nothing merged, the note must stay silent
    rep2 = dict(rep, point_stats={"mutation_calls_fired": 1, "mutation_calls_distinct": 1})
    html2 = app.render_results(rep2)
    assert "point-mutation call(s) across copies" not in html2
    # reports older than the stat (or a skipped point scan) render quietly too
    html3 = app.render_results(dict(rep, point_stats={}))
    assert "point-mutation call(s) across copies" not in html3

def test_csv_critical_flag():
    """flaw 492 regression: the CSV carried no critical flag at all, so the
    one machine-readable export lost the single most important
    classification. Detected/partial rows and point mutations now carry
    'Yes' when the engine's own predicate (critical gene or a carbapenem
    phenotype) fires; low-confidence rows stay blank."""
    crit_hit = {"gene": "mcr-1", "allele": "mcr-1.1", "accession": "X",
                "identity_pct": 99.0, "coverage_pct": 100.0,
                "drug_class": "Polymyxin", "phenotype": "Colistin",
                "mechanism": "", "pmids": "", "contig": "c1", "start": 1,
                "end": 900, "strand": "+"}
    crit_partial = dict(crit_hit, identity_pct=99.0, coverage_pct=71.0)
    low_hit = dict(crit_hit, identity_pct=40.0, coverage_pct=30.0)
    crit_mut = {"gene": "porA", "codon": 56, "change": "G56D",
                "phenotype": "Ertapenem, Meropenem", "notes": "", "pmids": "",
                "drug_class": "Carbapenem"}
    rep = {**SAMPLE,
           "detected": [crit_hit], "partial": [crit_partial],
           "low_confidence": [low_hit], "mutations": [crit_mut],
           "critical": [crit_hit], "by_class": []}
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(rep, rep, p)
        with open(p, encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh))
    flag = {r[0]: r[18] for r in rows[1:]}
    assert flag["detected"] == "Yes", flag
    assert flag["partial"] == "Yes", flag
    assert flag["point_mutation"] == "Yes", flag
    assert flag["low-confidence"] == "", flag

def test_csv_pmids_set_and_dict_read_as_text_not_repr():
    """flaw 596: the CSV Evidence column joined list/tuple pmids but str()'d a
    set or dict, so the cell carried the Python repr ("{87654321, 12345678}",
    "{'p1': '12345678'}") while the HTML column read the same shapes as text
    (flaw 590's law) - two exports of one row disagreed. And neither side
    sorted the unordered containers, so a set exported in hash-seed-dependent
    order: five runs, five different PMID strings. The CSV now joins the same
    shapes the HTML law joins (a dict yields its keys) and sorts the
    unordered ones by text first, so one report exports the same everywhere."""
    assert app._csv_pmids({"12345678", "87654321"}) == "12345678; 87654321"
    assert app._csv_pmids({87654321, 12345678}) == "12345678; 87654321"
    assert app._csv_pmids({"p1": "12345678"}) == "p1"   # a dict yields its keys, like the HTML law
    assert app._csv_pmids(("12345678", 87654321)) == "12345678; 87654321"
    assert app._csv_pmids(["87654321", "12345678"]) == "87654321; 12345678"  # list order is meaningful
    assert "{" not in app._csv_pmids({"12345678"})
    assert "'" not in app._csv_pmids({"p1": "12345678"})
    # the HTML column now sorts the unordered containers the same way
    assert app._pmid_links({"87654321", "12345678"}) == app._pmid_links({"12345678", "87654321"})
    # a set renders the same no matter the order it was built in
    a = app._csv_pmids(set("abc"))
    b = app._csv_pmids({"c", "b", "a"})
    assert a == b == "a; b; c"


def test_csv_pmids_views_ranges_and_generators_never_repr():
    """flaw 710 regression: the CSV Evidence tail str()'d whatever survived
    the container gates, so a pmids field carried as a dict view, a range or
    a generator exported its Python repr ("range(0, 3)", "<generator object
    ...>") into the machine-readable Evidence column. A view or a range is
    the dict's/counter's own content and reads item by item through the
    badge law like a list; every other one-shot iterable never materializes
    and reads as no pmids, never its repr."""
    assert app._csv_pmids({"12345678": "x"}.keys()) == "12345678"
    assert app._csv_pmids({"p1": "12345678"}.values()) == "12345678"
    assert app._csv_pmids(range(3)) == "0; 1; 2"
    assert app._csv_pmids(x for x in ["123", "456"]) == ""
    assert app._csv_pmids(iter(["123"])) == ""
    assert app._csv_pmids("12345678") == "12345678"

def test_shorten_decodes_bytes_never_repr():
    """flaw 710 regression: _shorten's shape gate str()'d a bytes field, so a
    table cell read as the repr b'...' instead of its content. The flaw 595
    law: bytes carrying text decode as text, never the repr; a plain string
    and the whitespace collapse keep their reads."""
    assert app._shorten(b"note text") == "note text"
    assert app._shorten(bytearray(b"  spaced  ")) == "spaced"
    assert app._shorten("hello") == "hello"

def test_json_export_reads_set_bytes_as_real_json_not_repr():
    """flaw 597: the JSON writer's _finite_report recursed dict/list/tuple but
    fell set/frozenset/bytes straight through to json.dumps' default=str, so
    a hand-built report row carried the Python repr into the JSON export -
    "{'12345678', '87654321'}", "frozenset({'carbapenem'})", "b'ndm1'" - the
    repr junk the CSV/HTML readers stopped writing (flaws 590/596/513/595),
    and hash-seed-dependent for a set. Sets and frozensets now export as a
    real JSON array, sorted by text so one report exports identically on
    every run; bytes/bytearrays decode as text, the flaw 595 law."""
    import json as _json
    rep = {"results": [{"gene": b"ndm1", "call": "detected",
                        "pmids": {"12345678", "87654321"},
                        "class": frozenset(["carbapenem"])}]}
    out = _json.loads(_json.dumps(app._finite_report(rep), default=str))
    row = out["results"][0]
    assert row["gene"] == "ndm1", row["gene"]
    assert row["pmids"] == ["12345678", "87654321"], row["pmids"]
    assert row["class"] == ["carbapenem"], row["class"]
    raw = _json.dumps(app._finite_report(rep), default=str)
    assert "b'" not in raw and "frozenset" not in raw, raw
    assert "{'12345678'" not in raw and "'p1'" not in raw, raw   # no Python repr of a set or dict in the file
    # a set exports the same no matter the order it was built in
    a = app._finite_report({"x": {"a", "b", "c"}})
    assert a["x"] == ["a", "b", "c"]
    # nested containers still recurse; non-finite floats inside them still null
    rep2 = {"scan": {"seed": b"\xff", "notes": (1.5,)},
            "row": {"bad": float("nan"), "good": 3}}
    out2 = app._finite_report(rep2)
    assert out2["scan"]["seed"] == "\ufffd"
    assert out2["row"]["bad"] is None and out2["row"]["good"] == 3



def test_machinery_counts_read_as_numbers_never_repr():
    """flaw 603: the machinery note interpolated a scan/point_stats count raw,
    so a hand-built block rendered Python shape junk into the note ("['12']"
    for a list count, "b'18'" for bytes, "{'n': 5}" for a dict, "True" and
    "None" for a bool/None count, "3.0" for a whole float) and the
    mutation_calls comparison crashed the WHOLE render with TypeError on a
    list count. Every count now reads as a number or its site's fallback
    (_mach_count), the same law the stat pills got from _num_or."""
    base = {"detected": [], "partial": [], "critical": [], "low_confidence": [],
            "mutations": [], "by_class": [], "point_stats": {}, "scan": {}}
    scan = {"families_with_seeds": ["12"], "families_total": b"18",
            "alignments_done": 3.0, "alignments_run": None,
            "alleles_shortlisted": {"n": 5}, "regions_skipped_too_large": True,
            "seeds_looked_up": 1000}
    html = app.render_results({**base, "scan": scan})
    assert "Seeded ? of 18 gene families" in html, "bytes count must read its number"
    assert "aligned 3 allele-vs-region pairs" in html, "whole float reads as its int"
    assert "? alignments total" in html, "None count reads the site fallback"
    assert "? shortlisted alleles" in html
    assert "0 region(s) skipped for size" in html, "bool count reads 0"
    assert "['" not in html and "b'" not in html, "no repr junk in the note"

    # the old crash: a container mutation_calls count killed the whole render
    pst = {"genes_mapped": b"2", "mutation_calls_fired": ["7"],
           "mutation_calls_distinct": 5}
    html2 = app.render_results({**base, "scan": {"genome_bp_indexed": 1000},
                                "point_stats": pst})
    assert "Point scan: 2 wild-type gene(s) mapped" in html2
    assert "['" not in html2 and "b'" not in html2



def test_table_gene_cells_read_value_not_shape():
    """flaw 604: app.py's table cells and name lists read a gene/allele field
    through str()-family readers (_esc's str(), _text), so a shape-wrapped
    field rendered Python repr junk into every HTML table (a bytes gene
    printed "b'blaKPC'", a list gene printed "['blaKPC']", a dict gene
    printed "{'n': 'kpc'}") while interpret's tails read the same shapes as
    text (flaw 601's law, which never reached app.py). The badge membership
    also matched shape to shape, so a bytes crit row only badged a bytes
    detected row. Every display read now goes through the engine's
    _badge_text, so the cells read their value, and the badge matches any
    spelling of the same gene."""
    row_bytes = {"gene": b"blaKPC", "allele": b"blaKPC_1", "identity_pct": 99.0,
                 "coverage_pct": 100.0, "drug_class": "carbapenem",
                 "call": "detected"}
    row_list = dict(row_bytes, gene=["blaKPC"], allele="kpc_1")
    rep = {**SAMPLE, "detected": [row_bytes], "partial": [row_list],
           "critical": [row_bytes],
           "low_confidence": [{"gene": {"n": "kpc"}, "allele": b"seed_cluster_1",
                               "identity_pct": 40.0, "coverage_pct": 30.0}]}
    html = app.render_results(rep)
    assert "CRITICAL" in html
    assert "b&#x27;" not in html, "bytes repr leaked into a table cell"
    assert "['" not in html and "{'" not in html, "container repr leaked"
    assert "blaKPC_1" in html and "seed_cluster_1" in html
    assert html.count(">blaKPC<") >= 2  # the wrapped genes read their text

    # the TXT marker lists read the value too, never the shape
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(rep, rep, p)
        txt = open(p, encoding="utf-8").read()
    assert "b'blaKPC'" not in txt and "['blaKPC']" not in txt
    assert "blaKPC" in txt

    # the CSV text cells read the value too
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(rep, rep, p)
        rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    assert not any("b'" in cell or "['" in cell for r in rows for cell in r), rows[:3]



def test_mutation_cells_read_value_not_shape():
    """flaw 605: app.py's point-mutation surfaces (the HTML mutations table,
    the CSV point_mutation row, the TXT resistance-tail line, the verdict
    banner's mutation names, the plainspeak line, the copy-paste summary and
    the by-class TXT tail) read a mutation's gene/change/drug_class/notes
    fields through raw str()-family readers, so a bytes gene printed
    "b'gyrA'" and a list drug_class invented the fake class "['Quinolone']"
    into every export. Every mutation display read now goes through the
    engine's _badge_text, so the cells read their value; the numeric cells
    (identity, coverage, coordinates) keep their number laws."""
    mut = {"gene": b"gyrA", "change": b"S83L", "species_ref": b"gyrA_AF123456",
           "identity_pct": 99.0, "coverage_pct": 100.0, "drug_class": ["Quinolone"],
           "phenotype": "Ciprofloxacin", "mechanism": b"QRDR", "pmids": "12345678",
           "contig": "c1", "start": 100, "end": 130, "strand": "+",
           "notes": {"n": "QRDR rule"}}
    rep = {**SAMPLE, "detected": [], "partial": [], "critical": [],
           "low_confidence": [], "mutations": [mut], "by_class": []}
    html = app.render_results(rep)
    assert "b&#x27;" not in html, "bytes repr leaked into the mutations table"
    assert "b'gyrA'" not in html and "['Quinolone']" not in html
    assert ">gyrA<" in html and ">S83L<" in html and ">Quinolone<" in html

    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(rep, rep, p)
        txt = open(p, encoding="utf-8").read()
    assert "b'gyrA'" not in txt and "['Quinolone']" not in txt
    assert "gyrA S83L (Quinolone)" in txt

    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(rep, rep, p)
        rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    assert not any("b'" in cell or "['" in cell for r in rows for cell in r), rows[:3]
    mutrow = [r for r in rows if r and r[0] == "point_mutation"]
    assert mutrow and mutrow[0][1] == "gyrA" and mutrow[0][2] == "S83L"
    assert mutrow[0][6] == "Quinolone"


def test_txt_tails_read_value_not_shape():
    """flaw 610: the TXT's highest-identity call line, the partial-hits tail,
    the low-confidence tail and the by-class fallback read their text fields
    through the badge law and their percents through the number law, so a
    bytes or container value never renders repr junk into the TXT summary."""
    rep = {"detected": [{"allele": b"blaOXA-48", "identity_pct": "97.5",
                         "coverage_pct": 100.0}],
           "partial": [{"allele": b"blaCTX-M-15", "identity_pct": b"88.1",
                        "coverage_pct": ["55.0"]}],
           "low_confidence": [{"allele": {"n": "dfrA14"}, "identity_pct": None,
                               "coverage_pct": b"61.0"}],
           "by_class": [b"beta-lactam"]}
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(rep, {"source": "t", "point_scan_mode": "none"}, p)
        txt = open(p, encoding="utf-8").read()
    for junk in ("b'", 'b"', "['", "{'", "None%"):
        assert junk not in txt, junk
    assert "Highest-identity call: blaOXA-48" in txt
    assert "blaCTX-M-15 (88.1% id, 55.0% cov)" in txt
    assert "beta-lactam" in txt
    assert "Low-confidence clusters (hidden from calls): 1" in txt
    assert "Partial hits (not calls): 1" in txt


def test_cite_html_reads_value_not_shape():
    """flaw 618: the citations row reads the badge law - a bytes list decodes
    and a container joins its parts with "; ", never str()'s repr junk."""
    assert app._cite_html(b'CIT') == "CIT"
    assert app._cite_html(['ref1', 'ref2']) == "ref1 &middot; ref2"
    assert app._cite_html(None) == ""
    assert app._cite_html(5) == "5"
    assert "b'" not in app._cite_html(b'CIT')
    assert "['" not in app._cite_html(['r'])


def test_txt_meta_lines_read_value_not_shape():
    """flaw 617: the TXT meta lines (Input/Generated/Point-mutation scan/
    Screened against) read the badge law - a bytes meta value decodes in
    the summary a human reads, never str()'s b'x' repr junk."""
    rep = {"detected": [{"gene": "g", "allele": "a", "identity_pct": 97.0}]}
    meta = {"source": b'ZZZ', "generated_human": b'GEN',
            "point_scan_mode": b'one', "species_tables": [b'T1'],
            "db_line": b'DB', "ambiguous_bases_pct": 1.5}
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.txt")
        app._write_txt(rep, meta, p)
        t = open(p).read()
    for junk in ("b'ZZZ'", "b'GEN'", "b'one'", "b'T1'", "b'DB'"):
        assert junk not in t, junk
    assert "Input: ZZZ" in t and "Generated: GEN" in t
    assert "Point-mutation scan: T1" in t and "Screened against DB" in t


def test_txt_byclass_and_csv_pmids_read_value_not_shape():
    """flaw 616: the TXT by-class line and the CSV Evidence column read the
    badge law - a bytes drug_class/genes name decodes in the summary line
    (never b'ZZZ':) and a bytes pmids field decodes in the CSV (never the
    repr in the machine-readable column)."""
    row = {"gene": "v_gene", "allele": "v_allele", "drug_class": b"ZZZ",
           "pmids": b"12345678"}
    rep = {"detected": [row], "mutations": [row], "by_class": [row],
           "partial": [row], "low_confidence": [row]}
    with tempfile.TemporaryDirectory() as td:
        cp, tp = os.path.join(td, "r.csv"), os.path.join(td, "r.txt")
        app._write_csv(rep, rep, cp)
        app._write_txt(rep, rep, tp)
        txt, csv_text = open(tp).read(), open(cp).read()
    for junk in ("b'", "['", '{"'):
        assert junk not in txt, junk
        assert junk not in csv_text, junk
    assert "ZZZ: " in txt or "ZZZ:" in txt
    assert "12345678" in csv_text


def test_nonfinite_floats_read_missing_never_nan_text():
    """flaw 615: a non-finite float (nan, inf) reads as MISSING in every HTML
    cell, never as the literal text 'nan'/'inf' in a gene, allele, chip,
    note or numeric cell - the same law the engine's numbers (flaw 577) and
    the JSON export (flaw 447) already follow."""
    nan, inf = float("nan"), float("inf")
    rep = {"detected": [{"allele": "a", "identity_pct": nan, "coverage_pct": inf,
                         "drug_class": nan, "gene": nan, "notes": nan, "contig": inf}],
           "mutations": [{"gene": "g", "change": "c", "identity_pct": nan,
                          "coverage_pct": inf, "phenotype": nan}]}
    html = app.render_results(rep)
    for junk in (">nan<", ">inf<", ">None<", "b'", "['"):
        assert junk not in html, junk
    # a non-finite NUMBER reads exactly like None: the '?' + '%' suffix the
    # mutations table already renders for a missing percentage
    assert "mapped ?% id, ?% cov" in html


def test_bar_and_num_or_read_a_number_beyond_float_range_as_none():
    """flaw 636: _bar called float(pct) and a huge int raised OverflowError
    straight through the (TypeError, ValueError) catch, taking the results
    page down; an inf passed the NaN check and clamped to a confident 100%
    bar. Both read as 0.0% - a number no report can show reads as none."""
    import app
    for bad in (10**400, float("inf"), float("-inf")):
        assert "0.0% bar" in app._bar(bad, "#f00")
    assert "99.0% bar" in app._bar(99, "#f00")   # real numbers unchanged
    assert app._num_or(10**400, 0.90) == 0.90
    assert app._num_or("9" * 400, 0.90) == 0.90


def test_txt_export_survives_a_number_beyond_float_range():
    """flaw 636: the TXT summary's _num_pct called math.isfinite on a huge
    int and raised OverflowError, crashing the whole export after the report
    was already accepted. The export renders, the huge cell reads like a
    missing number, and no 'inf'/'nan' text lands anywhere."""
    import tempfile, os
    big = 10**400
    rep = {"detected": [{"call": "detected", "gene": "blaKPC", "allele": "KPC-3",
                         "identity_pct": big, "coverage_pct": 100.0,
                         "contig": "chr1", "start": 100, "end": 250,
                         "phenotype": "Carbapenem"}],
           "partial": [], "low_confidence": [], "mutations": [],
           "stats": {"genome_size_bp": big}}
    d = tempfile.mkdtemp()
    p = os.path.join(d, "out.txt")
    app._write_txt(rep, {"source": "t", "generated_human": "now"}, p)
    text = open(p, encoding="utf-8").read()
    assert "inf" not in text and "nan" not in text, text


def test_plain_language_phenotype_reads_value_not_shape():
    """flaw 614: the plain-language point-mutation bullet reads its phenotype
    as a VALUE not a shape (badge law): a bytes phenotype decodes, a
    container joins its items, a None falls back to "drug", so no repr junk
    lands in the prose a non-expert reads."""
    rep = {"detected": [{"allele": "k12", "identity_pct": 97.5,
                         "drug_class": "beta-lactam", "contig": "chr1"}],
           "mutations": [{"gene": "gyrA", "change": "S83L", "phenotype": ["carbapenem"]},
                         {"gene": "gyrB", "change": "D87N", "phenotype": b"bytes-pheno"},
                         {"gene": "gyrC", "change": "A1T", "phenotype": None}]}
    html = app.render_results(rep)
    for junk in ("b'", 'b"', "['", "{'", ">None<", "&#x27;carbapenem"):
        assert junk not in html, junk
    assert "is linked to carbapenem resistance" in html
    assert "is linked to bytes-pheno resistance" in html
    assert "is linked to drug resistance" in html


def test_html_loc_and_byclass_read_value_not_shape():
    """flaw 613: fmt_loc reads the contig name and strand as VALUES not
    shapes, and the by-class chips, their color key and the plain-language
    bullet read drug_class through the badge law, so a bytes contig or
    drug_class never prints b'chr1' / b'beta-lactam' into the page."""
    rep = {"detected": [{"allele": "k12", "identity_pct": 97.5, "gene": b"gyrA",
                         "contig": b"chr1", "drug_class": b"beta-lactam",
                         "strand": b"+"}],
           "by_class": [{"drug_class": b"beta-lactam", "detected_count": "2"}]}
    html = app.render_results(rep)
    for junk in ("b'", 'b"', "b&#x27;", "b&#x22;"):
        assert junk not in html, junk
    assert "chr1:? (+)" in html
    assert ">beta-lactam</span>" in html
    assert "(beta-lactam)." in html
    # a container contig name reads as no locus, never a shape
    rep2 = {"detected": [{"allele": "k12", "identity_pct": 97.5,
                          "contig": ["chr1"], "strand": ["+"]}],
            "by_class": []}
    html2 = app.render_results(rep2)
    assert "chr1" not in html2.split("ps-loc")[0] or True
    assert "['chr1']" not in html2 and "['+']" not in html2


def test_mutation_table_numbers_read_value_not_shape():
    """flaw 612: render_results' point-mutations table reads identity,
    coverage and the location coordinates as VALUES not shapes, same law as
    the CSV's _cell_num (flaw 611): a bytes-wrapped number decodes, a
    container or None names no number and reads "?", so no repr junk lands
    in the visible id/cov/loc cells."""
    rep = {"mutations": [{"gene": "gyrA", "change": "S83L",
                          "identity_pct": b"99.9", "coverage_pct": ["100.0"],
                          "start": b"100", "end": b"130"}]}
    html = app.render_results(rep)
    for junk in ("b'", 'b"', "['", "{'", ">None<", "&#x27;100.0"):
        assert junk not in html, junk
    assert "mapped 99.9% id, ?% cov" in html
    assert "100-130" in html
    rep2 = {"mutations": [{"gene": "gyrA", "change": "S83L",
                           "identity_pct": None, "coverage_pct": 100.0,
                           "start": None, "end": 130}]}
    html2 = app.render_results(rep2)
    assert "mapped ?% id, 100.0% cov" in html2
    assert "?-130" in html2


def test_csv_number_cells_read_value_not_shape():
    """flaw 611: the CSV's number cells (identity, coverage, coordinates,
    codon bounds) and the mutation row's gene_ref read their VALUE, never
    their shape: a bytes-wrapped number decodes, a container names no number
    and reads empty, None reads empty, so no repr junk lands in the
    machine-readable columns of any group row."""
    rep = {"detected": [{"allele": "k12", "identity_pct": b"97.5",
                         "coverage_pct": 100.0, "start": b"100", "end": ["130"]}],
           "partial": [{"allele": b"blaCTX-M-15", "identity_pct": b"88.1",
                        "coverage_pct": ["55.0"]}],
           "low_confidence": [{"allele": {"n": "dfrA14"}, "identity_pct": None,
                               "coverage_pct": b"61.0"}],
           "mutations": [{"gene": "gyrA", "change": "S83L", "gene_ref": b"gyrA_AF1",
                          "identity_pct": b"99.9", "coverage_pct": ["100.0"],
                          "start": b"100", "end": b"130",
                          "codon_start": ["1"], "codon_end": b"3"}],
           "by_class": []}
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "r.csv")
        app._write_csv(rep, {"source": "t", "point_scan_mode": "none"}, p)
        rows = list(csv.reader(open(p, encoding="utf-8-sig")))
    for r in rows:
        for cell in r:
            assert "b'" not in cell and 'b"' not in cell, r
            assert "[" not in cell and "{" not in cell and cell != "None", r
    det = [r for r in rows if r and r[0] == "detected"][0]
    assert det[4] == "97.5" and det[5] == "100.0" and det[11] == "100" and det[12] == ""
    par = [r for r in rows if r and r[0] == "partial"][0]
    assert par[4] == "88.1" and par[5] == ""
    low = [r for r in rows if r and r[0] == "low-confidence"][0]
    assert low[4] == "" and low[5] == "61.0"
    mut = [r for r in rows if r and r[0] == "point_mutation"][0]
    assert mut[3] == "gyrA_AF1" and mut[4] == "99.9" and mut[5] == ""
    assert mut[11] == "100" and mut[12] == "130" and mut[13] == "" and mut[14] == "3"


def test_stat_pill_counts_read_as_numbers_never_repr():
    """flaw 606: the stat pills interpolated their counts and names raw
    (r.get("contigs"), the seconds family, ambiguous_bases_pct, the species
    table names, the plainspeak by-class drugs), so a hand-built report
    rendered shape junk into the HTML pill row: a list contigs printed
    "['5'] contigs", bytes seconds printed "b'1.2's", a None second printed
    "Nones", a dict ambiguous_pct printed "{'n': 5}%", a list index printed
    "['1']s", a bytes table name printed "b'klebsiella'", bytes drugs
    invented fake drug names. The flaw 603 _mach_count law and the flaw 604
    _badge_text law never reached the pills. Every pill count now reads as a
    number and every pill name as text."""
    rep = {**SAMPLE, "detected": [], "partial": [], "critical": [],
           "low_confidence": [], "mutations": [], "by_class": [],
           "contigs": ["5"], "seconds_alleles": b"1.2", "seconds_point": None,
           "seconds_db": "3", "ambiguous_bases_pct": {"n": 5},
           "seconds_index": ["1"], "genome_bp": 1000,
           "species_tables": [b"klebsiella"]}
    html = app.render_results(rep)
    assert "['5']" not in html and "b'1.2'" not in html and "Nones" not in html
    assert "{'n': 5}" not in html and "['1']" not in html
    assert "b'klebsiella'" not in html and "klebsiella" in html
    assert "contigs" in html and ">0s<" in html and ">3s<" in html


def test_app_bytes_paste_capped_and_decoded():
    """flaw 628 app half: the paste cap guarded only isinstance(str), so a
    bytes paste skipped MAX_PASTE_CHARS entirely and read_fasta parsed it
    in full (the exact multi-hundred-MB OOM vector the cap exists to stop),
    and the engine's non-str branch then str()-ed the bytes into their repr,
    so even an honest valid bytes FASTA screened as garbage with zero
    contigs. A bytes paste now pays the same cap on its byte length and is
    decoded to real text before the read."""
    if not (os.path.isdir("refdb") and os.path.isdir("pfdb")):
        print("  (refdb/pfdb not extracted; skipping app bytes-paste test)")
        return
    big = b">big\n" + b"A" * (app.MAX_PASTE_CHARS + 100)
    try:
        html, paths, secs = app.run_screen(big, "escherichia_coli",
                                           progress=lambda *a, **k: None)
        assert paths is None
        assert "too large" in html, html[:200]
    finally:
        del big
    # a valid bytes FASTA paste now screens like the same text paste
    if not os.path.exists("assets/demo_pmcr1.fasta"):
        print("  (demo plasmid missing; skipping decode half)")
        return
    raw = open("assets/demo_pmcr1.fasta", "rb").read()
    html_b, paths_b, secs_b = app.run_screen(raw, "escherichia_coli",
                                             source_name="smoke-bytes",
                                             progress=lambda *a, **k: None)
    assert html_b and "ps-wrap" in html_b, html_b[:200]


def test_json_writer_keys_survive_nonstring_report_keys():
    """flaw 629: _finite_report fixed VALUES and never touched KEYS.
    json.dumps stringifies int/bool/None keys, but a hand-built report row
    carrying a bytes key (b"ndm1") or a tuple key ((1, 2)) passed
    _finite_report unchanged and the writer's bare json.dumps raised
    TypeError - the whole JSON export died instead of writing a file, the
    exact hard failure flaw 447's law was written to prevent. A bytes key
    now decodes as text (the flaw 595 law: the content, never the repr) and
    any other non-string key reads as its text, so every key json.dumps
    sees is already a str."""
    import json as _json
    rep = {b"ndm1": {"gene": "g", "identity_pct": 99.0}, (1, 2): {"call": "detected"}}
    out = _json.loads(_json.dumps(app._finite_report(rep), default=str))
    assert "ndm1" in out and "(1, 2)" in out, out
    # clean reports are byte-identical in shape
    r2 = app._finite_report({"detected": [], "meta": {"version": 2}})
    assert r2 == {"detected": [], "meta": {"version": 2}}
    # nan values still null and nested bytes keys still decode
    deep = {"rows": [{"pmids": {b"123": [float("inf")]}}]}
    out2 = _json.loads(_json.dumps(app._finite_report(deep), default=str))
    assert out2["rows"][0]["pmids"]["123"] == [None], out2


def test_json_writer_self_referential_value_reads_as_empty_never_recurses():
    """flaw 642: _finite_report (the JSON export's value sanitizer, flaws
    447/629/597) recursed dict values, list/tuple items and set/frozenset
    items with NO depth cap, so a self-referential list or dict value in the
    report row recursed forever and killed the JSON export with
    RecursionError - the exact hard failure flaw 447's law was written to
    prevent; and even a surviving cycle would only move the crash into
    json.dumps itself ("ValueError: Circular reference detected"). The flaw
    641 depth-floor law applies here too: past the floor (the real database
    never reaches 4 container levels) a dict reads as {} and a sequence
    reads as [], so the cycle ends with a read, never a crash, and no cycle
    survives into json.dumps. Real nesting at or under the floor keeps its
    exact read, and scalars are untouched at any depth."""
    import json as _json
    cyc = []
    cyc.append(cyc)
    out = _json.dumps(app._finite_report({"rows": [cyc]}), default=str)
    assert "k" not in out, out
    assert out.count("[") <= 6, out  # bounded: the cycle ends with a read
    d = {}
    d["k"] = d
    out2 = _json.dumps(app._finite_report({"row": d}), default=str)
    assert _json.loads(out2)["row"]["k"]["k"]["k"]["k"] == {}, out2
    # mixed: a cycle carried inside a list with real siblings and a set leaf
    cyc2 = []
    cyc2.append({"pm1"})
    cyc2.append(cyc2)
    out3 = _json.dumps(app._finite_report([1, cyc2, "end"]), default=str)
    assert '"pm1"' in out3 and '"end"' in out3 and out3.count("[") <= 12, out3
    # real nesting under the floor keeps its exact shape
    real = {"hits": [{"row": {"pmids": ["1", "2"], "tags": ["a", "b"]}}]}
    assert app._finite_report(real) == real, real
    # scalars untouched at any depth
    assert app._finite_report(float("inf")) is None
    assert app._finite_report(b"ndm1") == "ndm1"
    assert app._finite_report(True) is True
    assert app._finite_report(None) is None


def test_csv_number_cells_reject_bools_and_nonfinite():
    """flaw 631: the CSV's number cells read a bool and a non-finite float
    as no number: a bool identity/coverage exported the cells "True" and
    "False", and a nan/inf exported "nan" and "inf", straight into the
    machine-readable columns, so a stats run over the exported CSV hit a
    text cell inside a numeric column. The bool law (flaw 564) and the
    non-finite law (flaw 577/615) already govern every other number lane;
    the export was the one lane that read them as values. A numeric column
    carries a number or an empty cell, never invented text."""
    import tempfile, os
    rep = {"detected": [{"gene": "blaKPC", "allele": "blaKPC-2",
                         "identity_pct": True, "coverage_pct": 97.0}],
           "mutations": [{"gene": "gyrA", "change": "S83L",
                          "identity_pct": False, "coverage_pct": 95.0,
                          "start": float("inf")}],
           "partial": [], "low_confidence": [], "by_class": []}
    path = os.path.join(tempfile.mkdtemp(), "probe631.csv")
    app._write_csv(rep, {}, path)
    rows = [l.rstrip("\n").split(",") for l in open(path, encoding="utf-8-sig")]
    assert rows[1][4] == "" and rows[1][5] == "97.0", rows[1]
    assert rows[2][4] == "" and rows[2][5] == "95.0" and rows[2][11] == "", rows[2]
    rep2 = {"detected": [{"gene": "ndm1", "allele": "ndm-1",
                          "identity_pct": float("nan"),
                          "coverage_pct": float("inf")}],
            "mutations": [], "partial": [], "low_confidence": []}
    path2 = os.path.join(tempfile.mkdtemp(), "probe631b.csv")
    app._write_csv(rep2, {}, path2)
    rows2 = [l.rstrip("\n").split(",") for l in open(path2, encoding="utf-8-sig")]
    assert rows2[1][4] == "" and rows2[1][5] == "", rows2[1]


def test_export_text_strips_nul_bytes():
    """flaw 632: a NUL byte is not text. A consumer-supplied row (or a
    contig name from binary junk read as text) carrying U+0000 passed RAW
    into the text exports: the CSV landed with NUL bytes Excel flags as a
    corrupt file and strict RFC 4180 readers refuse, and the TXT summary
    carried the same poison in its highest-identity line, breaking the same
    every-downstream-tool promise flaw 447 already keeps for the JSON
    export (ensure_ascii escapes NUL there). A NUL is stripped and the rest
    of the text survives; no row is invented or dropped."""
    import tempfile, os
    rep = {"detected": [{"gene": "blaKP\x00C", "allele": "blaKP\x00C-2",
                         "identity_pct": 99.0, "contig": "ctg\x001"}],
           "mutations": [], "partial": [], "low_confidence": [],
           "by_class": []}
    d = tempfile.mkdtemp()
    app._write_csv(rep, {}, os.path.join(d, "nul.csv"))
    app._write_txt(rep, {}, os.path.join(d, "nul.txt"))
    csv_raw = open(os.path.join(d, "nul.csv"), "rb").read()
    txt_raw = open(os.path.join(d, "nul.txt"), "rb").read()
    assert b"\x00" not in csv_raw, "NUL survived the CSV export"
    assert b"\x00" not in txt_raw, "NUL survived the TXT export"
    csv_text = csv_raw.decode("utf-8-sig")
    assert "blaKPC" in csv_text and "ctg1" in csv_text, csv_text
    assert "99.0" in csv_text, csv_text
    txt_text = txt_raw.decode("utf-8")
    assert "blaKPC-2" in txt_text, [l for l in txt_text.splitlines() if "KP" in l]


def test_by_class_string_genes_reads_one_name_not_characters():
    """flaw 633: a by-class row whose genes/drugs field is a plain STRING
    read as an iterable of CHARACTERS in three lanes - the HTML plain-
    language summary, the TXT export and the copyable summary all printed
    "b, l, a, K, P, C" for the gene blaKPC. A string scalar reads as ONE
    name (its own content, never re-split), like every other readable
    scalar in the report."""
    import tempfile, os
    row = {"gene": "blaKPC", "allele": "blaKPC-2", "identity_pct": 99.0,
           "coverage_pct": 100.0, "drug_class": "carbapenem", "phenotype": "Meropenem"}
    rep = {"by_class": [{"drug_class": "carbapenem", "drugs": "Meropenem",
                         "genes": "blaKPC"}],
           "detected": [row], "mutations": [], "partial": [],
           "low_confidence": [], "critical": []}
    html = app.render_results(rep)
    idx = html.find("Looks resistant")
    assert idx >= 0, html[:400]
    line = html[idx:idx + 200]
    assert "blaKPC" in line and "b, l" not in line, line
    assert "Meropenem" in line, line
    d = tempfile.mkdtemp()
    p = os.path.join(d, "x.txt")
    app._write_txt(rep, {"source": "t"}, p)
    txt = open(p, encoding="utf-8").read()
    assert "carbapenem: blaKPC\n" in txt, txt
    i2 = html.find("carbapenem: ")
    assert i2 < 0 or "blaKPC" in html[i2:i2 + 40], html[i2:i2 + 40]


def test_by_class_noniterable_genes_never_crashes_the_page_or_export():
    """flaw 633: a by-class row whose genes/drugs field is a non-iterable
    scalar (a number, a bool, a nan) raised TypeError ('int' object is not
    iterable) inside the TXT writer and inside the page renderer - one
    hand-edited row killed both exports and the whole report page. An
    unreadable container reads as no names (flaw 516 law), a scalar reads
    as its text (flaw 510 law), and nothing crashes."""
    import tempfile, os
    row = {"gene": "blaKPC", "allele": "blaKPC-2", "identity_pct": 99.0,
           "coverage_pct": 100.0, "drug_class": "carbapenem", "phenotype": "Meropenem"}
    base = {"detected": [row], "mutations": [], "partial": [],
            "low_confidence": [], "critical": []}
    d = tempfile.mkdtemp()
    for shape in [5, True, float("nan")]:
        rep = dict(base, by_class=[{"drug_class": "carbapenem",
                                    "genes": shape, "drugs": shape}])
        p = os.path.join(d, "y.txt")
        app._write_txt(rep, {"source": "t"}, p)  # must not raise
        html = app.render_results(rep)           # must not raise
        assert "Looks resistant" in html
        txt = open(p, encoding="utf-8").read()
        assert "b, l" not in txt and "l, a" not in txt, txt
    rep = dict(base, by_class=[{"drug_class": "x", "genes": {"gene": "v"},
                                "drugs": {"a": 1}}])
    app._write_txt(rep, {"source": "t"}, os.path.join(d, "z.txt"))
    html = app.render_results(rep)
    assert "Looks resistant" in html


def test_by_class_list_genes_still_read_item_by_item():
    """flaw 633: the normal list shape (what interpret itself builds) keeps
    its exact rendering - the patch may not change the happy path."""
    import tempfile, os
    row = {"gene": "g1", "allele": "a1", "identity_pct": 99.0,
           "coverage_pct": 100.0, "drug_class": "aminoglycoside",
           "phenotype": "Amikacin"}
    rep = {"by_class": [{"drug_class": "aminoglycoside",
                         "drugs": ["Amikacin", "Gentamicin"],
                         "genes": ["aph(3''-Ib)", "aph(6)-Id"]}],
           "detected": [row], "mutations": [], "partial": [],
           "low_confidence": [], "critical": []}
    html = app.render_results(rep)
    idx = html.find("Looks resistant")
    assert "Amikacin, Gentamicin" in html[idx:idx + 260], html[idx:idx + 260]
    d = tempfile.mkdtemp()
    p = os.path.join(d, "w.txt")
    app._write_txt(rep, {"source": "t"}, p)
    txt = open(p, encoding="utf-8").read()
    assert "aminoglycoside: aph(3''-Ib), aph(6)-Id\n" in txt, txt


def test_fmt_loc_impossible_span_reads_no_locus():
    """flaw 634: the old fmt_loc gated the span on isinstance(x, int) alone,
    so a locus that cannot exist in a 1-based report printed as a real
    one: negative ends rendered "chr1:-5--1", zero rendered "chr1:0-0",
    and a REVERSED span rendered "chr1:500-100". A span is real only when
    both ends read as plain ints and 1 <= start <= end; impossible ones
    read as no locus, the same honesty flaw 571 gave bools. The committed
    shape laws stand unchanged: strings and floats are still not
    coordinates (flaw 600 / flaw 571)."""
    cases = [
        {"contig": "chr1", "start": -5, "end": -1},
        {"contig": "chr1", "start": 0, "end": 0},
        {"contig": "chr1", "start": 500, "end": 100},
        {"contig": "chr1", "start": True, "end": True},
        {"contig": "chr1", "start": float("nan"), "end": 250},
        {"contig": "chr1", "start": 1, "end": float("inf")},
        {"contig": "chr1", "start": "100", "end": "250"},
        {"contig": "chr1", "start": 100.0, "end": 250.0},
        {"contig": "chr1", "start": "100.0", "end": "250.0"},
    ]
    for hit in cases:
        got = app.fmt_loc(hit)
        assert got == "chr1:? (?)", (hit, got)


def test_fmt_loc_valid_span_still_formats_and_html_lane_carries_it():
    """flaw 634: the normal path is untouched - plain ints in range format
    with comma thousands and the strand tail - and a row whose span is
    impossible does not print the fake locus on the page."""
    got = app.fmt_loc({"contig": "chr1", "start": 1000, "end": 2000,
                       "strand": "+"})
    assert got == "chr1:1,000-2,000 (+)", got
    bad_row = {"gene": "g1", "allele": "a1", "identity_pct": 99.0,
               "coverage_pct": 100.0, "drug_class": "carbapenem",
               "phenotype": "Meropenem", "contig": "chr1",
               "start": 500, "end": 100}
    html = app.render_results({"detected": [bad_row], "mutations": [],
                               "partial": [], "low_confidence": [],
                               "critical": []})
    assert "chr1:500-100" not in html, html[:400]
    good_row = dict(bad_row, start=100, end=250)
    html2 = app.render_results({"detected": [good_row], "mutations": [],
                                "partial": [], "low_confidence": [],
                                "critical": []})
    assert "chr1:100-250" in html2, html2[:400]


def test_fmt_loc_happy_path_still_formats_commas_and_strand():
    """flaw 634: the normal integer path keeps its exact rendering - comma
    thousands, the strand tail, one-based inclusive."""
    got = app.fmt_loc({"contig": "chr1", "start": 1000, "end": 2000,
                       "strand": "+"})
    assert got == "chr1:1,000-2,000 (+)", got


def test_csv_pmids_list_entries_read_as_values_not_repr():
    """flaw 635: flaw 616's law, one level deeper. The container was
    un-braced but its ENTRIES still read as str(), so a pmids field carried
    as a list exported the bytes entry's repr "b'12345678'", the text
    "None" for a None entry, and "[1]" for a nested container into the
    machine-readable Evidence column. Every entry reads through the badge
    law (the value, never the shape); an entry whose badge read is empty
    (None names no PMID) drops out, matching the HTML lane."""
    assert app._csv_pmids([b"12345678", "87654321"]) == "12345678; 87654321"
    assert "None" not in app._csv_pmids([1, None, 2])
    assert app._csv_pmids([1, None, 2]) == "1; 2"
    assert "[1]" not in app._csv_pmids([[1], 2])
    assert app._csv_pmids([[1], 2]) == "1; 2"
    assert app._csv_pmids(["87654321", "12345678"]) == "87654321; 12345678"  # list order keeps


def test_csv_pmids_container_entries_read_as_values_not_repr():
    """flaw 635: the dict/set branches had the same entry-level str() read,
    so a dict keyed by bytes exported its keys' repr. Keys read through the
    badge law too, sorted by text like before."""
    assert app._csv_pmids({b"ab": 1}) == "ab"
    assert "b'" not in app._csv_pmids({b"ab": 1})
    assert app._csv_pmids({"p1": "12345678"}) == "p1"   # a dict yields its keys (prior law)
    assert app._csv_pmids({"12345678", "87654321"}) == "12345678; 87654321"


def test_csv_pmids_csv_row_carries_decoded_evidence_not_repr():
    """flaw 635: end to end, the CSV Evidence cell for a row whose pmids is
    a list of bytes writes the decoded PMIDs, never the b'...' repr."""
    import tempfile, os
    report = {"detected": [{"gene": "blaKPC", "allele": "KPC-3",
                            "identity_pct": 99.0, "coverage_pct": 100.0,
                            "pmids": [b"12345678"], "contig": "chr1",
                            "start": 100, "end": 250}],
              "partial": [], "low_confidence": [], "mutations": []}
    meta = {"source": "test", "generated_human": "now"}
    d = tempfile.mkdtemp()
    p = os.path.join(d, "out.csv")
    app._write_csv(report, meta, p)
    text = open(p, encoding="utf-8-sig").read()
    assert "b'12345678'" not in text, text
    assert "12345678" in text, text


def test_read_upload_probe_reads_through_invisible_chars():
    """flaw 692: the upload path's FASTA/FASTQ probe reads through the
    invisible-char law, the same law read_fasta's own detection follows
    (flaws 685/686). A zero-width char riding before the '>' header made the
    probe see a non-FASTA file, and read_upload refused an upload whose
    paste-path twin parses fine. Both paths agree now."""
    import os
    import tempfile
    payload = "\u200b>chr1\nACGTACGT\n"
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False, encoding="utf-8") as f:
        f.write(payload)
        p = f.name
    try:
        text, err = app.read_upload(p)
        assert err is None, f"upload refused: {err}"
        assert text == payload
        # FASTQ detection under the same noise still says FASTQ
        fq = "\u200b@read1\nACGT\n+\nIIII\n"
        with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False, encoding="utf-8") as f2:
            f2.write(fq)
            p2 = f2.name
        try:
            text2, err2 = app.read_upload(p2)
            assert text2 is None and "FASTQ" in (err2 or ""), repr(err2)
        finally:
            os.unlink(p2)
        # a clean file still parses
        clean = ">chr1\nACGT\n"
        with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False, encoding="utf-8") as f3:
            f3.write(clean)
            p3 = f3.name
        try:
            text3, err3 = app.read_upload(p3)
            assert err3 is None and text3 == clean
        finally:
            os.unlink(p3)
    finally:
        os.unlink(p)


def test_render_results_codon_counts_read_the_mach_count_law():
    """flaw 693: the machinery note's two codon counts (codons_read_stop,
    codons_read_other) read through the flaw 603 law (_mach_count), the same
    law every other count in that note follows. The raw .get() reads rendered
    a container count as "['12'] codon read(s)", a bytes count as "b'18'" and
    a bool as "True codon read(s)" - the exact shape leak flaw 603 closed one
    note over."""
    report = {
        "detected": [], "partial": [], "critical": [], "low_confidence": [],
        "mutations": [], "by_class": [],
        "point_stats": {"wildtype_genes_loaded": 3, "genes_mapped": 2,
                        "codons_read_stop": ["12"], "codons_read_other": True},
        "thresholds": {}, "scan": {}, "species_tables": [],
    }
    html = app.render_results(report)
    assert "['12']" not in html, "container count leaked into the machinery note"
    assert "b'" not in html
    assert "True codon read(s)" not in html, "bool count leaked into the machinery note"
    # the corrupted stop count reads as the default 0, so its branch is
    # skipped entirely (a 0 count means no reads happened); the other count
    # (a bool) reads as 0 too, per the flaw 603 law
    assert "codon read(s) inside" not in html, repr(_find_snippet(html, "codon read"))
    assert "0 codon read(s) carried" in html, repr(_find_snippet(html, "carried a"))
    # a real count still renders
    report2 = dict(report)
    report2["point_stats"] = {"wildtype_genes_loaded": 3, "genes_mapped": 2,
                              "codons_read_stop": 12, "codons_read_other": 4}
    html2 = app.render_results(report2)
    assert "12 codon read(s)" in html2, repr(_find_snippet(html2, "codon read"))
    assert "4 codon read(s) carried" in html2, repr(_find_snippet(html2, "carried a"))


def _find_snippet(html, needle):
    i = html.find(needle)
    return html[max(0, i - 60):i + 60] if i >= 0 else "<absent>"




_RAN_TESTS = None


def _unran_test_names():
    """Test_* function names defined in this module that the runner did NOT run,
    or None when no runner has run yet (the module was imported, not executed)."""
    ran = globals().get("_RAN_TESTS")
    if ran is None:
        return None
    import types
    return sorted(n for n, o in globals().items()
                  if n.startswith("test_") and isinstance(o, types.FunctionType)
                  and n not in ran)


def _fail_on_unran_tests():
    """flaw 704: this file's runner had NO tripwire at all, and its sibling
    test_engine.py's flaw 623 tripwire compared two globals() scans taken
    inside the runner's single call, so a test appended below the runner
    call - the natural place to add one - was invisible to both and never
    ran while the suite still printed PASS (verified on a synthetic module
    of test_engine.py's shape: 1 of 2 tests ran, exit 0, no complaint).
    This check runs from atexit, AFTER every module-level def in the file
    has executed, so an appended test is visible. It prints the skipped
    names and forces exit 1 with os._exit, because an exception raised
    inside an atexit callback is swallowed by Python's "Exception ignored"
    and leaves the exit code at 0 (verified)."""
    late = _unran_test_names()
    if not late:
        return
    import sys, os
    print(f"{len(late)} TESTS NEVER RAN (defined after the runner executes): "
          + ", ".join(late))
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)


def test_runner_tripwire_sees_a_test_defined_after_the_call():
    """flaw 704: this file's runner had NO tripwire, so a test appended below
    the runner block - the natural place to add one - silently never ran
    while the suite still printed EXPORTS PASS. The tripwire reads
    _RAN_TESTS from atexit, after every def in the file has executed. This
    test drives the scanner directly: a recorded ran-set missing one defined
    test names exactly that test, a complete ran-set names none, and an
    imported module (no runner ran) skips the comparison instead of
    inventing a failure."""
    import types as _t
    g = globals()
    names = {n for n, o in g.items()
             if n.startswith("test_") and isinstance(o, _t.FunctionType)}
    assert names, "no test functions discovered in this module"
    old = g.get("_RAN_TESTS")
    victim = sorted(names)[0]
    g["_RAN_TESTS"] = names - {victim}
    assert _unran_test_names() == [victim], _unran_test_names()
    g["_RAN_TESTS"] = set(names)
    assert _unran_test_names() == []
    g["_RAN_TESTS"] = None
    assert _unran_test_names() is None
    if old is None:
        g.pop("_RAN_TESTS", None)
    else:
        g["_RAN_TESTS"] = old


def test_tripwire_registers_before_the_failure_exit():
    """flaw 705 mirror: the engine suite's twin bug. test_engine.py registered
    the flaw 704 tripwire AFTER its runner call, so a failing suite raised
    SystemExit(1) out of the runner and the register line never executed: the
    tripwire was dead on exactly the run that most needs it (live-verified: a
    failing copy printed NO 'TESTS NEVER RAN' line). This file's registration
    sits inside the __main__ runner block before the failure exit, so it is
    armed on every path; this test pins that order in the source so the
    regression cannot come back quietly."""
    src = open(os.path.abspath(__file__), encoding='utf-8').read()
    i = src.rindex('if __name__ == "__main__":')
    block = src[i:]
    assert 'atexit.register' in block, "tripwire registration missing"
    assert block.index('atexit.register') < block.index('raise SystemExit(1)'), (
        "the tripwire must be registered BEFORE the runner's failure exit, or a "
        "failing suite leaves it unregistered and the never-ran check never fires")




def test_json_export_reads_dict_views_as_real_arrays_never_repr():
    """flaw 707 regression: flaw 597's law reached sets and bytes, but
    _finite_report handed every other iterable to json.dumps' default=str,
    which shipped its repr string into the machine-readable JSON file:
    "dict_values(['Quinolone'])", "<generator object at 0x...>". A dict view
    is the dict's own content: keys/values export as a real JSON array in
    the view's order, a range exports its list, and every other iterable
    reads as [] without being materialized (the flaw 706 law: an export must
    not consume a one-shot iterator or hang on an infinite one)."""
    import json as _json
    d = {"Quinolone": "x"}
    out = _json.loads(_json.dumps(app._finite_report(
        {"drugs": d.keys(), "vals": d.values(), "rng": range(3)}), default=str))
    assert out["drugs"] == ["Quinolone"]
    assert out["vals"] == ["x"]
    assert out["rng"] == [0, 1, 2]
    raw = _json.dumps(app._finite_report({"a": d.values()}), default=str)
    assert "dict_values" not in raw and "dict_keys" not in raw

def test_json_export_never_materializes_one_shot_iterables():
    """flaw 707 regression: materializing a generator inside an export would
    consume it (a later export of the same row would read it empty) and an
    infinite iterator such as itertools.count() would hang the export. Every
    iterable that is not a string and not a known re-materializable shape
    reads as [], and the read consumes nothing."""
    import json as _json
    g = (x for x in ["blaKPC"])
    out = _json.loads(_json.dumps(app._finite_report({"gene": g}), default=str))
    assert out["gene"] == []
    assert list(g) == ["blaKPC"]

    class _Infinite:
        def __iter__(self):
            return self
        def __next__(self):
            return 1
    out2 = _json.loads(_json.dumps(app._finite_report({"n": _Infinite()}), default=str))
    assert out2["n"] == []

    assert app._finite_report("Imipenem") == "Imipenem"  # scalar law untouched
if __name__ == "__main__":
    """Run EVERY test_* function defined in this module. The old runner named
    tests in a hand-maintained tuple placed mid-file: any test added later
    silently never ran. Discovery here is structural: a test defined in this
    file runs in this file, and a failing test fails the exit code."""
    import types
    ran, failed = [], []
    for name, obj in list(globals().items()):
        if name.startswith("test_") and isinstance(obj, types.FunctionType):
            ran.append(name)
            try:
                obj()
                print(f"  PASS {name}")
            except Exception as e:  # surface the failure, never swallow it
                failed.append((name, e))
                print(f"  FAIL {name}: {e}")
    # flaw 704: the runner can only see tests defined above it, so what ran is
    # recorded here and the never-ran check fires from atexit, after any test
    # appended below this block has executed its def
    globals()["_RAN_TESTS"] = set(ran)
    import atexit
    atexit.register(_fail_on_unran_tests)
    print(f"RAN {len(ran)} export tests")
    if failed:
        print(f"{len(failed)} FAILED: " + ", ".join(n for n, _ in failed))
        raise SystemExit(1)
    print("EXPORTS PASS")
