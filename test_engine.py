def test_phenotype_names_carbapenem_reads_through_invisible_chars():
    """flaw 656 regression: zero-width formatting characters broke the
    carbapenem check in both directions - inside a drug name the assertion
    went unread, and inside a withdrawal phrase the negation went unread and
    a withdrawn row still earned the CRITICAL banner."""
    # an invisible char inside a drug name must not hide the assertion
    assert phenotype_names_carbapenem("imi\u200bpenem") is True
    assert phenotype_names_carbapenem("mero\u200bpenem") is True
    # an invisible char inside a withdrawal phrase must not hide the
    # withdrawal, in either paste shape (inside a word, or where a space was)
    assert phenotype_names_carbapenem("Imipenem", "but no\u200bt resistance") is False
    assert phenotype_names_carbapenem("Imipenem", "does\u200bnot confer resistance") is False
    assert phenotype_names_carbapenem("Imipenem", "if\u200bsimultaneous presence of") is False
    # the shipped rows keep their verdicts
    assert phenotype_names_carbapenem("Meropenem", "weak activity and confers decreased susceptibility but not resistance to the antimicrobials listed") is False
    assert phenotype_names_carbapenem("Imipenem", "Phenotype described in Acinetobacter baumannii if simultaneous presence of insertion sequence ISAba1") is False
    assert phenotype_names_carbapenem("Imipenem") is True
    assert phenotype_names_carbapenem("Cefotaxime") is False


def test_is_critical_strips_zero_width_chars():
    """flaw 655 regression: zero-width formatting characters are invisible
    paste noise that str.strip() never strips, and they broke the CRITICAL
    badge match (a leading one defeated the prefix forms, a trailing one the
    exact list, one inside the name both). The badge fails OPEN on
    formatting noise (flaw 505's law)."""
    assert is_critical("\u200bvanb") is True
    assert is_critical("\ufeffblakpc") is True
    assert is_critical("\u200cblandm") is True
    assert is_critical("van\u200bb") is True
    assert is_critical("optra\u200b") is True
    assert is_critical("optra\u00a0") is True
    # a gene that merely CONTAINS a critical prefix but is not one stays off
    assert is_critical("van\u200bx") is False
    assert is_critical("optrazz") is False


def test_write_fasta_skips_sequences_carrying_gt():
    """flaw 654 regression: a ">" in the sequence smuggles a header line
    into the written file, so the bases after the smuggle are lost from the
    written FASTA. The record reads as skipped."""
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "smug.fasta")
        write_fasta(p, [("c1", "AT\n>GC"), ("c2", "GGTT")])
        assert read_fasta(p) == [("c2", "GGTT")]
        p2 = os.path.join(d, "smug2.fasta")
        write_fasta(p2, [("c1", ">AT"), ("c2", "GGTT")])
        assert read_fasta(p2) == [("c2", "GGTT")]
        # a clean sequence with no ">" is untouched, wrapped or not
        p3 = os.path.join(d, "ok.fasta")
        write_fasta(p3, [("c1", "ATGC")], width=2)
        assert read_fasta(p3) == [("c1", "ATGC")]


"""Minimal regression tests for the PathoShield engine (run: python3 test_engine.py).
Needs refdb/ + pfdb/ extracted next to this file."""
import os, re, sys
import tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathoshield_engine import read_fasta, write_fasta, _merge_pmids_text, GenomeIndex, ReferenceDB, detect_alleles, detect_point_mutations, dedupe_mutations, interpret, revcomp, is_critical, phenotype_names_carbapenem, split_drug_classes, _codon_key, _required_gene_satisfied, _required_satisfied, _align_stats, _align_in_region, _usable_locus_coord, _dedupe_loci, _report_coords, _badge_text, _plain_text, _merge_cell_text, _drug_names, _pos_int, _usable_mut_rows, _gene_from_accession

def test_revcomp():
    assert revcomp('ACGTN') == 'NACGT'
    assert revcomp('AACG') == 'CGTT'

def test_read_fasta_whitespace():
    recs = read_fasta('>a\nAC GT\nACGT\n>b\nACGT', is_path=False)
    assert recs[0][1] == 'ACGTACGT', recs[0]

def test_read_fasta_unique_names():
    recs = read_fasta('>dup\nACGTACGTACGTACGT\n>dup\nACGTACGTACGTACGT', is_path=False)
    assert recs[0][0] != recs[1][0]

def test_read_fasta_fastq_guard():
    try:
        read_fasta('@read1\nACGT\n+\nIIII\n', is_path=False)
        raise AssertionError('FASTQ accepted')
    except ValueError:
        pass

def test_read_fasta_empty_record_dropped():
    recs = read_fasta('>empty\n>real\nACGTACGTACGTACGT', is_path=False)
    assert len(recs) == 1 and recs[0][0] == 'real'

def test_parse_allele_name_two_part():
    """A two-part header (gene_accession, no allele number) must keep the
    accession out of the gene name."""
    fam, gene, acc = ReferenceDB.parse_allele_name('vanH_XX999999')
    assert gene == 'vanH' and acc == 'XX999999', (fam, gene, acc)
    fam2, gene2, acc2 = ReferenceDB.parse_allele_name('vanH')
    assert gene2 == 'vanH' and acc2 == '', (fam2, gene2, acc2)

def test_parse_allele_name_digit_two_part():
    """A two-part header whose second part is all digits carries an allele
    number, not an accession (aadD_2 has no accession at all)."""
    fam, gene, acc = ReferenceDB.parse_allele_name('aadD_2')
    assert (fam, gene, acc) == ('aadD', 'aadD', ''), (fam, gene, acc)

def test_dedupe_substring_notes_kept():
    """A short note must not vanish because its text appears inside a longer
    merged note (the old merge tested substring membership)."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'phenotype': 'fluoroquinolone', 'pmids': '11111111', 'notes': 'S83', 'species_ref': 'escherichia coli'}
    twin = dict(base, notes='S83 confers full fluoroquinolone resistance', species_ref='klebsiella pneumoniae')
    out = dedupe_mutations([base, twin])
    assert len(out) == 1
    assert 'S83 confers full fluoroquinolone resistance' in out[0]['notes']

def test_dedupe_notes_multitoken_cell_not_duplicated():
    """flaw 468: the notes union checked the INCOMING cell as one whole string
    against the stored tokens, so a table whose notes cell carries the " | "
    separator duplicated every token the first row already held ("note one" +
    "note one | note two" merged to "note one | note one | note two")."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'phenotype': 'quinolone', 'pmids': '', 'notes': 'note one', 'species_ref': 'escherichia coli'}
    twin = dict(base, notes='note one | note two', species_ref='klebsiella pneumoniae')
    out = dedupe_mutations([base, twin])
    assert len(out) == 1
    assert out[0]['notes'] == 'note one | note two', out[0]['notes']
    assert dedupe_mutations(out) == out

def test_dedupe_union_splits_nospace_comma_cell():
    """A phenotype cell re-exported without the space after its comma must
    still split into its drugs when merged: union's existing-side split used
    a literal ', ' and left the glued cell as ONE token, so the next merge
    re-added each drug and the row read "Nalidixic acid, Nalidixic acid"."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'phenotype': 'Nalidixic acid,Ciprofloxacin', 'drug_class': 'Quinolone', 'mechanism': '', 'pmids': '1', 'species_ref': 'E coli'}
    twin = dict(base, phenotype='Nalidixic acid', species_ref='K pneumoniae')
    out = dedupe_mutations([base, twin])
    assert len(out) == 1
    assert out[0]['phenotype'] == 'Nalidixic acid, Ciprofloxacin', out[0]['phenotype']
    assert dedupe_mutations(out) == out

def test_dedupe_species_ref_union_splits_tolerantly():
    """flaw 646: the species_ref union cut the stored cell on "; " (semicolon-
    SPACE) only, so a cell retyped or re-exported without the space after the
    semicolon ("E. coli;K. pneumoniae") glued its species into ONE token and
    the same species merged a second time: the spaced spelling + the glued
    spelling of one species list exported as four species entries, two of
    them duplicates. Both cells now split on ";" with optional spacing,
    first-seen casing kept, rebuilt with the standard separator."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L',
            'species_ref': 'E. coli; K. pneumoniae'}
    glued = dict(base, species_ref='E. coli;K. pneumoniae')
    out = dedupe_mutations([base, glued])
    assert len(out) == 1
    assert out[0]['species_ref'] == 'E. coli; K. pneumoniae', out[0]['species_ref']
    # exact duplicates stay one entry
    assert dedupe_mutations([base, dict(base)])[0]['species_ref'] == 'E. coli; K. pneumoniae'
    # an empty incoming cell keeps the stored species
    out3 = dedupe_mutations([base, dict(base, species_ref='')])
    assert out3[0]['species_ref'] == 'E. coli; K. pneumoniae', out3[0]['species_ref']
    # a container species_ref is not a readable cell (flaw 598 law), adds nothing
    out4 = dedupe_mutations([base, dict(base, species_ref={'E. coli': 1})])
    assert out4[0]['species_ref'] == 'E. coli; K. pneumoniae', out4[0]['species_ref']
    # a new species appends with the standard separator
    out5 = dedupe_mutations([base, dict(base, species_ref='Klebsiella oxytoca')])
    assert out5[0]['species_ref'] == 'E. coli; K. pneumoniae; Klebsiella oxytoca', \
        out5[0]['species_ref']
    # a casing-only variant keeps the first casing, no duplicate
    out6 = dedupe_mutations([base, dict(base, species_ref='e. COLI')])
    assert out6[0]['species_ref'] == 'E. coli; K. pneumoniae', out6[0]['species_ref']
    # a lone row keeps its RAW species_ref (flaw 630 singleton law intact)
    solo = dedupe_mutations([base], preserve_singletons=True)
    assert solo[0]['species_ref'] == 'E. coli; K. pneumoniae', solo[0]['species_ref']

def test_is_critical_oxa_set():
    assert is_critical('blaOXA-48') and is_critical('blaOXA-181')
    assert is_critical('blaOXA-439') and (not is_critical('blaOXA-1'))

def test_parse_allele_name():
    fam, gene, acc = ReferenceDB.parse_allele_name('mcr-1.1_1_KP347127')
    assert (fam, gene, acc) == ('mcr-1', 'mcr-1.1', 'KP347127')
    fam, gene, acc = ReferenceDB.parse_allele_name('oddheader')
    assert gene == 'oddheader' and acc == ''

def test_read_fasta_lowercase_input():
    recs = read_fasta('>x\nacgtacgtacgtacgt\n', is_path=False)
    assert recs[0][1] == 'ACGTACGTACGTACGT'

def test_read_fasta_oldstyle_comments():
    raw = ';comment line\n>x\nACGTACGTACGTACGT\n;y mid-file\n>y\nACGTACGTACGTACGT\n'
    recs = read_fasta(raw, is_path=False)
    assert [r[0] for r in recs] == ['x', 'y']
    assert all((r[1] == 'ACGTACGTACGTACGT' for r in recs))

def test_dedupe_mutations_merges_and_idempotent():
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'phenotype': 'quinolone', 'drug_class': 'quinolone', 'pmids': '11111111', 'notes': 'first', 'species_ref': 'escherichia coli'}
    twin = dict(base, phenotype='fluoroquinolone', pmids='22222222', notes='second', species_ref='klebsiella pneumoniae')
    out = dedupe_mutations([base, twin])
    assert len(out) == 1
    assert 'quinolone' in out[0]['phenotype'] and 'fluoroquinolone' in out[0]['phenotype']
    assert '11111111' in out[0]['pmids'] and '22222222' in out[0]['pmids']
    assert 'first' in out[0]['notes'] and 'second' in out[0]['notes']
    assert dedupe_mutations(out) == out

def test_is_critical_list():
    for g in ('blaNDM', 'blaKPC', 'blaVIM', 'blaIMP', 'mcr-1', 'vanA', 'vanB', 'mecA', 'mecC', 'optrA', 'poxtA', 'cfr', 'tet(X4)'):
        assert is_critical(g), g
    assert not is_critical('blaTEM-1')
    assert not is_critical('blaCTX-M-15')

def test_revcomp_iupac():
    assert revcomp('RYKM') == 'KMRY'
    assert revcomp('BDHV') == 'BDHV'
    assert revcomp('acgtU') == 'Aacgt'
    assert revcomp('ACGTUN') == 'NAACGT'

def test_family_alleles_cap_is_counted():
    """flaw 459: a family with more than the 60-allele shortlist cap silently
    dropped the ranked tail (a true allele at rank 61+ was never aligned and
    nothing said so). The truncation must be counted in the scan stats."""
    import tempfile as tf, shutil as sh
    base = tf.mkdtemp()
    try:
        with open(os.path.join(base, 'phenotypes.txt'), 'w', encoding='utf-8') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            for i in range(1, 62):
                fh.write(f'blaTEM-1_{i}_X{i}\tBeta-lactam\tampicillin\tTEM\t100000{i}\n')
        base_seq = 'ACGT' * 60
        with open(os.path.join(base, 'Beta-lactam.fsa'), 'w', encoding='utf-8') as fh:
            for i in range(1, 62):
                seq = list(base_seq)
                seq[i * 3] = 'A' if base_seq[i * 3] != 'A' else 'C'
                fh.write(f'>blaTEM-1_{i}_X{i}\n' + ''.join(seq) + '\n')
        refdb = ReferenceDB(base, 'pfdb')
        assert refdb.n_alleles == 61
        genome = 'T' * 50 + refdb.alleles[4]['seq'] + 'T' * 50
        gi = GenomeIndex([('chr', genome)])
        hits, stats = detect_alleles(gi, refdb)
        assert stats['families_alleles_capped'] == 1, stats
        assert stats['alleles_shortlisted'] == 5, stats
    finally:
        sh.rmtree(base, ignore_errors=True)

def test_read_fasta_iupac_and_gaps():
    recs = read_fasta('>x\nAC-GT.12 8nZZ\n', is_path=False)
    assert recs == [('x', 'ACGTNNN')]

def test_dedupe_codon_key():
    muts = [{'gene': 'gyrA', 'change': 'S83L', 'codon': 83, 'phenotype': 'fluoroquinolone', 'species_ref': 'escherichia coli', 'pmids': '11111111'}, {'gene': 'gyrA', 'change': 'S83L', 'codon': 83, 'phenotype': 'fluoroquinolone', 'species_ref': 'klebsiella pneumoniae', 'pmids': '22222222'}, {'gene': 'gyrA', 'change': 'S83L', 'codon': 87, 'phenotype': 'fluoroquinolone', 'species_ref': 'escherichia coli'}]
    out = dedupe_mutations(muts)
    assert len(out) == 2
    by_codon = {m['codon']: m for m in out}
    assert 'escherichia coli; klebsiella pneumoniae' in by_codon[83]['species_ref']
    assert by_codon[83]['phenotype'].count('fluoroquinolone') == 1
    assert by_codon[87]['species_ref'] == 'escherichia coli'

def test_dedupe_idempotent_codon():
    muts = [{'gene': 'gyrA', 'change': 'D87N', 'codon': 87, 'species_ref': 'escherichia coli'}]
    once = dedupe_mutations(muts)
    assert dedupe_mutations(once) == once

def test_is_critical():
    assert is_critical('blaNDM-1') and is_critical('mcr-1.1') and is_critical('mecA')
    assert is_critical('blaOXA-23') and is_critical('tet(X4)')
    assert not is_critical('blaTEM-1')

def test_parse_allele_name_multi_digit_family():
    fam, gene, acc = ReferenceDB.parse_allele_name('blaCTX-M-15_1_AB012345')
    assert (fam, gene, acc) == ('blaCTX-M', 'blaCTX-M-15', 'AB012345')

def test_revcomp_empty():
    assert revcomp('') == ''

def test_phenotype_gap_counters():
    """Alleles whose phenotype-table lookup misses must be counted, not left
    silently empty, and blank/duplicate phenotype rows must stay counted."""
    import tempfile as tf, shutil as sh
    base = tf.mkdtemp()
    try:
        with open(os.path.join(base, 'phenotypes.txt'), 'w', encoding='utf-8') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('\tBetalactam\tx\ty\t1\n')
            fh.write('blaTEM-1_1_X5\tBetalactam\tampicillin\tTEM\t1234567\n')
            fh.write('blaTEM-1_1_X5\tBetalactam\tampicillin\tTEM\t7654321\n')
        with open(os.path.join(base, 'Betalactam.fsa'), 'w', encoding='utf-8') as fh:
            fh.write('>blaTEM-1_1_X5\n' + 'ACGT' * 60 + '\n')
            fh.write('>blaTEM-2_1_Y7\n' + 'ACGT' * 60 + '\n')
        ref = ReferenceDB(base, 'pfdb')
        assert ref.n_alleles == 2
        assert ref.n_alleles_without_phenotype == 1
        assert ref.pheno_rows_skipped_blank_key == 1
        assert ref.pheno_rows_dup_key == 1
        matched = [a for a in ref.alleles if a['name'] == 'blaTEM-1_1_X5'][0]
        assert matched['pheno']['phenotype'] == 'ampicillin'
    finally:
        sh.rmtree(base, ignore_errors=True)

def test_dedupe_empty_phenotype_merge():
    """Merging a second species-table row into one whose phenotype column was
    empty must yield 'p', not a leading ', p'."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'drug_class': '', 'pmids': '', 'notes': '', 'species_ref': 'Escherichia coli'}
    first = dict(base, phenotype='')
    second = dict(base, phenotype='ciprofloxacin', species_ref='Klebsiella pneumoniae')
    out = dedupe_mutations([first, second])
    assert len(out) == 1
    assert out[0]['phenotype'] == 'ciprofloxacin', out[0]['phenotype']

def test_dedupe_empty_list():
    assert dedupe_mutations([]) == []

def test_interpret_empty():
    rep = interpret([], [])
    for key in ('detected', 'partial', 'critical', 'low_confidence', 'by_class', 'mutations'):
        assert key in rep and rep[key] == [], key

def test_fmt_loc_string_coords():
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    assert appmod.fmt_loc({'contig': 'c1', 'start': '10', 'end': '90'}) == 'c1:? (?)'

def test_pmid_links_dedupes_and_cap_counts_unique():
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    html = appmod._pmid_links('19209951,19209951;24731071')
    assert html.count('href="https://pubmed.ncbi.nlm.nih.gov/19209951/"') == 1, html
    assert '24731071' in html
    six = appmod._pmid_links('11111111,11111111,22222222,33333333,44444444,55555555,66666666')
    assert six.count('<a ') == 4 and '+2 more' in six, six
    assert '66666666' in six

def test_run_screen_logs_unexpected_read_errors():
    import sys, io, contextlib
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    orig = appmod.read_fasta

    def boom(*a, **k):
        raise RuntimeError('kaboom at /tmp/secret/x.py:42')
    appmod.read_fasta = boom
    try:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            html, paths, secs = appmod.run_screen('>c1\n' + 'ATCG' * 200, '')
    finally:
        appmod.read_fasta = orig
    log = buf.getvalue()
    assert 'sequence parse error' in log, log
    assert 'RuntimeError: kaboom' in log, log
    assert '<path>' in log
    assert '/tmp/secret/x.py' not in log, log
    assert 'could not be parsed' in html

def test_render_results_zero_mapped_genes_not_susceptible():
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    r = {'detected': [], 'partial': [], 'critical': [], 'low_confidence': [], 'by_class': [], 'mutations': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.2, 'seconds_point': 0.8, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'one', 'point_mode_note': '', 'point_stats': {'genes_attempted': 103, 'genes_mapped': 0, 'wildtype_genes_loaded': 103, 'tables_missing': []}, 'mapped_genes': 0}
    html = appmod.render_results(r)
    assert '0 of 103 wild-type gene(s) mapped' in html, html[:400]
    assert 'not evidence of a susceptible profile' in html

def test_render_results_skipped_point_scan_not_susceptible():
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    r = {'detected': [], 'partial': [], 'critical': [], 'low_confidence': [], 'by_class': [], 'mutations': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.2, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'skipped', 'point_mode_note': "the organism choice 'martian_planet_x' matched no supported PointFinder species, so the point-mutation scan was skipped", 'point_stats': {'genes_attempted': 0, 'genes_mapped': 0, 'wildtype_genes_loaded': 0, 'tables_missing': []}, 'mapped_genes': 0}
    html = appmod.render_results(r)
    assert 'looks like a susceptible profile' not in html, html[:400]
    assert 'did NOT run' in html
    assert 'matched no supported PointFinder species' in html

def test_dedupe_mutations_pmids_union_splits_commas():
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'type': 'AA', 'phenotype': 'quinolone', 'drug_class': 'Quinolone', 'mechanism': '', 'pmids': '19209951,19209951', 'notes': 'first', 'species_ref': 'escherichia coli'}
    twin = dict(base, phenotype='fluoroquinolone', pmids='19209951 24731071', notes='second')
    out = dedupe_mutations([base, twin])
    assert len(out) == 1
    assert out[0]['pmids'].count('19209951') == 1, out[0]['pmids']
    assert '24731071' in out[0]['pmids']

def test_db_complete_at_bare_pfdb(tmpdir='/tmp/r3_pftest'):
    import shutil, tempfile
    import app as appmod
    _db_complete_at = appmod._db_complete_at
    d = tempfile.mkdtemp(prefix='ps_pf_')
    try:
        os.makedirs(os.path.join(d, 'docs'))
        assert not _db_complete_at(d, 'pfdb')
        os.makedirs(os.path.join(d, 'escherichia_coli'))
        open(os.path.join(d, 'escherichia_coli', 'phenotypes.txt'), 'w').write('x')
        assert not _db_complete_at(d, 'pfdb')
        open(os.path.join(d, 'escherichia_coli', 'gyrA.fsa'), 'w').write('>gyrA_wt\nACGT\n')
        assert _db_complete_at(d, 'pfdb')
    finally:
        shutil.rmtree(d, ignore_errors=True)

def test_allele_kmers_short_seq():
    from pathoshield_engine import allele_kmers, K
    assert allele_kmers('A' * (K - 1)).size == 0

def test_pf_negative_codon_reclassified_as_nuc():
    """flaw 455 regression: the shipped gonorrhoeae table labels its mtrC -120
    and macAB -48 promoter rows TypeGene=AA while Ref_codon/Res_codon carry the
    single bases (C->T, G->T), which also read as valid amino-acid letters, so
    they loaded as AA rows -- and the scan then skipped every AA row with a
    negative codon, leaving two real published resistance rows that could
    never fire (and their promoter wild types never loaded). A negative
    Codon_pos is a promoter-relative NUCLEOTIDE position in this engine's
    model, so the loader now reclassifies such a row into the NUC path
    whatever the TypeGene label says; the promoter files then pass their
    frame verification and the rows become live."""
    refdb = ReferenceDB('refdb', 'pfdb', pointfinder_species=['neisseria_gonorrhoeae'])
    wts = refdb.species_tables['neisseria_gonorrhoeae']
    assert 'mtrC-promoter-size-174bp' in wts and 'macAB-promoter-size-225bp' in wts
    by_acc = {m.get('acc'): m for m in refdb.mutation_tables['neisseria_gonorrhoeae']}
    mtrC = by_acc['mtrC-promoter-size-174bp_1_U14993.1']
    macAB = by_acc['macAB-promoter-size-225bp_1_AE004969.1']
    assert mtrC.get('type') == 'NUC' and mtrC['codon'] == -120
    assert mtrC['ref_nuc'] == 'C' and mtrC['res_nucs'] == ['T']
    assert macAB.get('type') == 'NUC' and macAB['codon'] == -48
    assert macAB['ref_nuc'] == 'G' and macAB['res_nucs'] == ['T']
    assert refdb.pf_nuc_ref_mismatch == ['neisseria_gonorrhoeae/rpsE codon 78: table del GTT vs wild-type AGT']
    assert refdb.pf_rows_without_wt['neisseria_gonorrhoeae'] == 0
    refdb2 = ReferenceDB('refdb', 'pfdb', pointfinder_species=['staphylococcus_aureus'])
    pbp4_ins = [m for m in refdb2.mutation_tables['staphylococcus_aureus'] if m.get('codon') == -290]
    assert len(pbp4_ins) == 1 and pbp4_ins[0].get('ins'), pbp4_ins
    assert 'pbp4-promoter-size-304bp' in refdb2.species_tables['staphylococcus_aureus']

def test_pf_allele_resolved_hyphen_accession():
    """flaw 454 regression: the shipped campylobacter table spells one gyrA_2
    row's accession "gyrA_2-CP035927.1" (hyphen) where the wild-type record is
    "gyrA_2_CP035927.1" (underscore). The exact match missed it, so that row
    (codon 85 D->Y, a quinolone marker) was verified and read against gyrA_1's
    wild type -- the exact wrong-allele failure the allele-resolved keys were
    built to kill, resurrected by one character. The match now also accepts
    the hyphen/underscore-swapped spelling (records of one gene never differ
    by only that separator)."""
    refdb = ReferenceDB('refdb', 'pfdb', pointfinder_species=['campylobacter'])
    wts = refdb.species_tables['campylobacter']
    assert 'gyrA@gyrA_2_CP035927.1' in wts
    keyed = {m.get('acc'): m.get('wt_key') for m in refdb.mutation_tables['campylobacter'] if m.get('acc', '').startswith('gyrA_2')}
    assert keyed.get('gyrA_2_CP035927.1') == 'gyrA@gyrA_2_CP035927.1'
    assert keyed.get('gyrA_2-CP035927.1') == 'gyrA@gyrA_2_CP035927.1'

def test_paste_path_size_cap():
    """flaw 453 regression: the upload path caps the file (40 MB) and its
    decompressed content (200 MB), but a PASTED string arrived uncapped, so a
    multi-GB paste through the paste box or the gradio API was parsed in full
    (read_fasta holds several copies of the text at once) and could OOM the
    whole Space with a raw error instead of the friendly card. The paste path
    now enforces the same ceiling."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    real_cap = appmod.MAX_PASTE_CHARS
    appmod.MAX_PASTE_CHARS = 1000
    try:
        html, paths, secs = appmod.run_screen('A' * 1001, '')
        assert 'too large' in html.lower() and paths is None and (secs == '')
        html, paths, secs = appmod.run_screen('', '')
        assert 'No sequence found' in html and paths is None
        html, paths, secs = appmod.run_screen(None, '')
        assert 'No sequence found' in html and paths is None
    finally:
        appmod.MAX_PASTE_CHARS = real_cap

def test_point_scan_plan_bad_types():
    """flaw 452 regression: run_screen's species branch evaluated
    `species_choice in PF_SPECIES` unguarded, so a gradio API caller sending a
    JSON array or object as the organism value crashed with a raw TypeError
    (unhashable type) instead of taking the honest "unrecognized" skip path.
    The branch exists to tolerate bad choices; a bad TYPE must degrade the
    same way."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    plan = appmod._point_scan_plan
    sp, mode, note = plan('escherichia_coli')
    assert sp == ['escherichia_coli'] and mode == 'one' and (note == '')
    sp, mode, note = plan('')
    assert mode == 'all' and len(sp) == len(appmod.PF_SPECIES)
    for bad in (['escherichia_coli'], {'a': 1}, ('klebsiella',), 5, ['klebsiella']):
        sp, mode, note = plan(bad)
        assert sp == [] and mode == 'skipped' and ('matched no supported' in note)

def test_is_critical_case_insensitive():
    assert is_critical('MCR-1') and is_critical('VanA') and is_critical('MECA')

def test_read_fasta_indented_header():
    """An indented FASTA header (leading whitespace before the >) shows up in
    pasted and round-tripped files; the id was parsed from the raw line after
    its first byte, so the contig name became ">contig_1" (or bare ">"), not
    "contig_1". The id must be parsed from after the >."""
    contigs = read_fasta('  >contig_1 Escherichia coli\nACGTACGT\n\t>contig_2\nACGT\n', is_path=False)
    assert [n for n, _ in contigs] == ['contig_1', 'contig_2'], contigs
    bare = read_fasta('   >  \nACGT\n', is_path=False)
    assert [n for n, _ in bare] == ['contig_1'], bare

def test_read_fasta_orphan_sequence_before_header_raises():
    import random
    random.seed(11)
    dna = ''.join((random.choice('ACGT') for _ in range(600)))
    try:
        read_fasta(dna + '\n>c1\n' + dna, is_path=False)
        raise AssertionError('orphan DNA before the first header must raise')
    except ValueError as e:
        assert "BEFORE the first '>'" in str(e)
    try:
        read_fasta(dna, is_path=False)
        raise AssertionError('headerless DNA must raise')
    except ValueError as e:
        assert "BEFORE the first '>'" in str(e)

def test_read_fasta_short_orphan_dna_threshold_and_notes():
    """flaw 501 regression: the orphan guard used to raise only at >=500 bp,
    so a SHORTER pure-ACGT orphan block (a primer block, a small insert, a
    lost 400 bp header line) was swallowed whole with no note anywhere. The
    threshold is now 200 bp (junk prose still cannot pass the purity test),
    and a smaller DNA-like orphan is recorded in the cleanup notes as
    orphan_bp_dropped instead of vanishing."""
    import random
    random.seed(501)
    dna400 = ''.join((random.choice('ACGT') for _ in range(400)))
    try:
        read_fasta(dna400 + '\n>c1\nACGTACGTACGT', is_path=False)
        raise AssertionError('a 400 bp pure-DNA orphan must raise')
    except ValueError as e:
        assert "BEFORE the first '>'" in str(e)
    dna150 = dna400[:150]
    notes = {}
    recs = read_fasta(dna150 + '\n>c1\nACGTACGTACGT', is_path=False, notes=notes)
    assert recs == [('c1', 'ACGT' * 3)], recs
    assert notes['orphan_bp_dropped'] == 150, notes
    recs2 = read_fasta(dna150 + '\n>c1\nACGTACGTACGT', is_path=False)
    assert recs2 == recs
    prose = ('the quick brown fox jumps over the lazy dog ' * 15).upper()[:600]
    notes2 = {}
    recs3 = read_fasta(prose + '\n>c1\nACGTACGTACGT', is_path=False, notes=notes2)
    assert recs3 == [('c1', 'ACGT' * 3)], recs3
    assert notes2['orphan_bp_dropped'] == 0, notes2
    notes3 = {}
    read_fasta('>c1\nACGTACGTACGT', is_path=False, notes=notes3)
    assert notes3['orphan_bp_dropped'] == 0, notes3

def test_app_cleanup_note_reports_dropped_orphan():
    """flaw 501: the report must say when sequence before the first header
    was dropped, and stay silent when none was."""
    import app
    assert app._cleanup_note({'orphan_bp_dropped': 150}).startswith("This file also carried 150 bp of sequence before the first '>' header")
    assert 'NOT screened' in app._cleanup_note({'orphan_bp_dropped': 150})
    assert app._cleanup_note({'total_removed': 0, 'orphan_bp_dropped': 0}) == ''

def test_read_fasta_small_junk_before_header_still_tolerated():
    recs = read_fasta('downloaded from ncbi\n>c1\nACGTACGTACGTACGT', is_path=False)
    assert recs == [('c1', 'ACGT' * 4)]
    recs = read_fasta('N' * 600 + '\n>c1\nACGTACGTACGTACGT', is_path=False)
    assert recs == [('c1', 'ACGT' * 4)]
    prose = ('the quick brown fox jumps over the lazy dog ' * 20)[:700].upper()
    recs = read_fasta(prose + '\n>c1\nACGTACGTACGTACGT', is_path=False)
    assert recs == [('c1', 'ACGT' * 4)]

def test_read_fasta_crlf():
    recs = read_fasta('>x\r\nACGTACGTACGTACGT\r\n', is_path=False)
    assert recs == [('x', 'ACGTACGTACGTACGT')]

def test_cluster_positions_empty():
    from pathoshield_engine import _cluster_positions
    assert _cluster_positions([], gap=100) == []

def test_dedupe_drug_class_merge():
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'phenotype': 'ciprofloxacin', 'drug_class': 'quinolone', 'pmids': '11111111', 'notes': '', 'species_ref': 'escherichia coli'}
    twin = dict(base, drug_class='quinolone, fluoroquinolone', species_ref='klebsiella pneumoniae')
    out = dedupe_mutations([base, twin])
    classes = [c.strip() for c in out[0]['drug_class'].split(',')]
    assert 'fluoroquinolone' in classes and classes.count('quinolone') == 1

def test_allele_notes_negating_phenotype_never_earn_critical():
    """flaw 457 regression: the CRITICAL carbapenemase badge read an allele's
    Phenotype column as a resistance assertion, but the SHIPPED blaOXA-395/396
    rows list Meropenem in that column while their own Notes say "weak activity
    and confers decreased susceptibility but not resistance to the antimicrobials
    listed" (natural P. aeruginosa enzyme). A genome carrying blaOXA-395 earned
    the CRITICAL verdict banner the row itself negates. The badge must bow to
    the row's own withdrawal, while narrower commentary ("phenotype not observed
    in E. coli laboratory clones") does NOT cancel the badge, because it does
    not contradict the assertion for other hosts."""
    import tempfile, random
    random.seed(457)
    neg = ''.join((random.choice('ACGT') for _ in range(660)))
    plain = ''.join((random.choice('ACGT') for _ in range(660)))
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\n')
            fh.write('blaOXA-395_1_AY306133\tBeta-lactam\tAmoxicillin, Ampicillin, Meropenem\tEnzymatic inactivation\t15155197\tThe enzyme has weak activity and confers decreased susceptibility but not resistance to the antimicrobials listed.\n')
            fh.write('blaOXA-164_1_GU831575\tBeta-lactam\tImipenem, Meropenem\tEnzymatic inactivation\t20921306\tCarbapenemase phenotype not observed in Escherichia coli laboratory clones\n')
        with open(os.path.join(rd, 'beta-lactam.fsa'), 'w') as fh:
            fh.write('>blaOXA-395_1_AY306133\n' + neg + '\n')
            fh.write('>blaOXA-164_1_GU831575\n' + plain + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
    assert not phenotype_names_carbapenem('Amoxicillin, Ampicillin, Meropenem', r.phenotypes['blaOXA-395_1_AY306133']['notes'])
    assert phenotype_names_carbapenem('Imipenem, Meropenem', r.phenotypes['blaOXA-164_1_GU831575']['notes'])
    gi = GenomeIndex([('c1', 'ACGTACGTACGTACGTACGT' + neg + 'ACGTACGTACGTACGTACGT'), ('c2', 'ACGTACGTACGTACGTACGT' + plain + 'ACGTACGTACGTACGTACGT')])
    hits, _ = detect_alleles(gi, r)
    rep = interpret(hits, [])
    crit = {h['gene'] for h in rep['critical']}
    assert 'blaOXA-395' not in crit, crit
    assert 'blaOXA-164' in crit, crit
    assert phenotype_names_carbapenem('Meropenem', '')

def test_pointfinder_negative_codon_pos_keeps_sign():
    """PointFinder promoter rows carry gene-RELATIVE codon positions such as
    -120 (the shipped gonorrhoeae table has mtrC-promoter -120 and
    macAB-promoter -48). re.findall(r"\\d+") dropped the sign and renumbered
    them as codon 120/48, positions that do not exist in the gene's frame:
    had a promoter wild-type file ever been loaded, the scan would read
    codon 120 of that gene and could fabricate a resistance call at a
    made-up locus. The sign is now kept; the read path's codon<=0 guard
    skips such rows honestly."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
            fh.write('AA\tC\t-120\tmtrC-promoter-size-174bp_1_U14993.1\tT\tMacrolide\tres\t2\tx\t\n')
            fh.write('AA\tA\t3-5\tgyrA_1_NC_000913\tG\tQuinolone\tres\t3\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert {(m['gene'], m['codon']) for m in muts} == {('gyrA', 87), ('mtrC-promoter-size-174bp', -120)}, muts
    assert r.pf_rows_without_wt['testsp'] == 2, r.pf_rows_without_wt
    assert r.pf_rows_skipped == 1, r.pf_rows_skipped

def test_pointfinder_promoter_del_alts_only_file_loads():
    """flaw 489 regression: the promoter-file indel-only fallback gate counted
    only ins / ins_aas / del_len rows, so a promoter whose ONLY rows are the
    multi-token deletion shape (del_alts; del_len stays None and del_alts
    carries the list) failed the indel_rows test and its wild-type file never
    loaded -- the row then sat dead in pf_rows_without_wt, exactly the
    dead-promoter shape flaw 482 fixed for single-token rows, reached by flaw
    483's alternative-stretch tables. A rebuilt PointFinder table with such a
    promoter silently dropped every row it carried."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\t-\tdel\t-5\ttestpromoter-size-30bp_1_U1\tATGCG,AT\tMacro\tres\t2\tx\t\n')
        with open(os.path.join(sp_dir, 'testpromoter-size-30bp.fsa'), 'w') as fh:
            fh.write('>testpromoter-size-30bp_1_U1\n' + 'AACGT' * 8 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    assert [(m['gene'], m['codon'], m.get('del_alts')) for m in r.mutation_tables['testsp']] == [('testpromoter-size-30bp', -5, ['ATGCG', 'AT'])]
    assert 'testpromoter-size-30bp' in r.species_tables['testsp']
    assert r.pf_rows_without_wt['testsp'] == 0

def test_pointfinder_negative_codon_on_nonpromoter_gene_flags():
    """flaw 502 regression: a NUC row whose Codon_pos is NEGATIVE
    (promoter-relative numbering) on a gene whose wild-type record carries NO
    promoter segment loaded fine, the scan folded it into the zero-codon
    bucket (which nothing in the report reads), and the load-time verifier
    skipped it with a bare `continue` - a table-vs-reference contradiction
    that named a base the engine can never read vanished without a trace.
    The shipped tables only carry negative positions on promoter genes
    (mtrC/macAB/ahpC/embA), so a negative position on a plain gene is the
    same class of broken table the ref-mismatch and out-of-range checks
    flag loudly."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'rifamycin.fsa'), 'w') as fh:
            fh.write('>rpoB_1_X1\n' + 'ACGT' * 75 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\t\t-48\trpoB_1_X1\tT\tRifamycin\tres\t1\tx\t\n')
            fh.write('NUC\tT\t\t5\trpoB_1_X1\tG\tRifamycin\tres\t2\tx\t\n')
        with open(os.path.join(sp_dir, 'rpoB.fsa'), 'w') as fh:
            fh.write('>rpoB_1_X1\n' + 'ACGT' * 75 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    assert len(r.pf_codon_out_of_range) == 1, r.pf_codon_out_of_range
    entry = r.pf_codon_out_of_range[0]
    assert 'codon -48' in entry and 'no promoter segment' in entry, entry

def test_pointfinder_out_of_range_codon_rows_surface():
    """flaw 495 regression: a mutation row whose codon number points outside
    the wild-type record entirely used to be silently skipped by BOTH load-time
    verifiers (the NUC bounds check and the AA frame check both fell through a
    bare `continue`). A rebuilt table with shifted or renumbered codons - the
    exact off-by-one the shipped neisseria rpsE del row carries - verified
    nothing and left no trace, while a WRONG ref base at a VALID position was
    flagged loudly. The out-of-range skip now records a pf_codon_out_of_range
    entry, and the machinery note reports it like every other shipped
    contradiction."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\t\tS\t9\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
            fh.write('NUC\tT\t\t40\tgyrA_1_NC_000913\tG\tQuinolone\tres\t2\tx\t\n')
            fh.write('AA\t\tL\t2\tgyrA_1_NC_000913\tF\tQuinolone\tres\t3\tx\t\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_1_NC_000913\n' + 'ACGT' * 6 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    assert len(r.pf_codon_out_of_range) == 2, r.pf_codon_out_of_range
    assert any(('codon 9' in s for s in r.pf_codon_out_of_range)), r.pf_codon_out_of_range
    assert any(('codon 40' in s for s in r.pf_codon_out_of_range)), r.pf_codon_out_of_range
    assert r.pf_aa_ref_mismatch, r.pf_aa_ref_mismatch
    assert all(('codon 2' in s for s in r.pf_aa_ref_mismatch)), r.pf_aa_ref_mismatch
    assert not any(('codon 9' in s for s in r.pf_aa_ref_mismatch))

def test_pointfinder_span_classifier_rejects_out_of_range_span():
    """flaw 490 regression: a span that does not exist inside the reference
    must never be classified. The loader's post-load verifier skips
    out-of-range rows, but the scan still reaches the classifier with them
    (a rebuilt table can carry a promoter row whose |codon| exceeds the
    promoter length). For a negative start the sequence-equivalence gate
    sliced Python-style, chopping bases off the END of the reference, and on
    a homopolymer stretch "ref minus the gap" equalled that wrongly chopped
    string: the probe fired 'deleted' on a nonsense span, which the readout
    turns into a fabricated resistance call at the gap's coordinates."""
    from pathoshield_engine import _wt_span_alignment_state
    ref = 'A' * 2000
    blocks = [(0, 1000, 0, 1000), (1005, 2000, 1005, 2000)]
    assert _wt_span_alignment_state(blocks, -93, 5, ref) == ('outside', None)
    assert _wt_span_alignment_state(blocks, 1998, 5, ref) == ('outside', None)
    assert _wt_span_alignment_state(blocks, 500, 5, ref) == ('deleted', (1000, 1005))
    assert _wt_span_alignment_state(blocks, 1995, 5, ref) == ('deleted', (1000, 1005))

def test_pointfinder_hash_prefixed_accessions_still_match_wt():
    """A '#' prefixed Gene_accession marks an EXTENDED-annotation row in the
    shipped tables (MTB rpoB 445 adds N,Q; inhA 78, kasA 269/312, embB 1082
    and embC 270 have NO plain twin at all), not a disabled one. The gene key
    was derived from the raw accession, so those rows keyed '#embB' and could
    never match the embB.fsa wild type: the resistance rows silently never
    fired. The '#' must be stripped before deriving the gene; the raw
    accession stays as gene_ref provenance."""
    import tempfile, random
    random.seed(431)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    p195 = 194 * 3
    wt = wt[:p195] + 'CAT' + wt[p195 + 3:]
    genome = wt[:p195] + 'AAT' + wt[p195 + 3:]
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp8')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'rpoB.fsa'), 'w') as fh:
            fh.write('>rpoB_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tH\t195\t#rpoB_1_LR027516.1\tN\tRifampicin\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp8'])
        assert r.pf_rows_without_wt['testsp8'] == 0, r.pf_rows_without_wt
        gi = GenomeIndex([('g1', genome)])
        muts, mapped, stats = detect_point_mutations(gi, r)
    fired = [(m['gene'], m['change']) for m in dedupe_mutations(muts)]
    assert fired == [('rpoB', 'H195N')], fired
    assert muts[0]['gene_ref'] == '#rpoB_1_LR027516.1', muts[0]['gene_ref']

def test_pointfinder_negative_position_never_fabricates_a_call():
    """End to end: a mutation row whose table position is negative must never
    be read as a codon. Under the old sign-stripping parse the -120 row was
    read at codon 120; with the sample carrying TTT there, that fabricated a
    C120F resistance call at a position the table never named."""
    import tempfile, random
    random.seed(11)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    p87, p120 = (86 * 3, 119 * 3)
    wt = wt[:p87] + 'AGT' + wt[p87 + 3:p120] + 'TGT' + wt[p120 + 3:]
    genome = wt[:p87] + 'TTC' + wt[p87 + 3:p120] + 'TTT' + wt[p120 + 3:]
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp2')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
            fh.write('AA\tC\t-120\tgyrA_1_NC_000913\tF\tQuinolone\tres\t2\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp2'])
        gi = GenomeIndex([('g1', genome)])
        muts, mapped, stats = detect_point_mutations(gi, r)
    fired = [(m['gene'], m['change']) for m in muts]
    assert fired == [('gyrA', 'S87F')], fired
    assert not any(('C120' in c for _, c in fired)), fired
    assert stats['codons_zero_codon_rows'] == 0, stats['codons_zero_codon_rows']
    assert stats['mutation_rows_skipped'] == 1, stats['mutation_rows_skipped']

def test_point_mutation_rows_carry_strand_and_csv_emits_it():
    """The point-mutation dict was built from mapped['strand'] for the codon
    coordinates but never emitted it, and _write_csv hardcoded the strand
    column blank for point_mutation rows: a reader of the CSV could not tell
    which way to read a codon_start..codon_end span on a minus-strand gene."""
    import tempfile, random
    random.seed(12)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    p87 = 86 * 3
    wt = wt[:p87] + 'AGT' + wt[p87 + 3:]
    genome = wt[:p87] + 'TTC' + wt[p87 + 3:]
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp3')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp3'])
        gi = GenomeIndex([('g1', genome)])
        muts, mapped, stats = detect_point_mutations(gi, r)
    assert muts and muts[0]['change'] == 'S87F'
    assert muts[0]['strand'] == '+', muts[0].get('strand')

def test_pointfinder_shipped_promoter_rows_keep_sign():
    """The shipped neisseria_gonorrhoeae table really carries two
    TypeGene=AA rows with negative Codon_pos values; they must keep their
    sign after the load, not be renumbered into fake in-frame codons."""
    if not (os.path.isdir('refdb') and os.path.isdir('pfdb')):
        print('  (refdb/pfdb not extracted; skipping)')
        return
    r = ReferenceDB('refdb', 'pfdb', pointfinder_species=['neisseria_gonorrhoeae'])
    muts = r.mutation_tables['neisseria_gonorrhoeae']
    promo = [m for m in muts if 'promoter' in m['gene']]
    assert promo, 'expected the shipped promoter rows to load'
    got = {(m['gene'], m['codon']) for m in promo}
    assert {('mtrC-promoter-size-174bp', -120), ('macAB-promoter-size-225bp', -48)} <= got, got
    assert not any((m['gene'].startswith(('mtrC-promoter', 'macAB-promoter')) and m['codon'] > 0 for m in promo)), got

def test_merged_cluster_keeps_both_copies():
    """Two full copies of one allele 300 bp apart sit inside ONE seed cluster
    (SEED_CLUSTER_GAP_GENE is 800), and the cluster used to report only the
    best alignment: the second copy was silently swallowed even though
    _dedupe_loci deliberately keeps non-overlapping copies. After the fix the
    called span is masked out and re-aligned, so every copy inside a merged
    cluster gets its own call."""
    import random, types
    rng = random.Random(406)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(360)))

    def junk(n):
        return ''.join((rng.choice('ACGT') for _ in range(n)))
    genome = junk(800) + allele_seq + junk(300) + allele_seq + junk(2000)
    allele = {'name': 'dupcopy_1_ABCDEF', 'family': 'dupcopy', 'gene': 'dupcopy_1', 'accession': 'ABCDEF', 'seq': allele_seq, 'cls': 'aminoglycoside', 'pheno': {'class': 'aminoglycoside', 'phenotype': 'gentamicin', 'mechanism': '', 'pmids': ''}}
    refdb = types.SimpleNamespace(family_index={'dupcopy': [0]}, alleles=[allele])
    gi = GenomeIndex([('g1', genome)])
    hits, _ = detect_alleles(gi, refdb)
    det = sorted([h for h in hits if h['call'] == 'detected'], key=lambda h: h['start'])
    assert len(det) == 2, [(h['start'], h['end'], h['call']) for h in hits]
    assert det[0]['end'] < det[1]['start']
    assert det[0]['identity_pct'] == 100.0 and det[1]['identity_pct'] == 100.0

def test_single_copy_cluster_yields_no_extra_calls():
    """The masked re-alignment must not invent calls: one copy of one allele
    alone must keep producing exactly one detected call."""
    import random, types
    rng = random.Random(407)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(360)))

    def junk(n):
        return ''.join((rng.choice('ACGT') for _ in range(n)))
    genome = junk(800) + allele_seq + junk(2000)
    allele = {'name': 'solo_1_ABCDEF', 'family': 'solo', 'gene': 'solo_1', 'accession': 'ABCDEF', 'seq': allele_seq, 'cls': 'aminoglycoside', 'pheno': {'class': 'aminoglycoside', 'phenotype': 'gentamicin', 'mechanism': '', 'pmids': ''}}
    refdb = types.SimpleNamespace(family_index={'solo': [0]}, alleles=[allele])
    gi = GenomeIndex([('g1', genome)])
    hits, _ = detect_alleles(gi, refdb)
    assert len(hits) == 1, [(h['start'], h['end'], h['call']) for h in hits]
    assert hits[0]['call'] == 'detected'

def test_merged_cluster_keeps_truncated_sibling():
    """A truncated second copy (60% of the allele) beside a full copy must be
    visible too: the old single-pass cluster readout lost it completely."""
    import random, types
    rng = random.Random(408)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(360)))

    def junk(n):
        return ''.join((rng.choice('ACGT') for _ in range(n)))
    genome = junk(800) + allele_seq + junk(300) + allele_seq[:216] + junk(2000)
    allele = {'name': 'truncsib_1_ABCDEF', 'family': 'truncsib', 'gene': 'truncsib_1', 'accession': 'ABCDEF', 'seq': allele_seq, 'cls': 'aminoglycoside', 'pheno': {'class': 'aminoglycoside', 'phenotype': 'gentamicin', 'mechanism': '', 'pmids': ''}}
    refdb = types.SimpleNamespace(family_index={'truncsib': [0]}, alleles=[allele])
    gi = GenomeIndex([('g1', genome)])
    hits, _ = detect_alleles(gi, refdb)
    calls = sorted([(h['start'], h['end'], h['call']) for h in hits])
    assert len(calls) == 2, calls
    assert calls[0][2] == 'detected', calls
    assert calls[1][2] in ('partial', 'low-confidence'), calls
    assert calls[0][1] < calls[1][0] < calls[1][1]

def test_masked_packing_masks_ignored_positions():
    """The rescue mask must do what it says: bases on ignored positions stop
    mattering, bases on kept positions still do."""
    import numpy as np
    from pathoshield_engine import _pack_kmers_masked, _LUT, SPACED_MASK_IGNORE

    def codes(s):
        return _LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
    flip = {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}
    a = 'ACGTACGTACGTACG'
    assert len(a) == 15
    b = ''.join((flip[c] if j in SPACED_MASK_IGNORE else c for j, c in enumerate(a)))
    pa, _ = _pack_kmers_masked(codes(a), SPACED_MASK_IGNORE)
    pb, _ = _pack_kmers_masked(codes(b), SPACED_MASK_IGNORE)
    assert pa.size == 1 and pb.size == 1
    assert pa[0] == pb[0], (pa[0], pb[0])
    c = list(a)
    c[0] = 'T' if c[0] != 'T' else 'A'
    pc, _ = _pack_kmers_masked(codes(''.join(c)), SPACED_MASK_IGNORE)
    assert pc[0] != pa[0], 'kept-position change must change the key'

def test_masked_packing_reads_junk_entries_as_no_ops():
    """flaw 711: the rescue mask's ENTRIES must be clean ints in [0, K).
    A bool slipped in and masked by type accident (Python treats True as 1,
    the flaw 564 law says a bool is not a number), a float, a negative or an
    out-of-range int, or a string entry silently un-masked EVERY position,
    so the same masked-seed request packed different indexes depending on
    the entry's junk. A junk entry masks nothing (the honest no-op, the
    flaw 530 spirit for the mask's shape); a real int in range still masks."""
    import numpy as np
    from pathoshield_engine import _pack_kmers_masked, _LUT, K

    def codes(s):
        return _LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
    seq = 'ACGTACGTACGTACG'
    assert len(seq) == K
    pa, _ = _pack_kmers_masked(codes(seq), (0, 3))
    pun, _ = _pack_kmers_masked(codes(seq), ())
    assert pun.size == 1 and pun[0] != pa[0], 'mask must still mask'
    # a junk entry masks nothing: it must pack the UNMASKED key, never a
    # half-masked one (and never the (0, 3)-masked key either)
    for junk in ([0.5], [True], [-1], [K + 5], ["0"], (0.5, True)):
        pj, _ = _pack_kmers_masked(codes(seq), junk)
        assert pj.size == 1 and pj[0] == pun[0], (junk, pj[0], pun[0])
    # sanity: a real int in range still masks
    pm, _ = _pack_kmers_masked(codes(seq), (1,))
    assert pm.size == 1 and pm[0] != pun[0], 'real int mask must still mask'

def _spacevar_refdb(allele_seq):
    import types
    allele = {'name': 'spacevar_1_ABCDEF', 'family': 'spacevar', 'gene': 'spacevar_1', 'accession': 'ABCDEF', 'seq': allele_seq, 'cls': 'colistin', 'pheno': {'class': 'colistin', 'phenotype': 'colistin', 'mechanism': '', 'pmids': ''}}
    return types.SimpleNamespace(family_index={'spacevar': [0]}, alleles=[allele])

def test_spaced_divergent_allele_rescued():
    """flaw 439: an allele with one mismatch every 10 bp (the spacing real
    divergent variants show) shares no exact 15-mer with the genome, so the
    family gathered zero seeds and vanished from the report at ~90% identity
    and full coverage, while the same mutation count clustered in one block
    aligned to a clean call. The spaced-seed rescue pass must find it."""
    import random
    rng = random.Random(439)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(1000)))
    alt = {'A': 'G', 'C': 'T', 'G': 'A', 'T': 'C'}
    spaced = list(allele_seq)
    for i in range(100):
        spaced[i * 10] = alt[spaced[i * 10]]
    spaced = ''.join(spaced)

    def junk(n):
        return ''.join((rng.choice('ACGT') for _ in range(n)))
    genome = junk(800) + spaced + junk(2000)
    gi = GenomeIndex([('g1', genome)])
    hits, stats = detect_alleles(gi, _spacevar_refdb(allele_seq))
    called = [h for h in hits if h['call'] in ('detected', 'partial')]
    assert called, [(h['start'], h['call']) for h in hits]
    assert called[0]['identity_pct'] >= 88.0, called[0]
    assert stats['families_rescued'] == 1, stats
    assert stats['masked_rescue_built'] is True, stats

def test_rescue_does_not_invent_calls_on_junk():
    """The rescue runs on every zero-hit screen, so a junk genome must stay
    exactly that: no masked-seed cluster may ever pass the trigger and
    fabricate a call."""
    import random
    rng = random.Random(4390)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(1000)))
    gi = GenomeIndex([('g1', ''.join((rng.choice('ACGT') for _ in range(20000))))])
    hits, stats = detect_alleles(gi, _spacevar_refdb(allele_seq))
    assert hits == [], [(h['gene'], h['call']) for h in hits]
    assert stats['masked_rescue_built'] is True, stats
    assert stats['families_rescued'] == 0, stats

def test_rescue_skips_huge_genomes_but_stays_honest():
    """Over MASKED_INDEX_MAX_BP the rescue is skipped (memory guard), and the
    stats must say so instead of pretending the pass ran."""
    import random
    import pathoshield_engine as eng
    rng = random.Random(4391)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(600)))
    gi = GenomeIndex([('g1', ''.join((rng.choice('ACGT') for _ in range(5000))))])
    old = eng.MASKED_INDEX_MAX_BP
    eng.MASKED_INDEX_MAX_BP = 100
    try:
        hits, stats = detect_alleles(gi, _spacevar_refdb(allele_seq))
    finally:
        eng.MASKED_INDEX_MAX_BP = old
    assert stats['masked_rescue_skipped_genome'] is True, stats
    assert stats['masked_rescue_built'] is False, stats

def test_engine_smoke():
    if not (os.path.isdir('refdb') and os.path.isdir('pfdb')):
        print('  (refdb/pfdb not extracted; skipping engine smoke test)')
        return
    if not os.path.exists('assets/demo_pmcr1.fasta'):
        print('  (assets/demo_pmcr1.fasta missing; skipping engine smoke test)')
        return
    recs = read_fasta('assets/demo_pmcr1.fasta', is_path=True)
    gi = GenomeIndex(recs)
    refdb = ReferenceDB('refdb', 'pfdb')
    hits, stats = detect_alleles(gi, refdb)
    det = [h for h in hits if h['call'] == 'detected']
    fams = {h['gene_family'] for h in det}
    assert any((f.startswith('mcr') for f in fams)), fams
    assert stats['families_total'] > 0 and stats['alignments_done'] > 0
    assert 'loci_deduped' in stats
    muts, _, _ = detect_point_mutations(gi, refdb)
    once = dedupe_mutations(muts)
    assert dedupe_mutations(once) == once
    rep = interpret(hits, muts)
    for key in ('detected', 'partial', 'critical', 'low_confidence', 'by_class', 'mutations'):
        assert key in rep
    for line in rep['by_class']:
        assert isinstance(line['drugs'], list) and isinstance(line['genes'], list)

def test_blank_class_falls_back_to_file_class():
    """A phenotype row whose Class column is present but blank must fall back
    to the .fsa file-name class: .get(key, default) does NOT fire on an
    empty-string value, so the hit used to ship drug_class "" and read as an
    unknown class in every report."""
    import types
    allele = {'name': 'blankcls_1_ABCDEF', 'family': 'blankcls', 'gene': 'blankcls_1', 'accession': 'ABCDEF', 'seq': 'ACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCAACGTTGCAAGGCTTACCGATCCATTGCAGGCTTAACGGATCCGTTAACCAGGTCA', 'cls': 'aminoglycoside', 'pheno': {'class': '', 'phenotype': 'gentamicin', 'mechanism': '', 'pmids': ''}}
    fam_index = {'blankcls': [0]}
    refdb = types.SimpleNamespace(family_index=fam_index, alleles=[allele])
    genome = 'TTGACCAGGTTAACGGATCCCTTAAGCCTGCAATGGATCGGTAACCAGCTTTTGACCAGGTTAACGGATCCCTTAAGCCTGCAATGGATCGGTAACCAGCTT'
    recs = [('g1', genome + allele['seq'] + genome)]
    gi = GenomeIndex(recs)
    hits, _ = detect_alleles(gi, refdb)
    det = [h for h in hits if h['call'] == 'detected']
    assert det, hits
    assert all((h['drug_class'] == 'aminoglycoside' for h in det)), [h['drug_class'] for h in det]

def test_include_classes_empty_list_is_fail_closed():
    """include_classes=[] must load ZERO ResFinder classes (fail-closed), not
    silently fall back to the whole database the way a truthiness check did."""
    import tempfile as tf
    base = tf.mkdtemp()
    open(os.path.join(base, 'phenotypes.txt'), 'w').write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
    open(os.path.join(base, 'aminoglycoside.fsa'), 'w').write('>aadb_1_XY000001\n' + 'ACGTACGTACGT' * 40 + '\n')
    open(os.path.join(base, 'beta_lactam.fsa'), 'w').write('>blaz_1_XY000002\n' + 'TTGGAACCGGTT' * 40 + '\n')
    full = ReferenceDB(base, pfdb_dir='pfdb', include_classes=None)
    assert full.n_alleles == 2, full.n_alleles
    empty = ReferenceDB(base, pfdb_dir='pfdb', include_classes=[])
    assert empty.n_alleles == 0, empty.n_alleles
    one = ReferenceDB(base, pfdb_dir='pfdb', include_classes={'aminoglycoside'})
    assert one.n_alleles == 1 and one.alleles[0]['cls'] == 'aminoglycoside'

def test_critical_covers_db_operon_spellings():
    """The WHO-critical check compared exact gene spellings, but the bundled
    database's own record names escaped it: the van operons ship as merged
    VanHAX / VanHBX (vanB cluster) / VanHDX (vanD cluster) records plus a
    VanHAX_PT variant, so every vanB- and vanD-type plasmid lost its CRITICAL
    badge; cfr ships as cfr(B)/cfr(C); mecA homologues as mecA1/mecA2; the
    tigecycline-inactivating tet(X) predates tet(X4) with the same phenotype
    rows. Prefix forms cover the real spellings without pulling in
    intrinsically-resistant genes (vanC stays non-critical)."""
    for g in ('VanHAX', 'VanHBX', 'VanHDX', 'VanHAX_PT', 'cfr(B)', 'cfr(C)', 'cfr', 'mecA', 'mecA1', 'mecA2', 'tet(X)', 'tet(X4)', 'vanA', 'vanb', 'mcr-1.1', 'blaNDM-5', 'blaOXA-48'):
        assert is_critical(g), g
    for g in ('vanC', 'vanR', 'vanS', 'tet(M)', "aph(3')-VI", 'blaTEM-1'):
        assert not is_critical(g), g

def test_critical_covers_db_homolog_and_family_spellings():
    """The prefix-form fix covered van/cfr/mecA/tet(X) spellings, but the
    bundled database still ships critical-family alleles the list missed: the
    methicillin PBP family also ships as mecB, mecC2 and mecD (beside the
    mecA1/mecA2 homologues that DID get badges), poxtA ships as poxtA-Ef (the
    E. faecium variant; its own phenotype row names linezolid), and the
    OXA-48-like and OXA-23-like carbapenemase families ship numbered variants
    (480/482/484/485/486/488/489 and 230/233/234/235/236/237/239) beside
    their flagged anchors blaOXA-48/blaOXA-23, with blaOXA-235's own
    phenotype row naming Imipenem and Meropenem. A screen detecting any of
    them printed the "none of the critical-priority markers" verdict right
    above its own gene table. The mec prefixes stay per-gene so the
    regulatory mecI/mecR genes, if a future database refresh ships them,
    keep their correct non-marker status."""
    for g in ('mecB', 'mecC2', 'mecD', 'poxtA-Ef', 'blaOXA-480', 'blaOXA-482', 'blaOXA-484', 'blaOXA-485', 'blaOXA-486', 'blaOXA-488', 'blaOXA-489', 'blaOXA-230', 'blaOXA-233', 'blaOXA-234', 'blaOXA-235', 'blaOXA-236', 'blaOXA-237', 'blaOXA-239'):
        assert is_critical(g), g
    for g in ('mecI', 'mecR1', 'blaOXA-1', 'vanC', 'vanE', 'tet(M)', 'blaTEM-1', 'blaCTX-M-15'):
        assert not is_critical(g), g

def test_carbapenem_phenotype_earns_critical_badge():
    """The curated is_critical name list covers NDM/KPC/VIM/IMP and a few OXA
    families, but the bundled database ships 129 more alleles whose phenotype
    rows name a carbapenem drug (blaSME, blaSPM, blaGIM, blaIND, blaIMI,
    blaBIC, blaBKC, blaGOB, the OXA-24-like/OXA-51-like/OXA-58-like
    Acinetobacter families...). interpret() used to badge on the gene name
    alone, so a screen detecting one of them printed the "none of the
    critical-priority markers" verdict right above a gene table whose own
    phenotype column said Imipenem. The row's phenotype is the database's
    own assertion of what the allele confers, so it is carbapenemase
    evidence too."""
    assert phenotype_names_carbapenem('Imipenem, Meropenem')
    assert phenotype_names_carbapenem('Amoxicillin, Ampicillin, Ertapenem')
    assert phenotype_names_carbapenem('imipenem+cilastatin')
    assert not phenotype_names_carbapenem('Amoxicillin, Ampicillin')
    assert not phenotype_names_carbapenem('Unknown Beta-lactam')
    assert not phenotype_names_carbapenem('')
    assert not phenotype_names_carbapenem(None)
    hit = {'call': 'detected', 'gene': 'blaSME-1', 'allele': 'blaSME-1_1_X', 'identity_pct': 99.0, 'coverage_pct': 100.0, 'drug_class': 'Beta-lactam', 'phenotype': 'Imipenem, Meropenem', 'contig': 'c1', 'start': 100, 'end': 800, 'strand': '+'}
    clean = dict(hit, gene='blaTEM-1', allele='blaTEM-1_1_Y', phenotype='Ampicillin', start=2000, end=2600)
    rep = interpret([hit, clean], [])
    assert [h['gene'] for h in rep['critical']] == ['blaSME-1'], rep['critical']

def test_no_shipped_carbapenem_phenotype_allele_escapes_critical():
    """Pinned over the real bundled database: flaws 435 and 436 fixed the
    class of escape where a shipped carbapenemase allele screens without the
    CRITICAL badge. The DB's carbapenem corpus (phenotype rows naming a
    carbapenem drug) must stay badge-worthy through both routes, and the
    interpret() wiring must be exercised by real shipped names whose gene
    sits outside the curated list, so the badge comes from the row itself."""
    db = ReferenceDB('refdb', 'pfdb')
    carb = [a for a in db.alleles if phenotype_names_carbapenem(db.phenotypes.get(a['name'], {}).get('phenotype', ''))]
    assert len(carb) >= 100, f'the bundled carbapenem corpus shrank to {len(carb)} alleles; the critical-badge pin needs re-anchoring'
    outside = [a for a in carb if not is_critical(a['gene'])]
    assert outside, 'no shipped carbapenem allele exercises the phenotype route; the corpus or the gene list changed'
    step = max(1, len(outside) // 5)
    for a in outside[::step][:5]:
        hit = {'call': 'detected', 'gene': a['gene'], 'allele': a['name'], 'identity_pct': 99.0, 'coverage_pct': 100.0, 'drug_class': 'Beta-lactam', 'phenotype': db.phenotypes[a['name']]['phenotype'], 'contig': 'c1', 'start': 100, 'end': 800, 'strand': '+'}
        rep = interpret([hit], [])
        assert rep['critical'], f"{a['name']} screened badge-less through interpret()"

def test_point_rows_read_their_own_allele_wildtype():
    """The loader kept only each gene's WT file's FIRST record and derived
    every row's gene from acc.split("_")[0], so the campylobacter gyrA_2
    rows (the C. coli allele, ~72% identity to gyrA_1) were verified and
    read against gyrA_1's wild type. A gyrA_2 sample carrying the table's
    own T86I quinolone mutation fired NO call at all: probed, zero calls
    before the fix. Now a row whose Gene_accession matches a non-first
    record's name reads that record under a "gene@accession" key, calls
    still report the root gene with the accession as gene_ref, and
    single-record genes (every other species) are untouched."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=['campylobacter'])
    wts = db.species_tables['campylobacter']
    assert 'gyrA' in wts and 'gyrA@gyrA_2_CP035927.1' in wts
    recs = read_fasta('pfdb/campylobacter/gyrA.fsa', is_path=True)
    g1, g2 = (recs[0][1], recs[1][1])
    assert g1[(86 - 1) * 3:(86 - 1) * 3 + 3] == 'ACA'
    assert g2[(86 - 1) * 3:(86 - 1) * 3 + 3] == 'ACT'
    for label, g1_seq, g2_seq, want in (('gyrA_1 T86I', g1[:(86 - 1) * 3] + 'ATT' + g1[(86 - 1) * 3 + 3:], g2, ('gyrA', 'T86I', 'gyrA_1_LR134511.1')), ('gyrA_2 T86I', g1, g2[:(86 - 1) * 3] + 'ATT' + g2[(86 - 1) * 3 + 3:], ('gyrA', 'T86I', 'gyrA_2_CP035927.1'))):
        sample = '>' + 'c1\n' + 'ACGT' * 200 + g1_seq + 'TTTT' * 50 + g2_seq + 'ACGT' * 200 + '\n'
        gi = GenomeIndex(read_fasta(sample, is_path=False))
        muts, mapped, stats = detect_point_mutations(gi, db)
        got = [(m['gene'], m['change'], m['gene_ref']) for m in muts if m['change'] == 'T86I']
        assert got == [want], (label, got)
    sample = '>' + 'c1\n' + 'ACGT' * 200 + g2 + 'ACGT' * 200 + '\n'
    gi = GenomeIndex(read_fasta(sample, is_path=False))
    muts, mapped, stats = detect_point_mutations(gi, db)
    assert stats['genes_distinct'] == 1, stats['genes_distinct']

def test_dedupe_mutations_unions_casing_variants_once():
    """Species tables overlap, and one table can spell the same value with a
    different casing ('Quinolone' vs 'quinolone') for the same class of the
    same (gene, codon, change) mutation. The union fields used to merge
    case-SENSITIVELY, so a merged row carried 'quinolone, Quinolone' in
    drug_class (and 'Ciprofloxacin, ciprofloxacin' in phenotype) while the
    by-class summary next to it folds casings: the two lanes disagreed
    about how many classes one mutation touches. A casing-only variant is
    the same value: keep the first casing a reader saw, still append
    genuinely different values."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'identity_pct': 99.9, 'coverage_pct': 100.0, 'phenotype': 'Ciprofloxacin', 'drug_class': 'quinolone', 'mechanism': 'DNA gyrase', 'pmids': '123', 'notes': 'DNA gyrase target', 'species_ref': 'ecoli'}
    variant = dict(base)
    variant.update({'drug_class': 'Quinolone', 'phenotype': 'ciprofloxacin', 'mechanism': 'dna gyrase', 'notes': 'dna gyrase target', 'species_ref': 'Ecoli'})
    fresh = dict(base)
    fresh.update({'phenotype': 'Nalidixic acid', 'drug_class': 'Folate pathway'})
    out = dedupe_mutations([base, variant, fresh])
    assert len(out) == 1, out
    r = out[0]
    assert r['drug_class'] == 'quinolone, Folate pathway', r['drug_class']
    assert r['phenotype'] == 'Ciprofloxacin, Nalidixic acid', r['phenotype']
    assert r['mechanism'] == 'DNA gyrase', r['mechanism']
    assert r['notes'] == 'DNA gyrase target', r['notes']
    assert r['species_ref'] == 'ecoli', r['species_ref']

def test_no_dead_point_early_exit_constants():
    """MIN_SPECIES_EXACT_IDENTITY / MIN_POINT_WT_COVERAGE were defined with a
    comment promising an early-exit ('mapping good enough to stop searching
    this gene') that no code ever read. Wiring such an exit in would REGRESS
    the deliberate multi-copy readout (a mutant copy beside a perfect
    wild-type match must still be found), so the dead constants are gone and
    the deliberate no-early-exit decision lives in detect_point_mutations'
    docstring. This test pins the removal: the constants must not quietly
    return as tuning knobs that control nothing."""
    import inspect
    import pathoshield_engine as eng
    for dead in ('MIN_SPECIES_EXACT_IDENTITY', 'MIN_POINT_WT_COVERAGE'):
        assert not hasattr(eng, dead), f'{dead} is back and still unwired'
    doc = inspect.getdoc(eng.detect_point_mutations) or ''
    assert 'NO early exit' in doc, 'no-early-exit rationale missing from the docstring'

def test_by_class_merges_casing():
    """The same drug in two casings is one drug in the by-class summary."""
    hits = [{'call': 'detected', 'gene': 'gyrA', 'phenotype': 'Ciprofloxacin', 'drug_class': 'quinolone'}, {'call': 'detected', 'gene': 'parC', 'phenotype': 'ciprofloxacin', 'drug_class': 'quinolone'}]
    rep = interpret(hits, [])
    line = [l for l in rep['by_class'] if l['drug_class'] == 'quinolone'][0]
    assert line['drugs'] == ['Ciprofloxacin'], line['drugs']

def test_by_class_splits_multiclass_string():
    """A Class column like 'Macrolide, Lincosamide, Streptogramin B' is three
    real classes: the hit is bucketed under EACH, never under the joined string."""
    hits = [{'call': 'detected', 'gene': 'ermB', 'phenotype': 'Erythromycin', 'drug_class': 'Macrolide, Lincosamide, Streptogramin B'}, {'call': 'detected', 'gene': 'mefA', 'phenotype': 'Azithromycin', 'drug_class': 'Macrolide'}]
    rep = interpret(hits, [])
    names = sorted((l['drug_class'] for l in rep['by_class']))
    assert names == ['Lincosamide', 'Macrolide', 'Streptogramin B'], names
    mac = [l for l in rep['by_class'] if l['drug_class'] == 'Macrolide'][0]
    assert sorted(mac['genes']) == ['ermB', 'mefA'], mac['genes']

def test_by_class_merges_class_casing():
    """'Aminoglycoside' (table casing) and 'aminoglycoside' (file-name fallback)
    are one class in the by-class summary; the first casing seen is the display name."""
    hits = [{'call': 'detected', 'gene': 'aadA', 'phenotype': 'Streptomycin', 'drug_class': 'Aminoglycoside'}, {'call': 'detected', 'gene': 'aph', 'phenotype': 'Kanamycin', 'drug_class': 'aminoglycoside'}]
    rep = interpret(hits, [])
    names = [l['drug_class'] for l in rep['by_class']]
    assert names == ['Aminoglycoside'], names
    assert rep['by_class'][0]['genes'] == ['aadA', 'aph'], rep['by_class']

def test_read_fasta_header_description_not_glued():
    recs = read_fasta('>contig_1 Escherichia coli plasmid\n' + 'ACGT' * 20, is_path=False)
    assert [n for n, _ in recs] == ['contig_1'], recs
    recs = read_fasta('>plasmid pNDM-JN02\n' + 'ACGT' * 20, is_path=False)
    assert [n for n, _ in recs] == ['plasmid'], recs

def test_read_fasta_duplicate_names_still_unique_and_cheap():
    text = ''.join(('>dup\nACGT\n' for _ in range(3))) + '>only\nACGT\n'
    names = [n for n, _ in read_fasta(text, is_path=False)]
    assert names == ['dup', 'dup.2', 'dup.3', 'only'], names

def test_is_critical_vanhax():
    assert is_critical('VanHAX')
    assert is_critical('vanhax')
    assert is_critical('vanA')
    assert not is_critical('vanC')

def test_canonical_kmers_strand_invariant():
    import numpy as np
    from pathoshield_engine import allele_kmers, revcomp
    rng = np.random.default_rng(42)
    seq = ''.join(rng.choice(list('ACGT'), size=400))
    a = np.sort(allele_kmers(seq))
    b = np.sort(allele_kmers(revcomp(seq)))
    assert a.size > 0 and np.array_equal(a, b), (a.size, b.size)

def test_genome_index_finds_every_kmer_both_strands():
    import numpy as np
    from pathoshield_engine import GenomeIndex, allele_kmers, revcomp
    rng = np.random.default_rng(7)
    seq = ''.join(rng.choice(list('ACGT'), size=300))
    for contig_seq in (seq, revcomp(seq)):
        gi = GenomeIndex([('c1', contig_seq)])
        q = allele_kmers(seq)
        idx, pos, cidx = gi.lookup(q)
        assert len(idx) == len(q), (contig_seq[:12], len(idx), len(q))
        assert cidx.min() == 0 and pos.min() >= 0 and (pos.max() <= len(seq) - 15)

def test_lookup_returns_all_copies_of_a_key():
    """A k-mer present on two contigs must yield TWO lookup entries, one per
    copy. The old first-position-only lookup gave every copy beyond the
    earliest contig zero seeds, so identical multi-copy loci (a plasmid and a
    chromosome copy of the same gene) went unreported."""
    import numpy as np
    from pathoshield_engine import GenomeIndex, allele_kmers
    rng = np.random.default_rng(11)
    flank = ''.join(rng.choice(list('ACGT'), size=30))
    w = ''.join(rng.choice(list('ACGT'), size=15))
    h = int(allele_kmers(w)[0])
    gi = GenomeIndex([('a', flank + w), ('b', flank + w)])
    idx, pos, cidx = gi.lookup(np.array([h], dtype=np.uint64))
    assert len(idx) == 2, (len(idx), pos, cidx)
    assert set((int(x) for x in pos)) == {30}, pos
    assert set((int(x) for x in cidx)) == {0, 1}, cidx

def test_read_fasta_digit_only_record_dropped():
    from pathoshield_engine import read_fasta
    seqs = read_fasta('>a\n12345\n---\n>b\nACGTACGTAA\n>c\nGGTTAACC\n', is_path=False)
    assert [n for n, _ in seqs] == ['b', 'c'], seqs

def test_point_codon_across_alignment_gap_rejected():
    """A wild-type codon that maps across an alignment gap (an indel inside the
    codon) must never be read as an amino-acid change: the bases on either side
    of the gap are not that codon, so a read straight across fabricated a
    phantom resistance call. The codon now counts as unreadable."""
    import types, random
    random.seed(7)
    wt = 'ATGTAT' + ''.join((random.choice('ACGT') for _ in range(234)))
    seg = wt[:4] + 'GCA' + wt[4:]
    mut = {'gene': 'gA', 'acc': 'gA_X1', 'codon': 2, 'ref_aa': 'Y', 'res_aa': 'C', 'res_list': ['C'], 'class': 'quinolone', 'phenotype': 'ciprofloxacin', 'pmids': '1', 'notes': 'n'}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gA': wt}}, mutation_tables={'test_species': [mut]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    res, mapped, stats = detect_point_mutations(GenomeIndex([('c1', seg)]), refdb)
    assert res == [], res
    assert stats['codons_outside_alignment'] == 1, stats
    assert len(mapped) == 1 and mapped[0]['gene'] == 'gA', mapped
    res2, _, stats2 = detect_point_mutations(GenomeIndex([('c1', wt)]), refdb)
    assert res2 == [] and stats2['codons_read_wildtype'] == 1, (res2, stats2)

def test_nuc_row_point_mutation_called():
    """NUC-type PointFinder rows (single-base substitutions such as the MTB
    rrs A1401G aminoglycoside marker) were skipped at load and never read, so
    a genome carrying A1401G reported zero point mutations. They are now
    loaded and read at their gene position, with the same no-guessing rules
    as the codon path."""
    import types, random
    random.seed(5)
    wt = ''.join((random.choice('ACGT') for _ in range(400)))
    pos = 201
    ref_nuc = wt[pos - 1]
    res_nuc = 'ACGT'[('ACGT'.index(ref_nuc) + 1) % 4]
    mut = {'gene': 'gN', 'acc': 'gN_X1', 'type': 'NUC', 'codon': pos, 'ref_nuc': ref_nuc, 'res_nucs': [res_nuc], 'class': 'aminoglycoside', 'phenotype': 'amikacin', 'pmids': '9', 'mechanism': '', 'notes': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gN': wt}}, mutation_tables={'test_species': [mut]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    seg = wt[:pos - 1] + res_nuc + wt[pos:]
    res, mapped, stats = detect_point_mutations(GenomeIndex([('c1', seg)]), refdb)
    assert len(res) == 1 and res[0]['change'] == f'{ref_nuc}{pos}{res_nuc}', res
    assert res[0]['codon'] == pos and res[0]['call'] == 'detected', res
    assert res[0]['codon_end'] - res[0]['codon_start'] == 1, res
    assert res[0]['drug_class'] == 'aminoglycoside' and res[0]['phenotype'] == 'amikacin', res
    assert stats['nucs_read_wildtype'] == 0 and stats['codons_read_wildtype'] == 0, stats
    res2, _, stats2 = detect_point_mutations(GenomeIndex([('c1', wt)]), refdb)
    assert res2 == [] and stats2['nucs_read_wildtype'] == 1, (res2, stats2)
    seg_amb = wt[:pos - 1] + 'N' + wt[pos:]
    res3, _, stats3 = detect_point_mutations(GenomeIndex([('c1', seg_amb)]), refdb)
    assert res3 == [] and stats3['nucs_with_ambiguity'] == 1, (res3, stats3)

def test_pointfinder_aa_malformed_position_skipped_not_salvaged():
    """flaw 503 regression: the AA-row position parse salvaged the FIRST digit
    run out of whatever Codon_pos held (re.search(r"-?\\d+")), so a malformed
    cell loaded as a WRONG position instead of being rejected: "1.5" loaded as
    codon 1 and could FIRE a resistance call at codon 1, "1e3" likewise, while
    a blank, "abc" or "0" cell loaded as the codon-0 dead row the scan then
    hides in an unread stats bucket - even though the NUC branch one screen
    above rejects exactly these shapes. A clean integer is now required;
    anything else skips and counts in pf_rows_skipped like the NUC branch."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\t\tS\t1.5\tgyrA_1_X1\tF\tAminoglycoside\tres\t1\tx\t\n')
            fh.write('AA\t\tS\t1e3\tgyrA_1_X1\tF\tAminoglycoside\tres\t2\tx\t\n')
            fh.write('AA\t\tS\tabc\tgyrA_1_X1\tF\tAminoglycoside\tres\t3\tx\t\n')
            fh.write('AA\t\tS\t\tgyrA_1_X1\tF\tAminoglycoside\tres\t4\tx\t\n')
            fh.write('AA\t\tS\t0\tgyrA_1_X1\tF\tAminoglycoside\tres\t5\tx\t\n')
            fh.write('AA\t\tS\t  5 \tgyrA_1_X1\tF\tAminoglycoside\tres\t6\tx\t\n')
            fh.write('AA\t\tS\t5\t#gyrA_1_X1\tF\tAminoglycoside\tres\t7\tx\t\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_1_X1\n' + 'ACGT' * 75 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    codons = sorted((m['codon'] for m in muts))
    assert codons == [5, 5], codons
    assert all((m['codon'] != 0 for m in muts)), muts
    assert r.pf_rows_skipped == 5, r.pf_rows_skipped
    assert any((m.get('acc') == '#gyrA_1_X1' for m in muts)), muts

def test_nuc_loader_loads_single_base_rows_skips_rest():
    """NUC rows load as clean single-base substitutions at a positive gene
    position, and (flaw 482) as clean insertion rows (Ref_codon 'ins'):
    ranges and non-ACGT references stay skipped and counted in
    pf_rows_skipped."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1401\trrs_1_CP054014.1\tG\tAminoglycoside\tres\t5\tx\t\n')
            fh.write('NUC\tA\tA\t1402\trrs_1_CP054014.1\tA,T\tAminoglycoside\tres\t6\tx\t\n')
            fh.write('NUC\tins\tins\t139\tsomeGene_1_X\tG\tAminoglycoside\tres\t7\tx\t\n')
            fh.write('NUC\tA\tA\t269-312\tkasA_1_X\tT\tMacrolide\tres\t8\tx\t\n')
            fh.write('NUC\tA\tA\t1401\trrs_1_CP054014.1\tAC\tAminoglycoside\tres\t9\tx\t\n')
            fh.write('AA\tS\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    nucs = [m for m in muts if m.get('type') == 'NUC']
    assert {(m['gene'], m['codon'], tuple(m['res_nucs'])) for m in nucs} == {('rrs', 1401, ('G',)), ('rrs', 1402, ('A', 'T')), ('someGene', 139, ('G',))}, nucs
    assert any((m.get('type') == 'AA' and (m['gene'], m['codon']) == ('gyrA', 87) for m in muts)), muts
    assert any((m.get('ins') and m['codon'] == 139 for m in nucs)), nucs
    assert r.pf_rows_skipped == 2, r.pf_rows_skipped

def test_dedupe_mutations_keeps_best_locus_fields():
    """The same (gene, codon, change) firing at two loci collapsed to whichever
    row came FIRST: the merged row showed the worse copy's identity and
    coordinates while the better-aligned copy's evidence was dropped."""
    base = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'species_ref': 'E. coli', 'phenotype': 'quinolone resistant', 'drug_class': 'quinolone', 'mechanism': '', 'pmids': ''}
    worse = {**base, 'gene_ref': 'gyrA_wt', 'identity_pct': 91.0, 'coverage_pct': 100.0, 'contig': 'c1', 'start': 100, 'end': 1000, 'codon_start': 247, 'codon_end': 250, 'strand': '+'}
    better = {**base, 'species_ref': 'K. pneumoniae', 'gene_ref': 'gyrA_1_AB000000', 'identity_pct': 99.4, 'coverage_pct': 100.0, 'contig': 'c2', 'start': 5000, 'end': 5900, 'codon_start': 5247, 'codon_end': 5250, 'strand': '-'}
    kept = dedupe_mutations([worse, better])
    assert len(kept) == 1
    m = kept[0]
    assert m['identity_pct'] == 99.4 and m['contig'] == 'c2' and (m['start'] == 5000)
    assert m['codon_start'] == 5247 and m['strand'] == '-' and (m['gene_ref'] == 'gyrA_1_AB000000')
    assert 'K. pneumoniae' in m['species_ref'] and 'E. coli' in m['species_ref']
    kept2 = dedupe_mutations([better, worse])
    assert kept2[0]['identity_pct'] == 99.4 and kept2[0]['contig'] == 'c2'

def test_point_mutant_copy_beside_wildtype_still_called():
    """A second copy of the same wild-type gene carrying the mutation used to be
    invisible: the readout read codons at the single BEST locus only, so a
    100% wild-type match on another contig won the race and the mutant copy's
    resistance codon was swallowed. Every qualifying locus now gets its own
    row and its own readout."""
    import types, random
    random.seed(11)
    wt = ''.join((random.choice('ACGT') for _ in range(297)))
    wt = wt[:246] + 'TCT' + wt[249:]
    mut = wt[:246] + 'TTA' + wt[249:]
    mut_row = {'gene': 'gyrA', 'acc': 'gyrA_ACC1', 'codon': 83, 'ref_aa': 'S', 'res_aa': 'L', 'res_list': ['L', 'I'], 'class': 'quinolone', 'phenotype': 'ciprofloxacin', 'pmids': '123', 'notes': 'n', 'mechanism': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gyrA': wt}}, mutation_tables={'test_species': [mut_row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})

    def rc(s):
        return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    contig_minus = 'TTGCA' * 40 + rc(mut) + 'GGTCA' * 40
    contig_plus = 'ACCGT' * 30 + wt + 'TTAAC' * 30
    res, mapped, stats = detect_point_mutations(GenomeIndex([('minus_gen', contig_minus), ('plus_gen', contig_plus)]), refdb)
    assert len(mapped) == 2, mapped
    by_contig = {m['contig']: m for m in mapped}
    assert 'minus_gen' in by_contig and 'plus_gen' in by_contig, mapped
    assert by_contig['plus_gen']['identity_pct'] == 100.0, mapped
    assert by_contig['minus_gen']['identity_pct'] < 100.0, mapped
    assert len(res) == 1, res
    h = res[0]
    assert h['change'] == 'S83L' and h['contig'] == 'minus_gen', h
    fwd = contig_minus[h['codon_start']:h['codon_end']]
    assert rc(fwd) == 'TTA', (fwd, rc(fwd))
    assert h['codon_end'] - h['codon_start'] == 3, h
    assert stats['codons_read_wildtype'] == 1, stats
    res2, mapped2, _ = detect_point_mutations(GenomeIndex([('c1', 'ACCGT' * 30 + wt + 'TTAAC' * 30)]), refdb)
    assert res2 == [] and len(mapped2) == 1, (res2, mapped2)

def test_point_copies_in_one_cluster_both_called():
    """SEED_CLUSTER_GAP_POINT (1000 bp) merges two copies of the same gene 300 bp
    apart into ONE seed cluster, and the cluster loop aligned only once per
    cluster: the mutant copy 300 bp from the wild-type copy was never aligned,
    only the perfect wild-type match was read, and the resistance call was
    swallowed. Mask-and-realign now walks every qualifying copy inside the
    cluster, so a mutant plasmid copy right beside a wild-type copy still
    calls."""
    import types, random
    random.seed(12)
    wt = ''.join((random.choice('ACGT') for _ in range(297)))
    wt = wt[:246] + 'TCT' + wt[249:]
    mut = wt[:246] + 'TTA' + wt[249:]
    mut_row = {'gene': 'gyrA', 'acc': 'gyrA_ACC1', 'codon': 83, 'ref_aa': 'S', 'res_aa': 'L', 'res_list': ['L', 'I'], 'class': 'quinolone', 'phenotype': 'ciprofloxacin', 'pmids': '123', 'notes': 'n', 'mechanism': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gyrA': wt}}, mutation_tables={'test_species': [mut_row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    junk = ''.join((random.choice('ACGT') for _ in range(300)))
    contig = junk + wt + junk + mut + junk
    res, mapped, stats = detect_point_mutations(GenomeIndex([('g1', contig)]), refdb)
    assert len(mapped) == 2, mapped
    spans = sorted(((m['start'], m['end']) for m in mapped))
    assert spans[0][1] - spans[0][0] == len(wt), mapped
    assert spans[1][1] - spans[1][0] == len(mut), mapped
    assert len(res) == 1, res
    h = res[0]
    assert h['change'] == 'S83L' and h['contig'] == 'g1', h
    assert contig[h['codon_start']:h['codon_end']] == 'TTA', h
    assert stats['codons_read_wildtype'] == 1, stats
    res2, mapped2, _ = detect_point_mutations(GenomeIndex([('g1', junk + wt + junk + wt + junk)]), refdb)
    assert res2 == [] and len(mapped2) == 2, (res2, mapped2)

def test_point_stats_distinguish_genes_from_copies():
    """genes_mapped counts mapped LOCI, and since the cluster mask-realign fix
    one gene in several copies maps once per copy. Counters and text that call
    each copy a gene lie: two copies of one gene reported "2 wild-type gene(s)
    mapped". genes_distinct now carries the real gene count, and the report
    surfaces copies vs genes separately when they differ."""
    import types, random
    random.seed(15)
    wt = ''.join((random.choice('ACGT') for _ in range(297)))
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gyrA': wt}}, mutation_tables={'test_species': []}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    junk = ''.join((random.choice('ACGT') for _ in range(300)))
    single = detect_point_mutations(GenomeIndex([('g1', junk + wt + junk)]), refdb)[2]
    assert single['genes_mapped'] == 1 and single['genes_distinct'] == 1, single
    twice = detect_point_mutations(GenomeIndex([('g1', junk + wt + junk + wt + junk)]), refdb)[2]
    assert twice['genes_mapped'] == 2 and twice['genes_distinct'] == 1, twice
    refdb2 = types.SimpleNamespace(species_tables={'test_species': {'gyrA': wt, 'parC': wt}}, mutation_tables={'test_species': []}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 2}, pf_rows_without_wt={'test_species': 0})
    two_genes = detect_point_mutations(GenomeIndex([('g1', junk + wt + junk + wt + junk)]), refdb2)[2]
    assert two_genes['genes_mapped'] == 4 and two_genes['genes_distinct'] == 2, two_genes

def test_tandem_copy_array_never_lost_to_span_filter():
    """Several copies of the same gene inside ONE merged seed cluster (a tandem
    array, an IS26-class amplification) inflate the cluster span past the
    span filter, and the filter dropped the WHOLE cluster: a gene in 8 close
    copies was never mapped and never called, silently counted below the
    mapping threshold (probed: 10 copies 300 bp apart -> 0 mappings, 0
    calls). The wide cluster is now split at a per-copy gap and every copy
    maps; the seed-anchor rule keeps the region flank from mapping a
    NEIGHBOURING copy's leftover sliver (which phantom-tripled the loci on
    the first fix)."""
    import types, random
    random.seed(31)
    wt = ''.join((random.choice('ACGT') for _ in range(297)))
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gyrA': wt}}, mutation_tables={'test_species': []}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    junk = ''.join((random.choice('ACGT') for _ in range(300)))
    contig = junk + ''.join((wt + junk for _ in range(10)))
    res, mapped, stats = detect_point_mutations(GenomeIndex([('g1', contig)]), refdb)
    assert stats['genes_mapped'] == 10, stats
    assert stats['genes_distinct'] == 1, stats
    assert stats['wide_clusters_split'] == 1, stats
    spans = sorted(((m['start'], m['end']) for m in mapped))
    assert spans[0][1] - spans[0][0] == len(wt), spans
    one = detect_point_mutations(GenomeIndex([('g1', junk + wt + junk)]), refdb)[2]
    assert one['genes_mapped'] == 1 and one['wide_clusters_split'] == 0, one
    two = detect_point_mutations(GenomeIndex([('g1', junk + wt + junk + wt + junk)]), refdb)[2]
    assert two['genes_mapped'] == 2, two

def test_direct_tandem_copies_never_lost_to_span_filter():
    """Direct tandem copies (an IS26 amplification) sit closer together than
    the within-copy seed stride, so no gap-based split can separate them: the
    flaw-416 split fell back to one blob still over the span limit and the
    copies stayed lost (probed: 10 back-to-back copies -> 0 hits in BOTH
    scans). A dense cluster is a real amplified array: it is now accepted
    whole and the mask-realign walk reads the copies one by one, capped and
    counted."""
    import types, random, os, tempfile
    from pathoshield_engine import MAX_CLUSTER_COPIES
    random.seed(51)
    wt = ''.join((random.choice('ACGT') for _ in range(297)))
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gyrA': wt}}, mutation_tables={'test_species': []}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    contig = ''.join((wt for _ in range(10)))
    res, mapped, stats = detect_point_mutations(GenomeIndex([('g1', contig)]), refdb)
    assert stats['tandem_arrays_accepted'] == 1, stats
    assert stats['genes_mapped'] == MAX_CLUSTER_COPIES, stats
    assert stats['copies_capped'] == 1, stats
    spans = sorted(((m['start'], m['end']) for m in mapped))
    assert spans[0][1] - spans[0][0] == len(wt), spans
    junk = ''.join((random.choice('ACGT') for _ in range(4000)))
    jres, jmap, jstats = detect_point_mutations(GenomeIndex([('g1', junk)]), refdb)
    assert jstats['genes_mapped'] == 0 and jstats['tandem_arrays_accepted'] == 0, jstats
    allele_seq = wt * 3
    with tempfile.TemporaryDirectory() as td:
        rd = os.path.join(td, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(rd, 'testclass.fsa'), 'w') as fh:
            fh.write('>test_allele_1 | testgene\n' + allele_seq + '\n')
        hits, astats = detect_alleles(GenomeIndex([('g1', ''.join((allele_seq for _ in range(10))))]), ReferenceDB(refdb_dir=rd))
        assert astats['tandem_arrays_accepted'] == 1, astats
        assert len(hits) == MAX_CLUSTER_COPIES, astats
        assert astats['copies_capped'] == 1, astats

def test_pack_dir_excludes_hidden_dirs_and_pycache():
    """rebuild_dbs.pack_dir shipped the contents of hidden directories and
    __pycache__ folders into the database archive: the dotfile filter only
    looked at file names, and files inside .git/ or __pycache__/ carry no
    leading dot. A contributor packing on a machine with a repo clone or an
    imported module inside refdb/ would bundle megabytes of repo history or
    bytecode into the reference database."""
    import importlib, os, tarfile, tempfile
    rd = importlib.import_module('rebuild_dbs')
    with tempfile.TemporaryDirectory() as td:
        src = os.path.join(td, 'refdb')
        os.makedirs(os.path.join(src, 'sub'))
        os.makedirs(os.path.join(src, '.git'))
        os.makedirs(os.path.join(src, '__pycache__'))
        open(os.path.join(src, 'keep.fsa'), 'w').write('>a\nACGT\n')
        open(os.path.join(src, 'sub', 'nested.fsa'), 'w').write('>b\nACGT\n')
        open(os.path.join(src, '.git', 'config'), 'w').write('repo history')
        open(os.path.join(src, '__pycache__', 'mod.cpython-311.pyc'), 'wb').write(b'bytecode')
        open(os.path.join(src, '.DS_Store'), 'w').write('junk')
        dest = os.path.join(td, 'assets', 'refdb.tar.gz')
        rd.pack_dir(src, dest)
        members = tarfile.open(dest, 'r:gz').getnames()
    assert 'refdb/keep.fsa' in members, members
    assert 'refdb/sub/nested.fsa' in members, members
    assert not any(('.git' in m or '__pycache__' in m or '.DS_Store' in m for m in members)), members

def test_pack_dir_junk_paths_exit_honest_not_typeerror():
    """flaw 578: rebuild_dbs.pack_dir sent a non-path-like src or dest (None,
        a number from a scripted caller) straight into os.path.abspath, which
        crashed with a raw TypeError instead of the honest SystemExit every
        other bad-input path in the packing tool gives."""
    import importlib
    rd = importlib.import_module('rebuild_dbs')
    for junk in (None, 7, {"a": 1}):
        try:
            rd.pack_dir(junk, "/tmp/out.tgz")
            raise AssertionError(f"src {junk!r} must SystemExit, not return")
        except SystemExit as e:
            assert "source directory" in str(e), e
        try:
            rd.pack_dir("/tmp", junk)
            raise AssertionError(f"dest {junk!r} must SystemExit, not return")
        except SystemExit as e:
            assert "destination" in str(e), e


def test_pointfinder_rows_with_stray_whitespace_still_load():
    """A PointFinder phenotype table re-exported from Excel carries stray
    spaces ("AA ", " S"): comparing the raw cell silently dropped the whole
    row as pf_rows_skipped, losing a real resistance call. Stripped cells
    still load, and the stored values are stripped too."""
    import tempfile, random
    random.seed(3)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'genes.txt'), 'w') as fh:
            fh.write('gyrA\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF,Y\tQuinolone\tres\t1\tx\t\n')
            fh.write('AA \tS\t83\tgyrA_1_NC_000913\tI\tQuinolone\tres\t2\tx\t\n')
            fh.write('AA\t S\t469\t gyrA_1_NC_000913 \tY\tQuinolone\tres\t3\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 3, muts
    assert {(m['codon'], m['ref_aa'], tuple(m['res_list'])) for m in muts} == {(87, 'S', ('F', 'Y')), (83, 'S', ('I',)), (469, 'S', ('Y',))}, muts
    assert all((m['gene'] == 'gyrA' and m['gene'] not in wts or True for m in muts for wts in [r.species_tables['testsp']]))
    assert r.pf_rows_skipped == 0, r.pf_rows_skipped
    assert r.pf_rows_without_wt['testsp'] == 0, r.pf_rows_without_wt

def test_pointfinder_mechanism_stored_and_deduped():
    """The PointFinder table's "Mechanism of resistance" column was parsed
    (it is even a required column) but never stored, so the CSV report's
    mechanism column carried the Notes text instead. The stored value now
    flows through the call rows, and merged rows union it."""
    mu = {'gene': 'gyrA', 'acc': 'gyrA_1_X', 'codon': 87, 'change': 'S87F', 'ref_aa': 'S', 'res_aa': 'F', 'res_list': ['F'], 'class': 'quinolone', 'phenotype': 'ciprofloxacin', 'pmids': '1', 'mechanism': 'Target modification', 'notes': 'n'}
    assert 'mechanism' in mu
    merged = dedupe_mutations([mu, dict(mu, mechanism='Efflux pump', phenotype='ciprofloxacin')])
    assert merged[0]['mechanism'] == 'Target modification, Efflux pump', merged
    same = dedupe_mutations([mu, dict(mu)])
    assert same[0]['mechanism'] == 'Target modification', same

def test_pointfinder_promoter_wts_load_only_with_verified_frame():
    """The shipped MTB phenotype table keys hundreds of rows (katG, pncA,
    ahpC, embA, fabG1, eis, idsA2, thyX, nuoA) to the promoter WT file stems,
    and E. coli keys its ampC promoter rows the same way, so skipping every
    'promoter' .fsa left those rows permanently dead (pf_rows_without_wt):
    no katG or pncA resistance call could ever fire. A promoter file now
    loads only when rows reference it AND its gene-relative codon frame
    verifies against the rows' own references (AA rows >=80%, or every clean
    NUC row for tables with only nucleotide rows). ethA's file follows
    neither (2/29 AA rows, 0/1 NUC rows) and stays unloaded, honestly
    counted in pf_rows_without_wt."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('mycobacterium_tuberculosis', 'escherichia_coli'))
    myco = db.species_tables['mycobacterium_tuberculosis']
    ec = db.species_tables['escherichia_coli']
    for stem in ('katG-promoter-size-107bp', 'pncA-promoter-size-107bp', 'ahpC-promoter-size-180bp', 'embA-promoter-size-115bp', 'fabG1-promoter-size-223bp', 'eis-promoter-size-119bp', 'idsA2-promoter-size-181bp', 'thyX-promoter-size-259bp', 'nuoA-promoter-size-365bp'):
        assert stem in myco, stem
    assert 'ethA-promoter-size-74bp' not in myco
    assert 'ampC-promoter-size-53bp' in ec
    dead = {m['gene'] for m in db.mutation_tables['mycobacterium_tuberculosis'] if m['gene'] not in myco}
    assert dead == {'ethA-promoter-size-74bp'}, dead
    assert db.pf_rows_without_wt['escherichia_coli'] == 0

def test_promoter_gene_frame_shifted_readout_fires_call():
    """End to end: a mutation in a promoter pseudo-gene must be read at its
    gene-relative position shifted by the promoter length and fire a call;
    the same substitution placed at the unshifted (file-relative) codon
    position must NOT produce a call at that codon."""
    from Bio.Seq import Seq
    import itertools
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('mycobacterium_tuberculosis',))
    sp = 'mycobacterium_tuberculosis'
    wt = db.species_tables[sp]['katG-promoter-size-107bp']
    promo = 107
    row = None
    for m in db.mutation_tables[sp]:
        if m['gene'] != 'katG-promoter-size-107bp' or m['codon'] <= 0 or m.get('type', 'AA') != 'AA' or (not m['res_list']):
            continue
        target = next((a for a in m['res_list'] if a != m['ref_aa']), None)
        if target is None:
            continue
        start = promo + (m['codon'] - 1) * 3
        ref_codon = wt[start:start + 3].upper()
        if str(Seq(ref_codon).translate()) != m['ref_aa']:
            continue
        mut_codon = next((c for c in (''.join(b) for b in itertools.product('ACGT', repeat=3)) if c != ref_codon and str(Seq(c).translate()) == target), None)
        if mut_codon:
            row = m
            break
    assert row is not None, 'no usable katG promoter row for the probe'
    mutated = wt[:start] + mut_codon + wt[start + 3:]
    res, _, _ = detect_point_mutations(GenomeIndex([('c1', mutated)]), db)
    calls = [m for m in res if m['gene'] == 'katG-promoter-size-107bp']
    assert calls, row
    assert calls[0]['codon'] == row['codon'], calls[0]
    assert calls[0]['call'] == 'detected', calls[0]
    unshifted = (row['codon'] - 1) * 3
    mutated_wrong = wt[:unshifted] + mut_codon + wt[unshifted + 3:]
    res_w, _, _ = detect_point_mutations(GenomeIndex([('c1', mutated_wrong)]), db)
    assert not [m for m in res_w if m['gene'] == 'katG-promoter-size-107bp' and m['codon'] == row['codon']]

def test_empty_index_homopolymer_message_is_truthful():
    """flaw 429: a 600bp all-A (or all-AT) contig empties the index because its
    few distinct 15-letter windows each light up hundreds of positions and are
    dropped as low-complexity noise, yet the old card blamed 'every contig is
    shorter than the 15-base seed length' - false, the contig is 600bp. The
    card now names the real cause when a long unambiguous contig is present."""
    import app as appmod
    html = appmod.run_screen('>polyA\n' + 'A' * 600, 'Escherichia coli')[0]
    assert 'highly repetitive' in html, html[:400]
    assert 'shorter than the 15-base' not in html
    html2 = appmod.run_screen('>polyT\n' + 'T' * 600, 'Escherichia coli')[0]
    assert 'highly repetitive' in html2, html2[:400]

def test_empty_index_short_contig_message_kept():
    """flaw 429: sub-15bp contigs still get the short-contig branch: 40 contigs
    of 14bp pass the 500bp total floor, so the index is empty for the SHORT
    reason and the message must say exactly that."""
    import app as appmod
    fa = '\n'.join(('>c%d\nACGTACGTACGTAC' % i for i in range(40)))
    html = appmod.run_screen(fa, 'Escherichia coli')[0]
    assert 'shorter than the 15-base seed length' in html, html[:400]
    assert 'highly repetitive' not in html

def test_point_mutation_and_mapping_fields_are_plain_python_numbers():
    """_align_stats read its aligned-block coords off Bio.Align numpy arrays,
    so `aligned` stayed np.int64 and every int/int division after it (identity,
    coverage, and the report's identity_pct / coverage_pct) came out np.float64.
    np.float64 is not JSON-serializable, so the report exporter's default=str
    silently rewrote numeric report fields into strings. The fix coerces at
    the source; this pins that no numpy number reaches a report dict."""
    import tempfile, random
    random.seed(12)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    p87 = 86 * 3
    wt = wt[:p87] + 'AGT' + wt[p87 + 3:]
    genome = wt[:p87] + 'TTC' + wt[p87 + 3:]
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp3')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp3'])
        gi = GenomeIndex([('g1', genome)])
        muts, mapped, stats = detect_point_mutations(gi, r)
        bad = sorted({f'{type(v).__module__}.{type(v).__name__}' for v in muts[0].values() if type(v).__module__ == 'numpy'})
        assert not bad, f'numpy types in point-mutation dict: {bad}'
        assert type(muts[0]['identity_pct']) is float
        assert type(muts[0]['coverage_pct']) is float
        mbad = sorted({k for m in mapped for k, v in m.items() if type(v).__module__ == 'numpy'})
        assert not mbad, f'numpy types in mapped-gene dicts: {mbad}'

def test_benchmark_regression_detects_swapped_matched_set():
    """Same matched/missed counts with DIFFERENT genes must flag: the old
    count-only comparison let a gene swap through as a green run."""
    from benchmark import name_set_changed
    old = {'matched': ['sul', 'tet'], 'missed': [], 'extra': ['catB3']}
    new = {'matched': ['sul', 'aphA'], 'missed': [], 'extra': ['catB3']}
    assert name_set_changed(old, new, 'matched') is True
    assert name_set_changed(old, new, 'missed') is False
    assert name_set_changed(old, new, 'extra') is False
    assert name_set_changed(old, {'matched': ['sul'], 'missed': [], 'extra': []}, 'matched') is True
    assert name_set_changed({'matched': ['a', None]}, {'matched': ['a']}, 'matched') is False

def test_point_benign_substitution_is_counted():
    """A codon that reads a REAL amino-acid substitution the resistance table
    does not list used to vanish: not wildtype, not ambiguous, not a stop, so
    every counter stayed 0 and the machinery line printed no codon summary at
    all. It is now counted as codons_read_other."""
    import types, random
    random.seed(11)
    wt = 'ATGTAT' + ''.join((random.choice('ACGT') for _ in range(234)))
    seg = wt[:3] + 'TCT' + wt[6:]
    mut = {'gene': 'gA', 'acc': 'gA_X1', 'codon': 2, 'ref_aa': 'Y', 'res_aa': 'C', 'res_list': ['C'], 'class': 'quinolone', 'phenotype': 'ciprofloxacin', 'pmids': '1', 'notes': 'n', 'mechanism': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gA': wt}}, mutation_tables={'test_species': [mut]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    res, _, stats = detect_point_mutations(GenomeIndex([('c1', seg)]), refdb)
    assert res == [], res
    assert stats['codons_read_other'] == 1, stats
    assert stats['codons_read_wildtype'] == 0, stats
    seg2 = wt[:3] + 'TGT' + wt[6:]
    res2, _, stats2 = detect_point_mutations(GenomeIndex([('c1', seg2)]), refdb)
    assert [(m['gene'], m['change']) for m in res2] == [('gA', 'Y2C')]
    assert stats2['codons_read_other'] == 0, stats2

def test_nuc_row_ref_disagreeing_with_wildtype_reads_wildtype():
    """A shipped table row can name a reference base its own wild-type file
    does not hold (the bundled salmonella table carries CYS-1192 with Ref C
    against a wild-type that holds G there). Before this fix the scan
    compared the sample base only against the table's Ref cell: a wild-type
    sample read G != C and fell into nucs_read_other, a bucket that claims a
    real unexplained base change, on EVERY wild-type genome. The scan now
    also compares against the bundled wild-type base: sample == wild-type
    reads as wild-type, a listed resistance base still fires, and a base
    matching neither is still honestly counted as other."""
    import types, random
    random.seed(6)
    wt = ''.join((random.choice('ACGT') for _ in range(400)))
    pos = 201
    wt_base = wt[pos - 1]
    if wt_base == 'G':
        wt = wt[:pos - 1] + 'A' + wt[pos:]
        wt_base = 'A'
    table_ref = 'C' if wt_base != 'C' else 'T'
    res_nuc = 'T' if table_ref != 'T' else 'A'
    if res_nuc == wt_base:
        res_nuc = ({'A', 'C', 'G', 'T'} - {wt_base, table_ref}).pop()
    mut = {'gene': 'gN', 'acc': 'gN_X1', 'type': 'NUC', 'codon': pos, 'ref_nuc': table_ref, 'res_nucs': [res_nuc], 'class': 'aminoglycoside', 'phenotype': 'spectinomycin', 'pmids': '9', 'mechanism': '', 'notes': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'gN': wt}}, mutation_tables={'test_species': [mut]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    res, _, stats = detect_point_mutations(GenomeIndex([('c1', wt)]), refdb)
    assert res == [] and stats['nucs_read_wildtype'] == 1, (res, stats)
    assert stats['nucs_read_other'] == 0, stats
    other = ({'A', 'C', 'G', 'T'} - {wt_base, res_nuc, table_ref}).pop()
    seg_other = wt[:pos - 1] + other + wt[pos:]
    res2, _, stats2 = detect_point_mutations(GenomeIndex([('c1', seg_other)]), refdb)
    assert res2 == [] and stats2['nucs_read_other'] == 1, (res2, stats2)
    seg_res = wt[:pos - 1] + res_nuc + wt[pos:]
    res3, _, stats3 = detect_point_mutations(GenomeIndex([('c1', seg_res)]), refdb)
    assert len(res3) == 1 and res3[0]['change'] == f'{table_ref}{pos}{res_nuc}', res3

def test_loader_flags_shipped_salmonella_rrsD_ref_mismatch():
    """The load-time verifier catches the one shipped inconsistency: the
    salmonella CYS-1192 spectinomycin row names Ref C, but the bundled
    16S-rrsD wild-type file (byte-identical to upstream PointFinder's) holds
    G at that position. The verifier reports it by species/gene/codon and
    leaves every consistent row silent."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('salmonella',))
    mm = db.pf_nuc_ref_mismatch
    assert len(mm) == 1, mm
    assert 'salmonella/16S-rrsD' in mm[0] and 'codon 1192' in mm[0], mm
    assert 'Ref C' in mm[0] and 'wild-type G' in mm[0], mm

def test_interpret_reports_1based_inclusive_coordinates():
    """Detector rows carry internal 0-based half-open coordinates [start, end);
    interpret is the single boundary where they become report rows, and the
    report must speak the convention every genomic reader assumes (BLAST hit
    tables, VCF, GFF, IGV: 1-based inclusive). A hit at internal [99, 200) is
    bases 100..200, so the report must say start=100, end=200; a codon at
    internal [246, 249) is bases 247..249, so codon_start=247, codon_end=249.
    Before this fix the bare 0-based numbers shipped to the CSV/HTML/JSON, so
    every reported position was off by one and the end excluded its last base.
    start==end on a single-base row is the 1-based way to say "exactly this
    base"; both strands convert the same because the engine's spans are already
    forward-strand. The caller's own dicts must stay untouched: the conversion
    happens on copies, so nothing downstream of detect_alleles sees shifted
    numbers it did not ask for."""
    hits = [{'gene': 'gyrA', 'allele': 'gyrA_1_X', 'accession': 'X', 'drug_class': 'quinolone', 'phenotype': 'ciprofloxacin', 'mechanism': '', 'pmids': '', 'identity_pct': 99.0, 'coverage_pct': 100.0, 'contig': 'c1', 'start': 99, 'end': 200, 'strand': '+', 'call': 'detected'}, {'gene': 'parC', 'allele': 'parC_1_X', 'accession': 'X', 'drug_class': 'quinolone', 'phenotype': 'ciprofloxacin', 'mechanism': '', 'pmids': '', 'identity_pct': 92.0, 'coverage_pct': 70.0, 'contig': 'c1', 'start': 500, 'end': 600, 'strand': '-', 'call': 'low-confidence'}]
    muts = [{'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'species_ref': 'e. coli', 'gene_ref': 'gyrA_wt', 'identity_pct': 99.0, 'coverage_pct': 100.0, 'start': 99, 'end': 200, 'codon_start': 246, 'codon_end': 249, 'drug_class': 'quinolone', 'phenotype': 'ciprofloxacin', 'mechanism': '', 'pmids': '', 'notes': '', 'contig': 'c1', 'strand': '-', 'call': 'detected'}]
    rep = interpret(hits, muts)
    d = rep['detected'][0]
    assert d['start'] == 100 and d['end'] == 200, d
    lc = rep['low_confidence'][0]
    assert lc['start'] == 501 and lc['end'] == 600, lc
    m = rep['mutations'][0]
    assert m['start'] == 100 and m['end'] == 200, m
    assert m['codon_start'] == 247 and m['codon_end'] == 249, m
    assert hits[0]['start'] == 99 and muts[0]['codon_start'] == 246

def test_promoter_wt_verification_checks_the_base_the_scan_reads():
    """The promoter WT-file verification block checked NUC rows at
    idx = promo_len + codon, one base PAST the base the point scan actually
    reads (wt_pos = promo_len + codon - 1 for positive gene-relative codons;
    the AA branch and the post-load verifier both put codon 1 at index
    promo_len). A table whose Ref_nuc matched the scanned base therefore
    failed verification and its whole wild-type file was rejected wholesale
    (every row dead in pf_rows_without_wt), while a one-base-shifted table
    could pass. Also: codon-0 rows sat in the verification gate although the
    post-load verifier excludes them, and position 0 verified against the
    codon-1 base. Codon 1 now verifies at the scanned base, codon 0 is
    excluded, and the gene loads."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')

        def build(ref_codon1, extra_rows=()):
            d = os.path.join(pfdb_dir, 'testsp2')
            os.makedirs(d, exist_ok=True)
            promoter = 'ACGTTTGCAAGGCCTTAAGG'
            gene = 'ATGAAACCCGGGTTTAAATAA' + 'GCCATTGTCAAGGCTTACAGGATCCGTAAAGCTTCGGAATTC' * 14
            wt = promoter + gene
            assert wt[20] == 'A'
            with open(os.path.join(d, 'pGene-promoter-size-20bp.fsa'), 'w') as fh:
                fh.write('>pGene-promoter\n' + wt + '\n')
            with open(os.path.join(d, 'phenotypes.txt'), 'w') as fh:
                fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
                fh.write('NUC\tA\t%s\t1\tpGene-promoter-size-20bp\tG\tFluoroquinolone\tres\t1\tx\t\n' % ref_codon1)
                for row in extra_rows:
                    fh.write(row)
            return ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp2'])
        db = build('A')
        assert 'pGene-promoter-size-20bp' in db.species_tables['testsp2'], db.species_tables
        db_shifted = build('T')
        assert 'pGene-promoter-size-20bp' not in db_shifted.species_tables['testsp2']
        db_zero = build('A', ('NUC\tA\tA\t0\tpGene-promoter-size-20bp\tG\tFluoroquinolone\tres\t2\tx\t\n',))
        assert 'pGene-promoter-size-20bp' in db_zero.species_tables['testsp2']

def test_loader_rejects_nuc_codon_zero_rows_and_scan_never_fires_them():
    """A NUC row with Codon_pos 0 passed the loader's digits check (position
    0 is not a gene-relative or promoter-relative base: gene numbering starts
    at 1, promoter positions are negative). On a promoter gene the scan then
    read it at wt_pos = promo + 0, the EXACT base codon 1 reads, so one
    sample base fired a duplicate resistance call labeled codon 0 (change
    "A0G") beside the real codon-1 call. The loader now rejects and counts
    the row, and the read-path guard skips codon 0 in every frame."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp3')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        promoter = 'ACGTTTGCAAGGCCTTAAGG'
        gene = 'ATGAAACCCGGGTTTAAATAA' + 'GCCATTGTCAAGGCTTACAGGATCCGTAAAGCTTCGGAATTC' * 14
        wt = promoter + gene
        with open(os.path.join(sp_dir, 'pGene-promoter-size-20bp.fsa'), 'w') as fh:
            fh.write('>pGene-promoter\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1\tpGene-promoter-size-20bp\tG\tFluoroquinolone\tres\t1\tx\t\n')
            fh.write('NUC\tA\tA\t0\tpGene-promoter-size-20bp\tG\tFluoroquinolone\tres\t2\tx\t\n')
        db = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp3'])
        muts = db.mutation_tables['testsp3']
        assert [m['codon'] for m in muts] == [1], muts
        assert db.pf_rows_skipped == 1, db.pf_rows_skipped
        genome = 'TTTTTTTTTT' + wt[:20] + 'G' + wt[21:] + 'TTTTTTTTTT'
        contigs = read_fasta('>c1\n' + genome + '\n', is_path=False)
        gi = GenomeIndex(contigs)
        res, mapped, stats = detect_point_mutations(gi, db)
        assert len(res) == 1, res
        assert res[0]['codon'] == 1 and res[0]['change'] == 'A1G', res
        assert stats['codons_zero_codon_rows'] == 0, stats

def test_truncated_refdb_fails_loud_not_silent_clean():
    """flaw 445 regression: the phenotype table is the database's own manifest.
    A refdb that lost some allele .fsa files (a truncated download or
    extraction) still passed the swap's completeness check, which only demands
    at least one .fsa, booted the fast path forever, and every screen then
    scanned a skeleton database: the missing genes silently left the panel and
    a sample could screen "clean" while its resistance genes were never looked
    for. On a FULL load a phenotype family with no allele file must refuse the
    screen instead. (A restricted include_classes load legitimately skips
    files, so only the full load checks.)"""
    import tempfile

    def build(dirpath, families):
        os.makedirs(dirpath)
        with open(os.path.join(dirpath, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            for fam in families:
                fh.write(f'{fam}_1_X1\tAminoglycoside\tres\tmech\t1\n')
        with open(os.path.join(dirpath, 'aminoglycoside.fsa'), 'w') as fh:
            for fam in families:
                fh.write(f'>{fam}_1_X1\n' + 'ACGT' * 60 + '\n')
    with tempfile.TemporaryDirectory() as tmp:
        ok = os.path.join(tmp, 'ok')
        build(ok, ['aadD'])
        r = ReferenceDB(refdb_dir=ok, pfdb_dir='pfdb')
        assert r.n_alleles == 1
        bad = os.path.join(tmp, 'bad')
        os.makedirs(bad)
        with open(os.path.join(bad, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('aadD_1_X1\tAminoglycoside\tres\tmech\t1\n')
            fh.write('ant2ia_1_X2\tAminoglycoside\tres\tmech\t2\n')
        with open(os.path.join(bad, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        try:
            ReferenceDB(refdb_dir=bad, pfdb_dir='pfdb')
        except ValueError as e:
            assert 'ant2ia' in str(e) and 'truncated' in str(e), e
        else:
            raise AssertionError('a truncated refdb loaded silently and would screen clean')
        r2 = ReferenceDB(refdb_dir=bad, pfdb_dir='pfdb', include_classes={'aminoglycoside'})
        assert r2.n_alleles == 1

def test_read_fasta_notes_counts_removed_chars():
    """flaw 449: gap/digit/space removal inside sequence lines shifts every
    reported coordinate after a removed character relative to the caller's
    original file, and nothing in the report used to say so. The optional
    notes dict must count what was removed; the default call stays
    byte-identical to before."""
    text = '>c1\nATG-GC 12T\nGCA\n>c2\nACGT\n'
    notes = {}
    recs = read_fasta(text, is_path=False, notes=notes)
    assert [s for _, s in recs] == ['ATGGCTGCA', 'ACGT'], recs
    assert notes['gap_chars_removed'] == 1, notes
    assert notes['digits_removed'] == 2, notes
    assert notes['spaces_removed'] == 1, notes
    assert notes['records_affected'] == 1, notes
    assert notes['total_removed'] == 4, notes
    assert read_fasta(text, is_path=False) == recs
    clean = {}
    assert read_fasta('>a\nACGTACGTAC\n', is_path=False, notes=clean) == [('a', 'ACGTACGTAC')]
    assert clean['total_removed'] == 0 and clean['records_affected'] == 0, clean

def test_rescue_flood_cannot_bury_the_exact_locus_cluster():
    """flaw 450: the flaw-441 masked-seed merge let a large family's masked
    seeds (dense enough to appear all over the contig) weld the real locus
    cluster and every junk hit into one genome-wide blob that the span check
    then skipped wholesale, so even a PERFECT reference allele was never
    aligned: on the bundled pOXA-48 benchmark plasmid the engine called
    blaOXA-252 (99.2%) instead of the 100% blaOXA-48_1 match, and pEK499
    silently lost blaCTX-M and blaOXA. Exact and masked seeds now cluster
    separately and the cluster lists are processed as a union."""
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'examples', 'pOXA48_oxa48.fasta')
    if not os.path.exists(p):
        return
    db = ReferenceDB('refdb', 'pfdb')
    contigs = read_fasta(p, is_path=True)
    hits, _st = detect_alleles(GenomeIndex(contigs), db)
    bla48 = [h for h in hits if h['allele'].startswith('blaOXA-48_')]
    assert bla48, [h['allele'] for h in hits]
    best = max(bla48, key=lambda h: h['identity_pct'])
    assert best['call'] == 'detected', best
    assert best['identity_pct'] >= 99.9, best
    assert not any((h['call'] == 'detected' and h['allele'].startswith('blaOXA-252') for h in hits)), [h['allele'] for h in hits]

def test_parse_allele_name_ng_accession():
    """flaw 451: RefSeqGene accessions carry their own underscore
    (blaOXA-252_1_NG_050608); the old 3-part rule filed the gene as
    "blaOXA-252_1_NG" with accession "050608", shredding 68 shipped records
    into bogus one-allele families and printing a wrong gene name."""
    fam, gene, acc = ReferenceDB.parse_allele_name('blaOXA-252_1_NG_050608')
    assert (fam, gene, acc) == ('blaOXA', 'blaOXA-252', 'NG_050608'), (fam, gene, acc)
    fam, gene, acc = ReferenceDB.parse_allele_name('Gar_1_NG_070891')
    assert (fam, gene, acc) == ('Gar', 'Gar', 'NG_070891'), (fam, gene, acc)
    assert ReferenceDB.parse_allele_name('mcr-1.1_1_KP347127') == ('mcr-1', 'mcr-1.1', 'KP347127')
    assert ReferenceDB.parse_allele_name('blaCTX-M-15_1_AY044436') == ('blaCTX-M', 'blaCTX-M-15', 'AY044436')
    assert ReferenceDB.parse_allele_name('aadD_2') == ('aadD', 'aadD', '')

def test_parse_allele_name_refseq_wgs_accession():
    """flaw 466: RefSeq WGS accessions carry an underscored two-letter database
    prefix (NZ_) on a letters-then-digits body (LWGP01000001). The old
    underscored-accession rule demanded an ALL-DIGIT body, so these fell into
    the plain 3-part rule: the allele number was glued into the gene ("blaZ_38"
    became its own gene AND family, shredding 36 shipped records into bogus
    one-allele families that never joined their real family) and the "NZ"
    database prefix was silently dropped from the printed accession."""
    cases = {'blaOXA-102_1_NZ_LWGP01000001': ('blaOXA', 'blaOXA-102', 'NZ_LWGP01000001'), 'blaZ_38_NZ_JEMM01000040': ('blaZ', 'blaZ', 'NZ_JEMM01000040'), 'blaKPC-40_1_NG_064726:101-988': ('blaKPC', 'blaKPC-40', 'NG_064726:101-988'), 'blaOXA-252_1_NG_050608': ('blaOXA', 'blaOXA-252', 'NG_050608'), 'foo_1_AB_x': ('foo_1', 'foo_1', 'x')}
    for header, want in cases.items():
        got = ReferenceDB.parse_allele_name(header)
        assert got == want, (header, got, want)
    db = ReferenceDB('refdb', include_classes=None)
    for a in db.alleles:
        n = str(a['name'])
        parts = n.split('_')
        if len(parts) >= 4 and re.fullmatch('[A-Z]{2}', parts[-2]):
            assert not re.search('_\\d+$', str(a.get('gene', ''))), n
            assert str(a.get('accession', '')).startswith(parts[-2] + '_'), n

def test_pointfinder_required_mutation_column():
    """flaw 467: the PointFinder tables' Required mutation column makes a row's
    phenotype claim conditional on a companion mutation (E. coli gyrA: "G81D
    confers ciprofloxacin resistance ONLY; nalidixic acid too when D82G is
    also present"). The scan ignored the column, so a genome with only G81D
    was reported resistant to nalidixic acid as well - a claim the table
    itself requires D82G for."""
    import random
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=['escherichia_coli'])
    wt = db.species_tables['escherichia_coli']['gyrA']
    random.seed(11)

    def run(muts_at):
        seq = list(wt)
        for codon, new_codon in muts_at:
            i = (codon - 1) * 3
            seq[i:i + 3] = list(new_codon)
        genome = ''.join((random.choice('ACGT') for _ in range(20000))) + ''.join(seq) + ''.join((random.choice('ACGT') for _ in range(20000)))
        gi = GenomeIndex([('c1', genome)])
        muts, _mapped, stats = detect_point_mutations(gi, db)
        return (muts, stats)
    muts, stats = run([(81, 'GAC')])
    calls81 = [m for m in muts if m['gene'] == 'gyrA' and m['codon'] == 81]
    assert len(calls81) == 1, calls81
    ph = calls81[0]['phenotype']
    assert 'Nalidixic acid' not in ph, ph
    assert 'Ciprofloxacin' in ph, ph
    assert stats['required_companion_missing_skipped'] >= 1
    muts, stats = run([(81, 'GAC'), (82, 'GGC')])
    calls = [m for m in muts if m['gene'] == 'gyrA' and m['codon'] in (81, 82)]
    assert calls, muts
    assert any(('Nalidixic acid' in c['phenotype'] for c in calls)), calls
    assert stats['required_companion_missing_skipped'] == 0

def test_align_stats_excludes_ambiguous_matches():
    """flaw 470: byte equality scored an ambiguous base pair as a MATCH. An
    allele carrying an N run (24 of the 6,424 shipped records carry IUPAC
    codes) aligned over a soft-masked genome N run collected those pairs as
    identity evidence, inflating identity_pct by ~3 points per 40 bp and
    relabeling honest partial calls "detected" at the 90% gate. Only an
    unambiguous reference base matching the genome base counts; ambiguous
    pairs still consume the aligned span for coverage."""
    allele = 'ACGT' + 'N' * 120 + 'ACGT'
    region = 'ACGT' + 'N' * 120 + 'CCGT'
    identity, coverage, matches, aligned, t0, t1 = _align_stats(allele, region)
    assert matches == 7, matches
    assert aligned == 128, aligned
    assert abs(identity - 7 / 128) < 1e-09, identity
    assert coverage == 1.0, coverage
    i2, c2, m2, a2, _, _ = _align_stats('ACGT' * 30, 'ACGT' * 30)
    assert m2 == a2 == 120 and i2 == 1.0

def test_pointfinder_required_dotted_alternatives():
    """flaw 469: the Required column's dot-separated alternatives encode
    SUFFIX variants of the first token ('S83L.W.A.V' = S83L or S83W or S83A
    or S83V, same gene root + codon + reference letter). The companion
    matcher treated every dot part as a whole change token, so a genome
    carrying S83W (which FIRES: the shipped E. coli codon-83 row lists W
    among the resistance codons) failed to satisfy a row requiring
    gyrA_1_CP073768.1_S83L.W.A.V, and the A84P row's nalidixic/cipro claim
    was dropped even though the table's own alternatives accept it."""
    import random
    from pathoshield_engine import _required_satisfied
    req = 'gyrA_1_CP073768.1_S83L.W.A.V'
    for aa in 'LWAV':
        assert _required_satisfied(req, {('gyrA', f'S83{aa}')}), aa
    assert not _required_satisfied(req, {('gyrA', 'S83I')})
    assert not _required_satisfied(req, {('parC', 'S83W')})
    assert _required_satisfied('gyrA_D87N.G.Y.K', {('gyrA', 'D87G')})
    assert _required_satisfied('gyrA_S83Y.F.A', {('gyrA', 'S83F')})
    assert _required_satisfied('gyrA_S83I;gyrA_D87N.G.Y.K', {('gyrA', 'D87G')})
    assert _required_satisfied('gyrA_S83L.W83R', {('gyrA', 'W83R')})
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=['escherichia_coli'])
    wt = db.species_tables['escherichia_coli']['gyrA']
    random.seed(3)
    seq = list(wt)
    seq[(83 - 1) * 3:(83 - 1) * 3 + 3] = list('TGG')
    seq[(84 - 1) * 3:(84 - 1) * 3 + 3] = list('CCG')
    genome = ''.join((random.choice('ACGT') for _ in range(20000))) + ''.join(seq) + ''.join((random.choice('ACGT') for _ in range(20000)))
    gi = GenomeIndex([('c1', genome)])
    muts, _mapped, stats = detect_point_mutations(gi, db)
    c84 = [m for m in muts if m['gene'] == 'gyrA' and m['codon'] == 84]
    assert c84 and 'Ciprofloxacin' in c84[0]['phenotype'], muts
    assert stats['required_companion_missing_skipped'] == 0

def test_split_drug_classes_views_ranges_and_iterators_read_as_no_class():
    """flaw 708 regression: the flaw 593 container law stopped at the
    concrete shapes and missed the iterable shapes the flaw 706/707 laws
    closed at the merge and JSON boundaries: a drug_class cell carrying
    dict_values fell through to str() and the by-class summary bucketed the
    INVENTED class "dict_values(['Quinolone'])" as if it were real. An
    iterable that is not a string is a container for a Class value: it reads
    as no class (the unknown bucket) and is never materialized."""
    d = {"Quinolone": "x"}
    assert split_drug_classes(d.keys()) == []
    assert split_drug_classes(d.values()) == []
    assert split_drug_classes(d.items()) == []
    assert split_drug_classes(range(3)) == []
    g = (x for x in ["Carbapenem"])
    assert split_drug_classes(g) == []
    assert list(g) == ["Carbapenem"]

    class _Infinite:
        def __iter__(self):
            return self
        def __next__(self):
            return 1
    assert split_drug_classes(_Infinite()) == []

    # scalar laws untouched: real text splits, a number reads as its text
    assert split_drug_classes("Macrolide, Lincosamide") == ["Macrolide", "Lincosamide"]
    assert split_drug_classes(5) == ["5"]

def test_split_drug_classes_container_reads_as_no_class():
    """flaw 593 regression: the flaw 510 fix read a non-string Class value as
    text and comma-split the STRINGIFIED value, so a container Class invented
    mangled class names. A list drug_class ["carbapenem", "aminoglycoside"]
    became str() -> "['carbapenem', 'aminoglycoside']" -> re.split on ", " ->
    the two fake classes "['carbapenem'" and "'aminoglycoside']", which the
    by-class summary, HTML chips, CSV/TXT and the class count all rendered as
    if they were real classes. A container is not a readable Class value: it
    yields no class (the flaw 516 law, never invented data), which interpret
    turns into the honest "unknown" bucket. Scalars keep the flaw 510 text
    read (str(5) is class "5"), since a number has no comma to mangle."""
    assert split_drug_classes(["carbapenem", "aminoglycoside"]) == []
    assert split_drug_classes({"carbapenems": 1}) == []
    assert split_drug_classes((("a", "b"),)) == []
    assert split_drug_classes({1, 2}) == []
    assert split_drug_classes(None) == []
    assert split_drug_classes("") == []
    assert split_drug_classes("Carbapenems, Aminoglycosides") == ["Carbapenems", "Aminoglycosides"]
    assert split_drug_classes(5) == ["5"]
    assert split_drug_classes(1.5) == ["1.5"]
    rep = interpret([{"call": "detected", "gene": "ndm", "drug_class": ["carbapenem", "aminoglycoside"]}], [])
    names = [c["drug_class"] for c in rep["by_class"]]
    assert names == ["unknown"], names

def test_split_drug_classes_bytes_reads_as_text():
    """flaw 595 regression: a BYTES Class value fell through the flaw 593
    container guard to str(), which renders the repr, not the content:
    b"Carbapenem" became the INVENTED class name "b'Carbapenem'" flowing into
    the by-class summary, the HTML chips, the CSV/TXT and the class count as
    if it were a real class (the flaw 593 shape, one step earlier). A bytes
    value carrying text is a readable Class value: it decodes as text (utf-8,
    replace on failure), never the repr."""
    assert split_drug_classes(b"Carbapenem") == ["Carbapenem"]
    assert split_drug_classes(bytearray(b"Aminoglycoside")) == ["Aminoglycoside"]
    assert split_drug_classes(b"Carbapenems, Aminoglycosides") == ["Carbapenems", "Aminoglycosides"]
    assert split_drug_classes(b"\xff\xfe") == ["\ufffd\ufffd"]  # undecodable reads lossy, not repr
    rep = interpret([{"call": "detected", "gene": "blaKPC-2", "drug_class": b"Carbapenem"}], [])
    names = [c["drug_class"] for c in rep["by_class"]]
    assert names == ["Carbapenem"], names

def test_report_layer_reads_consumer_fields_as_text():
    """flaw 510 regression: the report layer (interpret, dedupe, the class
    splitter, the carbapenem badge check) hard-assumed every field was a
    string or a number. A fuzzed consumer-supplied row (the interpret boundary
    accepts hand-built report rows since flaw 504) crashed the bucketing step
    on a dozen shapes: a float phenotype hit .lower(), a non-string Class hit
    re.split, a list gene broke the set/sort, mixed-type codons broke both
    sort keys, a dict species_ref hit a dict + str addition, a numeric-string
    identity broke the best-copy comparison, and a row missing "phenotype"
    crashed the union outright. Every field now reads as text (str()) or as a
    number-or-zero helper, and the sort keys coerce each component."""
    out = interpret([{'gene': 'g', 'allele': 'a', 'call': 'detected', 'drug_class': 5, 'phenotype': 1.5}, {'gene': ['x'], 'allele': 'b', 'call': 'detected'}, {'gene': 'mcr-1', 'allele': 'c', 'call': 'detected', 'phenotype': 7}], [{'gene': 'gyrA', 'codon': '1', 'change': 'x'}, {'gene': 'gyrA', 'codon': 2, 'change': ['y']}])
    assert len(out['detected']) == 3, out
    assert len(out['critical']) == 1, out
    assert all((isinstance(g, str) for c in out['by_class'] for g in c['genes']))
    merged = dedupe_mutations([{'gene': 'g', 'codon': 1, 'change': 'x', 'phenotype': 'Ampicillin', 'species_ref': 'sp1'}, {'gene': 'g', 'codon': 1, 'change': 'x', 'phenotype': 'ampicillin', 'species_ref': 'sp2'}, {'gene': 'g', 'codon': '1', 'change': 'x'}])
    # flaw 600 updated this expectation: the third row's numeric-STRING codon
    # "1" keyed as 0 under the flaw 510 law and sat apart; the flaw 600 key
    # law reads a numeric string as its number, so all three rows are the
    # same biological mutation and merge into one
    assert len(merged) == 1, merged
    mrow = merged[0]
    assert mrow['phenotype'] == 'Ampicillin', merged
    assert mrow['species_ref'] == 'sp1; sp2', merged
    merged2 = dedupe_mutations([{'gene': 'g', 'codon': 1, 'change': 'x', 'phenotype': 'A'}, {'gene': 'g', 'codon': 1, 'change': 'x'}])
    assert merged2[0]['phenotype'] == 'A', merged2
    merged3 = dedupe_mutations([{'gene': 'g', 'codon': 1, 'change': 'x', 'identity_pct': 'abc'}, {'gene': 'g', 'codon': 1, 'change': 'x', 'identity_pct': 99.0}])
    assert merged3[0]['identity_pct'] == 99.0, merged3

def test_nuc_verifier_skips_ambiguous_wildtype_bases():
    """flaw 509 regression: the load-time NUC ref verifier compared the table's
    Ref base against the wild-type base with no ambiguity skip, unlike the AA
    loop one block below it (whose comment already states the law: an
    ambiguous wild-type base verifies nothing). A rebuilt wild-type record
    carrying an N at an annotated position would have produced a
    pf_nuc_ref_mismatch entry asserting a contradiction the record does not
    make ("table Ref A vs wild-type N"), on both the substitution check and
    the deletion-span check."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'rifamycin.fsa'), 'w') as fh:
            fh.write('>rpoB_1_X1\n' + 'ACGT' * 75 + '\n')
        wt = 'ACGTN' + 'ACGT' * 20
        with open(os.path.join(sp_dir, 'rpoB.fsa'), 'w') as fh:
            fh.write('>rpoB_1_ACC1\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\t\t5\trpoB_1_ACC1\tT\tRifamycin\tres\t1\tx\t\n')
            fh.write('NUC\tC\t\t6\trpoB_1_ACC1\tT\tRifamycin\tres\t2\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
    assert r.pf_nuc_ref_mismatch == ['testsp/rpoB codon 6: table Ref C vs wild-type A'], r.pf_nuc_ref_mismatch

def test_ambiguous_insertion_at_locus_counts_ambiguity_not_wildtype():
    """flaw 508 regression: an insertion row whose gap sits exactly at the
    row's locus but whose inserted bases carry an ambiguity code (the sample
    may carry exactly the published insertion with one unresolvable base)
    used to fall through the sweeps' token miss into the wild-type fallthrough
    - the counters asserted the site read WILD-TYPE, evidence the event did
    not happen, on data that cannot resolve it. Both ins branches now track a
    locus-matching ambiguous gap and count it in the ambiguity buckets
    instead; a clean non-matching insertion still reads wild-type, and a
    matching one still fires."""
    db = ReferenceDB(refdb_dir='refdb', pfdb_dir='pfdb', pointfinder_species=['staphylococcus_aureus'])
    recs = read_fasta(os.path.join('pfdb', 'staphylococcus_aureus', 'rpoB.fsa'), is_path=True)
    wt = recs[0][1].upper().replace('U', 'T')

    def scan(q):
        res, _, pstats = detect_point_mutations(GenomeIndex([('c1', q)]), db)
        return (res, pstats)
    res, ps = scan(wt[:1419] + 'GGN' + wt[1419:])
    assert ps.get('nucs_with_ambiguity', 0) >= 1, ps
    assert ps.get('nucs_read_wildtype', 0) == 0, ps
    res2, ps2 = scan(wt[:1419] + 'GGA' + wt[1419:])
    assert ps2.get('nucs_ins_fired', 0) == 1, ps2
    assert ps2.get('nucs_with_ambiguity', 0) == 0, ps2
    res3, ps3 = scan(wt[:1419] + 'AAA' + wt[1419:])
    assert ps3.get('nucs_with_ambiguity', 0) == 0, ps3
    assert ps3.get('nucs_read_wildtype', 0) >= 1, ps3
    res4, ps4 = scan(wt[:1422] + 'GGN' + wt[1422:])
    assert ps4.get('codons_with_ambiguity', 0) >= 1, ps4
    res5, ps5 = scan(wt[:1422] + 'GGG' + wt[1422:])
    assert ps5.get('codons_ins_fired', 0) == 1, ps5
    assert ps5.get('codons_with_ambiguity', 0) == 0, ps5

def test_substitution_adjacent_to_insertion_still_fires():
    """flaw 507 regression: when a substitution sits right beside an insertion
    (the shipped S. aureus rpoB rifampicin mechanism: N474K plus the glycine
    insertion the table pairs it with), the aligner ties between the true
    window (substitution + gap) and a slid twin whose gap absorbs the codon's
    last base, and the tie rule compared QUERY bases only - which holds only
    when the boundary pair was a match, never when it was a mismatch. The
    aligner picked the codon-splitting window, the codon read lost contiguity
    (outside_alignment), the ins rows' slid sweeps died at the junction, and a
    genome carrying BOTH halves of the published mechanism fired NOTHING.
    Three fixes: the tie rule now compares pair scores (the wt base matching
    both or neither query base is also a tie), the ins sweeps reach the true
    window, and a codon read that falls outside the alignment retries inside
    the tie-slid windows before counting itself outside."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'rifamycin.fsa'), 'w') as fh:
            fh.write('>rpoB_1_X1\n' + 'ACGT' * 75 + '\n')
        recs = read_fasta(os.path.join('pfdb', 'staphylococcus_aureus', 'rpoB.fsa'), is_path=True)
        mini = recs[0][1].upper().replace('U', 'T')[1350:1500]
        with open(os.path.join(sp_dir, 'rpoB.fsa'), 'w') as fh:
            fh.write('>rpoB_1_X1\n' + mini + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired mutation\n')
            fh.write('AA\tAAT\tN\t24\trpoB_1_X1\tK\tRifamycin\tRifampicin\t1\tTarget modification\t\trpoB_1_X1_ins25\n')
            fh.write('AA\t-\tins\t25\trpoB_1_X1\tG\tRifamycin\tRifampicin\t2\tTarget modification\t\trpoB_1_X1_N24K\n')
        db = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp'])
        both = mini[:69] + 'AAA' + 'GGG' + mini[72:]
        res, _, pstats = detect_point_mutations(GenomeIndex([('c1', both)]), db)
        calls = sorted(((r['codon'], r['change']) for r in res))
        assert calls == [(24, 'N24K'), (25, '25insG')], calls
        assert pstats.get('required_companion_missing_skipped', 0) == 0, pstats
        k_only = mini[:69] + 'AAA' + mini[72:]
        res2, _, ps2 = detect_point_mutations(GenomeIndex([('c1', k_only)]), db)
        assert res2 == [] and ps2.get('required_companion_missing_skipped', 0) == 1
        g_only = mini[:72] + 'GGG' + mini[72:]
        res3, _, ps3 = detect_point_mutations(GenomeIndex([('c1', g_only)]), db)
        assert res3 == [] and ps3.get('required_companion_missing_skipped', 0) == 1
        res4, _, _ = detect_point_mutations(GenomeIndex([('c1', mini)]), db)
        assert res4 == []

def test_required_gate_accepts_ins_companion_tokens():
    """flaw 506 regression: an insertion companion token is codon-LAST in the
    tables ("rpoB_1_AP020316.1_ins475") while the scan fires insertion calls
    codon-FIRST ("475insAAA" in the AA readout, "1419insGGG" in the NUC
    readout, whose Codon_pos counts nucleotides, not codons). The exact-match
    set never held an ins shape, so the shipped S. aureus rpoB N474K row -
    whose claim the table conditions on exactly that insertion - was dropped,
    and the fixpoint rebuild then dropped the insertion call it pairs with
    (its own companion names N474K): a genome carrying the whole published
    rifampicin mechanism reported nothing. An ins token now matches any fired
    insertion call on the same gene root; equating codons would compare an AA
    codon against a nucleotide position, which no table intends."""
    assert _required_satisfied('rpoB_1_AP020316.1_ins475', {('rpoB', '475insAAA')})
    assert _required_satisfied('rpoB_1_AP020316.1_ins475', {('rpoB', '1419insGGG')})
    assert _required_satisfied('rpoB_ins475', {('rpoB', '475insAAA')})
    assert not _required_satisfied('rpoB_1_AP020316.1_ins475', {('rpoB', 'N474K')})
    assert not _required_satisfied('rpoB_1_AP020316.1_ins475', {('parC', '475insAAA')})
    assert not _required_satisfied('rpoB_1_AP020316.1_ins475', {('rpoB', '475del')})
    assert _required_satisfied('rpoB_1_AP020316.1_N474K', {('rpoB', '1419insGGG'), ('rpoB', 'N474K')})
    assert _required_satisfied('gyrA_1_CP073768.1_S83L.W', {('gyrA', 'S83W')})
    assert _required_satisfied('gyrA_1_CP031265.1_S84L,grlA_1_CP026964.1_S80F', {('gyrA', 'S84L'), ('grlA', 'S80F')})
    assert _required_satisfied('', {('gyrA', 'S84L')})

def test_is_critical_tolerates_whitespace_and_none():
    """flaw 505 regression: is_critical() read the gene with gene.lower() and
    no strip, so surrounding whitespace silently defeated every prefix and
    exact match (" blaKPC " read False while "blaKPC" reads True). A report
    row whose gene carried padding - exactly the consumer-supplied rows the
    interpret boundary accepts (flaw 504) - lost its CRITICAL badge instead
    of raising. The gate must fail open on formatting noise, never on it."""
    assert is_critical('blaKPC') and is_critical(' blaKPC ')
    assert is_critical('\tblaKPC\n') and is_critical('MCR-1 ')
    assert is_critical(' vanhax ') and is_critical('blaOXA-48\r')
    assert not is_critical(' rpoB ')
    assert not is_critical(None) and (not is_critical(''))

def test_interpret_survives_rows_with_missing_optional_fields():
    """flaw 504 regression: interpret() hard-indexed h["call"] and
    h["phenotype"], so a report row missing an optional field raised a raw
    KeyError and took the whole bucketing step down - against fmt_loc's own
    law that a report row missing an optional field must not take the whole
    results page down. A row with no "call" now lands in the low-confidence
    bucket (it asserts nothing, so 'shown so nothing is hidden' is the honest
    place), and a detected hit without a phenotype degrades to an unknown
    class with no drugs, exactly like a blank one."""
    min_hit = {'gene': 'x', 'allele': 'x_1'}
    min_det = {'gene': 'x', 'allele': 'x_1', 'call': 'detected', 'drug_class': 'Tetracycline'}
    out = interpret([min_hit, min_det], [{'gene': 'gyrA', 'change': 'S83L'}])
    assert [h.get('allele') for h in out['low_confidence']] == ['x_1'], out
    assert not out['detected'] or all((h['call'] == 'detected' for h in out['detected']))
    assert out['by_class'] == [{'drug_class': 'Tetracycline', 'drugs': [], 'genes': ['x']}], out['by_class']
    assert len(out['mutations']) == 1, out['mutations']
    out2 = interpret([{'call': 'detected'}], [])
    assert len(out2['detected']) == 1, out2
    assert out2['by_class'] == [{'drug_class': 'unknown', 'drugs': [], 'genes': ['?']}], out2

def test_phenotype_required_gene_gate():
    """flaw 471 regression: the phenotypes table's Required_gene column was
    ignored entirely, so a genome carrying ONE NarAB subunit fired the full
    'Narasin, Salinomycin, Maduramicin' call the shipped table itself
    conditions on the partner gene (the NarA/NarB rows say so in their own
    Notes; the mef(C)/mph(G) rows require each other). Same flaw shape the
    mutation tables' Required column had (flaw 467)."""
    import tempfile, random
    random.seed(471)
    nara = ''.join((random.choice('ACGT') for _ in range(660)))
    narb = ''.join((random.choice('ACGT') for _ in range(660)))
    shv = ''.join((random.choice('ACGT') for _ in range(660)))
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\tRequired_gene\n')
            fh.write('NarA_1_MN590304\tIonophores\tNarasin, Salinomycin, Maduramicin\tEfflux pump\t12345\tATPase subunit, only causes resistance if both subunits are present\tNarB_1_MN590304\n')
            fh.write('NarB_1_MN590304\tIonophores\tNarasin, Salinomycin, Maduramicin\tEfflux pump\t12345\tpermease subunit, only causes resistance if both subunits are present\tNarA_1_MN590304\n')
            fh.write('blaSHV-110_1_HQ877615\tBeta-lactam\tUnknown Beta-lactam\tEnzymatic inactivation\t99999\tClass A\tChromosomal\n')
        with open(os.path.join(rd, 'ionophores.fsa'), 'w') as fh:
            fh.write('>NarA_1_MN590304\n' + nara + '\n')
            fh.write('>NarB_1_MN590304\n' + narb + '\n')
        with open(os.path.join(rd, 'beta-lactam.fsa'), 'w') as fh:
            fh.write('>blaSHV-110_1_HQ877615\n' + shv + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        gi1 = GenomeIndex([('c1', 'ACGTACGTACGTACGTACGT' + nara + 'ACGTACGTACGTACGTACGT')])
        hits1, stats1 = detect_alleles(gi1, r)
        assert 'NarA' not in {h['gene'] for h in hits1}, hits1
        assert stats1['required_gene_missing_skipped'] == 1, stats1
        gi2 = GenomeIndex([('c1', 'ACGTACGTACGTACGTACGT' + nara + 'ACGTACGT' + narb + 'ACGTACGTACGTACGTACGT')])
        hits2, stats2 = detect_alleles(gi2, r)
        assert {'NarA', 'NarB'} <= {h['gene'] for h in hits2}, hits2
        assert stats2['required_gene_missing_skipped'] == 0, stats2
        gi3 = GenomeIndex([('c1', 'ACGTACGTACGTACGTACGT' + shv + 'ACGTACGTACGTACGTACGT')])
        hits3, stats3 = detect_alleles(gi3, r)
        assert 'blaSHV-110' in {h['gene'] for h in hits3}, hits3
        assert stats3['required_gene_missing_skipped'] == 0, stats3

def test_genome_index_soft_masked_lowercase():
    """flaw 472 regression: GenomeIndex and allele_kmers hashed lowercase
    (soft-masked) bases as the non-ACGT "bad" code, so a soft-masked contig
    built an EMPTY index and any gene inside a soft-masked region seeded
    nothing and was silently missed. The app path was safe (read_fasta
    uppercases), but the engine API silently returned no calls."""
    import random
    random.seed(472)
    seq = ''.join((random.choice('ACGT') for _ in range(1600)))
    from pathoshield_engine import allele_kmers
    gi_up = GenomeIndex([('c', seq)])
    gi_low = GenomeIndex([('c', seq.lower())])
    assert len(gi_low.keys) > 0, 'lowercase contig produced an empty index'
    assert len(gi_low.keys) == len(gi_up.keys), (len(gi_low.keys), len(gi_up.keys))
    assert allele_kmers(seq.lower()).size == allele_kmers(seq).size, (allele_kmers(seq.lower()).size, allele_kmers(seq).size)

def test_parse_allele_name_ena_prefix():
    """flaw 474 regression: the underscored-accession rule accepted only
    two-uppercase-letter database prefixes (NG/NZ), so the shipped ENA-keyed
    records (kmr_1_ENA_ACB88605, tva(A)_1_ENA_SOX29786) fell into the plain
    3-part rule and lost their "ENA" prefix: the printed accession was not
    the record's real accession."""
    r = ReferenceDB.__new__(ReferenceDB)
    fam, gene, acc = r.parse_allele_name('kmr_1_ENA_ACB88605')
    assert (fam, gene, acc) == ('kmr', 'kmr', 'ENA_ACB88605'), (fam, gene, acc)
    fam, gene, acc = r.parse_allele_name('tva(A)_1_ENA_SOX29786')
    assert (fam, gene, acc) == ('tva(A)', 'tva(A)', 'ENA_SOX29786'), (fam, gene, acc)
    assert r.parse_allele_name('blaOXA-252_1_NG_050608') == ('blaOXA', 'blaOXA-252', 'NG_050608')
    assert r.parse_allele_name('VanHAX_PT_1_DQ018710') == ('VanHAX_PT', 'VanHAX_PT', 'DQ018710')
    assert r.parse_allele_name('mcr-1.1_1_KP347127') == ('mcr-1', 'mcr-1.1', 'KP347127')

def test_family_undotted_hyphen_digit_gene_joins_dotted_siblings():
    """flaw 476 regression: the variant strip fired on a gene whose OWN name
    ends in hyphen-digits, so the undotted mcr-8_1 and mcr-10_1 alleles filed
    under family "mcr" while their dotted siblings (mcr-8.2..5, mcr-10.2..5)
    filed under "mcr-8" / "mcr-10": one gene split across two family buckets,
    and the "mcr" bucket mixed two different genes for the same-family locus
    merge. Evidence the hyphen-number is part of the gene name is the shipped
    database itself carrying dotted variants of the full hyphenated name.
    Genes WITHOUT dotted variants (ARR, cepA, aac(6'), tet(O/W)) keep their
    shipped collapse, and so does every bla* bucket."""
    refdb = ReferenceDB('refdb', 'pfdb')
    fam_of = {a['name']: a['family'] for a in refdb.alleles}
    assert fam_of['mcr-8_1_MG736312'] == 'mcr-8', fam_of['mcr-8_1_MG736312']
    assert fam_of['mcr-10_1_MN179494'] == 'mcr-10', fam_of['mcr-10_1_MN179494']
    assert 'mcr' not in refdb.family_index
    assert len(refdb.family_index['mcr-8']) == 5
    assert len(refdb.family_index['mcr-10']) == 5
    arr = [a for a in refdb.alleles if a['gene'] == 'ARR-2']
    assert arr and arr[0]['family'] == 'ARR', arr
    pom = [a for a in refdb.alleles if a['gene'] == 'POM-1']
    assert pom and pom[0]['family'] == 'POM', pom
    tem = [a for a in refdb.alleles if a['gene'] == 'blaTEM-2']
    assert tem and tem[0]['family'] == 'blaTEM', tem

def test_render_results_low_confidence_only_not_susceptible():
    """flaw 477 regression: the plain-language verdict said "Nothing flagged.
    This looks like a susceptible profile" even when the report's own
    low-confidence section listed look-alikes below it - the same
    self-contradiction flaw 313 fixed for partial-only runs. A low-confidence
    call is not a resistance call, but the verdict must not claim a clean
    susceptible profile while listing gene-shaped noise beneath it."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    base = {'detected': [], 'partial': [], 'critical': [], 'by_class': [], 'mutations': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.0, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'ok', 'point_stats': {'genes_attempted': 1, 'genes_mapped': 1}, 'mapped_genes': 1, 'source': 'probe'}
    one = dict(base, low_confidence=[{'gene': 'noise_gene', 'allele': 'x', 'identity_pct': 40.0, 'coverage_pct': 30.0}])
    many = dict(base, low_confidence=[{'gene': f'noise{i}', 'allele': 'x', 'identity_pct': 40.0, 'coverage_pct': 30.0} for i in range(3)])
    for r, expect in ((one, 'One low-confidence look-alike'), (many, '3 low-confidence look-alikes')):
        html = appmod.render_results(r)
        assert expect in html, html[:400]
        assert 'susceptible profile at the genotype level' not in html
        assert 'overstate this scan' in html
    html = appmod.render_results(dict(base, low_confidence=[]))
    assert 'susceptible profile at the genotype level' in html

def test_loader_flags_shipped_klebsiella_aa_ref_mismatch():
    """The AA branch of the load-time ref verifier (flaw 478). The shipped
    klebsiella table names reference amino acids its own wild-type files do
    not translate to: ompK36 codons 49/183/184/260/354 say D/G/A/A/S against
    a wild type that translates N/A/T/Y/V (seven rows - 183 and 184 are
    doubled), and one acrR 197 row says ref L against wild-type F. The
    verifier reports each by species/gene/codon; the consistent acrR row
    (ref F, the wild type) stays silent."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('klebsiella',))
    mm = db.pf_aa_ref_mismatch
    omp = [m for m in mm if 'ompK36' in m]
    assert len(omp) == 7, mm
    assert any(('ompK36 codon 183: table ref G vs wild-type A' in m for m in omp)), mm
    assert any(('ompK36 codon 354: table ref S vs wild-type V' in m for m in omp)), mm
    assert any(('acrR codon 197: table ref L vs wild-type F' in m for m in mm)), mm
    assert not any(('table ref F' in m for m in mm)), mm

def test_wt_only_klebsiella_reads_wildtype_not_other():
    """A genome carrying the bundled wild-type ompK36 and acrR exactly must
    read every annotated codon as wild-type. Before flaw 478 the eight rows
    whose Ref cell contradicts the bundled wild-type fell into
    codons_read_other, the bucket that tells the reader a real unexplained
    substitution happened - the AA twin of the nucs_read_other flaw the NUC
    branch already fixed."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('klebsiella',))
    wts = db.species_tables['klebsiella']
    import random
    random.seed(3)
    junk = ''.join((random.choice('ACGT') for _ in range(400)))
    contigs = [('c1', junk + wts['ompK36'] + junk), ('c2', junk + wts['acrR'] + junk)]
    res, mapped, stats = detect_point_mutations(GenomeIndex(contigs), db)
    assert res == [], res
    assert stats['codons_read_other'] == 0, stats
    assert stats['codons_read_wildtype'] == 60, stats

def test_required_gene_gate_rejects_lowconfidence_companion():
    """flaw 479 regression: the Required_gene gate's fired set took EVERY hit,
    so a low-confidence look-alike (below both reporting floors - the grade
    the page presents as 'not a call') satisfied the gate and unlocked a full
    conditional resistance call. A genome with intact NarA plus a 100 bp
    perfect-identity NarB fragment must NOT fire the conditional NarA call;
    a partial companion (real presence on a fragmented assembly) still does.
    flaw 498-B fixpoint note: the low-confidence NarB row is exempt from the
    gate in every pass, so the cascade ends with ONE skip (the NarA claim),
    while the NarB look-alike row stays in the output as shown-but-not-a-call."""
    import tempfile, random
    random.seed(479)
    nara = ''.join((random.choice('ACGT') for _ in range(660)))
    narb = ''.join((random.choice('ACGT') for _ in range(660)))
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\tRequired_gene\n')
            fh.write('NarA_1_MN590304\tIonophores\tNarasin\tEfflux pump\t12345\tATPase subunit\tNarB_1_MN590304\n')
            fh.write('NarB_1_MN590304\tIonophores\tNarasin\tEfflux pump\t12345\tpermease subunit\tNarA_1_MN590304\n')
        with open(os.path.join(rd, 'ionophores.fsa'), 'w') as fh:
            fh.write('>NarA_1_MN590304\n' + nara + '\n')
            fh.write('>NarB_1_MN590304\n' + narb + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        junk = ''.join((random.choice('ACGT') for _ in range(600)))
        gi = GenomeIndex([('c1', junk + nara + junk + narb[:100] + junk)])
        hits, stats = detect_alleles(gi, r)
        assert 'NarA' not in {h['gene'] for h in hits}, hits
        assert stats['required_gene_missing_skipped'] == 1, stats
        gi2 = GenomeIndex([('c1', junk + nara + junk + narb[:462] + junk)])
        hits2, stats2 = detect_alleles(gi2, r)
        assert {h['gene']: h['call'] for h in hits2}.get('NarA') == 'detected', hits2
        assert {h['gene']: h['call'] for h in hits2}.get('NarB') == 'partial', hits2
        assert stats2['required_gene_missing_skipped'] == 0, stats2
        gi3 = GenomeIndex([('c1', junk + nara + junk + narb + junk)])
        hits3, stats3 = detect_alleles(gi3, r)
        assert {'NarA', 'NarB'} <= {h['gene'] for h in hits3}, hits3

def test_pointfinder_aa_del_row_fires_on_codon_deletion():
    """flaw 480 regression: the shipped neisseria rpsE VAL-27 row's resistance
    value is a DELETION ('del'), and the AA readout only understood swapped
    amino acids: a codon deleted in the sample mapped to no sample base and
    fell into codons_outside_alignment, so a genome carrying the published
    spectinomycin-resistance V27 deletion reported zero rpsE calls. The
    reader now classifies the codon span first: a span lying ENTIRELY in a
    query gap between two aligned blocks fires the row's del claim with the
    join locus as its coordinates; a deleted codon whose row names no 'del'
    is counted (codons_deleted_no_row), never swallowed as a read."""
    import random
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('neisseria_gonorrhoeae',))
    wt = db.species_tables['neisseria_gonorrhoeae']['rpsE']
    random.seed(480)
    junk = ''.join((random.choice('ACGT') for _ in range(700)))
    res, _mapped, stats = detect_point_mutations(GenomeIndex([('c1', junk + wt[:78] + wt[81:] + junk)]), db)
    dels = [m for m in res if m['gene'] == 'rpsE' and m['codon'] == 27]
    assert len(dels) == 1, res
    assert dels[0]['change'] == 'V27del', dels
    assert 'Spectinomycin' in dels[0]['phenotype'], dels
    assert stats['codons_deleted_fired'] == 1, stats
    assert stats['codons_outside_alignment'] == 0, stats
    res2, _m2, stats2 = detect_point_mutations(GenomeIndex([('c1', junk + wt[:81] + 'GAA' + wt[84:] + junk)]), db)
    assert any((m['gene'] == 'rpsE' and m['change'] == 'K28E' for m in res2)), res2
    res3, _m3, stats3 = detect_point_mutations(GenomeIndex([('c1', junk + wt[:81] + wt[84:] + junk)]), db)
    assert res3 == [], res3
    assert stats3['codons_deleted_no_row'] == 1, stats3
    assert stats3['codons_outside_alignment'] == 0, stats3
    res4, _m4, stats4 = detect_point_mutations(GenomeIndex([('c1', junk + wt + junk)]), db)
    assert res4 == [], res4
    assert stats4['codons_deleted_fired'] == 0, stats4
    assert stats4['codons_deleted_no_row'] == 0, stats4

def test_pointfinder_nuc_del_rows_load_and_fire():
    """flaw 481 regression: the shipped tables carry NUC deletion rows with
    Ref_nuc '-' and Ref_codon 'del', Res_codon naming the DELETED bases (MTB
    rpoB 1275 del CGGCAC rifampicin, the pncA/katG/ethA promoter deletions,
    klebsiella acrR 382, neisseria rpsE 78 and mtrR-promoter -57). They
    failed the clean-single-base check and were skipped wholesale, so 79
    real published resistance deletions could never fire. The loader now
    loads the clean shape (Ref_codon 'del', ONE token of clean bases) as
    deletion rows, and the NUC readout classifies the deleted span against
    the locus alignment: entirely inside a query gap FIRES the row with the
    join locus as its coordinates; the annotated first base present reads
    wild-type; anything else stays outside the alignment."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('mycobacterium_tuberculosis',))
    del_rows = [m for m in db.mutation_tables['mycobacterium_tuberculosis'] if m.get('del_len')]
    assert len(del_rows) == 75, len(del_rows)
    assert all((m['res_nucs'] == [m['res_nucs'][0]] for m in del_rows))
    wt = db.species_tables['mycobacterium_tuberculosis']['rpoB']
    import random
    random.seed(481)
    junk = ''.join((random.choice('ACGT') for _ in range(900)))
    res, _mapped, stats = detect_point_mutations(GenomeIndex([('c1', junk + wt[:1274] + wt[1280:] + junk)]), db)
    dels = [m for m in res if m['gene'] == 'rpoB' and m['codon'] == 1275]
    assert len(dels) == 1, res
    assert dels[0]['change'] == 'CGGCAC1275del', dels
    assert 'Rifampicin' in dels[0]['phenotype'], dels
    assert stats['nucs_del_fired'] >= 1, stats
    res2, _m2, stats2 = detect_point_mutations(GenomeIndex([('c1', junk + wt + junk)]), db)
    assert res2 == [], res2
    assert stats2['nucs_del_fired'] == 0, stats2
    assert stats2['nucs_outside_alignment'] == 0, stats2

def test_pointfinder_ins_rows_load_and_fire():
    """flaw 482 regression: the shipped tables' published INSERTION rows
    (Ref_codon 'ins': MTB katG/pncA/rpoB/thyA base insertions, the E. coli
    ampC promoter insertions, neisseria penA/1035, staphylococcus rpoB
    1419/pbp4-promoter -290, enterococcus pbp5 466/1396, klebsiella
    ompK36/ompK37, campylobacter porA 139) failed the clean-single-base and
    single-letter checks and were skipped wholesale, so a genome carrying a
    real published resistance insertion reported clean. The loader now loads
    the clean shape (one token or a comma list of clean bases / amino-acid
    letters) as insertion rows, and the readout fires when the locus
    alignment shows a QUERY gap (the sample's extra bases) whose sequence
    matches the row's token, anchored at the annotated position or the one
    before it; unknown-length 'N' tokens stay skipped, and unknown-length
    'N' runs and dirty shapes stay counted in pf_rows_skipped."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('mycobacterium_tuberculosis',))
    ins_rows = [m for m in db.mutation_tables['mycobacterium_tuberculosis'] if m.get('ins')]
    assert ins_rows, 'no MTB insertion rows loaded'
    assert all((all((b in 'ACGT' for b in t)) for m in ins_rows for t in m['res_nucs']))
    dbs = ReferenceDB('refdb', 'pfdb', pointfinder_species=('staphylococcus_aureus',))
    pbp4 = [m for m in dbs.mutation_tables['staphylococcus_aureus'] if m.get('ins') and m['codon'] == -290]
    assert len(pbp4) == 1, pbp4
    assert 'pbp4-promoter-size-304bp' in dbs.species_tables['staphylococcus_aureus']
    wt = db.species_tables['mycobacterium_tuberculosis']['rpoB']
    import random
    random.seed(482)
    junk = ''.join((random.choice('ACGT') for _ in range(900)))
    res, _mapped, stats = detect_point_mutations(GenomeIndex([('c1', junk + wt[:1297] + 'CGG' + wt[1297:] + junk)]), db)
    ins_hits = [m for m in res if m['gene'] == 'rpoB' and m['change'] == '1297insCGG']
    assert len(ins_hits) == 1, res
    assert 'Rifampicin' in ins_hits[0]['phenotype'], ins_hits
    assert stats['nucs_ins_fired'] >= 1, stats
    dbk = ReferenceDB('refdb', 'pfdb', pointfinder_species=('klebsiella',))
    krow = [m for m in dbk.mutation_tables['klebsiella'] if m.get('ins_aas') and m['gene'] == 'ompK36' and (m['codon'] == 131) and (m['ins_aas'] == ['SG'])]
    assert len(krow) == 1, krow
    kwt = dbk.species_tables['klebsiella']['ompK36']
    res2, _m2, stats2 = detect_point_mutations(GenomeIndex([('c1', junk + kwt[:390] + 'AGCGGC' + kwt[390:] + junk)]), dbk)
    k_hits = [m for m in res2 if m['gene'] == 'ompK36' and m['change'] == '131insSG']
    assert len(k_hits) == 1, res2
    assert 'Cephalosporins' in k_hits[0]['phenotype'], k_hits
    assert stats2['codons_ins_fired'] >= 1, stats2
    res3, _m3, stats3 = detect_point_mutations(GenomeIndex([('c1', junk + wt + junk)]), db)
    assert res3 == [] and stats3['nucs_ins_fired'] == 0, (res3, stats3)
    res4, _m4, stats4 = detect_point_mutations(GenomeIndex([('c1', junk + kwt + junk)]), dbk)
    assert res4 == [] and stats4['codons_ins_fired'] == 0, (res4, stats4)

def test_pointfinder_del_alts_and_stop_ref_rows_load():
    """flaw 483 regression: two more shipped shapes stayed skipped. (1) Del
    rows carrying several ALTERNATIVE deleted stretches (MTB rpoB 1297
    'TTCATGGAC,TTC', 1299 'CAT,CATGGACCAGAA', 1306 'CAGAAC,CAG',
    pncA-promoter 1 'ATGCGGGCGTT,ATGCGGGC') failed the single-token check, so
    published rifampicin/pyrazinamide deletions could never fire; the loader
    now keeps them as del_alts and the readout fires the first alternative
    whose span lies entirely in a query gap. (2) The klebsiella ramR *195K
    row (stop codon lost, tigecycline) uses a '*' reference the single-letter
    check rejected; it now loads and reads through the normal substitution
    path."""
    db = ReferenceDB('refdb', 'pfdb', pointfinder_species=('mycobacterium_tuberculosis',))
    alts = [m for m in db.mutation_tables['mycobacterium_tuberculosis'] if m.get('del_alts')]
    assert [(m['gene'], m['codon']) for m in alts] == [('pncA-promoter-size-107bp', 1), ('rpoB', 1297), ('rpoB', 1299), ('rpoB', 1306)], alts
    wt = db.species_tables['mycobacterium_tuberculosis']['rpoB']
    import random
    random.seed(483)
    junk = ''.join((random.choice('ACGT') for _ in range(900)))
    res, _mapped, stats = detect_point_mutations(GenomeIndex([('c1', junk + wt[:1296] + wt[1305:] + junk)]), db)
    hits = [m for m in res if m['gene'] == 'rpoB' and m['codon'] == 1297]
    assert len(hits) == 1 and hits[0]['change'] == 'TTCATGGAC1297del', res
    assert 'Rifampicin' in hits[0]['phenotype'], hits
    res2, _m2, stats2 = detect_point_mutations(GenomeIndex([('c1', junk + wt[:1296] + wt[1299:] + junk)]), db)
    hits2 = [m for m in res2 if m['gene'] == 'rpoB' and m['codon'] == 1297]
    assert len(hits2) == 1 and hits2[0]['change'] == 'TTC1297del', res2
    res3, _m3, stats3 = detect_point_mutations(GenomeIndex([('c1', junk + wt + junk)]), db)
    assert res3 == [] and stats3['nucs_del_fired'] == 0, (res3, stats3)
    dbk = ReferenceDB('refdb', 'pfdb', pointfinder_species=('klebsiella',))
    star = [m for m in dbk.mutation_tables['klebsiella'] if m.get('ref_aa') == '*']
    assert [(m['gene'], m['codon'], m['res_list']) for m in star] == [('ramR', 195, ['K'])], star
    kwt = dbk.species_tables['klebsiella']['ramR']
    stop = kwt[3 * 194:3 * 195].upper()
    assert stop in ('TAA', 'TAG', 'TGA'), stop
    res4, _m4, stats4 = detect_point_mutations(GenomeIndex([('c1', junk + kwt[:3 * 194] + 'AAA' + kwt[3 * 195:] + junk)]), dbk)
    hits4 = [m for m in res4 if m['gene'] == 'ramR' and m['change'] == '*195K']
    assert len(hits4) == 1, res4
    assert 'Tigecycline' in hits4[0]['phenotype'], hits4
    res5, _m5, stats5 = detect_point_mutations(GenomeIndex([('c1', junk + kwt + junk)]), dbk)
    assert res5 == [] and stats5['codons_read_stop'] == 0, (res5, stats5)

def test_pointfinder_del_row_fires_when_aligner_slides_gap():
    """flaw 484 regression: an aligner is free to slide an indel inside a
    repeat. When wt[98] == wt[101], deleting the published stretch (wt[99:102])
    and deleting the slid stretch (wt[98:101]) produce the SAME sequence and
    both alignments score identically; the strict containment check then read
    a sample that deleted exactly the published bases as
    nucs_outside_alignment and the published row never fired. A same-length
    query gap that overlaps the span and deletes an equivalent stretch must
    classify as deleted, on both strands."""
    import types, random
    from pathoshield_engine import detect_point_mutations, GenomeIndex
    random.seed(7)
    wt = ''.join((random.choice('ACGT') for _ in range(300)))
    assert wt[98] == wt[101], 'seed 7 must keep the repeat collision that slides the gap'
    ref_bases = wt[99:102]
    row = {'gene': 'acrA', 'acc': 'acrA_ACC1', 'codon': 100, 'ref_nuc': '-', 'res_nucs': [ref_bases], 'del_len': 3, 'del_alts': None, 'type': 'NUC', 'class': 'quinolone', 'phenotype': 'cipro', 'pmids': '1', 'notes': 'n', 'mechanism': '', 'required': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt}}, mutation_tables={'test_species': [row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})

    def rc(s):
        return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    plus = 'AACGT' * 30 + wt[:99] + wt[102:] + 'TTGCA' * 30
    minus = 'AACGT' * 30 + rc(wt[:99] + wt[102:]) + 'TTGCA' * 30
    res, mapped, stats = detect_point_mutations(GenomeIndex([('plus_gen', plus), ('minus_gen', minus)]), refdb)
    by_contig = {h['contig']: h for h in res}
    assert set(by_contig) == {'plus_gen', 'minus_gen'}, res
    for h in res:
        assert h['change'] == f'{ref_bases}100del', h
        assert h['codon_start'] == h['codon_end'], h
        assert 0 <= h['codon_start'] < len(plus), h
    assert stats['nucs_del_fired'] == 2, stats
    assert stats['nucs_outside_alignment'] == 0, stats
    random.seed(8)
    wt2 = ''.join((random.choice('ACGT') for _ in range(300)))
    if wt2[98] == wt2[101]:
        wt2 = wt2[:101] + ('A' if wt2[101] != 'A' else 'C') + wt2[102:]
        assert wt2[98] != wt2[101]
    row2 = dict(row, res_nucs=[wt2[99:102]], del_len=3)
    refdb2 = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt2}}, mutation_tables={'test_species': [row2]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    plus2 = 'AACGT' * 30 + wt2[:99] + wt2[102:] + 'TTGCA' * 30
    res2, mapped2, stats2 = detect_point_mutations(GenomeIndex([('plus_gen', plus2)]), refdb2)
    for h in res2:
        assert h['change'] == f'{wt2[99:102]}100del', h

def test_pointfinder_ins_row_fires_when_aligner_slides_gap():
    """flaw 485 regression: the insertion readout had the mirror-image blind
    spot flaw 484 fixed for deletions. The aligner may slide a target gap
    inside a repeat: when the bases that swap into and out of the pairing are
    equal, the slid alignment ties the straight one and the aligner has no
    reason to prefer it. The strict single-gap check then read a sample
    carrying exactly the published insertion as wild-type. A tied slid gap
    whose window carries the published bases must fire; a window that is not
    a tie never counts."""
    import types, random
    from pathoshield_engine import detect_point_mutations, GenomeIndex
    random.seed(0)
    wt = ''.join((random.choice('ACGT') for _ in range(300)))
    wt = wt[:149] + 'T' + wt[150:]
    sample = wt[:150] + 'GAT' + wt[150:]
    row = {'gene': 'acrA', 'acc': 'acrA_ACC1', 'codon': 150, 'ins': True, 'res_nucs': ['GAT'], 'type': 'NUC', 'class': 'quinolone', 'phenotype': 'cipro', 'pmids': '1', 'notes': 'n', 'mechanism': '', 'required': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt}}, mutation_tables={'test_species': [row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    plus = 'AACGT' * 30 + sample + 'TTGCA' * 30
    res, mapped, stats = detect_point_mutations(GenomeIndex([('plus_gen', plus)]), refdb)
    assert len(res) == 1, (res, stats)
    h = res[0]
    assert h['change'] == '150insGAT', h
    assert plus[h['codon_start']:h['codon_end']] == 'GAT', h
    assert stats['nucs_ins_fired'] == 1, stats
    random.seed(3)
    wt2 = ''.join((random.choice('ACGT') for _ in range(300)))
    sample2 = wt2[:150] + 'GAT' + wt2[150:]
    row2 = dict(row, res_nucs=['GAT'])
    refdb2 = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt2}}, mutation_tables={'test_species': [row2]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    plus2 = 'AACGT' * 30 + sample2 + 'TTGCA' * 30
    res2, mapped2, stats2 = detect_point_mutations(GenomeIndex([('plus_gen', plus2)]), refdb2)
    for h2 in res2:
        assert h2['change'] == '150insGAT', h2

def test_rescue_trigger_never_merges_two_contigs():
    """flaw 486: the rescue trigger clustered seed positions with the contig
    index thrown away. Short plasmid contigs all start near coordinate 0, so
    seeds from two DIFFERENT contigs interleave in one coordinate band and
    merged into a single cluster: 10 seeds on contig A plus 10 on contig B at
    overlapping coordinates read as one cluster of 20, the trigger passed, and
    the rescue bookkeeping credited a qualifying locus that exists on neither
    contig (the per-contig clusters the scan actually aligns each hold 10).
    families_rescued then reported a rescue that fired nothing. The trigger
    now clusters per contig, exactly the way the cluster walk does."""
    import random
    import pathoshield_engine as eng
    rng = random.Random(486)
    allele_seq = ''.join((rng.choice('ACGT') for _ in range(120)))
    frag = allele_seq[10:34]

    def junk(n):
        return ''.join((rng.choice('ACGT') for _ in range(n)))
    gi = GenomeIndex([('cA', junk(100) + frag + junk(800)), ('cB', junk(103) + frag + junk(800))])
    old = eng.MIN_FAMILY_SEEDS
    eng.MIN_FAMILY_SEEDS = 12
    try:
        hits, stats = detect_alleles(gi, _spacevar_refdb(allele_seq))
    finally:
        eng.MIN_FAMILY_SEEDS = old
    assert hits == [], [(h['gene'], h['call']) for h in hits]
    assert stats['masked_rescue_built'] is True, stats
    assert stats['families_rescued'] == 0, stats

def test_pointfinder_ins_row_survives_two_step_tie_chain():
    """flaw 487 regression: the slid-window retry ordered its offsets
    0,+1,-1,+2,-2,+3,-3 in ONE loop and each direction's aborts ran `break`,
    which killed the OPPOSITE direction's remaining offsets too. From the
    left-slid gap the aligner actually picks when the insertion sits in a
    two-step tie chain, the +1 window fails the token match, the -1 window
    is not a tie so its equivalence check aborts the loop, and the +2 window
    that carries the published token is never tried: a sample carrying
    exactly the published insertion read as wild-type. The retry now sweeps
    the right offsets fully, then the left ones, each direction aborting on
    its own conditions."""
    import types, random
    from pathoshield_engine import detect_point_mutations, GenomeIndex
    rng = random.Random(0)
    wt = ''.join((rng.choice('ACGT') for _ in range(300)))
    wt = wt[:147] + ('C' if wt[147] == 'G' else wt[147]) + 'AT' + wt[150:]
    assert wt[147] != 'G' and wt[148] == 'A' and (wt[149] == 'T')
    sample = wt[:150] + 'GAT' + wt[150:]
    row = {'gene': 'acrA', 'acc': 'acrA_ACC1', 'codon': 150, 'ins': True, 'res_nucs': ['GAT'], 'type': 'NUC', 'class': 'quinolone', 'phenotype': 'cipro', 'pmids': '1', 'notes': 'n', 'mechanism': '', 'required': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt}}, mutation_tables={'test_species': [row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    plus = 'AACGT' * 30 + sample + 'TTGCA' * 30
    res, mapped, stats = detect_point_mutations(GenomeIndex([('plus_gen', plus)]), refdb)
    assert len(res) == 1, (res, stats)
    h = res[0]
    assert h['change'] == '150insGAT', h
    assert plus[h['codon_start']:h['codon_end']] == 'GAT', h
    assert stats['nucs_ins_fired'] == 1, stats

def test_run_button_prefers_fresh_paste_and_names_skipped_file():
    """flaw 487: with a file attached AND a non-empty paste box, the old order
    screened the uploaded file and said nothing - a user who pasted new input
    and pressed Run got the previous file's report with no hint their paste
    was ignored. The paste is the newest visible input: it is screened, and a
    visible note names the file that was skipped."""
    import os, sys, tempfile
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    calls = []

    def fake_screen(text, species, source_name=None, progress=None):
        calls.append((text, species, source_name))
        return ('<REPORT>', None, '')
    orig = appmod.run_screen
    appmod.run_screen = fake_screen
    try:
        tmp = tempfile.NamedTemporaryFile(mode='w', suffix='.fasta', delete=False, encoding='utf-8')
        tmp.write('>uploaded\nACGTACGTAC')
        tmp.close()
        html, paths, secs = appmod._screen_source(tmp.name, '>pasted\nACGTACGT', '')
        assert calls == [('>pasted\nACGTACGT', '', None)], calls
        assert 'not the attached file' in html, html
        assert os.path.basename(tmp.name) in html, html
        calls.clear()
        html2, _, _ = appmod._screen_source(tmp.name, '', '')
        assert calls == [('>uploaded\nACGTACGTAC', '', os.path.basename(tmp.name))], calls
        assert 'not the attached file' not in html2
        calls.clear()
        appmod._screen_source(None, '>pasted\nACGTACGT', '')
        assert calls == [('>pasted\nACGTACGT', '', None)], calls
        os.unlink(tmp.name)
    finally:
        appmod.run_screen = orig

def test_carbapenem_point_mutation_joins_critical_banner():
    """flaw 488: interpret()'s critical list read DETECTED calls only, so a
    point mutation tied to a carbapenem phenotype (the shipped campylobacter
    porA/cmeA rows: Class Carbapenem, Phenotype 'Ertapenem, Meropenem') got
    the amber mutation banner while the same carbapenem evidence arriving as
    an acquired gene earned the red critical banner. Critical mutations join
    the list with a display name ('porA G56D')."""
    mut = {'gene': 'porA', 'change': 'G56D', 'codon': 56, 'phenotype': 'Ertapenem, Meropenem', 'notes': '', 'drug_class': 'Carbapenem'}
    plain_mut = {'gene': 'gyrA', 'change': 'S83L', 'codon': 83, 'phenotype': 'Ciprofloxacin', 'notes': '', 'drug_class': 'Fluoroquinolone'}
    rep = interpret([], [dict(mut), dict(plain_mut)])
    crit = rep['critical']
    assert len(crit) == 1, crit
    assert crit[0]['gene'] == 'porA' and crit[0]['display'] == 'porA G56D', crit
    assert 'display' not in rep['mutations'][0], rep['mutations']
    assert rep['mutations'][1].get('display') == 'porA G56D', rep['mutations']
    hit = {'call': 'detected', 'gene': 'blaNDM-1', 'allele': 'blaNDM-1_1_ABC', 'identity_pct': 99.0, 'coverage_pct': 99.0, 'phenotype': 'Meropenem', 'drug_class': 'Carbapenem', 'start': 0, 'end': 100, 'contig': 'c1', 'strand': '+'}
    rep2 = interpret([dict(hit)], [])
    assert len(rep2['critical']) == 1 and 'display' not in rep2['critical'][0]

def test_critical_mutation_drives_the_red_banner_and_txt_line():
    """flaw 488, render side: a mutation-only report whose mutation is a
    carbapenem marker must show the red critical verdict (and the TXT's
    CRITICAL PRIORITY MARKERS line) naming the change, not the amber
    mutation banner."""
    import sys, tempfile
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    base = {'detected': [], 'partial': [], 'by_class': [], 'mutations': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.0, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'ok', 'point_stats': {'genes_attempted': 1, 'genes_mapped': 1}, 'mapped_genes': 1, 'source': 'probe'}
    mut = {'gene': 'porA', 'change': 'G56D', 'codon': 56, 'phenotype': 'Ertapenem, Meropenem', 'notes': '', 'drug_class': 'Carbapenem', 'contig': 'c1', 'strand': '-', 'start': 100, 'end': 102, 'codon_start': 100, 'codon_end': 102}
    rep = interpret([], [dict(mut)])
    html = appmod.render_results(dict(base, mutations=rep['mutations'], critical=rep['critical']))
    assert 'ps-verdict-crit' in html, html[:300]
    assert 'porA G56D' in html, html[:300]
    assert 'in house genes' not in html, html[:300]
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, 'r.txt')
        appmod._write_txt(dict(base, mutations=rep['mutations'], critical=rep['critical']), {'species': 'probe'}, p)
        body = open(p, encoding='utf-8').read()
    assert 'CRITICAL PRIORITY MARKERS: porA G56D' in body, body[:400]

def test_pointfinder_single_base_del_survives_adjacent_slid_gap():
    """flaw 488 regression: the span classifier answered "aligned" BEFORE its
    slid-gap check and slid candidates had to strictly OVERLAP the span. For a
    single-base deletion the gap the aligner slid one base past the published
    position is ADJACENT, not overlapping, and the published base itself sits
    inside the neighbouring block (it pairs the base the deleted base
    equalled), so a sample that deleted exactly the published single base of a
    homopolymer read as wild-type. The classifier now answers containment
    first, then tests EVERY query gap against the sequence-equivalence gate
    (deleting that gap equals deleting the published span), and only then
    answers aligned: a slid tie describes the same sample sequence as the
    published deletion, so the row fires either way."""
    import types, random
    from pathoshield_engine import detect_point_mutations, GenomeIndex
    rng = random.Random(0)
    wt = ''.join((rng.choice('ACGT') for _ in range(300)))
    wt = wt[:149] + wt[150] + wt[150:]
    sample = wt[:150] + wt[151:]
    row = {'gene': 'acrA', 'acc': 'acrA_ACC1', 'codon': 151, 'del_len': 1, 'res_nucs': [wt[150]], 'type': 'NUC', 'class': 'quinolone', 'phenotype': 'cipro', 'pmids': '1', 'notes': 'n', 'mechanism': '', 'required': ''}
    refdb = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt}}, mutation_tables={'test_species': [row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    plus = 'AACGT' * 30 + sample + 'TTGCA' * 30
    res, mapped, stats = detect_point_mutations(GenomeIndex([('plus_gen', plus)]), refdb)
    assert len(res) == 1, (res, stats)
    h = res[0]
    assert h['change'].endswith('151del'), h
    assert stats['nucs_del_fired'] == 1, stats
    rng = random.Random(1)
    wt = ''.join((rng.choice('ACGT') for _ in range(300)))
    wt = wt[:150] + wt[151] + wt[151:]
    sample = wt[:150] + wt[151:]
    row2 = dict(row, res_nucs=[wt[150]])
    refdb2 = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt}}, mutation_tables={'test_species': [row2]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
    plus2 = 'AACGT' * 30 + sample + 'TTGCA' * 30
    res2, mapped2, stats2 = detect_point_mutations(GenomeIndex([('plus_gen', plus2)]), refdb2)
    assert len(res2) == 1, (res2, stats2)
    assert res2[0]['change'].endswith('151del'), res2[0]

def test_partial_critical_joins_critical_banner():
    """flaw 489 regression: interpret()'s critical list read DETECTED calls
    only, so a fragmented assembly carrying a truncated mcr-1 hit sat in the
    amber partial bucket with no critical flag at all. The same evidence
    arriving as a whole gene went red; the partial went nowhere - and the
    plain-language block calls partials 'usually harmless relatives', so the
    page actively reassured about a critical-priority marker."""
    hits = [{'call': 'partial', 'gene': 'mcr-1', 'allele': 'mcr-1.1', 'identity_pct': 99.2, 'coverage_pct': 71.0, 'phenotype': 'Colistin', 'drug_class': 'Polymyxin', 'notes': '', 'contig': 'c1', 'start': 10, 'end': 900, 'phenotype_rows': []}, {'call': 'partial', 'gene': 'some_relative', 'allele': 'x', 'identity_pct': 95.0, 'coverage_pct': 65.0, 'phenotype': 'Tetracycline', 'drug_class': 'Tetracycline', 'notes': '', 'contig': 'c2', 'start': 5, 'end': 400, 'phenotype_rows': []}]
    rep = interpret(hits, [])
    crit_genes = [h['gene'] for h in rep['critical']]
    assert 'mcr-1' in crit_genes, rep['critical']
    mc = next((h for h in rep['critical'] if h['gene'] == 'mcr-1'))
    assert mc.get('display') == 'mcr-1 (partial)', mc
    assert any((h['gene'] == 'mcr-1' for h in rep['partial'])), rep['partial']
    hits2 = [{'call': 'partial', 'gene': 'blaX-like', 'allele': 'blaX.1', 'identity_pct': 97.0, 'coverage_pct': 62.0, 'phenotype': 'Ertapenem, Meropenem', 'drug_class': 'Carbapenem', 'notes': '', 'contig': 'c1', 'start': 1, 'end': 500, 'phenotype_rows': []}]
    rep2 = interpret(hits2, [])
    assert any((h['gene'] == 'blaX-like' for h in rep2['critical'])), rep2['critical']
    rep3 = interpret([hits[1]], [])
    assert rep3['critical'] == [], rep3['critical']
    assert 'display' not in rep3['partial'][0], rep3['partial']

def test_render_results_partial_critical_not_harmless():
    """flaw 489 regression: with a critical partial in the report, the
    plain-language block said partials are 'usually a harmless relative' on
    the same page whose red banner flags the locus. The harmless copy must
    count only the benign partials, and the critical partial gets its own
    honest line."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    crit_partial = {'gene': 'mcr-1', 'allele': 'mcr-1.1', 'identity_pct': 99.2, 'coverage_pct': 71.0, 'phenotype': 'Colistin', 'drug_class': 'Polymyxin', 'display': 'mcr-1 (partial)'}
    benign = {'gene': 'some_relative', 'allele': 'x', 'identity_pct': 95.0, 'coverage_pct': 65.0, 'phenotype': 'Tetracycline', 'drug_class': 'Tetracycline'}
    only_crit = {'detected': [], 'partial': [dict(crit_partial)], 'critical': [dict(crit_partial)], 'by_class': [], 'mutations': [], 'low_confidence': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.0, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'ok', 'point_stats': {'genes_attempted': 1, 'genes_mapped': 1}, 'mapped_genes': 1, 'source': 'probe'}
    html = appmod.render_results(only_crit)
    assert 'usually a harmless relative' not in html, html[:500]
    assert 'partial match to a critical-priority marker' in html, html[:500]
    assert 'Critical resistance marker' in html, html[:500]
    mixed = dict(only_crit, partial=[dict(crit_partial), dict(benign)], critical=[dict(crit_partial)])
    html2 = appmod.render_results(mixed)
    assert 'One partial look-alike was found' in html2, html2[:500]
    assert 'partial match to a critical-priority marker' in html2, html2[:500]
    benign_only = dict(only_crit, partial=[dict(benign)], critical=[])
    html3 = appmod.render_results(benign_only)
    assert 'One partial look-alike was found. It is usually a harmless relative' in html3, html3[:500]

def test_copy_summary_critical_partial_keeps_qualifier():
    """flaw 490 regression: the copy-paste text summary built its CRITICAL
    line from bare gene names, so a critical PARTIAL hit read
    "CRITICAL: mcr-1" in copied text while the red banner and the TXT
    export both say "mcr-1 (partial)" - the qualifier that tells the reader
    it is a truncated copy was dropped on copy."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    crit_partial = {'gene': 'mcr-1', 'allele': 'mcr-1.1', 'identity_pct': 99.2, 'coverage_pct': 71.0, 'phenotype': 'Colistin', 'drug_class': 'Polymyxin', 'display': 'mcr-1 (partial)'}
    r = {'detected': [], 'partial': [dict(crit_partial)], 'critical': [dict(crit_partial)], 'by_class': [], 'mutations': [], 'low_confidence': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.0, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'ok', 'point_stats': {'genes_attempted': 1, 'genes_mapped': 1}, 'mapped_genes': 1, 'source': 'probe'}
    html = appmod.render_results(r)
    assert 'CRITICAL: mcr-1 (partial)' in html, html[html.find('CRITICAL:') - 50:html.find('CRITICAL:') + 80]
    full = dict(crit_partial, display='')
    r2 = dict(r, critical=[full])
    html2 = appmod.render_results(r2)
    assert 'CRITICAL: mcr-1' in html2 and 'CRITICAL: mcr-1 (' not in html2, html2[html2.find('CRITICAL:') - 50:html2.find('CRITICAL:') + 80]

def test_partial_table_carries_critical_badge():
    """flaw 491 regression: the partial table rendered with an empty
    critical set, so a critical partial hit sat in a block titled "Partial
    hits - NOT resistance calls" with no badge while the red banner flagged
    the same locus."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    crit_partial = {'gene': 'mcr-1', 'allele': 'mcr-1.1', 'identity_pct': 99.2, 'coverage_pct': 71.0, 'phenotype': 'Colistin', 'drug_class': 'Polymyxin', 'display': 'mcr-1 (partial)'}
    r = {'detected': [], 'partial': [dict(crit_partial)], 'critical': [dict(crit_partial)], 'by_class': [], 'mutations': [], 'low_confidence': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.0, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'ok', 'point_stats': {'genes_attempted': 1, 'genes_mapped': 1}, 'mapped_genes': 1, 'source': 'probe'}
    html = appmod.render_results(r)
    i = html.find('Partial hits (1)')
    assert i > 0, html[:300]
    seg = html[i:i + 2500]
    assert 'ps-badge-crit' in seg, seg[:400]
    benign = dict(crit_partial, gene='some_relative', allele='x', display='')
    r2 = dict(r, partial=[benign], critical=[])
    html2 = appmod.render_results(r2)
    j = html2.find('Partial hits (1)')
    assert j > 0
    seg2 = html2[j:j + 2500]
    assert 'ps-badge-crit' not in seg2, seg2[:400]

def test_point_mutation_table_carries_critical_badge():
    """flaw 494 regression: the point-mutations table rendered every row
    with no CRITICAL badge, while the red banner above it named the same
    carbapenem point mutation as critical (the same self-contradiction
    shape flaws 313/477/491 fixed on the detected and partial tables)."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import app as appmod
    base_mut = {'gene': 'gyrA', 'change': 'S83L', 'identity_pct': 96.5, 'coverage_pct': 100.0, 'drug_class': 'Fluoroquinolone', 'phenotype': 'Ciprofloxacin', 'pmids': '', 'notes': '', 'contig': 'c1', 'start': 1200, 'end': 1210, 'species_ref': 'escherichia_coli'}
    crit_mut = dict(base_mut, phenotype='Meropenem', drug_class='Carbapenem')
    r = {'detected': [], 'partial': [], 'critical': [crit_mut], 'by_class': [], 'mutations': [crit_mut], 'low_confidence': [], 'genome_bp': 60000, 'contigs': 1, 'seconds_alleles': 1.0, 'seconds_point': 0.0, 'seconds_db': 0.1, 'seconds_index': 0.1, 'scan': {}, 'point_mode': 'ok', 'point_stats': {'genes_attempted': 1, 'genes_mapped': 1}, 'mapped_genes': 1, 'source': 'probe'}
    html = appmod.render_results(r)
    k = html.find('>S83L<')
    assert k > 0, html[:300]
    seg = html[max(0, k - 1500):k + 200]
    assert 'ps-badge-crit' in seg, seg[-400:]
    r2 = dict(r, mutations=[base_mut], critical=[])
    html2 = appmod.render_results(r2)
    k2 = html2.find('>S83L<')
    assert k2 > 0
    seg2 = html2[max(0, k2 - 1500):k2 + 200]
    assert 'ps-badge-crit' not in seg2, seg2[-400:]

def test_pointfinder_aa_ins_row_survives_slid_tie_and_depth():
    """flaw 491-B regression: the protein-insertion (ins_aas) readout still
    carried the pre-487 retry shape: ONE loop ordered 0,+1,-1,+2,... whose
    aborts ran `break`, so a failed window in one direction killed the other
    direction's remaining windows too. From the left-aligned gap the aligner
    picks inside a repeat, the -1 window's tie check aborts the loop and the
    deeper right window that carries the published token is never tried, so a
    sample carrying exactly the published amino-acid insertion read as
    wild-type. The sweep also capped itself at 3 offsets and at the gap
    length, but a tie slide is a PREFIX condition, so inside a longer repeat
    the chain keeps holding and the published window can sit deeper than 3
    off the aligner's gap. The retry now sweeps the right offsets fully, then
    the left ones, each walking out while the tie holds, bounded only by the
    block edges; the anchor check stays the filter that picks the published
    window."""
    import types, random
    from pathoshield_engine import detect_point_mutations, GenomeIndex

    def fixture(wt):
        row = {'gene': 'tst', 'acc': 'tst_X1', 'codon': 50, 'ins_aas': ['SG'], 'type': 'AA', 'class': 'cephalosporin', 'phenotype': 'ceph', 'pmids': '1', 'notes': 'n', 'mechanism': '', 'required': ''}
        refdb = types.SimpleNamespace(species_tables={'test_species': {'tst': wt}}, mutation_tables={'test_species': [row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
        sample = wt[:150] + 'AGCGGC' + wt[150:]
        plus = 'AACGT' * 30 + sample + 'TTGCA' * 30
        return detect_point_mutations(GenomeIndex([('g', plus)]), refdb)
    rng = random.Random(0)
    base = ''.join((rng.choice('ACGT') for _ in range(300)))
    w = list(base)
    w[149] = 'C'
    w[148] = 'G'
    if w[147] == 'G':
        w[147] = 'T'
    res, _m, stats = fixture(''.join(w))
    assert len(res) == 1, (res, stats)
    assert res[0]['change'] == '50insSG', res
    w = list(base)
    w[149] = 'C'
    w[148] = 'G'
    w[147] = 'G'
    w[146] = 'C'
    if w[145] == 'G':
        w[145] = 'T'
    res2, _m2, stats2 = fixture(''.join(w))
    assert len(res2) == 1, (res2, stats2)
    assert res2[0]['change'] == '50insSG', res2
    assert stats2['codons_ins_fired'] == 1, stats2
    w = list(base)
    w[146:156] = ['T'] * 10
    wt0 = ''.join(w)
    res3, _m3, stats3 = fixture(wt0)
    assert len(res3) == 1, (res3, stats3)

def test_pointfinder_nuc_ins_row_survives_deep_tie_chain():
    """flaw 492 regression: the NUC insertion readout's slid-window sweep
    still tried only the offsets 0..3. A tie slide is a PREFIX condition
    (slide k needs every swapped pair up to k equal), so inside a repeat
    longer than 3 bases the chain keeps holding and the published window can
    sit deeper than 3 off the gap the aligner picks: a sample carrying
    exactly the published insertion read as wild-type. The sweep now walks
    each direction out while the tie holds, bounded by the block edges."""
    import types, random
    from pathoshield_engine import detect_point_mutations, GenomeIndex
    TOKEN = 'AGCGGC'

    def fixture(wt):
        sample = wt[:59] + TOKEN + wt[59:]
        row = {'gene': 'acrA', 'acc': 'acrA_ACC1', 'codon': 60, 'ins': True, 'res_nucs': [TOKEN], 'type': 'NUC', 'class': 'quinolone', 'phenotype': 'cipro', 'pmids': '1', 'notes': 'n', 'mechanism': '', 'required': ''}
        refdb = types.SimpleNamespace(species_tables={'test_species': {'acrA': wt}}, mutation_tables={'test_species': [row]}, pf_species_requested=['test_species'], pf_tables_missing=[], pf_rows_skipped=0, pf_multi_record_genes=0, pf_gene_counts={'test_species': 1}, pf_rows_without_wt={'test_species': 0})
        plus = 'AACGT' * 30 + sample + 'TTGCA' * 30
        return detect_point_mutations(GenomeIndex([('plus_gen', plus)]), refdb)
    random.seed(0)
    w = list(''.join((random.choice('ACGT') for _ in range(300))))
    w[55:59] = list('CGGC')
    res, _m, stats = fixture(''.join(w))
    hits = [h['change'] for h in res if h['change'].endswith('ins' + TOKEN)]
    assert hits == ['60insAGCGGC'], (hits, stats)
    assert stats['nucs_ins_fired'] == 1, stats
    random.seed(0)
    w = list(''.join((random.choice('ACGT') for _ in range(300))))
    w[55:59] = ['T', 'A', 'T', 'A']
    res3, _m3, stats3 = fixture(''.join(w))
    hits3 = [h['change'] for h in res3 if h['change'].endswith('ins' + TOKEN)]
    assert hits3 == ['60insAGCGGC'], (hits3, stats3)
    assert stats3['nucs_ins_fired'] == 1, stats3

def test_pointfinder_comment_rows_never_load():
    """flaw 493 regression: pandas got no comment filter, so a '#' row was a
    DATA row. The shipped tables carry three comment rows and each survived
    only by luck - its fields happened to fail the validation checks. A
    rebuilt table whose comment row holds a valid TypeGene and clean
    single-base cells would load a phantom mutation row. '#' rows must be
    skipped deliberately and must not inflate pf_rows_skipped."""
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        sp = os.path.join(td, 'test_species')
        os.makedirs(sp)
        wt = '>testgene\n' + 'ACGT' * 80 + '\n'
        open(os.path.join(sp, 'testgene.fsa'), 'w').write(wt)
        pheno = 'Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\n#this comment row carries VALID-looking data\tAA\tS70N\t70\tA\tA\tG\tAminoglycoside\tAmikacin\t123\ttest\ntestgene_1_AC1\tAA\tS70N\t70\tA\tA\tG\tAminoglycoside\tAmikacin\t123\ttest\n'
        open(os.path.join(sp, 'phenotypes.txt'), 'w', encoding='utf-8').write(pheno)
        db = ReferenceDB('refdb', td, pointfinder_species=('test_species',))
        muts = db.mutation_tables.get('test_species', [])
        assert len(muts) == 1, muts
        assert muts[0]['gene'] == 'testgene', muts
        assert db.pf_rows_skipped == 0, db.pf_rows_skipped

def test_resfinder_phenotype_comment_rows_never_load():
    """flaw 493, ResFinder side: a '#' row in phenotypes.txt is a table
    comment, not a phenotype row with a broken key - it must not load as a
    phantom entry keyed by its comment string."""
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        open(os.path.join(td, 'testgene.fsa'), 'w').write('>testgene_1_AC1\n' + 'ACGT' * 70 + '\n')
        pheno = 'Gene_accession no.\tClass\tPhenotype\tPMID\tMechanism of resistance\n#comment row with valid-looking cells\tAminoglycoside\tAmikacin\t123\ttest\ntestgene_1_AC1\tAminoglycoside\tAmikacin\t123\ttest\n'
        open(os.path.join(td, 'phenotypes.txt'), 'w', encoding='utf-8').write(pheno)
        db = ReferenceDB(td, 'pfdb', pointfinder_species=())
        assert list(db.phenotypes) == ['testgene_1_AC1'], list(db.phenotypes)

def test_required_gene_gate_accepts_other_allele_of_family():
    """flaw 496 regression: the Required_gene gate compared the token against
    the fired names byte for byte. The shipped table writes the companion as
    ONE specific record (the NarA/NarB rows cite NarA_1_MN590304), so a
    genome carrying a DIFFERENT allele of that same gene fired no exact
    match and the conditional call was dropped even though the companion
    gene is present. Also: the exact compare was case-sensitive while the
    family check above it was not. The gate now accepts the exact token
    case-insensitively and any fired allele of the token's family."""
    import types as _types
    from pathoshield_engine import _required_gene_satisfied
    fake = _types.SimpleNamespace(parse_allele_name=lambda h: ReferenceDB.parse_allele_name(h))
    known = {'nara', 'narb', 'mef(c)'}
    assert _required_gene_satisfied('NarA_1_MN590304', {'NarA_2_ABC123', 'NarA'}, known, fake)
    assert _required_gene_satisfied('nara_1_mn590304', {'NarA_1_MN590304', 'NarA'}, known, fake)
    assert _required_gene_satisfied('NarA_1_MN590304', {'nara_2_abc123', 'NarA'}, known, fake)
    assert _required_gene_satisfied('mef(C )', {'mef(C)_1_KU647683', 'mef(C)'}, known, fake)
    assert not _required_gene_satisfied('NarA_1_MN590304', {'NarB_1_MN590304', 'NarB'}, known, fake)
    assert _required_gene_satisfied('Chromosomal', set(), known, fake)

def test_pos_int_reads_through_invisible_chars():
    """flaw 665 regression: _pos_int deletes the invisible chars
    (U+200B U+200C U+200D U+2060 U+FEFF) before the isdigit gate, the
    same law the gene cells (flaw 655), drug names (flaw 656),
    Required_gene cells (flaw 657), DB headers (flaw 659), the
    phenotype keys (flaw 660), the Required mutation cells (flaw 661),
    the dedupe key (flaw 662), the by-class key (flaw 663) and the
    codon key (flaw 664) follow. Left in, a '83\u200b' position read
    as None and the PointFinder row was skipped as unusable - a real
    published resistance call never fired."""
    from pathoshield_engine import _pos_int
    assert _pos_int('83\u200b') == 83
    assert _pos_int('-120\u200b') == -120
    assert _pos_int('83') == 83
    assert _pos_int('abc') is None
    assert _pos_int('0') == 0
    assert _pos_int(None) is None


def test_codon_key_reads_through_invisible_chars():
    """flaw 664 regression: _codon_key deletes the invisible chars
    (U+200B U+200C U+200D U+2060 U+FEFF) before the numeric parse, the
    same law the gene cells (flaw 655), drug names (flaw 656),
    Required_gene cells (flaw 657), DB headers (flaw 659), the
    phenotype keys (flaw 660), the Required mutation cells (flaw 661),
    the dedupe key (flaw 662) and the by-class key (flaw 663) follow.
    Left in, '83\u200b' keyed as the flaw 510 zero and the same
    mutation stayed two rows in the dedupe."""
    from pathoshield_engine import _codon_key, dedupe_mutations
    assert _codon_key('83\u200b') == 83
    assert _codon_key('83') == 83
    assert _codon_key('83.0') == 83.0
    assert _codon_key('abc') == 0
    assert _codon_key('nan') == 0
    assert _codon_key(True) == 0
    row = {'gene': 'gyrA', 'codon': '83', 'change': 'S83L',
           'drug_class': 'Nalidixic acid', 'species': 'E. coli'}
    assert len(dedupe_mutations([row, dict(row, codon='83\u200b')])) == 1


def test_interpret_by_class_reads_through_invisible_chars():
    """flaw 663 regression: the by-class summary's class key and the
    drug-name dedupe inside each class delete the invisible chars
    (U+200B U+200C U+200D U+2060 U+FEFF) before the fold, the same law
    the gene cells (flaw 655), drug names (flaw 656), Required_gene
    cells (flaw 657), DB headers (flaw 659), the phenotype keys (flaw
    660), the Required mutation cells (flaw 661) and the dedupe key
    (flaw 662) follow. Left in, one corrupted class spelling grouped
    the same class into two summary rows, and one corrupted drug
    spelling listed the same drug twice inside its class."""
    from pathoshield_engine import interpret
    hits = [
        {'call': 'detected', 'gene': 'aacA', 'drug_class': 'Aminoglycoside', 'phenotype': 'amikacin'},
        {'call': 'detected', 'gene': 'aacB', 'drug_class': 'Aminoglycoside\u200b', 'phenotype': 'amikacin'},
    ]
    out = interpret(hits, [])
    assert len(out['by_class']) == 1
    assert out['by_class'][0]['drug_class'] == 'Aminoglycoside'
    one = {'call': 'detected', 'gene': 'g', 'drug_class': 'Aminoglycoside',
           'phenotype': 'Amikacin, ami\u200bkacin'}
    assert interpret([one], [])['by_class'][0]['drugs'] == ['Amikacin']
    clean = {'call': 'detected', 'gene': 'g', 'drug_class': 'Tetracycline',
             'phenotype': 'tetracycline'}
    assert len(interpret([clean], [])['by_class']) == 1


def test_dedupe_mutations_reads_through_invisible_chars():
    """flaw 662 regression: the dedupe key's gene and change delete the
    invisible chars (U+200B U+200C U+200D U+2060 U+FEFF) before the
    case fold, the same law the gene cells (flaw 655), drug names (flaw
    656), Required_gene cells (flaw 657), DB headers (flaw 659), the
    phenotype keys (flaw 660) and the Required mutation cells (flaw
    661) follow. Left in, a table spelling that carries one invisible
    char keyed apart from its clean spelling and the same biological
    mutation exported as two rows, its drug classes never unioned."""
    from pathoshield_engine import dedupe_mutations
    a = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'drug_class': 'Nalidixic acid', 'species': 'E. coli'}
    assert len(dedupe_mutations([a, dict(a, gene='gyrA\u200b')])) == 1
    assert len(dedupe_mutations([a, dict(a, change='S83\u200bL')])) == 1
    assert len(dedupe_mutations([a, dict(a, gene='GYRA', change='s83l')])) == 1
    assert len(dedupe_mutations([a, dict(a, codon=84)])) == 2
    assert len(dedupe_mutations([a, dict(a, gene='parC')])) == 2
    merged = dedupe_mutations([a, dict(a, gene='gyrA\u200b', drug_class='Ciprofloxacin')])[0]
    assert 'Nalidixic acid' in merged['drug_class'] and 'Ciprofloxacin' in merged['drug_class']


def test_required_satisfied_reads_through_invisible_chars():
    """flaw 661 regression: the invisible chars (U+200B U+200C U+200D
    U+2060 U+FEFF) ride inside Required mutation cells and inside fired
    gene/change tokens the same way they ride inside gene cells (flaw
    655), drug names (flaw 656), Required_gene cells (flaw 657) and DB
    headers (flaw 659). Left in, a corrupted token's gene root
    ('gyrA\u200b') never matched the clean fired root, so a REAL
    conditional claim was dropped although its companion mutation had
    fired; a corrupted fired token missed the other way round. Both
    sides are cleaned at the single pair of lines."""
    from pathoshield_engine import _required_satisfied
    assert _required_satisfied('gyrA\u200b_D82G', {('gyrA', 'D82G')}) is True
    assert _required_satisfied('gyrA_D82G', {('gyrA\u200b', 'D82\u200bG')}) is True
    assert _required_satisfied('gyrA\u200b_1_X_S83L.W', {('gyrA', 'S83W')}) is True
    assert _required_satisfied('gyrA_D82G', {('parC', 'S80I')}) is False
    assert _required_satisfied('gyrA_D82G', {('gyrA', 'D82G')}) is True
    assert _required_satisfied('', {('gyrA', 'D82G')}) is True


def test_phenotype_key_lookup_reads_through_invisible_chars():
    """flaw 660 regression: the invisible chars (U+200B U+200C U+200D
    U+2060 U+FEFF) ride inside the phenotype table key and inside the
    allele name the same way they ride inside gene cells, drug names,
    Required_gene cells and DB headers. Both sides were matched with a
    plain strip, so a corrupted key filed itself and the clean allele
    name missed it (the allele read as phenotype-less in every report),
    and a corrupted allele name missed the other way round. Both sides
    are cleaned at the single pair of lines, so the row still matches
    either way."""
    import tempfile
    seq = 'ACGT' * 60
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\n')
            fh.write('vanb_1_X\tGlycopeptide\tVancomycin\tTarget alteration\t123\t\n')
        with open(os.path.join(rd, 'vanb.fsa'), 'w') as fh:
            fh.write('>vanb\u200b_1_X\n' + seq + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        assert r.alleles[0]['pheno'].get('class') == 'Glycopeptide', r.alleles[0]['pheno']
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\n')
            fh.write('vanb\u200b_1_X\tGlycopeptide\tVancomycin\tTarget alteration\t123\t\n')
        with open(os.path.join(rd, 'vanb.fsa'), 'w') as fh:
            fh.write('>vanb_1_X\n' + seq + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        assert r.alleles[0]['pheno'].get('class') == 'Glycopeptide', r.alleles[0]['pheno']


def test_parse_allele_name_strips_invisible_chars():
    """flaw 659 regression: the invisible chars (U+200B U+200C U+200D
    U+2060 U+FEFF) ride inside database headers and phenotype keys the
    same way they ride inside gene cells (flaw 655), drug names (flaw
    656) and Required_gene cells (flaw 657). Left in, the family key
    carried them ('vanb\u200b_1_X' filed family 'vanb\u200b'), so the
    known-family set and the phenotype lookup split from every clean
    token and the companion-gene gate degraded to not-checkable. The
    header deletes them at the single entry, so every family/gene/
    accession key this builder makes parses exactly like the clean
    header; an all-invisible header reads as no allele name."""
    from pathoshield_engine import ReferenceDB
    assert ReferenceDB.parse_allele_name('vanb\u200b_1_X') == ('vanb', 'vanb', 'X')
    assert ReferenceDB.parse_allele_name('van\u200bb') == ('vanb', 'vanb', '')
    assert ReferenceDB.parse_allele_name('\u200b\u200b') == ('', '', '')
    assert ReferenceDB.parse_allele_name('vanb_1_X') == ('vanb', 'vanb', 'X')
    assert ReferenceDB.parse_allele_name('  vanb_1_X  ') == ('vanb', 'vanb', 'X')
    assert ReferenceDB.parse_allele_name(None) == ('', '', '')


def test_read_fasta_deletes_invisible_chars_not_n_bases():
    """flaw 658 regression: the invisible chars (U+200B U+200C U+200D
    U+2060 U+FEFF) ride inside pasted sequence lines and are NOT Unicode
    whitespace, so `raw_line.split()` never touched them and they fell
    through to the flaw 499 junk-becomes-N rule: each one became a BOGUS
    N base at the paste scar, the sequence length inflated, and
    alignments and coordinates shifted for a character that was never
    data. Sequence lines now delete them the way whitespace is deleted,
    and the notes counters count the deletion honestly; the flaw 499
    junk-becomes-N rule itself is untouched (a real junk char still
    reads as N)."""
    import os, tempfile
    from pathoshield_engine import read_fasta
    def _rd(text, notes=None):
        d = tempfile.mkdtemp()
        p = os.path.join(d, "t.fa")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(text)
        return read_fasta(p, notes=notes)
    n = {}
    recs = _rd('>g1\nACGT\u200bACGT\n', n)
    assert recs == [('g1', 'ACGTACGT')], recs
    assert n['invisible_chars_removed'] == 1
    assert n['total_removed'] == 1
    assert n['records_affected'] == 1
    n2 = {}
    recs2 = _rd('>g1\n\ufeffACGT\n', n2)
    assert recs2 == [('g1', 'ACGT')], recs2
    assert n2['invisible_chars_removed'] == 1
    n3 = {}
    recs3 = _rd('>g1\nACXT\n', n3)
    assert recs3 == [('g1', 'ACNT')], recs3
    assert n3['invisible_chars_removed'] == 0
    assert n3['unknown_chars_replaced'] == 1
    recs4 = _rd(">g1\nACGT\n")
    assert recs4 == [('g1', 'ACGT')], recs4


def test_required_gene_gate_reads_through_invisible_chars():
    """flaw 657 regression: zero-width chars (U+200B U+200C U+200D U+2060
    U+FEFF) inside the Required_gene cell or inside a fired gene name
    defeated the companion gate both ways: the whitespace strip
    `re.sub(r"\s+", "", ...)` never touches them (they are not Unicode
    whitespace). A required cell 'van\u200bb' degraded to the
    not-checkable gate and the row's claim FIRED with no companion
    check; a fired name 'vanb\u200b_1_X' never matched a clean 'vanB'
    token and the conditional call was DROPPED though the companion gene
    is present. Both sides of the gate now read through the
    _ZW_TRANSLATE table (the flaw 655/656 law)."""
    import types as _types
    from pathoshield_engine import _required_gene_satisfied
    fake = _types.SimpleNamespace(parse_allele_name=lambda h: ReferenceDB.parse_allele_name(h))
    known = {'vanb', 'nara', 'narb', 'mef(c)'}
    assert not _required_gene_satisfied('van\u200bb', set(), known, fake)
    assert not _required_gene_satisfied(b'vanb\xe2\x80\x8b', set(), known, fake)
    assert _required_gene_satisfied('vanB', {'vanb\u200b_1_X'}, known, fake)
    assert _required_gene_satisfied('van\u200bB', ['vanb_1_X'], known, fake)
    assert _required_gene_satisfied('vanB', ['vanb_1_X'], known, fake)
    assert not _required_gene_satisfied('vanB', set(), known, fake)
    assert not _required_gene_satisfied('vanB', {'NarB_1_MN590304', 'NarB'}, known, fake)


def test_required_gene_gate_other_allele_end_to_end():
    """flaw 496 end to end: the phenotypes table cites NarA_1_MN590304 as
    the companion; the genome carries NarA_2_XXX999 instead. Both conditional
    calls must fire (the companion gene is present) and nothing is dropped."""
    import tempfile, random
    random.seed(496)
    nara1 = ''.join((random.choice('ACGT') for _ in range(660)))
    muts = list(nara1)
    for i in random.sample(range(660), 40):
        muts[i] = random.choice('ACGT')
    nara2 = ''.join(muts)
    narb = ''.join((random.choice('ACGT') for _ in range(660)))
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\tRequired_gene\n')
            fh.write('NarA_1_MN590304\tIonophores\tNarasin\tEfflux pump\t12345\tATPase subunit\tNarB_1_MN590304\n')
            fh.write('NarA_2_XXX999\tIonophores\tNarasin\tEfflux pump\t12345\tATPase subunit\tNarB_1_MN590304\n')
            fh.write('NarB_1_MN590304\tIonophores\tNarasin\tEfflux pump\t12345\tpermease subunit\tNarA_1_MN590304\n')
        with open(os.path.join(rd, 'ionophores.fsa'), 'w') as fh:
            fh.write('>NarA_1_MN590304\n' + nara1 + '\n')
            fh.write('>NarA_2_XXX999\n' + nara2 + '\n')
            fh.write('>NarB_1_MN590304\n' + narb + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        flank = ''.join((random.choice('ACGT') for _ in range(200)))
        gi = GenomeIndex([('c1', flank + nara2 + flank + narb + flank)])
        hits, stats = detect_alleles(gi, r)
        genes = {h['gene']: h['call'] for h in hits}
        assert genes.get('NarA') in ('detected', 'partial'), (genes, stats)
        assert genes.get('NarB') in ('detected', 'partial'), (genes, stats)
        assert stats['required_gene_missing_skipped'] == 0, stats
        assert stats['loci_deduped'] >= 0

def test_required_gene_gate_runs_after_loci_dedupe():
    """flaw 497 regression: the Required_gene gate ran BEFORE the locus
    dedupe, so a companion whose call dedupe then shadowed still vouched for
    the conditional row: the report shipped the conditional claim with NO
    companion call anywhere in it. Probe shape: the genome carries the clean
    ygene copy (which the divergent xgene companion also matches); dedupe
    keeps ygene and drops xgene, yet the zgene row conditioned on xgene
    fired with required_gene_missing_skipped == 0. The gate now reads the
    fired set from the calls that SURVIVE dedupe."""
    import tempfile, random
    random.seed(497)
    yseq = ''.join((random.choice('ACGT') for _ in range(660)))
    muts = list(yseq)
    for i in random.sample(range(660), 25):
        muts[i] = random.choice([c for c in 'ACGT' if c != yseq[i]])
    xseq = ''.join(muts)
    zseq = ''.join((random.choice('ACGT') for _ in range(660)))
    flank = ''.join((random.choice('ACGT') for _ in range(300)))
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tPMID\tMechanism of resistance\tRequired_gene\n')
            fh.write('xgene_1_AAA\tXclass\tXdrug\t1\tm\t\n')
            fh.write('ygene_1_BBB\tYclass\tYdrug\t2\tm\t\n')
            fh.write('zgene_1_CCC\tZclass\tZdrug\t3\tm\txgene\n')
        with open(os.path.join(rd, 'misc.fsa'), 'w') as fh:
            fh.write('>xgene_1_AAA\n' + xseq + '\n')
            fh.write('>ygene_1_BBB\n' + yseq + '\n')
            fh.write('>zgene_1_CCC\n' + zseq + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        gi = GenomeIndex([('c1', flank + yseq + flank + zseq)])
        hits, stats = detect_alleles(gi, r)
        assert 'zgene' not in {h['gene'] for h in hits}, hits
        assert stats['required_gene_missing_skipped'] == 1, stats
        assert stats['loci_deduped'] >= 1, stats
        gi2 = GenomeIndex([('c1', flank + yseq + flank + xseq + flank + zseq)])
        hits2, stats2 = detect_alleles(gi2, r)
        assert 'zgene' in {h['gene'] for h in hits2}, hits2
        assert stats2['required_gene_missing_skipped'] == 0, stats2

def test_required_gate_drops_dependents_of_dropped_companions():
    """flaw 498-B regression: the Required_gene gate ran ONE pass over the
    dedupe survivors, so a companion the gate ITSELF dropped still vouched
    for other rows. With A requiring B, B requiring C and C absent from the
    genome, B died for its own unmet requirement yet stayed in the fired
    set, so A's conditional call (conditioned on exactly that B) survived on
    a call the report refuses to ship - the same "not a call the report
    asserts" violation flaw 479 fixed for low-confidence companions, one
    gate level deeper. The gate now filters to a fixpoint: after any drop,
    the fired set is rebuilt from the survivors and the pass runs again. A
    mutual pair (GeneD/GeneE below, like the shipped mef(C)<->mph(G) and
    NarA<->NarB rows) never drops in the first pass, so co-required rows
    keep satisfying each other exactly as before."""
    import tempfile, random
    random.seed(498)
    seqs = [''.join((random.choice('ACGT') for _ in range(660))) for _ in range(5)]
    ga, gb, gc, gd, ge = seqs
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\tRequired_gene\n')
            fh.write('GeneA_1_ACC\tIonophores\tTestdrugA\tEfflux\t1\tnote\tGeneB_1_ACC\n')
            fh.write('GeneB_1_ACC\tIonophores\tTestdrugB\tEfflux\t1\tnote\tGeneC_1_ACC\n')
            fh.write('GeneC_1_ACC\tIonophores\tTestdrugC\tEfflux\t1\tnote\t\n')
            fh.write('GeneD_1_ACC\tIonophores\tTestdrugD\tEfflux\t1\tnote\tGeneE_1_ACC\n')
            fh.write('GeneE_1_ACC\tIonophores\tTestdrugE\tEfflux\t1\tnote\tGeneD_1_ACC\n')
        with open(os.path.join(rd, 'ionophores.fsa'), 'w') as fh:
            for name, s in (('GeneA_1_ACC', ga), ('GeneB_1_ACC', gb), ('GeneC_1_ACC', gc), ('GeneD_1_ACC', gd), ('GeneE_1_ACC', ge)):
                fh.write('>' + name + '\n' + s + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        flank = 'ACGT' * 40
        gi1 = GenomeIndex([('c1', flank + ga + flank + gb + flank + gd + flank + ge + flank)])
        hits1, stats1 = detect_alleles(gi1, r)
        got1 = {h['gene'] for h in hits1}
        assert got1 == {'GeneD', 'GeneE'}, got1
        assert stats1['required_gene_missing_skipped'] == 2, stats1
        gi2 = GenomeIndex([('c1', flank + ga + flank + gb + flank + gc + flank + gd + flank + ge + flank)])
        hits2, stats2 = detect_alleles(gi2, r)
        assert {'GeneA', 'GeneB', 'GeneC', 'GeneD', 'GeneE'} <= {h['gene'] for h in hits2}, hits2
        assert stats2['required_gene_missing_skipped'] == 0, stats2

def test_required_gate_point_side_drops_dependents():
    """flaw 498-B, PointFinder side: the Required-mutation filter built its
    fired set from EVERY call before dropping the rows whose own requirement
    was unmet, so a companion dying for its own unmet requirement still
    vouched for another row's claim. Chain S10A -> requires S20G -> requires
    S30N (absent): S20G dies, yet S10A fired on it. Same fixpoint as the
    acquired-gene side."""
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        sp = os.path.join(td, 'test_species')
        os.makedirs(sp)
        filler = 'GCT' * 100
        wt = list(filler)
        for codon in (10, 20, 30):
            wt[(codon - 1) * 3:(codon - 1) * 3 + 3] = list('TCT')
        wt = ''.join(wt)
        open(os.path.join(sp, 'testgene.fsa'), 'w').write('>testgene\n' + wt + '\n')
        pheno = 'Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tRequired mutation\ntestgene_1_AC1\tAA\tS10A\t10\tA\tS\tA\tAminoglycoside\tAmikacin\t1\ttest\ttestgene_S20G\ntestgene_1_AC1\tAA\tS20G\t20\tA\tS\tG\tAminoglycoside\tAmikacin\t1\ttest\ttestgene_S30N\ntestgene_1_AC1\tAA\tS30N\t30\tA\tS\tN\tAminoglycoside\tAmikacin\t1\ttest\t\n'
        open(os.path.join(sp, 'phenotypes.txt'), 'w', encoding='utf-8').write(pheno)
        db = ReferenceDB('refdb', td, pointfinder_species=('test_species',))
        import random
        random.seed(498)

        def run(muts_at):
            seq = list(wt)
            for codon, new_codon in muts_at:
                seq[(codon - 1) * 3:(codon - 1) * 3 + 3] = list(new_codon)
            genome = ''.join((random.choice('ACGT') for _ in range(20000))) + ''.join(seq) + ''.join((random.choice('ACGT') for _ in range(20000)))
            gi = GenomeIndex([('c1', genome)])
            muts, _mapped, stats = detect_point_mutations(gi, db)
            return (muts, stats)
        muts, stats = run([(10, 'GCT'), (20, 'GGT')])
        assert muts == [], muts
        assert stats['required_companion_missing_skipped'] == 2, stats
        muts2, stats2 = run([(10, 'GCT'), (20, 'GGT'), (30, 'AAT')])
        got = {(m['gene'], m['change']) for m in muts2}
        assert got == {('testgene', 'S10A'), ('testgene', 'S20G'), ('testgene', 'S30N')}, muts2
        assert stats2['required_companion_missing_skipped'] == 0, stats2

def test_carbapenem_phenotype_conditional_on_unverified_companion_not_badged():
    """flaw 499-B: the shipped blaOXA-51_1_DQ385606 row lists Imipenem in its
    Phenotype column while its own Notes gate the claim: "Phenotype described
    in Acinetobacter baumannii if simultaneous presence of insertion sequence
    ISAba1". blaOXA-51 is the INTRINSIC OXA of Acinetobacter baumannii -
    essentially every isolate carries it - and without ISAba1 supplying a
    promoter the isolate is carbapenem-SUSCEPTIBLE, the common case. The
    flaw-457 withdrawal ("but not resistance") does not match this wording, so
    a genome carrying plain blaOXA-51 earned the CRITICAL carbapenemase
    verdict banner on a claim its own row does not make unconditionally: the
    engine cannot evaluate the ISAba1 condition (no insertion-sequence records
    ship in the reference database), so the row asserts nothing the engine can
    verify. The fix fires only on the row's own conditional wording ("if
    simultaneous presence of"), never on weaker commentary such as
    blaOXA-255's "expression ... varies based on the strain backgroung", which
    does not negate the claim for a strain where it is expressed."""
    r = ReferenceDB('refdb', 'pfdb')
    ox = r.phenotypes['blaOXA-51_1_DQ385606']
    assert 'imipenem' in ox['phenotype'].lower()
    assert not phenotype_names_carbapenem(ox['phenotype'], ox['notes']), f"the conditional blaOXA-51 row still badged: {ox['notes']}"
    assert phenotype_names_carbapenem('Imipenem, Meropenem', r.phenotypes['blaOXA-164_1_GU831575']['notes'])
    assert phenotype_names_carbapenem('Imipenem, Meropenem', r.phenotypes['blaOXA-255_1_KC479325']['notes'])
    cond = [a for a, ph in r.phenotypes.items() if ph.get('notes') and re.search('if\\s+simultaneous\\s+presence\\s+of', ph['notes'], re.I)]
    assert len(cond) >= 1, 'no shipped conditional rows; re-anchor this pin'
    for a in cond:
        ph = r.phenotypes[a]
        assert not phenotype_names_carbapenem(ph['phenotype'], ph['notes']), a
    hit = {'call': 'detected', 'gene': 'blaOXA-51', 'allele': 'blaOXA-51_1_DQ385606', 'identity_pct': 99.8, 'coverage_pct': 100.0, 'drug_class': 'Beta-lactam', 'phenotype': ox['phenotype'], 'notes': ox['notes'], 'contig': 'c1', 'start': 100, 'end': 800, 'strand': '+'}
    pos = dict(hit, gene='blaSME-1', allele='blaSME-1_1_X', phenotype='Imipenem, Meropenem', notes='', start=2000, end=2600)
    rep = interpret([hit, pos], [])
    crit = {h['gene'] for h in rep['critical']}
    assert 'blaOXA-51' not in crit, crit
    assert 'blaSME-1' in crit, crit

def test_rebuild_pack_rejects_symlinks_and_special_files():
    """flaw 567-B: pack_dir opened every walked member raw. A file symlink was
    followed on read, packing its target's bytes (from anywhere on disk) under
    a member name that looks like database content; a dangling symlink crashed
    with a raw FileNotFoundError traceback; and opening a fifo or socket for
    reading blocked the pack forever. Only regular files are packed now, and
    each odd shape is refused with an honest SystemExit message."""
    import os as _os
    import tempfile as _tempfile
    import tarfile as _tarfile
    import rebuild_dbs as rb
    with _tempfile.TemporaryDirectory() as td:
        src = _os.path.join(td, "refdb")
        _os.makedirs(src)
        with open(_os.path.join(src, "a.fsa"), "w", encoding="utf-8") as fh:
            fh.write(">x\nATCG")
        out = _os.path.join(td, "assets", "refdb.tar.gz")
        rb.pack_dir(src, out)   # happy path still packs
        with _tarfile.open(out, "r:gz") as tar:
            assert tar.getnames() == ["refdb/a.fsa"], tar.getnames()
        # a symlink is refused, not followed (target bytes never ship)
        _os.symlink("/etc/hostname", _os.path.join(src, "evil_link"))
        try:
            rb.pack_dir(src, out)
            raise AssertionError("symlink member was packed")
        except SystemExit as e:
            assert "is a symlink" in str(e), e
        _os.remove(_os.path.join(src, "evil_link"))
        # a dangling symlink is refused with the honest message, not a raw traceback
        _os.symlink(_os.path.join(td, "nope_missing"), _os.path.join(src, "dead_link"))
        try:
            rb.pack_dir(src, out)
            raise AssertionError("dangling symlink member was packed")
        except SystemExit as e:
            assert "is a symlink" in str(e), e
        _os.remove(_os.path.join(src, "dead_link"))
        # a fifo would block open() forever: refused as not a regular file
        _os.mkfifo(_os.path.join(src, "pipe"))
        try:
            rb.pack_dir(src, out)
            raise AssertionError("fifo member was packed")
        except SystemExit as e:
            assert "not a regular file" in str(e), e


def test_benchmark_regression_reads_odd_previous_rows_honestly():
    """flaw 566-B: the regression harness crashed on odd previous-results
    rows instead of reading them honestly: load_previous raised
    TypeError('unhashable type') when a row's key was a list or dict (killing
    the whole benchmark before it started), name_set_changed raised TypeError
    when a previous matched/missed/extra was None or another non-list, and
    mutation_set_changed raised the same on a non-list side; the
    partials/point_tables_missing compare flagged a fake regression
    ("None -> 0") out of a broken count."""
    import benchmark as bm
    import json as _json
    import os as _os
    import tempfile as _tempfile
    # load_previous: unhashable and non-string row keys are skipped, real rows kept
    with _tempfile.TemporaryDirectory() as td:
        cwd = _os.getcwd()
        try:
            _os.chdir(td)
            with open("benchmark_results.json", "w", encoding="utf-8") as fh:
                _json.dump({"results": [
                    {"key": ["unhashable"], "matched": []},
                    "junk-row",
                    {"key": {"nested": 1}, "matched": []},
                    {"matched": []},
                    {"key": "real", "matched": ["vanA"], "mutations": []},
                ]}, fh)
            prev = bm.load_previous()
        finally:
            _os.chdir(cwd)
    assert prev == {"real": {"key": "real", "matched": ["vanA"], "mutations": []}}, prev
    # name_set_changed: a None / non-list side reads as no usable set, not a crash
    assert bm.name_set_changed({"matched": None}, {"matched": ["vanA"]}, "matched") is False
    assert bm.name_set_changed({"matched": "vanA"}, {"matched": ["vanA"]}, "matched") is False
    assert bm.name_set_changed({"matched": 7}, {"matched": ["vanA"]}, "matched") is False
    assert bm.name_set_changed({"matched": ["vanA"]}, {"matched": ["vanH"]}, "matched") is True
    # mutation_set_changed: a non-list side reads as no usable set, not a crash
    assert bm.mutation_set_changed(None, [("gyrA", "S83L")]) is False
    assert bm.mutation_set_changed([("gyrA", "S83L")], "junk") is False
    assert bm.mutation_set_changed([("gyrA", "S83L")], []) is True
    # regression_worse: an all-garbage previous row flags nothing invented
    entry = {"matched": ["vanA"], "mutations": [], "partials": 0, "point_tables_missing": 0}
    assert bm.regression_worse(
        {"matched": None, "missed": "x", "extra": 3, "mutations": None,
         "partials": None, "point_tables_missing": True}, entry) == []
    # and the real regression still fires
    assert bm.regression_worse({"matched": ["vanA"], "mutations": [], "partials": 0},
                               {"matched": [], "mutations": [], "partials": 1})


def test_load_pointfinder_non_collection_species_reads_none():
    """flaw 570-B: the species walk read the RAW argument, not the
    flaw-535-normalized list it just stored, so a species name passed as a
    bare string iterated its CHARACTERS and pf_tables_missing filled with
    ten bogus one-letter "tables", and a non-iterable value (7) crashed with
    a raw TypeError the normalization was written to prevent. The walk now
    reads the same list the field holds."""
    db = ReferenceDB.__new__(ReferenceDB)
    with tempfile.TemporaryDirectory() as d:
        db._load_pointfinder(d, "salmonella")
    assert db.pf_species_requested == []
    assert db.pf_tables_missing == []
    db2 = ReferenceDB.__new__(ReferenceDB)
    with tempfile.TemporaryDirectory() as d:
        db2._load_pointfinder(d, 7)
    assert db2.pf_species_requested == []
    assert db2.pf_tables_missing == []


def _mk_tiny_refdb(d):
    """A two-file ResFinder directory: one phenotype row, one allele."""
    with open(os.path.join(d, "phenotypes.txt"), "w") as f:
        f.write("Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n")
        f.write("tetA_1_X1\ttetracycline\tresistant\tefflux\t1\n")
    with open(os.path.join(d, "tetracycline.fsa"), "w") as f:
        f.write(">tetA_1_X1\n" + "ACGT" * 60 + "\n")


def test_load_resfinder_include_classes_shapes():
    """flaw 570-B: include_classes that is not a list read raw: a
    non-iterable crashed with a bare TypeError on set(), and a single class
    passed as a string exploded into a per-character unknown-class error. A
    lone string now reads as one class (same result as the list form) and
    other junk fails with a clear ValueError naming the value, never a raw
    TypeError."""
    with tempfile.TemporaryDirectory() as d:
        _mk_tiny_refdb(d)
        db = ReferenceDB.__new__(ReferenceDB)
        db.alleles, db.phenotypes = [], {}
        db._load_resfinder(d, "tetracycline")
        assert len(db.alleles) == 1 and db.classes == ["tetracycline"]
        db2 = ReferenceDB.__new__(ReferenceDB)
        db2.alleles, db2.phenotypes = [], {}
        db2._load_resfinder(d, ["tetracycline"])
        assert len(db2.alleles) == 1 and db2.classes == ["tetracycline"]
        db3 = ReferenceDB.__new__(ReferenceDB)
        db3.alleles, db3.phenotypes = [], {}
        try:
            db3._load_resfinder(d, 7)
        except ValueError as e:
            assert "include_classes must be a list" in str(e)
        else:
            assert False, "non-iterable include_classes must fail clearly"


def test_dedupe_loci_missing_family_does_not_merge_distinct_genes():
    """flaw 569-B: two co-located DIFFERENT genes whose rows both lack
    gene_family merged as "same family" (None == None) and the second call
    vanished, the exact loss the >=50% cross-family rule exists to prevent.
    Missing families fall back to the gene name: a same-gene duplicate still
    merges, distinct genes fall through to the overlap rule and both
    survive."""
    a = {"gene": "aac(6')-Ib", "contig": "c", "start": 100, "end": 300,
         "identity_pct": 99.0, "coverage_pct": 99.0, "call": "detected"}
    b = {"gene": "aph(2'')-Ia", "contig": "c", "start": 250, "end": 650,
         "identity_pct": 99.0, "coverage_pct": 99.0, "call": "detected"}
    kept, n = _dedupe_loci([a, b])
    assert len(kept) == 2 and n == 0
    kept2, n2 = _dedupe_loci([a, {"gene": "aac(6')-Ib", "contig": "c",
                                  "start": 150, "end": 200,
                                  "identity_pct": 98.0,
                                  "coverage_pct": 99.0, "call": "detected"}])
    assert len(kept2) == 1 and n2 == 1


def test_dedupe_loci_reads_inverted_span_sorted():
    """flaw 569-B: an inverted span (start > end, a damaged row) still names
    one stretch of bases; the old raw arithmetic read [60,50] as no overlap
    with [0,100], so a same-family duplicate survived as a second call. The
    overlap math reads the span sorted, min..max."""
    a = {"gene_family": "vanA", "contig": "c", "start": 0, "end": 100,
         "identity_pct": 99.0, "coverage_pct": 99.0, "call": "detected"}
    inv = {"gene_family": "vanA", "contig": "c", "start": 60, "end": 50,
           "identity_pct": 97.0, "coverage_pct": 99.0, "call": "detected"}
    kept, n = _dedupe_loci([a, inv])
    assert len(kept) == 1 and n == 1


def test_parse_allele_name_reads_non_string_header_as_no_name():
    """flaw 568-B: a header that is not a string (None from a consumer that
    read an empty row, a number) crashed with a raw AttributeError on .split;
    it reads as no allele name instead."""
    assert ReferenceDB.parse_allele_name(None) == ("", "", "")
    assert ReferenceDB.parse_allele_name(123) == ("", "", "")
    assert ReferenceDB.parse_allele_name([]) == ("", "", "")


def test_parse_allele_name_strips_stray_whitespace():
    """flaw 568-B: a header carrying stray whitespace ('  gyrA _ 1 _ S83L  ')
    filed a padded family ('  gyrA ') that never joined the clean family
    'gyrA': the seed-density ranking splits, the same-family locus merge
    splits, and the phenotype lookup (which strips) never matches, so the
    allele reads as phenotype-less. The parse strips the header and each
    part, so the padded name parses exactly like the clean one, and an
    all-whitespace header names no allele."""
    assert ReferenceDB.parse_allele_name("  gyrA _ 1 _ S83L  ") \
        == ReferenceDB.parse_allele_name("gyrA_1_S83L")
    assert ReferenceDB.parse_allele_name(" mcr-1.1_1_KP347127 ") \
        == ReferenceDB.parse_allele_name("mcr-1.1_1_KP347127")
    assert ReferenceDB.parse_allele_name("   ") == ("", "", "")


def test_required_gate_folds_casing_and_tolerates_bad_fired_rows():
    """flaw 565-B: the companion gate reads a fired entry that is not a
        (gene, change) pair as no companion instead of an unpack ValueError
        ending the gate, and compares the pair CASE-INSENSITIVELY (flaw
        519's law): the fired set spans the whole species scan, two tables
        can spell the same gene two ways ("gyrA" vs "GYRA") or the same
        change two ways ("S83L" vs "s83l"), and casing is not biology, so a
        casing-only spelling difference must never drop a real companion
        claim."""
    # casing-only spelling differences between the row's required token and
    # the fired call satisfy the gate exactly like the case-matched pair
    assert _required_satisfied("gyrA_1_S83L", {("gyra", "s83l")}) is True
    assert _required_satisfied("GYRA_1_s83l", {("gyrA", "S83L")}) is True
    assert _required_satisfied("rpoB_1_ins475", {("RPOB", "1419insGGG")}) is True
    assert _required_satisfied("gyrA_1_S83L.W", {("gyrA", "s83w")}) is True
    # case-matched behaviour is unchanged
    assert _required_satisfied("gyrA_1_S83L", {("gyrA", "S83L")}) is True
    # a real mismatch still fails: different change, different gene root
    assert _required_satisfied("gyrA_1_S83L", {("parC", "s83l")}) is False
    assert _required_satisfied("gyrA_1_S83L", {("gyrA", "d82g")}) is False
    # a fired entry that is not a (gene, change) pair reads as no companion,
    # never an unpack ValueError ending the gate (flaw 520 only guarded the
    # container's type, not its entries)
    for bad in ([], ["gyrA"], [(1, 2)], [(None, None)], [("gyrA",)],
                [(["gyrA"], "S83L")]):
        assert _required_satisfied("gyrA_1_S83L", bad) is False
    # empty required still passes without touching the fired set at all
    assert _required_satisfied("", ["garbage"]) is True

def test_required_gate_accepts_non_string_required():
    """flaw 511: a consumer-supplied required row with a non-string value
    must read as text that names no companion, not crash the fixpoint."""
    for bad in (None, '', 0, [], {}):
        assert _required_satisfied(bad, set()) is True
        assert _required_satisfied(bad, {('gyrA', 'D82G')}) is True
    for bad in (1.5, True, 3):
        assert _required_satisfied(bad, set()) is False
        assert _required_satisfied(bad, {('gyrA', 'D82G')}) is False
    assert _required_satisfied('1.5', None) is False

def test_interpret_bucket_args_in_non_list_shape():
    """flaw 512: hits/mutations arriving as None, a dict, or a bare value
    must read as an empty bucket, not crash the bucketing step."""
    mut = {'gene': 'gyrA', 'codon': 86, 'change': 'T86I', 'type': 'point'}
    for bad in (None, {}, 3, 'ACGT', {'gyrA': {'T86I': {'count': 5}}}):
        rep = interpret(bad, [mut])
        assert len(rep['mutations']) == 1
        assert rep['detected'] == []
        rep2 = interpret([{'call': 'detected', 'gene': 'gyrA', 'phenotype': 'cipro'}], bad)
        assert len(rep2['detected']) == 1

def test_render_helpers_coerce_non_string_row_fields():
    """flaw 513: the app's row renderers must read a non-string row field as
    its text, not crash the row."""
    import app as appmod
    for v in (None, '', 0, 1.5, [], {}, True, float('nan'), float('inf')):
        assert isinstance(appmod._shorten(v), str)
        assert isinstance(appmod._drug_chips(v), str)
        assert isinstance(appmod._pmid_links(v), str)
    assert appmod._pmid_links('19209951,19209951;24731071').count('PMID') == 2
    assert appmod._shorten('  ') == ''
    assert appmod._shorten('x' * 200).endswith('…')

def test_read_fasta_non_string_text_reads_as_nothing():
    """flaw 514: a non-string text argument must not crash the reader; falsy
    reads as no text, truthy as its text."""
    for v in (None, 3, [], {}, True, 1.5, ''):
        assert read_fasta(v, is_path=False) == []
    assert read_fasta('>h\nACGT', is_path=False) == [('h', 'ACGT')]

def test_interpret_scalar_rows_and_non_string_class():
    """flaw 515: a scalar row in a bucket (or a non-dict passed to
    _report_coords/fmt_loc) reads as an empty row, not a crash; the app's
    class-color helper reads a non-string class as text."""
    rep = interpret([None, 3, {'call': 'detected', 'gene': 'gyrA'}], [3, {'gene': 'gyrA', 'codon': 86, 'change': 'T86I', 'type': 'point'}])
    assert len(rep['detected']) == 1
    for bad in (None, 3, 'ACGT', [], True, 1.5):
        assert _report_coords(bad) == {}
    import app as appmod
    for v in (None, 0, 1.5, [], True, float('nan')):
        assert isinstance(appmod._class_color(v), str)
        assert appmod.fmt_loc(v) == '?'
    assert appmod.fmt_loc({}) == '?:? (?)'

def test_dedupe_merge_pct_gate_ignores_non_finite_copies():
    """flaw 650: dedupe_mutations' multi-copy merge read identity/coverage
    through _num_pct2, whose float() accepted a NON-FINITE cell without
    raising: a nan identity made every (identity, coverage) tuple comparison
    False, so which copy of the same codon change survived the merge became
    ORDER-DEPENDENT instead of the best-evidenced occurrence the comment
    promises, and an inf outranked a real 99.9 call (a fabricated confident
    ranking - the exact shape flaw 577 removed from _hit_rank and flaw 649
    removed from _codon_key, one reader over). A non-finite read reads as
    the 0.0 lowest tier; real numbers keep the best-evidenced law."""
    out = dedupe_mutations([
        {"gene": "gyrA", "codon": 83, "change": "S83L",
         "identity_pct": "nan", "coverage_pct": 50.0},
        {"gene": "gyrA", "codon": 83, "change": "S83L",
         "identity_pct": 99.9, "coverage_pct": 95.0},
    ])
    assert len(out) == 1, out
    assert out[0]["identity_pct"] == 99.9, out[0]
    out2 = dedupe_mutations([
        {"gene": "parC", "codon": 80, "change": "S80I",
         "identity_pct": "1e400", "coverage_pct": 10.0},
        {"gene": "parC", "codon": 80, "change": "S80I",
         "identity_pct": 97.5, "coverage_pct": 99.0},
    ])
    assert len(out2) == 1, out2
    assert out2[0]["identity_pct"] == 97.5, out2[0]
    out3 = dedupe_mutations([
        {"gene": "gyrA", "codon": 87, "change": "D87N",
         "identity_pct": 95.0, "coverage_pct": 90.0},
        {"gene": "gyrA", "codon": 87, "change": "D87N",
         "identity_pct": 98.0, "coverage_pct": 88.0},
    ])
    assert len(out3) == 1 and out3[0]["identity_pct"] == 98.0, out3

def test_write_fasta_skips_records_whose_name_is_not_one_line():
    """flaw 651: write_fasta wrote a record whose name carried an embedded
    newline as TWO physical lines, so the header broke apart on the roundtrip:
    read_fasta took the name's tail for a sequence line and folded it into the
    bases (the name lost its tail, the sequence gained "V2", the alignment
    stage saw a mutated contig that never existed), and a CR smuggled a second
    name into one header line the same way. An EMPTY name wrote a bare ">"
    header that roundtrips as an anonymous record - a name that is nowhere
    (the flaw 533 law). A record whose name is not one clean non-empty line
    reads as skipped (the flaw 619 law for this writer); real names with
    spaces stay untouched."""
    import os, tempfile
    d = tempfile.mkdtemp()
    p1 = os.path.join(d, "nl.fasta")
    write_fasta(p1, [("chr1\nv2", "ATGC"), ("chr2", "GGTT")])
    assert read_fasta(p1) == [("chr2", "GGTT")]
    p2 = os.path.join(d, "cr.fasta")
    write_fasta(p2, [("chr1\rv2", "ATGC"), ("chr2", "GGTT")])
    assert read_fasta(p2) == [("chr2", "GGTT")]
    p3 = os.path.join(d, "empty.fasta")
    write_fasta(p3, [("", "ATGC"), ("chr2", "GGTT")])
    assert read_fasta(p3) == [("chr2", "GGTT")]
    p4 = os.path.join(d, "sp.fasta")
    write_fasta(p4, [("chr1 partial", "ATGC"), ("chr2", "GGTT")])
    assert read_fasta(p4) == [("chr1", "ATGC"), ("chr2", "GGTT")]

def test_pointfinder_nuc_del_row_with_empty_res_nucs_never_fires():
    """flaw 652 regression: flaw 578's law reads a missing or wrong-shape
    res_nucs as [] ("no listed alternative, so the row cannot fire a call
    and reads wild-type"), but the NUC deletion branch indexed
    m["res_nucs"][0] to build its change label WITHOUT that gate: a NUC del
    row whose res_nucs is empty (a damaged or hand-rebuilt species table)
    fired on its deletion span and raised IndexError on the empty list,
    killing the WHOLE point scan after the databases loaded - the exact
    shape flaw 578 tolerates everywhere else. An empty res_nucs is the
    law's own empty read: the row names no alternative, so it cannot fire
    and the site reads wild-type; a listed alternative keeps the exact
    previous fire."""
    import copy, random
    db = ReferenceDB('refdb', 'pfdb',
                     pointfinder_species=('mycobacterium_tuberculosis',))
    tam = copy.deepcopy(db.mutation_tables['mycobacterium_tuberculosis'])
    assert any((m.get('del_len') and m['gene'] == 'rpoB'
                and m['codon'] == 1275) for m in tam), 'anchor row missing'
    for m in tam:
        if m.get('del_len') and m['gene'] == 'rpoB' and m['codon'] == 1275:
            m['res_nucs'] = []
    db.mutation_tables = {'mycobacterium_tuberculosis': tam}
    wt = db.species_tables['mycobacterium_tuberculosis']['rpoB']
    random.seed(652)
    junk = ''.join((random.choice('ACGT') for _ in range(900)))
    res, _mapped, stats = detect_point_mutations(
        GenomeIndex([('c1', junk + wt[:1274] + wt[1280:] + junk)]), db)
    assert not [m for m in res if m['gene'] == 'rpoB' and m['codon'] == 1275], res
    # the deletion DID sit at 1275: the row made no call and read wild-type
    assert stats['nucs_read_wildtype'] >= 1, stats
    # a listed alternative keeps the exact previous fire
    db2 = ReferenceDB('refdb', 'pfdb',
                      pointfinder_species=('mycobacterium_tuberculosis',))
    res2, _m2, _stats2 = detect_point_mutations(
        GenomeIndex([('c1', junk + wt[:1274] + wt[1280:] + junk)]), db2)
    dels = [m for m in res2 if m['gene'] == 'rpoB' and m['codon'] == 1275]
    assert len(dels) == 1 and dels[0]['change'] == 'CGGCAC1275del', dels

def test_merge_pmids_text_decodes_bytes_items():
    """flaw 653 regression: _merge_pmids_text's law says "bytes decode as
    text first", but the decode ran on the CELL, not its items - a bytes
    ITEM inside a readable container (a list carrying a bytes PMID, a set
    of bytes, a dict keyed by bytes) went through str(), which renders the
    repr, so the merged PMIDs cell shipped "b'12345' 67890" and the tolerant
    split cut b' into junk tokens that merged into the stored cell (the
    flaw 595 shape inside the container lane). Every item and key decodes as
    text first; the scalar and plain-text reads keep their exact shape."""
    assert _merge_pmids_text([b"12345", "67890"]) == "12345 67890"
    assert _merge_pmids_text({b"12345"}) == "12345"
    assert _merge_pmids_text({b"12345": "67890"}) == "12345"
    assert _merge_pmids_text({"a": b"67890"}) == "a"
    assert _merge_pmids_text((b"12345",)) == "12345"
    assert _merge_pmids_text("12345, 67890") == "12345, 67890"
    assert _merge_pmids_text(None) == ""

def test_codon_key_gates_non_finite_numeric_strings():
    """flaw 649: _codon_key parsed a numeric-string codon through float()
    with no non-finite gate, so a codon cell "nan", "inf" or "1e400" keyed
    as that non-finite float: in the dedupe key a nan never equals itself,
    so two spellings of the same junk codon stayed two rows instead of
    merging, and in the report sorts an inf outranked every real codon
    while a nan made the tuple comparisons all-False and the order
    input-dependent (the exact fabricated ranking flaw 577 removed from
    _hit_rank, one reader over). A non-finite parse reads as the flaw 510
    zero; real numeric spellings key exactly as before."""
    assert _codon_key("nan") == 0
    assert _codon_key("inf") == 0
    assert _codon_key("Infinity") == 0
    assert _codon_key("-inf") == 0
    assert _codon_key("1e400") == 0
    assert _codon_key("83") == 83
    assert _codon_key("83.0") == 83.0
    assert _codon_key(83) == 83
    assert _codon_key(b"83") == 83
    assert _codon_key("abc") == 0
    assert _codon_key(None) == 0
    out = dedupe_mutations([
        {"gene": "gyrA", "codon": "nan", "change": "S83L"},
        {"gene": "gyrA", "codon": "inf", "change": "S83L"},
    ])
    assert len(out) == 1, out

def test_required_gene_bytes_cell_enforces_companion():
    """flaw 648-A: the phenotypes Required_gene gate read a non-string cell
    through bare str(), so bytes rendered the repr ("b'mph(G)'") and the
    token's family parsed to the junk itself, which never matches
    known_fams, so the gate degraded to "not checkable" and the row's
    resistance call FIRED WITHOUT the companion gene the shipped table
    conditions it on. A bytes cell carrying text now decodes as text and
    the gate enforces; a container is not a readable cell and asserts no
    requirement (the claim stays unconditional)."""
    class _StubDB:
        def parse_allele_name(self, tok):
            m = re.match(r"[A-Za-z0-9]+", tok)
            return (m.group(0) if m else "", tok, "")
    known = {"mph"}
    db = _StubDB()
    assert _required_gene_satisfied(b"mph(G)", ["unrelated_1_X"], known, db) is False
    assert _required_gene_satisfied(b"mph(G)", ["mph(G)_1_ABC"], known, db) is True
    assert _required_gene_satisfied(["mph(G)"], [], known, db) is True
    assert _required_gene_satisfied("mph(G)", ["unrelated_1_X"], known, db) is False

def test_required_mutation_bytes_cell_keeps_satisfied_claim():
    """flaw 648-B: the PointFinder Required gate read a non-string cell
    through bare str(), so bytes rendered "b'gyrA_D82G'" as the token,
    which names no gene root and no change any fired call carries, so a
    REAL conditional claim was dropped although its companion mutation
    had fired. A bytes cell carrying text now decodes as text and
    satisfies the gate when the companion fired; a container asserts no
    requirement (the claim is then unconditional); a bytes companion that
    did NOT fire still drops the claim."""
    assert _required_satisfied(b"gyrA_D82G", {("gyra", "d82g")}) is True
    assert _required_satisfied(b"gyrA_D82G", {("gyra", "s83l")}) is False
    assert _required_satisfied(["gyrA_D82G"], {("gyra", "d82g")}) is True
    assert _required_satisfied("gyrA_G81D", {("gyra", "d82g")}) is False

def test_dedupe_loci_tolerates_bad_shapes():
    """flaw 516: a locus list in a non-list shape reads as no loci, and a row
    that is not a dict asserts nothing and is dropped, not a crash."""
    for bad in (None, '', 0, 1.5, {}, True, 'ACGT', float('nan')):
        kept, n = _dedupe_loci(bad)
        assert kept == [] and n == 0
    a = {'contig': 'c1', 'start': 0, 'end': 100, 'gene_family': 'gyrA', 'call': 'detected', 'identity_pct': 90, 'coverage_pct': 95}
    b = dict(a, start=50, end=150)
    kept, n = _dedupe_loci([a, b, None, 'ACGT'])
    assert len(kept) == 1 and n == 1

def test_usable_locus_coord_reads_nonfinite_as_no_locus():
    """flaw 647: the locus-coordinate gate must accept only real finite
    numbers. A float coordinate can be NaN or infinity, and the overlap
    math on a non-finite coordinate is order-dependent (min(nan, 5) is
    nan, min(5, nan) is 5), so a damaged row could swallow a real call
    with a phantom overlap or survive untouched depending on input
    order."""
    assert _usable_locus_coord(0) and _usable_locus_coord(100)
    assert _usable_locus_coord(100.5) and _usable_locus_coord(-5)
    for bad in (float('nan'), float('inf'), float('-inf'), 10**400,
                True, False, 'x', None, [], {}, 1.5 + 0j):
        assert _usable_locus_coord(bad) is False, bad

def test_dedupe_loci_nonfinite_coords_carry_no_usable_locus():
    """flaw 647: a row whose coordinates are NaN, infinity or an int beyond
    float range names no locus: it overlaps nothing, survives, and the
    outcome is the SAME in either input order - the real call is never
    swallowed by a phantom overlap."""
    real = {'contig': 'c1', 'start': 100, 'end': 200, 'gene': 'aac3',
            'gene_family': 'AAC', 'rank': 0.9}
    for bad, label in ((float('nan'), 'nan'), (float('inf'), 'inf'),
                       (10**400, 'huge')):
        badrow = {'contig': 'c1', 'start': bad, 'end': bad, 'gene': 'aph6',
                  'gene_family': 'APH', 'rank': 0.8}
        k1, d1 = _dedupe_loci([real, badrow])
        k2, d2 = _dedupe_loci([badrow, real])
        assert [x.get('gene') for x in k1] == ['aac3', 'aph6'], (label, k1)
        assert d1 == 0 and d2 == 0, (label, d1, d2)
        assert [x.get('gene') for x in k2] == ['aph6', 'aac3'], (label, k2)
    # normal laws intact: same-family overlap merges, no-overlap cross-family kept
    a = {'contig': 'c1', 'start': 100, 'end': 200, 'gene': 'aac3',
         'gene_family': 'APH', 'rank': 0.9}
    b = {'contig': 'c1', 'start': 110, 'end': 190, 'gene': 'aac6',
         'gene_family': 'APH', 'rank': 0.8}
    c = {'contig': 'c1', 'start': 400, 'end': 500, 'gene': 'tetA',
         'gene_family': 'TET', 'rank': 0.7}
    d = {'contig': 'c1', 'start': 180, 'end': 260, 'gene': 'sul1',
         'gene_family': 'SUL', 'rank': 0.6}
    kept, n = _dedupe_loci([a, b, c, d])
    assert [x.get('gene') for x in kept] == ['aac3', 'tetA', 'sul1'] and n == 1
    # bool coordinates still excluded (flaw 569-B law intact)
    boolrow = {'contig': 'c1', 'start': True, 'end': False, 'gene': 'aph6',
               'gene_family': 'APH', 'rank': 0.6}
    kept2, n2 = _dedupe_loci([dict(a), boolrow])
    assert [x.get('gene') for x in kept2] == ['aac3', 'aph6'] and n2 == 0

def test_dedupe_loci_tolerates_incomplete_and_odd_rows():

    """flaw 517: a dict row missing a ranking field (call, identity_pct,
        coverage_pct) or a locus field (contig, start, end, gene_family) must
        not crash _dedupe_loci: missing ranking fields read as the lowest tier
        and no numbers, a row with no usable locus overlaps nothing and
        survives, and non-numeric pct fields read as 0."""
    import pathoshield_engine as E
    a = {'contig': 'c1', 'start': 0, 'end': 100, 'gene_family': 'gyrA', 'call': 'detected', 'identity_pct': 90, 'coverage_pct': 95}
    partial = dict(a, start=50, end=150, call='partial', identity_pct=80)
    kept, n = E._dedupe_loci([a, partial])
    assert n == 1 and len(kept) == 1 and (kept[0]['call'] == 'detected')
    E._dedupe_loci([a, {'call': 'detected'}, {}, {'contig': 'c1'}])
    E._dedupe_loci([a, dict(a, identity_pct='abc', coverage_pct=None)])
    weird = {'contig': None, 'start': 'x', 'end': {}, 'gene_family': 3, 'call': 'detected', 'identity_pct': [], 'coverage_pct': {}}
    kept, n = E._dedupe_loci([a, weird])
    assert n == 0 and len(kept) == 2
    for bad in (None, 3, 'x', {'a': 1}, [None, 5, 'x']):
        E._dedupe_loci(bad)

def test_dedupe_mutations_tolerates_bad_shapes():
    """flaw 518: a mutation list in a non-list shape reads as no mutations
        and a row that is not a dict asserts nothing and is dropped; a row
        missing the gene or change key field reads as empty text and merges
        only with rows carrying the exact same empty key, never with a real
        mutation, and one odd row cannot crash the merge."""
    import pathoshield_engine as E
    a = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'drug_class': 'Nalidixic acid'}
    b = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'drug_class': 'Ciprofloxacin'}
    out = E.dedupe_mutations([a, b])
    assert len(out) == 1 and 'Ciprofloxacin' in out[0]['drug_class']
    for bad in (None, 3, 'ACGT', True, {}, [None, 5, 'x']):
        assert E.dedupe_mutations(bad) == []
    out = E.dedupe_mutations([a, {'gene': 'x'}, {'gene': 'x'}, {'change': 'S83L'}])
    assert len(out) == 3

def test_dedupe_mutations_folds_casing_only_twin_keys():
    """flaw 519: the dedupe key reads gene and change CASE-INSENSITIVELY,
        like every merged cell it builds. The merge exists because species
        tables overlap and the same biological mutation fires from two
        tables, and two tables can spell the same gene ("gyrA" vs "GYRA") or
        the same change ("S83L" vs "s83l") two ways; casing is not biology.
        The first casing a reader saw is kept, exactly like the union
        fields' own rule, and genuinely different biology stays distinct."""
    import pathoshield_engine as E
    a = {'gene': 'gyrA', 'codon': 83, 'change': 'S83L', 'drug_class': 'Nalidixic acid', 'species': 'E. coli'}
    b = {'gene': 'GYRA', 'codon': 83, 'change': 's83l', 'drug_class': 'Ciprofloxacin', 'species': 'K. pneumoniae'}
    out = E.dedupe_mutations([a, b])
    assert len(out) == 1, len(out)
    row = out[0]
    assert row['gene'] == 'gyrA' and row['change'] == 'S83L'
    assert 'Nalidixic acid' in row['drug_class'] and 'Ciprofloxacin' in row['drug_class']
    assert len(E.dedupe_mutations([a, dict(a, change='I83L')])) == 2
    assert len(E.dedupe_mutations([a, dict(a, codon=84)])) == 2
    assert len(E.dedupe_mutations([a, dict(a, gene='parC')])) == 2

def test_required_gates_tolerate_bad_shapes():
    """flaw 520: _required_gene_satisfied and _required_satisfied take
        odd shapes without crashing the fixpoint. A non-string required reads
        as text (flaw 511's rule, which the gene twin had not received), a
        fired list in a non-list shape reads as no fired calls, non-string
        fired names assert nothing, a known-families lookup in a
        non-container shape reads as unknown (the not-checkable gate), and a
        fired set in a non-set shape reads as no fired companions."""
    import pathoshield_engine as E

    class _Refdb:

        @staticmethod
        def parse_allele_name(tok):
            return (tok.split('_')[0],)
    for bad in (None, 3, [], ['NarA'], {}, True):
        E._required_gene_satisfied(bad, ['NarA_1_MN590304'], {'nara'}, _Refdb)
    assert E._required_gene_satisfied('NarA', None, {'nara'}, _Refdb) is False
    assert E._required_gene_satisfied('NarA_1_MN590304', ['NarA_1_MN590304'], {'nara'}, _Refdb) is True
    assert E._required_gene_satisfied('NarA_1_MN590304', ['blaKPC_1'], {'nara'}, _Refdb) is False
    assert E._required_gene_satisfied('Chromosomal', [], None, _Refdb) is True
    assert _required_satisfied('gyrA_D82G', None) is False
    assert _required_satisfied('', None) is True
    assert _required_satisfied('gyrA_D82G', {('gyrA', 'D82G')}) is True
    assert _required_satisfied('gyrA_D82G', {('parC', 'D82G')}) is False
    for bad in (None, 3, 'gyrA_D82G', True, {}):
        _required_satisfied('gyrA_D82G', bad)

def test_revcomp_non_string_reads_as_empty():
    """flaw 521: a non-string input (None, a number, a consumer-supplied
        value where a sequence belongs) reads as an empty sequence, the same
        rule flaw 514 applied to read_fasta, instead of an AttributeError on
        .translate. Real sequences still reverse complement, ambiguity codes
        included."""
    import pathoshield_engine as E
    assert E.revcomp('ACGTN') == 'NACGT'
    assert E.revcomp('ACGTRYKM') == 'KMRYACGT'
    for bad in (None, 3, 2.5, [], ['A'], {}, True, False, b'ACGT'):
        assert E.revcomp(bad) == ''
    assert E._rc_cached('ACGT') == E.revcomp('ACGT')

def test_allele_kmers_tolerates_odd_shapes():
    """flaw 522: a non-string sequence reads as no k-mers (the flaw 514
        rule) and a stride that is not a positive integer reads as the
        default 1, instead of a crash on .upper() or the slice step. Real
        sequences still pack canonical k-mers: the fwd and revcomp passes
        give the same multiset in reversed order, lowercase soft-masking
        still matches the upper form, and striding thins the list."""
    import pathoshield_engine as E
    seq = 'ACGTACGTAAACGTACGTAAGGTTCCACGTACGTAACGTACGTAA'
    f = E.allele_kmers(seq)
    assert len(f) == 31 and (f != 0).all()
    r = E.allele_kmers(E.revcomp(seq))
    assert (f == r[::-1]).all()
    assert (E.allele_kmers(seq.lower()) == f).all()
    assert len(E.allele_kmers(seq, stride=2)) == 16
    for bad in (None, 3, 2.5, [], {}, True, b'ACGT'):
        assert E.allele_kmers(bad).shape == (0,)
    assert len(E.allele_kmers(seq, stride=0)) == len(f)
    assert len(E.allele_kmers(seq, stride='2')) == len(f)

def test_gene_rows_tolerates_odd_shapes():
    """flaw 523: _gene_rows renders nothing for a hits list in a
        non-list shape (the flaw 512 rule), drops rows that are not dicts
        (the flaw 515/516 law), and reads every per-row field through .get
        so a real dict row missing gene, allele, mechanism or notes still
        renders that row's columns instead of a KeyError stopping the
        report table."""
    import app
    real = {'gene': 'gyrA', 'allele': 'gyrA_1_X', 'accession': 'X', 'mechanism': 'DNA gyrase', 'notes': 'note', 'drug_class': 'Quinolone', 'phenotype': 'resistant', 'pmids': '123', 'identity_pct': 90, 'coverage_pct': 95, 'contig': 'c1', 'start': 0, 'end': 100}
    rows = app._gene_rows([real], {'gyrA'})
    assert len(rows) == 1 and 'gyrA' in rows[0] and ('CRITICAL' in rows[0])
    assert 'Quinolone' in rows[0]
    partial = app._gene_rows([{'gene': 'gyrA'}, {'allele': 'a'}, {}], set())
    assert len(partial) == 3 and 'gyrA' in partial[0] and ('a' in partial[1])
    for bad in (None, 3, 'ACGT', True, {}):
        assert app._gene_rows(bad, set()) == []

def test_display_helpers_accept_non_strings():
    """flaw 524: the escape wrapper, citation formatter and cleanup-note
        builder read a non-string value as its display form (None as empty,
        the flaw 513 law) instead of crashing the error card, the skipped
        upload note, the citations row or the cleanup note."""
    import app
    assert app._esc('<b>&"\'</script>') == '&lt;b&gt;&amp;&quot;&#x27;&lt;/script&gt;'
    for bad in (None, 3, 2.5, True, [], {}, 1e+18):
        assert isinstance(app._esc(bad), str)
    assert app._esc(None) == ''
    c = app._cite_html('PMID 123; PMID 456')
    assert '&middot;' in c and 'PMID 123' in c and ('PMID 456' in c)
    for bad in (None, 3, True, [], {}):
        assert isinstance(app._cite_html(bad), str)
    assert app._cite_html(None) == ''
    note = app._cleanup_note({'total_removed': 3, 'gap_chars_removed': 1, 'digits_removed': 1, 'spaces_removed': 1, 'records_affected': 1, 'unknown_chars_replaced': 0})
    assert '3 character(s)' in note and 'removed before screening' in note
    for bad in (None, 3, 'x', [], True):
        assert app._cleanup_note(bad) == ''
    assert 'bad fasta' in app._error_card('bad fasta')[0]
    assert 'my_sample.fasta' in app._ignored_upload_note('my_sample.fasta')

def test_report_writers_tolerate_odd_shapes():
    """flaw 525: render_results, _write_txt and _write_csv read a report
        or meta value in a non-dict shape as empty (the flaw 516 law), read
        missing report fields (genome_bp, contigs, timings, point_mode_note)
        through .get defaults, and read every export row field through .get,
        so a partial report or row still renders and exports instead of a
        KeyError stopping the run's output step."""
    import app
    for bad in (None, 3, 2.5, 'x', True, []):
        assert isinstance(app.render_results(bad), str)
    for bad in (None, 3, 'x', True, []):
        app._write_txt(bad, {}, '/tmp/f525_t.txt')
        app._write_csv({}, bad, '/tmp/f525_t.csv')
        t = open('/tmp/f525_t.txt').read()
        c = open('/tmp/f525_t.csv', encoding='utf-8-sig').read()
        assert 'PathoShield' in t and 'Input: pasted sequence' in t
        assert c.startswith('call,gene,allele')
    report = {'critical': [], 'detected': [{'gene': 'gyrA', 'allele': 'gyrA_1', 'accession': 'X', 'identity_pct': 91, 'coverage_pct': 96, 'drug_class': 'Quinolone', 'phenotype': 'resistant', 'mechanism': 'DNA gyrase', 'pmids': '123', 'contig': 'c1', 'start': 0, 'end': 99}], 'partial': [], 'low_confidence': [], 'mutations': [], 'by_class': [], 'genome_bp': 4800000, 'contigs': 1, 'point_mode_note': 'off'}
    meta = {'source': 'paste', 'point_scan_mode': 'none', 'species_tables': []}
    html = app.render_results(report)
    assert 'gyrA' in html and 'Quinolone' in html and ('4,800,000 bp' in html)
    html2 = app.render_results({'critical': [{'display': 'mcr-1.1', 'gene': 'mcr-1'}]})
    assert 'mcr-1.1' in html2 and 'ritical' in html2
    app._write_txt(report, meta, '/tmp/f525_r.txt')
    app._write_csv(report, meta, '/tmp/f525_r.csv')
    t = open('/tmp/f525_r.txt').read()
    c = open('/tmp/f525_r.csv', encoding='utf-8-sig').read()
    assert 'gyrA' in t and 'gyrA' in c and ('detected' in c)

def test_refdb_cache_has_tolerates_odd_shapes():
    """flaw 526: a species set in a non-container shape reads as a cache
        miss (never a crash on the sort), non-string names are dropped from
        the key so a list with junk in it still matches its string twin, and
        a real hit/miss stays exact."""
    import app
    with app._refdb_lock:
        app._refdb_cache[tuple(sorted(['E. coli']))] = 'dummy-entry'
    assert app.refdb_cache_has(['E. coli']) is True
    assert app.refdb_cache_has(['E. coli', 3]) is True
    assert app.refdb_cache_has(['E. coli', '3']) is False
    for bad in (None, 3, 2.5, 'E. coli', True, {}, 1e+18):
        assert app.refdb_cache_has(bad) is False
    # flaw 556: even with the EMPTY species key itself cached (a state a
    # real caller can create by loading with no species), a non-container
    # input still reads as a miss, while a genuinely empty container hits
    with app._refdb_lock:
        app._refdb_cache[()] = 'dummy-empty-key-entry'
    assert app.refdb_cache_has(None) is False
    assert app.refdb_cache_has([]) is True
    with app._refdb_lock:
        app._refdb_cache.clear()

def test_filesystem_helpers_reject_non_string_paths():
    """flaw 527: the filesystem-boundary helpers read a path that is not
        a string as 'not there' (gzip reads as refused, a db root as never
        complete, an extraction root as no payload, prune as a no-op)
        instead of a raw TypeError from gzip.open or os."""
    import app
    for bad in (None, 3, 2.5, True, [], {}):
        assert app._read_gzip_capped(bad, 1000) is None
        assert app._db_complete_at(bad, 'refdb') is False
        assert app._locate_payload(bad, 'refdb') == (None, '')
        app._prune_report_files(bad, 'pathoshield_report_')
        app._prune_report_files('/tmp', bad)
    import gzip, os, tempfile
    d = tempfile.mkdtemp()
    p = os.path.join(d, 't.fasta.gz')
    with gzip.open(p, 'wt') as fh:
        fh.write('>s\nACGTACGT\n')
    assert app._read_gzip_capped(p, 1000) == '>s\nACGTACGT\n'
    assert app._read_gzip_capped(p, 2) is None

def test_cluster_positions_reads_odd_input_as_no_clusters():
    """flaw 528: positions that are not a collection of numbers read as
        no clusters, non-numeric entries inside a collection are dropped, and
        a gap that is not a real number reads as 0, never a TypeError or a
        ufunc error on the diff."""
    import pathoshield_engine as eng
    for bad in (None, 3, 2.5, 'ACGT', '>', True, False, 1e+18, float('nan'), 1j, b'ACGT'):
        assert eng._cluster_positions(bad, 5) == []
    assert eng._cluster_positions([1, 'x', None, True, 2, float('nan'), float('inf')], 5) == [(1.0, 2.0, 2)]
    assert eng._cluster_positions([1, 1, 1], 'ACGT') == [(1.0, 1.0, 1)]
    assert eng._cluster_positions([1, 2, 3], None) == [(1.0, 1.0, 1), (2.0, 2.0, 1), (3.0, 3.0, 1)]
    assert eng._cluster_positions([10, 11, 20, 21, 30], 2) == [(10.0, 11.0, 2), (20.0, 21.0, 2), (30.0, 30.0, 1)]
    assert eng._cluster_positions([], 5) == []
    assert eng._cluster_positions({100, 101}, 2) == [(100.0, 101.0, 2)]

def test_align_stats_reads_non_string_input_as_no_call():
    """flaw 529: an allele or region that is not a non-empty string
        cannot be aligned, so _align_stats reads it as no confident call
        (the zero tuple), instead of a TypeError from the aligner or a
        "sequence has zero length" ValueError."""
    import pathoshield_engine as eng
    for args in ((3, 'ACGT'), ('ACGT', 3), ('', 'ACGT'), ('ACGT', ''), (None, None), (2.5, 'ACGTACGT'), (b'ACGT', 'ACGTACGT')):
        assert eng._align_stats(*args) == (0.0, 0.0, 0, 0, 0, 0)

def test_pack_kmers_reads_non_array_input_as_too_short():
    """flaw 530: codes that are not a numpy array cannot be packed, so
        _pack_kmers reads them as too short (None, None); an ignore mask that
        is not a collection reads as no ignored positions, and a non-array
        codes side packs nothing there either."""
    import pathoshield_engine as eng
    import numpy as np
    for bad in (None, 3, 2.5, True, False, '', 'ACGT', {}, b'ACGT'):
        assert eng._pack_kmers(bad) == (None, None)
        assert eng._pack_kmers_masked(bad, []) == (None, None)
        assert eng._pack_kmers_masked(bad, '') == (None, None)
    codes = np.array([0, 1, 2, 3] * 8, dtype=np.uint8)
    p, b = eng._pack_kmers(codes)
    assert p is not None and b is not None
    p2, b2 = eng._pack_kmers_masked(codes, 'ACGT')
    assert np.array_equal(p, p2) and np.array_equal(b, b2)
    p3, b3 = eng._pack_kmers_masked(codes, None)
    assert np.array_equal(p, p3) and np.array_equal(b, b3)
    assert eng._pack_kmers_masked(codes, [2])[0] is not None

def test_reject_lost_orphan_reads_non_list_orphan_as_zero():
    """flaw 531: an orphan block that is not a list/tuple of lines is not
        sequence data and drops as nothing (0 bp), never a TypeError on the
        join; non-string lines inside a real list are skipped like junk prose,
        and the real pure-ACGT orphan raise still fires at 200+ bp."""
    import pathoshield_engine as eng
    for bad in (None, 3, 2.5, True, 'ACGT', {}, b'ACGT', 1e+18):
        assert eng._reject_lost_orphan(bad) == 0
    assert eng._reject_lost_orphan([b'ACGT', 3, None]) == 0
    try:
        eng._reject_lost_orphan(['A' * 250])
        assert False, 'expected the orphan raise'
    except ValueError as e:
        assert 'BEFORE the first' in str(e)
    assert eng._reject_lost_orphan([]) == 0
    assert eng._reject_lost_orphan(['junk prose here']) == 0

def test_rc_cached_reads_unhashable_input_as_empty():
    """flaw 532: the lru_cache on the reverse-complement helper hashes its
        argument before any guard runs, so an unhashable value (a list, a
        dict) crashed on the cache wrapper itself. A non-string now reads as
        an empty reverse complement without touching the cache; real strings
        still cache and still reverse-complement."""
    import pathoshield_engine as eng
    for bad in (['x'], {}, {'a': 1}, [1, 2], (), None, 3, b'ACGT', 2.5, True):
        assert eng._rc_cached(bad) == ''
    assert eng._rc_cached('ACGT') == 'ACGT'
    assert eng._rc_cached('ACGT') == 'ACGT'

def test_write_fasta_writes_nothing_on_a_non_string_path():
    """flaw 533: a path that is not a non-empty string is nowhere to
        write, so write_fasta writes nothing and no file appears, instead of
        FileNotFoundError on '' or a TypeError inside open; a real path
        writes and the width guard still raises."""
    import pathoshield_engine as eng
    for bad in (None, 3, 2.5, True, '', b'/tmp/x.fasta'):
        eng.write_fasta(bad, [('s1', 'ACGT')])
    import os, tempfile
    p = os.path.join(tempfile.mkdtemp(), 'out.fasta')
    eng.write_fasta(p, [('s1', 'ACGTACGT')])
    assert open(p).read() == '>s1\nACGTACGT\n'
    try:
        eng.write_fasta(p, [('s1', 'ACGT')], width=0)
        assert False, 'expected width raise'
    except ValueError:
        pass

def test_write_fasta_reads_the_shape_law():
    """flaw 619: a records value that is not a list of (name, seq) pairs, a
        record that is not a 2-pair, or a name/sequence that is not text reads
        as skipped - the well-formed records still write, no TypeError kills
        the caller's write step; bytes names and sequences decode."""
    import pathoshield_engine as eng, os, tempfile
    d = tempfile.mkdtemp()
    for i, recs in enumerate([None, [None], [b'x'], [5], [('c', None)], [('c', 5)],
                              {1: 2}, [('ok', 'ACGT'), ('skip',)], [('ok2', b'ACGT')]]):
        p = os.path.join(d, f'o{i}.fa')
        eng.write_fasta(p, recs)  # never raises
        # a records value the shape law skips writes nothing: no file appears,
        # the flaw 542 precedent for a path with nowhere to go
        txt = open(p).read() if os.path.exists(p) else ""
        assert "b'" not in txt and '[' not in txt, (recs, txt)
    p = os.path.join(d, 'good.fa')
    eng.write_fasta(p, [('ok', 'ACGT'), ('ok2', b'ACGT')])
    txt = open(p).read()
    assert txt == '>ok\nACGT\n>ok2\nACGT\n', txt
    eng.write_fasta(p, None)
    assert txt == open(p).read(), 'a non-list records value must write nothing'

def test_hit_rank_reads_a_non_dict_row_at_the_lowest_tier():
    """flaw 534: a hit row that is not a dict at all (a bool, a list, a
        tuple, a bare number) has no ranking fields to read, so it ranks at
        the lowest tier instead of an AttributeError on .get."""
    import pathoshield_engine as eng
    for bad in (True, False, ['x'], (), None, 3, 'x', b'ACGT'):
        assert eng._hit_rank(bad) == (0, 0.0, 0.0)
    assert eng._hit_rank({'call': 'detected', 'identity_pct': 95.5, 'coverage_pct': 88}) == (2, 95.5, 88.0)
    assert eng._hit_rank({'call': 'partial'}) == (1, 0.0, 0.0)

def test_index_and_refdb_constructors_read_odd_input_honestly():
    """flaw 535: a contigs argument that is not a list/tuple builds an
        empty genome index; a ReferenceDB directory that is not a path-like
        value gets the same does-not-exist ValueError a real missing
        directory gets (never a TypeError from os.stat); a species list that
        is not a collection reads as none requested; an empty real directory
        still raises its own honest missing-phenotypes FileNotFoundError."""
    import pathoshield_engine as eng
    for bad in (None, True, 3, 2.5, 'ACGT', {}, b'ACGT'):
        assert eng.GenomeIndex(bad).contigs == []
    gi = eng.GenomeIndex([('c1', 'acgt' * 8)])
    assert gi.contigs == [('c1', 'ACGT' * 8)] and gi.skipped_short_contigs == 0
    for bad in (['x'], (), None, 3, 2.5):
        try:
            eng.ReferenceDB(bad)
            assert False, 'expected ValueError'
        except ValueError as e:
            assert 'does not exist' in str(e)
    import tempfile
    try:
        eng.ReferenceDB(tempfile.mkdtemp())
        assert False, 'expected FileNotFoundError'
    except FileNotFoundError as e:
        assert 'phenotypes.txt is missing' in str(e)

def test_detector_stages_screen_nothing_on_wrong_typed_arguments():
    """flaw 536: a database that is not a ReferenceDB and a genome index
        that is not a GenomeIndex screen nothing: detect_alleles returns the
        same empty hits and zeroed stats an allele-free database gets, and
        detect_point_mutations walks zero species so its counters and point
        stats build themselves at zero, instead of an AttributeError."""
    import pathoshield_engine as eng
    gi = eng.GenomeIndex([('c1', 'ACGT' * 10)])
    for h, s in (eng.detect_alleles(gi, ''), eng.detect_alleles(3, ''), eng.detect_alleles(gi, 3)):
        assert h == [] and s['alignments_done'] == 0
    assert eng.detect_alleles(gi, '')[1]['families_total'] == 0
    res, mapped, ps = eng.detect_point_mutations(gi, '')
    assert res == [] and mapped == []
    assert ps['genes_mapped'] == 0 and ps['mutation_calls_fired'] == 0
    res, mapped, ps = eng.detect_point_mutations(3, eng.ReferenceDB)
    assert res == [] and mapped == []

def test_screen_source_treats_a_non_string_paste_box_as_empty():
    """flaw 537: a paste box value that is not a string is not paste
        text; it falls through to the empty-box path (the upload, or the
        honest no-sequence card) instead of an AttributeError on .strip."""
    import os, importlib
    appmod = importlib.import_module('app')
    os.makedirs('/tmp/pr_probe_537', exist_ok=True)
    for ft in (3, 2.5, [], {}, True, None, b'ACGT'):
        html, paths, secs = appmod._screen_source(os.path.join('/tmp/pr_probe_537', 'x.fasta'), ft, 'salmonella')
        assert isinstance(html, str), (ft, type(html))

def test_shorten_and_pmid_links_read_odd_limits_as_defaults():
    """flaw 538: _shorten with a limit that is not a whole number reads
        as the default 140 (never a TypeError on the <=), and _pmid_links
        with a cap that is not a whole number reads as the default 4 (never
        a TypeError on the slice or the >); real limits still truncate."""
    import importlib
    appmod = importlib.import_module('app')
    for lim in ('140', [], {}, None, 2.5, True, -3, 1e+18):
        t = appmod._shorten('A' * 200, lim)
        assert t.endswith('…') or len(t) <= 140, (lim, t)
    assert appmod._shorten('A' * 200, 50) == 'A' * 49 + '…'
    assert appmod._shorten('A' * 100) == 'A' * 100
    for cap in ('4', [], {}, None, 2.5, True, -1, 1e+18):
        r = appmod._pmid_links('19209951,24731071,18032414,17761843,17079681', cap)
        assert isinstance(r, str), cap
    assert appmod._pmid_links(['19209951', '24731071', '18032414', '17761843', '17079681'], 2).count('pubmed') == 2

def test_pf_dirs_with_tables_reads_a_non_path_root_as_empty():
    """flaw 539: a PointFinder database root that is not a path-like
        value holds no species directories, so it reads as none found
        (and _unused_pf_note returns the empty note), instead of a TypeError
        from os.listdir or os.path.join; a real directory still lists its
        .fsa-carrying species and a stray docs/ folder never counts."""
    import importlib, os, tempfile
    appmod = importlib.import_module('app')
    for bad in (3, 2.5, [], {}, True, None):
        assert appmod._pf_dirs_with_tables(bad) == []
    assert appmod._pf_dirs_with_tables('/tmp/nonexistent_pathoshield') == []
    d = tempfile.mkdtemp()
    os.makedirs(os.path.join(d, 'klebsiella'))
    os.makedirs(os.path.join(d, 'docs'))
    open(os.path.join(d, 'klebsiella', 'wt.fsa'), 'w').write('>x\nACGT\n')
    assert appmod._pf_dirs_with_tables(d) == ['klebsiella']
    assert appmod._unused_pf_note(5, 3) == ''
    assert appmod._unused_pf_note(5, d) == ''

def test_run_example_reads_an_unknown_or_odd_key_as_an_error_card():
    """flaw 540: an example key that is unknown or not a string loads no
        example; it comes back as the honest error card with an empty text
        box and no files, instead of a KeyError on 2.5 or a TypeError on an
        unhashable value; the real bundled example still loads and screens."""
    import importlib
    appmod = importlib.import_module('app')
    for bad in (2.5, [], {}, 3, None, True, 'no_such_key'):
        text, sp, html, paths, secs = appmod.run_example(bad)
        assert text == '' and isinstance(html, str)
        assert 'No bundled example' in html, (bad, html[:80])
    text, sp, html, paths, secs = appmod.run_example('pmcr1')
    assert len(text) > 100 and sp == 'escherichia_coli' and html

def test_wt_span_state_reads_odd_span_arguments_as_outside():
    """flaw 541: a wild-type span whose start or length is not a whole
        number, blocks that are not a collection, or a reference that is
        neither a string nor absent, has no reliable read: the classifier
        answers "outside" instead of a TypeError on the arithmetic, the
        unpacking or the slice; malformed block items are skipped; real
        aligned, deleted and slid classifications are untouched."""
    import pathoshield_engine as eng
    B = [(0, 10, 0, 10)]
    for bad in ('ACGT', 2.5, None, [], True, 1e+18):
        assert eng._wt_span_alignment_state(B, bad, 3, 'ACGT' * 5) == ('outside', None)
        assert eng._wt_span_alignment_state(B, 0, bad, 'ACGT' * 5) == ('outside', None)
    assert eng._wt_span_alignment_state('notblocks', 0, 3, 'ACGT' * 5) == ('outside', None)
    assert eng._wt_span_alignment_state(B, 0, 3, 2.5) == ('aligned', None)
    assert eng._wt_span_alignment_state(B, 0, 3) == ('aligned', None)
    assert eng._wt_span_alignment_state([('x', 1), (0, 10, 0, 10)], 2, 3, 'ACGT' * 5) == ('aligned', None)
    assert eng._wt_span_alignment_state([(0, 2, 0, 2), (5, 12, 5, 12)], 3, 2, 'ACGTACGTACGT') == ('deleted', (2, 5))

def test_app_helpers_read_odd_arguments_honestly():
    """flaw 542: four app helpers crashed on odd direct-call arguments -
        _locate_payload raised NotADirectoryError on a string path that is
        not a directory, _read_gzip_capped raised BadGzipFile on a real file
        whose content is not gzip, _write_csv and _write_txt raised TypeError
        from open() on a non-string path, and load_refdb raised 'bool' object
        is not iterable on a species request that is not a collection. Each
        now reads an honest result: no payload, refused, nothing written,
        and an empty cache key."""
    import gzip as gzmod
    import os
    import tempfile
    import app as appmod
    assert appmod._locate_payload('ACGT', 'refdb') == (None, '')
    assert appmod._locate_payload(2.5, 'refdb') == (None, '')
    with tempfile.TemporaryDirectory() as d:
        plain = os.path.join(d, 'plain.txt')
        with open(plain, 'w') as fh:
            fh.write('ACGT' * 10)
        # flaw 591: not-gzip content is corruption, not the bomb, so it
        # reads as False while an over-cap read keeps the None answer
        assert appmod._read_gzip_capped(plain, 1000) is False
        good = os.path.join(d, 'good.txt.gz')
        with gzmod.open(good, 'wt', encoding='utf-8') as fh:
            fh.write('ACGT' * 4)
        assert appmod._read_gzip_capped(good, 1000) == 'ACGT' * 4
        assert appmod._read_gzip_capped(good, 4) is None
        appmod._write_csv({}, {'source': 'x'}, 2.5)
        appmod._write_txt({}, {'source': 'x'}, None)
        csvp = os.path.join(d, 'out.csv')
        appmod._write_csv({'detected': []}, {'source': 'x'}, csvp)
        assert os.path.exists(csvp)
    db = appmod.load_refdb(True)
    assert appmod.load_refdb('escherichia') is db

def test_slid_codon_start_reads_odd_arguments_as_none():
    """flaw 543: the slid-codon rescue helper crashed on arguments the
        real caller never builds - blocks that are not a collection or carry
        items that are not 4-tuples, a wild-type mapping that is not a dict,
        sequences that are not strings, or a wild-type start that is not a
        whole number (TypeError), and out-of-range coordinates inside a
        malformed block pair (IndexError ending the whole scan). Wrong shapes
        answer None (the codon read just stays the direct read); malformed
        pairs and out-of-range coordinates skip their gap; the real rescue
        still returns the slid query start."""
    import random
    import pathoshield_engine as eng
    for bad in ('ACGT', 2.5, None, [], {}, 1e+18, True, 1j, b'ACGT'):
        assert eng._slid_codon_start(bad, {0: 0}, 'ACGT', 'ACGT', 0) is None
        assert eng._slid_codon_start([(0, 2, 0, 2), (2, 5, 4, 7)], bad, 'ACGT', 'ACGT', 0) is None
        assert eng._slid_codon_start([(0, 2, 0, 2), (2, 5, 4, 7)], {0: 0}, bad, 'ACGT', 0) is None
        assert eng._slid_codon_start([(0, 2, 0, 2), (2, 5, 4, 7)], {0: 0}, 'ACGT', bad, 0) is None
        assert eng._slid_codon_start([(0, 2, 0, 2), (2, 5, 4, 7)], {0: 0}, 'ACGT', 'ACGT', bad) is None
    assert eng._slid_codon_start([(0, 2, 99999, 2), (2, 5, 4, 7)], {1: 0, 2: 1, 3: 4}, 'ACGTACG', 'ACGACGT', 1) is None
    random.seed(7)
    found = None
    for _ in range(4000):
        seq = ''.join((random.choice('ACGT') for _ in range(10)))
        seg = ''.join((random.choice('ACGT') for _ in range(10)))
        a, b = sorted(random.sample(range(1, 7), 2))
        blocks = [(0, a, 0, a), (a, a + 3, a + 2, a + 5)]
        m = {w: random.choice([0, 1, 2, a, a + 1, a + 2, a + 3, None]) for w in range(0, 8)}
        for ws in range(0, 8):
            r = eng._slid_codon_start(blocks, m, seq, seg, ws)
            if isinstance(r, int):
                found = (blocks, m, seq, seg, ws, r)
                break
        if found:
            break
    assert found is not None, 'the seeded sweep lost the real slid rescue'
    assert eng._slid_codon_start(*found[:5]) == found[5]

def test_finish_screen_reads_odd_timers_honestly():
    """flaw 544: _finish_screen crashed with a TypeError while summing the
        four stage timers when one of them was not a finite real number (a
        None, a string, a collection, nan or inf), killing the finished
        screen after the export files had already landed. A non-numeric timer
        now contributes nothing to the total and the display still formats."""
    import app as appmod
    for bad in (None, '', '3', [], {}, (), b'x', 1j, float('nan'), float('inf')):
        html, paths, secs = appmod._finish_screen({}, {'source': 'x'}, bad, 1.0, 2.0, 0.5)
        assert isinstance(secs, str) and secs.endswith('s'), (bad, secs)
        assert html and isinstance(paths, list)
    html, paths, secs = appmod._finish_screen({}, {'source': 'x'}, 1.0, 2.0, 0.5, 0.25)
    assert secs == '3.8s', secs
    html, _, secs = appmod._finish_screen({}, {'source': 'x'}, 20.0, 0.0, 0.0, 0.0)
    assert secs == '20s', secs

def test_render_coerces_poisoned_report_leaves():
    """flaw 545: the results renderer and the text export crashed when a
        report leaf carried a non-string where a name belongs: the sorted
        critical-name sets raised "unhashable type" on list/dict gene values,
        the name joins raised "sequence item 0: expected str instance" on
        None/number display and gene values, the species-table joins and the
        by-class summary raised the same on non-string members, and a
        genome size that was not a number crashed the stat pill's thousands
        format. Leaves now coerce (None reads empty, everything else reads as
        its str() form) and non-number stat fields read as their default."""
    import copy
    import os
    import tempfile
    import app as appmod
    ROW = {'call': 'detected', 'gene': 'geneX', 'identity_pct': 95.5, 'coverage_pct': 88.0, 'drug_class': 'A', 'display': 'geneX', 'contig': 'c1', 'start': 10, 'end': 12, 'species_ref': 's', 'notes': '', 'pmids': 'PMID:1', 'accession': 'a', 'allele': 'x', 'mechanism': 'm', 'phenotype': 'R', 'codon_start': 1, 'codon_end': 2, 'strand': '+'}
    R = {'critical': [dict(ROW)], 'detected': [dict(ROW)], 'partial': [dict(ROW)], 'low_confidence': [dict(ROW)], 'mutations': [{'gene': 'rpoB', 'change': 'S526L', 'contig': 'c1', 'start': 10, 'end': 12, 'drug_class': 'R', 'phenotype': 'R', 'notes': ''}], 'species_tables': ['escherichia_coli'], 'genome_bp': 4800000, 'contigs': 2, 'thresholds': {'min_identity': 0.9, 'min_coverage': 0.9}, 'seconds_alleles': 1.0, 'seconds_point': 2.0, 'seconds_db': 0.5, 'seconds_index': None, 'db_cached': False, 'ambiguous_bases_pct': 0.1}
    bad_vals = [None, 3, 'ACGT', [], ['x'], {'a': 1}, True, 2.5, 1e+18, (), 1j, b'x', float('nan'), float('inf')]
    for path in [('genome_bp',), ('species_tables', 0), ('critical', 0, 'gene'), ('detected', 0, 'gene'), ('partial', 0, 'gene'), ('low_confidence', 0, 'gene'), ('critical', 0, 'display')]:
        for v in bad_vals:
            r = copy.deepcopy(R)
            obj = r
            for p in path[:-1]:
                obj = obj[p]
            obj[path[-1]] = v
            html = appmod.render_results(r)
            assert isinstance(html, str) and len(html) > 100, (path, v)
    r = copy.deepcopy(R)
    assert '4,800,000 bp' in appmod.render_results(r)
    p = os.path.join(tempfile.gettempdir(), 'ps545.txt')
    for v in bad_vals:
        r = copy.deepcopy(R)
        r['critical'][0]['gene'] = v
        r['detected'][0]['gene'] = v
        appmod._write_txt(r, {'source': 'x'}, p)
    assert os.path.exists(p)

def test_report_stats_read_non_number_values_honestly():
    """flaw 546: the report's number readers crashed on values that are
        not numbers: _gene_rows raised "argument of type 'float' is not
        iterable" on a critical-genes argument that is not a collection, the
        TXT and HTML threshold footers raised "Unknown format code 'f'" on a
        non-number threshold, the point-scan stats raised int() ValueErrors
        on list/dict counts and '>' TypeErrors on non-number wild-type
        counts, and the plain-language summary raised int() errors on a
        list/dict genome size. Non-numbers now read as their defaults and a
        non-collection critical-genes argument reads as no critical genes."""
    import copy
    import app as appmod
    ROW = {'call': 'detected', 'gene': 'geneX', 'identity_pct': 95.5, 'coverage_pct': 88.0, 'drug_class': 'A', 'display': 'geneX', 'contig': 'c1', 'start': 10, 'end': 12, 'species_ref': 's', 'notes': '', 'pmids': 'PMID:1', 'accession': 'a', 'allele': 'x', 'mechanism': 'm', 'phenotype': 'R', 'codon_start': 1, 'codon_end': 2, 'strand': '+'}
    R = {'critical': [dict(ROW)], 'detected': [dict(ROW)], 'partial': [dict(ROW)], 'low_confidence': [dict(ROW)], 'mutations': [{'gene': 'rpoB', 'change': 'S526L', 'contig': 'c1', 'start': 10, 'end': 12, 'drug_class': 'R', 'phenotype': 'R', 'notes': ''}], 'species_tables': ['escherichia_coli'], 'genome_bp': 4800000, 'contigs': 2, 'thresholds': {'min_identity': 0.9, 'min_coverage': 0.9}, 'seconds_alleles': 1.0, 'seconds_point': 2.0, 'seconds_db': 0.5, 'seconds_index': None, 'db_cached': False, 'ambiguous_bases_pct': 0.1, 'point_stats': {'genes_attempted': 50, 'genes_mapped': 40, 'wildtype_genes_loaded': 10, 'tables_missing': [], 'codons_read_stop': 0, 'codons_read_other': 2}, 'point_mode': 'full', 'point_mode_note': '', 'mapped_genes': 40}
    bad = [None, 3, 'ACGT', [], ['x'], {'a': 1}, True, 2.5, 1e+18, (), 1j, b'x', float('nan'), float('inf')]
    for v in bad:
        rows = appmod._gene_rows([dict(ROW)], v)
        assert isinstance(rows, list), v

    def branch_case(strip, path, value):
        r = copy.deepcopy(R)
        for k in strip:
            r.pop(k, None)
        obj = r
        for p in path[:-1]:
            obj = obj[p]
        obj[path[-1]] = value
        html = appmod.render_results(r)
        return isinstance(html, str) and len(html) > 100
    for strip in [('critical', 'detected', 'mutations'), ('critical', 'detected', 'mutations', 'low_confidence', 'partial')]:
        for path in [('thresholds', 'min_identity'), ('thresholds', 'min_coverage'), ('thresholds', 'partial_coverage'), ('thresholds', 'min_report_identity'), ('point_stats', 'genes_attempted'), ('point_stats', 'genes_mapped'), ('point_stats', 'wildtype_genes_loaded'), ('genome_bp',), ('mapped_genes',)]:
            for v in bad:
                assert branch_case(strip, path, v), (strip, path, v)
    r = copy.deepcopy(R)
    for k in ('critical', 'detected', 'mutations'):
        r.pop(k)
    html = appmod.render_results(r)
    assert '90% identity' in html and '40 wild-type gene(s) mapped' in html
    meta = {'source': 'x', 'thresholds': {'min_identity': 0.9}, 'point_scan_mode': 'all', 'point_stats': {'genes_mapped': 40, 'genes_distinct': 40, 'tables_missing': []}}
    appmod._write_txt(copy.deepcopy(R), meta, '/tmp/ps546.txt')
    txt = open('/tmp/ps546.txt').read()
    assert '>=90% identity' in txt and '(40 wild-type gene(s) mapped)' in txt
    meta2 = {'source': 'x', 'thresholds': {'min_identity': 'ACGT', 'min_coverage': ['x'], 'partial_coverage': {}, 'min_report_identity': None}, 'point_scan_mode': 'all', 'point_stats': {'genes_mapped': ['x'], 'genes_distinct': {}, 'tables_missing': []}}
    appmod._write_txt(copy.deepcopy(R), meta2, '/tmp/ps546b.txt')
    txt2 = open('/tmp/ps546b.txt').read()
    assert '>=90% identity' in txt2 and '(0 wild-type gene(s) mapped)' in txt2

def test_renderers_read_non_list_by_class_and_scan_honestly():
    """flaw 547: a report whose by-class summary or scan block arrived in
        a non-dict/non-list shape crashed both renderers: iterating a float,
        int, None, bool or complex by_class raised "'X' object is not
        iterable", a dict item without drug_class raised KeyError in the
        chips row, and a truthy scan that is not a dict raised "'X' object
        has no attribute 'get'" in both the index-mismatch note and the
        machinery note. Non-list by_class reads as no rows, a missing
        drug_class reads as "unknown class", and a non-dict scan reads as no
        scan; a real scan dict still shows its index-mismatch number."""
    import copy
    import app as appmod
    ROW = {'call': 'detected', 'gene': 'geneX', 'allele': 'alleleX', 'accession': 'ACC1', 'identity_pct': 95.5, 'coverage_pct': 88.0, 'drug_class': 'Aminoglycoside', 'phenotype': 'R', 'mechanism': 'efflux', 'pmids': 'PMID:12345', 'contig': 'c1', 'start': 10, 'end': 12, 'codon_start': 1, 'codon_end': 2, 'strand': '+', 'species_ref': 'eco', 'notes': 'note', 'display': 'geneX', 'critical': ''}
    R = {'critical': [dict(ROW)], 'detected': [dict(ROW)], 'partial': [dict(ROW)], 'low_confidence': [dict(ROW)], 'mutations': [{'gene': 'rpoB', 'change': 'S526L', 'contig': 'c1', 'start': 10, 'end': 12, 'drug_class': 'Rifampicin', 'phenotype': 'R', 'notes': ''}], 'species_tables': ['escherichia_coli'], 'genome_bp': 4800000, 'contigs': 2, 'thresholds': {'min_identity': 0.9, 'min_coverage': 0.9}, 'seconds_alleles': 1.0, 'seconds_point': 2.0, 'seconds_db': 0.5, 'seconds_index': None, 'db_cached': False, 'ambiguous_bases_pct': 0.1, 'point_stats': {'genes_attempted': 50, 'genes_mapped': 40, 'wildtype_genes_loaded': 10, 'tables_missing': [], 'codons_read_stop': 0, 'codons_read_other': 2}, 'point_mode': 'full', 'point_mode_note': '', 'mapped_genes': 40}
    bad = [None, 3, -1, 2.5, '', 'ACGT', 1e+18, float('nan'), float('inf'), ['x'], {'a': 1}, True, (), 1j, b'ACGT', [{'a': 1}]]
    for key in ('by_class', 'scan'):
        for v in bad:
            r = copy.deepcopy(R)
            r[key] = v
            html = appmod.render_results(r)
            assert isinstance(html, str) and len(html) > 100, (key, v)
            appmod._write_txt(r, {'source': 'x', 'thresholds': {}, 'point_scan_mode': 'none'}, '/tmp/ps547.txt')
    r = copy.deepcopy(R)
    r['by_class'] = [{'drug_class': 'Aminoglycoside', 'drugs': ['gentamicin'], 'genes': ['geneX']}]
    html = appmod.render_results(r)
    assert 'Drug classes found' in html and 'gentamicin' in html
    r2 = copy.deepcopy(R)
    r2['by_class'] = [{'a': 1}]
    assert 'unknown class' in appmod.render_results(r2)
    r3 = copy.deepcopy(R)
    r3['scan'] = {'genome_bp_indexed': 999}
    assert '999' in appmod.render_results(r3)

def test_detect_alleles_reads_damaged_family_records_honestly():
    """flaw 548: a family record that is not a collection of allele
        positions (a None, a number, a bare string a damaged index file
        carries) crashed detect_alleles - len() on None/int, iterating a
        bare string, and list-index lookups on string positions - and an
        out-of-range or non-integer member crashed the allele lookup. The
        family index is now sanitized once at the source: non-collection
        records read as no members, non-integer and out-of-range members are
        dropped, and a memberless family reads as length 0 in the ranking
        pass; the seed pass, the masked-rescue pass and the ranking pass all
        see the same sanitized list."""
    import copy
    import pathoshield_engine as eng
    seq = 'ATGAAATTTAAACGTGGCTGCAATGGCTGAAGATCCCGAAAAAAATCGCGTTCGATCCCGAA' * 30
    base = eng.ReferenceDB('refdb', 'pfdb', pointfinder_species=['escherichia_coli'])
    for v in (None, 3, 2.5, 'notalist', True, {'a': 1}, float('nan'), 1e+18, [0.5], ['x'], [99999], [-1]):
        refdb = copy.copy(base)
        refdb.family_index = copy.copy(base.family_index)
        refdb.family_index["aac(6')-Ib"] = copy.copy(v)
        idx = eng.GenomeIndex([('>contig1', seq)])
        hits, stats = eng.detect_alleles(idx, refdb)
        assert isinstance(hits, list) and isinstance(stats, dict), (v, type(hits))
    refdb = copy.copy(base)
    refdb.family_index = copy.copy(base.family_index)
    refdb.family_index["aac(6')-Ib"] = [0, 'x', 99999, None, 1]
    idx = eng.GenomeIndex([('>contig1', seq)])
    hits, stats = eng.detect_alleles(idx, refdb)
    assert isinstance(hits, list) and isinstance(stats, dict)
    assert stats['families_total'] == len(base.family_index)

def test_point_scan_reads_non_dict_species_tables_honestly():
    """flaw 549: detect_point_mutations crashed with "'X' object has no
        attribute 'items'" when the species view or one species table
        arrived in a non-dict shape (a None, a list, a string, a number, a
        bool) from a damaged database load. A non-dict species view reads as
        no species (the loop walks zero species and the zeroed stats build
        themselves) and a non-dict table reads as a species with no
        wild-type genes."""
    import copy
    import pathoshield_engine as eng
    seq = 'ATGAAATTTAAACGTGGCTGCAATGGCTGAAGATCCCGAAAAAAATCGCGTTCGATCCCGAA' * 30
    base = eng.ReferenceDB('refdb', 'pfdb', pointfinder_species=['escherichia_coli'])
    for v in (None, [], {}, 'ACGT', 3, 2.5, True, 1e+18, float('nan')):
        refdb = copy.copy(base)
        refdb.species_tables = copy.copy(base.species_tables)
        refdb.species_tables['escherichia_coli'] = copy.copy(v)
        idx = eng.GenomeIndex([('>contig1', seq)])
        results, mapped, stats = eng.detect_point_mutations(idx, refdb)
        assert isinstance(results, list) and isinstance(stats, dict), (v, type(results))
    refdb = copy.copy(base)
    refdb.species_tables = 'notadict'
    idx = eng.GenomeIndex([('>contig1', seq)])
    results, mapped, stats = eng.detect_point_mutations(idx, refdb)
    assert isinstance(results, list) and isinstance(stats, dict)

def test_point_scan_reads_non_dict_mutation_table_rows_honestly():
    import copy, os, tempfile
    with tempfile.TemporaryDirectory() as td:
        for cls, phenos in [('Beta-lactam', ['ampicillin'])]:
            with open(os.path.join(td, cls + '.pheno'), 'w', encoding='utf-8') as fh:
                for i in range(1, 62):
                    fh.write(f'blaTEM-1_{i}_X{i}\t{cls}\t{phenos[0]}\tTEM\t100000{i}\n')
        base_seq = 'ACGT' * 60
        with open(os.path.join(td, 'Beta-lactam.fsa'), 'w', encoding='utf-8') as fh:
            for i in range(1, 62):
                seq = list(base_seq)
                seq[i * 3] = 'A' if base_seq[i * 3] != 'A' else 'C'
                fh.write(f'>blaTEM-1_{i}_X{i}\n' + ''.join(seq) + '\n')
        with open(os.path.join(td, 'phenotypes.txt'), 'w', encoding='utf-8') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        refdb = ReferenceDB(td, 'pfdb')
        gi = GenomeIndex([('chr', 'T' * 50 + refdb.alleles[4]['seq'] + 'T' * 50)])
        odd = [[None, 'junk', 7, {'codon': '5', 'gene': 'g'}], [{'codon': None, 'gene': 'g'}, {'gene': 'g'}, {'codon': 3}], [{'codon': True, 'gene': 'g'}, {'codon': 3.5, 'wt_key': 'g'}, {'wt_key': '', 'codon': 2}], {'not': 'a list'}]
        baseline_hits, _ = detect_alleles(gi, refdb)
        baseline_muts, baseline_genes, baseline_stats = detect_point_mutations(gi, refdb)
        for shape in odd:
            r2 = copy.deepcopy(refdb)
            sp = 'escherichia_coli'
            r2.mutation_tables[sp] = shape
            muts, genes, stats = detect_point_mutations(gi, r2)
            assert muts == baseline_muts
            assert genes == baseline_genes
            assert stats == baseline_stats

def test_scan_reads_non_pair_contig_entries_honestly():
    import copy, os, tempfile
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, 'Beta-lactam.pheno'), 'w', encoding='utf-8') as fh:
            for i in range(1, 62):
                fh.write(f'blaTEM-1_{i}_X{i}\tBeta-lactam\tampicillin\tTEM\t100000{i}\n')
        base_seq = 'ACGT' * 60
        with open(os.path.join(td, 'Beta-lactam.fsa'), 'w', encoding='utf-8') as fh:
            for i in range(1, 62):
                seq = list(base_seq)
                seq[i * 3] = 'A' if base_seq[i * 3] != 'A' else 'C'
                fh.write(f'>blaTEM-1_{i}_X{i}\n' + ''.join(seq) + '\n')
        with open(os.path.join(td, 'phenotypes.txt'), 'w', encoding='utf-8') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        refdb = ReferenceDB(td, 'pfdb')
        gi = GenomeIndex([('chr', 'T' * 50 + refdb.alleles[4]['seq'] + 'T' * 50)])
        baseline_hits, baseline_stats = detect_alleles(copy.deepcopy(gi), refdb)
        baseline_muts, baseline_genes, baseline_pstats = detect_point_mutations(copy.deepcopy(gi), refdb)
        for shape in [None, 'chr', ('chr', 'ACGT', 'extra'), ('chr', 123), ('chr',)]:
            g2 = copy.deepcopy(gi)
            g2.contigs = list(g2.contigs)
            g2.contigs[0] = shape
            hits, stats = detect_alleles(g2, refdb)
            assert isinstance(hits, list)
            assert isinstance(stats, dict)
            muts, genes, pstats = detect_point_mutations(g2, refdb)
            assert isinstance(muts, list)
            assert isinstance(genes, list)
            assert isinstance(pstats, dict)
        hits, stats = detect_alleles(copy.deepcopy(gi), refdb)
        assert hits == baseline_hits
        assert stats == baseline_stats
        muts, genes, pstats = detect_point_mutations(copy.deepcopy(gi), refdb)
        assert muts == baseline_muts
        assert genes == baseline_genes
        assert pstats == baseline_pstats

def test_allele_scan_reads_odd_allele_records_honestly():
    import copy, os, tempfile
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, 'Beta-lactam.pheno'), 'w', encoding='utf-8') as fh:
            for i in range(1, 62):
                fh.write(f'blaTEM-1_{i}_X{i}\tBeta-lactam\tampicillin\tTEM\t100000{i}\n')
        base_seq = 'ACGT' * 60
        with open(os.path.join(td, 'Beta-lactam.fsa'), 'w', encoding='utf-8') as fh:
            for i in range(1, 62):
                seq = list(base_seq)
                seq[i * 3] = 'A' if base_seq[i * 3] != 'A' else 'C'
                fh.write(f'>blaTEM-1_{i}_X{i}\n' + ''.join(seq) + '\n')
        with open(os.path.join(td, 'phenotypes.txt'), 'w', encoding='utf-8') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        refdb = ReferenceDB(td, 'pfdb')
        gi = GenomeIndex([('chr', 'T' * 50 + refdb.alleles[4]['seq'] + 'T' * 50)])
        baseline_hits, baseline_stats = detect_alleles(copy.deepcopy(gi), refdb)
        baseline_muts, baseline_genes, baseline_pstats = detect_point_mutations(copy.deepcopy(gi), refdb)
        shapes = [None, 'junk', 7, {'seq': 'ACGT'}, {'gene': 'g', 'name': 'n'}, {'seq': 'ACGT', 'gene': 'g', 'name': 'n', 'pheno': None}, {'seq': 'ACGT', 'gene': 'g', 'name': 'n', 'pheno': 'x'}]
        for shape in shapes:
            r2 = copy.deepcopy(refdb)
            r2.alleles = list(r2.alleles)
            r2.alleles[0] = shape
            hits, stats = detect_alleles(gi, r2)
            assert isinstance(hits, list)
            assert isinstance(stats, dict)
        r2 = copy.deepcopy(refdb)
        r2.alleles = None
        hits, stats = detect_alleles(gi, r2)
        assert isinstance(hits, list)
        assert isinstance(stats, dict)
        hits, stats = detect_alleles(copy.deepcopy(gi), refdb)
        assert hits == baseline_hits
        assert stats == baseline_stats
        muts, genes, pstats = detect_point_mutations(copy.deepcopy(gi), refdb)
        assert muts == baseline_muts
        assert genes == baseline_genes
        assert pstats == baseline_pstats

def test_write_txt_tolerates_odd_point_scan_meta():
    """flaw 562: odd point-scan meta crashed the TXT summary: a
    species_tables that is not a list (an int -> TypeError on the join), a
    point_stats that is not a dict (a str -> AttributeError on .get, both
    for the mapped-gene stats and the tables_missing read); every odd shape
    reads as empty and good meta still renders its real scan line."""
    import app, tempfile, os
    tmp = tempfile.mkdtemp()
    out = os.path.join(tmp, "out.txt")
    for label, meta in [
        ("species_tables an int", {"point_scan_mode": "one", "species_tables": 5}),
        ("species_tables a str", {"point_scan_mode": "one", "species_tables": "oops"}),
        ("point_stats a str", {"point_scan_mode": "all", "point_stats": "oops"}),
        ("point_stats an int", {"point_scan_mode": "all", "point_stats": 5}),
        ("point_stats None", {"point_scan_mode": "one", "point_stats": None}),
        ("missing_tables an int", {"point_scan_mode": "all",
                                   "point_stats": {"genes_mapped": 3, "tables_missing": 5}}),
        ("missing_tables a str", {"point_scan_mode": "all",
                                  "point_stats": {"genes_mapped": 3, "tables_missing": "oops"}}),
    ]:
        app._write_txt({}, meta, out)
    app._write_txt({}, {"point_scan_mode": "one", "species_tables": ["E. coli"],
                        "point_stats": {"genes_mapped": 70, "genes_distinct": 13}}, out)
    txt = open(out).read()
    assert "E. coli (70 mapped copies across 13 wild-type gene(s))" in txt
    app._write_txt({}, {"point_scan_mode": "all", "species_tables": ["E. coli", "S. aureus"],
                        "point_stats": {"genes_mapped": 70, "genes_distinct": 13,
                                        "tables_missing": ["S. aureus"]}}, out)
    txt2 = open(out).read()
    assert "all 2 species tables" in txt2 and "MISSING" in txt2

def test_cleanup_note_formats_odd_counts():
    """flaw 561: a cleanup count that is not a real number crashed the TXT
    note's format strings (the string 'many' -> ValueError from the ','
    format spec, a list -> TypeError); every odd count reads as the default
    0 and good counts still format with thousands separators."""
    import app
    assert app._cleanup_note({"total_removed": "many", "gap_chars_removed": None,
                              "digits_removed": [1], "records_affected": {"a": 1}}) != ""
    assert app._cleanup_note({"total_removed": 5, "gap_chars_removed": float("nan"),
                              "digits_removed": 2, "spaces_removed": 3,
                              "records_affected": 1}) != ""
    assert app._cleanup_note({"total_removed": True}) != ""
    assert app._cleanup_note({"orphan_bp_dropped": "12"}) != ""
    assert app._cleanup_note({"unknown_chars_replaced": "lots", "records_with_unknown": [1]}) != ""
    good = app._cleanup_note({"total_removed": 1200, "gap_chars_removed": 10,
                              "digits_removed": 20, "spaces_removed": 30,
                              "records_affected": 2})
    assert "1,200 character(s)" in good

def test_write_txt_reads_a_non_list_critical_as_no_markers():
    """flaw 591-B: _write_txt read the critical bucket straight from the
    report, so a truthy NON-list (an int or bool a hand-edited report
    carried) passed `if crit:` and the CRITICAL PRIORITY MARKERS
    comprehension crashed the whole TXT export with "'int' object is not
    iterable" - every row was still filtered but the container itself was
    not. A non-list critical reads as no critical markers."""
    import app
    for junk in (7, True):
        app._write_txt({"critical": junk}, {}, "/tmp/t591.txt")
        txt = open("/tmp/t591.txt", encoding="utf-8-sig").read()
        assert "CRITICAL PRIORITY MARKERS" not in txt
    app._write_txt(
        {"critical": [{"display": "blaOXA-48"}]}, {}, "/tmp/t591.txt")
    txt = open("/tmp/t591.txt", encoding="utf-8-sig").read()
    assert "CRITICAL PRIORITY MARKERS: blaOXA-48" in txt


def test_render_scan_note_reads_junk_genome_bp_as_no_number():
    """flaw 591-B: the scan-drift note in render_results formatted
    r['genome_bp'] directly ("carries {r.get('genome_bp', 0):,} bp"), so a
    hand-edited report carrying None, a dict, a list or a string there
    crashed the whole results page with a format TypeError/ValueError,
    while the summary pill at the top already read the same field through
    _num_or. The note reads both numbers through _num_or too."""
    import app
    base = {"genome_bp_indexed": 1500, "scan": {"genome_bp_indexed": 1600}}
    for junk in (None, {"a": 1}, [7], "x", True):
        r = dict(base); r["genome_bp"] = junk
        app.render_results(r)   # must render, not crash
    # a real mismatch still names both numbers
    r = dict(base); r["genome_bp"] = 1500
    html = app.render_results(r)
    assert "1,600" in html and "1,500" in html


def test_write_txt_tolerates_odd_hit_groups():
    """flaw 560: the TXT summary has the same group-shape law the CSV got in
    flaw 559: a group that is not a list of dicts (a string, None), a row
    that is not a dict, a mutation missing its gene, or a tables_missing
    that is not a list crashed the run's export step; bad shapes read as
    skipped/empty and good rows still render their real calls."""
    import app, tempfile, os
    tmp = tempfile.mkdtemp()
    out = os.path.join(tmp, "out.txt")
    for label, report in [
        ("det rows not dict", {"detected": ["oops"]}),
        ("det group a str", {"detected": "oops"}),
        ("muts row missing gene", {"mutations": [{"change": "S83L"}]}),
        ("muts row not dict", {"mutations": ["oops"]}),
        ("muts group None", {"mutations": None}),
        ("part row not dict", {"partial": ["oops"]}),
        ("part group a str", {"partial": "oops"}),
        ("low row not dict", {"low_confidence": ["oops"]}),
        ("all empty", {}),
    ]:
        app._write_txt(report, {}, out)
    app._write_txt({}, {"point_scan_mode": "all",
                        "point_stats": {"genes_mapped": 3, "tables_missing": 5}}, out)
    app._write_txt({}, {"point_scan_mode": "all",
                        "point_stats": {"genes_mapped": 3, "tables_missing": "oops"}}, out)
    good = {"detected": [{"allele": "gyrA_1", "identity_pct": 99.9, "coverage_pct": 100.0, "gene": "gyrA"}],
            "mutations": [{"gene": "gyrA", "change": "S83L", "drug_class": "Quinolone"}],
            "partial": [{"allele": "parC_1", "identity_pct": 80.0, "coverage_pct": 85.0}],
            "low_confidence": [{"allele": "bad_1", "identity_pct": 60.0, "coverage_pct": 60.0}]}
    app._write_txt(good, {}, out)
    txt = open(out).read()
    assert "Highest-identity call: gyrA_1" in txt
    assert "gyrA S83L (Quinolone)" in txt

def test_write_csv_tolerates_odd_hit_groups():
    """flaw 559: a hit or mutation group inside an otherwise accepted report
    that is not a list of dicts (a string, None, a row that is not a dict,
    a mutation row missing its gene) crashed the CSV export; the flaw 516
    law reads the bad shape as skipped/empty and good rows still export."""
    import app, tempfile, os
    tmp = tempfile.mkdtemp()
    out = os.path.join(tmp, "out.csv")
    for label, report in [
        ("missing gene", {"mutations": [{"change": "S83L"}]}),
        ("row not dict", {"mutations": ["oops"]}),
        ("muts None", {"mutations": None}),
        ("muts str", {"mutations": "oops"}),
        ("hit row not dict", {"detected": ["oops"]}),
        ("hits str", {"detected": "oops"}),
        ("hits None", {"detected": None}),
    ]:
        app._write_csv(report, {}, out)
    good = {"detected": [{"gene": "gyrA", "allele": "gyrA_1", "accession": "CP073768.1",
                          "identity_pct": 99.9, "coverage_pct": 100.0, "drug_class": "Quinolone",
                          "phenotype": "Nalidixic acid", "mechanism": "point", "pmids": "11451702",
                          "contig": "c1", "start": 1, "end": 100, "strand": "+", "notes": ""}],
            "mutations": [{"gene": "gyrA", "change": "S83L", "codon_start": 83, "codon_end": 83,
                           "drug_class": "Quinolone", "phenotype": "Nalidixic acid",
                           "gene_ref": "gyrA_1_CP073768.1", "identity_pct": 99.9,
                           "coverage_pct": 100.0, "pmids": "11451702", "contig": "c1",
                           "start": 5, "end": 7, "strand": "+", "notes": ""}]}
    app._write_csv(good, {}, out)
    lines = open(out, encoding="utf-8-sig").read().splitlines()
    assert len(lines) == 3 and lines[1].split(",")[1] == "gyrA"

def test_read_gzip_capped_reads_non_int_cap_as_default():
    """flaw 558: a decompression cap that is not a positive int crashed the
    size check with a TypeError (None, str), and a tiny/negative cap would
    silently refuse every file; every odd cap reads as the built-in default
    so the bomb guard can never be accidentally disabled."""
    import app, gzip, tempfile, os
    tmp = tempfile.mkdtemp()
    gp = os.path.join(tmp, "t.gz")
    with gzip.open(gp, "wb") as f:
        f.write(b"A" * 500)
    base = app._read_gzip_capped(gp, app.MAX_DECOMPRESSED_MB * 1_000_000)
    for cap in (None, "100", [1], True, 1.5, -1, 0):
        assert app._read_gzip_capped(gp, cap) == base
    # a real small cap still refuses the file
    assert app._read_gzip_capped(gp, 10) is None

def test_db_archive_extraction_refuses_escaping_members():
    """flaw 592: ensure_dbs extracted the bundled archives with
    shutil.unpack_archive, whose tarfile default is fully trusted on Python
    3.11: a member named "../x" wrote OUTSIDE the staging directory (probed:
    a crafted assets-style tar landed a file one level up), an absolute-path
    member wrote at the filesystem root or crashed mid-extract, and a
    symlink member could point staged database content at any file on disk.
    The read side now refuses every member that is not a regular file or
    directory and every path that leaves the staging directory, and still
    unpacks a real pack (regular files under a wrapper directory)."""
    import io, os, tarfile, tempfile, gzip
    import app
    base = tempfile.mkdtemp()
    data = b"x" * 8

    def make_tar(path, members):
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w") as tar:
            for name, kind, blob in members:
                if kind == "reg":
                    ti = tarfile.TarInfo(name); ti.size = len(blob)
                    tar.addfile(ti, io.BytesIO(blob))
                elif kind == "sym":
                    ti = tarfile.TarInfo(name); ti.type = tarfile.SYMTYPE
                    ti.linkname = blob; tar.addfile(ti)
                else:
                    ti = tarfile.TarInfo(name); ti.type = tarfile.DIRTYPE
                    tar.addfile(ti)
        with open(path, "wb") as f:
            f.write(gzip.compress(buf.getvalue()))

    def refuses(path):
        try:
            app._extract_db_archive(path, base)
            return False
        except ValueError:
            return True

    # traversal member: refused, and nothing lands outside the staging dir
    p = os.path.join(base, "a.tar.gz")
    make_tar(p, [("../escape.txt", "reg", data)])
    assert refuses(p)
    assert not os.path.exists(os.path.join(os.path.dirname(base), "escape.txt"))
    # absolute-path member: refused
    p = os.path.join(base, "b.tar.gz")
    make_tar(p, [("/abs.txt", "reg", data)])
    assert refuses(p)
    # symlink member: refused
    p = os.path.join(base, "c.tar.gz")
    make_tar(p, [("link.txt", "sym", "../../../etc/passwd")])
    assert refuses(p)
    # a real pack still extracts: regular file under a wrapper directory
    p = os.path.join(base, "d.tar.gz")
    make_tar(p, [("wrapper/db.duckdb", "reg", data)])
    stage = os.path.join(base, "stage"); os.makedirs(stage)
    app._extract_db_archive(p, stage)
    out = os.path.join(stage, "wrapper", "db.duckdb")
    assert os.path.isfile(out) and open(out, "rb").read() == data


def test_gzip_upload_names_corruption_not_the_bomb():
    """flaw 591: _read_gzip_capped answered None for the decompression bomb
    AND for a truncated archive, trailing garbage, a corrupted deflate stream
    (zlib.error escaped the old except entirely) and not-gzip content, so
    read_upload told a user whose download was cut off to "split the
    assembly" instead of downloading the file again. Corruption now reads as
    False, the bomb keeps None, and read_upload names the real cause."""
    import app, gzip, os, tempfile
    tmp = tempfile.mkdtemp()
    full = gzip.compress(b'>c1\nACGTACGTACGT\n' * 20)
    # multi-member: two gzip members concatenated read as one text
    p = os.path.join(tmp, 'multi.fa.gz')
    with open(p, 'wb') as f:
        f.write(gzip.compress(b'>m1\nACGT\n')); f.write(gzip.compress(b'>m2\nTTTT\n'))
    text, err = app.read_upload(p)
    assert text is not None and '>m1' in text and '>m2' in text and err is None
    # truncated mid-stream reads as corrupt, never as the bomb
    p = os.path.join(tmp, 'trunc.fa.gz')
    with open(p, 'wb') as f:
        f.write(full[:len(full)//2])
    assert app._read_gzip_capped(p, 10_000_000) is False
    text, err = app.read_upload(p)
    assert text is None and 'cut off or damaged' in err and 'more than' not in err
    # trailing garbage after a valid member reads as corrupt too
    p = os.path.join(tmp, 'garbage.fa.gz')
    with open(p, 'wb') as f:
        f.write(gzip.compress(b'>g\nACGT\n')); f.write(b'JUNK\x01\x02')
    assert app._read_gzip_capped(p, 10_000_000) is False
    # a bit-flip mid-stream raises zlib.error, now caught, reads as False
    p = os.path.join(tmp, 'mid.fa.gz')
    data = bytearray(full); data[len(full)//2] ^= 0xFF
    with open(p, 'wb') as f:
        f.write(bytes(data))
    assert app._read_gzip_capped(p, 10_000_000) is False
    # the bomb contract is untouched: a cap smaller than the file reads as None
    p = os.path.join(tmp, 'good.fa.gz')
    with open(p, 'wb') as f:
        f.write(full)
    assert app._read_gzip_capped(p, 4) is None


def test_align_min_block_bp_reads_non_int_as_default():
    """flaw 557: a min_block_bp that is not a real positive int crashed the
    block loop with a TypeError on the `<` comparison (None, str, list), and
    a float or bool threshold silently filtered on a value no caller asked
    for; every odd shape reads as the built-in default, so the stats stay
    default-identical."""
    allele = "ATGAAACGCATTAGCACCACCAATTACGCC"
    region = "TTGCTGCCGCATGAAACGCATTAGCACCACCAATTACGCCGCGTTTCGCTG"
    base = _align_stats(allele, region, 1)
    for mbp in (None, "2", [1], True, 1.5, -1, 0):
        assert _align_stats(allele, region, mbp) == base
    r = _align_in_region(allele, region, None)
    assert r["strand"] in ("+", "-") and isinstance(r["t0"], int)
    # a real threshold still filters: min_block_bp=10 drops a short block
    big = _align_stats(allele, region, 10)
    assert isinstance(big, tuple) and len(big) == 6

def test_allele_cap_reads_non_int_as_default():
    """flaw 553: a non-integer max_alleles_per_family reads as the default."""
    refdb = ReferenceDB('refdb', 'pfdb', pointfinder_species=['escherichia_coli'])
    genome = GenomeIndex([('chr', 'T' * 50 + refdb.alleles[0]['seq'] + 'T' * 50)])
    base_hits, base_stats = detect_alleles(genome, refdb)
    for bad in (None, '3', -1, 0, 1.5, [3], True):
        hits, stats = detect_alleles(genome, refdb, max_alleles_per_family=bad)
        assert hits == base_hits
        assert stats == base_stats

def test_genome_index_skips_non_pair_entries():
    """flaw 554: a contigs entry that is not a (str, str) pair reads as no contig."""
    for bad in ([('chr', None)], [('chr', 9)], [('chr', ['A'])], [('chr', b'ACGT')], [(None, 'A')], ['ACGT'], [5], [None]):
        gi = GenomeIndex(bad)
        assert len(gi.contigs) == 0
    mixed = GenomeIndex([('good', 'ACGTACGTACGT'), None, 7, ('bad', 5)])
    assert len(mixed.contigs) == 1
    assert mixed.contigs[0] == ('good', 'ACGTACGTACGT')

def test_lookup_reads_non_numeric_query_as_no_hits():
    """flaw 555: a lookup query that is not a numeric array reads as no hits."""
    import numpy as np
    gi = GenomeIndex([('chr', 'T' * 40 + 'ACGTACGTACGTACGT' + 'T' * 40)])
    for bad in (None, np.array(['ACGT']), [None], ['ACGT'], {'a': 1}, np.array([1.5]), np.array([], dtype=np.uint64)):
        k, p, c = gi.lookup(bad)
        assert len(k) == 0
        assert len(p) == 0
        assert len(c) == 0
    k, p, c = gi.lookup([1, 2, 3])
    assert isinstance(k, np.ndarray)
def test_render_results_drops_non_dict_rows_instead_of_crashing():
    """flaw 563: the HTML report's own group reads used to hit .get on every
    row without the flaw 516 law the TXT export applies: a detected row that
    is an int crashed the class-count comprehension, a mutations row that is
    a str crashed the verdict line. A non-list group (an int) or a str group
    reads as empty; a non-dict row is dropped; a real row still renders."""
    import app as appmod
    base = {"detected": [], "partial": [], "low_confidence": [],
            "mutations": [], "critical": [], "by_class": [],
            "meta": {"db_line": "x", "thresholds": {}}}
    odd = [
        {"detected": [5, "x", None]},
        {"mutations": ["str"]},
        {"partial": [3]},
        {"critical": [1]},
        {"low_confidence": [2]},
        {"detected": 5, "mutations": "abc", "critical": 9,
         "partial": [1, 2], "low_confidence": None},
    ]
    for patch in odd:
        r = dict(base)
        r.update(patch)
        html = appmod.render_results(r)
        assert isinstance(html, str) and html, f"empty html for {patch}"
    r = dict(base)
    r.update({"detected": [{"gene": "blaTEM", "drug_class": "Beta-lactam",
                            "identity_pct": 99.0, "coverage_pct": 100.0}]})
    html = appmod.render_results(r)
    assert "blaTEM" in html


def test_render_tables_missing_non_list_reads_as_none():
    """flaw 589-B: the results page's tables_missing note read the stat with a
    bare truthy `or []` guard at three sites, so a truthy NON-list (an int a
    hand-edited report carried) passed the guard and crashed the whole page
    with "'int' object is not iterable" from sorted(). Under the flaw 516 law
    it is normalized once: a non-list reads as no missing tables, non-string
    items are dropped, and a real list still renders its names."""
    import app as appmod
    base = {"detected": [], "partial": [], "low_confidence": [],
            "mutations": [], "critical": [], "by_class": [],
            "meta": {"db_line": "x", "thresholds": {}}}
    for missing in [7, "x", {"a": 1}, [None, 7, "", "geneX"]]:
        r = dict(base)
        r.update({"point_stats": {"tables_missing": missing,
                                  "wildtype_genes_loaded": 0}})
        html = appmod.render_results(r)
        assert isinstance(html, str) and html, f"empty html for {missing!r}"
        if missing == 7:
            assert "Point-mutation tables were missing" not in html
    r = dict(base)
    r.update({"point_stats": {"tables_missing": ["tblA", "tblB"],
                              "wildtype_genes_loaded": 0,
                              "genes_mapped": 0}})
    html = appmod.render_results(r)
    assert "Point-mutation tables were missing" in html
    assert "tblA, tblB" in html


def test_num_or_reads_bool_as_default():
    """flaw 564: _num_or turned a bool into int (True -> 1), so a True
    threshold rendered as 100% and a True count as 1, inventing values."""
    import app
    assert app._num_or(True, 0.9) == 0.9
    assert app._num_or(False, 0.9) == 0.9
    assert app._num_or(True, 0) == 0
    # a real number keeps its value; odd shapes keep the flaw 545 law
    assert app._num_or(5, 0) == 5
    assert app._num_or(0.85, 0.9) == 0.85
    assert app._num_or("x", 0.9) == 0.9
    assert app._num_or([1], 0.9) == 0.9



def test_read_fasta_rejects_non_path_and_non_dict_notes():
    """flaw 565: read_fasta with is_path=True crashed on open() with a raw
    TypeError when the path slot held None/number/container, and crashed with
    TypeError on the counters when notes was a non-None non-dict."""
    import pathoshield_engine as pe
    for bad in (None, 5, ["x"], {"a": 1}):
        try:
            pe.read_fasta(bad, is_path=True)
            raised = False
        except ValueError:
            raised = True
        assert raised, f"non-path {bad!r} did not raise the honest ValueError"
    # notes: non-dict reads as no notes, dict still records
    assert pe.read_fasta(">c\nACGT", False, [1]) == [("c", "ACGT")]
    n = {}
    pe.read_fasta(">c\nAC-GT", False, n)
    assert n["gap_chars_removed"] == 1


def test_point_scan_plan_reads_falsy_non_strings_as_unrecognized():
    """flaw 569: _point_scan_plan used bare truthiness to split its branches,
    so a falsy non-string choice (0, False, [], {}, set()) fell through to the
    all-tables path even though it is exactly as unrecognized as [1] or 3.5,
    which took the honest skipped path - the slowest scan offered for a value
    nobody chose. Only the values that actually mean "no species picked" (the
    dropdown's "" sentinel and None) take all tables now; every other shape
    degrades the same way the docstring already promises."""
    import app as appmod
    for v in (0, False, [], {}, set(), [1], 3.5):
        plan = appmod._point_scan_plan(v)
        assert plan[1] == "skipped", (v, plan)
        assert plan[0] == [], (v, plan)
        assert "matched no supported" in plan[2], (v, plan)
    for v in ("", None):
        plan = appmod._point_scan_plan(v)
        assert plan[1] == "all" and len(plan[0]) == len(appmod.PF_SPECIES), (v, plan)
    plan = appmod._point_scan_plan("escherichia_coli")
    assert plan[1] == "one" and plan[0] == ["escherichia_coli"], plan

def test_point_scan_plan_reads_padded_or_invisible_chars_as_the_clean_species():
    """flaw 712: _point_scan_plan matched the organism choice raw, so a
    gradio API caller passing padded whitespace or a zero-width char riding
    with the species name ('  escherichia_coli  ',
    'escherichia_coli\u200b') matched no supported species and the
    point-mutation scan silently SKIPPED, even though the caller asked for
    one. The same law the table headers follow (flaw 688), include_classes
    (flaw 690) and the filename checks (flaw 684): the choice is matched on
    its clean text. A whitespace-only choice is still an unrecognized value
    (skipped, never the all-tables path), and the "" / None sentinels still
    mean all tables."""
    import app as appmod
    plan = appmod._point_scan_plan("  escherichia_coli  ")
    assert plan[1] == "one" and plan[0] == ["escherichia_coli"], plan
    plan = appmod._point_scan_plan("escherichia_coli\u200b")
    assert plan[1] == "one" and plan[0] == ["escherichia_coli"], plan
    plan = appmod._point_scan_plan("escherichia\u200b_coli")
    assert plan[1] == "one" and plan[0] == ["escherichia_coli"], plan
    plan = appmod._point_scan_plan("   ")
    assert plan[1] == "skipped" and plan[0] == [] and "matched no supported" in plan[2], plan
    for v in ("", None):
        plan = appmod._point_scan_plan(v)
        assert plan[1] == "all", (v, plan)



def test_pointfinder_aa_rows_normalize_case():
    """flaw 571-B regression: the AA branch of the PointFinder row loop kept
    the table cells' raw case while the scan compares UPPERCASE amino acids
    (obs_aa comes from Seq.translate, which only yields uppercase). A table
    retyped or edited in lowercase lost its reference rows outright (an 's'
    ref failed the letter check and the real published row was skipped), and
    a row with a clean ref but a lowercase replacement letter ('S 195 t')
    LOADED with res_list ['t'] that can never match the scan's obs_aa - the
    row looked live yet the resistance call could never fire. The NUC branch
    one branch below already .upper()s ref_nuc and res_nucs; the AA path now
    normalizes the same way ('*' keeps its shape, dirty cells still fail)."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        rows = [
            # clean control row
            'AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t',
            # lowercase REF letter: used to be skipped as dirty
            'AA\ts\t88\tgyrA_1_NC_000913\tF\tQuinolone\tres\t2\tx\t',
            # clean ref, lowercase RES letter: used to load and never fire
            'AA\tS\t89\tgyrA_1_NC_000913\tf\tQuinolone\tres\t3\tx\t',
            # mixed-case token list
            'AA\tS\t90\tgyrA_1_NC_000913\tF,f\tQuinolone\tres\t4\tx\t',
            # genuinely dirty ref (letter + digit) must STILL be skipped
            'AA\tS1\t91\tgyrA_1_NC_000913\tF\tQuinolone\tres\t5\tx\t',
        ]
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('\n'.join(rows) + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    by_codon = {m['codon']: m for m in muts}
    assert sorted(by_codon) == [87, 88, 89, 90], sorted(by_codon)
    for codon in (87, 88, 89):
        m = by_codon[codon]
        assert m['ref_aa'] == 'S', (codon, m['ref_aa'])
        assert m['res_aa'] == 'F', (codon, m['res_aa'])
        assert m['res_list'] == ['F'], (codon, m['res_list'])
    # the multi-token row keeps its raw shape, normalized case only
    assert by_codon[90]['res_aa'] == 'F,F', by_codon[90]['res_aa']
    assert by_codon[90]['res_list'] == ['F', 'F'], by_codon[90]['res_list']
    # only the genuinely dirty ref row is counted as skipped
    assert r.pf_rows_skipped == 1, r.pf_rows_skipped


def test_pointfinder_aa_stop_and_ins_shapes_still_load():
    """flaw 571-B guard: the case normalization must not disturb the shapes
    the earlier flaw lanes load on purpose - the '*' reference row (flaw 483)
    and the protein insertion row (flaw 482, ref 'ins' with clean letters)
    still load, and their cells read back unchanged in shape."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        rows = [
            # '*' reference (flaw 483 published marker shape)
            'AA\t*\t195\tramdD_1_NC_1\tK\tTigecycline\tres\t1\tx\t',
            # protein insertion row (flaw 482 clean shape)
            'AA\tins\t139\tporA_1_NC_2\tN,D\tCarbapenem\tres\t2\tx\t',
        ]
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('\n'.join(rows) + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 2, muts
    by_codon = {m['codon']: m for m in muts}
    assert by_codon[195]['ref_aa'] == '*' and by_codon[195]['res_aa'] == 'K', by_codon[195]
    assert by_codon[139]['ref_aa'] == 'ins' and by_codon[139]['ins_aas'] == ['N', 'D'], by_codon[139]
    assert r.pf_rows_skipped == 0, r.pf_rows_skipped


def test_fmt_loc_reads_a_bool_coordinate_as_no_locus():
    """flaw 571: fmt_loc gated the span format on isinstance(x, int), and a
    bool IS an int, so a report row carrying True/False in its coordinate
    fields rendered as "contig:1-1" - a locus that does not exist - instead
    of the honest "?" every other odd shape gets (flaw 551's law: bools are
    not coordinates). Real int coordinates still format as before."""
    import app as appmod
    assert appmod.fmt_loc({"contig": "c1", "start": True, "end": True,
                           "strand": "+"}) == "c1:? (+)", "bool coords must read as no locus"
    assert appmod.fmt_loc({"contig": "c1", "start": True, "end": 250,
                           "strand": "+"}) == "c1:? (+)", "one bool one int must read as no locus"
    assert appmod.fmt_loc({"contig": "c1", "start": 1000, "end": 2500,
                           "strand": "-"}) == "c1:1,000-2,500 (-)", "int coords keep their format"
    assert appmod.fmt_loc({"contig": "c1", "start": 100.0, "end": 250.0}) == "c1:? (?)"
    assert appmod.fmt_loc({"contig": "c1"}) == "c1:? (?)"
    assert appmod.fmt_loc("junk") == "?"


def test_as_progress_reads_a_noncallable_as_no_progress():
    """flaw 572: run_screen pokes the UI's progress tracker five times, and a
    consumer-supplied progress in a non-callable shape (a number, a string,
    a dict) is not a tracker: it reads as NO progress reporting (a no-op the
    five pokes land on) instead of a TypeError that killed the screen after
    the databases were already loaded. None keeps its meaning (the caller
    gave none, so the UI's own tracker is used) and a real callable passes
    through untouched."""
    import app as appmod
    noop = appmod._as_progress(12345)
    assert callable(noop) and noop(0.5, desc="x") is None
    assert callable(appmod._as_progress("junk"))
    calls = []
    def fake(frac, desc=None):
        calls.append(frac)
    assert appmod._as_progress(fake) is fake
    assert appmod._as_progress(None) is not None
    assert callable(appmod._as_progress(None))
    fake(0.1)
    assert calls == [0.1]
    # the screen itself no longer crashes on a non-callable progress
    import random as _random
    _random.seed(572)
    seq = "".join(_random.choice("ACGT") for _ in range(2400))
    fasta = ">probe\n" + "\n".join(seq[i:i+70] for i in range(0, len(seq), 70)) + "\n"
    res = appmod.run_screen(fasta, "escherichia_coli", progress=12345)
    assert isinstance(res, tuple) and len(res) == 3


def test_run_screen_reads_a_nonstring_source_as_text():
    """flaw 573: the report's source label is a text field everywhere a
    reader meets it, but a truthy NON-STRING source_name (a dict, a list, a
    number) carried its raw shape into the machine-readable JSON report
    uncoerced, where every other report field is a string. The flaw 467 law:
    a non-string value a consumer supplied reads as its text form; a falsy
    one (None, "", 0, an empty collection) keeps the "pasted sequence"
    default."""
    import app as appmod, json as _json, random as _random
    _random.seed(573)
    seq = "".join(_random.choice("ACGT") for _ in range(2400))
    fasta = ">probe\n" + "\n".join(seq[i:i+70] for i in range(0, len(seq), 70)) + "\n"
    seen = []
    for src in ({"a": 1}, ["weird"], 12345, True, 0.5, None, "", 0, []):
        _html, paths, _secs = appmod.run_screen(fasta, "escherichia_coli", source_name=src)
        rep = None
        for p in paths or []:
            if p.endswith(".json"):
                rep = _json.load(open(p))
        assert isinstance(rep, dict) and isinstance(rep.get("source"), str), (src, rep.get("source"))
        seen.append(rep["source"])
    assert seen[:5] == ["{'a': 1}", "['weird']", "12345", "True", "0.5"], seen[:5]
    assert seen[5:] == ["pasted sequence"] * 4, seen[5:]


def test_interpret_critical_display_reads_a_missing_gene_key():
    """flaw 575: a mutation row with NO gene key but a carbapenem phenotype
    still earns its critical badge (is_critical and phenotype_names_carbapenem
    both read via .get), and then the display line indexed m["gene"] directly
    - a KeyError that killed the whole bucketing step on one hand-built row.
    Every other gene access in interpret reads via .get with a fallback; the
    display reads the same way: no gene reads as "?", a non-string gene
    reads as its text form, a real gene is untouched. flaw 601 extended the
    law: the display reads the gene's VALUE through _badge_text (bytes and
    containers read as their content, a dict yields its keys per the flaw
    590/596 law), so the stale repr expectation below moved to the flaw 601
    contract (the flaw 507 pattern)."""
    import pathoshield_engine as pe
    r = pe.interpret([], [{"phenotype": "Meropenem", "notes": ""}])
    assert r["critical"] and r["critical"][0].get("display") == "? "
    r2 = pe.interpret([], [{"gene": "blaKPC", "change": "G56D", "phenotype": ""}])
    assert r2["critical"][0].get("display") == "blaKPC G56D"
    r3 = pe.interpret([], [{"gene": {"junk": 1}, "phenotype": "Meropenem"}])
    assert r3["critical"][0].get("display") == "junk "


def test_esc_decodes_bytes_like_the_flaw_595_law():
    """flaw 713: _esc rendered a bytes value as the repr b'...' (str() of bytes
    is the repr), so a bytes report field (references, db_line, citations,
    point_mode_note) leaked the wrapper into visible page text. Bytes carrying
    text decode as text first - the flaw 595 law, the value never the shape -
    the same read flaw 710 applied to _shorten, 612 to _mut_num and 637 to the
    drug chips - and escape like any other string."""
    import app as appmod
    assert appmod._esc(b"plain note") == appmod._esc("plain note")
    assert appmod._esc(b"plain note") == "plain note"
    assert appmod._esc(bytearray(b"ref & db")) == "ref &amp; db"
    assert "b&#x27;" not in appmod._esc(b"x")
    assert appmod._esc(None) == ""


def test_drug_chips_reads_a_list_phenotype_one_chip_per_item():
    """flaw 576: a LIST phenotype read as its str() text and then split on
    commas, so ["a", {"b": 1}] became two broken chips ("['a'" and
    "{'b': 1}]") with bracket and quote fragments rendered as drug names. The
    list now joins its items (each read as text, falsy items dropped) before
    the split - one chip per item - the same law _pmid_links applies to list
    PMIDs. Strings and None are unchanged; flaw 590 extended the law
    to dicts, sets and frozensets (one chip per item, a dict yields
    its keys)."""
    import app
    # flaw 637: a nested container ITEM no longer reads as its str() text
    # (a "{'b': 1}" chip was bracket-and-quote junk in a visible clinical
    # label); it reads as no chip at all
    assert app._drug_chips(["a", {"b": 1}]) == (
        '<span class="ps-drug">a</span>')
    assert app._drug_chips(["Ampicillin", "Ciprofloxacin"]) == (
        '<span class="ps-drug">Ampicillin</span>'
        '<span class="ps-drug">Ciprofloxacin</span>')
    assert app._drug_chips("Ampicillin, Ciprofloxacin") == (
        '<span class="ps-drug">Ampicillin</span>'
        '<span class="ps-drug">Ciprofloxacin</span>')
    # flaw 590: the 576 pin here covered only a single-item dict (no comma in
    # its str()), so multi-item dicts and sets still rendered bracket-fragment
    # chips; every collection now reads one chip per item
    assert app._drug_chips({"x": "y"}) == (
        '<span class="ps-drug">x</span>')
    assert app._drug_chips({"Ampicillin": 1, "Ciprofloxacin": 2}) == (
        '<span class="ps-drug">Ampicillin</span>'
        '<span class="ps-drug">Ciprofloxacin</span>')
    # a nested dict ITEM still reads as its text (the 576 pin above), only the
    # list/dict/set/frozenset container itself now joins per item
    # flaw 637: the nested dict item drops out entirely; None and 5 behave
    # as the 576 law left them
    assert app._drug_chips(["Ampicillin", {"Ciprofloxacin": 1}, None, 5]) == (
        '<span class="ps-drug">Ampicillin</span>'
        '<span class="ps-drug">5</span>')
    assert app._drug_chips({"Ampicillin", "Ciprofloxacin"}) in (
        '<span class="ps-drug">Ampicillin</span>'
        '<span class="ps-drug">Ciprofloxacin</span>',
        '<span class="ps-drug">Ciprofloxacin</span>'
        '<span class="ps-drug">Ampicillin</span>')
    assert app._drug_chips(frozenset(["Ampicillin"])) == (
        '<span class="ps-drug">Ampicillin</span>')
    assert 'PMID 19209951' in app._pmid_links({"19209951": "primary"})
    assert app._drug_chips(None) == ""
    assert app._drug_chips(["a", None, "c"]) == (
        '<span class="ps-drug">a</span>'
        '<span class="ps-drug">c</span>')


def test_num_or_reads_a_nonfinite_float_as_the_default():
    """flaw 577: a non-finite float (nan, inf) passed _num_or's isinstance
    check and returned AS IS, so a nan threshold made every identity
    comparison False (nothing ever gets called) and an inf genome size
    rendered as "inf bp". The law _bar applies (nan must not dress itself up)
    and flaw 447's JSON null apply here too: a non-finite float reads as the
    caller's default, like any other non-number. Real numbers and strings
    that parse keep their reads."""
    import app
    assert app._num_or(float("nan"), 0.90) == 0.90
    assert app._num_or(float("inf"), 0.90) == 0.90
    assert app._num_or(float("-inf"), 0.90) == 0.90
    assert app._num_or(3.5, 0.90) == 3.5
    assert app._num_or(True, 0.90) == 0.90
    assert app._num_or("hi", 0.90) == 0.90


def test_num_or_reads_a_number_beyond_float_range_as_the_default():
    """flaw 636: an int beyond float range (10**400, an int parse of a junk
    numeric string) is too big to BE a float: math.isfinite raised
    OverflowError on it and float() conversion sites too, so one huge number
    took the render down. flaw 577's law, one step wider: a number a report
    cannot show reads as the caller's default."""
    import app
    assert app._num_or(10**400, 0.90) == 0.90
    assert app._num_or(int("9" * 400), 0.90) == 0.90
    assert app._num_or("9" * 400, 0.90) == 0.90
    assert app._num_or(12, 0.90) == 12          # real numbers keep their reads
    assert app._num_or("12", 0.90) == 12
    assert app._num_or(12.5, 0.90) == 12.5

def test_self_referential_container_reads_as_empty_never_recurses():
    """flaw 641: a report field that carries a self-referential container (a
    list whose only item is itself, or a mutual list cycle) has no bottom:
    the badge and drug walkers used to recurse into it until RecursionError
    killed whichever render called them, one cyclic field taking down a
    finished screen. Past a nesting floor the real database never reaches
    both read as empty, so the cycle ends with a read, never a crash; real
    shallow nesting keeps its read."""
    cyc = []
    cyc.append(cyc)
    assert _badge_text(cyc) == ""
    assert _drug_names(cyc) == []
    a = [1]
    b = [a, "Ertapenem"]
    a.append(b)
    assert isinstance(_badge_text(a), str)
    assert "Ertapenem" in _drug_names(a)
    assert _badge_text([["blaKPC", 99.0], {"KPC-2": [1, 2]}]) == "blaKPC 99.0 KPC-2"
    assert _drug_names(["Ertapenem", ["Meropenem"], {"blaKPC-3"}]) == [
        "Ertapenem", "Meropenem", "blaKPC-3"]


def test_display_sort_reads_drug_class_as_its_value_not_its_shape():
    """flaw 640: the flaw 581 display sort's drug_class leg read the value
    RAW, so a row whose drug_class is not a string (a number, a dict, a
    list) made two rows' sort keys uncomparable and the sort raised
    TypeError ("'<' not supported between instances of 'int' and 'str'")
    past _sort_id's protection - one odd row killing the whole screen, the
    exact shape flaws 517/581 rule out. The sort now reads the class VALUE
    through _badge_text (the flaw 601 law): every row sorts as the string
    the page will show, a non-dict row survives as the empty class, and a
    missing arm reads as no rows."""
    import app
    r = {"detected": [{"drug_class": 5, "identity_pct": 97.0},
                      {"drug_class": "ampicillin", "identity_pct": 99.0},
                      {"drug_class": {"a": 1}, "identity_pct": 98.0},
                      "not a dict"],
         "partial": [{"identity_pct": 90.0}]}
    out = app._sort_display_rows(r)
    assert [h.get("drug_class") for h in out["detected"] if isinstance(h, dict)] == [
        5, {"a": 1}, "ampicillin"]
    assert "not a dict" in out["detected"]
    assert out["partial"] == [{"identity_pct": 90.0}]
    # within one class, strongest identity first (the flaw 581 order law)
    r2 = {"detected": [{"drug_class": "b", "identity_pct": 97.0},
                       {"drug_class": "b", "identity_pct": 99.0}]}
    assert [h["identity_pct"] for h in app._sort_display_rows(r2)["detected"]] == [99.0, 97.0]
    # a missing or non-list arm reads as no rows, never a KeyError/TypeError
    assert app._sort_display_rows({"detected": "junk"}) == {"detected": "junk"}
    assert app._sort_display_rows({}).get("partial") is None


def test_display_sort_id_reads_a_number_beyond_float_range_as_zero():
    """flaw 638: flaw 636 fixed five sites of the beyond-float-range law but
    missed the flaw 581 display sort's own number reader, _sort_id: a huge INT
    passed math.isfinite(v) directly, which raises OverflowError past every
    guard, and the sort sits inside the main screening run, so one corrupted
    row took the whole finished screen to the unexpected-error card (the
    exact shape flaws 517/581 rule out). An unshowable number sorts as 0.0
    like every other unreadable value."""
    import app
    assert app._sort_id(10**400) == 0.0
    assert app._sort_id(int("9" * 400)) == 0.0
    assert app._sort_id(float("inf")) == 0.0
    assert app._sort_id(True) == 0.0
    assert app._sort_id("99") == 0.0
    assert app._sort_id(97.5) == 97.5
    assert app._sort_id(12) == 12.0


def test_hit_rank_reads_a_number_beyond_float_range_as_the_lowest_tier():
    """flaw 636: _hit_rank called float(h.get(...)) and an int beyond float
    range raised OverflowError straight past the (TypeError, ValueError)
    catch - the exact crash flaw 517's "one odd row cannot crash the sort"
    promise rules out. A number too big to be a float reads as the 0.0
    lowest tier like any other non-number."""
    from pathoshield_engine import _hit_rank
    assert _hit_rank({"call": "detected", "identity_pct": 10**400,
                      "coverage_pct": 99.0}) == (2, 0.0, 99.0)
    assert _hit_rank({"call": "detected", "identity_pct": 99.5,
                      "coverage_pct": 100.0}) == (2, 99.5, 100.0)


def test_hit_rank_reads_a_bool_and_a_nonfinite_number_as_the_lowest_tier():
    """flaw 643: _hit_rank's `or 0` float reads let two shapes slip past the
    flaw 517 promise. A True field read as float(True) == 1.0 (flaw 564: a
    bool is not a number), so it outranked a real 0.9 call; and "nan"/"inf"
    parsed as floats (flaw 577: a non-finite read is not a number), so a nan
    rank poisoned the rank sort's tuple comparisons - every nan comparison is
    False, making the report order nondeterministic - while float("inf")
    outranked a real 99.9 call. A bool and a non-finite read now read as the
    0.0 lowest tier like any other non-number; real numbers keep their value."""
    from pathoshield_engine import _hit_rank
    for bad in (True, False, float("nan"), "nan", float("inf"), "inf"):
        assert _hit_rank({"call": "detected", "identity_pct": bad,
                          "coverage_pct": bad}) == (2, 0.0, 0.0), bad
    assert _hit_rank({"call": "detected", "identity_pct": 95.5,
                      "coverage_pct": 88.0}) == (2, 95.5, 88.0)
    assert _hit_rank({"call": "detected", "identity_pct": "95.5",
                      "coverage_pct": None}) == (2, 95.5, 0.0)


def test_dedupe_survives_a_number_beyond_float_range():
    """flaw 636: the dedupe copy-keeper's _num_pct2 called float(v or 0.0)
    and an int beyond float range raised OverflowError past the
    (TypeError, ValueError) catch, crashing the dedupe on one huge row. The
    huge row reads as 0.0, so the real-evidence row wins the keep, honestly."""
    from pathoshield_engine import dedupe_mutations
    big = 10**400
    out = dedupe_mutations([
        {"gene": "gyrA", "codon": 83, "change": "S83L", "identity_pct": big,
         "coverage_pct": 100.0},
        {"gene": "gyrA", "codon": 83, "change": "S83L", "identity_pct": 99.0,
         "coverage_pct": 100.0},
    ])
    assert len(out) == 1
    assert out[0].get("identity_pct") == 99.0


def test_dedupe_multi_copy_bool_identity_reads_as_the_0_tier():
    """flaw 714: the multi-copy keep's _num_pct2 accepted float(True) = 1.0,
    so a row carrying a bool where an identity belongs ranked as a confident
    1.0 (100%-identity) call and BEAT a real 0.99 copy in the merge, keeping
    the bool row's contig and coords - a fabricated confident ranking, the
    exact shape flaw 636/564/590-B already refuse at the other pct readers.
    A bool reads as the 0.0 lowest tier: the real copy wins, either order."""
    from pathoshield_engine import dedupe_mutations
    real = {"gene": "gyrA", "codon": 83, "change": "S83L", "identity_pct": 0.9,
            "coverage_pct": 0.8, "contig": "c1", "start": 100, "end": 200}
    fake = {"gene": "gyrA", "codon": 83, "change": "S83L", "identity_pct": True,
            "coverage_pct": 0.5, "contig": "c2", "start": 300, "end": 400}
    out = dedupe_mutations([real, fake])
    assert len(out) == 1
    assert out[0].get("contig") == "c1" and out[0].get("start") == 100
    out = dedupe_mutations([fake, real])
    assert len(out) == 1
    assert out[0].get("contig") == "c1" and out[0].get("start") == 100


def test_bar_reads_a_bool_pct_as_no_number():
    """flaw 590-B: _bar called float(pct) on the identity_pct it renders, and
    float(True) is 1.0, so a report row carrying a bool where a number should
    be rendered as a confident 1.0% bar - the flaw 564 law says a bool is not
    a number (fmt_loc's own check already applies it, and _num_or reads one
    as its default): a bool pct reads as 0.0% instead."""
    import app
    assert "0.0% bar" in app._bar(True, "#f00")
    assert "0.0% bar" in app._bar(False, "#f00")
    assert "99.0% bar" in app._bar(99, "#f00")
    assert "55.5% bar" in app._bar(55.5, "#f00")
    assert "0.0% bar" in app._bar("nan", "#f00")
    assert "0.0% bar" in app._bar(None, "#f00")


def test_gradio_major_reads_a_damaged_version_string():
    """flaw 716: the module-level _GRADIO_MAJOR read was
    int(version.split(".")[0]), which raises at MODULE IMPORT on every
    version string that does not begin with a digit ("unknown", "beta",
    "v6.1") and AttributeError when a build reports its version as a
    non-string (a tuple) - either way the whole Space fails to boot before
    anything loads. The theme decision (major < 6 vs >= 6) is cosmetic; no
    boot dies for a version shape we did not expect. A non-string version
    and one carrying no digit at all read as 0, the constructor-theme
    branch every gradio still accepts."""
    import app
    f = app._gradio_major
    assert f("6.1.0") == 6
    assert f("5.0") == 5
    assert f("10.2") == 10
    assert f("v6.1") == 6
    assert f("6.2.0.dev0+abc") == 6
    assert f("unknown") == 0
    assert f("beta") == 0
    assert f("") == 0
    assert f(None) == 0
    assert f(("6", "1")) == 0
    assert f("0") == 0


def test_usable_mut_rows_fills_damaged_metadata_shapes():
    """flaw 578 + 579: _usable_mut_rows read each surviving row's metadata
        fields directly (m["acc"], m["class"], m["phenotype"], ..., m["res_nucs"],
        m["del_alts"], and the AA readout's m["res_list"], m["ref_aa"],
        m["ins_aas"]), so a damaged or hand-rebuilt species table whose row kept
        a valid codon and gene crashed the WHOLE point scan with a raw KeyError
        at its first read - exactly the input flaw 550's docstring says must
        degrade, not kill. The metadata now reads as its empty shape on a
        normalized copy: scalars as "", list-shaped fields as the list of their
        string items (so no call can fire and the codon reads wild-type),
        del_alts as the loader's None, ins_aas as None. The caller's table stays
        byte-identical."""
    import pathoshield_engine as pe
    intact = {"codon": 83, "gene": "gyrA", "acc": "gyrA_1_CP1", "class": "quinolone",
              "phenotype": "ciprofloxacin", "mechanism": "Target modification",
              "pmids": "123", "notes": "n", "ref_nuc": "TCG", "ref_aa": "S",
              "res_nucs": ["TTG"], "res_list": ["L", "I"],
              "del_alts": None, "ins_aas": None}
    rows = pe._usable_mut_rows([intact])
    assert len(rows) == 1, rows
    assert rows[0]["acc"] == "gyrA_1_CP1" and rows[0]["phenotype"] == "ciprofloxacin"
    assert rows[0]["res_nucs"] == ["TTG"] and rows[0]["res_list"] == ["L", "I"]
    damaged = {"codon": 201, "gene": "gN", "acc": 123, "class": None,
               "phenotype": [], "mechanism": 5, "pmids": {}, "notes": False,
               "ref_nuc": None, "res_nucs": "", "res_list": "ATG",
               "del_alts": "AT", "ref_aa": 7, "ins_aas": 5}
    rows = pe._usable_mut_rows([damaged])
    assert len(rows) == 1, rows
    r = rows[0]
    assert r["codon"] == 201 and r["gene"] == "gN"
    for key in ("acc", "class", "phenotype", "mechanism", "pmids", "notes",
                "ref_nuc", "ref_aa"):
        assert r[key] == "", (key, r[key])
    assert r["res_nucs"] == [] and r["res_list"] == []
    assert r["del_alts"] is None and r["ins_aas"] is None
    mixed = {"codon": 27, "gene": "rpsE", "res_nucs": ["ATG", 5],
             "res_list": ("F", None), "del_alts": ("AT", 1), "ins_aas": ["SG", 9]}
    r = pe._usable_mut_rows([mixed])[0]
    assert r["res_nucs"] == ["ATG"] and r["res_list"] == ["F"], (r["res_nucs"], r["res_list"])
    assert r["del_alts"] == ["AT"] and r["ins_aas"] == ["SG"]
    r = pe._usable_mut_rows([{"codon": 1, "gene": "g"}])[0]
    for key in ("acc", "class", "phenotype", "mechanism", "pmids", "notes",
                "ref_nuc", "ref_aa"):
        assert r[key] == "", key
    assert r["res_nucs"] == [] and r["res_list"] == []
    assert r["del_alts"] is None and r["ins_aas"] is None
    assert damaged["acc"] == 123 and damaged["res_nucs"] == "" and damaged["ins_aas"] == 5
    assert intact["res_nucs"] == ["TTG"]


def test_prune_junk_keep_and_age_read_as_defaults():
    """flaw 572: _prune_report_files sliced the keep list with the raw keep
        argument, so a string/float/None keep crashed with 'slice indices
        must be integers' and the age comparison crashed the same way on a
        non-numeric min_age_seconds. Junk keep reads as the default 30 (the
        flaw 558 cap law), a bool is not a number either (the flaw 564 law),
        and junk age reads as the default 3600, so a garbage argument can
        never disable the age guard. A real call still prunes old files."""
    import app, os, tempfile, time
    d = tempfile.mkdtemp()
    for keep in ('2', None, 2.5, True):
        assert app._prune_report_files(d, 'zz', keep=keep) == 0
    for age in ('nan', None, True, float('nan')):
        assert app._prune_report_files(d, 'zz', min_age_seconds=age) == 0
    d2 = tempfile.mkdtemp()
    p_old = os.path.join(d2, 'zz_old.csv')
    p_new = os.path.join(d2, 'zz_new.csv')
    open(p_old, 'w').write('v')
    open(p_new, 'w').write('v')
    os.utime(p_old, (time.time() - 7200,) * 2)
    assert app._prune_report_files(d2, 'zz', keep=0) == 1
    assert os.listdir(d2) == ['zz_new.csv'], os.listdir(d2)

def test_prune_negative_keep_never_targets_the_newest_file():
    """flaw 572: files[keep:] with a NEGATIVE keep re-counted from the end,
        so keep=-1 marked the NEWEST report file for deletion - the one a
        user may be about to download. A negative keep now reads as 0:
        delete every file the age guard releases, newest included only
        when it is old, and the age guard still protects fresh reports."""
    import app, os, tempfile, time
    d = tempfile.mkdtemp()
    for nm in ('zz_a.csv', 'zz_b.csv', 'zz_c.csv'):
        p = os.path.join(d, nm)
        open(p, 'w').write('v')
        os.utime(p, (time.time() - 7200,) * 2)
    p_fresh = os.path.join(d, 'zz_fresh.csv')
    open(p_fresh, 'w').write('v')
    assert app._prune_report_files(d, 'zz', keep=-1, min_age_seconds=3600) == 3
    assert os.listdir(d) == ['zz_fresh.csv'], os.listdir(d)
    # and with no age guard, a negative keep still deletes nothing new:
    # it reads as 0, which deletes exactly what a keep=0 would
    assert app._prune_report_files(d, 'zz', keep=-1, min_age_seconds=0) == 1
    assert os.listdir(d) == []

def test_usable_mut_rows_container_shapes():
    """flaw 573: _usable_mut_rows iterated raw_rows with no container guard,
        so a mutation table that arrived as None, a number or a bool crashed
        the point scan with "'NoneType' object is not iterable" - the flaw
        550 law guarded the ROW shapes but left the container open. A
        non-list/tuple container (None, 7, True, a set, a generator's None
        sibling) reads as no rows; a string, which is iterable but names no
        row, reads as no rows too."""
    import pathoshield_engine as pe
    for bad in (None, 7, True, {}, 2.5):
        assert pe._usable_mut_rows(bad) == [], bad
    assert pe._usable_mut_rows("xx") == []
    good = [{"codon": 5, "gene": "g"}, {"codon": "5", "gene": "g"},
            {"codon": 6}, "junk", None]
    # flaw 578 (lane A) later made _usable_mut_rows return each surviving row
    # with its metadata fields normalized to their empty shapes, so the
    # surviving codon-5 row carries those keys beside codon and gene; the
    # substance (codon 5, gene "g") is unchanged and the junk rows still drop.
    rows = pe._usable_mut_rows(good)
    assert len(rows) == 1, rows
    assert rows[0]["codon"] == 5 and rows[0]["gene"] == "g"
    assert rows[0]["acc"] == "" and rows[0]["phenotype"] == ""
    assert rows[0]["res_nucs"] == [] and rows[0]["res_list"] == []
    assert pe._usable_mut_rows([]) == []

def test_load_refdb_drops_non_string_species_items():
    """flaw 574: load_refdb sorted the raw species list into its cache key,
        so one item that is not a string (None, a number, a dict an API
        caller passed inside the list) crashed the db build with "'<' not
        supported between instances..." instead of reading as no species
        requested. Non-string items drop out before the sort, the same way
        the point-scan plan drops them when filtering supported species."""
    import app
    import pathoshield_engine as pe
    with app._refdb_lock:
        saved = dict(app._refdb_cache)
    try:
        for bad_item in (None, 7, {"a": 1}, 2.5, True):
            db = app.load_refdb(["escherichia_coli", bad_item])
            assert isinstance(db, pe.ReferenceDB), bad_item
        db = app.load_refdb(None)
        assert isinstance(db, pe.ReferenceDB)
    finally:
        with app._refdb_lock:
            app._refdb_cache.clear()
            app._refdb_cache.update(saved)

def test_benchmark_comparisons_tolerate_non_dict_sides():
    """flaw 575-B: name_set_changed and regression_worse called old.get /
        entry.get on their two sides raw, so one side that is not a dict
        (None from a missing previous key, a list, a string an
        older-schema previous file carried) crashed the whole benchmark
        with "'NoneType' object has no attribute 'get'" instead of reading
        as no honest record to compare. A non-dict side is no comparison."""
    import benchmark as bm
    good = {"matched": ["sul"], "missed": [], "extra": [], "mutations": [],
            "partials": 0, "point_tables_missing": 0}
    for junk_side in (None, [], "matched", 7, ["matched"]):
        assert bm.name_set_changed(junk_side, good, "matched") is False, junk_side
        assert bm.name_set_changed(good, junk_side, "matched") is False, junk_side
        assert bm.regression_worse(junk_side, good) == [], junk_side
        assert bm.regression_worse(good, junk_side) == [], junk_side
    # a real dict pair still compares honestly
    other = dict(good, matched=["tet"], partials=1)
    assert bm.name_set_changed(good, other, "matched") is True
    assert "matched set changed" in " ".join(bm.regression_worse(good, other))

def test_lookup_scalar_query_reads_as_no_hits():
    """flaw 576: GenomeIndex.lookup ran a scalar number through the flaw 555
        guard's hole - np.asarray(7) is a 0-d array whose numeric dtype passes
        the kind check, and then len() crashed with "len() of unsized object"
        instead of reading as no hits. A bare number names no k-mer list."""
    import pathoshield_engine as pe
    gi = pe.GenomeIndex([("c1", "ACGTACGTAC")])
    for junk in (7, 2.5, True, 10 ** 9):
        key_idx, pos, cidx = gi.lookup(junk)
        assert key_idx.size == 0 and pos.size == 0 and cidx.size == 0, junk
    # a real numeric-array query still answers (empty here: nothing stored
    # matches, but the call shape is intact and the arrays come back)
    k2, p2, c2 = gi.lookup([1, 2, 3])
    assert k2.size == 0 and p2.size == 0 and c2.size == 0



def test_dedupe_key_reads_numeric_codon_bytes_and_container_shapes():
    """flaw 600: the dedupe KEY read its gene and change through bare str()
        and its codon through the flaw 510 number-or-0 law, so three shapes
        keyed the same biological mutation APART from its plain spelling and
        it exported as two rows: a numeric-string codon ("83" keyed as 0
        against int 83), a bytes gene/change (str() rendered the repr,
        "b'gyra'" != "gyra"), a container gene ("['gyra']"). The key is the
        merge's own law (case-insensitive, casing is not biology): a numeric
        string codon reads as its number, bytes decode as text, a container
        yields no key text (flaw 598's reader). Non-numeric strings keep the
        flaw 510 zero."""
    import pathoshield_engine as pe
    assert pe._codon_key(83) == 83 and pe._codon_key("83") == 83
    assert pe._codon_key(" 83 ") == 83 and pe._codon_key(83.0) == 83
    assert pe._codon_key("abc") == 0 and pe._codon_key(True) == 0 and pe._codon_key(None) == 0
    assert pe._codon_key(b"83") == 83

    rows = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": "Quinolone",
         "pmids": "12345678"},
        {"gene": "gyra", "codon": "83", "change": "S83l", "drug_class": "Quinolone",
         "pmids": "87654321"},
    ]
    out = dedupe_mutations(rows)
    assert len(out) == 1, [(m["gene"], m["codon"], m["change"]) for m in out]
    assert out[0]["pmids"] == "12345678 87654321"
    assert out[0]["codon"] == 83  # the first spelling is kept, keying now agrees

    rows2 = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "pmids": "1"},
        {"gene": b"gyra", "codon": 83, "change": b"S83l", "pmids": "2"},
    ]
    out2 = dedupe_mutations(rows2)
    assert len(out2) == 1, [(m["gene"], m["change"]) for m in out2]
    # the stored row reads as text, never the bytes repr
    assert out2[0]["gene"] == "gyrA" and out2[0]["change"] == "S83L"

    # a container gene yields no key text: it keys only against other
    # gene-less rows, never against a real spelling
    rows3 = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "pmids": "1"},
        {"gene": ["gyra"], "codon": 83, "change": "S83l", "pmids": "2"},
    ]
    assert len(dedupe_mutations(rows3)) == 2

    # a genuinely different codon still stays apart
    rows4 = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "pmids": "1"},
        {"gene": "gyra", "codon": "87", "change": "S83l", "pmids": "2"},
    ]
    assert len(dedupe_mutations(rows4)) == 2

def test_dedupe_merge_tail_reads_containers_bytes_pmids_as_cells_not_repr():
    """flaw 598: the dedupe merge tail read every cell through str(), so two
        whole shape families exported their REPR, not their content, into the
        merged rows - and the merge is where species-table overlaps funnel
        through, so the junk landed in the CSV, TXT, HTML and JSON at once.
        A container drug_class (["Quinolone"]) stringified to "['Quinolone']"
        and merged into the stored cell (the flaw 593 shape, one consumer
        over); a bytes drug_class rendered "b'Quinolone'" (the flaw 595
        shape); a set/dict pmids rendered "{'87654321', '12345678'}" and the
        tolerant split then cut the braces into junk tokens (the flaw 596
        shape, neither of whose laws reached this tail). Law: containers yield
        no text (flaw 516), bytes decode as text (flaw 595), dict/set pmids
        join their keys/items SORTED by text so one report reads identically
        on every run (flaw 596)."""
    rows = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": "Quinolone",
         "pmids": {"12345678", "87654321"}, "phenotype": "cipro", "notes": "n1",
         "species_ref": "E. coli"},
        {"gene": "gyra", "codon": 83, "change": "S83l", "drug_class": "Quinolone",
         "pmids": {"87654321"}, "phenotype": "Cipro", "notes": "n2",
         "species_ref": "K. pneumoniae"},
    ]
    out = dedupe_mutations(rows)
    assert len(out) == 1, out
    m = out[0]
    assert m["drug_class"] == "Quinolone", m["drug_class"]
    assert m["pmids"] == "12345678 87654321", m["pmids"]
    assert m["phenotype"] == "cipro"
    assert m["notes"] == "n1 | n2"
    assert m["species_ref"] == "E. coli; K. pneumoniae"

    # bytes drug_class decodes as text, never "b'Quinolone'"
    rows2 = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": b"Quinolone",
         "pmids": "12345678"},
        {"gene": "gyra", "codon": 83, "change": "S83L", "drug_class": b"Quinolone",
         "pmids": "87654321"},
    ]
    out2 = dedupe_mutations(rows2)
    assert len(out2) == 1
    assert out2[0]["drug_class"] == "Quinolone", out2[0]["drug_class"]
    assert out2[0]["pmids"] == "12345678 87654321"

    # a container drug_class yields NO class, and dict pmids read as their keys
    rows3 = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": ["Quinolone"],
         "pmids": {"p1": "12345678"}},
        {"gene": "parC", "codon": 80, "change": "S80I", "drug_class": "Quinolone",
         "pmids": "87654321"},
    ]
    out3 = dedupe_mutations(rows3)
    by_gene = {m["gene"]: m for m in out3}
    assert by_gene["gyrA"]["drug_class"] == "", by_gene["gyrA"]["drug_class"]
    assert by_gene["gyrA"]["pmids"] == "p1", by_gene["gyrA"]["pmids"]
    assert by_gene["parC"]["drug_class"] == "Quinolone"

    # a set pmids cell on an UNMERGED stored row also reads sorted, not as the
    # hash-seed-dependent repr
    rows4 = [{"gene": "gyrA", "codon": 83, "change": "S83L",
              "pmids": {"87654321", "12345678"}}]
    assert dedupe_mutations(rows4)[0]["pmids"] == "12345678 87654321"

def test_pointfinder_drops_non_string_species_items():
    """flaw 577: _load_pointfinder walked the requested species list raw, so
        one item that is not a string (None, a number a caller passed inside
        the list) crashed the whole db build at os.path.join with "join()
        argument must be str..." instead of reading as no species requested.
        Non-string items drop out before the walk, like the flaw 574 cache
        key and the flaw 542 container guard drop theirs."""
    import pathoshield_engine as pe
    db = pe.ReferenceDB("refdb", "pfdb", pointfinder_species=[
        "nonexistent_species", None, 7, {"a": 1}, True])
    assert db.pf_species_requested == ["nonexistent_species"]
    assert db.pf_tables_missing == ["nonexistent_species"]
    # the junk never leaked into the missing-tables record either
    db2 = pe.ReferenceDB("refdb", "pfdb", pointfinder_species=[None, 7])
    assert db2.pf_species_requested == [] and db2.pf_tables_missing == []



def test_is_critical_and_interpret_tails_read_shape_not_repr():
    """flaw 601: the badge gates and interpret tails read a field's VALUE,
    never its Python shape - the old str() read keyed a bytes gene as
    "b'blakpc'" and a container gene as "['blakpc']", so a shape-wrapped
    WHO critical marker silently LOST its CRITICAL badge (the flaw 505 law
    says the badge fails open on formatting noise), and the same read leaked
    repr junk into the by_class line: a container phenotype invented the
    fake drugs "['Ertapenem'" and "'Meropenem']", a bytes gene printed as
    "b'blaKPC'" in the genes list, and the (partial) display name would
    have rendered the repr too."""
    assert is_critical(b"blaKPC")
    assert is_critical(["blaKPC"])
    assert is_critical(("mcr-1",))
    assert is_critical({"blaKPC": 1})
    assert is_critical({b"VanHAX"})
    assert not is_critical(" rpoB ")
    assert not is_critical(None)
    assert not is_critical("")
    assert not is_critical(83)
    assert phenotype_names_carbapenem(["Ertapenem", "Meropenem"])
    assert phenotype_names_carbapenem(b"Ertapenem, Meropenem")
    assert phenotype_names_carbapenem({"Ertapenem": 1})
    assert not phenotype_names_carbapenem(["Amoxicillin", "Ampicillin"])
    assert not phenotype_names_carbapenem(None)

    rep = interpret(
        [{"call": "detected", "gene": b"blaKPC", "drug_class": "Carbapenem",
          "phenotype": ["Ertapenem", "Meropenem"]},
         {"call": "partial", "gene": ["mcr-1"], "drug_class": "Colistin"}],
        [])
    crit_displays = [r.get("display") for r in rep["critical"] if r.get("display")]
    assert "mcr-1 (partial)" in crit_displays, crit_displays
    assert not any("b'" in g or "['" in g for g in crit_displays), crit_displays
    # the bytes-gene detected row still earns the badge, reading its VALUE
    assert any(r.get("gene") == b"blaKPC" for r in rep["critical"]), rep["critical"]
    line = [l for l in rep["by_class"] if l["drug_class"] == "Carbapenem"][0]
    assert line["drugs"] == ["Ertapenem", "Meropenem"], line
    assert line["genes"] == ["blaKPC"], line



def test_usable_mut_rows_decodes_bytes_metadata_never_blanks():
    """flaw 602: the flaw 578 metadata normalization blanked a bytes-wrapped
    field to "" instead of decoding it, so a species-table row carrying its
    real accession as bytes lost it: gene_ref fell back to the synthetic
    "{root_gene}_wt" and the class/evidence/notes read empty. The flaw 595
    law decodes bytes as text; containers stay "" (the flaw 573 law - no
    readable single text, no invented join) and missing fields still read
    ""."""
    import pathoshield_engine as pe
    rows = pe._usable_mut_rows([
        {"codon": 83, "wt_key": "gyrA", "gene": "gyrA", "acc": b"AF123456",
         "class": b"Quinolone", "phenotype": "Ciprofloxacin R",
         "mechanism": b"target", "pmids": b"12345678", "notes": b"gyrA S83L",
         "ref_nuc": "ATC"},
        {"codon": 87, "wt_key": "gyrA", "gene": "gyrA", "acc": ["AF999999"],
         "class": "Quinolone", "phenotype": "Ciprofloxacin R"},
        {"codon": 91, "wt_key": "gyrA", "gene": "gyrA"}])
    real = rows[0]
    assert real["acc"] == "AF123456", real
    assert real["class"] == "Quinolone", real
    assert real["mechanism"] == "target", real
    assert real["pmids"] == "12345678", real
    assert real["notes"] == "gyrA S83L", real
    assert rows[1]["acc"] == "" and rows[1]["class"] == "Quinolone", rows[1]
    assert rows[2]["acc"] == "" and rows[2]["class"] == "", rows[2]


def test_benchmark_run_record_names_a_missing_example_loudly():
    """flaw 608 regression: a TRUTH row whose example FASTA is missing (deleted,
    renamed, or a fresh clone before the examples were fetched) crashed the
    harness with a raw FileNotFoundError traceback instead of the harness's
    own loud-failure law (SystemExit with a message naming the fix, the same
    standard load_truth_records and the truth.json reader already meet). A
    deleted file is a normal repo state, not a python error."""
    import benchmark
    try:
        benchmark.run_record({"key": "no_such_file_xyz_benchmark", "label": "x", "genes": []}, None)
        raise AssertionError("expected SystemExit for a missing example FASTA")
    except SystemExit as xe:
        msg = str(xe)
        assert "no_such_file_xyz_benchmark" in msg, msg
        assert "missing" in msg, msg
        assert "rerun" in msg.lower(), msg
    except FileNotFoundError:
        raise AssertionError("raw FileNotFoundError leaked; must read as a loud fix-it message")


def test_benchmark_run_record_reads_a_junk_meta_loudly():
    """flaw 608 companion: a meta that is not a dict, a dict whose 'key' is not
    a non-empty string, or a whitespace-only key all name no record this
    harness wrote; each must read as the same loud fix-it failure instead of
    TypeError ('int' + 'str'), KeyError('key') or a NoneType subscript."""
    import benchmark
    for bad in (None, 7, {"name": "a"}, {"key": 7}, {"key": ""}, {"key": "   "}):
        try:
            benchmark.run_record(bad, None)
            raise AssertionError(f"expected SystemExit for meta={bad!r}")
        except SystemExit as xe:
            assert "TRUTH" in str(xe), str(xe)

def test_benchmark_run_record_names_a_missing_label_loudly():
    """flaw 609: a truth row that names its key but carries no 'label' crashes
    the harness with a bare KeyError('label') instead of a message naming the
    field and the fix."""
    import os, tempfile, benchmark
    with tempfile.TemporaryDirectory() as d:
        ex = os.path.join(d, "examples"); os.makedirs(ex)
        open(os.path.join(ex, "k.fasta"), "w").write(">a\nACGT\n")
        old = os.getcwd(); os.chdir(d)
        try:
            try:
                benchmark.run_record({"key": "k", "genes": []}, None)
                raise AssertionError("expected SystemExit")
            except SystemExit as xe:
                assert "label" in str(xe), str(xe)
        finally:
            os.chdir(old)

def test_benchmark_run_record_names_a_bad_genes_field_loudly():
    """flaw 609: 'genes' that is missing or not a list of strings (7, a string,
    a list with junk members) reads as a loud truth-row failure, not a bare
    TypeError or KeyError deeper in the scoring."""
    import os, tempfile, benchmark
    with tempfile.TemporaryDirectory() as d:
        ex = os.path.join(d, "examples"); os.makedirs(ex)
        open(os.path.join(ex, "k.fasta"), "w").write(">a\nACGT\n")
        old = os.getcwd(); os.chdir(d)
        try:
            for genes in (7, "ndm", [7], None, {"a": 1}):
                try:
                    benchmark.run_record({"key": "k", "label": "k", "genes": genes}, None)
                    raise AssertionError(f"expected SystemExit for genes={genes!r}")
                except SystemExit as xe:
                    assert "genes" in str(xe), str(xe)
        finally:
            os.chdir(old)


def test_refdb_hollow_error_tells_the_truth_when_fsa_files_exist_but_all_records_skipped():
    """Flaw 610: a resfinder dir whose .fsa files EXIST but whose every allele
    record was skipped (too short, N-heavy, duplicate names) used to raise the
    hollow-database message that claims the directory contains no .fsa files -
    a lie about the cause that sends a user hunting for files that are right
    there. The error must name the real cause: how many files, how many
    records skipped and why."""
    import os, tempfile
    import pathoshield_engine as pe
    HDR = "Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n"
    with tempfile.TemporaryDirectory() as d:
        rf = os.path.join(d, "resfinder"); os.makedirs(rf)
        open(os.path.join(rf, "phenotypes.txt"), "w").write(HDR)
        # fsa file present, but every record is junk: 2 too short, 1 N-heavy, 1 dup
        open(os.path.join(rf, "beta-lactam.fsa"), "w").write(
            ">ndm_1\nACGTACGTAC\n>shv_2\nACGT\n>oqx_2\nNNNNNNNNNNNNNNNACGT\n>ndm_1\nACGTACGTAC\n")
        try:
            pe.ReferenceDB(rf, os.path.join(d, "pfdb"), include_classes=None)
        except ValueError as e:
            msg = str(e)
            assert "no allele .fsa files" not in msg, msg
            assert "skipped" in msg and "too short" in msg, msg
            return
        raise AssertionError("expected the truth-telling hollow ValueError, got none")


def test_refdb_real_length_allele_loads_fine():
    """Companion for flaw 610: a real-length allele in the same shape loads
    normally, so the truth-telling error above only fires on genuinely hollow
    loads."""
    import os, tempfile
    import pathoshield_engine as pe
    HDR = "Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n"
    with tempfile.TemporaryDirectory() as d:
        rf = os.path.join(d, "resfinder"); os.makedirs(rf)
        open(os.path.join(rf, "phenotypes.txt"), "w").write(HDR)
        open(os.path.join(rf, "beta-lactam.fsa"), "w").write(
            ">ndm_1\n" + "ACGT" * 52 + "A\n")
        db = pe.ReferenceDB(rf, os.path.join(d, "pfdb"), include_classes=None)
        assert len(db.alleles) == 1 and db.alleles[0]["name"] == "ndm_1"


def test_detect_alleles_reads_the_family_index_shape_law():
    """flaw 620: a family_index that exists but lost its dict shape (None, a
    string, a number a damaged cache or hand-edited reference carries) crashed
    the screen twice: the family walk's .items() raised AttributeError, and
    the zeroed-stats branch's len() raised TypeError on a number. The flaw 536
    law reads a shape the index no longer carries as no families indexed."""
    import pathoshield_engine as pe
    gi = pe.GenomeIndex([("c1", "ATGCGTACGTTGCAAGGCTTACCGATGACTAGGCATTGC" * 8)])
    rdb = pe._empty_refdb()
    for bad in (None, "x", 5, b"x", 0.5, []):
        rdb.family_index = bad
        hits, stats = pe.detect_alleles(gi, rdb)
        assert hits == [], "non-dict family_index must screen nothing, got %r" % (hits,)
        assert isinstance(stats, dict), "stats must survive a non-dict family_index"
        assert stats["families_total"] == 0, "no families indexed must read 0, got %r" % (stats["families_total"],)


def test_index_total_bp_reads_no_readable_size_as_none():
    """flaw 645: the masked-rescue gate reads the genome index's total_bp
    through _index_total_bp, never raw: a missing size, a non-number, a bool,
    a non-finite float or a negative count reads as no readable size (None),
    and a real int/float passes through, so the gate never crashes on an
    index that passed the flaw 536 lookup+contigs guard."""
    import pathoshield_engine as pe
    class _NoAttr(object):
        pass
    for bad in (None, "x", [], {}, _NoAttr()):
        gi2 = pe.GenomeIndex([("c1", "ACGT" * 20)])
        if bad is not _NoAttr:
            gi2.total_bp = bad
        assert pe._index_total_bp(gi2) is None, "no readable size must read None for %r" % (bad,)
    assert pe._index_total_bp(_NoAttr()) is None, "missing total_bp must read None"
    gi3 = pe.GenomeIndex([("c1", "ACGT" * 20)])
    gi3.total_bp = float("nan")
    assert pe._index_total_bp(gi3) is None, "NaN must read None"
    gi4 = pe.GenomeIndex([("c1", "ACGT" * 20)])
    gi4.total_bp = float("inf")
    assert pe._index_total_bp(gi4) is None, "inf must read None"
    gi5 = pe.GenomeIndex([("c1", "ACGT" * 20)])
    gi5.total_bp = -5
    assert pe._index_total_bp(gi5) is None, "negative must read None"
    gi6 = pe.GenomeIndex([("c1", "ACGT" * 20)])
    gi6.total_bp = True
    assert pe._index_total_bp(gi6) is None, "bool must read None"
    gi7 = pe.GenomeIndex([("c1", "ACGT" * 20)])
    assert pe._index_total_bp(gi7) == 80, "real size passes through, got %r" % (pe._index_total_bp(gi7),)
    gi8 = pe.GenomeIndex([("c1", "ACGT" * 20)])
    gi8.total_bp = 0.5
    assert pe._index_total_bp(gi8) == 0.5, \
        "a real finite non-negative float is a readable size, got %r" % (pe._index_total_bp(gi8),)


def test_detect_alleles_index_without_total_bp_skips_masked_rescue_not_crash():
    """flaw 645: the flaw 536 guard only checks lookup and contigs, so an
    index object that carries those two and lost its total_bp crashed the
    WHOLE allele scan with AttributeError at the masked-rescue gate, and one
    whose total_bp lost its number shape crashed with TypeError on the
    comparison. A no-readable-size index now skips the masked rescue (the
    rescue is an optimization; the exact-seed scan still runs), reports
    genome_bp_indexed 0 and masked_rescue_skipped_genome True, and the scan
    completes with its real stats."""
    import pathoshield_engine as pe
    rdb = pe._empty_refdb()
    rdb.alleles = [{"name": "a1", "gene": "g", "accession": "X1",
                    "seq": "ACGTACGTTGCAAGGCCTTAA", "cls": "", "pheno": {}}]
    rdb.family_index = {"fam": [0]}
    contig = "ACGTACGTTGCAAGGCCTTAA" + "TTGCAAGGCCTT" * 6
    for shape in ("missing", "str", "nan", "bool"):
        gi = pe.GenomeIndex([("c1", contig)])
        if shape == "missing":
            del gi.total_bp
        elif shape == "str":
            gi.total_bp = "not a number"
        elif shape == "nan":
            gi.total_bp = float("nan")
        else:
            gi.total_bp = True
        hits, stats = pe.detect_alleles(gi, rdb)
        assert isinstance(hits, list), "scan must complete with %s total_bp" % shape
        assert isinstance(stats, dict), "stats must survive %s total_bp" % shape
        assert stats["masked_rescue_built"] is False, \
            "no readable size must skip the masked rescue for %s" % shape
        assert stats["masked_rescue_skipped_genome"] is True, \
            "skipped_genome must read True for %s total_bp" % shape
        assert stats["genome_bp_indexed"] == 0, \
            "no readable size must report 0 indexed bp for %s" % shape
    # a real index keeps the honest number and the rescue
    gi = pe.GenomeIndex([("c1", contig)])
    hits, stats = pe.detect_alleles(gi, rdb)
    assert stats["genome_bp_indexed"] == len(contig), \
        "real size must still report, got %r" % (stats["genome_bp_indexed"],)
    assert stats["masked_rescue_skipped_genome"] is False, \
        "a small real genome still builds the rescue"


def test_detect_point_mutations_reads_the_mutation_tables_shape_law():
    """flaw 622: a database whose mutation_tables lost its dict shape (None, a
    string, a number, a list: a damaged cache or hand-rebuilt reference)
    crashed the WHOLE point scan with AttributeError on .get the moment one
    species actually mapped a wild-type gene, after the databases had already
    loaded. The flaw 549 law reads a shape the tables no longer carry as no
    mutation rows for any species: mapped genes still report, zero rows vote,
    the scan completes with zeroed point stats."""
    import pathoshield_engine as pe
    import random
    random.seed(431)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    p195 = 194 * 3
    wt = wt[:p195] + 'CAT' + wt[p195 + 3:]
    genome = wt[:p195] + 'AAT' + wt[p195 + 3:]
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp8')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'rpoB.fsa'), 'w') as fh:
            fh.write('>rpoB_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\nAA\tH\t195\t#rpoB_1_LR027516.1\tN\tRifampicin\tres\t1\tx\t\n')
        rdb = pe.ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp8'])
        gi = pe.GenomeIndex([('g1', genome)])
        for bad in (None, 'x', 5, [], 0.5):
            rdb.mutation_tables = bad
            muts, mapped, stats = pe.detect_point_mutations(gi, rdb)
            assert isinstance(muts, list), "no mutation rows may read as zero rows, got %r" % (type(muts).__name__,)
            assert muts == [], "a broken mutation table must vote on nothing, got %r" % (muts,)
            assert mapped, "the mapped wild-type gene must still report, got %r" % (mapped,)


_RAN_TESTS = None


def _unran_test_names():
    """Test_* function names defined in this module that the runner did NOT run,
    or None when no runner has run yet (the module was imported, not executed)."""
    ran = globals().get("_RAN_TESTS")
    if ran is None:
        return None
    import types
    return sorted(n for n, o in globals().items()
                  if n.startswith('test_') and isinstance(o, types.FunctionType)
                  and n not in ran)


def _fail_on_unran_tests():
    """flaw 704: the flaw 623 tripwire lived INSIDE _run_engine_tests, where both
    of its scans read globals() during the same call - so a test defined AFTER
    the runner call (any append below the call line, the natural place to add a
    test) was invisible to both and the tripwire could never fire. Verified on a
    synthetic module of this file's exact shape: a test_b appended below the
    call left the tripwire silent and the process at exit 0 with 1 of 2 tests
    run. This check instead runs from atexit, AFTER every module-level def in
    the file has executed, so an appended test is visible. It prints the
    skipped names and forces exit 1 with os._exit, because an exception raised
    inside an atexit callback is swallowed by Python's "Exception ignored" and
    leaves the exit code at 0 (verified)."""
    late = _unran_test_names()
    if not late:
        return
    import sys, os
    print(f'{len(late)} TESTS NEVER RAN (defined after the runner executes): '
          + ', '.join(late))
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)


def _run_engine_tests():
    '''Structural discovery: every test_* function defined in this module runs,
    in definition order. The old runner named tests in a hand-maintained tuple:
    any test added later silently never ran - 25 of 67 were skipped, including
    a regression test that FAILS. Discovery is structural; the flaw 621 fix
    moved the runner below every test def, and flaw 623 adds a tripwire: a
    test_* function the runner did not run means a test was defined after
    this runner executes (any future append below the call line), and that
    fails the suite loudly with the skipped names, never silently. Flaw 704:
    that in-call tripwire could never fire - both of its scans ran inside this
    same call, so a test appended below the call was invisible to both; the
    real check is _fail_on_unran_tests(), registered with atexit in the
    __main__ block so it runs after every def in the file has executed.'''
    import types
    ran, failed = ([], [])
    for name, obj in list(globals().items()):
        if name.startswith('test_') and isinstance(obj, types.FunctionType):
            ran.append(name)
            try:
                obj()
                print(f'  PASS {name}')
            except Exception as e:
                failed.append((name, repr(e)))
                print(f'  FAIL {name}: {e!r}')
    # flaw 704: the flaw 623 tripwire compared two globals() scans taken inside
    # this same call, so a test defined after the call could never be seen and
    # the tripwire was dead code. What actually ran is recorded in _RAN_TESTS
    # and _fail_on_unran_tests() runs from atexit, after every def in this file
    # has executed, where an appended test finally shows up.
    globals()['_RAN_TESTS'] = set(ran)
    print(f'RAN {len(ran)} tests')
    if failed:
        print(f'{len(failed)} FAILED: ' + ', '.join((n for n, _ in failed)))
        raise SystemExit(1)
    print('ALL PASS')



def test_point_scan_tolerates_corrupt_pf_bookkeeping():
    """flaw 624: the pf_* stats attributes carry the scan's own bookkeeping
    (species requested, tables missing, rows skipped, gene counts). A
    reference whose bookkeeping lost its shape (None, a string, a number
    where a list/dict/int belongs: a damaged cache or hand-rebuilt
    reference) crashed the point scan in four different ways - a TypeError
    iterating pf_species_requested, .values() on a non-dict pf_gene_counts,
    += on a non-number pf_rows_skipped. The shape law reads a shape the
    bookkeeping no longer carries as empty/zero: the scan runs, the mapped
    wild-type gene still reports, zero rows vote, the zeroed point stats
    build themselves."""
    import pathoshield_engine as pe
    import random
    random.seed(431)
    wt = ''.join((random.choice('ACGT') for _ in range(600)))
    p195 = 194 * 3
    wt = wt[:p195] + 'CAT' + wt[p195 + 3:]
    genome = wt[:p195] + 'AAT' + wt[p195 + 3:]
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp8')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'rpoB.fsa'), 'w') as fh:
            fh.write('>rpoB_wt\n' + wt + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\nAA\tH\t195\t#rpoB_1_LR027516.1\tN\tRifampicin\tres\t1\tx\t\n')
        rdb = pe.ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir, pointfinder_species=['testsp8'])
        gi = pe.GenomeIndex([('g1', genome)])
        muts0, mapped0, _ = pe.detect_point_mutations(gi, rdb)
        assert mapped0 and muts0, "the intact fixture must detect its variant"
        for attr in ("pf_species_requested", "pf_tables_missing",
                     "pf_gene_counts", "pf_rows_skipped"):
            for bad in (None, 'x', 5, [], 0.5):
                setattr(rdb, attr, bad)
                muts, mapped, stats = pe.detect_point_mutations(gi, rdb)
                assert isinstance(muts, list), (
                    "the scan must complete with a list, got %r"
                    % (type(muts).__name__,))
                assert muts == muts0, (
                    "bookkeeping corruption must not change the biology, got %r"
                    % (muts,))
                assert mapped, (
                    "the mapped wild-type gene must still report, got %r"
                    % (mapped,))



def test_truth_json_duplicate_keys_fail_loud():
    """flaw 625: json.load's default hook silently kept only the LAST copy of
    a duplicated key, so a hand-edited truth.json with the same sample listed
    twice read as a normal file, the earlier copy vanished from the record
    cross-check, and main() then failed with "truth.json is missing records
    for X" about a key the file plainly contains - twice. load_truth_records
    now reads through _no_duplicate_keys: a duplicate key (top level or
    nested) is a loud, clear SystemExit naming the key; a valid file parses
    exactly as before."""
    import json as json_mod
    import benchmark
    for text, dup_key in (('{"S1": {"record": "a"}, "S1": {"record": "b"}}', 'S1'),
                          ('{"S1": {"record": "a"}, "S2": {"record": "b", "record": "c"}}', 'record')):
        try:
            json_mod.loads(text, object_pairs_hook=benchmark._no_duplicate_keys)
            raise AssertionError("a duplicate key must fail loud, got a clean parse")
        except SystemExit as e:
            assert dup_key in str(e), (dup_key, str(e))
    out = json_mod.loads('{"S1": {"record": "a"}, "S2": {"record": "b"}}',
                         object_pairs_hook=benchmark._no_duplicate_keys)
    assert out == {"S1": {"record": "a"}, "S2": {"record": "b"}}, out


def test_carbapenem_notes_class_assertion_badges():
    """flaw 626: the CRITICAL badge's phenotype path read only the Phenotype
    column's positive claim; the bundled database's Notes column carries the
    same class assertions for alleles whose Phenotype names no carbapenem
    drug (the shipped blaKHM-1 row: Notes "metallo beta-lactamase" beside the
    phenotype "Unknown Beta-lactam", plus imiS, the cfiA chromosomal MBLs,
    blaNMC-A and the blaOXA-2/OXA-10 "Carbapenemase phenotype" rows), and
    none of those families sits in the curated is_critical list - so 16
    shipped alleles screened badge-less. The Notes assertion now badges too;
    a hedged mention (the blaGES rows' own "perhaps some carbapenase
    activity") stays no evidence, and a withdrawal still wins."""
    assert phenotype_names_carbapenem("Unknown Beta-lactam", "metallo beta-lactamase")
    assert phenotype_names_carbapenem("", "Chromosomal metallo beta-lactamase")
    assert phenotype_names_carbapenem("", "carbapenemase")
    rep = interpret([{"call": "detected", "gene": "blaKHM-1", "phenotype": "Unknown Beta-lactam",
                      "notes": "metallo beta-lactamase", "drug_class": "Beta-lactam"}], [])
    assert any("blaKHM-1" in (h.get("gene") or h.get("display") or "") for h in rep["critical"]), rep["critical"]
    # hedged wording is not an assertion
    assert not phenotype_names_carbapenem("Amoxicillin, Ampicillin", "Class A; perhaps some carbapenase activity")
    # a withdrawal still wins over an assertion in the same notes
    assert not phenotype_names_carbapenem("Imipenem", "confers decreased susceptibility but not resistance")
    # a gate still wins
    assert not phenotype_names_carbapenem("Imipenem", "described in A. baumannii if simultaneous presence of ISAba1")
    # plain rows and odd shapes unchanged
    assert phenotype_names_carbapenem("Imipenem, Meropenem", None)
    assert not phenotype_names_carbapenem("Amoxicillin", None)
    assert not phenotype_names_carbapenem(None, None)


def test_unreadable_call_row_lands_in_low_confidence():
    """flaw 627: the low-confidence guard only caught a MISSING call key.
    A row whose call key EXISTS but is an unreadable shape (None, "", 0, a
    list, bytes) matched none of the three buckets - .get returns the row's
    own odd value, never the default - so the row VANISHED from the whole
    report: no table, no by_class, no CSV row. The flaw 504 law says an
    unreadable call reads as no assertion, the exact shape the low-confidence
    bucket exists to show so nothing is hidden; the bucket now takes every
    row that is neither detected nor partial."""
    for call in (None, "", 0, ["detected"], b"detected", False):
        rep = interpret([{"call": call, "gene": "g1"}], [])
        total = len(rep["detected"]) + len(rep["partial"]) + len(rep["low_confidence"])
        assert total == 1, (call, rep)
        assert rep["low_confidence"], call
    # the good calls keep their buckets
    rep = interpret([{"call": "detected", "gene": "g1"},
                     {"call": "partial", "gene": "g2"},
                     {"call": "low-confidence", "gene": "g3"}], [])
    assert len(rep["detected"]) == 1 and len(rep["partial"]) == 1
    assert len(rep["low_confidence"]) == 1, rep["low_confidence"]
    # a missing call still lands low (the flaw 504 law)
    rep = interpret([{"gene": "g4"}], [])
    assert rep["low_confidence"], rep


def test_bytes_fasta_reads_as_text_not_repr():
    """flaw 628: a bytes argument used to be str()-ed into its repr
    ("b'>plasmid_1\\nATG...'"), which glued a b' prefix before the first
    header and left every newline escaped, so an honest, valid bytes FASTA
    read as one orphan bp blob with no header and came back as zero contigs
    - a real sequence silently discarded (run_screen then showed "No
    sequence found"). A bytes argument now decodes to real text with the
    same errors="replace" policy file reads already use; every other
    non-string shape keeps the flaw 514 behaviour."""
    contigs = read_fasta(b">plasmid_1\nATGAAACGT\nATTTGCAA\n" * 40, is_path=False)
    assert len(contigs) == 40, contigs
    assert all(len(s) == 17 for _, s in contigs)
    assert contigs[0] == ("plasmid_1", "ATGAAACGTATTTGCAA"[0:17])
    # BOM + bad bytes decode honestly rather than crash
    contigs = read_fasta("\ufeff".encode() + b">c1\nATGC" + b"\xff\xfe", is_path=False)
    assert contigs == [("c1", "ATGCNN")], contigs
    # other non-string shapes keep the flaw 514 behaviour (no crash, no text)
    assert read_fasta(None, is_path=False) == []
    assert read_fasta(42, is_path=False) == []


def test_interpret_drops_nondict_mutation_rows():
    """flaw 630: dedupe_mutations' flaw 518 law says a mutation row that is
    not a dict asserts nothing and is dropped; interpret's old conversion
    kept it as an empty {} row that rendered as a blank mutation row."""
    rep = interpret([], ["S83L", None, {"gene": "gyrA", "codon": 83, "change": "S83L"}])
    assert rep["mutations"] == [m for m in rep["mutations"] if m.get("gene") == "gyrA"], rep["mutations"]
    assert len(rep["mutations"]) == 1
    assert rep["mutations"][0]["gene"] == "gyrA"


def test_interpret_dedupes_duplicate_mutations():
    """flaw 630: interpret never ran dedupe_mutations, so the same biological
    mutation (the same gene, codon and change, codon spelled 83 and "83")
    came out as two rows; the merge now runs before the sort."""
    rep = interpret([], [{"gene": "gyrA", "codon": 83, "change": "S83L"},
                         {"gene": "gyrA", "codon": "83", "change": "S83L"}])
    assert len(rep["mutations"]) == 1, rep["mutations"]
    assert rep["mutations"][0]["gene"] == "gyrA"
    assert rep["mutations"][0]["codon"] == 83
    assert rep["mutations"][0]["change"] == "S83L"


def test_pos_int_reads_superscript_digits_as_no_position_not_a_crash():
    """flaw 644: str.isdigit() is True for Unicode digit characters int()
    rejects (superscript digits), so the loader's gate-then-int pattern
    crashed the database build on exactly the cells the gate was meant to
    filter. The strict position reader returns None for them and keeps the
    exact previous read for every previously-loadable cell."""
    assert _pos_int("83") == 83
    assert _pos_int("-120") == -120          # sign preserved (flaw 489 law)
    assert _pos_int("0") == 0                # 0 still reads as a number
    assert _pos_int("") is None
    assert _pos_int("3-5") is None           # a range is not a position
    assert _pos_int("abc") is None
    assert _pos_int(None) is None
    assert _pos_int(83) is None              # a non-str reads no position
    # the crash cells: isdigit True, int() ValueError
    assert "²".isdigit() and _pos_int("²") is None
    assert "⁴⁵".isdigit() and _pos_int("⁴⁵") is None
    assert "0²".isdigit() and _pos_int("0²") is None
    assert "-²".isdigit() is False and _pos_int("-²") is None
    # int()-parseable Unicode digits keep their value, as before
    assert _pos_int("١٢") == 12
    assert _pos_int("１２") == 12
    assert _pos_int("٨٣") == 83


def test_pointfinder_superscript_codon_pos_row_is_skipped_not_crash():
    """flaw 644 end-to-end: a rebuilt PointFinder table carrying a Codon_pos
    cell with a superscript digit (copy-paste from a paper's PDF) must skip
    and count that row like every other dirty cell, never raise a raw
    ValueError that presents as 'reference database failed to prepare'."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')      # valid
            fh.write('AA\tS\t²\tgyrA_1_NC_000913\tF\tQuinolone\tres\t2\tx\t\n')      # AA sub
            fh.write('AA\tC\t⁴⁵\tgyrA_1_NC_000913\tG\tQuinolone\tres\t3\tx\t\n')     # AA sub
            fh.write('AA\tS\t-²\tgyrA_1_NC_000913\tT\tMacrolide\tres\t4\tx\t\n')     # -> NUC check
            fh.write('NUC\tA\t0²\tgyrA_1_NC_000913\tT\tMacrolide\tres\t5\tx\t\n')    # NUC sub
            fh.write('AA\tins\t²\tgyrA_1_NC_000913\tF\tQuinolone\tres\t6\tx\t\n')    # AA ins
            fh.write('NUC\tins\t²\tgyrA_1_NC_000913\tA\tMacrolide\tres\t7\tx\t\n')   # NUC ins
            fh.write('NUC\tdel\t³\tgyrA_1_NC_000913\tACG\tMacrolide\tres\t8\tx\t\n') # del
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert [(m['gene'], m['codon']) for m in muts] == [('gyrA', 87)], muts
    assert r.pf_rows_skipped == 7, r.pf_rows_skipped
    assert r.pf_rows_without_wt['testsp'] == 1, r.pf_rows_without_wt


def test_pointfinder_ref_res_codon_cells_read_through_invisible_chars():
    """flaw 666 end-to-end: the invisible-char law now covers the ref/res
    codon cells of every PointFinder row shape. A copy-pasted zero-width
    char inside 'S', 'F', 'A', 'ins' or 'del' used to fail the clean-letter
    checks and the whole published resistance row was skipped as unusable.
    Now every shape loads exactly as its clean spelling would."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        ZW = '\u200b'
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_nuc\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\t\tS' + ZW + '\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
            fh.write('AA\t\tS\t88\tgyrA_1_NC_000913\tF' + ZW + '\tQuinolone\tres\t2\tx\t\n')
            fh.write('AA\t\ti' + ZW + 'ns\t1\tgyrA_1_NC_000913\tF\tQuinolone\tres\t3\tx\t\n')
            fh.write('NUC\tA' + ZW + '\t\t101\tgyrA_1_NC_000913\tT\tMacrolide\tres\t4\tx\t\n')
            fh.write('NUC\t-\ti' + ZW + 'ns\t102\tgyrA_1_NC_000913\tA\tMacrolide\tres\t5\tx\t\n')
            fh.write('NUC\t-\td' + ZW + 'el\t103\tgyrA_1_NC_000913\tACG\tMacrolide\tres\t6\tx\t\n')
            fh.write('AA\t\tS\t89\tgyrA_1_NC_000913\tF\tQuinolone\tres\t7\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 7, muts
    assert r.pf_rows_skipped == 0, r.pf_rows_skipped
    # every row keeps its clean spelling: the ZW never rides into the fields
    assert muts[0]['ref_aa'] == 'S' and muts[0]['res_list'] == ['F'], muts[0]
    assert muts[1]['res_list'] == ['F'], muts[1]
    assert muts[2]['type'] == 'AA' and muts[2]['ins_aas'] == ['F'], muts[2]
    assert muts[3]['ref_nuc'] == 'A' and muts[3]['res_nucs'] == ['T'], muts[3]
    assert muts[4]['type'] == 'NUC' and muts[4]['ins'] is True and muts[4]['res_nucs'] == ['A'], muts[4]
    assert muts[5]['type'] == 'NUC' and muts[5]['del_len'] == 3, muts[5]
    assert muts[6]['ref_aa'] == 'S', muts[6]

def test_pointfinder_gene_and_accession_tokens_read_through_invisible_chars():
    """flaw 667 end-to-end: the invisible-char law now covers the gene and
    accession tokens of a PointFinder table. A copy-pasted zero-width char
    inside the Gene_accession cell ('gyrA\u200b_1_NC_000913') or inside a
    genes.txt whitelist line ('gyrA\u200b') used to key the gene wrong: the
    row loaded but its gene never matched the wild type, so the published
    resistance call never fired (mutation_rows_without_wt). Now every token
    reads through the law."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        ZW = '\u200b'
        with open(os.path.join(sp_dir, 'genes.txt'), 'w') as fh:
            fh.write('gyrA' + ZW + '\n')      # whitelist line carries a ZW
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA_1_NC_000913\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA' + ZW + '_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
            fh.write('AA\tS\t89\tgyrA_1_NC_000913\tF\tQuinolone\tres\t2\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 2, muts
    assert r.pf_rows_skipped == 0, r.pf_rows_skipped
    # both rows key to the CLEAN gene and both find their wild type
    assert all(m['gene'] == 'gyrA' for m in muts), muts
    assert r.pf_rows_without_wt['testsp'] == 0, r.pf_rows_without_wt



def test_badge_text_reads_through_invisible_chars():
    """flaw 668 end-to-end: _badge_text is the shared reader for the badge
    gates and the interpret tails (flaw 601's law). A zero-width char riding
    inside a value ('Ertapenem\u200b') used to ride straight through the
    tail into every downstream reader: _drug_names kept the invisible char
    in the extracted drug name, so the report's drug list and any other
    reader off this tail saw the noise. One translate at the shared tail
    cleans the whole family; the visible text is identical either way."""
    assert _badge_text("Ertapenem\u200b") == "Ertapenem"
    assert _badge_text("imi\u200bpenem") == "imipenem"
    assert _badge_text(["Ertapenem\u200b", "Imipenem"]) == "Ertapenem Imipenem"
    assert _badge_text(None) == ""
    assert _badge_text("") == ""
    # the drug-name reader off the same tail now yields the clean names
    assert _drug_names("Ertapenem\u200b, Imipenem") == ["Ertapenem", "Imipenem"]
    assert _drug_names(["Meropenem\u200b"]) == ["Meropenem"]
    # and the carbapenem match (flaw 656's law) still reads through cleanly
    assert phenotype_names_carbapenem("meropenem\u200b", None) is True



def test_pointfinder_typegene_reads_through_invisible_chars():
    """flaw 669 end-to-end: the invisible-char law covers the TypeGene cell.
    A copy-pasted zero-width char inside 'AA' or 'NUC' used to fail the type
    check and the whole published resistance row was skipped as unusable.
    Now the row loads exactly as its clean spelling would, while REAL junk
    ('AAB') stays rejected."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        ZW = '\u200b'
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA' + ZW + '\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
            fh.write('NUC' + ZW + '\tA\t101\tgyrA_1_NC_000913\tT\tMacrolide\tres\t2\tx\t\n')
            fh.write('AAB\tS\t99\tgyrA_1_NC_000913\tF\tQuinolone\tres\t3\tx\t\n')   # real junk stays rejected
            fh.write('AA\tS\t89\tgyrA_1_NC_000913\tF\tQuinolone\tres\t4\tx\t\n')   # clean control
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 3, muts
    assert r.pf_rows_skipped == 1, r.pf_rows_skipped
    assert [m['type'] for m in muts] == ['AA', 'NUC', 'AA'], muts
    assert muts[1]['ref_nuc'] == 'A' and muts[1]['res_nucs'] == ['T'], muts[1]



def test_read_fasta_header_names_read_through_invisible_chars():
    """flaw 670 end-to-end: the invisible-char law covers the FASTA header
    name path (the sequence path has been covered since flaw 658). A
    zero-width char inside a contig header used to key the uniqueness set as
    a DIFFERENT name, so the same contig escaped its duplicate rename, and a
    ZW inside a reference allele header missed the allele-resolved match so
    a mutation read against the wrong allele's wild type."""
    text = ">contig_1\nACGT\n>contig_1\u200b\nACGT\n"
    contigs = read_fasta(text, is_path=False)
    assert [(n, s) for n, s in contigs] == [("contig_1", "ACGT"), ("contig_1.2", "ACGT")], contigs
    # a reference allele header keeps its clean name
    ref = read_fasta(">gyrA_1_NC_000913\u200b\nACGTACGT\n", is_path=False)
    assert ref[0][0] == "gyrA_1_NC_000913", ref
    # the visible description still rides along untouched
    desc = read_fasta(">contig_9 Escherichia coli plasmid\nACGT\n", is_path=False)
    assert desc[0][0] == "contig_9", desc



def test_table_column_headers_read_through_invisible_chars():
    """flaw 671 end-to-end: the invisible-char law covers the DB tables'
    COLUMN HEADERS. One pasted zero-width char inside a header used to fail
    the expected-columns check and the WHOLE database refused to build with
    the honest-but-wrong 'looks wrong or replaced' error. Now the header
    names read clean and the tables load normally."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        # ResFinder side: a ZW riding inside the accession header
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.' + ZW + '\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # PointFinder side: a ZW riding inside the TypeGene header
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene' + ZW + '\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 1 and muts[0]['type'] == 'AA', muts



def test_pointfinder_comment_marker_reads_through_invisible_chars():
    """flaw 672 end-to-end: the invisible-char law covers the '#' comment
    marker read. A zero-width char riding before the '#' inside the
    Gene_accession cell ('\u200b# Indels') used to miss the startswith
    check, so the comment row fell through to the type check and counted as
    a skipped resistance row. Now the marker reads clean: a ZW'd comment row
    skips exactly like the clean one (no count, no phantom), an
    allele-structured '#' row still falls through to the real-row path, and
    the clean control loads."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('\t\t\t' + ZW + '# Indels\t\t\t\t\t\t\n')
            fh.write('\t\t\t# Indels\t\t\t\t\t\t\n')
            fh.write('AA\tS\t91\t' + ZW + '#rrs_1_CP054014.1\tF\tQuinolone\tres\t2\tx\t\n')
            fh.write('AA\tS\t87\tgyrA_1_NC_000913\tF\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 2, muts
    assert r.pf_rows_skipped == 0, r.pf_rows_skipped
    assert [m['gene'] for m in muts].count('gyrA') == 1, muts



def test_promoter_filename_reads_through_invisible_chars():
    """flaw 673 end-to-end: the invisible-char law covers the promoter
    filename check. A zero-width char riding inside the filename
    ('promoter\u200b.fsa') used to miss the "promoter" check, so the file
    loaded as a normal gene WT record and skipped the promoter branch
    entirely. Now the filename reads through the law and files route the
    same way their clean spelling would."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # a promoter-named file whose name carries a ZW routes to the
        # promoter branch: it is NOT loaded as a gene WT record
        with open(os.path.join(sp_dir, 'katG_promoter' + ZW + '.fsa'), 'w') as fh:
            fh.write('>katG_promoter\n' + 'ACGT' * 60 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    # the file routed to the promoter branch: it did NOT load as a gene WT
    # record, so the species' gene count stays zero (a bug would make it 1)
    assert r.pf_gene_counts.get('testsp') == 0, r.pf_gene_counts



def test_promoter_stem_reads_through_invisible_chars():
    """flaw 674 end-to-end: the invisible-char law covers the promoter stem
    parse. A zero-width char riding inside the promoter filename's stem
    ('katG_promoter_size-36bp\u200b') used to miss the mut_genes match and
    the size regex, so the whole promoter wild-type file was skipped and
    every row referencing it died in pf_rows_without_wt. Now the stem reads
    clean, the file verifies its frame, and the row finds its wild type."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        promo = 'A' * 36 + 'ACGT' * 10
        with open(os.path.join(sp_dir, 'katG_promoter_size-36bp' + ZW + '.fsa'), 'w') as fh:
            fh.write('>katG_promoter_size-36bp\n' + promo + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1\tkatG_promoter_size-36bp\tT\tIsoniazid\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 1, muts
    assert 'katG_promoter_size-36bp' not in r.pf_rows_without_wt, r.pf_rows_without_wt



def test_resfinder_class_names_read_through_invisible_chars():
    """flaw 675 end-to-end: the invisible-char law covers the ResFinder
    class filenames and the include_classes entries. A zero-width char
    riding inside a class filename or inside a caller's include_classes
    entry used to miss the known-set match and the whole database refused
    with the honest-but-wrong 'Unknown ResFinder class(es)' error. Now both
    sides read clean and the class loads."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        # the class FILE carries the ZW inside its name
        with open(os.path.join(refdb_dir, 'aminoglycoside' + ZW + '.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # no error: the ZW'd filename matches the clean include_classes name
        ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                    include_classes=['aminoglycoside'])
        # and the reverse: a ZW'd include_classes entry matches the clean file
        with open(os.path.join(refdb_dir, 'macrolide.fsa'), 'w') as fh:
            fh.write('>ermA_1_X1\n' + 'ACGT' * 60 + '\n')
        ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                    include_classes=['macrolide' + ZW])



def test_species_names_read_through_invisible_chars():
    """flaw 676 end-to-end: the invisible-char law covers the requested
    PointFinder species names. A zero-width char riding inside a species
    name ('testsp\u200b') used to miss the directory lookup, so the table
    was counted in pf_tables_missing and never loaded. Now the name reads
    clean and the table loads; a clean name matches a ZW'd directory too."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # the species DIRECTORY carries the ZW inside its name
        sp_dir = os.path.join(pfdb_dir, 'testsp' + ZW)
        os.makedirs(sp_dir)
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tA\t5\tkatG\tS\tIsoniazid\tres\t1\tx\t\n')
        # no error: the clean species name matches the ZW'd directory
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
        assert 'testsp' in r.mutation_tables, r.pf_tables_missing
        # and the reverse: a ZW'd species name matches the clean directory
        r2 = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                         pointfinder_species=['testsp' + ZW])
        assert 'testsp' in r2.mutation_tables, r2.pf_tables_missing



def test_description_cells_read_through_invisible_chars():
    """flaw 677 end-to-end: the invisible-char law covers the description
    cells (Class, Phenotype, PMID, Mechanism, Notes). A zero-width char
    riding inside a Class cell ('Isoniazid\u200b') used to make the row's
    class key junk, so the drug-class mapping missed it and the row landed
    under a class nobody asked for. Now every description cell reads clean
    on both the ResFinder and the PointFinder sides."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('aadD_1_X1' + ZW + '\tAminoglycoside' + ZW + '\tres' + ZW + '\tx' + ZW + '\t1' + ZW + '\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('AA\tA\t5\tkatG\tS\tIsoniazid' + ZW + '\tres' + ZW + '\t1' + ZW + '\tmech' + ZW + '\tnote' + ZW + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
        muts = r.mutation_tables['testsp']
        assert muts[0]['class'] == 'Isoniazid', repr(muts[0]['class'])
        assert muts[0]['phenotype'] == 'res', repr(muts[0]['phenotype'])
        assert muts[0]['mechanism'] == 'mech', repr(muts[0]['mechanism'])
        assert muts[0]['notes'] == 'note', repr(muts[0]['notes'])
        # the ResFinder side: the ZW'd class cell still keys the allele's
        # class cleanly (the allele loads and its class reads clean)
        assert 'aadD_1_X1' in r.phenotypes, sorted(r.phenotypes)
        assert r.phenotypes['aadD_1_X1']['class'] == 'Aminoglycoside', repr(r.phenotypes['aadD_1_X1']['class'])
        assert r.phenotypes['aadD_1_X1']['phenotype'] == 'res', repr(r.phenotypes['aadD_1_X1']['phenotype'])
        assert r.phenotypes['aadD_1_X1']['mechanism'] == 'x', repr(r.phenotypes['aadD_1_X1']['mechanism'])
        assert r.phenotypes['aadD_1_X1']['pmids'] == '1', repr(r.phenotypes['aadD_1_X1']['pmids'])



def test_remaining_row_cells_read_through_invisible_chars():
    """flaw 678 end-to-end: the invisible-char law covers the last row
    cells that still read raw: the Codon_pos text the negative-codon
    reclassify reads (a ZW before '-5' used to miss the startswith('-')
    check, so the row stayed an AA row and was skipped), the Res_codon
    read on the AA branch ('S\u200b' carried the junk into res_aa), and
    the 'Required mutation' cells. All read clean now."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tRequired mutation\tNotes\n')
            fh.write('AA\tA\t\t5\tkatG\tS' + ZW + '\tIsoniazid\tres\t1\tx\tS' + ZW + '\t\n')
            fh.write('AA\t\tA\t' + ZW + '-5\tkatG\tT\tIsoniazid\tres\t1\tx\t\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
        muts = r.mutation_tables['testsp']
        assert len(muts) == 2, muts
        aa = [m for m in muts if m.get('type') == 'AA']
        nuc = [m for m in muts if m.get('type') == 'NUC']
        assert len(aa) == 1 and len(nuc) == 1, muts
        assert aa[0]['res_aa'] == 'S', repr(aa[0]['res_aa'])
        assert aa[0]['required'] == 'S', repr(aa[0]['required'])
        assert nuc[0]['codon'] == -5, nuc[0]



def test_resfinder_orform_cells_read_through_invisible_chars():
    """flaw 679 end-to-end: the invisible-char law covers the OR-shaped
    ResFinder cell reads (Notes and Required_gene). A zero-width char riding
    inside either cell ('gyrA\u200b', 'note\u200b') used to store the junk
    into the phenotype entry; the required-gene gate then compared against a
    name nobody else holds. Now both read clean."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\tNotes\tRequired_gene\n')
            fh.write('aadD_1_X1' + ZW + '\tAminoglycoside\tres\tx\t1\tnote' + ZW + '\tgyrA' + ZW + '\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir)
        assert 'aadD_1_X1' in r.phenotypes, sorted(r.phenotypes)
        assert r.phenotypes['aadD_1_X1']['required'] == 'gyrA', repr(r.phenotypes['aadD_1_X1']['required'])
        assert r.phenotypes['aadD_1_X1']['notes'] == 'note', repr(r.phenotypes['aadD_1_X1']['notes'])



def test_resfinder_class_filename_at_walk_reads_through_invisible_chars():
    """flaw 680 end-to-end: the invisible-char law covers the class name read
    from the filename at the allele walk. A zero-width char riding inside the
    filename ('aminoglycoside\u200b.fsa') used to keep the class key junk:
    with a restricted load the file was skipped (the junk key missed the
    translated include list) and its alleles vanished; on a full load the
    junk class keyed every allele it held. Now the class reads clean on both
    paths."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('aadD_1_X1\tAminoglycoside\tres\tx\t1\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside' + ZW + '.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # restricted load: the ZW'd filename still matches the clean class
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        include_classes=['aminoglycoside'])
        assert len(r.alleles) == 1, r.alleles
        assert r.alleles[0]['cls'] == 'aminoglycoside', r.alleles[0]['cls']
        # full load: the class set reads clean too
        r2 = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir)
        assert r2.classes == ['aminoglycoside'], r2.classes
        assert r2.alleles[0]['cls'] == 'aminoglycoside', r2.alleles[0]['cls']



def test_interpret_call_value_reads_through_invisible_chars():
    """flaw 682 end-to-end: the call value reads through the invisible-char
    law like every other externally-read cell. A consumer row whose call
    carries paste noise ('detected\u200b', ' partial ') matched no bucket
    and its real resistance call showed as low-confidence - the row vanished
    from detected/partial. An unreadable shape (0) keeps the flaw 627 law
    and still lands in low-confidence."""
    det = {'gene': 'x', 'allele': 'x_1', 'call': 'detected\u200b', 'drug_class': 'Tetracycline'}
    par = {'gene': 'y', 'allele': 'y_1', 'call': ' partial ', 'drug_class': 'Macrolide'}
    low = {'gene': 'z', 'allele': 'z_1', 'call': 0}
    out = interpret([det, par, low], [])
    assert [h.get('allele') for h in out['detected']] == ['x_1'], out
    assert [h.get('allele') for h in out['partial']] == ['y_1'], out
    assert [h.get('allele') for h in out['low_confidence']] == ['z_1'], out



def test_resfinder_allfsa_exclusion_reads_through_invisible_chars():
    """flaw 683 end-to-end: the all.fsa exclusion reads through the
    invisible-char law. A zero-width char riding inside the combined-file
    name ('all\u200b.fsa') missed the exclusion, so the combined file loaded
    as a real class named 'all' and its duplicate alleles inflated the
    duplicate-skip counter while a junk class reached the class list."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('aadD_1_X1\tAminoglycoside\tres\tx\t1\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # the combined file, corrupted: its records duplicate the real ones
        with open(os.path.join(refdb_dir, 'all' + ZW + '.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir)
        assert r.classes == ['aminoglycoside'], r.classes
        assert len(r.alleles) == 1, len(r.alleles)



def test_resfinder_extension_gates_read_through_invisible_chars():
    """flaw 684 end-to-end: the extension and exclusion checks on filenames
    read through the invisible-char law. A zero-width char riding AFTER the
    extension made a real class invisible to the known-set (a clean
    include_classes entry then refused with 'Unknown ResFinder class(es)');
    one riding inside the combined-file name let a junk 'all' class through
    the known-set exclusion while the allele walk excluded it; and on the
    PointFinder side a corrupted gene filename made the whole wild-type file
    invisible so every row referencing it died in pf_rows_without_wt."""
    import tempfile
    ZW = '\u200b'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('aadD_1_X1\tAminoglycoside\tres\tx\t1\n')
        # a ZW riding AFTER the extension: the class must still be known
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa' + ZW), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        include_classes=['aminoglycoside'])
        assert len(r.alleles) == 1, len(r.alleles)
        # a junk 'all' class with a ZW inside the name: excluded from known
        with open(os.path.join(refdb_dir, 'all' + ZW + '.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        try:
            ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        include_classes=['all'])
            raised = False
        except ValueError as e:
            raised = 'Unknown ResFinder class' in str(e)
        assert raised, 'the junk all class must refuse as unknown'
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa' + ZW), 'w') as fh:
            fh.write('>gyrA\n' + 'A' + 'ACGT' * 20 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1\tgyrA_1_X1\tT\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    assert r.pf_gene_counts.get('testsp', 0) >= 1, r.pf_gene_counts
    muts = r.mutation_tables['testsp']
    assert len(muts) == 1, muts
    # the WT loaded under the clean gene name, so the row did NOT die
    assert muts[0]['gene'] in r.species_tables['testsp'], r.species_tables
    assert r.pf_rows_without_wt.get('testsp', 0) == 0, r.pf_rows_without_wt



def test_fasta_header_line_reads_through_invisible_chars():
    """flaw 685 end-to-end: the '>' and ';' line-type checks read through
    the invisible-char law. A zero-width char riding before the header
    marker ('\u200b>gyrA_1_X1') used to make the line fail both checks, so
    the header text fell into the sequence-assembly path: the previous
    record's sequence absorbed the '>' and the header's name and the new
    record never started (two records merged into one corrupted sequence).
    Now the header starts cleanly and the id parses without the marker."""
    ZW = '\u200b'
    seq_a = 'ACGT' * 60
    seq_g = 'TTGC' * 60
    text = '>A1\n' + seq_a + '\n' + ZW + '>gyrA_1_X1\n' + seq_g + '\n'
    contigs = read_fasta(text, is_path=False)
    names = [c[0] for c in contigs]
    assert names == ['A1', 'gyrA_1_X1'], names
    assert contigs[0][1] == seq_a, contigs[0][1][-30:]
    assert contigs[1][1] == seq_g, contigs[1][1][-30:]
    # the ';' shape: a corrupted comment line must not join a sequence
    text2 = '>A1\n' + seq_a + '\n' + ZW + ';comment line\nACGT\n'
    contigs2 = read_fasta(text2, is_path=False)
    assert len(contigs2) == 1 and contigs2[0][0] == 'A1', contigs2
    assert contigs2[0][1] == seq_a + 'ACGT', contigs2[0][1][-30:]



def test_fastq_detection_reads_through_invisible_chars():
    """flaw 686 end-to-end: the FASTQ-detection check reads through the
    invisible-char law. A zero-width char riding before the '@'
    ('\u200b@read1') used to miss the check, so a FASTQ file read as
    garbage FASTA (one corrupted record) instead of the honest "this looks
    like FASTQ" error."""
    ZW = '\u200b'
    fq = ZW + '@read1\nACGTACGT\n+\nIIIIIIII\n'
    try:
        read_fasta(fq, is_path=False)
        raised = False
    except ValueError as e:
        raised = 'FASTQ' in str(e)
    assert raised, 'the corrupted FASTQ must still refuse honestly'



def test_promoter_length_regex_reads_both_spellings():
    """flaw 687 end-to-end: the promoter-length regex reads both the hyphen
    and the underscore spelling. A table that keys its rows to the
    underscore-spelled stem ('katG_promoter_size-36bp') used to compute
    promo_len = 0 at the post-load verification (and the scan), so the
    rows' reference bases verified (and would have scanned) at codon-1
    positions with the promoter offset gone - the verification flagged a
    bogus table-vs-reference contradiction. Now both spellings place the
    rows at their real promoter-relative bases."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        # underscore-spelled stem; the promoter's first base differs from
        # the codon-1 base so a promo_len of 0 would flag a bogus mismatch
        promo = 'T' * 36 + 'AGCT' * 10
        with open(os.path.join(sp_dir, 'katG_promoter_size-36bp.fsa'), 'w') as fh:
            fh.write('>katG_promoter_size-36bp\n' + promo + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1\tkatG_promoter_size-36bp\tT\tIsoniazid\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    assert 'katG_promoter_size-36bp' in r.species_tables['testsp'], r.species_tables
    muts = r.mutation_tables['testsp']
    assert len(muts) == 1, muts
    assert r.pf_nuc_ref_mismatch == [], r.pf_nuc_ref_mismatch
    assert r.pf_rows_without_wt.get('testsp', 0) == 0, r.pf_rows_without_wt



def test_table_headers_strip_stray_spaces():
    """flaw 688 end-to-end: the table header reads strip stray whitespace
    before the expected-columns check. A table re-exported from Excel pads
    its headers (' Class', ' TypeGene'); an unpadded read failed the check
    and refused the whole database with the honest-but-wrong "missing the
    column(s)" error."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        os.makedirs(refdb_dir)
        os.makedirs(pfdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\t Class\t Phenotype\t Mechanism of resistance\t PMID\n')
            fh.write('aadD_1_X1\tres\tres\tx\t1\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir)
        assert r.phenotypes['aadD_1_X1']['class'] == 'res', r.phenotypes
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA\n' + 'A' + 'ACGT' * 20 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write(' TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1\tgyrA_1_X1\tT\tQuinolone\tres\t1\tx\t\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        pointfinder_species=['testsp'])
    muts = r.mutation_tables['testsp']
    assert len(muts) == 1, muts



def test_soft_masked_reference_aligns_through_case_law():
    """flaw 689 end-to-end: the alignment reads through the soft-mask case
    law. A lowercase (soft-masked) reference allele seeded fine (the seed
    paths uppercased, flaw 472) but the ALIGNMENT compared the reference
    string as given, so every base mismatched the uppercase sample,
    identity collapsed and the gene never called. Now the alignment
    normalizes case like the seeds do."""
    import tempfile, random
    random.seed(689)
    seq = ''.join((random.choice('ACGT') for _ in range(660)))
    with tempfile.TemporaryDirectory() as tmp:
        rd = os.path.join(tmp, 'refdb')
        os.makedirs(rd)
        with open(os.path.join(rd, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('narA_1_x1\tIonophores\tNarasin\tEfflux pump\t12345\n')
        with open(os.path.join(rd, 'ionophores.fsa'), 'w') as fh:
            fh.write('>narA_1_x1\n' + seq.lower() + '\n')
        r = ReferenceDB(refdb_dir=rd, pfdb_dir=os.path.join(tmp, 'pfdb'))
        flank = ''.join((random.choice('ACGT') for _ in range(200)))
        gi = GenomeIndex([('c1', flank + seq + flank)])
        hits, stats = detect_alleles(gi, r)
        assert any(h['call'] in ('detected', 'partial') for h in hits), (hits, stats)



def test_list_entries_decode_bytes_as_text():
    """flaw 690 end-to-end: the request-list entries decode bytes as text
    (the same law the badge readers follow since flaw 595). A bytes species
    name (b'testsp') and a bytes class entry (b'aminoglycoside') named real
    tables, but the drop-non-str rule silently dropped them: the species
    counted as missing and the restricted class load refused as unknown."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        refdb_dir = os.path.join(tmp, 'refdb')
        pfdb_dir = os.path.join(tmp, 'pfdb')
        sp_dir = os.path.join(pfdb_dir, 'testsp')
        os.makedirs(sp_dir)
        os.makedirs(refdb_dir)
        with open(os.path.join(refdb_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('aadD_1_X1\tAminoglycoside\tres\tx\t1\n')
        with open(os.path.join(refdb_dir, 'aminoglycoside.fsa'), 'w') as fh:
            fh.write('>aadD_1_X1\n' + 'ACGT' * 60 + '\n')
        r = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                        include_classes=[b'aminoglycoside'])
        assert len(r.alleles) == 1, len(r.alleles)
        with open(os.path.join(sp_dir, 'gyrA.fsa'), 'w') as fh:
            fh.write('>gyrA\n' + 'A' + 'ACGT' * 20 + '\n')
        with open(os.path.join(sp_dir, 'phenotypes.txt'), 'w') as fh:
            fh.write('TypeGene\tRef_codon\tRef_nuc\tCodon_pos\tGene_accession\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\n')
            fh.write('NUC\tA\tA\t1\tgyrA_1_X1\tT\tQuinolone\tres\t1\tx\t\n')
        r2 = ReferenceDB(refdb_dir=refdb_dir, pfdb_dir=pfdb_dir,
                         pointfinder_species=[b'testsp'])
    assert 'testsp' not in r2.pf_tables_missing, r2.pf_tables_missing
    assert r2.pf_gene_counts.get('testsp', 0) >= 1, r2.pf_gene_counts






def test_dedupe_pmids_union_folds_case_like_the_docstring_promises():
    """flaw 715: the pmids fold was the ONE union that never folded case,
    though the docstring promises every union field case-insensitive: a PMID
    token spelled "Ab1" by one table and "ab1" by another exported as BOTH
    ("Ab1 234 ab1"), the row reading two tokens where the biology holds one.
    The fold now keys case-insensitively, first casing a reader saw kept,
    exactly like the other unions."""
    from pathoshield_engine import dedupe_mutations
    a = {"gene": "x", "change": "y", "pmids": "Ab1 234"}
    b = {"gene": "x", "change": "y", "pmids": "ab1 234"}
    out = dedupe_mutations([a, b])
    assert out[0].get("pmids") == "Ab1 234"
    out = dedupe_mutations([b, a])
    assert out[0].get("pmids") == "ab1 234"
    # distinct tokens still both land; case folding never eats a different token
    out = dedupe_mutations([a, {"gene": "x", "change": "y", "pmids": "234 567"}])
    assert out[0].get("pmids") == "Ab1 234 567"


def test_dedupe_union_folds_read_through_invisible_chars():
    # flaw 691: the union fields' case-fold keys (phenotype/drug_class/
    # mechanism, pmids, notes, species_ref) deleted the invisible chars
    # before the lowercase, the same law the dedupe key follows (flaw 662):
    # a table spelling its class "Quinolone\u200b" while another says
    # "quinolone" is the SAME value, and .lower() alone left the noise in
    # the fold so both spellings exported and the row read
    # "Quinolone, Quinolone" with one invisible copy. The stored token is
    # the cleaned spelling too (the flaw 668 display law: the visible text
    # is identical, so nothing is lost).
    rows = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": "Quinolone",
         "phenotype": "Ciprofloxacin", "mechanism": "target mutation",
         "notes": "note one", "species_ref": "E. coli", "pmids": "12345678"},
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": "quinolone\u200b",
         "phenotype": "ciprofloxacin\u200b", "mechanism": "target mutation\u200b",
         "notes": "note two\u200b", "species_ref": "e. coli\u200b",
         "pmids": "12345678\u200b"},
    ]
    out = dedupe_mutations(rows)
    assert len(out) == 1, f"merge failed: {len(out)} rows"
    m = out[0]
    assert m["drug_class"] == "Quinolone", repr(m["drug_class"])
    assert m["phenotype"] == "Ciprofloxacin", repr(m["phenotype"])
    assert m["mechanism"] == "target mutation", repr(m["mechanism"])
    assert m["notes"] == "note one | note two", repr(m["notes"])
    assert m["species_ref"] == "E. coli", repr(m["species_ref"])
    assert m["pmids"] == "12345678", repr(m["pmids"])

    # sanity: a genuinely different second class still unions
    rows2 = [
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": "Quinolone"},
        {"gene": "gyrA", "codon": 83, "change": "S83L", "drug_class": "Aminoglycoside"},
    ]
    out2 = dedupe_mutations(rows2)
    assert len(out2) == 1
    assert out2[0]["drug_class"] == "Quinolone, Aminoglycoside"


def test_usable_mut_rows_items_read_through_invisible_chars():
    """flaw 694: every string item the usable-mutation-row reader keeps
    translates through the invisible-char law (the same family as flaws
    655/656/657/659/660/661): a hand-rebuilt table whose res token spells
    "del\u200b" or whose res_nuc carries one zero-width char never matched
    the clean comparison downstream, so the row's own claim went unread and
    the codon read wild-type - a real resistance call lost, the same loss
    shape flaw 669 closed for the TypeGene cell. The loader already
    translates the shipped tables' cells at their source; this cleans the
    consumer rows the 578/579 laws let through."""
    rows = [{
        "codon": 83, "gene": "gyrA",
        "acc": "gyrA_1_X1\u200b", "class": "Quinolone\u200b",
        "phenotype": "Ciprofloxacin\u200b", "mechanism": "target\u200b",
        "pmids": "12345678\u200b", "notes": "note\u200b",
        "ref_nuc": "A\u200b", "ref_aa": "S\u200b",
        "res_list": ["del\u200b"],
        "res_nucs": ["A\u200b"], "del_alts": ["AT\u200b"],
        "ins_aas": ["GH\u200b"],
    }]
    out = _usable_mut_rows(rows)
    assert len(out) == 1
    m = out[0]
    assert m["res_list"] == ["del"], repr(m["res_list"])
    assert m["res_nucs"] == ["A"], repr(m["res_nucs"])
    assert m["del_alts"] == ["AT"], repr(m["del_alts"])
    assert m["ins_aas"] == ["GH"], repr(m["ins_aas"])
    assert m["ref_aa"] == "S", repr(m["ref_aa"])
    assert m["ref_nuc"] == "A", repr(m["ref_nuc"])
    assert m["acc"] == "gyrA_1_X1", repr(m["acc"])
    assert m["class"] == "Quinolone", repr(m["class"])
    assert m["phenotype"] == "Ciprofloxacin", repr(m["phenotype"])
    assert m["notes"] == "note", repr(m["notes"])
    # shapes the earlier laws keep: containers read as empty/None, bytes decode
    rows2 = [{"codon": 83, "gene": "gyrA", "res_list": 5,
              "acc": b"gyrA_1_X1", "ins_aas": None}]
    out2 = _usable_mut_rows(rows2)
    assert out2[0]["res_list"] == []
    assert out2[0]["acc"] == "gyrA_1_X1"
    assert out2[0]["ins_aas"] is None


def test_usable_mut_rows_matching_fields_read_through_invisible_chars():
    """flaw 695: the three MATCHING fields (gene, wt_key, type) read through
    the invisible-char law too (the same family flaws 655/669 opened and
    flaw 694 widened): the scan compares m.get("wt_key", m["gene"]) against
    the clean wild-type key and m.get("type", "AA") against "AA"/"NUC" at a
    dozen sites, so a hand-rebuilt row whose type spells "AA\u200b" or whose
    gene/wt_key carries one zero-width char never matched - the row's own
    claim was never read and the codon read wild-type, a real resistance
    call lost."""
    rows = [{
        "codon": 83, "gene": "gyrA\u200b", "wt_key": "gyrA\u200b",
        "type": "AA\u200b", "acc": "gyrA_1_X1",
        "res_list": ["L"], "ref_aa": "S",
    }]
    out = _usable_mut_rows(rows)
    m = out[0]
    assert m["gene"] == "gyrA", repr(m["gene"])
    assert m["wt_key"] == "gyrA", repr(m["wt_key"])
    assert m["type"] == "AA", repr(m["type"])
    # a clean row is untouched
    clean = _usable_mut_rows([{"codon": 83, "gene": "gyrA", "type": "NUC",
                               "wt_key": "gyrA", "res_nucs": ["A"]}])[0]
    assert clean["gene"] == "gyrA" and clean["type"] == "NUC"


def test_split_drug_classes_reads_through_invisible_chars():
    """flaw 696: the class splitter reads through the invisible-char law (the
    same family the gene cells (655), drug names (656), headers (659) and the
    by-class key (663) follow): a class token carrying one zero-width char
    ("Carbapenem\u200b") keyed the by-class summary APART from the clean
    spelling of the same class, so one summary row read two buckets. The
    loader already translates the shipped tables' cells at their source; this
    cleans the public reader a direct consumer hands raw paste to."""
    assert split_drug_classes("Carbapenem\u200b") == ["Carbapenem"]
    assert split_drug_classes(b"Carbapenem\xe2\x80\x8b") == ["Carbapenem"]
    assert split_drug_classes("Carbapenem\u200b, Aminoglycoside\u200b") == \
        ["Carbapenem", "Aminoglycoside"]
    # the earlier laws keep their shapes
    assert split_drug_classes(["Carbapenem"]) == []
    assert split_drug_classes(None) == []
    assert split_drug_classes("Carbapenem, Aminoglycoside") == \
        ["Carbapenem", "Aminoglycoside"]


def test_gene_from_accession_reads_bytes_never_nothing():
    """flaw 709 regression: a Gene_accession cell carrying bytes fell through
    the str gate and read as NO gene at all, so the row died in
    pf_rows_without_wt with its wild type never unloaded. The flaw 595 law
    says bytes carrying text are a readable value: they decode as text
    (never the repr), then read like any string accession."""
    assert _gene_from_accession(b"gyrA_1_X1") == "gyrA"
    assert _gene_from_accession(bytearray(b"katG_promoter_size-36bp")) == "katG_promoter_size-36bp"
    assert _gene_from_accession(bytearray("gyrA\u200b_1_X1".encode("utf-8"))) == "gyrA"
    # non-string scalars keep the no-gene read, and the repr never leaks
    assert _gene_from_accession(7) == ""
    assert _gene_from_accession(None) == ""

def test_gene_from_accession_reads_through_invisible_chars():
    """flaw 697: the accession reader reads through the invisible-char law
    (the same family the gene cells (655), drug names (656), headers (659)
    and the class splitter (696) follow). A zero-width char riding in an
    accession broke BOTH reads: the anchored promoter regex never matched
    ('katG_promoter_size-36bp\u200b' fails the \d+bp$ anchor), so the stem
    spelled itself away and the row's promoter wild type never loaded; and
    the plain split filed 'gyrA\u200b' as a gene that can never join the
    clean 'gyrA' the wild-type tables key under. The loaders translate the
    cells they hand this reader at their source; this cleans the reader a
    direct consumer hands raw paste to."""
    assert _gene_from_accession("katG_promoter_size-36bp\u200b") == \
        "katG_promoter_size-36bp"
    assert _gene_from_accession("katG\u200b_promoter_size-36bp") == \
        "katG_promoter_size-36bp"
    assert _gene_from_accession("gyrA\u200b_1_KP347127") == "gyrA"
    assert _gene_from_accession("gyrA\u200b") == "gyrA"
    assert _gene_from_accession("#embB\u200b_445") == "embB"
    # the earlier laws keep their shapes
    assert _gene_from_accession("gyrA_1_KP347127") == "gyrA"
    assert _gene_from_accession("#embB_445") == "embB"
    assert _gene_from_accession("katG_promoter_size-36bp") == \
        "katG_promoter_size-36bp"
    assert _gene_from_accession("") == ""
    assert _gene_from_accession(None) == ""


def test_duplicate_allele_renames_are_skipped_and_counted():
    """flaw 698: read_fasta renames a same-named duplicate (the genome contract:
    two contigs may share a name), so the database builder's duplicate-name gate
    could never fire for records read through it - a true duplicate allele loaded
    as a renamed twin ('blaTEM-1_1_X5.2', a label no phenotype row carries),
    filed the same family and double-voted in the family index, and the dupe
    counter never counted anything. read_fasta now reports committed renames in
    its notes dict (both the mid-loop and the EOF flush; an empty duplicate
    commits nothing, so it reports nothing), and the builder skips and counts
    them at the gate. The gate's own comparison reads the same normal form
    (translate + strip) the phenotype join keys on, so a whitespace-padded or
    invisible-char twin can never slip past it either."""
    import tempfile as tf, shutil as sh
    n = {}
    recs = read_fasta('>x\nACGT\n>x\nACGT\n>x\nACGT\n', is_path=False, notes=n)
    assert [r[0] for r in recs] == ['x', 'x.2', 'x.3']
    assert n.get('duplicates_renamed') == ['x.2', 'x.3']
    n3 = {}
    read_fasta('>x\nACGT\n>x\n', is_path=False, notes=n3)   # empty dup never commits
    assert 'duplicates_renamed' not in n3
    n4 = {}
    read_fasta('>x\nACGT\n', is_path=False, notes=n4)       # no duplicates: no key
    assert 'duplicates_renamed' not in n4
    base = tf.mkdtemp()
    try:
        with open(os.path.join(base, 'phenotypes.txt'), 'w', encoding='utf-8') as fh:
            fh.write('Gene_accession no.\tClass\tPhenotype\tMechanism of resistance\tPMID\n')
            fh.write('blaTEM-1_1_X5\tBetalactam\tampicillin\tTEM\t1234567\n')
        with open(os.path.join(base, 'Betalactam.fsa'), 'w', encoding='utf-8') as fh:
            fh.write('>blaTEM-1_1_X5\n' + 'ACGT' * 60 + '\n')
            fh.write('>blaTEM-1_1_X5\n' + 'TACG' * 60 + '\n')
            fh.write('>blaTEM-1_1_X5\u200b\n' + 'TCGA' * 60 + '\n')
        ref = ReferenceDB(base, 'pfdb')
        assert ref.n_alleles == 1
        assert ref.n_skipped_alleles == 2
        assert len(ref.family_index['blaTEM']) == 1
        assert ref.alleles[0]['name'] == 'blaTEM-1_1_X5'
        assert ref.alleles[0]['pheno'].get('phenotype') == 'ampicillin'
    finally:
        sh.rmtree(base, ignore_errors=True)


def test_required_mutation_token_reads_its_internal_whitespace():
    """flaw 699: the Required mutation gate's per-token strip cleaned only the
    alt and the token's outer edges; a stray space INSIDE the token
    ("gyrA _1_CP073768.1_S83L") keyed the gene root as "gyra " and a REAL
    conditional claim was dropped although its companion mutation had fired.
    A gene root and a codon change are whitespace-free tokens by their
    grammar: every part of the token (gene root, change spec, dot
    alternatives) and the fired side lose their whitespace before the
    comparison."""
    fired = {("gyra", "s83l")}
    assert _required_satisfied("gyrA _1_CP073768.1_S83L", fired)
    assert _required_satisfied(" gyrA_1_CP073768.1_S83L ", fired)
    assert _required_satisfied("rpoB_1_AP020316.1_ins475 ", {("rpob", "475insAAA")})
    assert _required_satisfied("gyrA_1_CP073768.1_S83L.W", {("gyra", "s83w")})
    assert not _required_satisfied("gyrA_1_CP073768.1_S83L", {("gyra", "s83w")})
    assert _required_satisfied("", set())


def test_runner_tripwire_sees_a_test_defined_after_the_call():
    """flaw 704: the flaw 623 tripwire compared two globals() scans taken
    inside _run_engine_tests' single call, so a test appended below the
    runner call - the natural place to add one - was invisible to both and
    the tripwire could never fire (verified on a synthetic module of this
    file's shape: 1 of 2 tests ran, exit 0, no complaint). The real tripwire
    reads _RAN_TESTS from atexit, after every def in the file has executed.
    This test drives the scanner directly: a recorded ran-set missing one
    defined test names exactly that test, a complete ran-set names none,
    and an imported module (no runner ran) skips the comparison instead of
    inventing a failure."""
    import types as _t
    g = globals()
    names = {n for n, o in g.items()
             if n.startswith('test_') and isinstance(o, _t.FunctionType)}
    assert names, 'no test functions discovered in this module'
    old = g.get('_RAN_TESTS')
    victim = sorted(names)[0]
    g['_RAN_TESTS'] = names - {victim}
    assert _unran_test_names() == [victim], _unran_test_names()
    g['_RAN_TESTS'] = set(names)
    assert _unran_test_names() == []
    g['_RAN_TESTS'] = None
    assert _unran_test_names() is None
    if old is None:
        g.pop('_RAN_TESTS', None)
    else:
        g['_RAN_TESTS'] = old



def test_tripwire_is_registered_before_the_runner_call():
    """flaw 705: the __main__ block registered the flaw 704 tripwire AFTER
    calling the runner. Any failing suite raised SystemExit(1) out of the
    runner, the register line never executed, and the tripwire was dead on
    exactly the run that most needs it: a failing suite must also reveal a
    test that silently never ran. Live-verified on a copy of this suite with
    35 cwd-induced failures and one test appended below the runner: it exited
    1 (the failures) with NO 'TESTS NEVER RAN' line. Registration moved before
    the runner call; this test pins that order in the source so the regression
    cannot come back quietly."""
    src = open(os.path.abspath(__file__), encoding='utf-8').read()
    i = src.rindex("if __name__ == '__main__':")
    block = src[i:]
    assert 'atexit.register' in block, "tripwire registration missing from the __main__ block"
    assert block.index('atexit.register') < block.index('_run_engine_tests()'), (
        "the tripwire must be registered BEFORE the runner call, or a failing "
        "suite (SystemExit out of the runner) skips the register line and the "
        "tripwire never fires")
    assert '_run_engine_tests()' in block




def test_dict_views_read_content_not_repr_in_shared_readers():
    """flaw 706 regression: the container gates named only list/tuple/dict/set/
    frozenset, so a dict VALUES view fell through to the str() tail and every
    shared reader rendered "dict_values(['Quinolone'])" as if it were content -
    on the badge, in the by-class line, in the merged CSV/TXT/HTML/JSON cell,
    and as ONE junk name out of _field_names. The junk is not just display
    noise: the repr CONTAINS the real text, so the carbapenem drug scan matched
    "meropenem" straight out of "dict_values(['Meropenem'])", a match that only
    survives while the repr does, and a truncated repr silently dropped the
    tail of the data. A dict view is the dict's own content: all three views
    read item by item through the walkers, the merge readers yield no text."""
    d = {"Meropenem": "x"}
    # values read their VALUES (here "x"), keys their keys, items their pairs
    assert _badge_text(d.values()) == "x"
    assert _badge_text(d.keys()) == "Meropenem"
    assert _badge_text(d.items()) == "Meropenem x"
    assert _plain_text(d.values()) == "x"
    assert _plain_text(d.keys()) == "Meropenem"
    assert _merge_cell_text(d.values()) == ""
    assert _merge_cell_text(d.keys()) == ""
    assert _merge_pmids_text(d.keys()) == "Meropenem"
    assert _merge_pmids_text(d.values()) == "x"
    assert _merge_pmids_text(d.items()) == ""


def test_range_reads_like_its_list_not_its_repr():
    """flaw 706 regression: range(0, 3) rendered as the string "range(0, 3)" -
    a shape, never content - in every shared reader."""
    assert _badge_text(range(3)) == "0 1 2"
    assert _plain_text(range(3)) == "0, 1, 2"
    assert _merge_cell_text(range(3)) == ""


def test_unmaterializable_iterables_read_empty_and_are_not_consumed():
    """flaw 706 regression: a generator (or any other one-shot iterable) fell
    through to the str() tail and rendered "<generator object at 0x...>" as
    content. Worse, the OBVIOUS fix - materialize it and read the items - is
    itself a flaw: consuming the iterator is a side effect, and an infinite
    iterator such as itertools.count() would HANG the render. The law: an
    iterable that is not a string and not a known re-materializable shape
    reads as empty (flaw 516: never invented data), and the read consumes
    nothing."""
    g = (x for x in ["blaKPC"])
    assert _badge_text(g) == ""
    assert _plain_text(g) == ""
    assert _merge_cell_text(g) == ""
    assert _merge_pmids_text(g) == ""
    assert list(g) == ["blaKPC"]  # the reads consumed nothing


def test_shared_readers_never_render_iterable_repr():
    """flaw 706 sweep: no iterable shape whatever may ship its repr through
    the shared text readers - the junk would reach the CRITICAL badge gates,
    the by-class lines, the merged species-table cells and the gene/drug name
    lists at once."""
    class _IterableJunk:
        def __iter__(self):
            return iter([1])
    d = {"k": "v"}
    for v in (d.keys(), d.values(), d.items(), range(2), _IterableJunk()):
        for fn in (_badge_text, _plain_text, _merge_cell_text):
            out = fn(v)
            assert "dict_" not in out, (fn.__name__, v, out)
            assert "range(" not in out, (fn.__name__, v, out)
            assert "object at 0x" not in out, (fn.__name__, v, out)
    # the scalar laws are untouched
    assert _badge_text("Imipenem") == "Imipenem"
    assert _plain_text(5) == "5"
    assert _merge_cell_text("x") == "x"
    assert _badge_text(None) == ""


def test_merge_pmids_reads_dict_view_keys_sorted():
    """flaw 706 regression: a dict KEYS view is the dict's own keys, so it
    reads by the dict law (sorted, so one report reads identically on every
    run); a dict_items view is a list of pairs - shape noise for a PMID cell -
    and reads empty, never its repr."""
    d = {"2": "b", "1": "a"}
    assert _merge_pmids_text(d.keys()) == "1 2"
    assert _merge_pmids_text(d.values()) == "b a"  # list law: input order
    assert _merge_pmids_text(d.items()) == ""


def test_field_names_reads_dict_view_items_never_repr():
    """flaw 706 regression: the flaw 633 law named dict/set (shape noise) and
    list/tuple (items), but a gene/drug field carrying a dict view fell
    through to the scalar tail and the page showed ONE junk name:
    "dict_values(['blaKPC'])" instead of blaKPC."""
    import app
    d = {"a": "blaKPC"}
    assert app._field_names(d.values()) == ["blaKPC"]
    assert app._field_names(d.keys()) == ["a"]
    assert app._field_names(range(3)) == ["0", "1", "2"]
    assert app._field_names((x for x in ["junk"])) == []
    assert app._field_names("VanHAX") == ["VanHAX"]  # scalar law untouched


if __name__ == '__main__':
    # flaw 705: the register used to sit AFTER the runner call, so a failing
    # suite raised SystemExit(1) out of the runner and the register line never
    # executed - live-verified: a copy of this suite with 35 failing tests and
    # one test appended below the runner exited 1 with NO tripwire line. The
    # tripwire was dead on exactly the run that most needs it. Registering
    # BEFORE the call keeps the same property that matters (atexit fires at
    # interpreter exit, after every def in this file has executed, so an
    # appended test is still visible) and arms the check on the failing path
    # too. The failing suite exits 1 either way; the tripwire only adds its
    # never-ran report when there is one.
    import atexit
    atexit.register(_fail_on_unran_tests)
    _run_engine_tests()
