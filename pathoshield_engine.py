#!/usr/bin/env python3
"""
PathoShield -- genomic antimicrobial-resistance (AMR) detection engine.

Detection strategy (replaces the v1 prototype):
  Stage A  k-mer seeding (k=15, canonical, NumPy vectorised) finds candidate
           genomic regions for every resistance-gene family in the reference set.
  Stage B  Smith-Waterman local alignment (Bio.Align.PairwiseAligner) of allele
           references against each candidate region calls the exact allele and
           reports true %identity and %coverage.
  Stage C  chromosomal point mutations: wild-type genes (PointFinder) are mapped
           the same way, then annotated resistance codons are read out of the
           query genome and compared with curated resistance amino acids.

Evidence: CGE ResFinder allele database + CGE PointFinder mutation tables.
No training data, no synthetic model: every result carries the database entry,
accession, %identity, %coverage and literature PMIDs behind it.

Research-use screening. Not a clinical diagnostic; confirm with phenotypic AST.
"""

import os, re, functools, math
from collections import defaultdict
from collections.abc import Iterable as _IterableABC, KeysView as _KeysViewABC, ValuesView as _ValuesViewABC, ItemsView as _ItemsViewABC
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

K = 15                       # seed length: with 4^15 codes a random 15-mer matches
                             # a given position ~2/4^15 of the time, so a 5 Mb
                             # genome picks up only a handful of chance seeds
PATHOSHIELD_VERSION = "3.0.0"

MIN_FAMILY_SEEDS = 20        # stage-A trigger
MIN_POINT_SEEDS = 25         # wild-type gene trigger
MIN_IDENTITY = 0.90          # ResFinder convention
MIN_COVERAGE = 0.90
PARTIAL_COVERAGE = 0.60
MIN_REPORT_IDENTITY = 0.70   # below this even a low-confidence line is pure noise
MIN_ALIGNED_BP = 100        # alignments shorter than this are alignment noise, not calls
MIN_HOMOLOGY_BLOCK_BP = 40  # masked re-alignments (no seed cluster vouching for the
                            # locus) count only blocks this long: shorter ones are chain noise
MAX_ALLELE_SHORTLIST = 5     # alleles aligned per candidate region, by seed rank
SPACED_MASK_IGNORE = (6, 9, 12)  # spaced-seed rescue mask: 12 of 15 seed positions kept,
                            # so an allele whose mismatches sit ~10 bp apart (real
                            # divergent-variant spacing) still throws seeds
MASKED_INDEX_MAX_BP = 8_000_000  # the rescue builds a second genome index: genomes larger
                            # than this skip the rescue (memory guard), recorded in stats
STRIDE_SMALL, STRIDE_MEDIUM, STRIDE_LARGE = 2, 5, 10   # seed sampling stride by family size
SEED_CLUSTER_GAP_GENE = 800  # bp gap that splits two seed clusters of one family
SEED_CLUSTER_GAP_POINT = 1000
REGION_FLANK_GENE = 300      # padding around a seed cluster before aligning
REGION_FLANK_POINT = 500
MAX_REGION_BP = 60000        # candidate regions larger than this are skipped
MAX_POS_PER_KMER = 2000      # k-mers lighting up more positions than this are low-complexity noise
STRIDE_SMALL_MAX = 60        # families of this size or smaller sample seeds every STRIDE_SMALL
STRIDE_MEDIUM_MAX = 150      # ... or every STRIDE_MEDIUM up to here, STRIDE_LARGE above
MAX_ALLELES_PER_FAMILY = 60  # cap on a family's alleles entering the alignment shortlist
MAX_CLUSTER_SPAN_FACTOR = 1.5  # a seed cluster much wider than the longest allele is noise
MAX_CLUSTER_SPAN_PAD = 1500  # ... plus this slack in bp
MAX_CLUSTER_COPIES = 8      # most calls one merged seed cluster may yield: IS26-class
                            # arrays carry a few copies of a gene a few hundred bp apart
MIN_POINT_MAP_IDENTITY = 0.80   # accept a wild-type gene mapping at or above this
MIN_POINT_CALL_IDENTITY = 0.95  # mutation readout only from a mapping at or above this
MIN_POINT_CALL_COVERAGE = 0.90  # ... and covering at least this much of the gene
MIN_POINT_CLUSTER_SEEDS = 15    # a cluster below this seed count is never aligned
POINT_WEAK_CLUSTER_FRACTION = 0.3  # secondary clusters must reach this share of the best

POINT_KMER_STRIDE = 3        # wild-type gene seeding samples every 3rd k-mer: enough seeds at
                             # a third of the index cost for full-gene alignment
POINT_SPAN_FACTOR, POINT_SPAN_PAD = 2.5, 2000          # max cluster span for a wild-type gene
# a wide merged cluster whose seeds are DENSE is a real amplified copy array
# (direct tandem repeats), not noise: seed density separates the two. Direct
# tandem copies sit closer together than the within-copy seed stride, so no
# gap-based split can separate them and the cluster span stays over the limit.
POINT_TANDEM_MIN_DENSITY = 0.15   # seeds per bp across the cluster
POINT_TANDEM_MIN_SEEDS = 30
ALLELE_TANDEM_MIN_DENSITY = 0.40  # allele seeding runs at stride 1: ~1 seed/bp
ALLELE_TANDEM_MIN_SEEDS = 30
_AA_LETTERS = set("ACDEFGHIKLMNPQRSTVWY")
_NUC_BASES = ("A", "C", "G", "T")
_CALL_TIER = {"detected": 2, "partial": 1, "low-confidence": 0}

def _hit_rank(h):
    """Sort rank for dedupe and for the final report order: higher tuple wins,
    which means better call tier first, then higher identity, then higher
    coverage. Callers compare with > so a strictly better call replaces an
    earlier one and equal calls keep their first position. flaw 517: a row
    missing a ranking field reads as the lowest tier and no numbers, and a
    non-numeric field reads as 0, so one odd row cannot crash the sort.
    flaw 534: a row that is not a dict at all (a bool, a list, a tuple) has
    no ranking fields to read, so it ranks at the lowest tier too, instead
    of an AttributeError on .get."""
    if not isinstance(h, dict):
        return (0, 0.0, 0.0)
    # flaw 636: an int beyond float range raised OverflowError past the
    # (TypeError, ValueError) catch - the exact crash flaw 517's "one odd
    # row cannot crash the sort" promise rules out; a number too big to be
    # a float reads as the 0.0 lowest tier like any other non-number
    # flaw 564: a bool is not a number either - the `or 0` idiom read a True
    # identity as float(True) == 1.0, so a True field outranked a real 0.9
    # call; a bool reads as the lowest tier like any other non-number.
    # flaw 577: a non-finite read is not a number either - "nan" parses but
    # every nan comparison is False, so a nan rank poisoned the rank sort's
    # tuple comparisons and made the report order nondeterministic, and
    # float("inf") outranked a real 99.9 call (a fabricated confident
    # ranking). A non-finite read reads as the 0.0 lowest tier.
    try:
        v = h.get("identity_pct")
        ident = 0.0 if isinstance(v, bool) else float(v or 0)
        if not math.isfinite(ident):
            ident = 0.0
    except (TypeError, ValueError, OverflowError):
        ident = 0.0
    try:
        v = h.get("coverage_pct")
        cov = 0.0 if isinstance(v, bool) else float(v or 0)
        if not math.isfinite(cov):
            cov = 0.0
    except (TypeError, ValueError, OverflowError):
        cov = 0.0
    return (_CALL_TIER.get(h.get("call"), 0), ident, cov)
# flaw 657: the zero-width/invisible chars (U+200B U+200C U+200D U+2060
# U+FEFF) ride inside gene names and required-gene cells the same way they
# rode inside gene-badge text (flaw 655) and drug names (flaw 656); the
# whitespace strip `re.sub(r"\s+", "", ...)` never touches them because
# they are not Unicode whitespace. Both sides of the companion-gene gate
# read through this table.
_ZW_TRANSLATE = {ord(c): None for c in "\u200b\u200c\u200d\u2060\ufeff"}


def _required_gene_satisfied(required, fired_names, known_fams, refdb):
    """flaw 471: the phenotypes table's Required_gene column makes a row's
    resistance claim CONDITIONAL on a companion gene: the shipped mef(C)/
    mph(G) rows require each other, and the NarA/NarB rows say it in their
    own Notes ('only causes resistance if both ... subunits are present').
    The scan ignored the column entirely, so a genome carrying ONE NarAB
    subunit fired the full 'Narasin, Salinomycin, Maduramicin' call the
    shipped table itself conditions on the partner gene - the same flaw
    shape the mutation tables' Required column had (flaw 467).
    A token is met when a FIRED call's gene or full allele name matches it
    (spaces ignored: the shipped table writes 'mef(C )'). A token whose
    family part names no gene in the database ('Chromosomal' is a location
    note, not a gene) is not checkable and counts as met."""
    # flaw 520: a non-string required value reads as text (the flaw 511 rule
    # for _required_satisfied, which this twin had not received yet), a
    # fired-names list in a non-list shape reads as no fired calls (the flaw
    # 512 rule), and a known-families lookup in a non-container shape reads
    # as unknown, which degrades to the not-checkable gate (True), never to
    # a crash of the fixpoint
    # flaw 648: the required cell reads through the flaw 598 cell reader,
    # not bare str(): bytes rendered "b'mef(C) mph(G)'" and a container
    # rendered "['mef(C) mph(G)']" as the token, and a junk token's family
    # parses to the junk itself, which never matches known_fams, so the
    # gate degraded to "not checkable" and the row's resistance call FIRED
    # WITHOUT the companion gene the shipped table conditions it on. A
    # container is not a readable cell (no text, the claim stays
    # unconditional); bytes carrying text decode as text and the gate now
    # actually CHECKS the companion.
    required = _merge_cell_text(required)
    if isinstance(required, str):
        required = required.translate(_ZW_TRANSLATE)
    tok = re.sub(r"\s+", "", required)
    if not tok:
        return True
    try:
        fam = refdb.parse_allele_name(tok)[0]
    except Exception:
        fam = tok
    if fam and fam.lower() in (known_fams
                               if isinstance(known_fams, (set, frozenset, dict, list, tuple))
                               else set()):
        # flaw 496: the old line compared the token against the fired names
        # EXACTLY, byte for byte, and the shipped table writes the companion
        # as one specific record (the NarA/NarB rows cite NarA_1_MN590304).
        # A genome carrying a DIFFERENT allele of the same gene fired no
        # exact match, so the conditional call was dropped though the
        # companion gene is present: the requirement is the gene, not that
        # one accession. Two corrections:
        #   - the fired gate is case-insensitive end to end (the family
        #     check above already is; the exact compare was not, so a
        #     rebuilt table writing "NARA_1_..." failed against the
        #     canonical "NarA_1_..." call and silently dropped the row);
        #   - when the exact token is absent, ANY fired allele whose
        #     family parses to the token's family satisfies the gate.
        if not isinstance(fired_names, (list, tuple, set, frozenset)):
            fired_names = []
        fired_norm = {re.sub(r"\s+", "", n.translate(_ZW_TRANSLATE)).lower()
                      for n in fired_names
                      if isinstance(n, str)}
        if tok.lower() in fired_norm:
            return True
        fam_l = fam.lower()
        for n in fired_names:
            if not isinstance(n, str):
                continue
            n2 = re.sub(r"\s+", "", n.translate(_ZW_TRANSLATE))
            try:
                pf = refdb.parse_allele_name(n2)[0]
            except Exception:
                pf = n2
            if pf and pf.lower() == fam_l:
                return True
        return False
    return True


def _dedupe_family_key(h):
    # flaw 569-B: the same-family merge needs a USABLE family string. A row
    # missing gene_family (or carrying junk there) read as "same family"
    # against every other such row (None == None, 7 == 7), so two co-located
    # DIFFERENT genes whose rows both lacked the field merged into one call
    # and the second vanished - the exact loss the >=50% cross-family rule
    # exists to prevent. Missing families fall back to the gene name, so a
    # same-gene duplicate still merges; genes unknown or different fall
    # through to the overlap rule. Returns None when neither is usable: that
    # row asserts no family and merges with nothing.
    fam = h.get("gene_family") if isinstance(h, dict) else None
    if isinstance(fam, str) and fam:
        return ("fam", fam)
    gene = h.get("gene") if isinstance(h, dict) else None
    if isinstance(gene, str) and gene:
        return ("gene", gene)
    return None


def _usable_locus_coord(v):
    """flaw 647: the locus-coordinate gate. flaw 569-B's gate accepted every
    int and float (bools excluded), but a float coordinate can be NaN or
    infinity, and the overlap math on a non-finite coordinate is ORDER-
    DEPENDENT: min(nan, 5) is nan but min(5, nan) is 5, so a damaged row
    carrying NaN coordinates swallowed a real different-family call with a
    phantom overlap when it sorted first and survived untouched when it
    sorted second - the outcome _dedupe_loci's docstring promises is
    independent of input order. A coordinate that is not a real finite
    number names no locus: the row carries no usable locus, overlaps
    nothing, and survives (the flaw 517 law). A huge int whose float()
    conversion overflows reads as no usable locus too (OverflowError
    caught)."""
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return False
    try:
        return bool(math.isfinite(v))
    except (OverflowError, ValueError):
        return False


def _dedupe_loci(hits):
    """Keep the best call per genomic locus. Same gene family merges on any
    overlap; different families must overlap >=50% of the shorter span
    (co-located distinct genes in integrons/transposons must both survive).
    Returns (kept, loci_deduped).

    Hits are considered strictly best-first (rank, then input order for ties):
    a hit survives unless it overlaps a hit that itself survives. The old
    input-order walk could kill a hit against a kept call that LATER died (a
    stronger neighbour replaced it) and never resurrected the swallowed hit,
    so a real second-locus call vanished from the report because a doomed
    neighbour shadowed it. Best-first makes the outcome independent of input
    order and every surviving locus keeps its own best call."""
    # flaw 516: a locus list in a non-list shape (None, a bare value a
    # consumer wrote when it recorded nothing) reads as no loci, the same rule
    # flaw 512 applied to interpret's buckets, instead of a raw len() crash;
    # a row that is not a dict carries no locus and no call, so it asserts
    # nothing and is dropped rather than crashing _hit_rank (the same law
    # flaw 515 applied to interpret's bucket rows)
    if not isinstance(hits, (list, tuple)):
        hits = []
    hits = [h for h in hits if isinstance(h, dict)]
    # descending rank, ascending input index on ties ("equal calls keep their
    # first position"): tuple negation is element-wise, never unary-minus
    order = sorted(range(len(hits)),
                   key=lambda i: tuple(-v for v in _hit_rank(hits[i])) + (i,))
    kept = []
    loci_deduped = 0
    for i in order:
        h = hits[i]
        shadowed = False
        # flaw 517: a row missing a locus field carries no usable locus, so it
        # overlaps nothing and survives instead of crashing the overlap math
        h_contig = h.get("contig")
        h_s, h_e = h.get("start"), h.get("end")
        # flaw 569-B: a bool is an int to isinstance, so True read as
        # coordinate 1 and False as 0; exclude it like every other locus
        # reader (flaw 551's law). And an inverted span (start > end a
        # damaged row carries) still names one stretch of bases: the overlap
        # math reads it sorted, min..max, so a same-family duplicate is
        # deduped instead of surviving as a second call.
        h_num = (_usable_locus_coord(h_s) and _usable_locus_coord(h_e))
        if h_num and h_s > h_e:
            h_s, h_e = h_e, h_s
        h_fam = _dedupe_family_key(h)
        h_locus = h_num
        for k in kept:
            if k.get("contig") != h_contig:
                continue
            k_s, k_e = k.get("start"), k.get("end")
            k_num = (_usable_locus_coord(k_s) and _usable_locus_coord(k_e))
            if not h_locus or not k_num:
                continue
            if k_s > k_e:
                k_s, k_e = k_e, k_s
            ov = min(h_e, k_e) - max(h_s, k_s)
            if ov <= 0:
                continue
            shorter = min(h_e - h_s, k_e - k_s)
            k_fam = _dedupe_family_key(k)
            if ((h_fam is not None and h_fam == k_fam)
                    or (shorter and ov >= 0.5 * shorter)):
                shadowed = True   # an already-surviving call owns this locus
                break
        if shadowed:
            loci_deduped += 1
        else:
            kept.append(h)
    return kept, loci_deduped

# Full IUPAC complement: A<->T, C<->G, U->A, R<->Y, K<->M, W->W, S->S,
# V<->B, H<->D, N->N. The old table mapped only ACGT+N, so revcomp left
# R/Y/B/D/H/K/M/S/V/W untouched, which is not the complement and could
# misalign minus-strand matches on ambiguity-coded input.
_ACGT_BYTES = np.frombuffer(b"ACGT", dtype=np.uint8)  # unambiguous bases only (flaw 470)

REVCMP = str.maketrans("ACGTUacgtuMRWSYKVHDBmrwsykvhdb",
                       "TGCAAtgcaaKYWSRMBDHVkywsrmbdhv")

def revcomp(s):
    """Reverse complement. flaw 521: a non-string input (None, a number, a
    consumer-supplied value where a sequence belongs) reads as an empty
    sequence, the same rule flaw 514 applied to read_fasta, instead of an
    AttributeError on .translate."""
    if not isinstance(s, str):
        return ""
    return s.translate(REVCMP)[::-1]

def _rc_cached(seq):
    """revcomp with a cache: re-alignment keeps asking for the same allele's reverse complement."""
    # flaw 532: the lru_cache hashes its argument before revcomp's own guard
    # can run, so an unhashable value (a list, a dict) crashed on the cache
    # wrapper itself. A non-string reads as an empty reverse complement
    # without ever touching the cache, which is what revcomp answers for it
    # anyway; only real strings reach the cached helper.
    if not isinstance(seq, str):
        return ""
    return _rc_cached_str(seq)

@functools.lru_cache(maxsize=4096)
def _rc_cached_str(seq):
    return revcomp(seq)

# gaps (FASTA "-" and the legacy "." filler) are removed, digits are formatting
# junk and vanish, "*" vanishes, U folds to T, and anything left that is not
# an IUPAC nucleotide code becomes N. IUPAC ambiguity codes are KEPT (R, Y, ...)
# so revcomp can complement them; k-mer packing treats them as seed breakers.
_STRIP_TABLE = str.maketrans({c: None for c in "-.*" + "0123456789"}
                             | {ord("U"): "T", ord("u"): "T"})
_NOT_IUPAC = re.compile(r"[^ACGTUacgtuMRWSYKVHDBNmrwsykvhdbn]")

# ----------------------------------------------------------------------------- 
# FASTA I/O
# -----------------------------------------------------------------------------
def _reject_lost_orphan(orphan):
    """Sequence data sitting BEFORE the first '>' header line has no record to
    belong to and was silently dropped. For a junk metadata line that is the
    right tolerance, but a paste that lost its first header line loses real
    sequence: its leading contig silently shrinks, which can flip a screen
    from "resistance found" to "none found". Real DNA is almost pure ACGT
    (IUPAC codes are rare), so junk lines - which survive translation as
    mostly Ns - never trip the guard, while a big orphan block raises.

    flaw 501: the raise threshold used to sit at 500 bp, so a SHORTER pure-ACGT
    orphan block (a primer block, a small insert, a lost 400 bp header line)
    was still swallowed whole with no note anywhere - the report said nothing
    about sequence it never screened. The threshold is now 200 bp: junk prose
    still cannot pass the purity test, so nothing that was tolerated as junk
    starts raising, while real DNA at orphan scale does. Below that threshold
    a pure-ACGT orphan is still dropped, and read_fasta records it in the
    cleanup notes (orphan_bp_dropped) so the report can say so honestly.

    Returns the number of bp dropped as LOOKING like real DNA (0 for junk
    prose or empty), so the caller can note it without re-testing purity."""
    # flaw 531: an orphan block that is not a list/tuple of lines is not
    # sequence data and drops as nothing (0 bp), never a TypeError on the join;
    # non-string lines inside a real list are skipped the same way junk prose is
    if not isinstance(orphan, (list, tuple)):
        return 0
    seq = "".join(s for s in orphan if isinstance(s, str))
    if not seq:
        return 0
    acgt = sum(seq.count(c) for c in "ACGT")
    non_n = len(seq) - seq.count("N")
    looks_like_dna = bool(non_n) and acgt / non_n >= 0.9
    if looks_like_dna and len(seq) >= 200:
        raise ValueError(
            f"The input has {len(seq):,} bp of sequence BEFORE the first '>' FASTA "
            "header line, so it belongs to no record and would be screened as "
            "nothing. Add a '>' header line above it (like >contig_1), or delete "
            "that leading block if it is not your sequence.")
    return len(seq) if looks_like_dna else 0


def read_fasta(path_or_text, is_path=True, notes=None):
    """Return list of (contig_name, sequence_upper).

    Guards (added in 2.1, extended in 2.2): FASTQ input is rejected loudly; ALL
    whitespace inside sequence lines is removed (it used to silently become N
    bases); contig names are made unique so two ">contig_1" headers can never
    collide; empty records (header with no sequence) are dropped; UTF-8 BOM is
    stripped; file reads are pinned to UTF-8 with replacement for bad bytes;
    old-style ";" FASTA comment lines are skipped; gap characters ("-" and the
    legacy ".") and digits are removed rather than turned into Ns, U folds to T,
    and IUPAC ambiguity codes (R, Y, K, M, ...) are preserved for correct
    reverse-complement handling. An empty record no longer consumes a unique
    name slot, so a dropped blank header cannot force a rename on a real record.

    notes (optional dict, flaw 449): when a dict is passed, it is filled with an
    honest count of the characters this cleanup REMOVED from inside sequence
    lines: gap_chars_removed ('-', '.', '*'), digits_removed, spaces_removed,
    records_affected (how many committed records carried any) and total_removed.
    flaw 501 adds orphan_bp_dropped: pure-ACGT sequence found before the first
    '>' header line that was too short to raise and so was NOT screened.
    Removal shifts every reported coordinate after a removed character relative
    to the caller's original file, so the report must say so; without a dict the
    behaviour is byte-identical to before and nothing is counted.
    """
    # flaw 565: a caller whose path slot holds something that is not a path
    # (None, a number, a container) used to crash on open() with a raw
    # TypeError instead of the honest missing-input error this reader already
    # raises for FASTQ input; and a notes argument that is neither None nor a
    # dict (a list, a string) crashed when the cleanup counters were written
    # into it. A non-path reads as the honest error, a non-dict notes reads as
    # no notes: counting goes nowhere instead of crashing the read.
    if notes is not None and not isinstance(notes, dict):
        notes = None
    if is_path:
        if not isinstance(path_or_text, str):
            raise ValueError(
                "read_fasta was asked to read a FILE but received "
                f"{type(path_or_text).__name__} instead of a file path."
            )
        with open(path_or_text, "r", encoding="utf-8", errors="replace") as fh:
            raw = fh.read()
    else:
        # flaw 514: a non-string text argument (a consumer that recorded
        # nothing, a number, a container) must not crash the reader; a falsy
        # value reads as no text, a truthy one as its text, the same rule the
        # render helpers apply to row fields (flaw 513)
        if not isinstance(path_or_text, str):
            # flaw 628: bytes used to be str()-ed into their repr here
            # ("b'>plasmid_1\\nATG...'"), which glued a b' prefix before the
            # first header and left every newline escaped, so an honest,
            # valid bytes FASTA read as one orphan bp blob with no header and
            # came back as zero contigs - a real sequence silently
            # discarded. A bytes argument now decodes to real text with the
            # same errors="replace" policy file reads already use; every
            # other non-string shape keeps the flaw 514 behaviour.
            if isinstance(path_or_text, (bytes, bytearray)):
                raw = bytes(path_or_text).decode("utf-8", errors="replace")
            else:
                raw = str(path_or_text) if path_or_text else ""
        else:
            raw = path_or_text
    if raw.startswith("\ufeff"):
        raw = raw.lstrip("\ufeff")        # Windows/Excel BOM before the first header
    # flaw 686: the FASTQ-detection check reads through the invisible-char
    # law (the same law the ';'/'>' line checks follow since flaw 685): a
    # zero-width char riding before the '@' ('\u200b@read1') missed the
    # check, so a FASTQ file read as garbage FASTA - one corrupted record -
    # instead of the honest "this looks like FASTQ" error.
    if raw.translate(_ZW_TRANSLATE).lstrip().startswith("@"):
        raise ValueError("This looks like FASTQ (reads with quality scores), not FASTA. "
                         "PathoShield needs an assembled genome or plasmid: a FASTA file "
                         "with '>' header lines.")
    contigs, name, chunks = [], None, []
    orphan = []   # sequence lines seen before the first '>' header
    used_names, dup_counter = set(), {}
    renamed_names = set()   # flaw 698: names this read gave to duplicate records
    _n_gaps = _n_digits = _n_spaces = 0   # flaw 449 cleanup counters
    _rec_removed = 0
    _records_affected = 0
    _n_unknown = 0                        # flaw 499 junk-becomes-N counters
    _rec_unknown = False
    _records_unknown = 0
    _n_invisible = 0                      # flaw 658 invisible-char deletion counters
    _orphan_bp_dropped = 0                # flaw 501: DNA-like orphan bp dropped silently
    for raw_line in raw.splitlines():
        line = "".join(raw_line.split())      # strip ALL whitespace, internal included
        if not line:
            continue
        # flaw 685: the line-type checks read through the invisible-char law
        # (the same law the header names have followed since flaw 670): a
        # zero-width char riding BEFORE the header marker ('\u200b>gyrA')
        # made the line fail BOTH checks, so the header text fell into the
        # sequence-assembly path: the previous record's sequence absorbed the
        # '>' and the header's name, and the new record never started (two
        # records merged into one corrupted sequence).
        line_t = line.translate(_ZW_TRANSLATE)
        if line_t.startswith(";"):
            continue                          # old-style FASTA comment lines
        if line_t.startswith(">"):
            # flush the previous record first; only a record that actually has a
            # sequence commits its name, so an empty record never burns the
            # clean base name for the record that follows it
            if name is not None and chunks:
                seq = "".join(chunks)
                # a record whose lines were only digits/gap chars joins to an
                # empty string: it is an empty record and must not be committed
                # (or it would burn its clean base name and pollute the counts)
                if seq:
                    contigs.append((name, seq))
                    used_names.add(name)
                    if name in renamed_names and notes is not None:
                        # flaw 698: this record is a same-named duplicate the reader
                        # renamed (the genome contract: two contigs may share a name).
                        # Callers that key records by name - the database builders -
                        # need the tell, because a renamed twin is the SAME allele
                        # wearing a label no phenotype row carries.
                        notes.setdefault("duplicates_renamed", []).append(name)
                    if _rec_removed:
                        _records_affected += 1
                _rec_removed = 0
            # parse the ORIGINAL header line: the whitespace-stripped copy has
            # the id and its free-text description glued together, so
            # ">contig_1 Escherichia coli plasmid" used to become the contig
            # name "contig_1Escherichiacoliplasmid" in every report
            # an indented header ("  >contig_1 ...") is not standard FASTA
            # but shows up in pasted and round-tripped files; parsing the raw
            # line after the first byte let the ">" ride along (hdr[0] became
            # ">contig_1", or bare ">" for an indented empty header). Strip
            # the line first so the id is parsed from after the >.
            _orphan_bp_dropped += _reject_lost_orphan(orphan)
            orphan = []
            # flaw 685: the header id is parsed from the line with the
            # invisible chars stripped FIRST: a zero-width char before the
            # '>' used to survive the [1:] slice and ride along in the name
            # ('>gyrA_1_X1'), the same indented-header shape the comment
            # below already guards for whitespace.
            hdr = raw_line.translate(_ZW_TRANSLATE).strip()[1:].split()
            # flaw 670: the contig/reference HEADER name reads through the
            # invisible-char law (the same law the sequence lines have
            # followed since flaw 658): 'contig_1\u200b' used to key the
            # uniqueness set as a DIFFERENT name, so the same contig escaped
            # its duplicate rename, and a ZW inside a reference allele header
            # ('gyrA_1_NC_000913\u200b') missed the allele-resolved
            # accession match so the mutation read against the wrong
            # allele's wild type.
            base = (hdr[0] if hdr else f"contig_{len(contigs) + 1}").translate(_ZW_TRANSLATE)
            if base in used_names:
                # O(1) amortized duplicate naming: the old while-loop scanned
                # from 2 for every duplicate, quadratic across a file of
                # thousands of same-named contigs
                n = dup_counter.get(base, 1) + 1
                while f"{base}.{n}" in used_names:
                    n += 1
                dup_counter[base] = n
                name = f"{base}.{n}"
                renamed_names.add(name)   # flaw 698: a duplicate's rename, for callers that key by name
            else:
                name = base
            chunks = []
        else:
            # flaw 658: the invisible chars (U+200B U+200C U+200D U+2060 U+FEFF)
            # ride inside pasted sequence lines the way they ride inside gene
            # names (flaw 655), drug names (flaw 656) and Required_gene cells
            # (flaw 657). `raw_line.split()` does not touch them (they are not
            # Unicode whitespace), so they fell through to the flaw 499
            # junk-becomes-N rule and each one became a BOGUS N BASE: the
            # sequence grew a fake unknown base at the paste scar, its length
            # inflated, and downstream alignments and coordinates shifted for
            # a character that was never data. They are deleted here, the same
            # law whitespace already obeys, and counted honestly.
            _n_inv = len(line) - len(line.translate(_ZW_TRANSLATE))
            if _n_inv:
                line = line.translate(_ZW_TRANSLATE)
            if notes is not None:
                _ws = len(raw_line) - len(line) - _n_inv
                _gone = len(line) - len(line.translate(_STRIP_TABLE))
                if _ws or _gone:
                    _n_spaces += _ws
                    _g = line.count("-") + line.count(".") + line.count("*")
                    _n_gaps += _g
                    _n_digits += _gone - _g
                    _rec_removed += _ws + _gone
                if _n_inv:
                    _n_invisible += _n_inv
                    _rec_removed += _n_inv
            text = line.upper().translate(_STRIP_TABLE)
            cleaned = _NOT_IUPAC.sub("N", text)
            if notes is not None:
                # flaw 499: a character that is not an IUPAC nucleotide code
                # (binary junk from a corrupt download, the UTF-8 replacement
                # character from a wrongly-decoded file, control characters)
                # used to fold into N SILENTLY. Unlike gap/digit removal it
                # does not shift coordinates (the character is replaced, not
                # deleted), but it still rewrites the sample: N breaks k-mer
                # seeds and reads as unknown in every alignment, so a file
                # that carried megabytes of junk became a wall of Ns and the
                # report said nothing about why the screen came back quiet.
                # Count the replacements honestly.
                _junk = len(text) - len(_NOT_IUPAC.sub("", text))
                if _junk:
                    _n_unknown += _junk
                    _rec_unknown = True
            if name is None:
                orphan.append(cleaned)   # no record to belong to yet
            else:
                chunks.append(cleaned)
    if name is not None and chunks:
        seq = "".join(chunks)
        if seq:               # same digit/gap-only rule as the mid-loop flush
            contigs.append((name, seq))
            used_names.add(name)
            if name in renamed_names and notes is not None:
                # flaw 698: the EOF flush reports a committed rename the same way
                # the mid-loop flush does - the last record in a file commits
                # here, so a duplicate sitting last used to load as a renamed
                # twin no caller could spot.
                notes.setdefault("duplicates_renamed", []).append(name)
            if _rec_removed:
                _records_affected += 1
            if _rec_unknown:
                _records_unknown += 1
            _rec_unknown = False
    _orphan_bp_dropped += _reject_lost_orphan(orphan)
    if notes is not None:
        notes["gap_chars_removed"] = _n_gaps
        notes["digits_removed"] = _n_digits
        notes["spaces_removed"] = _n_spaces
        notes["records_affected"] = _records_affected
        notes["total_removed"] = _n_gaps + _n_digits + _n_spaces + _n_invisible
        notes["unknown_chars_replaced"] = _n_unknown
        notes["records_with_unknown"] = _records_unknown
        # flaw 658: the invisible chars deleted from sequence lines, counted
        # the way gap/digit/space removal is (they DELETE, so coordinates
        # shift); records_affected already counts them via _rec_removed
        notes["invisible_chars_removed"] = _n_invisible
        # flaw 501: pure-ACGT orphan bp too short to raise (under 200 bp)
        # was dropped without any record; count it so the report can say so
        notes["orphan_bp_dropped"] = _orphan_bp_dropped
    return contigs

def write_fasta(path, records, width=70):
    """Write records as a wrapped FASTA file (default 70 columns)."""
    if not isinstance(width, int) or width < 1:
        raise ValueError(f"write_fasta width must be a positive integer, got {width!r}")
    # flaw 533: a path that is not a non-empty string is nowhere to write, so
    # nothing is written and no file appears, instead of FileNotFoundError on
    # '' or a TypeError deep inside open; a real filesystem error on a real
    # path still raises to the caller
    if not isinstance(path, str) or not path:
        return
    # flaw 619: a records value in a non-list shape, a record that is not a
    # (name, seq) pair, or a name/sequence that is not text reads as skipped
    # (the flaw 516 law for containers, flaw 542's for values): the file is
    # written with the records that ARE well-formed instead of a TypeError
    # killing the caller's whole write step mid-way
    if isinstance(records, (str, bytes, bytearray, dict)) or not hasattr(records, "__iter__"):
        return
    with open(path, "w", encoding="utf-8") as fh:
        for record in records:
            if not isinstance(record, (list, tuple)) or len(record) != 2:
                continue
            name, seq = record
            if isinstance(name, (bytes, bytearray)):
                name = name.decode("utf-8", "replace")
            if isinstance(seq, (bytes, bytearray)):
                seq = seq.decode("utf-8", "replace")
            if not isinstance(name, str) or not isinstance(seq, str) or not seq:
                continue
            # flaw 651: a name is ONE line. A record whose name carries an
            # embedded newline ("chr1\nv2") was written as TWO physical
            # lines, so the header broke apart on the roundtrip: read_fasta
            # took "v2" for a sequence line and folded it into the bases
            # (the name lost its tail, the sequence gained "V2" and the
            # alignment stage then saw a mutated contig that never existed),
            # and a CR smuggled a second name into one header line the same
            # way. An EMPTY name is a name that is nowhere (the flaw 533
            # law): the bare ">" header roundtrips as an anonymous record
            # whose real name the writer silently dropped. A record whose
            # name is not one clean non-empty line reads as skipped (the
            # flaw 619 law for this writer), keeping every well-formed
            # record; real FASTA names with spaces stay untouched.
            if not name or "\n" in name or "\r" in name:
                continue
            # flaw 654: a ">" in the sequence smuggles a header line into the
            # written file ("AT\n>GC" was written with a bare ">GC" line in
            # the middle of c1's bases), so every FASTA reader downstream
            # broke c1 after "AT" and took GC for a header of a nameless
            # record: the bases after the smuggle were LOST from the written
            # file, not just from our own roundtrip. A ">" belongs in a
            # header, never in sequence text; a record whose sequence
            # carries one reads as skipped (the flaw 619 law for this
            # writer), keeping every well-formed record.
            if ">" in seq:
                continue
            fh.write(">" + name + "\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")

# -----------------------------------------------------------------------------
# Reference database loading
# -----------------------------------------------------------------------------
def _gene_from_accession(acc):
    """flaw 687: the row's gene derives from its Gene_accession. A normal
    allele accession splits at the first underscore (gyrA_1_X1 -> gyrA); an
    accession that IS a promoter stem ('katG_promoter_size-36bp', hyphen or
    underscore spelling) keeps the full spelling, so the row can match the
    stem the loader keys the promoter wild type under. The hyphen spelling
    survived the old split because it carries no underscore; the underscore
    spelling derived gene 'katG' and every promoter row died in
    pf_rows_without_wt with its wild type unloaded."""
    # flaw 697: the reader reads through the invisible-char law (the same
    # family the gene cells (655), drug names (656), headers (659) and the
    # class splitter (696) follow). A zero-width char riding in an accession
    # broke BOTH reads: the anchored promoter regex never matched
    # ('katG_promoter_size-36bp\u200b' fails the \d+bp$ anchor), so the stem
    # spelled itself away and the row's promoter wild type never loaded; and
    # the plain split filed 'gyrA\u200b' as a gene that can never join the
    # clean 'gyrA' the wild-type tables key under. The loaders translate the
    # cells they hand this reader at their source; this cleans the reader a
    # direct consumer hands raw paste to.
    # flaw 709: a BYTES accession fell through the str gate and read as NO
    # gene at all - the same content-vs-shape hole the flaw 595 law closed
    # everywhere else (the badge check decodes b"blaKPC", the codon key
    # decodes b"83"): a Gene_accession cell carrying bytes lost its gene
    # entirely, the row died in pf_rows_without_wt with its wild type never
    # unloaded, and a real published resistance call silently never fired.
    # Bytes carrying text are a readable accession: they decode as text (the
    # flaw 595 law, never the repr), then read like any string.
    if isinstance(acc, (bytes, bytearray)):
        acc = acc.decode("utf-8", "replace")
    _acc = acc.translate(_ZW_TRANSLATE).lstrip("#") if isinstance(acc, str) else ""
    if not _acc:
        return ""
    if re.search(r"[-_]promoter[-_]size-\d+bp$", _acc):
        return _acc
    return _acc.split("_")[0]


class ReferenceDB:
    """ResFinder alleles (+ phenotypes) and PointFinder wild-type/mutation data.

    include_classes (optional) restricts the ResFinder .fsa files loaded to a
    set of drug-class names and rejects unknown ones; pointfinder_species
    (optional) selects which PointFinder species tables load."""

    def __init__(self, refdb_dir="refdb", pfdb_dir="pfdb",
                 include_classes=None, pointfinder_species=None):
        self.alleles = []          # dicts: name, family, gene, accession, seq, cls, pheno
        self.phenotypes = {}       # allele name -> {class, phenotype, mechanism, pmids}
        self._load_resfinder(refdb_dir, include_classes)
        self.species_tables = {}   # species -> {gene -> wt seq}
        self.mutation_tables = {}  # species -> list of mutation dicts
        if pointfinder_species:
            self._load_pointfinder(pfdb_dir, pointfinder_species)
        # flaw 476: parse_allele_name's variant strip (blaOXA-368 -> blaOXA,
        # mcr-1.1 -> mcr-1) also fires on a gene whose OWN NAME ends in
        # hyphen-digits, and the shipped database names two such genes with
        # BOTH styles: the undotted mcr-8_1 and mcr-10_1 alleles fell into
        # family "mcr" while their dotted siblings (mcr-8.2..5, mcr-10.2..5)
        # filed under "mcr-8" / "mcr-10". One gene's alleles were split across
        # two family buckets, so the family seed-density shortlist and the
        # same-family locus merge treated one gene as two families - and the
        # "mcr" bucket mixed two DIFFERENT genes (mcr-8, mcr-10 are ~80%
        # homologues) under the same-family any-overlap merge rule instead of
        # the cross-family 50% overlap rule. Evidence that the hyphen-number
        # is part of the gene name: the database itself ships dotted variants
        # of the full hyphenated name. Everything else keeps its bucket:
        # ARR/cepA/aac(6')/tet(O/W) have no dotted variants of their hyphenated
        # names, so they stay collapsed the way they shipped.
        dotted_roots = set()
        for a in self.alleles:
            g = a["gene"]
            if "." in g:
                dotted_roots.add(re.sub(r"\.\d+$", "", g))
        remapped = 0
        for a in self.alleles:
            g = a["gene"]
            if "." not in g and g in dotted_roots and a["family"] != g:
                a["family"] = g
                remapped += 1
        # family -> list of allele indices
        self.family_index = defaultdict(list)
        for i, a in enumerate(self.alleles):
            self.family_index[a["family"]].append(i)

    @staticmethod
    def parse_allele_name(header):
        """ResFinder header: gene_alleleNo_accession, e.g. mcr-1.1_1_KP347127.
        Returns (family, gene, accession): family is the gene WITHOUT its trailing
        allele number (mcr-1.1 -> mcr-1, blaCTX-M-15 -> blaCTX-M); gene keeps it.
        RefSeqGene accessions carry their own underscore (blaOXA-252_1_NG_050608):
        the old 3-part rule filed the gene as "blaOXA-252_1_NG" with accession
        "050608", which shredded 68 shipped records into bogus one-allele
        families (breaking the family's seed-density ranking and the same-family
        locus merge) and printed a wrong gene name in every report."""
        # flaw 568-B: a header that is not a string (None or a number from a
        # consumer that read an empty row) crashed with a raw AttributeError
        # on .split; it reads as no allele name instead. And stray whitespace
        # around the header or its parts ('  gyrA _ 1 _ S83L  ') used to file
        # a padded family ('  gyrA ') that never joined the clean family
        # 'gyrA': the seed-density ranking splits, the same-family locus merge
        # splits, and the phenotype lookup (which strips, flaw 677-side) never
        # matches the padded name, so the allele reads as phenotype-less and a
        # full load can falsely raise the flaw-445 stranded-families error.
        # Strip the header and each part once here, so the padded name parses
        # exactly like the clean one.
        if not isinstance(header, str):
            return "", "", ""
        # flaw 659: the invisible chars (U+200B U+200C U+200D U+2060 U+FEFF)
        # ride inside database headers and phenotype keys the same way they
        # ride inside gene cells (flaw 655), drug names (flaw 656) and
        # Required_gene cells (flaw 657). Left in, the family key carried them
        # ('vanb\u200b_1_X' filed family 'vanb\u200b'), so the known-family
        # set and the phenotype lookup split from every clean token: the
        # companion-gene gate degraded to not-checkable and the row's claim
        # fired with no companion check. They are deleted at the single
        # entry, so every family/gene/accession key this builder makes parses
        # exactly like the clean header.
        header = header.translate(_ZW_TRANSLATE)
        header = header.strip()      # flaw 568-B strip stays: spaces are still names
        if not header:               # an all-whitespace (or invisible) header names no allele
            return "", "", ""
        parts = [p.strip() for p in header.split("_")]
        # flaw 466: the underscored-accession rule demanded an ALL-DIGIT body,
        # so it caught the legacy NG_050608 style but missed every RefSeq WGS
        # accession whose body is letters-then-digits (NZ_LWGP01000001): those
        # fell into the plain 3-part rule, which glued the allele number into
        # the gene ("blaZ_38"), shredded 36 shipped records into bogus
        # one-allele families that no longer joined their real family (breaking
        # the family seed-ranking and the same-family locus merge), and DROPPED
        # the "NZ" database prefix from the printed accession, so the
        # identifier shown was not the record's real accession.
        _acc_body = (re.fullmatch(r"[A-Za-z0-9.: -]*\d[A-Za-z0-9.: -]*", parts[-1])
                     if parts else None)   # accession bodies carry a digit, never an underscore
        # flaw 474: the prefix set missed the three-letter ENA prefix, so the
        # two shipped ENA-keyed records (kmr_1_ENA_ACB88605,
        # tva(A)_1_ENA_SOX29786) fell into the plain 3-part rule, which
        # dropped the "ENA" database prefix from the printed accession - the
        # identifier shown was not the record's real accession (the same
        # defect flaw 466 fixed for the two-letter NG/NZ prefixes)
        if (len(parts) >= 4 and _acc_body
                and (re.fullmatch(r"[A-Z]{2}", parts[-2]) or parts[-2] == "ENA")):
            # the last TWO parts are one underscored accession (NG_050608)
            gene = "_".join(parts[:-3])
            accession = parts[-2] + "_" + parts[-1]
            family = re.sub(r"[-.]\d+$", "", gene)
            return family, gene, accession
        if len(parts) >= 3:
            gene = "_".join(parts[:-2])
            accession = parts[-1]
        elif len(parts) == 2:
            # two-part headers: gene_accession (no allele number). When the second
            # part is all digits it is an allele number, not an accession
            # (aadD_2 carries no accession at all), so it must not be filed as one.
            gene, accession = (parts[0], "") if parts[1].isdigit() else (parts[0], parts[1])
        else:
            gene, accession = header, ""
        family = re.sub(r"[-.]\d+$", "", gene)
        return family, gene, accession

    def _load_resfinder(self, refdb_dir, include_classes):
        # flaw 535: a directory that is not a path-like value is not a
        # database directory; it gets the same does-not-exist ValueError a
        # real missing directory gets, instead of a TypeError from os.stat
        if not isinstance(refdb_dir, (str, bytes, os.PathLike)) or not os.path.isdir(refdb_dir):
            raise ValueError(f"ResFinder directory {refdb_dir} does not exist; the reference "
                             "database looks missing or unpacked to the wrong place")
        # flaw 570-B: include_classes that is not a list read raw - a
        # non-iterable crashed with a bare TypeError on set(), and a single
        # class passed as a string ("aminoglycoside", the natural way to name
        # one) exploded into a per-character unknown-class error. A lone
        # string reads as one class; other junk fails with a clear
        # ValueError naming the value, never a raw TypeError.
        if isinstance(include_classes, str):
            include_classes = [include_classes]
        elif include_classes is not None and not isinstance(
                include_classes, (list, tuple, set, frozenset)):
            raise ValueError(
                f"include_classes must be a list of ResFinder class names, "
                f"not {include_classes!r}: the screen loads only the classes "
                "you name, or every class when the list is omitted")
        if include_classes is not None:
            # flaw 589: a junk item inside the list (None, a number a caller
            # passed) crashed the honest rejection itself - sorted() blew up
            # on mixed types and ', '.join() on a non-string - so one junk
            # item killed the whole database build with a raw TypeError
            # instead of the honest unknown-class ValueError. A non-string
            # names no class, so it drops out here the same way the flaw 577
            # species-list law drops junk species, and a string is stripped
            # first so an Excel-re-exported padded name (" beta-lactam ")
            # still matches the real class file.
            # flaw 675: the class FILENAMES and the include_classes names
            # read through the invisible-char law too (the same family as
            # flaw 671's table headers): a zero-width char riding inside a
            # class filename ('aminoglycoside\u200b') or inside the caller's
            # include_classes entry used to miss the known-set match and the
            # whole database refused with the honest-but-wrong
            # "Unknown ResFinder class(es)" error.
            # flaw 690: same law here: a bytes class entry (b'aminoglycoside')
            # decodes as text instead of silently dropping out of the list.
            _inc_classes = []
            for c in include_classes:
                if isinstance(c, (bytes, bytearray)):
                    c = c.decode("utf-8", "replace")
                if isinstance(c, str):
                    _inc_classes.append(c.strip().translate(_ZW_TRANSLATE))
            include_classes = _inc_classes
            # flaw 684: the extension and exclusion checks read through the
            # invisible-char law like every other filename read: a zero-width
            # char riding AFTER the extension ('aminoglycoside.fsa\u200b')
            # made the class invisible to the known-set (a clean
            # include_classes entry then refused with 'Unknown ResFinder
            # class(es)'), and one riding inside the combined-file name
            # ('all\u200b.fsa') let the junk class through the exclusion
            # while the allele walk (flaw 683) excluded it - a known class
            # that loads zero alleles. Both checks now read the translated
            # name.
            known = set()
            for f in os.listdir(refdb_dir):
                ft = f.translate(_ZW_TRANSLATE)
                if ft.endswith(".fsa") and ft != "all.fsa":
                    known.add(ft[:-4])
            unknown = sorted(set(include_classes) - known)
            if unknown:
                raise ValueError(
                    f"Unknown ResFinder class(es) in include_classes: "
                    f"{', '.join(unknown)}. Available: {', '.join(sorted(known))}")
        pheno_path = os.path.join(refdb_dir, "phenotypes.txt")
        if not os.path.exists(pheno_path):
            raise FileNotFoundError(
                f"{pheno_path} is missing: the ResFinder database looks incomplete. "
                "Re-extract the bundled refdb archive.")
        # utf-8-sig: a phenotype table re-exported from Excel carries a BOM;
        # plain utf-8 would weld it onto the first column name and the loader
        # would then claim the column is missing
        pheno = pd.read_csv(pheno_path, sep="\t", dtype=str, keep_default_na=False,
                            encoding="utf-8-sig")
        # flaw 671: the table COLUMN HEADERS read through the invisible-char
        # law too (flaw 658 cleaned the sequences, flaw 659 the allele
        # headers). Left in, one zero-width char inside a pasted header
        # ('Gene_accession no.\u200b') failed the expected_cols check and the
        # WHOLE database refused to build with the honest-but-wrong
        # "looks wrong or replaced" error.
        # flaw 688: the header read strips whitespace too (the same law the
        # row cells follow since flaw 493-B): a table re-exported from Excel
        # pads its headers (' Class'), and an unpadded read failed the
        # expected-columns check and refused the WHOLE database with the
        # honest-but-wrong "missing the column(s)" error.
        pheno.columns = [str(c).strip().translate(_ZW_TRANSLATE) for c in pheno.columns]
        expected_cols = {"Gene_accession no.", "Class", "Phenotype",
                         "Mechanism of resistance", "PMID"}
        missing_cols = expected_cols - set(pheno.columns)
        if missing_cols:
            raise ValueError(
                f"{pheno_path} is missing the column(s) {', '.join(sorted(missing_cols))}; "
                "the bundled ResFinder phenotype table looks wrong or replaced.")
        n_pheno_rows_blank_key = 0
        n_pheno_rows_dup_key = 0
        for _, row in pheno.iterrows():
            # flaw 660: the invisible chars (U+200B U+200C U+200D U+2060
            # U+FEFF) ride inside the phenotype table key the same way
            # they ride inside gene cells, drug names, Required_gene
            # cells and DB headers. Left in, a corrupted key filed itself
            # and the strip-only lookup for the clean allele name missed
            # it, so the allele read as phenotype-less in every report;
            # a corrupted allele name missed the other way round. Both
            # sides are cleaned at this single pair of lines.
            acc_key = row["Gene_accession no."].translate(_ZW_TRANSLATE).strip()
            if not acc_key:
                n_pheno_rows_blank_key += 1
                continue          # an empty key would be hit by every unmapped lookup
            if acc_key.startswith("#"):
                # flaw 493, ResFinder side: a '#' row is a table comment, not
                # a phenotype row with a broken key - it must not load as a
                # phantom entry (and must not read as a skipped resistance row)
                continue
            if acc_key in self.phenotypes:
                n_pheno_rows_dup_key += 1   # a duplicate key silently overwrote itself
            self.phenotypes[acc_key] = {
                "class": row["Class"].strip().translate(_ZW_TRANSLATE),
                "phenotype": row["Phenotype"].strip().translate(_ZW_TRANSLATE),
                "mechanism": row["Mechanism of resistance"].strip().translate(_ZW_TRANSLATE),
                "pmids": row["PMID"].strip().translate(_ZW_TRANSLATE),
                # Notes is not in expected_cols on purpose: a rebuilt table may
                # omit it, and the negation check below degrades to "no notes"
                "notes": (row.get("Notes", "") or "").strip().translate(_ZW_TRANSLATE),
                # Required_gene (flaw 471): a phenotype row can condition its
                # resistance claim on a companion gene (the shipped mef(C)/
                # mph(G) rows require each other; the NarA/NarB rows say it in
                # their own Notes). Not in expected_cols on purpose, same as
                # Notes: a rebuilt table may omit the column, and the gate in
                # detect_alleles then degrades to "no requirement".
                # flaw 679: the OR-form reads translate too (flaw 677
                # covered the str()-shaped cells; these two OR-shaped reads
                # were missed): a zero-width char in a Notes cell or a
                # Required_gene cell on the ResFinder side stored the junk
                # into the phenotype entry.
                "required": (row.get("Required_gene", "") or "").strip().translate(_ZW_TRANSLATE),
            }
        # flaw 683: the all.fsa EXCLUSION check reads through the
        # invisible-char law too: a zero-width char riding inside the
        # combined-file name ('all\u200b.fsa') missed the exclusion, so the
        # combined file loaded as a real class named 'all' and its duplicate
        # alleles inflated the duplicate-skip counter while a junk class
        # reached the report's class list.
        fsa_files = sorted(f for f in os.listdir(refdb_dir)
                           if f.translate(_ZW_TRANSLATE).endswith(".fsa")
                           and f.translate(_ZW_TRANSLATE) != "all.fsa")
        seen_names = set()
        classes = set()
        n_skipped_short = n_skipped_nheavy = n_skipped_dupe = 0
        n_alleles_without_phenotype = 0
        for fn in fsa_files:
            # flaw 680: the class name read from the FILENAME at the walk
            # reads through the invisible-char law (flaw 675 translated the
            # known-set and the include_classes entries; this read in between
            # was missed): a zero-width char riding inside the filename
            # ('aminoglycoside\u200b.fsa') kept the class key junk. With a
            # restricted load the file was SKIPPED (the junk key missed the
            # translated include list), and on a full load the junk class
            # keyed every allele it held, so the report's class row was junk.
            cls = fn.translate(_ZW_TRANSLATE)[:-4]
            # `is not None` not truthiness: an EMPTY include_classes means
            # "load zero classes" (fail-closed). A truthiness check made []
            # silently load the whole database instead.
            if include_classes is not None and cls not in include_classes:
                continue
            classes.add(cls)
            _file_notes = {}
            for name, seq in read_fasta(os.path.join(refdb_dir, fn), is_path=True, notes=_file_notes):
                # flaw 698: read_fasta renames a same-named duplicate instead of
                # refusing it (the genome contract), so this gate's own RAW name
                # comparison below could never fire for records read through it:
                # a true duplicate allele loaded as a renamed twin
                # ('blaTEM-1_1_X5.2', a label no phenotype row carries), filed the
                # same family (parse_allele_name cleans at entry) and double-voted
                # in the family index, and n_skipped_dupe never counted anything.
                # The rename is the tell: skip it and count it here, where the gate
                # lives; the name_key comparison below stays as defense in depth.
                if name in _file_notes.get("duplicates_renamed", ()):
                    n_skipped_dupe += 1
                    continue
                if len(seq) < 200:
                    n_skipped_short += 1
                    continue
                if "N" * 15 in seq:
                    n_skipped_nheavy += 1
                    continue
                # flaw 698: the duplicate gate reads the same normal form the
                # phenotype join below keys on (translate + strip). A zero-width
                # char riding inside a re-extracted copy's header
                # ('>blaTEM-1_1_X5\u200b') left the RAW comparison unequal, so a
                # second copy of the same allele slipped past the dupe check:
                # parse_allele_name deletes the invisible chars at entry, so both
                # copies file the SAME family and the family index held two votes
                # for one record - the exact double-vote this gate exists to
                # stop. A whitespace-padded twin parses the same way.
                name_key = name.translate(_ZW_TRANSLATE).strip()
                if name_key in seen_names:      # the same allele twice would double-vote
                    n_skipped_dupe += 1
                    continue
                seen_names.add(name_key)
                family, gene, accession = self.parse_allele_name(name)
                pheno = self.phenotypes.get(name.translate(_ZW_TRANSLATE).strip(), {})
                if not pheno:
                    n_alleles_without_phenotype += 1
                self.alleles.append({"name": name, "family": family, "gene": gene,
                                     "accession": accession, "seq": seq,
                                     "cls": cls, "pheno": pheno,
                                     "notes": pheno.get("notes", "")})
        if not self.alleles and include_classes is None:
            # flaw 610: when .fsa files ARE present but every allele record in
            # them was skipped (too short, N-heavy, a duplicate name), the old
            # message claimed the directory contains no .fsa files at all -
            # it blamed a missing-file cause while the real cause was that
            # every record in the files was junk. A user staring at a real
            # beta-lactam.fsa would trust the message and hunt for a file
            # that exists. Name the truth: how many files, how many records
            # skipped and why, so the fix-it advice points at the right thing.
            if fsa_files:
                raise ValueError(
                    f"{refdb_dir} has {len(fsa_files)} allele .fsa file(s) but every "
                    f"allele record in them was skipped: {n_skipped_short} too short "
                    f"(under 200 bp), {n_skipped_nheavy} N-heavy, {n_skipped_dupe} "
                    "duplicate names. That leaves nothing to screen. The bundled "
                    "refdb looks wrong or replaced; re-extract the bundled refdb "
                    "archive.")
            raise ValueError(
                f"{refdb_dir} contains no allele .fsa files: the ResFinder database "
                "looks hollow (a phenotype manifest without the allele sequences), "
                "so nothing can be screened. Re-extract the bundled refdb archive.")
        if include_classes is None and self.phenotypes:
            # flaw 445: the phenotype table is the database's own manifest of
            # what the screen can call. A truncated refdb (a download or
            # extraction that lost some allele .fsa files but kept
            # phenotypes.txt) still passed the swap's completeness check
            # (it only demands at least one .fsa), booted the fast path
            # forever, and every screen then scanned a skeleton database:
            # genes whose files went missing silently left the panel and a
            # sample could screen "clean" while its resistance genes were
            # simply never looked for. On the shipped database the coverage
            # is exact (3212 phenotype families, 3212 allele families, zero
            # strays), so on a FULL load any stranded family means a broken
            # database; the screen must refuse rather than lie. A restricted
            # load (include_classes) legitimately skips files, so the check
            # applies only when the whole database is read.
            pheno_fams = {self.parse_allele_name(k)[0] for k in self.phenotypes}
            allele_fams = {a["family"] for a in self.alleles}
            stranded = sorted(pheno_fams - allele_fams)
            if stranded:
                raise ValueError(
                    f"{refdb_dir} is missing the allele files for {len(stranded)} gene "
                    f"families its own phenotype table lists (for example "
                    f"{', '.join(stranded[:3])}): the ResFinder database looks "
                    "truncated, so every screen would silently miss those resistance "
                    "genes and report a falsely clean profile. Re-extract the bundled "
                    "refdb archive.")
        self.n_alleles = len(self.alleles)
        self.pheno_rows_skipped_blank_key = n_pheno_rows_blank_key
        self.pheno_rows_dup_key = n_pheno_rows_dup_key
        self.n_alleles_without_phenotype = n_alleles_without_phenotype
        self.classes = sorted(classes)
        self.n_skipped_alleles = n_skipped_short + n_skipped_nheavy + n_skipped_dupe
        self.db_skips = {"too_short": n_skipped_short, "n_heavy": n_skipped_nheavy,
                         "duplicates": n_skipped_dupe}

    def _load_pointfinder(self, pfdb_dir, species_list):
        # flaw 535: a species list that is not a collection reads as none
        # requested (no PointFinder tables load), instead of a TypeError on list()
        self.pf_species_requested = (list(species_list)
                                     if isinstance(species_list, (list, tuple, set, frozenset))
                                     else [])
        # flaw 577: an item inside the list that is not a string (None, a
        # number a caller passed) crashed the walk below at os.path.join with
        # "join() argument must be str..." - one junk item killed the whole
        # db build. A non-string names no species, so it drops out here the
        # same way the flaw 574 cache key and the flaw 542 container guard
        # drop junk before it.
        # flaw 676: the species NAMES read through the invisible-char law
        # too (the same family as flaw 675's class names): a zero-width char
        # riding inside a requested species name ('testsp\u200b') used to
        # miss the directory lookup, so the table was counted in
        # pf_tables_missing and never loaded.
        # flaw 690: the list entries decode BYTES as text first (the same
        # law the badge readers follow since flaw 595): a bytes species name
        # (b'testsp', a value that came back from a binary read) names a
        # real species, but the old drop-non-str rule silently dropped it
        # and the table counted as missing.
        _req_species = []
        for s in self.pf_species_requested:
            if isinstance(s, (bytes, bytearray)):
                s = s.decode("utf-8", "replace")
            if isinstance(s, str):
                _req_species.append(s.strip().translate(_ZW_TRANSLATE))
        self.pf_species_requested = _req_species
        self.pf_tables_missing = []
        self.pf_rows_skipped = 0
        self.pf_multi_record_genes = 0
        self.pf_gene_counts = {}
        self.pf_rows_without_wt = {}
        self.pf_nuc_ref_mismatch = []
        # flaw 478: same check for amino-acid rows
        self.pf_aa_ref_mismatch = []
        # flaw 495: rows whose codon number points outside the wild-type
        # record entirely are the same table-vs-reference contradiction the
        # mismatch checks above surface; they used to verify nothing and
        # leave no trace (see the verification loops below)
        self.pf_codon_out_of_range = []
        if not isinstance(pfdb_dir, (str, bytes, os.PathLike)) or not os.path.isdir(pfdb_dir):
            raise ValueError(f"PointFinder directory {pfdb_dir} does not exist; the point "
                             "database looks missing or unpacked to the wrong place")
        # flaw 570-B: the walk below read the RAW argument, not the
        # flaw-535-normalized list it just stored - so a species name passed
        # as a bare string iterated its CHARACTERS and pf_tables_missing
        # filled with ten bogus one-letter "tables", and a non-iterable
        # value (7) crashed with a raw TypeError the normalization was
        # written to prevent. Walk the same list the field holds.
        for sp in self.pf_species_requested:
            sp_dir = os.path.join(pfdb_dir, sp)
            if not os.path.isdir(sp_dir):
                # flaw 676-B: the DIRECTORY's own name carries the invisible
                # char. Translating the requested name alone (flaw 676) still
                # misses it, because the direct join matches the literal
                # on-disk name: walk the real entries and match the
                # translated names instead.
                matches = [e for e in os.listdir(pfdb_dir)
                           if os.path.isdir(os.path.join(pfdb_dir, e))
                           and e.translate(_ZW_TRANSLATE) == sp]
                if not matches:
                    self.pf_tables_missing.append(sp)
                    continue
                sp_dir = os.path.join(pfdb_dir, matches[0])
            wts = {}
            wt_records = {}   # gene -> ALL records of its .fsa, header first
            genes_txt = os.path.join(sp_dir, "genes.txt")
            gene_whitelist = None
            if os.path.exists(genes_txt):
                with open(genes_txt, encoding="utf-8", errors="replace") as fh:
                    # flaw 667: the whitelist lines read through the
                    # invisible-char law too ('gyrA\u200b' excluded the one
                    # gene whose .fsa existed)
                    gene_whitelist = {ln.strip().translate(_ZW_TRANSLATE).split("#")[0].strip()
                                      for ln in fh
                                      if ln.strip() and ln.strip().translate(_ZW_TRANSLATE).split("#")[0].strip()}
            promoter_files = []
            for fn in os.listdir(sp_dir):
                # flaw 684: the extension gate reads through the
                # invisible-char law: a zero-width char riding after the
                # extension ('gyrA.fsa\u200b') made the whole gene file
                # invisible, its wild-type record never loaded and every
                # mutation row referencing it died in pf_rows_without_wt.
                if not fn.translate(_ZW_TRANSLATE).endswith(".fsa"):
                    continue
                # flaw 673: the promoter FILENAME check reads through the
                # invisible-char law too (flaw 667 translated the gene key
                # below it, this check above it was missed): 'promoter\u200b'
                # used to miss the check, so the file loaded as a normal gene
                # WT record and skipped the promoter frame verification.
                if "promoter" in fn.translate(_ZW_TRANSLATE):
                    # promoter WT files (the MTB katG/pncA/ethA/ahpC/embA set)
                    # are handled after the mutation table is parsed: they load
                    # only when phenotype rows reference them and the file's
                    # codon frame verifies against those rows' reference aas
                    promoter_files.append(fn)
                    continue
                gene = fn.translate(_ZW_TRANSLATE)[:-4]
                if gene_whitelist and gene not in gene_whitelist:
                    continue
                recs = read_fasta(os.path.join(sp_dir, fn), is_path=True)
                if recs:
                    wt_records[gene] = recs
                    wts[gene] = recs[0][1]
                    if len(recs) > 1:
                        self.pf_multi_record_genes += 1
            pheno_file = os.path.join(sp_dir, "phenotypes.txt")
            muts = []
            if os.path.exists(pheno_file):
                # utf-8-sig, same BOM reason as the ResFinder table above
                pf = pd.read_csv(pheno_file, sep="\t", dtype=str, keep_default_na=False,
                                 encoding="utf-8-sig")
                # flaw 671: same law as the ResFinder table above - the
                # PointFinder table's headers read through the invisible-char
                # law, so one pasted zero-width char ('TypeGene\u200b') no
                # longer kills the whole species' database build.
                # flaw 688: same law here: the '#' comment strip stays and
                # the header read now strips stray whitespace before the
                # expected-columns check.
                pf.columns = [c.lstrip("#").strip().translate(_ZW_TRANSLATE) for c in pf.columns]
                expected_pf_cols = {"TypeGene", "Ref_codon", "Codon_pos", "Gene_accession",
                                    "Res_codon", "Class", "Phenotype", "PMID",
                                    "Mechanism of resistance"}
                missing_pf = expected_pf_cols - set(pf.columns)
                if missing_pf:
                    raise ValueError(
                        f"{pheno_file} is missing the column(s) "
                        f"{', '.join(sorted(missing_pf))}; the bundled PointFinder "
                        "phenotype table looks wrong or replaced.")
                for _, row in pf.iterrows():
                    # flaw 493: pandas gets no comment filter, so a
                    # '#' row is a DATA row. The shipped tables carry three
                    # (the escherichia '# Indels' marker, the MTB mid-table
                    # section header, a repeated gonorrhoeae header) and each
                    # survives only by LUCK - its fields happen to fail the
                    # type/letter checks below. A rebuilt table whose comment
                    # row holds a valid TypeGene ('AA'/'NUC') and clean
                    # single-base Ref/Res cells would load as a phantom
                    # mutation row with a gene name parsed out of the comment
                    # string - a phantom resistance call. '#' rows are
                    # comments: skip them deliberately, and do not let them
                    # inflate pf_rows_skipped (that counter means real
                    # resistance rows the table carries but the loader could
                    # not use).
                    # flaw 672: the '#' comment-marker read goes through
                    # the invisible-char law too (flaw 667 translated the
                    # four gene/accession reads below, this one above them
                    # was missed): a zero-width char riding BEFORE the '#'
                    # ('\u200b# Indels') used to miss the startswith check,
                    # so the comment row loaded as a DATA row.
                    acc_cell = str(row.get("Gene_accession", "")).strip().translate(_ZW_TRANSLATE)
                    if acc_cell.startswith("#"):
                        # flaw 493, refined (flaw 493-B): a '#' row is a
                        # table comment ONLY when it carries no allele
                        # structure. The shipped PointFinder tables also
                        # write REAL extended-annotation rows with a '#'
                        # prefix (MTB #rrs_1_CP054014.1 / #embB_1_LR027516.1,
                        # enterococcus #pbp5_1_AAK43724.1, gonorrhoeae
                        # #penA_1_AB727726.1): '#' + a gene_alleleNo_accession
                        # token is a real row (the flaw 431 contract), while
                        # '#' + anything else (# Indels, #Indels, the repeated
                        # #Gene_accession header, a prose comment with
                        # spaces) is a comment. Only a comment is skipped
                        # here, and it must not inflate pf_rows_skipped (that
                        # counter means real resistance rows the table
                        # carries but the loader could not use). A '#' row
                        # WITH allele structure falls through to the same
                        # type/letter checks every real row passes.
                        body = acc_cell[1:].strip()
                        parts = [p for p in body.split("_") if p]
                        if not (len(parts) >= 3
                                and any(c.isdigit() for c in parts[-1])):
                            continue
                    # strip() on every compared field: a table re-exported from
                    # Excel carries stray spaces ("AA ", " S"), and comparing the
                    # raw cell silently dropped the whole row as pf_rows_skipped,
                    # losing a real resistance call
                    # flaw 669: the TypeGene cell reads through the
                    # invisible-char law too: 'AA\u200b' failed the type
                    # check and the whole published row was skipped as
                    # unusable.
                    type_ = str(row.get("TypeGene", "AA")).strip().translate(_ZW_TRANSLATE)
                    if type_ not in ("AA", "NUC"):
                        self.pf_rows_skipped += 1
                        continue
                    # a NEGATIVE Codon_pos is a promoter-relative NUCLEOTIDE
                    # position in this engine's model (amino-acid codons start
                    # at 1). The shipped gonorrhoeae table labels its mtrC -120
                    # and macAB -48 promoter rows TypeGene=AA while
                    # Ref_codon/Res_codon carry the single bases (C->T, G->T),
                    # which also read as valid amino-acid letters, so they
                    # loaded as AA rows -- and the scan then skipped every AA
                    # row with a negative codon, leaving two real published
                    # resistance rows that could never fire. Reclassify: a
                    # negative-codon row reads in the NUC path whatever the
                    # TypeGene label says (a nucleotide insertion still fails
                    # the clean-single-base check and stays skipped).
                    pos_text = str(row.get("Codon_pos", "")).strip().translate(_ZW_TRANSLATE)
                    if pos_text.startswith("-"):
                        type_ = "NUC"
                    # flaw 644: the position cell is read ONCE through the
                    # strict position reader; every branch below tests pos_val
                    # instead of the isdigit-gate-then-int pattern, whose gate
                    # accepted cells int() then crashed on.
                    pos_val = _pos_int(pos_text)
                    if type_ == "AA":
                        # flaw 666: the ref/res codon cells of a PointFinder
                        # row read through the invisible-char law (the same
                        # one the gene cells (flaw 655), drug names (flaw
                        # 656), Required_gene cells (flaw 657), DB headers
                        # (flaw 659), the phenotype keys (flaw 660), the
                        # Required mutation cells (flaw 661), the dedupe key
                        # (flaw 662), the by-class key (flaw 663), the codon
                        # key (flaw 664) and the position reader (flaw 665)
                        # follow): one invisible char riding inside
                        # 'T\u200b' failed the clean-letter checks and the
                        # whole published resistance row was skipped as
                        # unusable.
                        _ref_codon = str(row.get("Ref_codon", "")).strip().translate(_ZW_TRANSLATE)
                        if _ref_codon.lower() == "ins":
                            # flaw 482: the published protein-INSERTION rows
                            # (campylobacter porA 139 ins ND/D ertapenem,
                            # staphylococcus rpoB 475 ins G/H rifampicin,
                            # klebsiella ompK36 131/184/234/311 and ompK37
                            # 238/275, neisseria penA 346 ins D, enterococcus
                            # pbp5 466 ins S/D) failed the single-letter check
                            # and were skipped wholesale, so a genome carrying
                            # a real published insertion reported clean. Load
                            # the clean shape (Ref_codon 'ins', Res_codon one
                            # token or a comma list of clean amino-acid
                            # letters) as an insertion row; anything dirtier
                            # stays skipped and counted.
                            ins_toks = [a.strip().upper() for a in
                                        str(row.get("Res_codon", "")).translate(_ZW_TRANSLATE).split(",") if a.strip()]
                            if (ins_toks
                                    and all(t and all(c in _AA_LETTERS for c in t)
                                            for t in ins_toks)
                                    and pos_val is not None and pos_val != 0):
                                acc = str(row.get("Gene_accession", "")).strip().translate(_ZW_TRANSLATE)
                                gene = _gene_from_accession(acc)
                                muts.append({
                                    "gene": gene,
                                    "acc": acc,
                                    "type": "AA",
                                    "codon": pos_val,
                                    "ref_aa": "ins",
                                    "res_aa": str(row["Res_codon"]).strip().translate(_ZW_TRANSLATE).upper(),
                                    "res_list": [],
                                    "ins_aas": ins_toks,
                                    "class": str(row.get("Class", "")).strip().translate(_ZW_TRANSLATE),
                                    "phenotype": str(row["Phenotype"]).strip().translate(_ZW_TRANSLATE),
                                    "pmids": str(row.get("PMID", "")).strip().translate(_ZW_TRANSLATE),
                                    "mechanism": str(row.get("Mechanism of resistance", "")).strip().translate(_ZW_TRANSLATE),
                                    "notes": str(row.get("Notes", "")).strip().translate(_ZW_TRANSLATE),
                                    "required": str(row.get("Required mutation", "")).strip().translate(_ZW_TRANSLATE),
                                })
                                continue
                            self.pf_rows_skipped += 1
                            continue
                        # flaw 571-B: the letter check and every comparison
                        # downstream run against UPPERCASE amino acids (the
                        # scan's obs_aa comes from Seq.translate, which only
                        # ever yields uppercase), but the row's own cells kept
                        # their raw case: a table edited in a spreadsheet or
                        # retyped in lowercase lost the reference row
                        # outright (an "s" ref failed the letter check and
                        # the real published row was skipped), and a row
                        # with a clean ref but a lowercase replacement
                        # letter ("S 195 t") LOADED with res_list ["t"] that
                        # can never match the scan's uppercase obs_aa - the
                        # row looked live in the table yet the resistance
                        # call could never fire. Normalize case on the AA
                        # path exactly like the NUC path one branch below
                        # (which already .upper()s ref_nuc and res_nucs):
                        # '*' keeps its shape, and genuinely dirty cells
                        # (letters plus digits, punctuation) still fail.
                        ref_aa_u = _ref_codon.upper()
                        if ref_aa_u != "*" and ref_aa_u not in _AA_LETTERS:
                            # flaw 483: a '*' reference is a real published
                            # marker shape (klebsiella ramR *195K, the stop
                            # codon lost to tigecycline resistance); it used
                            # to be skipped with everything non-letter. It
                            # reads through the normal substitution path.
                            self.pf_rows_skipped += 1
                            continue
                    else:
                        # NUC rows are single-base substitutions at a gene
                        # position (the MTB rrs A1401G aminoglycoside marker
                        # lives here): they were skipped wholesale, so a genome
                        # carrying A1401G reported zero point mutations while
                        # the PointFinder table held the answer. Only clean
                        # single-base rows load: ranges ("269-312") and
                        # insertions ('ins') stay skipped and counted.
                        # (Promoter-relative NEGATIVE positions now also load:
                        # they are the NUC path's own shape, see above.)
                        ref_nuc = str(row.get("Ref_nuc", "")).strip().translate(_ZW_TRANSLATE).upper()
                        if not ref_nuc:
                            # some shipped rows (mtrC/macAB promoters) carry the
                            # reference base only in Ref_codon
                            ref_nuc = str(row.get("Ref_codon", "")).strip().translate(_ZW_TRANSLATE).upper()
                        res_nucs = [a.strip().upper() for a in
                                    str(row.get("Res_codon", "")).translate(_ZW_TRANSLATE).split(",") if a.strip()]
                        # a leading '-' is a promoter-relative position (the
                        # ahpC/embA rows sit upstream of the gene start); it
                        # loads with its sign so the frame-shifted readout can
                        # place it inside the promoter segment
                        # flaw 482: the published NUC INSERTION rows (MTB
                        # katG/pncA/rpoB/thyA ins rows, the E. coli ampC
                        # promoter ins rows, neisseria 1035 ins GAT/GAC,
                        # staphylococcus rpoB 1419 ins GGG/GGA/GGT/GGC)
                        # carried Ref_nuc '-' with Ref_codon 'ins' and
                        # failed the clean-single-base check, so a genome
                        # carrying a real published insertion reported clean.
                        # Load the clean shape (Ref_codon 'ins', Res_codon
                        # one token or a comma list of clean bases) as an
                        # insertion row with the alternative tokens kept;
                        # unknown-length 'N' tokens and anything dirtier stay
                        # skipped and counted.
                        if str(row.get("Ref_codon", "")).strip().translate(_ZW_TRANSLATE).lower() == "ins":
                            if (pos_val is not None and pos_val != 0 and res_nucs
                                    and all(t and all(b in _NUC_BASES for b in t)
                                            for t in res_nucs)):
                                acc = str(row.get("Gene_accession", "")).strip().translate(_ZW_TRANSLATE)
                                gene = _gene_from_accession(acc)
                                muts.append({
                                    "gene": gene,
                                    "acc": acc,
                                    "type": "NUC",
                                    "codon": pos_val,
                                    "ref_nuc": "-",
                                    "res_nucs": res_nucs,
                                    "ins": True,
                                    "class": str(row.get("Class", "")).strip().translate(_ZW_TRANSLATE),
                                    "phenotype": str(row["Phenotype"]).strip().translate(_ZW_TRANSLATE),
                                    "pmids": str(row.get("PMID", "")).strip().translate(_ZW_TRANSLATE),
                                    "mechanism": str(row.get("Mechanism of resistance", "")).strip().translate(_ZW_TRANSLATE),
                                    "notes": str(row.get("Notes", "")).strip().translate(_ZW_TRANSLATE),
                                    "required": str(row.get("Required mutation", "")).strip().translate(_ZW_TRANSLATE),
                                })
                                continue
                            self.pf_rows_skipped += 1
                            continue
                        if ref_nuc == "-":
                            # flaw 481: the shipped tables' NUC deletion rows
                            # carry Ref_nuc '-' with Ref_codon 'del' and
                            # Res_codon holding the DELETED bases (MTB rpoB
                            # 1275 del CGGCAC rifampicin, the pncA / katG /
                            # ethA promoter deletions, klebsiella acrR 382
                            # del 15, neisseria rpsE 78 del GTT and
                            # mtrR-promoter -57 del A). They failed the
                            # clean-single-base check and were skipped
                            # wholesale, so 79 real published resistance
                            # deletions could never fire. Load the clean
                            # shape (Ref_codon 'del', ONE token of clean
                            # bases) as a deletion row; insertions ('ins')
                            # and anything dirtier stay skipped and counted.
                            # flaw 483: some shipped del rows carry several
                            # ALTERNATIVE deleted stretches (MTB rpoB 1297
                            # 'TTCATGGAC,TTC', 1299 'CAT,CATGGACCAG', 1306
                            # 'CAGAAC,CAG', pncA-promoter 1 'ATGCGGGCGTT,AT'):
                            # the published event deletes one of the listed
                            # stretches. They failed the single-token check
                            # and stayed skipped. Load them as del_alts
                            # (single-token rows keep the del_len fast path).
                            del_alts = res_nucs if (res_nucs
                                                    and all(t and all(b in _NUC_BASES for b in t)
                                                            for t in res_nucs)) else []
                            del_seq = del_alts[0] if del_alts else ""
                            if (str(row.get("Ref_codon", "")).strip().translate(_ZW_TRANSLATE).lower() == "del"
                                    and del_seq
                                    and pos_val is not None and pos_val != 0):
                                acc = str(row.get("Gene_accession", "")).strip().translate(_ZW_TRANSLATE)
                                gene = _gene_from_accession(acc)
                                muts.append({
                                    "gene": gene,
                                    "acc": acc,
                                    "type": "NUC",
                                    "codon": pos_val,
                                    "ref_nuc": "-",
                                    "res_nucs": [del_seq],
                                    "del_len": len(del_seq) if len(del_alts) == 1 else None,
                                    "del_alts": del_alts if len(del_alts) > 1 else None,
                                    "class": str(row.get("Class", "")).strip().translate(_ZW_TRANSLATE),
                                    "phenotype": str(row["Phenotype"]).strip().translate(_ZW_TRANSLATE),
                                    "pmids": str(row.get("PMID", "")).strip().translate(_ZW_TRANSLATE),
                                    "mechanism": str(row.get("Mechanism of resistance", "")).strip().translate(_ZW_TRANSLATE),
                                    "notes": str(row.get("Notes", "")).strip().translate(_ZW_TRANSLATE),
                                    "required": str(row.get("Required mutation", "")).strip().translate(_ZW_TRANSLATE),
                                })
                                continue
                            self.pf_rows_skipped += 1
                            continue
                        # Codon_pos 0 is not a real position in either frame:
                        # gene-relative numbering starts at 1 and
                        # promoter-relative positions are negative. A "0" row
                        # passed the digits check and loaded, and on a promoter
                        # gene the scan read it at wt_pos = promo + 0, the
                        # EXACT base codon 1 reads, so one sample base fired a
                        # duplicate resistance call labeled codon 0 (change
                        # "A0G") beside the real codon-1 call. Rejected and
                        # counted like the other skipped shapes.
                        if (pos_val is None
                                or pos_val == 0
                                or ref_nuc not in _NUC_BASES
                                or not res_nucs
                                or any(b not in _NUC_BASES for b in res_nucs)):
                            self.pf_rows_skipped += 1
                            continue
                    acc = str(row.get("Gene_accession", "")).strip().translate(_ZW_TRANSLATE)
                    # a leading '#' marks an EXTENDED-annotation row in the
                    # shipped tables (mycobacterium_tuberculosis rpoB 445 adds
                    # N,Q as resistance aas; inhA 78, kasA 269/312, embB 1082
                    # and embC 270 have NO plain twin at all; neisseria
                    # gonorrhoeae rpsE 27), not a disabled one: deriving the
                    # gene from the raw accession keyed them as "#embB" etc.,
                    # which can never match the embB.fsa wild type, so five
                    # MTB resistance rows (and one gonorrhoeae row) silently
                    # never fired and only showed up as
                    # mutation_rows_without_wt. The raw accession stays as
                    # provenance in gene_ref; duplicate rows at the same
                    # (gene, codon, change) merge in dedupe_mutations, which
                    # unions phenotype, PMIDs and drug class.
                    gene = _gene_from_accession(acc)
                    # sign-preserving first integer: a range like "3-5" must not
                    # become 35, and a NEGATIVE position must not lose its sign.
                    # PointFinder promoter rows carry gene-relative positions such
                    # as -120 (the shipped gonorrhoeae table has mtrC-promoter
                    # -120 and macAB-promoter -48); re.findall(r"\d+") silently
                    # renumbered them as codon 120/48, positions that do not
                    # exist in the gene's frame
                    if type_ == "NUC":
                        muts.append({
                            "gene": gene,
                            "acc": acc,
                            "type": "NUC",
                            "codon": pos_val,
                            "ref_nuc": ref_nuc,
                            "res_nucs": res_nucs,
                            "class": str(row.get("Class", "")).strip().translate(_ZW_TRANSLATE),
                            "phenotype": str(row["Phenotype"]).strip().translate(_ZW_TRANSLATE),
                            "pmids": str(row.get("PMID", "")).strip().translate(_ZW_TRANSLATE),
                            "mechanism": str(row.get("Mechanism of resistance", "")).strip().translate(_ZW_TRANSLATE),
                            "notes": str(row.get("Notes", "")).strip().translate(_ZW_TRANSLATE),
                            "required": str(row.get("Required mutation", "")).strip().translate(_ZW_TRANSLATE),
                        })
                        continue
                    # flaw 503: the old position parse salvaged the FIRST digit
                    # run out of whatever the cell held (re.search(r"-?\d+")),
                    # so a malformed cell loaded as a WRONG position instead of
                    # being rejected: "1.5" loaded as codon 1 and could FIRE a
                    # resistance call at codon 1, "1e3" likewise, while a blank,
                    # "abc" or "0" cell loaded as the codon-0 dead row the scan
                    # then hides in an unread stats bucket - even though the NUC
                    # branch one screen above rejects exactly these shapes.
                    # Require a CLEAN integer (the '-' branch above already
                    # reclassified promoter rows to NUC, so no sign survives
                    # here), skip and count anything else like the NUC branch.
                    if pos_val is None or pos_val == 0:
                        self.pf_rows_skipped += 1
                        continue
                    # flaw 587: a Res_codon token that is not a clean amino
                    # acid letter (a "T7" a spreadsheet auto-fill produced, a
                    # "G!" typo, a digit list) loaded as a live substitution
                    # row - the row looked live in the table yet could never
                    # match any translated aa, the exact flaw 571-B shape the
                    # lowercase fix warned about. Require every comma token to
                    # be a clean aa letter ('*' keeps its nonsense-row shape,
                    # flaw 483's sibling); anything dirtier is skipped and
                    # counted like the other dirty shapes.
                    _res_toks = [a.strip().upper() for a in row["Res_codon"].translate(_ZW_TRANSLATE).split(",") if a.strip()]
                    if (not _res_toks
                            or any(t != "*" and any(c not in _AA_LETTERS for c in t)
                                   for t in _res_toks)):
                        self.pf_rows_skipped += 1
                        continue
                    muts.append({
                        "gene": gene,
                        "acc": acc,
                        "type": "AA",
                        "codon": pos_val,
                        "ref_aa": ref_aa_u,
                        "res_aa": str(row["Res_codon"]).strip().translate(_ZW_TRANSLATE).upper(),
                        "res_list": _res_toks,
                        "class": str(row.get("Class", "")).strip().translate(_ZW_TRANSLATE),
                        "phenotype": str(row["Phenotype"]).strip().translate(_ZW_TRANSLATE),
                        "pmids": str(row.get("PMID", "")).strip().translate(_ZW_TRANSLATE),
                        "mechanism": str(row.get("Mechanism of resistance", "")).strip().translate(_ZW_TRANSLATE),
                        "notes": str(row.get("Notes", "")).strip().translate(_ZW_TRANSLATE),
                        "required": str(row.get("Required mutation", "")).strip().translate(_ZW_TRANSLATE),
                    })
            # allele-resolved wild types: a gene's WT file can carry one
            # record PER ALLELE (the shipped campylobacter gyrA.fsa holds
            # gyrA_1 and gyrA_2), and the phenotype table keys each row to
            # its allele's accession. The loader used to keep only the file's
            # FIRST record and derive every row's gene from
            # acc.split("_")[0], so the gyrA_2 rows (the C. coli allele,
            # ~72% identity to gyrA_1) were verified and read against
            # gyrA_1's wild type: a gyrA_2 sample carrying the table's own
            # T86I quinolone mutation fired NO call at all (probed). When a
            # row's accession matches a NON-first record's name, that record
            # loads under its own "gene@accession" key and the row is read
            # against it; every other row keeps the first record exactly as
            # before, so single-record genes (every other species) are
            # unaffected.
            for m in muts:
                a = m.get("acc", "").lstrip("#")
                recs_g = wt_records.get(m["gene"])
                if not a or not recs_g:
                    continue
                for name, seq_r in recs_g[1:]:
                    # the shipped campylobacter table spells one gyrA_2 row's
                    # accession "gyrA_2-CP035927.1" (hyphen) where the WT record
                    # is "gyrA_2_CP035927.1" (underscore): the exact match
                    # missed it, so that row (codon 85 D->Y, a quinolone
                    # marker) read against gyrA_1's wild type -- the exact
                    # wrong-allele failure the allele-resolved keys were built
                    # to kill. Hyphen/underscore are the same separator in
                    # this position, so the match also accepts the swapped
                    # spelling; records of ONE gene never differ by only that.
                    if name == a or name == a.replace("-", "_") or a == name.replace("-", "_"):
                        key = f"{m['gene']}@{name}"
                        m["wt_key"] = key
                        wts[key] = seq_r
                        break
            # Promoter pseudo-genes: the shipped MTB tables key hundreds of
            # rows (katG, pncA, ethA, ahpC, embA) to the promoter WT file
            # stems, so with those files skipped wholesale the rows could
            # never match a wild type and every katG/pncA resistance call
            # they carry was dead on arrival. Load a promoter file only when
            # phenotype rows reference it, and only when its codon frame
            # verifies: the numbering is gene-relative with the promoter
            # segment named in the filename prepended, checked here against
            # the rows' own reference amino acids, or, for tables with only
            # nucleotide rows, against the rows' reference bases. ethA's file
            # follows neither (2/29 aa rows and 0/1 nucleotide rows verify)
            # and stays unloaded, its rows honestly counted in
            # pf_rows_without_wt.
            mut_genes = {m["gene"] for m in muts}
            for fn in promoter_files:
                # flaw 674: the promoter stem parses through the
                # invisible-char law (flaw 673 translated the filename check
                # above, this parse below it was missed): a zero-width char
                # riding inside the stem ('katG_promoter_size-36bp\u200b')
                # missed the mut_genes match and the size regex, so the whole
                # promoter wild-type file was skipped and every row that
                # referenced it died in pf_rows_without_wt.
                stem = fn.translate(_ZW_TRANSLATE)[:-4]
                if stem not in mut_genes:
                    continue
                if gene_whitelist and stem not in gene_whitelist:
                    continue
                m_promo = re.search(r"size-(\d+)bp$", stem)
                if not m_promo:
                    continue
                promo_len = int(m_promo.group(1))
                recs_p = read_fasta(os.path.join(sp_dir, fn), is_path=True)
                if not recs_p:
                    continue
                seq_p = recs_p[0][1]
                aa_rows = [m for m in muts if m["gene"] == stem
                           and m.get("type", "AA") == "AA" and m["codon"] > 0]
                nuc_rows = [m for m in muts if m["gene"] == stem
                            and m.get("type", "AA") == "NUC"
                            and m.get("ref_nuc") in _NUC_BASES
                            and m["codon"] != 0]
                verified_aa = 0
                for m in aa_rows:
                    start = promo_len + (m["codon"] - 1) * 3
                    if 0 <= start and start + 3 <= len(seq_p):
                        obs = str(Seq(seq_p[start:start + 3].upper()).translate())
                        if obs == m["ref_aa"]:
                            verified_aa += 1
                verified_nuc = 0
                for m in nuc_rows:
                    # the SAME base the point scan reads: positive codons are
                    # gene-relative 1-based (codon 1 sits at index promo_len,
                    # exactly where the AA branch's start = promo_len +
                    # (codon - 1) * 3 puts codon 1), negatives are
                    # promoter-relative and sit upstream. The old formula,
                    # idx = promo_len + codon for every sign, read one base
                    # PAST the scanned base for positive codons, so a table
                    # whose Ref_nuc matched the base the scan actually reads
                    # failed verification and its whole wild-type file was
                    # rejected (every row dead in pf_rows_without_wt), while
                    # a one-base-shifted table could pass. Codon-0 rows are
                    # excluded the way the post-load verifier excludes them:
                    # position 0 is not a gene-relative or promoter-relative
                    # base, and verifying one against the codon-1 base let a
                    # bogus row pass the gate.
                    idx = (promo_len + m["codon"] - 1 if m["codon"] > 0
                           else promo_len + m["codon"])
                    if 0 <= idx < len(seq_p) and seq_p[idx].upper() == m["ref_nuc"]:
                        verified_nuc += 1
                # a frame is trusted when the amino-acid rows verify at >=80%,
                # or, for promoter tables that carry only nucleotide rows
                # (fabG1, eis, idsA2, thyX, nuoA, E. coli ampC), when every
                # clean nucleotide row verifies: a wrong frame would miss most
                if (aa_rows and verified_aa * 5 >= len(aa_rows) * 4) or \
                        (nuc_rows and verified_nuc == len(nuc_rows)):
                    wts[stem] = seq_p
                else:
                    # flaw 482: a promoter table whose only rows are published
                    # INDEL rows (staphylococcus pbp4-promoter carries just
                    # the -290 ins row behind the 36 bp duplication that
                    # drives cefazolin/ceftriaxone/ceftaroline resistance)
                    # has no substitution row to verify a frame with, so the
                    # gates above can never accept its wild-type file and the
                    # indel rows sat dead in pf_rows_without_wt. Accept the
                    # file when every row referencing it is an indel row and
                    # every row's span lands inside the sequence: a wrong
                    # frame or wrong file fails that span check, and the
                    # readout itself stays evidence-based (a deletion fires
                    # only on a real query gap, an insertion only on a real
                    # query-only stretch matching the row's own bases).
                    indel_rows = [m for m in muts if m["gene"] == stem
                                  and (m.get("ins") or m.get("ins_aas")
                                       or m.get("del_len") or m.get("del_alts"))]
                    if indel_rows and not aa_rows and not nuc_rows:

                        def _indel_span_ok(mv, _seq=seq_p, _promo=promo_len):
                            off = _promo + (mv["codon"] - 1 if mv["codon"] > 0
                                            else mv["codon"])
                            if mv.get("del_len"):
                                span = mv["del_len"]
                            elif mv.get("del_alts"):
                                # flaw 489: the fallback gate counted only
                                # ins / ins_aas / del_len rows, so a promoter
                                # whose ONLY rows are the multi-token deletion
                                # shape (del_alts; the row's del_len stays None
                                # and del_alts carries the list) failed the
                                # `indel_rows` test and its wild-type file never
                                # loaded -- the same dead-promoter shape flaw
                                # 482 fixed for single-token rows, reached by
                                # flaw 483's alternative-stretch tables (a
                                # rebuilt PointFinder table whose promoter
                                # carries only del-alternative rows). Its span
                                # is the LONGEST alternative, not the first
                                # token the del_len fast path kept.
                                span = max(len(t) for t in mv["del_alts"])
                            elif mv.get("ins_aas"):
                                span = max(len(t) for t in mv["ins_aas"]) * 3
                            else:
                                span = max(len(t) for t in mv["res_nucs"])
                            return 0 <= off and off + span <= len(_seq)

                        if all(_indel_span_ok(m2) for m2 in indel_rows):
                            wts[stem] = seq_p
            # A NUC row's Ref_nuc should match the bundled wild-type at the
            # position the point scan actually reads (positive positions read
            # 0-based: promo + codon - 1). A row that disagrees with its own
            # reference allele can never be read as wild-type: the shipped
            # salmonella table carries CYS-1192 with Ref C against a wild-type
            # file that holds G there, so every wild-type genome scanned fell
            # silently into nucs_read_other, a bucket that claims a real
            # unexplained base change. Verify at load and surface the
            # contradiction; the scan then classifies a sample base matching
            # the bundled wild-type as wild-type.
            nuc_by_key = {}
            for m in muts:
                if m.get("type", "AA") == "NUC":
                    nuc_by_key.setdefault(m.get("wt_key", m["gene"]), []).append(m)
            for gene, seq_g in wts.items():
                rows_g = nuc_by_key.get(gene)
                if not rows_g:
                    continue
                # flaw 687: the length regex reads BOTH spellings (hyphen and
                # underscore): an underscore-spelled stem used to compute
                # promo_len = 0 and every row read the wrong base.
                m_promo = re.search(r"[-_]promoter[-_]size-(\d+)bp$", gene)
                promo_len = int(m_promo.group(1)) if m_promo else 0
                for m in rows_g:
                    codon = m["codon"]
                    if codon == 0:
                        # codon 0 is meaningless in every frame and the loader
                        # now rejects it: nothing to verify
                        continue
                    if codon < 0 and promo_len == 0:
                        # flaw 502: a NEGATIVE position is promoter-relative
                        # numbering; on a gene whose wild-type record carries
                        # no promoter segment it names a base the scan can
                        # never read (the scan folds it into the zero-codon
                        # bucket and moves on). That is the same
                        # table-vs-reference contradiction as the mismatches
                        # this loop surfaces - flag it, never verify silently.
                        self.pf_codon_out_of_range.append(
                            f"{sp}/{gene} codon {codon} is promoter-relative "
                            "but the wild-type record carries no promoter "
                            "segment, so the scan never reads it")
                        continue
                    wt_pos = promo_len + codon - 1 if codon > 0 else promo_len + codon
                    if not (0 <= wt_pos < len(seq_g)):
                        # flaw 495: a positive codon, or a promoter-relative
                        # negative one, landing outside the wild-type record
                        # is a table-vs-reference contradiction exactly like
                        # the ref-base mismatches this loop surfaces. Skip
                        # the verification, but say so; a rebuilt table with
                        # shifted or renumbered codons used to verify
                        # nothing and leave no trace at all.
                        self.pf_codon_out_of_range.append(
                            f"{sp}/{gene} codon {codon} lies outside the "
                            f"{len(seq_g)} bp wild-type record")
                        continue
                    # flaw 481: a deletion row carries no reference base ('-'
                    # is a shape marker, not a claim), so its check instead
                    # verifies the DELETED bases against the wild-type at the
                    # span the scan reads. The shipped neisseria rpsE 78 row
                    # names GTT where the wild type holds AGT (the published
                    # V27 deletion sits at 79-81, so the table's own position
                    # is off by one): flagged like every other shipped
                    # contradiction, and the readout stays evidence-based.
                    del_len = m.get("del_len")
                    if del_len:
                        wt_bases = seq_g[wt_pos:wt_pos + del_len].upper().replace("U", "T")
                        # flaw 509: an ambiguous wild-type base verifies nothing
                        # (the same law the AA loop below already applies); a
                        # contradiction claim needs a readable wild type
                        if any(c not in "ACGTU" for c in wt_bases):
                            continue
                        if wt_bases != m["res_nucs"][0]:
                            self.pf_nuc_ref_mismatch.append(
                                f"{sp}/{gene} codon {codon}: table del "
                                f"{m['res_nucs'][0]} vs wild-type {wt_bases}")
                        continue
                    if m.get("ins"):
                        # flaw 482: an insertion row claims no reference base
                        continue
                    wt_base = seq_g[wt_pos].upper()
                    # flaw 509: an ambiguous wild-type base verifies nothing;
                    # flagging "table A vs wild-type N" asserts a contradiction
                    # the record does not make (the AA loop already skips these)
                    if wt_base not in "ACGTU" or len(wt_base) != 1:
                        continue
                    if m["ref_nuc"] != wt_base:
                        self.pf_nuc_ref_mismatch.append(
                            f"{sp}/{gene} codon {codon}: table Ref "
                            f"{m['ref_nuc']} vs wild-type {wt_base}")
            # flaw 478: the amino-acid rows get the same check the NUC rows
            # got above. A shipped AA row whose Ref_codon does not match the
            # bundled wild-type codon it names can never be read as wild-type,
            # so every clean wild-type genome scanned fell silently into
            # codons_read_other, the bucket that claims a real unexplained
            # substitution. Klebsiella's ompK36 alone carries seven such rows
            # (codons 49/183/184/260/354 name D/G/A/A/S against a wild type
            # that translates N/A/T/Y/V) and acrR 197 another (ref L against
            # wild-type F). Verify at load and surface the contradiction; the
            # scan then classifies a sample codon matching the bundled
            # wild-type as wild-type.
            aa_by_key = {}
            for m in muts:
                if m.get("type", "AA") == "AA":
                    aa_by_key.setdefault(m.get("wt_key", m["gene"]), []).append(m)
            for gene, seq_g in wts.items():
                rows_g = aa_by_key.get(gene)
                if not rows_g:
                    continue
                # flaw 687: the length regex reads BOTH spellings (hyphen and
                # underscore): an underscore-spelled stem used to compute
                # promo_len = 0 and every row read the wrong base.
                m_promo = re.search(r"[-_]promoter[-_]size-(\d+)bp$", gene)
                promo_len = int(m_promo.group(1)) if m_promo else 0
                for m in rows_g:
                    codon = m["codon"]
                    if codon <= 0:
                        # the scan reads positive codons only: negative codons
                        # are promoter-relative NUC positions, codon 0 never
                        continue
                    if m.get("ins_aas"):
                        # flaw 482: an insertion row claims no reference aa
                        continue
                    start = promo_len + (codon - 1) * 3
                    if not (0 <= start and start + 3 <= len(seq_g)):
                        # flaw 495: same surface as the NUC loop above - a
                        # codon beyond the wild-type gene length used to be
                        # silently skipped instead of reported
                        self.pf_codon_out_of_range.append(
                            f"{sp}/{gene} codon {codon} lies outside the "
                            f"{len(seq_g)} aa wild-type record")
                        continue
                    wt_codon = seq_g[start:start + 3].upper()
                    if any(c not in "ACGT" for c in wt_codon):
                        # an ambiguous wild-type base verifies nothing
                        continue
                    wt_aa = str(Seq(wt_codon).translate())
                    if m["ref_aa"] != wt_aa:
                        self.pf_aa_ref_mismatch.append(
                            f"{sp}/{gene} codon {codon}: table ref "
                            f"{m['ref_aa']} vs wild-type {wt_aa}")
            self.species_tables[sp] = wts
            self.mutation_tables[sp] = muts
            self.pf_gene_counts[sp] = len(wts)
            self.pf_rows_without_wt[sp] = sum(1 for m in muts if isinstance(m, dict)
                                           and m.get("gene") not in wts)

# -----------------------------------------------------------------------------
# Stage A: k-mer seeding index
# -----------------------------------------------------------------------------
_LUT = np.full(256, 5, dtype=np.uint8)
for _c, _v in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
    _LUT[ord(_c)] = _v

def _pack_kmers(codes):
    """All forward k-mers packed into uint64, plus a bad mask.

    A k-mer window that contains any non-ACGT code is flagged in `bad` (the
    packed value itself still carries a digit-5 code, it is not zeroed);
    callers drop bad windows before using the packed key.
    """
    # flaw 530: codes that are not a numpy array cannot be packed, so the
    # sequence reads as too short (None, None), instead of a TypeError on len
    if not isinstance(codes, np.ndarray):
        return None, None
    n = len(codes)
    if n < K:
        return None, None
    packed = np.zeros(n - K + 1, dtype=np.uint64)
    for j in range(K):
        packed += codes[j:n - K + 1 + j].astype(np.uint64) << np.uint64(2 * (K - 1 - j))
    # windows containing N get code 5 -> value >= 2^(2*(K-1)) * 5... mark via mask
    bad = np.zeros(n - K + 1, dtype=bool)
    nonacgt = (codes > 3).astype(np.int8)
    cs = np.cumsum(np.concatenate(([0], nonacgt)))
    for j in range(K):
        bad |= (cs[j + 1:n - K + 2 + j] - cs[j:n - K + 1 + j]) > 0
    return packed, bad

def _pack_kmers_masked(codes, ignore):
    """Spaced-seed variant of _pack_kmers: pack only the kept positions of each
    K-window, so a window whose mismatches all sit on ignored positions still
    hashes to the allele's key. The bad flag keeps the whole-window rule: a
    window with any non-ACGT base never enters the index, on either side, so a
    masked seed can only match where every base of the window is ACGT."""
    # flaw 530: an ignore mask that is not a collection reads as no ignored
    # positions, so every window position is kept, instead of a TypeError on
    # the membership test; and codes that are not a numpy array pack nothing
    if not isinstance(ignore, (list, tuple, set, frozenset, np.ndarray)):
        ignore = ()
    if not isinstance(codes, np.ndarray):
        return None, None
    # flaw 711: a mask ENTRY that is not a clean int in [0, K) must not
    # silently change what gets masked. The flaw 530 law guards the mask's
    # SHAPE, but its entries passed through raw, so the same masked-seed
    # request produced different indexes depending on the entry's junk: a
    # bool slipped in and masked (Python treats True as 1, the flaw 564 law
    # says a bool is not a number), a float or a negative or an
    # out-of-range int silently un-masked EVERY position, and a string entry
    # ("0") did too. The rescue pass then packed a full unmasked 15-mer
    # index while the caller believed it was running the spaced-seed one.
    # An entry that is not a clean int in range masks nothing (the honest
    # no-op, the same spirit flaw 530 reads garbage masks with); a bool is
    # never an int here.
    _ignore_clean = set()
    for _j in ignore:
        if isinstance(_j, bool) or not isinstance(_j, int):
            continue
        if 0 <= _j < K:
            _ignore_clean.add(_j)
    ignore = _ignore_clean
    keep = [j for j in range(K) if j not in ignore]
    if not keep:
        raise ValueError("spaced-seed mask must keep at least one position")
    n = len(codes)
    if n < K:
        return None, None
    packed = np.zeros(n - K + 1, dtype=np.uint64)
    for bit, j in enumerate(keep):
        packed += codes[j:n - K + 1 + j].astype(np.uint64) << np.uint64(2 * (len(keep) - 1 - bit))
    bad = np.zeros(n - K + 1, dtype=bool)
    nonacgt = (codes > 3).astype(np.int8)
    cs = np.cumsum(np.concatenate(([0], nonacgt)))
    for j in range(K):
        bad |= (cs[j + 1:n - K + 2 + j] - cs[j:n - K + 1 + j]) > 0
    # masked keys are 4^12-specific, but a window whose kept positions use
    # fewer than three distinct bases is degenerate: its key matches junk at
    # orders of magnitude above the random rate (a poly-A/T stretch yields a
    # handful of keys that light up every A/T-masked window in the genome --
    # a real family, blaOXA, threw a 124-seed cluster on pure random DNA this
    # way). Mark those windows bad on BOTH the index and the query side, so
    # the rescue only ever seeds on keys with real specificity. Exact keys
    # keep their own long-standing rule (canon == 0 drops only all-A/T).
    if len(keep) >= 3:
        counts = np.zeros((4, n - K + 1), dtype=np.int16)
        for j in keep:
            cc = codes[j:n - K + 1 + j]
            for v in range(4):
                counts[v] += cc == v
        bad |= counts.astype(bool).sum(axis=0) < 3
    return packed, bad

class GenomeIndex:
    """Canonical k-mer index over a list of contigs: strand-resolved lookup in
    stage B. Memory scales with genome size; k-mers matching more than
    MAX_POS_PER_KMER positions are treated as low-complexity noise and dropped.
    A k-mer whose packed value is 0 (A/T homopolymer windows) is excluded from
    both the index and the queries: it carries no specificity and would only
    ever hit the low-complexity cap.

    mask (optional tuple of ignored 0-based window positions) builds a
    spaced-seed index instead of an exact one: used only by the detect_alleles
    rescue pass for families that gathered zero exact seeds."""

    def __init__(self, contigs, mask=None):
        # flaw 472: soft-masked (lowercase) FASTA is a standard convention
        # (repeat regions written in lowercase), but _LUT maps only uppercase
        # ACGT, so every lowercase window carried the "bad" code and the
        # canonical k-mer index came back EMPTY - a gene sitting inside a
        # soft-masked region seeded nothing and was silently missed by any
        # direct API consumer. The app path never saw it (read_fasta
        # uppercases), but the engine is the reusable surface: normalize
        # here once, so the index AND the alignment stage that slices these
        # same strings agree on the bases.
        # flaw 535: a contigs argument that is not a list/tuple is not a
        # genome to index, so the index builds empty (and finds nothing),
        # instead of a TypeError on the unpacking
        if not isinstance(contigs, (list, tuple)):
            contigs = []
        _norm_contigs = []
        for entry in contigs:
            # flaw 554: an entry that is not a (name, seq) pair of two strings
            # reads as no contig instead of an AttributeError or TypeError
            # mid-build (None/int/list/bytes seq, a bare string, a bare int,
            # or a None entry)
            if (not isinstance(entry, (tuple, list)) or len(entry) != 2
                    or not isinstance(entry[0], str)
                    or not isinstance(entry[1], str)):
                continue
            _name, _seq = entry
            _norm_contigs.append((_name, _seq.upper()))
        contigs = _norm_contigs
        self.contigs = contigs
        self.skipped_short_contigs = 0   # contigs shorter than K can hold no seeds
        keys_all, pos_all, cidx_all = [], [], []
        for ci, (name, seq) in enumerate(contigs):
            codes = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
            pf, badf = (_pack_kmers_masked(codes, mask) if mask is not None
                        else _pack_kmers(codes))
            if pf is None:
                self.skipped_short_contigs += 1
                continue
            # reverse-strand codes without materializing a revcomp string:
            # complementing A<->T and C<->G is (3 - code) for ACGT, then reverse
            codes_r = np.where(codes <= 3, 3 - codes, codes)[::-1]
            pr, badr = (_pack_kmers_masked(codes_r, mask) if mask is not None
                        else _pack_kmers(codes_r))
            # Q[i] = reverse-strand kmer hash for fwd window i: pr holds the
            # revcomp hashes of fwd windows n-K..0, so pr[::-1][i] is window i's
            # own revcomp partner
            q = pr[::-1].copy()
            bad = badf | badr[::-1].copy()
            canon = np.minimum(pf, q)
            valid = (~bad) & (canon > 0)
            keys_all.append(canon[valid])
            pos_all.append(np.flatnonzero(valid).astype(np.int64))
            cidx_all.append(np.full(int(valid.sum()), ci, dtype=np.int32))
        keys = np.concatenate(keys_all) if keys_all else np.zeros(0, dtype=np.uint64)
        pos = np.concatenate(pos_all) if pos_all else np.zeros(0, dtype=np.int64)
        cidx = np.concatenate(cidx_all) if cidx_all else np.zeros(0, dtype=np.int32)
        order = np.argsort(keys, kind="stable")
        self.keys = keys[order]
        self.pos = pos[order]
        self.cidx = cidx[order]
        self.total_bp = sum(len(s) for _, s in contigs)

    def lookup(self, query_hashes):
        """Return (key_idx, pos, cidx) arrays for every stored position of
        each matching query k-mer. K-mers matching more than
        MAX_POS_PER_KMER positions are dropped as low-complexity noise, and
        a k-mer repeated thousands of times inside the query itself is
        dropped too."""
        # flaw 555: a query that is not a numeric array (None, a list holding
        # None, a plain python list, or any object without a length) reads as
        # no hits instead of a TypeError mid-lookup
        query_hashes = np.asarray(query_hashes)
        if query_hashes.dtype.kind not in "iuf":
            return (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64),
                    np.zeros(0, dtype=np.int32))
        # flaw 576: a scalar number (7, 2.5) asarrays into a 0-d array whose
        # dtype kind passes the numeric check above, and then the len() below
        # crashed with "len() of unsized object" - a bare number names no
        # k-mer list, so it reads as no hits exactly like the flaw 555 shapes
        if query_hashes.ndim == 0:
            return (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64),
                    np.zeros(0, dtype=np.int32))
        if len(query_hashes) == 0 or len(self.keys) == 0:
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int32)
        qi = np.searchsorted(self.keys, query_hashes)
        qi_c = np.clip(qi, 0, len(self.keys) - 1)
        hit = self.keys[qi_c] == query_hashes
        idx = np.flatnonzero(hit)
        if idx.size:
            # the documented low-complexity cap: a key matching more than
            # MAX_POS_PER_KMER genome positions is noise. Each key's genome
            # copies sit in one contiguous sorted run, so the run length comes
            # from the searchsorted boundaries.
            lo = np.searchsorted(self.keys, query_hashes[idx], side="left")
            hi = np.searchsorted(self.keys, query_hashes[idx], side="right")
            keep = (hi - lo) <= MAX_POS_PER_KMER
            idx, lo, hi = idx[keep], lo[keep], hi[keep]
            # pathological query guard: the same k-mer repeated thousands of
            # times inside one allele sequence (assembler artifact) must not
            # flood the seed list either
            if idx.size:
                _, inv = np.unique(query_hashes[idx], return_inverse=True)
                cnt = np.bincount(inv)
                keep = cnt[inv] <= MAX_POS_PER_KMER
                idx, lo, hi = idx[keep], lo[keep], hi[keep]
        if idx.size == 0:
            return (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64),
                    np.zeros(0, dtype=np.int32))
        # emit EVERY stored position of each matched key, not just the first.
        # The old first-position-only lookup left every copy of a gene beyond
        # the earliest contig with zero seeds, so an identical plasmid +
        # chromosome copy pair (or a duplicated integron cassette) reported
        # one locus and silently dropped the rest.
        counts = hi - lo
        total = int(counts.sum())
        key_idx = np.repeat(idx, counts)
        starts = np.zeros(len(counts), dtype=np.int64)
        np.cumsum(counts[:-1], out=starts[1:])
        delta = np.ones(total, dtype=np.int64)
        delta[0] = lo[0]
        if len(counts) > 1:
            delta[starts[1:]] = lo[1:] - (hi[:-1] - 1)
        seq_idx = np.cumsum(delta)
        return key_idx, self.pos[seq_idx], self.cidx[seq_idx]

def allele_kmers(seq, stride=1, ignore=None):
    # flaw 472: lowercase (soft-masked) input carried the "bad" code for
    # every base, so the query produced zero keys and matched nothing
    # flaw 522: a non-string sequence (None, a number, a consumer-supplied
    # value where a sequence belongs) reads as no k-mers, the same rule
    # flaw 514 applied to read_fasta, and a stride that is not a positive
    # integer reads as the default 1, instead of a crash on .upper() or the
    # slice step
    if not isinstance(seq, str):
        return np.zeros(0, dtype=np.uint64)
    stride = stride if isinstance(stride, int) and not isinstance(stride, bool) and stride >= 1 else 1
    seq = seq.upper()
    codes = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    packed, bad = (_pack_kmers_masked(codes, ignore) if ignore is not None
                   else _pack_kmers(codes))
    if packed is None:
        return np.zeros(0, dtype=np.uint64)
    codes_r = np.where(codes <= 3, 3 - codes, codes)[::-1]
    pr, badr = (_pack_kmers_masked(codes_r, ignore) if ignore is not None
                else _pack_kmers(codes_r))
    q = pr[::-1].copy()   # pr[::-1][i] is fwd window i's own revcomp hash
    bad = bad | badr[::-1].copy()
    canon = np.minimum(packed, q)
    canon[bad] = 0
    out = canon[::stride]
    # zero-valued keys (poly-A/poly-T windows and bad windows) can never match
    # anything in the index, which excludes them by design: drop them up front
    return out[out != 0]

def _cluster_positions(positions, gap=None):
    # gap=None forces every caller to pass SEED_CLUSTER_GAP_GENE or
    # SEED_CLUSTER_GAP_POINT explicitly; a silent default could drift from the constants
    """Split positions into clusters, merging anything within `gap` bp.

    Returns (start, end, count) tuples over the sorted unique positions, where
    count is the number of distinct seed positions in the cluster.
    """
    # flaw 528: positions that are not a collection of numbers read as no
    # seed positions (no clusters), non-numeric entries inside a collection
    # are dropped, and a gap that is not a real number cannot merge anything
    # (reads as 0), instead of a TypeError or a ufunc error on the diff
    if not isinstance(positions, (list, tuple, set, frozenset, np.ndarray)):
        return []
    vals = [p for p in positions
            if isinstance(p, (int, float, np.integer, np.floating))
            and not isinstance(p, bool)
            and p == p
            and -float("inf") < p < float("inf")]
    if not vals:
        return []
    gap = gap if isinstance(gap, (int, float, np.integer, np.floating)) and not isinstance(gap, bool) else 0
    positions = np.sort(np.unique(np.asarray(vals)))
    breaks = np.flatnonzero(np.diff(positions) > gap)
    starts = np.concatenate(([0], breaks + 1))
    ends = np.concatenate((breaks + 1, [len(positions)]))
    return [(positions[s], positions[e - 1], e - s) for s, e in zip(starts, ends)]

# -----------------------------------------------------------------------------
# Stage B: alignment
# -----------------------------------------------------------------------------
# match/mismatch/gap scores tuned like BLASTN rewards-vs-penalties and verified
# on the 6-record benchmark (they separate true alleles from ~80% homologs)
_ALIGNER = PairwiseAligner(mode="local",
                           match_score=2.0, mismatch_score=-1.37,
                           open_gap_score=-5.13, extend_gap_score=-0.47)
# gene-level scoring is looser on purpose: short protein-coding wild types need
# milder gap penalties than full alleles, and this pair separates true codon
# spans from paralog noise in the benchmark
# flaw 483: the point readout needs the WHOLE wild-type gene aligned, so the
# mode is semiglobal (global with the TARGET's end gaps free): the query ends
# are forced to align instead of being dropped, which is what a local mode
# did with a trailing codon that mismatches the sample in all three bases
# (the klebsiella ramR stop codon at 195: the published *195K marker sat in a
# codon the local alignment simply discarded, so it could never fire). Free
# target-end gaps also mean a sample insertion hanging past the gene end
# stays unaligned rather than posing as a scored gap, so no phantom insertion
# call appears at the boundary.
# (Biopython names a gap in the TARGET an "insertion" gap, so the target's
# end gaps are the end-insertion category; the query's own end gaps stay
# costly so the full query is forced to align.)
_POINT_ALIGNER = PairwiseAligner(mode="global", match_score=2.0, mismatch_score=-1.0,
                                 open_gap_score=-5.0, extend_gap_score=-0.5,
                                 open_end_insertion_score=0.0,
                                 extend_end_insertion_score=0.0)

def _align_stats(allele, region, min_block_bp=1):
    """Local alignment allele vs region -> (identity, coverage, aligned_len, t_start, t_end).
    Blocks shorter than min_block_bp are ignored for every stat (default: all count)."""
    # flaw 529: an allele or region that is not a non-empty string cannot be
    # aligned, so it reads as no confident call (the same tuple the aligner's
    # own guard returns), instead of a TypeError from the aligner or a
    # "sequence has zero length" ValueError
    if not isinstance(allele, str) or not isinstance(region, str) or not allele or not region:
        return 0.0, 0.0, 0, 0, 0, 0
    # flaw 689: the alignment reads through the soft-mask law end to end
    # (the same law the seed paths follow since flaw 472): the contig side is
    # uppercased by the index and the seeds by allele_kmers, but the
    # alignment compared the reference string AS GIVEN, so a lowercase
    # (soft-masked) reference .fsa seeded fine, found its locus, and then
    # mismatched every base against the uppercase sample - identity
    # collapsed to zero and every gene in that file never called.
    allele = allele.upper()
    region = region.upper()
    # flaw 557: a min_block_bp that is not a real positive int (None, a
    # string, a list, a float, a bool) crashed the block loop with a
    # TypeError on the `<` comparison, or silently filtered on a float
    # threshold no caller asked for; it reads as the built-in default (every
    # block counts), the same contract flaw 553 set for the allele cap
    if not isinstance(min_block_bp, int) or isinstance(min_block_bp, bool) or min_block_bp < 1:
        min_block_bp = 1
    try:
        aln = _ALIGNER.align(allele, region)[0]
    except (OverflowError, IndexError):
        # astronomically many optimal alignments (repetitive region): treat as no confident call
        return 0.0, 0.0, 0, 0, 0, 0
    if len(aln.aligned[0]) == 0 or len(aln.aligned[1]) == 0:
        # a local alignment can score <= 0 and carry no aligned blocks at all
        return 0.0, 0.0, 0, 0, 0, 0
    # min_block_bp lets CALLERS ask for long-block-only stats. The primary
    # scan uses the default (every block counts): its thresholds are
    # calibrated on the bundled benchmark, where pEK499's catB3 needs its
    # short-block tail counted to stay a detected call. A -3.0 mismatch
    # experiment that kills noise chains outright broke exactly that call
    # (coverage 93.7% -> 70.3%, detected -> partial), so the noise chain is
    # handled at the acceptance layer instead, not by re-tuning the aligner.
    # Masked re-alignments (extra rounds) pass MIN_HOMOLOGY_BLOCK_BP: without
    # a primary seed cluster vouching for the locus, short ~60%-identity
    # blocks are chain noise (a random 800 bp query vs random junk built a
    # 59-block alignment at 0.65 block identity).
    matches = 0
    aligned = 0
    t0 = t1 = None
    a_arr = np.frombuffer(allele.encode(), dtype=np.uint8)
    r_arr = np.frombuffer(region.encode(), dtype=np.uint8)
    for (qs, qe), (ts, te) in zip(*aln.aligned):
        if int(qe - qs) < min_block_bp:
            continue
        # flaw 470: an ambiguous base is not evidence of identity. The shipped
        # reference alleles carry IUPAC codes (24 of 6,424 records: N runs in
        # otr(C), ere(B), mcr-1.23, aph(3')-Ia_4, blaTEM-131, blaZ_9, cphA4,
        # tet(43), ...), and draft assemblies are soft-masked with the same N
        # runs. Byte equality scored an allele N against a genome N as a
        # MATCH, so the aligner preferred aligning the two ambiguity runs and
        # the identity stat collected those pairs as evidence: a 40-bp N run
        # added 3.3 identity points in a probe (88.1% reported vs 84.8%
        # honest), enough to relabel an honest partial call "detected" at the
        # 90% gate. Only an unambiguous reference base matching the genome
        # base counts here; ambiguous-vs-anything positions still count in
        # the aligned span (they consume allele length for coverage) but earn
        # no match.
        q_blk = a_arr[qs:qe]
        r_blk = r_arr[ts:te]
        matches += int(np.sum((q_blk == r_blk) & np.isin(q_blk, _ACGT_BYTES)))
        aligned += int(qe - qs)   # block coords are numpy ints: keep them out
        if t0 is None:
            t0 = int(ts)
        t1 = int(te)
    if aligned == 0 or t0 is None:
        return 0.0, 0.0, 0, 0, 0, 0
    if aligned < MIN_ALIGNED_BP:
        # a sub-100 bp alignment is noise: random short exact matches clear the
        # identity floors easily (a 16 bp block is 100% identical whenever it
        # is exact) and would ship as low-confidence rows
        return 0.0, 0.0, 0, 0, 0, 0
    # every number leaving here is a plain Python number: numpy int64/float64
    # leak through int/int division and are not JSON-serializable, so the
    # report exporter's default=str turned numeric fields into strings
    identity = matches / aligned
    coverage = aligned / len(allele)
    return identity, coverage, matches, aligned, t0, t1

def _align_in_region(allele, region, min_block_bp=1):
    """Best local match of allele in a region STRING, either strand.
    Returns (identity, coverage, t_start, t_end, strand); the t coords are
    0-based half-open on the FORWARD strand of the region itself."""
    fwd = _align_stats(allele, region, min_block_bp)
    rev = _align_stats(_rc_cached(allele), region, min_block_bp)
    # one comparison decides both the strand and which stats travel onward, so
    # the two can never drift apart in a future edit
    fwd_better = (fwd[0], fwd[1]) >= (rev[0], rev[1])
    identity, coverage, matches, aligned, t0, t1 = (fwd if fwd_better else rev)
    # t0..t1 is already the forward-contig span where the matching orientation sits
    return {"identity": identity, "coverage": coverage, "matches": matches,
            "aligned": aligned, "t0": t0, "t1": t1,
            "strand": "+" if fwd_better else "-"}

# -----------------------------------------------------------------------------
# The detector
# -----------------------------------------------------------------------------
def _empty_refdb():
    """flaw 536: a database argument with no family_index attribute screens
    nothing; this shell carries the empty tables the two detector stages
    read, so the scan walks zero families and zero species exactly as it
    would with an allele-free database, instead of an AttributeError."""
    shell = object.__new__(ReferenceDB)
    shell.family_index = {}
    shell.alleles = []
    shell.species_tables = {}
    shell.mutation_tables = {}
    shell.pf_species_requested = []
    shell.pf_tables_missing = []
    shell.pf_rows_skipped = 0
    shell.pf_gene_counts = {}
    return shell


def _contig_pair(contigs, ci):
    # flaw 551: a contig entry that is not a (name, sequence) pair (a None, a
    # bare name, a three-tuple a damaged index file carries) cannot back a hit,
    # a report row or a masked-rescue rebuild; read it as no contig instead of
    # an unpacking TypeError/ValueError ending the scan
    if not isinstance(contigs, (list, tuple)):
        return None
    if isinstance(ci, bool) or not isinstance(ci, int) or not 0 <= ci < len(contigs):
        return None
    entry = contigs[ci]
    if not isinstance(entry, (list, tuple)) or len(entry) != 2:
        return None
    name, seq = entry
    if not isinstance(name, str) or not isinstance(seq, str):
        return None
    return name, seq


def _index_total_bp(genome_index):
    """flaw 645: the masked-rescue gate and the scan stats read the genome
    index's total_bp, but the flaw 536 guard above only checks lookup and
    contigs: an index object that carries those two and lost (or never had)
    its size crashed the WHOLE allele scan with AttributeError at the gate,
    and one whose total_bp lost its number shape crashed it with TypeError on
    the comparison (a damaged GenomeIndex subclass or a hand-built shell).
    The size reads through the working laws: a bool, a non-number, a
    non-finite float or a negative count reads as no readable size, and the
    caller treats no readable size as "no masked rescue" (the rescue is an
    optimization; the exact-seed scan still runs) and reports
    genome_bp_indexed 0 / masked_rescue_skipped_genome True."""
    if not hasattr(genome_index, "total_bp"):
        return None
    v = genome_index.total_bp
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return None
    try:
        finite = -float("inf") < float(v) < float("inf")
    except (OverflowError, ValueError):
        return None
    if not finite or v < 0:
        return None
    return v


def _usable_contig_pairs(contigs):
    # flaw 551: the masked-rescue rebuild only ever sees usable (name, seq)
    # pairs; damaged entries read as contigs that are not there
    pairs = []
    if isinstance(contigs, (list, tuple)):
        for ci in range(len(contigs)):
            pair = _contig_pair(contigs, ci)
            if pair is not None:
                pairs.append(pair)
    return pairs


def _norm_allele(a):
    # flaw 552: an allele record that is not a dict, or a dict missing its
    # sequence, gene, name or accession key, reads as an empty allele (no
    # k-mers, no seeds, no hit) instead of a TypeError/KeyError ending the scan
    if not isinstance(a, dict):
        a = {}
    pheno = a.get("pheno")
    if not isinstance(pheno, dict):
        pheno = {}
    out = {}
    for key in ("name", "gene", "accession", "seq", "cls"):
        value = a.get(key)
        out[key] = value if isinstance(value, str) else ""
    out["pheno"] = pheno
    return out


def _norm_alleles(rows):
    # flaw 552: an alleles collection that is not a list reads as no alleles
    if not isinstance(rows, (list, tuple)):
        return []
    return [_norm_allele(a) for a in rows]

def detect_alleles(genome_index, refdb, max_alleles_per_family=MAX_ALLELES_PER_FAMILY):
    """Stage A+B: k-mer seeding, then Smith-Waterman confirmation.
    max_alleles_per_family caps how many of a family's alleles (ranked by seed
    density) get aligned per candidate region. Families that gathered zero
    exact seeds get one spaced-seed rescue pass (see the flaw 439 comment on
    the rescue block). Returns (hits, scan_stats)."""
    # flaw 536: a database that is not a ReferenceDB screens nothing (the
    # same empty scan an allele-free database gets), and a genome index that
    # is not a GenomeIndex has no genome to search: both return zeroed stats
    # instead of an AttributeError on their attributes
    if not hasattr(refdb, "family_index"):
        refdb = _empty_refdb()
    # flaw 620: a family_index that exists but lost its dict shape (None, a
    # string, a number a damaged cache or a hand-edited reference carries)
    # crashed the screen twice: the family walk's .items() raised
    # AttributeError, and the zeroed-stats branch's len() raised TypeError on
    # a number. The flaw 536 law reads a shape the index no longer carries as
    # NO families indexed: the same empty scan an allele-free database gets.
    if not isinstance(refdb.family_index, dict):
        refdb = _empty_refdb()
    if not (hasattr(genome_index, "lookup") and hasattr(genome_index, "contigs")):
        return [], {"families_total": len(refdb.family_index),
                    "families_with_seeds": 0, "families_rescued": 0,
                    "masked_rescue_built": False,
                    "masked_rescue_skipped_genome": False,
                    "alignments_done": 0, "regions_skipped_too_large": 0,
                    "seeds_looked_up": 0}
    families = sorted(refdb.family_index.items())  # deterministic order across runs
    # flaw 548: a family record that is not a collection of allele positions
    # (a None, a number, a bare string a damaged index file carries) reads as
    # a family with NO members, and members that are not valid allele
    # positions (a bool, an out-of-range index) are dropped: the family then
    # finds no seeds and is skipped, instead of a TypeError from len(), the
    # loop or the allele lookup, in the seed pass, the masked-rescue pass and
    # the ranking pass alike
    # flaw 553: a cap that is not a positive integer (None, a string, a
    # float, a list, zero or negative) reads as the built-in default instead
    # of a TypeError at the cap comparison or a slice error in the shortlist
    if (not isinstance(max_alleles_per_family, int)
            or isinstance(max_alleles_per_family, bool)
            or max_alleles_per_family <= 0):
        max_alleles_per_family = MAX_ALLELES_PER_FAMILY

    # flaw 552: every allele read below goes through the normalized view
    _alleles_view = _norm_alleles(getattr(refdb, "alleles", None))
    _n_alleles = len(_alleles_view)
    families = [
        (fam, [ai for ai in (idxs if isinstance(idxs, (list, tuple)) else ())
               if isinstance(ai, int) and not isinstance(ai, bool)
               and 0 <= ai < _n_alleles])
        for fam, idxs in families]
    # 1. gather family k-mer queries
    fam_ids, hashes = [], []
    for fi, (fam, idxs) in enumerate(families):
        seen = set()
        stride = (STRIDE_SMALL if len(idxs) <= STRIDE_SMALL_MAX else
                  (STRIDE_MEDIUM if len(idxs) <= STRIDE_MEDIUM_MAX else STRIDE_LARGE))
        for ai in idxs:
            for h in allele_kmers(_alleles_view[ai]["seq"], stride=stride):
                if h:   # belt and braces: allele_kmers drops zero keys, but the
                        # index must never meet one even if that changes
                    seen.add(int(h))
        if not seen:
            continue
        arr = np.fromiter(seen, dtype=np.uint64, count=len(seen))
        fam_ids.append(fi)
        hashes.append(arr)
    if not hashes:
        return [], {"families_total": len(families), "families_with_seeds": 0,
                    "families_rescued": 0, "masked_rescue_built": False,
                    "masked_rescue_skipped_genome": False,
                    "alignments_done": 0, "regions_skipped_too_large": 0,
                    "seeds_looked_up": 0}
    hash_cat = np.concatenate(hashes)
    fam_of = np.concatenate([np.full(len(h), f, dtype=np.int32)
                             for f, h in zip(fam_ids, hashes)])
    hit_idx, positions, cidx = genome_index.lookup(hash_cat)

    # 2. per family, cluster matched genome positions. Exact-seed positions and
    # masked-rescue positions are kept in SEPARATE stores (flaw 450): clustering
    # the merge let a large family's masked seeds -- dense enough to appear all
    # over the contig -- weld the real locus cluster and every junk hit into one
    # genome-wide blob that the span check then skipped wholesale, so even a
    # PERFECT reference allele (blaOXA-48_1 at 100% on its own benchmark
    # plasmid) was never aligned while a parse-isolated singleton family fired
    # a 99.2% call at the same locus.
    fam_positions = defaultdict(list)
    fam_positions_masked = defaultdict(list)
    for hi_pos, pos, ci in zip(hit_idx, positions, cidx):
        fam_positions[int(fam_of[hi_pos])].append((pos, int(ci)))

    # flaw 439 rescue, widened by flaw 441: an allele whose mismatches sit
    # closer together than K bp (one every ~10 bp is the real spacing in
    # divergent variant families) shares NO exact 15-mer with the genome, so
    # its family gathers zero seeds -- or only a trigger-less sliver from a
    # clean stretch (a plasmid tail after the last mismatch: 11 exact seeds,
    # never MIN_FAMILY_SEEDS) -- and vanishes from the report even at ~90%
    # identity and full coverage, while the same mutation count clustered in
    # one block aligns to a clean detected call. Visibility was decided by
    # mutation spacing, not by identity, which breaks the reporting floor this
    # tool promises (>=70% identity is supposed to surface).
    #
    # A per-family gate ("rescue families that cannot pass the seed trigger")
    # is not enough: one clean copy makes the family "qualify" while a second,
    # divergent copy on another contig stays invisible (the rev+exact probe).
    # So the spaced-seed gather runs for EVERY family and its positions merge
    # into the same per-family lists: the ordinary cluster trigger then sees
    # the clean copies AND the divergent ones, and the unchanged
    # Smith-Waterman confirmation decides every call. Inflated seed counts on
    # exact copies are harmless: a dense cluster is exactly what the
    # tandem-array rule already accepts, and the mask-realign walk still
    # bounds copies per cluster. Junk genomes stay quiet: masked seeds are
    # ~4^12 specific, so random clusters never reach the trigger.
    #
    # The point scan deliberately gets no rescue: a wild-type gene diverged
    # this far is the wrong species reference, not a missed mapping.
    def _can_pass_trigger(plist):
        # flaw 486: the trigger clustered positions with the contig index
        # thrown away, so seeds from DIFFERENT contigs merged into one
        # cluster. Short plasmid contigs all start near coordinate 0, so
        # their seed bands interleave naturally: 10 seeds on contig A and
        # 10 on contig B at overlapping coordinates read as one cluster of
        # 20, the trigger passed, and the rescue bookkeeping credited a
        # qualifying locus that exists on neither contig (the per-contig
        # clusters the scan actually aligns each hold 10). Cluster per
        # contig, exactly the way the cluster walk below does, and require
        # ONE contig's cluster to pass on its own.
        if not plist:
            return False
        by_contig_t = defaultdict(list)
        for p, ci in plist:
            by_contig_t[ci].append(p)
        for positions_t in by_contig_t.values():
            for _c0, _c1, cnt in _cluster_positions(np.array(positions_t),
                                                    gap=SEED_CLUSTER_GAP_GENE):
                if cnt >= MIN_FAMILY_SEEDS:
                    return True
        return False

    exact_qualifies = [False] * len(families)
    rescued = set()
    masked_index = None
    # flaw 645: the size reads through _index_total_bp, never raw off the
    # index: an object that passed the flaw 536 guard but lost its size
    # crashed here with AttributeError, and a non-numeric size with TypeError
    _index_bp = _index_total_bp(genome_index)
    if _index_bp is not None and _index_bp <= MASKED_INDEX_MAX_BP:
        masked_index = GenomeIndex(_usable_contig_pairs(genome_index.contigs), mask=SPACED_MASK_IGNORE)
        m_fids, m_hashes = [], []
        for fi, (fam, idxs) in enumerate(families):
            # full density, deliberately NOT the family's usual sampling stride:
            # which masked windows survive depends on where the mismatches sit
            # relative to each window start, and a stride that aliases the
            # mismatch spacing (stride 10 against a mismatch every 10 bp, the
            # real divergent-variant case) samples only dead phases and finds
            # nothing. Only stride 1 is safe here.
            seen = set()
            for ai in idxs:
                for h in allele_kmers(_alleles_view[ai]["seq"], stride=1,
                                      ignore=SPACED_MASK_IGNORE):
                    if h:   # belt and braces, as in the primary pass above
                        seen.add(int(h))
            if not seen:
                continue
            exact_qualifies[fi] = _can_pass_trigger(fam_positions.get(fi))
            m_fids.append(fi)
            m_hashes.append(np.fromiter(seen, dtype=np.uint64, count=len(seen)))
        if m_hashes:
            m_cat = np.concatenate(m_hashes)
            m_of = np.concatenate([np.full(len(h), f, dtype=np.int32)
                                   for f, h in zip(m_fids, m_hashes)])
            m_hit, m_pos, m_ci = masked_index.lookup(m_cat)
            for hi_pos, pos, ci in zip(m_hit, m_pos, m_ci):
                fam_positions_masked[int(m_of[hi_pos])].append((pos, int(ci)))
            # "rescued" keeps its meaning: a family whose exact seeds could
            # never pass the trigger but whose merged (masked) seeds now can.
            for fi in m_fids:
                if not exact_qualifies[fi] and _can_pass_trigger(
                        list(fam_positions.get(fi, []))
                        + list(fam_positions_masked.get(fi, []))):
                    rescued.add(fi)

    hits = []
    alignments_done = 0
    regions_below_identity = 0
    regions_skipped = 0
    clusters_skipped_seeds = 0
    clusters_skipped_span = 0
    wide_clusters_split = 0
    tandem_arrays_accepted = 0
    copies_capped = 0
    families_alleles_capped = 0
    shortlisted_ids = set()
    loci_deduped = 0
    for fi in sorted(set(fam_positions) | set(fam_positions_masked)):
        fam, idxs = families[fi]
        # flaw 548: a memberless family reads as length 0 here too
        fam_len = max((len(_alleles_view[i]["seq"]) for i in idxs), default=0)
        plist = (list(fam_positions.get(fi, []))
                 + list(fam_positions_masked.get(fi, [])))
        # cluster the exact seeds first (the tight real-locus clusters the
        # merge used to drown), then the masked-only clusters, dropping any
        # masked cluster that merely restates an exact cluster's locus (it
        # would re-align the same span for nothing)
        by_contig = defaultdict(list)
        for pos, ci in fam_positions.get(fi, []):
            by_contig[ci].append(pos)
        cand = []
        for ci, positions_c in by_contig.items():
            for c0, c1, cnt in _cluster_positions(np.array(positions_c), gap=SEED_CLUSTER_GAP_GENE):
                cand.append((int(ci), int(c0), int(c1), int(cnt)))
        by_contig_m = defaultdict(list)
        for pos, ci in fam_positions_masked.get(fi, []):
            by_contig_m[ci].append(pos)
        for ci, positions_c in by_contig_m.items():
            for c0, c1, cnt in _cluster_positions(np.array(positions_c), gap=SEED_CLUSTER_GAP_GENE):
                dup = False
                for eci, ec0, ec1, _cnt in cand:
                    if eci != ci:
                        continue
                    ov = min(ec1, c1) - max(ec0, c0)
                    if ov > 0 and ov >= 0.5 * min(ec1 - ec0, c1 - c0):
                        dup = True
                        break
                if not dup:
                    cand.append((int(ci), int(c0), int(c1), int(cnt)))
        cand.sort(key=lambda t: (t[0], t[1], t[2]))
        # 3. rank the family's alleles by seed density ONCE per family,
        # not once per seed cluster (the old code re-ran every lookup per cluster)
        scored = []
        for ai in idxs:
            allele = _alleles_view[ai]
            if masked_index is not None:
                # one ranking metric everywhere, from the seed source that
                # actually found the clusters: masked distinct k-mers see a
                # clean copy at full density AND rank a divergent variant
                # above its family neighbours, which the exact metric reads
                # as zero (its shortlist would then be a name-order
                # coincidence that can miss the true allele entirely)
                km = allele_kmers(allele["seq"], stride=1, ignore=SPACED_MASK_IGNORE)
                m = np.unique(masked_index.lookup(km)[0]).size
            else:
                km = allele_kmers(allele["seq"], stride=1)   # full density: the ranking metric must not miss seeds
                # distinct matched k-mers, not total copies: the ranking metric
                # must stay independent of how many genome copies an allele has
                m = np.unique(genome_index.lookup(km)[0]).size
            scored.append((m, ai))
        # rank by seed count, then by allele name so ties are reproducible no
        # matter the order the database happened to load in
        scored.sort(key=lambda t: (-t[0], _alleles_view[t[1]]["name"]))
        if len(scored) > max_alleles_per_family:
            # the cap is real and must be visible: alleles ranked past it are
            # silently dropped from the shortlist, so a true allele sitting at
            # rank 61+ is never aligned and nothing said so (flaw 459)
            families_alleles_capped += 1
            scored = scored[:max_alleles_per_family]
        shortlist = scored[:MAX_ALLELE_SHORTLIST]
        shortlisted_ids.update(ai for _, ai in shortlist)
        def process_cluster(ci, c0, c1, cnt):
            nonlocal alignments_done, regions_below_identity, regions_skipped, copies_capped
            _pair = _contig_pair(genome_index.contigs, ci)
            if _pair is None:
                regions_skipped += 1
                return
            seq = _pair[1]
            lo = max(0, c0 - REGION_FLANK_GENE)
            hi = min(len(seq), c1 + fam_len + REGION_FLANK_GENE)
            region = seq[lo:hi]
            if len(region) > MAX_REGION_BP:
                regions_skipped += 1
                return
            # one cluster can hold more than one copy of a family: two
            # full copies a few hundred bp apart (IS26-class arrays) sit
            # inside ONE seed cluster, because SEED_CLUSTER_GAP_GENE does
            # not split them, and a single best-alignment pass reported
            # only the better copy and silently swallowed the other. After
            # each qualifying call the called span is masked out with N
            # and the shortlist re-aligns against the remainder, until
            # nothing qualifies. _dedupe_loci still merges calls whose
            # loci truly overlap.
            excluded = []
            while True:
                masked = region
                if excluded:
                    pieces, cursor = [], 0
                    for a0, b0 in sorted(excluded):
                        pieces.append(region[cursor:a0])
                        pieces.append("N" * (b0 - a0))
                        cursor = b0
                    pieces.append(region[cursor:])
                    masked = "".join(pieces)
                best = None
                for _, ai in shortlist:
                    allele = _alleles_view[ai]
                    alignments_done += 1
                    st = _align_in_region(allele["seq"], masked,
                                          min_block_bp=(MIN_HOMOLOGY_BLOCK_BP
                                                        if excluded else 1))
                    st["allele"] = allele
                    # higher identity wins; an identity tie goes to higher
                    # coverage; equal on both keeps the earlier allele,
                    # which is the higher seed-density rank from the
                    # shortlist sort
                    if (best is None or st["identity"] > best["identity"]
                            or (st["identity"] == best["identity"]
                                and st["coverage"] > best["coverage"])):
                        best = st
                # extra rounds must survive a harder test than the first
                # pass: block-only identity lets a gapped alignment
                # cherry-pick its good stretches out of random junk (a
                # random 360 bp allele once scored 0.70 block identity in
                # pure junk), so every masked re-alignment must ALSO hold
                # that identity over its whole t0..t1 span, gaps included
                ok = bool(best) and best["identity"] >= MIN_REPORT_IDENTITY
                if ok and excluded:
                    span = best["t1"] - best["t0"]
                    ok = span > 0 and best["matches"] / span >= MIN_REPORT_IDENTITY
                if ok:
                    # same seed-anchor rule as the point scan: a sliver of a
                    # NEIGHBOURING copy cut by the region edge is not a call
                    # for this cluster's locus
                    ov = min(lo + best["t1"], c1) - max(lo + best["t0"], c0)
                    ok = ov >= MIN_HOMOLOGY_BLOCK_BP
                if not ok:
                    # the below-identity counter keeps its old meaning: one
                    # entry per cluster, counted on the first pass only
                    if best is not None and not excluded:
                        regions_below_identity += 1
                    break
                a = best["allele"]
                excluded.append((best["t0"], best["t1"]))
                hits.append({
                    "gene_family": fam,
                    "gene": a["gene"],
                    "allele": a["name"],
                    "accession": a["accession"],
                    # `or` not .get(default): a phenotype row whose Class
                    # column is present but BLANK must also fall back to
                    # the file-name class, not ship drug_class "" (which
                    # then reads as an "unknown" class in every report)
                    "drug_class": a["pheno"].get("class") or a["cls"],
                    "phenotype": a["pheno"].get("phenotype", ""),
                    "mechanism": a["pheno"].get("mechanism", ""),
                    "pmids": a["pheno"].get("pmids", ""),
                    "notes": a["pheno"].get("notes", ""),
                    # flaw 471: the row's Required_gene companion, if any
                    "required_gene": a["pheno"].get("required", ""),
                    "identity_pct": round(100 * best["identity"], 1),
                    "coverage_pct": round(100 * best["coverage"], 1),
                    "contig": _pair[0],
                    "start": int(lo + best["t0"]),
                    "end": int(lo + best["t1"]),
                    "strand": best["strand"],
                    "call": ("detected" if (best["identity"] >= MIN_IDENTITY and
                                            best["coverage"] >= MIN_COVERAGE)
                             else ("partial" if (best["coverage"] >= PARTIAL_COVERAGE and
                                                 (best["identity"] >= MIN_IDENTITY or
                                                  best["coverage"] >= MIN_COVERAGE))
                                   else "low-confidence")),
                })
                if len(excluded) >= MAX_CLUSTER_COPIES:
                    copies_capped += 1
                    break
        for ci, c0, c1, cnt in cand:
            span = c1 - c0
            if cnt < MIN_FAMILY_SEEDS:
                clusters_skipped_seeds += 1
                continue
            if span > MAX_CLUSTER_SPAN_FACTOR * fam_len + MAX_CLUSTER_SPAN_PAD:
                # same flaw the point scan had: several copies of the
                # family inside one merged seed cluster inflate the span,
                # and dropping the cluster lost every copy at once. Split
                # at a per-copy gap; sub-clusters stand on their own seed
                # counts and the mask-realign walk handles the rest.
                members = np.array([p for p, c in plist
                                    if c == ci and c0 <= p <= c1])
                usable = 0
                for sc0, sc1, scnt in _cluster_positions(members, gap=fam_len):
                    if scnt < MIN_FAMILY_SEEDS:
                        clusters_skipped_seeds += 1
                        continue
                    if sc1 - sc0 > MAX_CLUSTER_SPAN_FACTOR * fam_len + MAX_CLUSTER_SPAN_PAD:
                        clusters_skipped_span += 1
                        continue
                    process_cluster(int(ci), int(sc0), int(sc1), int(scnt))
                    usable += 1
                if usable > 1:
                    wide_clusters_split += 1
                    continue
                # same density rule as the point scan: direct tandem copies
                # never split, so a dense blob is a real amplified array -
                # walk it copy by copy; a sparse one is noise
                if (cnt >= ALLELE_TANDEM_MIN_SEEDS
                        and cnt / max(span, 1) >= ALLELE_TANDEM_MIN_DENSITY):
                    tandem_arrays_accepted += 1
                    process_cluster(int(ci), int(c0), int(c1), int(cnt))
                else:
                    clusters_skipped_span += 1
                continue
            process_cluster(int(ci), int(c0), int(c1), int(cnt))

    # flaw 471: a phenotype row's Required_gene column conditions its claim
    # on a companion gene (mef(C) <-> mph(G), NarA <-> NarB). The fired set
    # is computed from EVERY call (conditional ones included), then rows
    # whose requirement is unmet are dropped BEFORE the locus dedupe - the
    # same shape flaw 467 used for the mutation tables' Required column.
    # flaw 497: the Required_gene gate used to run BEFORE the locus dedupe,
    # so a companion whose call dedupe then shadowed still vouched for the
    # conditional row: the report shipped the conditional claim with NO
    # companion call anywhere in it (probe: a divergent xgene copy aligned at
    # the ygene locus got shadowed by the cleaner ygene call, yet the zgene
    # row conditioned on xgene fired with required_gene_missing_skipped == 0
    # and no xgene line in the report). flaw 479's rule is that the companion
    # must be a call the report itself asserts; a dedupe removal makes it a
    # call the report does not assert. So dedupe FIRST, compute the fired set
    # from the calls that survive it, then apply the gate.
    hits.sort(key=lambda h: (h["contig"], h["start"]))
    kept, loci_deduped = _dedupe_loci(hits)

    def _fired_names_from(rows):
        names = set()
        for _h in rows:
            # flaw 479: the companion must be a call the report itself asserts.
            # The old set took EVERY hit, so a low-confidence look-alike (below
            # both reporting floors, which the page presents as 'not a call')
            # satisfied the Required_gene gate and unlocked a full resistance
            # claim on evidence the report refuses to call: a genome carrying
            # intact NarA plus a 100 bp perfect-identity NarB fragment fired the
            # conditional NarA call. A partial companion still satisfies: the
            # table conditions on the gene being PRESENT, and a truncated but
            # >=MIN_IDENTITY hit is presence on a fragmented assembly.
            if _h["call"] not in ("detected", "partial"):
                continue
            names.add(re.sub(r"\s+", "", _h["gene"]))
            names.add(re.sub(r"\s+", "", _h["allele"]))
        return names

    # families is refdb.family_index.items(): (family name, record) tuples
    known_fams = {str(f[0]).lower() for f in families}
    fired_names = _fired_names_from(kept)
    required_gene_missing_skipped = 0
    # flaw 498-B: one filter pass over the dedupe survivors still let a
    # companion the gate ITSELF was dropping vouch for other rows: with A
    # requiring B, B requiring C and C absent, B died for its own unmet
    # requirement yet stayed in the fired set, so A's claim (conditioned on
    # exactly that B) survived on a call the report refuses to ship - the
    # same "not a call the report asserts" violation flaw 479 fixed for
    # low-confidence companions, one gate level deeper. Filter to a FIXPOINT:
    # after any drop, rebuild the fired set from the survivors and filter
    # again. The rebuild only shrinks the set, so the loop is monotone and
    # terminates; a mutual pair (mef(C)<->mph(G), NarA<->NarB) never drops in
    # the first pass because each member is in the prebuilt set, so the
    # shipped co-required rows keep satisfying each other exactly as before.
    while True:
        kept_req = []
        _dropped = 0
        for _h in kept:
            # the gate polices CLAIMS, and a low-confidence row asserts
            # nothing (the page presents it as 'not a call', the table's own
            # promise is "shown only so nothing is hidden"), so it is exempt
            # from gating and from re-gating in later passes: otherwise the
            # shrinking fired set retroactively stripped look-alikes the
            # report promised to show, and the low-confidence-companion
            # regression's NarB row re-dropped in the second pass and
            # double-counted the skip (probed: required_gene_missing_skipped
            # read 2 instead of 1).
            if _h["call"] not in ("detected", "partial"):
                kept_req.append(_h)
                continue
            if _h["required_gene"] and not _required_gene_satisfied(
                    _h["required_gene"], fired_names, known_fams, refdb):
                required_gene_missing_skipped += 1
                _dropped += 1
                continue
            kept_req.append(_h)
        if not _dropped:
            break
        kept = kept_req
        fired_names = _fired_names_from(kept)
    stats = {"families_total": len(families),
             "families_with_seeds": len(fam_ids),
             "genome_bp_indexed": int(_index_bp) if _index_bp is not None else 0,
             "families_without_genome_hits": len(families) - len(fam_positions),
             "families_rescued": len(rescued),
             "masked_rescue_built": masked_index is not None,
             "masked_rescue_skipped_genome": _index_bp is None or _index_bp > MASKED_INDEX_MAX_BP,
             "alleles_shortlisted": len(shortlisted_ids),
             "families_alleles_capped": families_alleles_capped,
             "wide_clusters_split": wide_clusters_split,
             "tandem_arrays_accepted": tandem_arrays_accepted,
             "copies_capped": copies_capped,
             "clusters_skipped": clusters_skipped_seeds + clusters_skipped_span,
             "clusters_skipped_too_few_seeds": clusters_skipped_seeds,
             "clusters_skipped_too_wide": clusters_skipped_span,
             "required_gene_missing_skipped": required_gene_missing_skipped,
             "alignments_done": alignments_done,
             # each candidate pair is aligned forward AND reverse, so the true
             # Smith-Waterman count is double the pair count
             "alignments_run": 2 * alignments_done,
             "regions_skipped_too_large": regions_skipped,
             "regions_below_identity": regions_below_identity,
             "seeds_looked_up": int(hash_cat.size),
             "loci_deduped": loci_deduped}
    return sorted(kept, key=lambda h: (-_CALL_TIER[h["call"]], -h["identity_pct"], h["gene"])), stats


def _wt_span_alignment_state(blocks, start, length, ref_seq=None):
    """flaw 480: classify a wild-type span against a locus alignment.

    blocks: aligned blocks as (q0, q1, t0, t1) - the wild-type (query) range
    paired with the sample stretch (target, already in reference orientation).

    "aligned" - one block covers the whole span contiguously: the normal
    substitution readout reads it.
    "deleted" - the span lies ENTIRELY in a query gap between two consecutive
    blocks: the sample carries no base for these wild-type positions, an
    in-frame deletion. Returns the flanking target positions
    (te_prev, ts_next), the join locus the deletion sits at.
    "outside" - the span straddles a block boundary (an insertion inside it),
    is only partially covered, or sits outside the aligned window: no
    reliable read, the scan counts codons_outside_alignment as before.

    flaw 484: an aligner may SLIDE a gap inside a repeat. When the bases
    around the published span repeat (wt[98] == wt[101] and so on), deleting
    the published stretch and deleting the shifted stretch produce the SAME
    sequence, both alignments score identically, and the engine has no say in
    which one the aligner picks. The strict containment check then read a
    sample that deleted exactly the published bases as "outside". With the
    reference passed in, a same-length query gap that overlaps the span and
    whose own deletion is sequence-equivalent to deleting the published span
    (ref[:gap_start] + ref[gap_end:] == ref[:start] + ref[end:]) also
    classifies as deleted, reporting the gap the aligner actually chose.

    flaw 488: the slid check ran only AFTER the "aligned" answer and only for
    gaps that strictly OVERLAP the span. For a single-base span the gap the
    aligner slid one base past the span is ADJACENT, not overlapping, and the
    span's own base sits inside the neighbouring block (it pairs the base the
    deleted base equalled), so a sample that deleted exactly the published
    single base of a homopolymer read "aligned" and the readout called the
    site wild-type. Probed: 60 of 60 left-tie seeds and 6 of 60 right-tie
    seeds missed a del_len-1 row. The classifier now answers containment
    first, then tests EVERY query gap that touches or overlaps the span
    (touching included; the equivalence test itself forces equal lengths) and
    returns the first sequence-equivalent one as deleted, and only then the
    aligned answer: a slid tie describes the same sample sequence as the
    published deletion, so the row fires either way."""
    # flaw 541: a span whose start or length is not a whole number, blocks
    # that are not a collection, or a reference that is neither a string nor
    # absent, has no reliable read: the classifier answers "outside" (the
    # same answer a span outside the alignment gets) instead of a TypeError
    # on the arithmetic, the unpacking or the slice
    if not isinstance(start, int) or isinstance(start, bool) \
            or not isinstance(length, int) or isinstance(length, bool) \
            or length < 0:
        return "outside", None
    if not isinstance(blocks, (list, tuple)):
        return "outside", None
    if ref_seq is not None and not isinstance(ref_seq, str):
        ref_seq = None
    end = start + length
    # flaw 490: a span that does not exist inside the reference must never be
    # classified at all. The loader's post-load verifier skips out-of-range
    # rows, but the SCAN still reaches the classifier with them: a rebuilt
    # PointFinder table can carry a promoter row whose |codon| exceeds the
    # promoter length (the promoter gates check frame fit and indel spans,
    # not every row's position). For a negative start the equivalence gate
    # below slices Python-style, chopping bases off the END of the reference,
    # and on a homopolymer stretch "ref minus the gap" equals that wrongly
    # chopped string - the probe fired 'deleted' on a nonsense span, which the
    # readout turns into a fabricated resistance call at the gap's coordinates.
    # In-range spans are untouched: a real deletion can end at the reference's
    # last base, so the bound is start >= 0 and start + length <= len.
    if ref_seq is not None and (start < 0 or start + length > len(ref_seq)):
        return "outside", None
    for i in range(len(blocks) - 1):
        if not (isinstance(blocks[i], (list, tuple)) and len(blocks[i]) == 4
                and isinstance(blocks[i + 1], (list, tuple))
                and len(blocks[i + 1]) == 4):
            continue
        qs_p, qe_p, ts_p, te_p = blocks[i]
        qs_n, qe_n, ts_n, te_n = blocks[i + 1]
        if qe_p <= start and end <= qs_n:
            return "deleted", (te_p, ts_n)
        # flaw 488: slid candidates are EVERY query gap, not only the first
        # gap that strictly overlapped the span. A tie chain two or more bases
        # long puts the aligner's gap further from the span than one base, and
        # the old touch-only candidate set read those seeds as wild-type again.
        # No distance or length precondition is needed: sequence equivalence
        # forces the gap and the span to the same length, and forces every
        # base between them to be identical, so it is its own strict gate.
        if ref_seq is not None:
            if ref_seq[:qe_p] + ref_seq[qs_n:] == ref_seq[:start] + ref_seq[end:]:
                return "deleted", (te_p, ts_n)
    for block in blocks:
        if not (isinstance(block, (list, tuple)) and len(block) == 4):
            continue
        qs, qe, ts, te = block
        if qs <= start and end <= qe:
            return "aligned", None
    return "outside", None


def _slid_codon_start(blocks, wt_pos_to_seg, seq, seg, wt_start):
    """flaw 507: when the direct codon read fails contiguity because the
    codon's wild-type span straddles a query-gap boundary (the aligner tied
    between a substitution-adjacent insertion window and its slid twin and
    picked the one that splits the codon), try the tie-slid windows of that
    gap and return the query start of the first window that reads the codon
    contiguously, else None. A slid window is score-equivalent to the one the
    aligner picked, so reading the codon there is as justified as the original
    read; the resistance-codon checks downstream stay the gate either way.

    flaw 543: arguments in shapes the real caller never builds - blocks that
    are not a collection or carry items that are not 4-tuples, a wild-type
    mapping that is not a dict, sequences that are not strings, or a wild-type
    start that is not a whole number - have no slid window to find, so the
    helper answers None (the codon read just stays the direct read) instead
    of a TypeError or IndexError; an out-of-range coordinate pair inside
    malformed blocks skips that gap rather than ending the scan."""
    if not (isinstance(blocks, (list, tuple)) and isinstance(wt_pos_to_seg, dict)
            and isinstance(seq, str) and isinstance(seg, str)
            and isinstance(wt_start, int) and not isinstance(wt_start, bool)):
        return None
    for _i in range(len(blocks) - 1):
        if not (isinstance(blocks[_i], (list, tuple)) and len(blocks[_i]) == 4
                and isinstance(blocks[_i + 1], (list, tuple))
                and len(blocks[_i + 1]) == 4):
            continue
        _qe_p, _te_p = blocks[_i][1], blocks[_i][3]
        _qs_n, _ts_n = blocks[_i + 1][0], blocks[_i + 1][2]
        if _qs_n != _qe_p or _ts_n - _te_p <= 0:
            continue                      # not a query gap
        if not (wt_start < _qe_p <= wt_start + 2):
            continue                      # the codon does not straddle this gap
        try:
            for _dir in (1, -1):
                _k = 0
                while True:
                    _d = _dir * _k
                    if _d > 0:
                        if _ts_n + _d > blocks[_i + 1][3]:
                            break
                        if (seq[_qe_p + _k - 1] == seg[_te_p + _k - 1]) != (
                                seq[_qe_p + _k - 1] == seg[_ts_n + _k - 1]):
                            break
                    elif _d < 0:
                        if _te_p + _d < blocks[_i][2]:
                            break
                        if (seq[_qs_n - _k] == seg[_te_p - _k]) != (
                                seq[_qs_n - _k] == seg[_ts_n - _k]):
                            break
                    # mapping under the slid window: block 1 keeps its own
                    # mapping (extended on a right slide by pairing the gap's
                    # front bases with the wt bases past the boundary), block 2
                    # keeps its own mapping (extended on a left slide by pairing
                    # its front bases with the wt bases the slide moved in); only
                    # the boundary-straddling wt bases change hands
                    _qpos = {}
                    _ok = True
                    for _w in range(wt_start, wt_start + 3):
                        if _d > 0:
                            if _w < _qe_p:
                                _q0 = wt_pos_to_seg.get(_w)
                            elif _w < _qe_p + _d:
                                _q0 = _te_p + (_w - _qe_p)
                            else:
                                _q0 = wt_pos_to_seg.get(_w)
                        else:
                            if _w < _qe_p + _d:
                                _q0 = wt_pos_to_seg.get(_w)
                            elif _w < _qe_p:
                                _q0 = _ts_n + (_w - _qs_n)
                            else:
                                _q0 = wt_pos_to_seg.get(_w)
                        if _q0 is None:
                            _ok = False
                            break
                        _qpos[_w] = _q0
                    if _ok:
                        _s0 = _qpos[wt_start]
                        if (_qpos[wt_start + 1] == _s0 + 1
                                and _qpos[wt_start + 2] == _s0 + 2
                                and _s0 + 3 <= len(seg)):
                                return _s0
                    _k += 1
        except IndexError:
            # flaw 543: coordinates inside a malformed block pair can point
            # past the sequence they name; that gap has no slid window
            continue
    return None


def _usable_mut_rows(raw_rows):
    # flaw 550: a mutation-table entry that is not a dict, or a row without a
    # usable integer codon and gene key, cannot vote on a resistance call; read
    # it as no row instead of a TypeError/KeyError ending the point scan
    # flaw 573: the container itself gets the same law. raw_rows came from
    # mutation_tables, which a damaged or hand-rebuilt species table could
    # carry as None, a number or a bool (the loader's own shape is a list,
    # but the caller's .get(sp, []) already proves the table can be absent):
    # iterating None crashed the point scan with "'NoneType' object is not
    # iterable" instead of reading as no rows. A non-list/tuple container
    # reads as no rows; a string is iterable but names no row, so it reads
    # as no rows too (the old code happened to survive it by accident).
    if not isinstance(raw_rows, (list, tuple)):
        return []
    rows = []
    for m in raw_rows:
        if not isinstance(m, dict):
            continue
        codon = m.get("codon")
        if isinstance(codon, bool) or not isinstance(codon, int):
            continue
        gene_key = m.get("wt_key", m.get("gene"))
        if not isinstance(gene_key, str) or not gene_key:
            continue
        # flaw 578: the readout below reads each row's metadata fields
        # directly (m["acc"], m["class"], m["phenotype"], m["mechanism"],
        # m["pmids"], m["notes"], m["ref_nuc"], m["res_nucs"],
        # m["del_alts"]), so a damaged or hand-rebuilt species table whose
        # row carries its codon and gene but misses (or carries a
        # wrong-shape) metadata field crashed the WHOLE point scan with a
        # KeyError after the databases loaded - exactly the input flaw 550
        # tolerates everywhere else. The codon and gene are the call's
        # substance and stay; the metadata reads as its empty shape instead:
        # scalars as "", res_nucs as [] (no listed alternative, so the row
        # cannot fire a call and reads wild-type), del_alts as the loader's
        # None. A copy keeps the caller's table untouched.
        m = dict(m)
        # flaw 695: the three MATCHING fields read through the invisible-char
        # law too (the same family flaws 655/669 opened and flaw 694 widened):
        # the scan compares m.get("wt_key", m["gene"]) against the clean
        # wild-type key and m.get("type", "AA") against "AA"/"NUC" at a dozen
        # sites, so a hand-rebuilt row whose type spells "AA\u200b" or whose
        # gene/wt_key carries one zero-width char never matched - the row's
        # own claim was never read and the codon read wild-type, a real
        # resistance call lost. The loader already translates the shipped
        # tables' cells at their source; this cleans the consumer rows the
        # 578/579 laws let through.
        for _mk in ("gene", "wt_key", "type"):
            if isinstance(m.get(_mk), str):
                m[_mk] = m[_mk].translate(_ZW_TRANSLATE)
        for key in ("acc", "class", "phenotype", "mechanism", "pmids", "notes", "ref_nuc"):
            val = m.get(key)
            # flaw 602: a bytes-wrapped metadata field carries its REAL content
            # (an accession, a class, a PMID list) - the flaw 595 law decodes it
            # as text instead of blanking it to "", which lost the accession
            # (gene_ref fell back to the synthetic {root_gene}_wt) and the
            # class/evidence/notes along with it. Containers still read "" (the
            # flaw 573 law: no readable single text, no invented join).
            if isinstance(val, (bytes, bytearray)):
                m[key] = val.decode("utf-8", "replace").translate(_ZW_TRANSLATE)
            elif isinstance(val, str):
                # flaw 694: a str item reads through the invisible-char law
                # too (the same family as flaws 655/656/657/659/660/661): a
                # hand-rebuilt table's accession or notes cell carrying one
                # zero-width char keyed its lookup apart from the clean
                # spelling downstream.
                m[key] = val.translate(_ZW_TRANSLATE)
            else:
                m[key] = ""
        # flaw 694: every string ITEM these readers keep translates through
        # the invisible-char law: a hand-rebuilt table whose res token spells
        # "del\u200b" or whose res_nuc carries one zero-width char never
        # matched the clean comparison downstream (the del branch's
        # str(x).strip().lower() and the base-letter checks), so the row's
        # own claim went unread and the codon read wild-type - a real
        # resistance call lost, the same loss shape flaw 669 closed for the
        # TypeGene cell. The loader already translates the shipped tables'
        # cells at their source; this cleans the consumer rows the 578/579
        # laws let through.
        res_nucs = m.get("res_nucs")
        m["res_nucs"] = [t.translate(_ZW_TRANSLATE) for t in res_nucs
                         if isinstance(t, str)] \
            if isinstance(res_nucs, (list, tuple)) else []
        del_alts = m.get("del_alts")
        m["del_alts"] = ([t.translate(_ZW_TRANSLATE) for t in del_alts if isinstance(t, str)]
                         if isinstance(del_alts, (list, tuple)) else None)
        # flaw 579: the AA readout reads three more fields directly
        # (m["res_list"] in the deleted-codon branch and the swap branches,
        # m["ref_aa"] in every change label and the wild-type check,
        # m["ins_aas"] in the insertion gap sweep), so a damaged or
        # hand-rebuilt species table whose row carries its codon and gene but
        # misses (or carries a wrong-shape) one of them crashed the WHOLE
        # point scan: a missing res_list or ref_aa raised KeyError at the
        # first aligned codon, a string res_list iterated as characters so a
        # del row's own claim could never match, and a truthy non-iterable
        # ins_aas raised TypeError in the gap sweep. Same law as 578: the
        # codon and gene are the call's substance and stay; the metadata
        # reads as its empty shape instead (res_list [] so no swap or del can
        # fire and the codon reads wild-type, ref_aa "", ins_aas None so the
        # falsy get-guard skips the insertion sweep). A copy keeps the
        # caller's table untouched.
        res_list = m.get("res_list")
        m["res_list"] = [t.translate(_ZW_TRANSLATE) for t in res_list if isinstance(t, str)] \
            if isinstance(res_list, (list, tuple)) else []
        if isinstance(m.get("ref_aa"), str):
            m["ref_aa"] = m["ref_aa"].translate(_ZW_TRANSLATE)
        else:
            m["ref_aa"] = ""
        ins_aas = m.get("ins_aas")
        m["ins_aas"] = [t.translate(_ZW_TRANSLATE) for t in ins_aas if isinstance(t, str)] \
            if isinstance(ins_aas, (list, tuple)) else None
        rows.append(m)
    return rows

def detect_point_mutations(genome_index, refdb):
    """Stage C. Map each species' wild-type gene to the genome, then read the
    annotated resistance codons off the alignment.
    species selection happens in ReferenceDB (pointfinder_species); tables whose
    directory is missing are reported, not fatal.
    Returns (mutation_hits, mapped_genes, point_stats) so callers can show the
    machinery ran: point_stats names missing tables, skipped rows and skipped
    clusters. mutation_hits carry coverage and locus coordinates per mutation.

    Deliberately NO early exit on an exact mapping: once the strongest cluster
    already maps at ~100% identity with full coverage, the remaining clusters of
    that gene are still aligned, because a mutant copy (plasmid copy, second
    chromosome copy, mixed population) can sit beside a perfect wild-type match
    and a best-locus-only readout would read the wild-type codon and swallow the
    resistance call. Every qualifying locus gets aligned and read out.
    """
    results = []
    mapped_genes = []
    p_regions_skipped = 0
    p_span_skipped = 0
    p_wide_clusters_split = 0
    p_tandem_arrays = 0
    p_copies_capped = 0
    p_weak_clusters_skipped = 0
    genes_attempted = 0
    genes_below_seed_floor = 0
    genes_no_mapping = 0
    codons_outside_alignment = 0
    codons_deleted_fired = codons_deleted_no_row = 0
    nucs_read_wildtype = nucs_outside_alignment = nucs_with_ambiguity = nucs_read_other = 0
    nucs_del_fired = 0
    nucs_ins_fired = 0
    codons_ins_fired = 0
    codons_with_ambiguity = 0
    codons_untranslatable = 0
    codons_read_wildtype = 0
    codons_zero_codon_rows = 0
    mapped_gene_keys = set()
    codons_read_stop = 0
    codons_read_other = 0
    genes_no_kmers = 0
    genes_no_codon_rows = 0
    point_alignments_failed = 0
    required_companion_missing_skipped = 0
    aligner = _POINT_ALIGNER
    # flaw 536: a database that is not a ReferenceDB has no species tables
    # and a genome index that is not a GenomeIndex has no genome to map
    # against; both read as nothing to screen, so the loop walks zero
    # species and the zeroed point stats build themselves
    _species_view = (refdb.species_tables
                     if hasattr(refdb, "species_tables")
                     and hasattr(genome_index, "lookup")
                     and hasattr(genome_index, "contigs")
                     else {})
    # flaw 549: a species view that is not a dict reads as no species (the
    # loop walks zero species and the zeroed stats build themselves), and a
    # species table that is not a dict reads as no wild-type genes, instead
    # of "'X' object has no attribute 'items'" ending the point scan
    if not isinstance(_species_view, dict):
        _species_view = {}
    # flaw 622: the mutation-tables mirror of the flaw 620 family-index law.
    # A database whose mutation_tables lost its dict shape (None, a string, a
    # number, a list: a damaged cache or hand-rebuilt reference) crashed the
    # WHOLE point scan with AttributeError on .get the moment one species
    # actually mapped a wild-type gene, after the databases had already
    # loaded. The flaw 549 law reads a shape the tables no longer carry as no
    # mutation rows for any species: mapped genes still report, zero rows
    # vote, the scan completes with zeroed point stats.
    mut_view = (refdb.mutation_tables
                if isinstance(getattr(refdb, "mutation_tables", None), dict)
                else {})
    # flaw 624: the pf_* stats attributes carry the scan's own bookkeeping
    # (species requested, tables missing, rows skipped, gene counts). A
    # reference whose bookkeeping lost its shape (None, a string, a number
    # where a list/dict/int belongs: a damaged cache or hand-rebuilt
    # reference) crashed the point scan in four different ways - a TypeError
    # iterating pf_species_requested, .values() on a non-dict pf_gene_counts,
    # += on a non-number pf_rows_skipped. The shape law reads a shape the
    # bookkeeping no longer carries as empty/zero: the scan runs and the
    # zeroed point stats build themselves.
    for _attr, _shape in (("pf_species_requested", list),
                          ("pf_tables_missing", list),
                          ("pf_rows_skipped", int),
                          ("pf_gene_counts", dict)):
        # repair only a reference that still carries the attribute: the flaw
        # 536 law leaves an object that is not a ReferenceDB untouched (it
        # screens nothing below), and a str accepts no attribute writes
        if hasattr(refdb, _attr) and not isinstance(getattr(refdb, _attr), _shape):
            setattr(refdb, _attr, _shape())
    for sp, wts in _species_view.items():
        if not isinstance(wts, dict):
            continue
        for gene, seq in wts.items():
            # promoter pseudo-genes carry gene-relative numbering over a WT
            # with the promoter segment prepended: every codon/base position
            # shifts by the promoter length named in the filename
            # flaw 687: the length regex reads BOTH spellings (hyphen and
            # underscore): an underscore-spelled stem used to compute
            # promo_len = 0 and every row read the wrong base.
            m_promo = re.search(r"[-_]promoter[-_]size-(\d+)bp$", gene)
            promo = int(m_promo.group(1)) if m_promo else 0
            # a suffixed key (gene@accession) is an ALLELE of the same gene,
            # not a second gene: stats, mapped-gene rows and call rows all
            # report the root name
            root_gene = gene.split("@", 1)[0]
            km = allele_kmers(seq, stride=POINT_KMER_STRIDE)
            if km.size == 0:
                genes_no_kmers += 1
                continue
            genes_attempted += 1
            hit_idx, positions, cidx = genome_index.lookup(km)
            if hit_idx.size < MIN_POINT_SEEDS:
                genes_below_seed_floor += 1
                continue
            by_contig = defaultdict(list)
            for pos, ci in zip(positions, cidx):
                by_contig[int(ci)].append(int(pos))
            loci = []
            clusters_all = []
            for ci, plist in by_contig.items():
                for c0, c1, cnt in _cluster_positions(np.array(plist), gap=SEED_CLUSTER_GAP_POINT):
                    clusters_all.append((cnt, ci, c0, c1))
            # strongest cluster first: best_cnt below; equal counts break the
            # tie toward the lowest contig index then earliest start, so the
            # tie-break is a position rule, not an artifact of tuple order
            clusters_all.sort(key=lambda t: (-t[0], t[1], t[2]))
            # span filter FIRST: a too-wide strongest cluster must not raise
            # the weak-cluster bar (a fraction of best_cnt) for the clusters
            # that actually passed the span check, which could drop every
            # usable cluster of a repetitive-flank gene
            clusters = []
            for cnt, ci, c0, c1 in clusters_all:
                span = c1 - c0
                if span > POINT_SPAN_FACTOR * len(seq) + POINT_SPAN_PAD:
                    # A too-wide cluster is not junk: several copies of the
                    # gene inside ONE merged seed cluster (a tandem array or
                    # an IS26-class amplification) inflate the span, and
                    # dropping the cluster threw away EVERY copy at once - a
                    # gene in 8 close copies was never mapped and never
                    # called, silently counted below the mapping threshold
                    # (probed: 10 copies 300 bp apart -> 0 mappings, 0 calls).
                    # Split the wide cluster at a per-copy gap and let the
                    # sub-clusters stand on their own seed counts; the
                    # mask-realign walk below handles what stays merged.
                    members = np.array([p for p in by_contig[ci] if c0 <= p <= c1])
                    usable = 0
                    for sc0, sc1, scnt in _cluster_positions(members, gap=len(seq)):
                        if sc1 - sc0 > POINT_SPAN_FACTOR * len(seq) + POINT_SPAN_PAD:
                            p_span_skipped += 1
                            continue
                        clusters.append((int(scnt), ci, int(sc0), int(sc1)))
                        usable += 1
                    if usable > 1:
                        p_wide_clusters_split += 1
                        continue
                    # the split could not separate the copies: DIRECT tandem
                    # copies sit closer together than the within-copy seed
                    # stride, so no gap splits them and the cluster stays one
                    # blob over the limit. A dense blob is a real amplified
                    # array, not noise: accept it whole and let the
                    # mask-realign walk read the copies one by one (capped,
                    # counted). A sparse one is the junk this filter exists
                    # for.
                    if (cnt >= POINT_TANDEM_MIN_SEEDS
                            and cnt / max(span, 1) >= POINT_TANDEM_MIN_DENSITY):
                        p_tandem_arrays += 1
                        clusters.append((cnt, ci, c0, c1))
                    else:
                        p_span_skipped += 1
                    continue
                clusters.append((cnt, ci, c0, c1))
            clusters.sort(key=lambda t: (-t[0], t[1], t[2]))
            best_cnt = clusters[0][0] if clusters else 0
            for cnt, ci, c0, c1 in clusters:
                # weak secondary clusters only ever cross-map; never pay to align them
                if cnt < max(MIN_POINT_CLUSTER_SEEDS,
                             POINT_WEAK_CLUSTER_FRACTION * best_cnt):
                    p_weak_clusters_skipped += 1
                    continue
                lo = max(0, c0 - REGION_FLANK_POINT)
                _pair_c = _contig_pair(genome_index.contigs, ci)
                if _pair_c is None:
                    p_regions_skipped += 1
                    continue
                hi = min(len(_pair_c[1]), c1 + len(seq) + REGION_FLANK_POINT)
                if hi - lo > MAX_REGION_BP:   # span check before the slice: no copy on a skip
                    p_regions_skipped += 1
                    continue
                # one merged cluster can hold more than one copy of the gene
                # (SEED_CLUSTER_GAP_POINT is 1000 bp): copies 300 bp apart land
                # in the SAME cluster, and one alignment per cluster reported
                # only the best copy - exactly the shape the multi-copy readout
                # below was built to guard against, but at the cluster level a
                # mutant copy beside a wild-type copy was still swallowed
                # (probed: wt copy + mutant copy 300 bp apart -> 1 mapping, no
                # mutation fired). Mask each mapped span with N and re-align
                # until nothing qualifies; extra rounds must also clear the
                # long-block bar and a span-level identity bar, the same
                # standard the allele scan applies (flaws 406/407).
                excluded = []
                contig_seq = _pair_c[1]
                while True:
                    region = contig_seq[lo:hi]
                    masked = region
                    if excluded:
                        pieces, cursor = [], 0
                        for a0, b0 in sorted(excluded):
                            pieces.append(region[cursor:a0])
                            pieces.append("N" * (b0 - a0))
                            cursor = b0
                        pieces.append(region[cursor:])
                        masked = "".join(pieces)
                    st = _align_in_region(seq, masked,
                                          min_block_bp=(MIN_HOMOLOGY_BLOCK_BP
                                                        if excluded else 1))
                    ok = st["identity"] >= MIN_POINT_MAP_IDENTITY
                    if ok and excluded:
                        span = st["t1"] - st["t0"]
                        ok = span > 0 and st["matches"] / span >= MIN_POINT_MAP_IDENTITY
                    if ok:
                        # the locus must sit on the cluster's own seeds: the
                        # region flank reaches into a NEIGHBOURING copy, and
                        # after masking this cluster's copy the neighbour's
                        # leftover sliver aligns at 100% identity over its own
                        # little span (probed: 10 copies -> 28 phantom loci).
                        # A real copy contains its cluster's seeds.
                        ov = min(lo + st["t1"], c1) - max(lo + st["t0"], c0)
                        ok = ov >= MIN_HOMOLOGY_BLOCK_BP
                    if not ok:
                        break
                    excluded.append((st["t0"], st["t1"]))
                    loci.append({"identity": st["identity"], "coverage": st["coverage"],
"contig": (_contig_pair(genome_index.contigs, ci) or ("", ""))[0], "ci": ci,
                                 "start": int(lo + st["t0"]), "end": int(lo + st["t1"]),
                                 "strand": st["strand"]})
                    if len(excluded) >= MAX_CLUSTER_COPIES:
                        p_copies_capped += 1
                        break
            if not loci:
                genes_no_mapping += 1
                continue
            # EVERY qualifying locus gets its own row and its own readout: a
            # mutant gene copy (plasmid copy, second chromosome copy, mixed
            # population) can sit beside a perfect wild-type match, and a
            # best-locus-only readout would read the wild-type codon and
            # swallow the resistance call entirely
            for st in loci:
                mapped_genes.append({'species_ref': sp.replace('_', ' '), 'gene': root_gene,
                                     'identity_pct': round(100 * st['identity'], 1),
                                     'coverage_pct': round(100 * st['coverage'], 1),
                                     'contig': st['contig'],
                                     'start': int(st['start']), 'end': int(st['end'])})
            mapped_gene_keys.add((sp, root_gene))
            muts = _usable_mut_rows(mut_view.get(sp, []))
            needed_starts = {promo + (m['codon'] - 1) * 3 for m in muts
                             if m.get('wt_key', m['gene']) == gene and m['codon'] > 0
                             and m.get('type', 'AA') == 'AA'}
            needed_starts |= {promo + m['codon'] - 1 if m['codon'] > 0
                              else promo + m['codon'] for m in muts
                              if m.get('wt_key', m['gene']) == gene and m['codon'] != 0
                              and m.get('type', 'AA') == 'NUC'}
            # mutation readout needs a same-species mapping at or above the
            # call gates; cross-species hits must never vote on resistance codons
            call_loci = [st for st in loci
                         if st['identity'] >= MIN_POINT_CALL_IDENTITY
                         and st['coverage'] >= MIN_POINT_CALL_COVERAGE]
            if not call_loci:
                continue
            if not needed_starts:
                genes_no_codon_rows += 1
                continue
            for mapped in call_loci:
                # extract aligned genome stretch in reference orientation
                _pair_m = _contig_pair(genome_index.contigs, mapped["ci"])
                if _pair_m is None:
                    continue
                contig_seq = _pair_m[1]
                # flaw 483: extract a few flank bases past the mapped region
                # on each side. The mapped region can end a codon short of
                # the gene's true end (the klebsiella ramR stop codon at 195
                # sat 3 bases past the region and read as outside_alignment
                # forever, so the published *195K marker could never fire),
                # and the indel readouts want the bases right at the
                # boundary. Coordinate formulas below swap the mapped span
                # for the padded window bounds, so every index stays in
                # extended-segment space and reports the same genome
                # positions as before.
                _g0 = max(0, mapped["start"] - 12)
                _g1 = min(len(contig_seq), mapped["end"] + 12)
                seg = contig_seq[_g0:_g1]
                if mapped["strand"] == "-":
                    seg = revcomp(seg)
                # both anchors are plain contig bounds: seg runs contig
                # _g0.._g1 (revcomp'd on the minus strand, where seg index i
                # sits at contig _g1 - 1 - i), so the minus formulas hang off
                # _g1 and the plus formulas off _g0 -- the same two numbers
                # for both strands
                _reg_lo = _g0
                _reg_hi = _g1
                # walk the wild-type against seg, but only track the codon starts
                # the species' mutation table actually asks about (not every base)
                muts = _usable_mut_rows(mut_view.get(sp, []))
                needed_starts = {promo + (m["codon"] - 1) * 3 for m in muts
                                 if m.get("wt_key", m["gene"]) == gene and m["codon"] > 0
                                 and m.get("type", "AA") == "AA"}
                needed_starts |= {promo + m["codon"] - 1 if m["codon"] > 0
                                  else promo + m["codon"] for m in muts
                                  if m.get("wt_key", m["gene"]) == gene and m["codon"] != 0
                                  and m.get("type", "AA") == "NUC"}
                if not needed_starts:
                    genes_no_codon_rows += 1
                    continue
                try:
                    aln = aligner.align(seq, seg)[0]
                except (OverflowError, IndexError):
                    point_alignments_failed += 1
                    continue
                # map EVERY aligned wild-type base, not just codon starts: the
                # contiguity check below needs the +1 and +2 bases of each codon
                wt_pos_to_seg = {}
                for (qs, qe), (ts, te) in zip(*aln.aligned):
                    for w in range(qs, qe):
                        wt_pos_to_seg[w] = ts + (w - qs)
                # flaw 480: the raw aligned blocks, for the deletion
                # classifier below
                blocks = [(qs, qe, ts, te) for (qs, qe), (ts, te) in zip(*aln.aligned)]
                for m in muts:
                    if m.get("wt_key", m["gene"]) != gene:
                        continue
                    codon = m["codon"]
                    if codon == 0 or (codon < 0 and (promo == 0 or m.get("type", "AA") == "AA")):
                        # codon 0 is meaningless in every frame: the loader now
                        # rejects it, and this guard is the belt-and-suspenders
                        # read path. On a promoter gene the old guard let a
                        # codon-0 NUC row through to wt_pos = promo + 0, the
                        # exact base codon 1 reads, double-firing one base.
                        # Negative codons are promoter-relative NUC positions
                        # on promoter genes (bases upstream of the gene start,
                        # counted from it) and read there; on regular genes
                        # they stay meaningless
                        codons_zero_codon_rows += 1
                        continue
                    if m.get("type", "AA") == "NUC":
                        # single-base read at the gene position: no codon
                        # arithmetic and no contiguity check, one base only
                        wt_pos = promo + codon - 1 if codon > 0 else promo + codon
                        # flaw 481: NUC deletion rows read as a span check,
                        # the NUC twin of the AA del readout: the span from
                        # the annotated position through the listed deleted
                        # bases is classified against the locus alignment.
                        # Entirely inside a query gap = the sample deleted
                        # those bases, the row FIRES with the join locus as
                        # its coordinates; the annotated first base present =
                        # no deletion happened, the site reads wild-type;
                        # anything else stays outside the alignment.
                        del_len = m.get("del_len")
                        if del_len:
                            _nstate, _ngap = _wt_span_alignment_state(
                                blocks, wt_pos, del_len, seq)
                            if _nstate == "deleted":
                                # flaw 652: flaw 578's law reads a missing or
                                # wrong-shape res_nucs as [] ("no listed
                                # alternative, so the row cannot fire a call
                                # and reads wild-type"), but this firing branch
                                # indexed res_nucs[0] to build its change label
                                # WITHOUT that gate: a NUC del row whose
                                # res_nucs is empty (a damaged or hand-rebuilt
                                # species table) fired on its deletion span and
                                # raised IndexError on the empty list, killing
                                # the WHOLE point scan after the databases
                                # loaded - the exact shape flaw 578 tolerates
                                # everywhere else. An empty res_nucs is the
                                # law's own empty read: the deletion may sit
                                # there, but the row names no alternative, so
                                # it cannot fire - the site reads wild-type
                                # (the flaw 579 convention for its AA twin)
                                # and the scan moves on. A listed alternative
                                # keeps the exact previous fire.
                                if not m["res_nucs"]:
                                    nucs_read_wildtype += 1
                                    continue
                                _te_p, _ts_n = _ngap
                                if mapped["strand"] == "-":
                                    _bs = _reg_hi - _ts_n
                                    _be = _reg_hi - _te_p
                                else:
                                    _bs = _reg_lo + _te_p
                                    _be = _reg_lo + _ts_n
                                results.append({
                                    "species_ref": sp.replace("_", " "),
                                    "gene": root_gene,
                                    "codon": codon,
                                    "change": f'{m["res_nucs"][0]}{codon}del',
                                    "required": m.get("required", ""),
                                    "gene_ref": m["acc"] or f"{root_gene}_wt",
                                    "identity_pct": round(100 * mapped["identity"], 1),
                                    "coverage_pct": round(100 * mapped["coverage"], 1),
                                    "start": int(mapped["start"]), "end": int(mapped["end"]),
                                    "codon_start": int(_bs), "codon_end": int(_be),
                                    "drug_class": m["class"],
                                    "phenotype": m["phenotype"],
                                    "mechanism": m["mechanism"],
                                    "pmids": m["pmids"],
                                    "notes": m["notes"],
                                    "contig": mapped["contig"],
                                    "strand": mapped["strand"],
                                    "call": "detected",
                                })
                                nucs_del_fired += 1
                            elif _nstate == "aligned":
                                nucs_read_wildtype += 1
                            else:
                                nucs_outside_alignment += 1
                            continue
                        if m.get("del_alts"):
                            # flaw 483: a multi-token del row claims the
                            # published event deletes ONE of the listed
                            # stretches, all starting at the annotated
                            # position. Classify each alternative's span;
                            # the first one lying entirely in a query gap
                            # fires the row, a locus where every
                            # alternative's span still aligns reads
                            # wild-type, anything else stays outside.
                            _fired = False
                            _all_aligned = True
                            for _tok in m["del_alts"]:
                                _st, _gp = _wt_span_alignment_state(
                                    blocks, wt_pos, len(_tok), seq)
                                if _st == "deleted":
                                    _te_p, _ts_n = _gp
                                    if mapped["strand"] == "-":
                                        _bs = _reg_hi - _ts_n
                                        _be = _reg_hi - _te_p
                                    else:
                                        _bs = _reg_lo + _te_p
                                        _be = _reg_lo + _ts_n
                                    results.append({
                                        "species_ref": sp.replace("_", " "),
                                        "gene": root_gene,
                                        "codon": codon,
                                        "change": f'{_tok}{codon}del',
                                        "required": m.get("required", ""),
                                        "gene_ref": m["acc"] or f"{root_gene}_wt",
                                        "identity_pct": round(100 * mapped["identity"], 1),
                                        "coverage_pct": round(100 * mapped["coverage"], 1),
                                        "start": int(mapped["start"]), "end": int(mapped["end"]),
                                        "codon_start": int(_bs), "codon_end": int(_be),
                                        "drug_class": m["class"],
                                        "phenotype": m["phenotype"],
                                        "mechanism": m["mechanism"],
                                        "pmids": m["pmids"],
                                        "notes": m["notes"],
                                        "contig": mapped["contig"],
                                        "strand": mapped["strand"],
                                        "call": "detected",
                                    })
                                    nucs_del_fired += 1
                                    _fired = True
                                    break
                                if _st != "aligned":
                                    _all_aligned = False
                            if _fired:
                                continue
                            if _all_aligned:
                                nucs_read_wildtype += 1
                            else:
                                nucs_outside_alignment += 1
                            continue
                        if m.get("ins"):
                            # flaw 482: insertion rows read as a gap check:
                            # the sample carries extra bases the wild type
                            # does not have, which the alignment shows as a
                            # QUERY gap between two aligned blocks. The gap's
                            # sequence must match one of the row's inserted
                            # tokens exactly and its anchor must sit at the
                            # row's annotated position (the base before the
                            # gap is the annotated position or the one before
                            # it: the shipped rows name the insertion point
                            # from either side). A matching gap fires the
                            # call; no gap at the locus with the annotated
                            # position inside an aligned block reads
                            # wild-type.
                            _ins_fired = False
                            _ins_ambig = False   # flaw 508
                            for _i in range(len(blocks) - 1):
                                _qe_p, _te_p = blocks[_i][1], blocks[_i][3]
                                _qs_n, _ts_n = blocks[_i + 1][0], blocks[_i + 1][2]
                                # an INSERTION shows as a TARGET gap: the
                                # sample's extra bases sit unaligned between
                                # two blocks while the query runs straight
                                # through (the mirror image of the deletion
                                # geometry, where the query skips the bases
                                # the sample lost)
                                if _qs_n != _qe_p or _ts_n - _te_p <= 0:
                                    continue
                                # flaw 485: the aligner may slide a target gap
                                # inside a repeat. When the bases that swap
                                # into and out of the pairing are equal
                                # (seg[te+i] == seg[ts+i]), the slid alignment
                                # ties the straight one and the aligner has no
                                # reason to prefer it, so the gap it chose can
                                # sit a base or two off the published insertion
                                # point with the inserted bases rotated. Try
                                # the rotation-equivalent slid windows too;
                                # without this a sample carrying exactly the
                                # published insertion inside a repeat read as
                                # wild-type. A non-equivalent slid window is
                                # not a tie and never counts.
                                # flaw 487: the slid windows are tried in two
                                # INDEPENDENT sweeps, right then left. The old
                                # single loop ordered the offsets 0,+1,-1,+2,...
                                # and each direction's aborts (the gap cannot
                                # slide that far, or the swapped bases are not
                                # equal) ran `break`, which killed the OPPOSITE
                                # direction's remaining offsets too. From the
                                # left-slid gap the aligner actually picked, a
                                # two-step tie chain died at the +1 window: the
                                # -1 equivalence check then aborted the loop and
                                # the +2 window carrying the published token was
                                # never tried, so a sample carrying exactly the
                                # published insertion read as wild-type (probed:
                                # 3 of 3 seeds missed before, 0 after). Within
                                # one direction the breaks stay correct: a slide
                                # of k shares its earlier offsets' swapped-base
                                # conditions, so a shorter slide failing dooms
                                # every longer one.
                                for _dir in (1, -1):
                                    # flaw 492-B: the old sweep tried only the
                                    # offsets 0..3. A tie slide is a PREFIX
                                    # condition (slide k needs every swapped
                                    # pair up to k equal), so inside a repeat
                                    # longer than 3 bases the chain keeps
                                    # holding and the published window can sit
                                    # deeper than 3 off the gap the aligner
                                    # picked (probed: a 4-deep left chain read
                                    # a sample carrying exactly the published
                                    # insertion as wild-type, 0 hits). Walk
                                    # each direction out while the tie holds,
                                    # checking only the pair the step adds,
                                    # bounded by the block edges; a token or
                                    # anchor miss skips a window, never aborts
                                    # the sweep.
                                    _k = 0
                                    while True:
                                        _d = _dir * _k
                                        if _d > 0:
                                            if _ts_n + _d > blocks[_i + 1][3]:
                                                break
                                            # flaw 507: the tie check compared query
                                            # bases only, which holds only when the
                                            # boundary pair the slide moves was a
                                            # MATCH. When it was a mismatch (a
                                            # substitution sits right at the gap
                                            # boundary), the slide still ties when the
                                            # wild-type base mismatches BOTH query
                                            # bases. Compare pair scores.
                                            if (seq[_qe_p + _k - 1] == seg[_te_p + _k - 1]) != (
                                                    seq[_qe_p + _k - 1] == seg[_ts_n + _k - 1]):
                                                break
                                        elif _d < 0:
                                            if _te_p + _d < blocks[_i][2]:
                                                break
                                            if (seq[_qs_n - _k] == seg[_te_p - _k]) != (
                                                    seq[_qs_n - _k] == seg[_ts_n - _k]):
                                                break
                                        _gte, _gts = _te_p + _d, _ts_n + _d
                                        _gq = _qe_p + _d
                                        _ins_seq = seg[_gte:_gts].upper().replace("U", "T")
                                        _anchor = _gq - promo if codon > 0 else _gq - 1 - promo
                                        # flaw 508: a gap AT the row's locus whose
                                        # inserted bases are ambiguous is not
                                        # wild-type evidence - the sample may carry
                                        # exactly the published insertion with one
                                        # unresolvable base. Track it so the
                                        # fallthrough counts ambiguity, never
                                        # wild-type.
                                        if _anchor in (codon - 1, codon) and any(
                                                c not in "ACGT" for c in _ins_seq):
                                            _ins_ambig = True
                                        if _ins_seq in m["res_nucs"] and _anchor in (codon - 1, codon):
                                            if mapped["strand"] == "-":
                                                _bs = _reg_hi - _gts
                                                _be = _reg_hi - _gte
                                            else:
                                                _bs = _reg_lo + _gte
                                                _be = _reg_lo + _gts
                                            results.append({
                                                "species_ref": sp.replace("_", " "),
                                                "gene": root_gene,
                                                "codon": codon,
                                                "change": f'{codon}ins{_ins_seq}',
                                                "required": m.get("required", ""),
                                                "gene_ref": m["acc"] or f"{root_gene}_wt",
                                                "identity_pct": round(100 * mapped["identity"], 1),
                                                "coverage_pct": round(100 * mapped["coverage"], 1),
                                                "start": int(mapped["start"]), "end": int(mapped["end"]),
                                                "codon_start": int(_bs), "codon_end": int(_be),
                                                "drug_class": m["class"],
                                                "phenotype": m["phenotype"],
                                                "mechanism": m["mechanism"],
                                                "pmids": m["pmids"],
                                                "notes": m["notes"],
                                                "contig": mapped["contig"],
                                                "strand": mapped["strand"],
                                                "call": "detected",
                                            })
                                            nucs_ins_fired += 1
                                            _ins_fired = True
                                            break
                                        _k += 1
                                    if _ins_fired:
                                        break
                                if _ins_fired:
                                    break
                            if _ins_fired:
                                continue
                            if _ins_ambig:
                                # flaw 508: an ambiguous insertion at the locus is
                                # an unresolved read, not wild-type evidence
                                nucs_with_ambiguity += 1
                            elif any(qs <= wt_pos < qe for qs, qe, _, _ in blocks):
                                nucs_read_wildtype += 1
                            else:
                                nucs_outside_alignment += 1
                            continue
                        seg_idx = wt_pos_to_seg.get(wt_pos)
                        if seg_idx is None or seg_idx >= len(seg):
                            nucs_outside_alignment += 1
                            continue
                        obs_nuc = seg[seg_idx]
                        if mapped["strand"] == "-":
                            base_start = _reg_hi - (seg_idx + 1)
                            base_end = _reg_hi - seg_idx
                        else:
                            base_start = _reg_lo + seg_idx
                            base_end = _reg_lo + seg_idx + 1
                        if obs_nuc not in _NUC_BASES:
                            # N and every other IUPAC code are never guessed
                            nucs_with_ambiguity += 1
                            continue
                        if obs_nuc == m["ref_nuc"]:
                            nucs_read_wildtype += 1
                            continue
                        if obs_nuc == seq[wt_pos].upper():
                            # The sample matches the bundled wild-type allele at
                            # this position even though the table's Ref cell
                            # disagrees with that allele. The sample is
                            # wild-type here, not an unexplained change.
                            nucs_read_wildtype += 1
                            continue
                        if obs_nuc not in m["res_nucs"]:
                            # a real base change the table does not list as
                            # resistance: not a call, but the reader sees why
                            nucs_read_other += 1
                            continue
                        results.append({
                            "species_ref": sp.replace("_", " "),
                            "gene": root_gene,
                            "codon": codon,
                            "change": f'{m["ref_nuc"]}{codon}{obs_nuc}',
                            "required": m.get("required", ""),
                            "gene_ref": m["acc"] or f"{root_gene}_wt",
                            "identity_pct": round(100 * mapped["identity"], 1),
                            "coverage_pct": round(100 * mapped["coverage"], 1),
                            "start": int(mapped["start"]), "end": int(mapped["end"]),
                            "codon_start": int(base_start), "codon_end": int(base_end),
                            "drug_class": m["class"],
                            "phenotype": m["phenotype"],
                            "mechanism": m["mechanism"],
                            "pmids": m["pmids"],
                            "notes": m["notes"],
                            "contig": mapped["contig"],
                            "strand": mapped["strand"],
                            "call": "detected",
                        })
                        continue
                    wt_codon_start = promo + (codon - 1) * 3
                    # flaw 480: the shipped tables' 'del' rows (neisseria
                    # rpsE VAL-27, spectinomycin) encode a codon DELETED in
                    # the sample, and the readout only understood swapped
                    # amino acids: a deleted codon maps to no sample base,
                    # fell into codons_outside_alignment, and the row could
                    # never fire. Classify the codon span first: a span lying
                    # ENTIRELY in a query gap between two aligned blocks is
                    # the sample having deleted those wild-type bases, so the
                    # row's del claim fires with the join locus as its
                    # coordinates; a deleted codon with no del row is
                    # counted, never swallowed as a read.
                    _state, _gap = _wt_span_alignment_state(
                        blocks, wt_codon_start, 3, seq)
                    if _state == "deleted":
                        if "del" in {str(x).strip().lower()
                                     for x in m["res_list"]}:
                            _te_p, _ts_n = _gap
                            if mapped["strand"] == "-":
                                _cs = _reg_hi - _ts_n
                                _ce = _reg_hi - _te_p
                            else:
                                _cs = _reg_lo + _te_p
                                _ce = _reg_lo + _ts_n
                            results.append({
                                "species_ref": sp.replace("_", " "),
                                "gene": root_gene,
                                "codon": codon,
                                "change": f'{m["ref_aa"]}{codon}del',
                                "required": m.get("required", ""),
                                "gene_ref": m["acc"] or f"{root_gene}_wt",
                                "identity_pct": round(100 * mapped["identity"], 1),
                                "coverage_pct": round(100 * mapped["coverage"], 1),
                                "start": int(mapped["start"]), "end": int(mapped["end"]),
                                "codon_start": int(_cs), "codon_end": int(_ce),
                                "drug_class": m["class"],
                                "phenotype": m["phenotype"],
                                "mechanism": m["mechanism"],
                                "pmids": m["pmids"],
                                "notes": m["notes"],
                                "contig": mapped["contig"],
                                "strand": mapped["strand"],
                                "call": "detected",
                            })
                            codons_deleted_fired += 1
                        else:
                            codons_deleted_no_row += 1
                        continue
                    if m.get("ins_aas"):
                        # flaw 482: protein-insertion rows read the same gap
                        # check as the NUC branch: a QUERY gap between two
                        # aligned blocks carries the sample's extra bases.
                        # The gap is translated in all three frames (an
                        # insertion can sit at any codon offset) and fires
                        # when a frame contains one of the row's inserted
                        # amino-acid tokens, anchored at the annotated codon
                        # or the one before it. No matching gap reads the
                        # site wild-type when the annotated codon is aligned.
                        _ins_fired = False
                        _ins_ambig = False   # flaw 508
                        for _i in range(len(blocks) - 1):
                            _qe_p, _te_p = blocks[_i][1], blocks[_i][3]
                            _qs_n, _ts_n = blocks[_i + 1][0], blocks[_i + 1][2]
                            # target gap, query continuous (see NUC branch)
                            if _qs_n != _qe_p or _ts_n - _te_p <= 0:
                                continue
                            # flaw 485: rotation-equivalent slid windows of the
                            # target gap, same tie rule as the NUC branch above
                            # flaw 491-B: this branch still carried the pre-487 retry shape:
                            # ONE loop ordered 0,+1,-1,+2,... whose aborts ran `break`, so a
                            # failed window in one direction killed the other direction's
                            # remaining windows too (the exact defect flaw 487 fixed on the
                            # NUC side: from the left-aligned gap the aligner picks inside a
                            # repeat, a -1 window's tie check aborts the loop and the deeper
                            # right window carrying the published token is never tried). The
                            # sweep also capped itself at 3 offsets and at the gap length, but
                            # a tie slide is a PREFIX condition - slide k needs every swapped
                            # pair up to k equal - so inside a longer repeat the chain keeps
                            # holding and the published window can sit deeper than 3 off the
                            # gap the aligner picked. Two INDEPENDENT sweeps, right then
                            # left, each walking out while the tie holds (checking only the
                            # pair the step adds), bounded by the block edges; the anchor
                            # check stays the filter that selects the published window. A
                            # token miss or an anchor miss only skips a window, never aborts.
                            for _dir in (1, -1):
                                _k = 0
                                while True:
                                    _d = _dir * _k
                                    if _d > 0:
                                        if _ts_n + _d > blocks[_i + 1][3]:
                                            break
                                        # flaw 507: pair-score tie rule (see the
                                        # NUC branch comment)
                                        if (seq[_qe_p + _k - 1] == seg[_te_p + _k - 1]) != (
                                                seq[_qe_p + _k - 1] == seg[_ts_n + _k - 1]):
                                            break
                                    elif _d < 0:
                                        if _te_p + _d < blocks[_i][2]:
                                            break
                                        if (seq[_qs_n + _d] == seg[_te_p + _d]) != (
                                                seq[_qs_n + _d] == seg[_ts_n + _d]):
                                            break
                                    _gte, _gts = _te_p + _d, _ts_n + _d
                                    _gq = _qe_p + _d
                                    _gap_seq = seg[_gte:_gts].upper()
                                    if any(c not in "ACGT" for c in _gap_seq):
                                        # flaw 508: an ambiguous gap at the row's
                                        # locus is an unresolved read, not
                                        # wild-type evidence
                                        if ((_gq - 1 - promo) // 3 + 1) in (codon - 1, codon):
                                            _ins_ambig = True
                                        _k += 1
                                        continue
                                    _frames = []
                                    for _o in range(3):
                                        _fr = []
                                        for _c in range(_o, len(_gap_seq) - 2, 3):
                                            _c3 = _gap_seq[_c:_c + 3]
                                            _fr.append(str(Seq(_c3).translate())
                                                       if all(b in "ACGT" for b in _c3) else "X")
                                        _frames.append("".join(_fr))
                                    _hit = next((t for t in m["ins_aas"]
                                                 if any(t in f for f in _frames)), None)
                                    if not _hit:
                                        _k += 1
                                        continue
                                    _last_aa = (_gq - 1 - promo) // 3 + 1
                                    if _last_aa not in (codon - 1, codon):
                                        _k += 1
                                        continue
                                    if mapped["strand"] == "-":
                                        _cs = _reg_hi - _gts
                                        _ce = _reg_hi - _gte
                                    else:
                                        _cs = _reg_lo + _gte
                                        _ce = _reg_lo + _gts
                                    results.append({
                                        "species_ref": sp.replace("_", " "),
                                        "gene": root_gene,
                                        "codon": codon,
                                        "change": f'{codon}ins{_hit}',
                                        "required": m.get("required", ""),
                                        "gene_ref": m["acc"] or f"{root_gene}_wt",
                                        "identity_pct": round(100 * mapped["identity"], 1),
                                        "coverage_pct": round(100 * mapped["coverage"], 1),
                                        "start": int(mapped["start"]), "end": int(mapped["end"]),
                                        "codon_start": int(_cs), "codon_end": int(_ce),
                                        "drug_class": m["class"],
                                        "phenotype": m["phenotype"],
                                        "mechanism": m["mechanism"],
                                        "pmids": m["pmids"],
                                        "notes": m["notes"],
                                        "contig": mapped["contig"],
                                        "strand": mapped["strand"],
                                        "call": "detected",
                                    })
                                    codons_ins_fired += 1
                                    _ins_fired = True
                                    break
                                if _ins_fired:
                                    break
                        if _ins_fired:
                            continue
                        if _ins_ambig:
                            codons_with_ambiguity += 1
                        elif any(qs <= wt_codon_start < qe for qs, qe, _, _ in blocks):
                            codons_read_wildtype += 1
                        else:
                            codons_outside_alignment += 1
                        continue
                    seg_idx = wt_pos_to_seg.get(wt_codon_start)
                    if seg_idx is None or seg_idx + 3 > len(seg):
                        codons_outside_alignment += 1
                        continue
                    # the codon's three wild-type bases must map onto CONTIGUOUS
                    # genome bases: an indel inside the codon (a gap on either
                    # side of the alignment) would otherwise be read straight
                    # across, mixing codon bases with the inserted bases or the
                    # next codon and reporting a phantom amino-acid change
                    if (wt_pos_to_seg.get(wt_codon_start + 1) != seg_idx + 1
                            or wt_pos_to_seg.get(wt_codon_start + 2) != seg_idx + 2):
                        # flaw 507: the aligner can split a mutated codon across
                        # a query-gap boundary when the gap sits beside a
                        # substitution (it tied between the true window and its
                        # slid twin and picked the codon-splitting one). The
                        # slid windows that tie are score-equivalent, so read
                        # the codon in the first tie-slid window that makes it
                        # contiguous; the resistance-codon checks downstream
                        # stay the gate either way. No slid window reads it
                        # contiguously: outside the alignment, as before.
                        _slid_q = _slid_codon_start(blocks, wt_pos_to_seg, seq,
                                                    seg, wt_codon_start)
                        if _slid_q is None:
                            codons_outside_alignment += 1
                            continue
                        seg_idx = _slid_q
                    obs_codon = seg[seg_idx:seg_idx + 3]
                    # the codon's own contig coordinates, not just the gene span
                    if mapped["strand"] == "-":
                        codon_start = _reg_hi - (seg_idx + 3)
                        codon_end = _reg_hi - seg_idx
                    else:
                        codon_start = _reg_lo + seg_idx
                        codon_end = _reg_lo + seg_idx + 3
                    if any(c not in "ACGT" for c in obs_codon):
                        # N and every other IUPAC code: Biopython can silently
                        # resolve an ambiguous base into a lookalike amino acid,
                        # which would read a guess as a wild-type call
                        codons_with_ambiguity += 1
                        continue
                    try:
                        obs_aa = str(Seq(obs_codon).translate())
                    except Exception:
                        codons_untranslatable += 1
                        continue
                    if obs_aa == m["ref_aa"]:
                        codons_read_wildtype += 1
                        continue
                    if obs_aa == str(Seq(seq[wt_codon_start:wt_codon_start + 3].upper()).translate()):
                        # flaw 478: the AA branch of the NUC rule above. The
                        # sample matches the bundled wild-type codon even
                        # though the table's Ref cell disagrees with that
                        # codon: wild-type here, not an unexplained change.
                        codons_read_wildtype += 1
                        continue
                    if obs_aa == "*":
                        codons_read_stop += 1   # premature stop: never a resistance call, but say it happened
                    elif obs_aa not in m["res_list"]:
                        # a real amino-acid substitution the table does not list as
                        # resistance: not a call, but the reader deserves the number
                        codons_read_other += 1
                    if obs_aa not in m["res_list"]:
                        continue
                    results.append({
                            "species_ref": sp.replace("_", " "),
                            "gene": root_gene,
                            "codon": codon,
                            "change": f'{m["ref_aa"]}{codon}{obs_aa}',
                            "required": m.get("required", ""),
                            "gene_ref": m["acc"] or f"{root_gene}_wt",
                            "identity_pct": round(100 * mapped["identity"], 1),
                            "coverage_pct": round(100 * mapped["coverage"], 1),
                            "start": int(mapped["start"]), "end": int(mapped["end"]),
                            "codon_start": int(codon_start), "codon_end": int(codon_end),
                            "drug_class": m["class"],
                            "phenotype": m["phenotype"],
                            "mechanism": m["mechanism"],
                            "pmids": m["pmids"],
                            "notes": m["notes"],
                            "contig": mapped["contig"],
                            "strand": mapped["strand"],
                            "call": "detected",
                        })
    # flaw 467: a row whose Required mutation names companion mutation(s)
    # keeps its resistance claim only when a companion actually fired. The
    # fired set is computed from EVERY call (conditional ones included), so
    # G81D+D82G satisfies each other's requirement while G81D alone does not.
    # flaw 498-B: the old single pass also let a companion this very filter
    # was dropping vouch for OTHER rows (A requires B, B requires C, C absent:
    # B dies for its own unmet requirement yet still satisfies A's gate). The
    # filter now runs to a FIXPOINT: after any drop, rebuild the fired set
    # from the surviving rows and filter again; the set only shrinks, so the
    # loop terminates, and the mutual G81D+D82G case never drops in the first
    # pass, so it keeps satisfying itself exactly as before.
    _rows = [(_r, _r.pop("required", "")) for _r in results]
    fired_changes = {(r["gene"], r["change"]) for r, _ in _rows}
    while True:
        _next_rows = []
        _dropped = 0
        for _r, _req in _rows:
            if _required_satisfied(_req, fired_changes):
                _next_rows.append((_r, _req))
            else:
                required_companion_missing_skipped += 1
                _dropped += 1
        if not _dropped:
            break
        _rows = _next_rows
        fired_changes = {(r["gene"], r["change"]) for r, _ in _rows}
    results = [r for r, _ in _rows]

    point_stats = {
        # dedupe_mutations later collapses repeated (gene, codon, change) rows
        # to one; say how many fired so a multi-copy mutation reads as one row
        # covering several copies, not one lucky copy
        "mutation_calls_fired": len(results),
        "mutation_calls_distinct": len({(r["gene"], r["codon"], r["change"]) for r in results}),
        "tables_requested": list(getattr(refdb, "pf_species_requested", [])),
        "tables_missing": sorted(getattr(refdb, "pf_tables_missing", [])),
        "genes_mapped": len(mapped_genes),
        "wide_clusters_split": p_wide_clusters_split,
        "tandem_arrays_accepted": p_tandem_arrays,
        "copies_capped": p_copies_capped,
        # a copy is not a gene: since the cluster mask-realign fix one gene in
        # several copies maps once per copy, and counters that call each copy
        # a gene lie to the reader
        "genes_distinct": len(mapped_gene_keys),
        "mutation_rows_skipped": int(getattr(refdb, "pf_rows_skipped", 0)),
        "regions_skipped_too_large": p_regions_skipped,
        "span_skipped_too_large": p_span_skipped,
        "weak_clusters_skipped": p_weak_clusters_skipped,
        "genes_attempted": genes_attempted,
        "genes_below_seed_floor": genes_below_seed_floor,
        "genes_no_mapping": genes_no_mapping,
        "genes_no_kmers": genes_no_kmers,
        "genes_no_codon_rows": genes_no_codon_rows,
        "point_alignments_failed": point_alignments_failed,
        "required_companion_missing_skipped": required_companion_missing_skipped,
        "wildtype_genes_loaded": int(sum(getattr(refdb, "pf_gene_counts", {}).values())),
        "codons_outside_alignment": codons_outside_alignment,
        "codons_deleted_fired": codons_deleted_fired,
        "codons_deleted_no_row": codons_deleted_no_row,
        "codons_with_ambiguity": codons_with_ambiguity,
        "codons_untranslatable": codons_untranslatable,
        "codons_read_wildtype": codons_read_wildtype,
        "codons_zero_codon_rows": codons_zero_codon_rows,
        "codons_read_stop": codons_read_stop,
        "codons_read_other": codons_read_other,
        "nucs_read_wildtype": nucs_read_wildtype,
        "nucs_outside_alignment": nucs_outside_alignment,
        "nucs_with_ambiguity": nucs_with_ambiguity,
        "nucs_read_other": nucs_read_other,
        "nucs_del_fired": nucs_del_fired,
        "nucs_ins_fired": nucs_ins_fired,
        "codons_ins_fired": codons_ins_fired,
        "nucs_ref_mismatch_rows": len(getattr(refdb, "pf_nuc_ref_mismatch", [])),
        "nucs_ref_mismatch_detail": list(getattr(refdb, "pf_nuc_ref_mismatch", []))[:10],
        "aa_ref_mismatch_rows": len(getattr(refdb, "pf_aa_ref_mismatch", [])),
        "aa_ref_mismatch_detail": list(getattr(refdb, "pf_aa_ref_mismatch", []))[:10],
        # flaw 495: mutation rows whose codon number sits outside the
        # wild-type record; the verify loops skip them, so this is their
        # only trace
        "codon_out_of_range_rows": len(getattr(refdb, "pf_codon_out_of_range", [])),
        "codon_out_of_range_detail": list(getattr(refdb, "pf_codon_out_of_range", []))[:10],
        "pf_multi_record_genes": int(getattr(refdb, "pf_multi_record_genes", 0)),
        "mutation_rows_without_wt": int(sum(getattr(refdb, "pf_rows_without_wt", {}).values())),
    }
    return results, mapped_genes, point_stats

# -----------------------------------------------------------------------------
# Interpretation
# -----------------------------------------------------------------------------
CARBAPENEM_OXA = {"blaOXA-48", "blaOXA-181", "blaOXA-232", "blaOXA-231",
                  "blaOXA-244", "blaOXA-245", "blaOXA-439", "blaOXA-483",
                  "blaOXA-23", "blaOXA-58"}
CARBAPENEM_OXA_LOWER = {c.lower() for c in CARBAPENEM_OXA}
# the bundled phenotype table is the ground truth for carbapenemase evidence:
# 129 shipped alleles outside the curated name list (blaSME, blaSPM, blaGIM,
# blaIND, blaIMI, blaBIC, blaBKC, blaGOB, the OXA-24-like/OXA-51-like/
# OXA-58-like Acinetobacter families, ...) carry phenotype rows that name a
# carbapenem drug, and every one of them screened without the CRITICAL badge
CARBAPENEM_PHENO_DRUGS = ("imipenem", "meropenem", "ertapenem", "doripenem")
# flaw 626: the Notes column's own carbapenemase-class assertion is the same
# ground truth the Phenotype column's drug list is. The shipped blaKHM-1 row
# asserts "metallo beta-lactamase" in Notes beside the hedge-less phenotype
# "Unknown Beta-lactam"; imiS, the cfiA Bacteroides chromosomal MBLs,
# blaNMC-A and the blaOXA-2/blaOXA-10 "Carbapenemase phenotype" rows assert
# the class the same way, and none of their families sits in the curated
# is_critical list - so those 16 shipped alleles screened badge-less. A hedge
# in the window before the assertion is NOT an assertion: the shipped blaGES
# rows say "perhaps some carbapenase activity", the database hedging itself,
# so the badge must not over-claim from a hedge.
_CARBAPENEM_CLASS_ASSERT = re.compile(
    r"carbapenemase|carbapenem[\s-]*hydrolyz|metallo\s*beta\s*[-]?\s*lactamase",
    re.I)
_CARBAPENEM_ASSERT_HEDGE = re.compile(
    r"perhaps|possib|maybe|may\s+have|weak|suspect|unlikely|reduced|\bnot\b|\bno\b",
    re.I)


def _badge_text(value, _depth=0):
    """flaw 601: the badge gates and the interpret tails read a field's VALUE,
    never its Python shape - a bytes-wrapped or container-carried gene, notes
    or drug list reads as its content (the flaw 595 law), so the CRITICAL
    badge fails open on formatting noise (the flaw 505 law) and no repr junk
    reaches a by_class line or display name."""
    if value is None:
        return ""
    # flaw 615: a non-finite float (nan, inf) is not text a page can show
    # either - it passed every shape gate above and str()'d into 'nan', so
    # the badge text, the CSV/TXT text columns and the interpret tails all
    # printed 'nan' as if it were a gene or a drug name (flaw 577's law for
    # numbers, flaw 447's law for JSON: a non-finite reads as MISSING, not
    # as text).
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    if isinstance(value, (bytes, bytearray)):
        return value.decode("utf-8", "replace")
    if _depth > 4:
        # flaw 641: a self-referential value (a list whose only item is
        # itself, or the same trick as a tuple, set or frozenset) has no
        # bottom: the container walker used to recurse into it until
        # RecursionError took down whichever render called the badge - the
        # whole HTML page, the TXT export or the CSV/JSON text column, one
        # cyclic field killing a finished screen (the flaw 517/581 shape).
        # A nesting floor the real database never reaches reads as the empty
        # badge from there on, so the cycle ends the way any deep junk does:
        # with a read, never a crash.
        return ""
    if isinstance(value, dict):
        return " ".join(_badge_text(k, _depth + 1) for k in sorted(value, key=str))
    if isinstance(value, (list, tuple, set, frozenset)):
        items = (sorted(value, key=lambda x: str(x))
                 if isinstance(value, (set, frozenset)) else list(value))
        return " ".join(_badge_text(i, _depth + 1) for i in items)
    # flaw 668: the badge/interpret shared reader reads through the
    # invisible-char law. flaw 656 fixed the carbapenem match and flaw 657+
    # the gene gates, but this shared tail (flaw 601's law: badge gates and
    # interpret tails read a field's VALUE) still handed every downstream
    # reader the raw spelling: _drug_names('Ertapenem\u200b') kept the
    # invisible char in the extracted drug name, so the report's drug list,
    # the by-class grouping and any other reader off this tail saw the noise.
    # One translate here cleans the whole family; display stays honest (the
    # visible text is identical, zero-width chars render as nothing).
    # flaw 706: the container gates name only list/tuple/dict/set/frozenset,
    # so every OTHER iterable shape fell through to the str() tail and
    # rendered its REPR as if it were content: a dict VALUES view read
    # "dict_values(['Quinolone'])", a dict_keys view "dict_keys([...])", a
    # range "range(0, 3)", a generator "<generator object at 0x...>" - the
    # exact repr junk flaw 598 built _merge_cell_text and flaw 633 built
    # _field_names to keep off the page. The junk is not just ugly: the repr
    # CONTAINS the real text, so the carbapenem drug scan and the notes
    # matcher matched drug names straight out of "dict_values(['Meropenem'])"
    # (a match that only survives while the repr does), and a TRUNCATED repr
    # ("dict_keys(['a', 'b', ...])") silently dropped the tail of the data.
    # Law: a dict view is the dict's own content - dict_keys/dict_values read
    # item by item like the list walker (dict_items are pairs, shape noise),
    # a range reads like its list; anything else iterable that is not a
    # string is NEVER materialized (consuming a one-shot iterator is a side
    # effect, and an infinite iterator such as itertools.count would hang the
    # render): it reads as empty, the flaw 516 law, never invented data,
    # never a crash, never a hang.
    if isinstance(value, (_KeysViewABC, _ValuesViewABC, _ItemsViewABC, range)):
        return " ".join(_badge_text(v, _depth + 1) for v in list(value))
    if isinstance(value, _IterableABC) and not isinstance(value, str):
        return ""
    return str(value).translate(_ZW_TRANSLATE)


def _drug_names(value, _depth=0):
    """flaw 601: a row's drug list reads its real drug names, never the repr:
    a container phenotype yields its items as separate drugs (the flaw 593
    law must not turn real drugs into '['Ertapenem'' junk), each item still
    comma-split like the text shape."""
    if _depth > 4:
        # flaw 641: the same self-referential trick reaches the drug lane:
        # a phenotype list that contains itself recursed _drug_names until
        # RecursionError killed the whole render. Past the same floor read
        # as no names, never a crash.
        return []
    if isinstance(value, (list, tuple, set, frozenset)):
        items = (sorted(value, key=lambda x: str(x))
                 if isinstance(value, (set, frozenset)) else list(value))
        out = []
        for item in items:
            out.extend(_drug_names(item, _depth + 1))
        return out
    if isinstance(value, dict):
        out = []
        for key in sorted(value, key=str):
            out.extend(_drug_names(key, _depth + 1))
        return out
    return [d.strip() for d in _badge_text(value).split(",") if d.strip()]


def _plain_text(value, _depth=0):
    """flaw 681: the shape read of _badge_text WITHOUT the invisible-char
    law: a matcher that must see BOTH zero-width shapes (deleted and spaced)
    needs the raw text, because _badge_text deletes the noise before the
    spaced shape can be derived."""
    if value is None:
        return ""
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    if isinstance(value, (bytes, bytearray)):
        return bytes(value).decode("utf-8", "replace")
    if _depth > 4:
        return ""
    if isinstance(value, (list, tuple, set, frozenset)):
        items = (sorted(value, key=lambda x: str(x))
                 if isinstance(value, (set, frozenset)) else list(value))
        return ", ".join(t for t in (_plain_text(i, _depth + 1) for i in items) if t)
    if isinstance(value, dict):
        return ", ".join(t for t in (_plain_text(k, _depth + 1)
                                     for k in sorted(value, key=str)) if t)
    # flaw 706: the same law at the raw-text read (see _badge_text): dict
    # views and ranges read item by item, every other iterable reads empty,
    # never its repr.
    if isinstance(value, (_KeysViewABC, _ValuesViewABC, _ItemsViewABC, range)):
        return ", ".join(t for t in (_plain_text(v, _depth + 1)
                                     for v in list(value)) if t)
    if isinstance(value, _IterableABC) and not isinstance(value, str):
        return ""
    return str(value)


def phenotype_names_carbapenem(phenotype, notes=None):
    """True when an allele's phenotype row names a carbapenem drug: the bundled
    database's Phenotype column asserts the drugs the allele confers resistance
    to, so such a row IS carbapenemase evidence even when the gene name sits
    outside the curated CARBAPENEM_OXA / prefix list.

    flaw 457: NOT when the SAME row's own Notes column withdraws the claim.
    The shipped blaOXA-395/396 rows list Meropenem in their Phenotype column
    while their Notes say "weak activity and confers decreased susceptibility
    but not resistance to the antimicrobials listed" (a natural P. aeruginosa
    enzyme, expressed only there): the old substring match read the drug list
    as a resistance assertion and a genome carrying blaOXA-395 earned the
    CRITICAL carbapenemase verdict banner the row itself negates. The check
    fires only on the row's explicit withdrawal of its own drug list
    ("not resistance", "does not confer resistance"), never on narrower
    commentary such as "phenotype not observed in E. coli laboratory clones",
    which does not contradict the assertion for other hosts. flaw 499-B adds
    the conditional-gate wording: the shipped blaOXA-51 row conditions its own
    Imipenem claim on the simultaneous presence of ISAba1, an element the
    engine cannot evaluate, so the row asserts nothing the engine can
    verify."""
    # flaw 656: zero-width formatting characters are invisible paste noise,
    # and they broke this check in BOTH directions: inside a DRUG name
    # ("imi\u200bpenem") the substring match failed and the row lost its
    # carbapenemase evidence, while inside a WITHDRAWAL phrase ("but
    # no\u200bt resistance", "does\u200bnot confer resistance",
    # "if\u200bsimultaneous presence of") the negation went unread and a row
    # that had withdrawn its own claim still earned the CRITICAL banner - the
    # worse direction, a false assertion instead of a missed one. The same
    # class of noise flaw 655 fixed for the gene read and flaw 505 for plain
    # padding: the match reads formatting noise through, never on it.
    _dezw = lambda t: t.translate(
        {ord(c): None for c in "\u200b\u200c\u200d\u2060\ufeff"})
    # the phrase-shaped negations need the second shape: a paste artifact can
    # also STAND WHERE A SPACE WAS ("does\u200bnot confer"), which deleting
    # would glue into "doesnot" and the \s+ gap would then miss - so the
    # negation reads BOTH shapes, deleted and spaced, and the row withdraws
    # when either one says it did
    _rezw = lambda t: t.translate(
        {ord(c): 0x20 for c in "\u200b\u200c\u200d\u2060\ufeff"})
    if notes:
        # flaw 681: these reads go through the raw text, not _badge_text:
        # flaw 668 taught _badge_text to delete the invisible chars on its
        # final return, which deleted the noise BEFORE the dual-shape read
        # could derive the spaced shape - "does\u200bnot confer resistance"
        # then read as "doesnot" in both shapes, the negation went unread
        # and a row that had withdrawn its own claim earned the CRITICAL
        # banner again (the exact regression flaw 656 fixed, reintroduced).
        _raw_notes = _plain_text(notes)
        n = _dezw(_raw_notes)
        n_sp = _rezw(_raw_notes)
        if (re.search(r"(?:but\s+not|does\s+not\s+confer)\s+resistance", n, re.I)
                or re.search(r"(?:but\s+not|does\s+not\s+confer)\s+resistance", n_sp, re.I)):
            return False
        if (re.search(r"if\s+simultaneous\s+presence\s+of", n, re.I)
                or re.search(r"if\s+simultaneous\s+presence\s+of", n_sp, re.I)):
            return False
        # flaw 499-B: a row whose own Notes GATE the claim on a companion the
        # engine cannot verify asserts nothing the engine can verify. The
        # shipped blaOXA-51_1_DQ385606 row lists Imipenem while its Notes say
        # "Phenotype described in Acinetobacter baumannii if simultaneous
        # presence of insertion sequence ISAba1": blaOXA-51 is the intrinsic
        # OXA of A. baumannii (essentially every isolate carries it) and
        # without ISAba1 it is carbapenem-SUSCEPTIBLE, the common case, so
        # every plain blaOXA-51 genome earned the CRITICAL carbapenemase
        # banner. No insertion-sequence records ship in the reference
        # database, so the condition cannot be evaluated here; a weaker hedge
        # ("expression ... varies based on the strain backgroung") still
        # badges, because it does not negate the claim for a strain where the
        # gene IS expressed.
    # flaw 510: a non-string phenotype (a consumer-supplied row) must not
    # crash the badge check - it reads as text, like every other field
    p = _dezw(_badge_text(phenotype)).lower()
    if any(d in p for d in CARBAPENEM_PHENO_DRUGS):
        return True
    # flaw 626: the row's own Notes carry a carbapenemase-class assertion the
    # Phenotype column never made (see the constants above). Read it as the
    # positive claim it is; a hedged mention stays no evidence.
    if notes:
        ntxt = _dezw(_plain_text(notes)).lower()
        for m in _CARBAPENEM_CLASS_ASSERT.finditer(ntxt):
            before = ntxt[max(0, m.start() - 40):m.start()]
            if _CARBAPENEM_ASSERT_HEDGE.search(before):
                continue
            return True
    return False

def is_critical(gene):
    """True for WHO critical-priority markers: carbapenemases and colistin genes,
    plus gram-positive anchors (the methicillin PBP family, vanA/vanB,
    optrA/poxtA/cfr) and tet(X4)."""
    # "vanhax" too: the bundled CGE table stores the whole vanA operon as its
    # merged VanHAX record, and without it the vanA plasmid lost its CRITICAL badge
    # flaw 505: surrounding whitespace silently defeated every prefix and exact
    # match (" blaKPC " read False while "blaKPC" reads True), so a report row
    # whose gene carried padding - exactly the consumer-supplied rows the
    # interpret boundary accepts (flaw 504) - lost its CRITICAL badge instead
    # of raising. The badge must fail OPEN on formatting noise, never on it.
    # flaw 655: zero-width formatting characters are invisible paste noise
    # ("\ufeffblakpc", "optra\u200b", "van\u200bb") and str.strip() only
    # strips Unicode WHITESPACE, so every one of them survived the read and
    # broke the match: a LEADING zero-width char defeated the prefix forms
    # ("\ufeffblakpc" lost its CRITICAL badge), a TRAILING one defeated the
    # exact list ("optra\u200b"), and one inside the name broke both. The
    # same class of noise flaw 505 fixed for plain padding: the badge must
    # fail OPEN on formatting noise, never on it, so the invisible
    # characters leave the read before the match.
    g = _badge_text(gene).translate(
        {ord(c): None for c in "\u200b\u200c\u200d\u2060\ufeff"}
    ).strip().lower()
    # prefix forms where the bundled database's own record names escaped the
    # exact list: the van operons ship as merged records spelled VanHAX,
    # VanHBX (the vanB cluster) and VanHDX (the vanD cluster) plus a
    # VanHAX_PT variant, so the old exact "vanhax" left every vanB- and
    # vanD-type plasmid without its CRITICAL badge; cfr ships as cfr(B) and
    # cfr(C); the tigecycline-inactivating tet(X) predates tet(X4) but carries
    # the same phenotype rows. The first prefix pass only prefixed "meca",
    # which still let the bundled database's OWN methicillin PBP spellings
    # through badge-less: mecB and mecD (Macrococcus-origin mec homologues)
    # and the mecC homologue mecC2 all ship in beta-lactam.fsa, and mecA2 got
    # a badge while mecC2 got none. poxtA likewise ships as poxtA-Ef (the
    # E. faecium variant; its own phenotype row names linezolid), and the
    # OXA-48-like and OXA-23-like carbapenemase families ship numbered
    # variants (480/482/484/485/486/488/489 and 230/233/234/235/236/237/239)
    # beside their flagged anchors blaOXA-48 and blaOXA-23: blaOXA-235's own
    # phenotype row names Imipenem and Meropenem, yet a screen detecting it
    # printed the "none of the critical-priority markers" verdict. The
    # prefixes stay per-gene ("meca/mecb/mecc/mecd", not a bare "mec") so the
    # regulatory mecI/mecR genes, if a future database refresh ships them,
    # keep their correct non-marker status.
    return (g.startswith(("blandm", "blakpc", "blavim", "blaimp", "mcr-",
                          "vanh", "cfr", "meca", "mecb", "mecc", "mecd",
                          "tet(x", "poxta", "blaoxa-48", "blaoxa-23"))
            or g in ("vana", "vanb", "optra")
            or g in CARBAPENEM_OXA_LOWER)

def _required_satisfied(required, fired):
    """flaw 467: the PointFinder tables' Required mutation column makes a row's
    phenotype claim CONDITIONAL on companion mutation(s) (the shipped E. coli
    gyrA rows: "G81D confers ciprofloxacin resistance ONLY; nalidixic acid too
    when D82G is also present"). The scan used to ignore the column entirely,
    so a genome with only G81D was reported resistant to nalidixic acid as well
    - a claim the table itself requires D82G for.

    required shape (from the shipped tables): ';'-separated ALTERNATIVE
    companion sets (any one set suffices); each set is comma-separated
    companion tokens 'gene..._CHANGE'; a change token may carry dot-separated
    alternatives ('S83L.W.A.V' = S83L or S83W or S83A or S83V). A companion is
    satisfied when the scan FIRED a call for that gene root with one of the
    change alternatives (fired = set of (gene_root, change) across the whole
    species scan, whatever copy carried it).

    True when required is empty, or when at least one alternative set is fully
    present in `fired`. A token whose gene root never matches simply never
    satisfies - the same rule a strict reader would apply. flaw 511: a
    non-string required value (a consumer-supplied row; the loader already
    coerces its own cells) reads as text, and text that names no real
    companion drops the conditional claim instead of crashing the fixpoint."""
    # flaw 648: the required cell reads through the flaw 598 cell reader,
    # not bare str(): bytes rendered "b'G82D'" as the token, which names no
    # gene root and no change any fired call carries, so a REAL conditional
    # claim was dropped although its companion mutation had fired - the
    # same repr-junk shape flaw 598 fixed in the merge tail. A container is
    # not a readable cell and asserts no requirement (the claim is then
    # unconditional); bytes carrying text decode as text and satisfy the
    # gate normally.
    required = _merge_cell_text(required)
    # flaw 661: the invisible chars (U+200B U+200C U+200D U+2060 U+FEFF)
    # ride inside Required mutation cells and inside fired gene/change
    # tokens the same way they ride inside gene cells (flaw 655), drug
    # names (flaw 656), Required_gene cells (flaw 657) and DB headers
    # (flaw 659). Left in, a corrupted token's gene root ('gyrA\u200b')
    # never matched the clean fired root, so a REAL conditional claim was
    # dropped although its companion mutation had fired; a corrupted
    # fired token missed the other way round. Both sides are cleaned
    # here, at the single pair of lines.
    required = required.translate(_ZW_TRANSLATE)
    if not required:
        return True
    # flaw 520: the fired set in a non-set shape (None, a bare value a
    # consumer wrote) reads as no fired companions, so every conditional
    # claim degrades to unsatisfied instead of crashing the fixpoint
    if not isinstance(fired, (set, frozenset, list, tuple)):
        fired = set()
    # flaw 565-B: the fired entries this gate can use are (gene, change) pairs;
    # an entry in any other shape (a bare name a consumer wrote, a 3-tuple, a
    # scalar) reads as no companion instead of an unpack ValueError ending the
    # gate. The pairs it keeps are read CASE-INSENSITIVELY: the fired set
    # spans the whole species scan (whatever copy carried the call), two
    # tables can spell the same gene two ways ("gyrA" vs "GYRA") or the same
    # change two ways ("S83L" vs "s83l"), and casing is not biology (the same
    # law flaw 519 applied to the mutation merge), so a casing-only spelling
    # difference between the row's required token and the companion's fired
    # call must never drop a real companion claim.
    _fired = set()
    for _entry in fired:
        if not isinstance(_entry, tuple) or len(_entry) != 2:
            continue
        try:
            # flaw 699: the fold loses whitespace the same way it loses the
            # invisible chars: a padded fired pair and a padded required
            # token then agree the same way two clean spellings do.
            _fired.add((re.sub(r"\s+", "", str(_entry[0]).translate(_ZW_TRANSLATE)).lower(),
                       re.sub(r"\s+", "", str(_entry[1]).translate(_ZW_TRANSLATE)).lower()))
        except TypeError:
            continue
    fired = _fired
    for alt in required.split(";"):
        alt = alt.strip()
        if not alt:
            continue
        ok = True
        for tok in alt.split(","):
            tok = tok.strip()
            if not tok:
                continue
            if "_" in tok:
                gene_part, spec = tok.rsplit("_", 1)
                # flaw 699: a retyped or pasted Required mutation cell carries
                # its stray whitespace ANYWHERE inside the token, not only at
                # the edges (the same paste threat the invisible-char law
                # (flaw 661) and the header strip (flaw 688) answer):
                # "gyrA _1_CP073768.1_S83L" keyed its gene root as "gyra " -
                # the per-token strip only cleans the alt and the token's
                # outer edges, so the space before the underscore survived
                # into the fold - and the root never matched the clean fired
                # root, so a REAL conditional claim was dropped although its
                # companion mutation had fired. A gene root and a codon
                # change are whitespace-free tokens by their grammar, so the
                # gene root and the change spec lose their whitespace here,
                # before the ins fullmatch and the alternatives split read
                # them.
                gene_root = re.sub(r"\s+", "", gene_part.split("_", 1)[0])
                spec = re.sub(r"\s+", "", spec)
            else:
                gene_root, spec = "", tok
            # flaw 506: an insertion companion token is codon-LAST in the
            # tables ("rpoB_1_AP020316.1_ins475") while the scan fires
            # insertion calls codon-FIRST ("475insAAA" in the AA readout,
            # "1419insGGG" in the NUC readout, whose Codon_pos counts
            # nucleotides, not codons). The exact-match set below never held
            # an ins shape, so the shipped S. aureus rpoB N474K row - whose
            # claim the table conditions on exactly that insertion - was
            # dropped, and the fixpoint rebuild then dropped the insertion
            # call it pairs with (its own companion names N474K): a genome
            # carrying the whole published rifampicin mechanism reported
            # nothing. An ins token is satisfied by any fired insertion call
            # on the same gene root; equating codons would compare an AA
            # codon against a nucleotide position, which no table intends.
            if re.fullmatch(r"ins\d*", spec):
                if any(gr == gene_root.lower()
                       and re.fullmatch(r"\d+ins\w*", ch)
                       for gr, ch in fired):
                    continue
                ok = False
                break
            # flaw 469: the dot-separated alternatives are SUFFIX variants of
            # the first token ("S83L.W.A.V" = S83L or S83W or S83A or S83V):
            # a part without a digit replaces the first token's final
            # resistance letter, keeping the gene root, codon number and
            # reference amino acid. Treating every part as a whole change
            # token made a real companion fail: a genome carrying S83W (which
            # fires - the shipped E. coli codon-83 row lists W among the
            # resistance codons) did not satisfy a row requiring
            # gyrA_1_CP073768.1_S83L.W.A.V, so the codon-84 row's
            # nalidixic/cipro claim was dropped (probed).
            _parts = [re.sub(r"\s+", "", a) for a in spec.split(".") if a.strip()]
            specs = set(_parts)
            _first = None
            for _p in _parts:
                if _first is None:
                    _first = _p
                elif not any(ch.isdigit() for ch in _p):
                    specs.add(_first[:-1] + _p)
            if not any((gene_root.lower(), a.lower()) in fired for a in specs):
                ok = False
                break
        if ok:
            return True
    return False

def _merge_cell_text(v):
    """flaw 598: the merge tail's text reader. flaw 510 made every merged cell
    read through str() so a consumer row could not crash the union, but str()
    renders the REPR, not the content, for two whole shape families: a
    container (["Quinolone"], {"12345678"}) exports its bracket/brace junk into
    the merged cell, and a bytes value renders b'Quinolone' instead of its
    content (the flaw 595 shape). The merge is where species-table overlaps
    funnel through, so every merged row's phenotype/drug_class/mechanism/
    notes/species_ref carried the junk into the CSV, TXT, HTML and JSON at
    once. Law, matching the earlier consumers: a container is not a readable
    cell, it yields no text (flaw 516 - never invented data); bytes carrying
    text decode as text, a decode failure reads its lossy form, never the
    repr; scalars keep the flaw 510 text read."""
    if isinstance(v, (list, tuple, dict, set, frozenset)):
        return ""
    if isinstance(v, (bytes, bytearray)):
        v = v.decode("utf-8", "replace")
    # flaw 706: the flaw 598 law named list/tuple/dict/set/frozenset; a
    # dict view, a range or any other iterable still fell through to the
    # str() tail and shipped its repr into the merged CSV/TXT/HTML/JSON
    # cell. The merge law is stricter than the walkers: a cell that is not
    # a readable scalar yields NO text, so every iterable that is not a
    # string reads empty here - nothing materialized, never the repr.
    if isinstance(v, _IterableABC) and not isinstance(v, str):
        return ""
    return str(v or "")

def _merge_pmids_text(v):
    """flaw 598: the merge tail's PMIDs reader. A PMID set/dict is a READABLE
    evidence cell, not an empty one (flaw 596's law reached the CSV writer,
    flaw 597's the JSON export, but neither reached here): str() rendered the
    repr ("{'87654321', '12345678'}", "{'p1': '12345678'}") and the tolerant
    split then cut the braces into junk tokens that merged into the stored
    cell. Law: dict yields its keys, set/frozenset their items, SORTED by text
    so one report reads identically on every run (unordered containers read
    hash-seed-dependent otherwise); list/tuple keep their input order, which
    is already the table's spelling; bytes decode as text first."""
    if isinstance(v, (bytes, bytearray)):
        v = v.decode("utf-8", "replace")
    # flaw 653: the law's "bytes decode as text first" read the CELL, not its
    # ITEMS: a bytes ITEM inside a readable container (a list carrying a
    # bytes PMID, a set of bytes keys, a dict keyed by bytes) went through
    # str(k)/str(x), which renders the repr - the merged PMIDs cell shipped
    # "b'12345' 67890" and the tolerant split then cut b' into junk tokens
    # that merged into the stored cell (the flaw 595 shape inside the
    # container lane, the exact junk 598 built this reader to remove). Every
    # item and key decodes as text first, the same law at the item level;
    # the scalar tail keeps the decoded cell read.
    def _item(x):
        if isinstance(x, (bytes, bytearray)):
            return x.decode("utf-8", "replace")
        return str(x)
    # flaw 706: the dict/set/list laws named only those shapes, so a dict
    # KEYS view fell through to the str() tail and shipped its repr into the
    # merged PMIDs cell. A dict_keys view IS the dict's keys: it reads by the
    # dict law (sorted). A dict_items view is a list of pairs - shape noise,
    # empty - and so is every other iterable that is not a string (never
    # materialized, the flaw 706 law: a one-shot iterator must not be
    # consumed by a read, and an infinite one must not hang the render).
    if isinstance(v, _KeysViewABC):
        return " ".join(sorted(_item(k) for k in v))
    if isinstance(v, dict):
        return " ".join(sorted(_item(k) for k in v.keys()))
    if isinstance(v, (set, frozenset)):
        return " ".join(sorted(_item(x) for x in v))
    if isinstance(v, (list, tuple, _ValuesViewABC)):
        return " ".join(_item(x) for x in v)
    if isinstance(v, _IterableABC) and not isinstance(v, str):
        return ""
    return str(v or "")

def _pos_int(text):
    """flaw 644: read a PointFinder table's Codon_pos cell as a whole number,
    or None when the cell names no whole number. The loader gated every
    position read on str.isdigit() and then called int() on the result of the
    SAME gate - but str.isdigit() is True for Unicode digit characters int()
    rejects (the superscript digits '²','³','¹','⁰','⁴'-'⁹' and mixed forms
    like '0²', exactly what a table retyped or copy-pasted out of a paper's
    PDF carries), so one such cell raised a raw ValueError out of the database
    build: the screen showed the generic 'reference database failed to
    prepare' card and pf_rows_skipped never counted the row as the unusable
    row it is. A non-digit cell, '0', a signed promoter position and every
    int()-parseable Unicode-digit cell (Arabic-Indic '٣', full-width '１２')
    keep their exact previous read."""
    if not isinstance(text, str):
        return None
    # flaw 665: a position cell carrying an invisible char (U+200B U+200C
    # U+200D U+2060 U+FEFF) is not a non-digit cell; the invisible chars
    # delete before the isdigit gate, the same law the gene cells (flaw
    # 655), drug names (flaw 656), Required_gene cells (flaw 657), DB
    # headers (flaw 659), the phenotype keys (flaw 660), the Required
    # mutation cells (flaw 661), the dedupe key (flaw 662), the by-class
    # key (flaw 663) and the codon key (flaw 664) follow. Left in, a
    # '83\u200b' position read as None and the row lost its whole
    # position: the loader skipped the row as unusable and a real
    # published resistance call never fired.
    text = text.translate(_ZW_TRANSLATE)
    neg = text.startswith("-")
    digits = text[1:] if neg else text
    if not digits.isdigit():
        return None
    try:
        v = int(digits)
    except ValueError:
        return None
    return -v if neg else v


def _codon_key(v):
    """flaw 510: the dedupe key and the report sort both treat the codon as a
    number; a row carrying a non-numeric codon (a consumer-supplied row, or a
    hand-built report) must not crash the comparison - it reads as 0 in the
    key and in the sort order, its own value untouched on the row itself.
    flaw 600: a NUMERIC-STRING codon is not a non-numeric codon: two tables
    can carry the same position as 83 and as "83", and the old law keyed the
    string as 0, so the same biological mutation exported as two rows. A
    numeric string reads as its number (int first, then float for a whole or
    decimal spelling - a float 83.0 keys equal to int 83 in Python); a
    string that is not a number keeps the flaw 510 zero, and a bool is never
    a codon."""
    if isinstance(v, bool):
        return 0
    if isinstance(v, (int, float)):
        return v
    if isinstance(v, (bytes, bytearray)):
        v = v.decode("utf-8", "replace")
    if isinstance(v, str):
        # flaw 664: a codon spelling carrying an invisible char (U+200B
        # U+200C U+200D U+2060 U+FEFF) is not a non-numeric codon; the
        # invisible chars delete before the numeric parse, the same law
        # the gene cells (flaw 655), drug names (flaw 656), Required_gene
        # cells (flaw 657), DB headers (flaw 659), the phenotype keys
        # (flaw 660), the Required mutation cells (flaw 661), the dedupe
        # key (flaw 662) and the by-class key (flaw 663) follow. Left in,
        # '83\u200b' keyed as the flaw 510 zero and the same mutation
        # stayed two rows in the dedupe.
        s = v.translate(_ZW_TRANSLATE).strip()
        try:
            return int(s)
        except ValueError:
            try:
                f = float(s)
            except ValueError:
                return 0
            # flaw 649: a numeric-string cell that parses to a NON-FINITE
            # float ("nan", "inf", "Infinity", "1e400") keyed as that
            # non-finite number: in the dedupe key a nan never equals
            # itself, so two spellings of the same junk codon stayed two
            # rows, and in the report sorts an inf outranked every real
            # codon while a nan made the tuple comparisons all-False and
            # the row order input-dependent - the exact fabricated
            # ranking flaw 577 removed from _hit_rank, one reader over.
            # A non-finite parse reads as the flaw 510 zero (the law the
            # isfinite gates hold everywhere else).
            if not math.isfinite(f):
                return 0
            return f
    return 0

def dedupe_mutations(muts, preserve_singletons=False):
    """One call per (gene, codon, change): species tables overlap (E. coli and
    K. pneumoniae share gyrA numbering), so the same biological mutation fires
    from two tables. The codon belongs in the key: the same gene+change at a
    different codon in another species is a different mutation, not a twin.
    Merged rows union phenotype, drug class, PMIDs, notes and species refs,
    case-insensitively (a casing-only variant is the same value; the first
    casing a reader saw is kept, matching the by-class summary)."""
    # flaw 518: a mutation list in a non-list shape (None, a bare value a
    # consumer wrote when it recorded nothing) reads as no mutations, the same
    # rule flaw 512 applied to interpret's buckets; a row that is not a dict
    # asserts nothing and is dropped, the same law flaw 515/516 applied to the
    # bucket and locus rows
    if not isinstance(muts, (list, tuple)):
        muts = []
    muts = [m for m in muts if isinstance(m, dict)]
    out = {}
    first_row = {}
    seen_count = {}
    for mu in muts:
        # flaw 518: a row missing the gene or change key field reads as empty
        # text (the flaw 513 rule), so one incomplete consumer row cannot
        # crash the merge; a keyless row then merges only with rows carrying
        # the exact same empty key, never with a real mutation
        # flaw 519: the key reads CASE-INSENSITIVELY, like every merged cell
        # the merge builds. The merge exists because species tables overlap
        # and the same biological mutation fires from two tables, and two
        # tables can spell the same gene two ways ("gyrA" vs "GYRA") or the
        # same change two ways ("S83L" vs "s83l"): casing is not biology, so
        # the rows must merge, keeping the first casing a reader saw, exactly
        # like the union fields' own rule
        # flaw 600: the key's gene and change read through the flaw 598 cell
        # reader, not bare str(): a bytes gene rendered "b'gyra'" and a
        # container gene "['gyra']" as the key, so the same biological
        # mutation spelled with those shapes keyed apart from its plain
        # spelling and exported as two rows
        # flaw 662: the key's gene and change also delete the invisible
        # chars (U+200B U+200C U+200D U+2060 U+FEFF) before the fold, the
        # same law the gene cells (flaw 655), drug names (flaw 656),
        # Required_gene cells (flaw 657), DB headers (flaw 659), the
        # phenotype keys (flaw 660) and the Required mutation cells (flaw
        # 661) follow. Left in, a table spelling that carries one invisible
        # char keyed apart from its clean spelling and the same biological
        # mutation exported as two rows, its drug classes never unioned.
        key = (_merge_cell_text(mu.get("gene", "")).translate(_ZW_TRANSLATE).lower(),
               _codon_key(mu.get("codon", 0)),
               _merge_cell_text(mu.get("change", "")).translate(_ZW_TRANSLATE).lower())
        # flaw 630: remember which row first carried each key and how many
        # rows carried it, so a caller that asks for singletons preserved can
        # restore a lone row's raw fields after the loop
        first_row.setdefault(key, mu)
        seen_count[key] = seen_count.get(key, 0) + 1
        if key in out:
            # union fields dedupe CASE-INSENSITIVELY, keeping the first casing
            # a reader saw: species tables overlap and one table can say
            # "Quinolone" while another says "quinolone" for the same class
            # (same story for a phenotype drug, a mechanism, a note or a
            # species ref). A casing-only variant is the same value, not a
            # second one: merging them literally produced rows like
            # "quinolone, Quinolone" in the CSV and TXT, and the by-class
            # summary next to them already folds casings, so the two lanes
            # disagreed about how many classes one mutation touches.
            def union(field, sep, incoming):
                # flaw 510: every merged cell is read as text; a non-string
                # value (a consumer-supplied row) must not crash the split
                existing = _merge_cell_text(out[key].get(field, ""))
                incoming = _merge_cell_text(incoming)
                # split the stored value with the SAME tolerant split the
                # incoming value gets: a cell re-exported from Excel can drop
                # the space after its comma ("Nalidixic acid,Ciprofloxacin"),
                # and a literal ', ' split left that whole cell glued as ONE
                # token, so the next merge re-added each drug and the row read
                # "Nalidixic acid, Nalidixic acid" (flaw 423)
                parts = ([t.strip() for t in re.split(r",\s*", existing)]
                         if sep == ", "
                         else existing.split(sep) if sep else [existing])
                have_t = {}
                # flaw 691: the case-fold key deletes the invisible chars
                # (U+200B U+200C U+200D U+2060 U+FEFF) first, the same law
                # the dedupe key follows (flaw 662): a table spelling its
                # class "Quinolone\u200b" while another says "quinolone" is
                # the SAME value, and .lower() alone left the noise in the
                # fold so both spellings exported and the row read
                # "Quinolone, Quinolone" with one invisible copy.
                for t in parts:
                    if t:
                        have_t.setdefault(t.translate(_ZW_TRANSLATE).lower(),
                                          t.translate(_ZW_TRANSLATE))
                for t in ([x.strip() for x in re.split(r",\s*", incoming)] if sep == ", "
                          else incoming.split(sep) if sep else [incoming]):
                    t = t.strip()
                    if t and t.translate(_ZW_TRANSLATE).lower() not in have_t:
                        have_t[t.translate(_ZW_TRANSLATE).lower()] = t.translate(_ZW_TRANSLATE)
                # insertion order: the stored value's tokens first, new ones
                # after, so the merged cell reads the way the first table
                # spelled it (case-insensitive first-casing-wins via setdefault)
                vals = list(have_t.values())
                return sep.join(vals) if sep else (vals[0] if vals else "")

            out[key]["phenotype"] = union("phenotype", ", ", mu.get("phenotype", ""))
            out[key]["drug_class"] = union("drug_class", ", ", mu.get("drug_class", ""))
            out[key]["mechanism"] = union("mechanism", ", ", mu.get("mechanism", ""))
            # the split must include commas: the shipped MTB rows separate
            # PMIDs with commas ("19209951,19209951;24731071"), and a
            # comma-glued cell merged as ONE opaque token, so the union let
            # the same PMID through twice ("19209951,19209951" + "19209951"
            # -> three copies in the merged export cell)
            # rebuild the cell from the split tokens instead of gluing new ones
            # onto the stored string: the stored cell itself can carry the same
            # PMID twice ("19209951,19209951"), and appending kept that glue in
            # every merged row
            pm_have = {}
            # flaw 691: the same invisible-char law as the comma unions
            # above: an invisible char in one table's PMID spelling keyed
            # it apart from its plain spelling and the same evidence
            # exported twice.
            # flaw 715: this fold was the ONE union that never folded case,
            # though the docstring promises every union field case-insensitive
            # ("a casing-only variant is the same value"): a PMID token
            # spelled "Ab1" by one table and "ab1" by another exported as
            # BOTH ("Ab1 234 ab1"), the row reading two tokens where the
            # biology holds one. The other unions fold via
            # setdefault(lower(), original) with first-casing-wins; the
            # pmids fold now follows the same law. Shipped PMID tokens are
            # pure digits, so no two different real PMIDs can collide; the
            # fold only collapses a casing drift, exactly what the
            # docstring's promise names.
            for q in re.split(r"[;,\s]+", _merge_cell_text(out[key].get("pmids", ""))):
                q = q.strip()
                if q:
                    pm_have.setdefault(q.translate(_ZW_TRANSLATE).lower(),
                                       q.translate(_ZW_TRANSLATE))
            for q in re.split(r"[;,\s]+", _merge_pmids_text(mu.get("pmids", ""))):
                q = q.strip()
                if q and q.translate(_ZW_TRANSLATE).lower() not in pm_have:
                    pm_have[q.translate(_ZW_TRANSLATE).lower()] = q.translate(_ZW_TRANSLATE)
            out[key]["pmids"] = " ".join(pm_have.values())
            # flaw 468: the notes union checked the INCOMING cell as ONE whole
            # string against the stored tokens, so a notes cell carrying the
            # " | " separator duplicated every token the first row already
            # held: "note one" + "note one | note two" merged to
            # "note one | note one | note two" (probed). Split BOTH cells the
            # same tolerant way and rebuild from unique tokens, first-seen
            # casing kept, exactly like the pmids rebuild above.
            have_nt = {}
            # flaw 691: the notes fold deletes the invisible chars before
            # the lowercase, the same law the comma unions follow above.
            for t in re.split(r"\s*\|\s*", _merge_cell_text(out[key].get("notes", ""))):
                t = t.strip()
                if t:
                    have_nt.setdefault(t.translate(_ZW_TRANSLATE).lower(),
                                       t.translate(_ZW_TRANSLATE))
            for t in re.split(r"\s*\|\s*", _merge_cell_text(mu.get("notes", ""))):
                t = t.strip()
                if t and t.translate(_ZW_TRANSLATE).lower() not in have_nt:
                    have_nt[t.translate(_ZW_TRANSLATE).lower()] = t.translate(_ZW_TRANSLATE)
            out[key]["notes"] = " | ".join(have_nt.values())
            sr = _merge_cell_text(mu.get("species_ref", ""))
            # flaw 646: split BOTH cells the same tolerant way the pmids and
            # notes unions already split their cells. The old split cut the
            # stored cell on "; " (semicolon-SPACE) only, so a species_ref
            # retyped or re-exported without the space after the semicolon
            # ("E. coli;K. pneumoniae" - exactly what Excel or a hand-edited
            # table carries) glued its species into ONE opaque token, the
            # membership check compared against that glue and the same species
            # merged a second time: "E. coli; K. pneumoniae" + "E. coli;K.
            # pneumoniae" exported as FOUR species entries, two of them
            # duplicates. Split on ";" with optional spacing, first-seen
            # casing kept, rebuild the cell with the standard separator.
            have_sr = {}
            # flaw 691: the species fold deletes the invisible chars before
            # the lowercase, the same law the comma unions follow above.
            for s in re.split(r";\s*", _merge_cell_text(out[key].get("species_ref", ""))):
                s = s.strip()
                if s:
                    have_sr.setdefault(s.translate(_ZW_TRANSLATE).lower(),
                                       s.translate(_ZW_TRANSLATE))
            for s in re.split(r";\s*", sr):
                s = s.strip()
                if s and s.translate(_ZW_TRANSLATE).lower() not in have_sr:
                    have_sr[s.translate(_ZW_TRANSLATE).lower()] = s.translate(_ZW_TRANSLATE)
            out[key]["species_ref"] = "; ".join(have_sr.values())
            # locus fields (contig, coords, identity/coverage, strand, gene_ref)
            # describe WHICH copy the row reports: keep the best-evidenced
            # occurrence, not whichever came first. Multi-copy genes fire the
            # same codon change at several loci; the copy with the higher
            # identity (coverage tie-break) is the one a reader should see.
            def _num_pct2(v):
                # flaw 636: an int beyond float range raised OverflowError
                # past the (TypeError, ValueError) catch and crashed the dedupe
                # flaw 650: a non-finite read is not a number either - a
                # float("nan") or float("inf") identity/coverage cell parses
                # without raising, so the gate above passed it straight into
                # the (identity, coverage) tuple compare: a nan makes every
                # tuple comparison False, so which of two copies of the same
                # mutation survives the multi-copy merge became ORDER-
                # DEPENDENT instead of the best-evidenced occurrence the
                # comment promises, and an inf outranked a real 99.9 call
                # (a fabricated confident ranking - the exact shape flaw 577
                # removed from _hit_rank and flaw 649 removed from _codon_key,
                # one reader over). A non-finite read reads as the 0.0 lowest
                # tier, the flaw 577 law.
                # flaw 714: the law at flaw 636 and 564 never reached this
                # copy: a BOOL is not a number, but float(True) is 1.0, so a
                # row carrying True where an identity belongs ranked as a
                # confident 1.0 (100%-identity) call and BEAT a real 0.99
                # copy in the multi-copy keep, keeping the bool row's contig
                # and coords - a fabricated confident ranking, the exact
                # shape flaw 577 removed from _hit_rank. A bool reads as the
                # 0.0 lowest tier, never a number.
                if isinstance(v, bool):
                    return 0.0
                try:
                    f = float(v or 0.0)
                    if not math.isfinite(f):
                        return 0.0
                    return f
                except (TypeError, ValueError, OverflowError):
                    return 0.0
            _ID = _num_pct2(mu.get("identity_pct"))
            _ID_have = _num_pct2(out[key].get("identity_pct"))
            if (_ID, _num_pct2(mu.get("coverage_pct"))) > (
                    _ID_have, _num_pct2(out[key].get("coverage_pct"))):
                for f in ("identity_pct", "coverage_pct", "contig", "start", "end",
                          "codon_start", "codon_end", "strand", "gene_ref"):
                    if f in mu:
                        out[key][f] = mu[f]
            continue
        out[key] = dict(mu)
        # flaw 510: normalize the merged text fields on the STORED row too, so
        # a later merge against a non-string value never adds a dict to a str
        for _tf in ("gene", "change", "phenotype", "drug_class", "mechanism",
                    "notes", "species_ref"):
            if _tf in out[key]:
                out[key][_tf] = _merge_cell_text(out[key][_tf])
        if "pmids" in out[key]:
            # the PMIDs cell gets its own reader: a set/dict of PMIDs is
            # readable evidence (flaw 598), not an empty cell
            out[key]["pmids"] = _merge_pmids_text(out[key]["pmids"])
    # flaw 630: a lone row (its key seen once) is not a merge product, so a
    # caller that asks keeps its RAW field values: the flaw 510 normalization
    # exists so a LATER merge never adds a dict to a str, and a row that
    # never merges has no later merge - collapsing its container fields
    # (a dict gene reading "" here but "junk" through the flaw 601 display)
    # threw away readable content for no reason
    if preserve_singletons:
        for _k, _mu in first_row.items():
            if seen_count.get(_k) == 1:
                out[_k] = dict(_mu)
    return sorted(out.values(),
                  key=lambda m: (_merge_cell_text(m.get("gene") or ""),
                                 _codon_key(m.get("codon", 0))))

def split_drug_classes(cls):
    """The Class column can carry several classes in one row ("Macrolide,
    Lincosamide, Streptogramin B"): the by-class summary buckets a hit under
    EACH real class, never under the whole comma-joined string (the bundled
    table carries 139 such multi-class rows). A blank value yields [], which
    callers turn into the "unknown" bucket."""
    # flaw 510: a non-string Class value (a consumer-supplied row) must not
    # crash the split - it reads as text, like every other field
    # flaw 593: a CONTAINER Class value stringified and then comma-split into
    # mangled fragments: a list ["carbapenem", "aminoglycoside"] turned into
    # the two INVENTED class names "['carbapenem'" and "'aminoglycoside']"
    # (str() then re.split on ", "), which flowed into the by-class summary,
    # the HTML chips, the CSV/TXT and the class count as if they were real
    # classes. A container is not a readable Class value: it yields no class
    # (the flaw 516 law - an unreadable shape reads as empty, never invented
    # data), which interpret turns into the honest "unknown" bucket. Scalars
    # keep the flaw 510 text read: str(5) is class "5", a number has no comma
    # to split on and mangle.
    if isinstance(cls, (list, tuple, dict, set, frozenset)):
        return []
    # flaw 708: the flaw 593 container law stopped at the concrete shapes and
    # missed the iterable shapes the flaw 706/707 laws closed at the merge and
    # JSON boundaries: a dict view, a range or any other non-string iterable
    # fell through to str(), so a drug_class cell carrying dict_values
    # exported the INVENTED class "dict_values(['Quinolone'])" into the
    # by-class summary, the HTML chips, the CSV/TXT and the class count - the
    # exact repr junk 593 was written to stop. An iterable that is not a
    # string is a container for a Class value, never a readable class: it
    # reads as no class (the "unknown" bucket), and it is NEVER materialized
    # (a one-shot iterator must not be consumed by a read, an infinite one
    # must not hang it). Scalars keep the flaw 510 text read.
    if isinstance(cls, (_KeysViewABC, _ValuesViewABC, _ItemsViewABC, range)):
        return []
    # bytes and bytearray stay readable: the flaw 595 law below decodes them,
    # and they are iterable (of ints) but never a container of class text
    if isinstance(cls, _IterableABC) and not isinstance(cls, (str, bytes, bytearray)):
        return []
    # flaw 595: a BYTES Class value fell through to str(), which renders the
    # repr, not the content: b"Carbapenem" became the INVENTED class name
    # "b'Carbapenem'" flowing into the by-class summary, the HTML chips, the
    # CSV/TXT and the class count as if it were a real class (the flaw 593
    # shape, one step earlier - a readable scalar mangled by str()). A bytes
    # value carrying text is a readable Class value: it decodes as text, and
    # a decode failure reads its lossy text form, never the repr.
    if isinstance(cls, (bytes, bytearray)):
        cls = cls.decode("utf-8", "replace")
    # flaw 696: the split reads through the invisible-char law (the same
    # family the gene cells (655), drug names (656), headers (659) and the
    # by-class key (663) follow): a class token carrying one zero-width char
    # ("Carbapenem\u200b") keyed the by-class summary APART from the clean
    # spelling of the same class, so one summary row read two buckets. The
    # loader already translates the shipped tables' cells at their source;
    # this cleans the public reader a direct consumer hands raw paste to.
    return [c.strip() for c in
            re.split(r",\s*", str(cls or "").translate(_ZW_TRANSLATE))
            if c.strip()]

def _report_coords(row):
    """A copy of a result row with its coordinates in the 1-based inclusive
    convention every genomic reader assumes (BLAST hit tables, VCF, GFF, IGV).

    The engine works internally in 0-based half-open coordinates [start, end)
    (see _align_in_region): convenient for slicing, but emitting them bare into
    a report whose columns are named "start"/"end" made every position read one
    base early and the "end" exclude the last base: a mutation living at 1-based
    position 101 was reported as 100. The conversion is one arithmetic step, and
    it is applied HERE, at the single boundary where detector rows become
    report rows, so every internal consumer (_dedupe_loci's overlap arithmetic,
    the region-exclusion bookkeeping) keeps the raw 0-based numbers it was
    written against. start gains +1, end stays: [a, b) in 0-based half-open is
    exactly [a+1, b] in 1-based inclusive, for both strands, because t0/t1 and
    the gene mappings are already forward-strand spans. codon_start gains +1
    the same way (codon_end is already the inclusive last base of the span).
    Rows whose coordinates are missing or not integers pass through untouched:
    the display layer already renders those as "?", and guessing a shift on a
    half-row would corrupt the few rows that legitimately carry no locus."""
    if not isinstance(row, dict):
        # flaw 515: a row that is not a dict (a consumer-supplied scalar in the
        # bucket) carries no fields and no coordinates; it reads as an empty
        # row, which per flaw 504 lands in the low-confidence bucket, instead
        # of crashing the whole bucketing step
        return {}
    out = dict(row)
    for key in ("start", "codon_start"):
        s = out.get(key)
        if isinstance(s, int) and not isinstance(s, bool):
            out[key] = s + 1
    return out


def _call_of(h):
    """flaw 682: the call value reads through the invisible-char law like
    every other externally-read cell: a consumer row's call spelled with
    paste noise ('detected\u200b', ' Detected ') matched no bucket and its
    real resistance call showed as low-confidence - the row vanished from
    detected/partial, the exact shape flaw 627 fixed for unreadable shapes.
    A str call strips and deletes the noise; every other shape keeps the
    flaw 627 law (an unreadable call reads as no assertion)."""
    c = h.get("call") if isinstance(h, dict) else None
    if isinstance(c, str):
        return c.strip().translate(_ZW_TRANSLATE)
    return c


def interpret(hits, mutations):
    """Bucket detector output into detected/partial/low-confidence/critical plus a
    drug-class summary. UI-neutral: no rendering, only report structure.
    Mutations come out sorted by (gene, codon, change); a class with no usable
    drug_class string falls back to "unknown" rather than leaking phenotype text.
    Every row is a copy carrying 1-based inclusive coordinates (see
    _report_coords): the CSV, TXT, HTML and JSON readers all consume these, and
    none of them re-derives a span from the internal 0-based numbers."""
    # flaw 512: a bucket argument in a non-list shape (None, a dict keyed by
    # gene, a bare value a consumer wrote when it recorded nothing) must not
    # crash the bucketing step. A shape with no readable rows reads as no
    # detections - the same rule _required_satisfied applies to an unparseable
    # gate (flaw 511) and the report still builds from the mutation rows.
    if not isinstance(hits, (list, tuple)):
        hits = []
    if not isinstance(mutations, (list, tuple)):
        mutations = []
    # flaw 515: a row that is not a dict (a scalar a consumer dropped into the
    # bucket) carries no fields and no coordinates; it reads as an empty row,
    # which per flaw 504 lands in the low-confidence bucket, instead of
    # crashing the bucketing step at the first .get
    hits = [h if isinstance(h, dict) else {} for h in hits]
    # flaw 630: the merge lane's flaw 518 law never reached this path. A
    # mutation row that is not a dict asserts nothing and is DROPPED
    # (dedupe_mutations' own law), not converted to an empty {} row: the {}
    # survived into the report as a real row and rendered as a blank mutation
    # row in every export, a mutation shown where nothing was asserted. And
    # interpret never ran the merge at all: dedupe_mutations exists because
    # species tables overlap, yet two identical rows (the same gene, codon and
    # change, however the codon was spelled) came out of this path as TWO
    # rows. Both laws now hold: non-dict rows drop, the merge runs, then the
    # usual 1-based coords and sort.
    mutations = [m for m in mutations if isinstance(m, dict)]
    # flaw 630: preserve_singletons keeps a lone row's raw fields (the flaw
    # 601 display reads a dict gene's keys); only true duplicates merge
    mutations = dedupe_mutations(mutations, preserve_singletons=True)
    # flaw 504: a report row missing an OPTIONAL field must not take the whole
    # bucketing step down (fmt_loc's own law). A row with no "call" asserts
    # nothing, so it lands in the low-confidence bucket - the honest
    # "shown so nothing is hidden" place - instead of raising a raw KeyError.
    detected = [_report_coords(h) for h in hits if _call_of(h) == "detected"]
    partial = [_report_coords(h) for h in hits if _call_of(h) == "partial"]
    # flaw 627: the low-confidence guard above only caught a MISSING call
    # key (the .get default fired). A row whose call key EXISTS but is an
    # unreadable shape (None, "", 0, a list, bytes - a consumer-supplied row
    # the flaw 504/515 boundary accepts) matched none of the three buckets:
    # not "detected", not "partial", and not the .get default, because .get
    # returns the row's own odd value, never the default. Such a row
    # VANISHED from the whole report - no table, no by_class, no CSV row -
    # while the flaw 504 law says an unreadable call reads as no assertion,
    # the exact shape the low-confidence bucket exists to show so nothing
    # is hidden. The bucket now takes every row that is neither detected
    # nor partial, which also keeps an explicit "low-confidence" call where
    # it already landed.
    low = [_report_coords(h) for h in hits
           if _call_of(h) not in ("detected", "partial")]
    # the curated gene list is not the only carbapenemase evidence: the
    # allele's own phenotype row naming a carbapenem drug is the bundled
    # database's assertion that the allele confers carbapenem resistance, so
    # it earns the badge even when the gene family is outside the curated list
    crit = [h for h in detected if is_critical(h.get("gene", "?"))
            or phenotype_names_carbapenem(h.get("phenotype"), h.get("notes"))]
    # flaw 489: the partial bucket had no critical gate at all, so a
    # fragmented assembly carrying a truncated mcr-1 / blaKPC hit sat in the
    # amber 'partial look-alikes' list while the UI called partials "usually
    # harmless relatives" - the page actively reassured the reader about a
    # critical-priority marker. Flaw 479 already ruled a partial hit PRESENCE
    # evidence for Required_gene gating; the same evidence must not read as a
    # harmless homolog in the plain-language block. A partial whose gene is a
    # WHO critical-priority marker (or whose own phenotype row names a
    # carbapenem drug) joins the critical list with a '(partial)' display
    # name, so the red banner and TXT summary name it honestly instead of
    # letting the harmless-relatives copy swallow it.
    crit_partials = [h for h in partial
                     if is_critical(h.get("gene", "?"))
                     or phenotype_names_carbapenem(h.get("phenotype"), h.get("notes"))]
    for h in crit_partials:
        h["display"] = f'{_badge_text(h.get("gene")) or "?"} (partial)'
    crit = crit + crit_partials
    lines = []
    by_class = defaultdict(list)
    class_display = {}
    for h in detected:
        classes = split_drug_classes(h.get("drug_class"))
        if not classes:
            classes = ["unknown"]
        for cls in classes:
            # flaw 663: the class key and the drug-name dedupe delete the
            # invisible chars (U+200B U+200C U+200D U+2060 U+FEFF) before
            # the fold, the same law the gene cells (flaw 655), drug names
            # (flaw 656), Required_gene cells (flaw 657), DB headers (flaw
            # 659), the phenotype keys (flaw 660), the Required mutation
            # cells (flaw 661) and the dedupe key (flaw 662) follow. Left
            # in, one corrupted class spelling grouped the same class into
            # two summary rows, and one corrupted drug spelling listed the
            # same drug twice inside its class.
            key = cls.translate(_ZW_TRANSLATE).lower()
            class_display.setdefault(key, cls)   # keep the first casing a reader saw
            by_class[key].append(h)
    for key in sorted(by_class):
        hs = by_class[key]
        seen_d = {}
        for h in hs:
            for d in _drug_names(h.get("phenotype")):
                d = d.strip().translate(_ZW_TRANSLATE)
                if d and d.lower() not in seen_d:
                    seen_d[d.lower()] = d   # the same drug in two casings is one drug
        drugs = sorted(seen_d.values(), key=str.lower)
        # flaw 510: a non-string gene (a consumer-supplied row) must not break
        # the set/sort - it reads as text, like every other field
        genes = sorted({_badge_text(h.get("gene")) or "?" for h in hs})
        lines.append({"drug_class": class_display[key], "drugs": drugs, "genes": genes})
    mutations = sorted((_report_coords(m) for m in mutations),
                       key=lambda m: (_badge_text(m.get("gene")),
                                      _codon_key(m.get("codon", 0)),
                                      _badge_text(m.get("change"))))
    # flaw 488: the critical list above reads DETECTED calls only, so a point
    # mutation tied to a carbapenem phenotype (the shipped campylobacter
    # porA/cmeA rows: Class Carbapenem, Phenotype 'Ertapenem, Meropenem')
    # reached the amber mutation banner while the SAME carbapenem evidence
    # arriving as an acquired gene earned the red critical banner and the
    # plain summary's 'Stop and pay attention' line. Critical mutations join
    # the list with a display name ('porA G56D') - a bare gene name would read
    # as an acquired marker - and the renderers prefer the display when set.
    crit_muts = [m for m in mutations
                 if is_critical(m.get("gene", ""))
                 or phenotype_names_carbapenem(m.get("phenotype"), m.get("notes"))]
    for m in crit_muts:
        # flaw 575: a mutation row with NO gene key but a carbapenem
        # phenotype still earns its critical badge (is_critical and
        # phenotype_names_carbapenem both read via .get), and then the
        # display line indexed m["gene"] directly - a KeyError that killed
        # the whole bucketing step on one hand-built row. Every other gene
        # access here reads via .get with a fallback (the genes sort reads
        # "?", flaw 510); the display reads the same way.
        m["display"] = f'{_badge_text(m.get("gene")) or "?"} {_badge_text(m.get("change"))}'
    crit = crit + crit_muts
    return {"detected": detected, "partial": partial, "critical": crit,
            "low_confidence": low, "by_class": lines, "mutations": mutations}
