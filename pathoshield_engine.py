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

import os, re, functools
from collections import defaultdict
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

K = 15                       # seed length: 4^15 space keeps random hits ~1e-6/genome-base
PATHOSHIELD_VERSION = "2.2.0"

MIN_FAMILY_SEEDS = 20        # stage-A trigger
MIN_POINT_SEEDS = 25         # wild-type gene trigger
MIN_IDENTITY = 0.90          # ResFinder convention
MIN_COVERAGE = 0.90
PARTIAL_COVERAGE = 0.60
MIN_REPORT_IDENTITY = 0.70   # below this even a low-confidence line is pure noise
MAX_ALLELE_SHORTLIST = 5     # alleles aligned per candidate region, by seed rank
STRIDE_SMALL, STRIDE_MEDIUM, STRIDE_LARGE = 2, 5, 10   # seed sampling stride by family size
SEED_CLUSTER_GAP_GENE = 800  # bp gap that splits two seed clusters of one family
SEED_CLUSTER_GAP_POINT = 1000
REGION_FLANK_GENE = 300      # padding around a seed cluster before aligning
REGION_FLANK_POINT = 500
MAX_REGION_BP = 60000        # candidate regions larger than this are skipped
MAX_POS_PER_KMER = 2000      # k-mers lighting up more positions than this are low-complexity noise
POINT_SPAN_FACTOR, POINT_SPAN_PAD = 2.5, 2000          # max cluster span for a wild-type gene
_AA_LETTERS = set("ACDEFGHIKLMNPQRSTVWY")

REVCMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

def revcomp(s):
    return s.translate(REVCMP)[::-1]

@functools.lru_cache(maxsize=4096)
def _rc_cached(seq):
    """revcomp with a cache: _region_stats asks for the same allele repeatedly."""
    return revcomp(seq)

_CLEAN = re.compile(r"[^ACGTacgtNn]")

# ----------------------------------------------------------------------------- 
# FASTA I/O
# -----------------------------------------------------------------------------
def read_fasta(path_or_text, is_path=True):
    """Return list of (contig_name, sequence_upper).

    Guards (added in 2.1, extended in 2.2): FASTQ input is rejected loudly; ALL
    whitespace inside sequence lines is removed (it used to silently become N
    bases); contig names are made unique so two ">contig_1" headers can never
    collide; empty records (header with no sequence) are dropped; UTF-8 BOM is
    stripped; file reads are pinned to UTF-8 with replacement for bad bytes;
    old-style ";" FASTA comment lines are skipped.
    """
    if is_path:
        with open(path_or_text, "r", encoding="utf-8", errors="replace") as fh:
            raw = fh.read()
    else:
        raw = path_or_text
    if raw.startswith("\ufeff"):
        raw = raw.lstrip("\ufeff")        # Windows/Excel BOM before the first header
    if raw.lstrip().startswith("@"):
        raise ValueError("This looks like FASTQ (reads with quality scores), not FASTA. "
                         "PathoShield needs an assembled genome or plasmid: a FASTA file "
                         "with '>' header lines.")
    contigs, name, chunks, seen_names = [], None, [], {}
    for line in raw.splitlines():
        line = "".join(line.split())          # strip ALL whitespace, internal included
        if not line:
            continue
        if line.startswith(";"):
            continue                          # old-style FASTA comment lines
        if line.startswith(">"):
            if name is not None and chunks:
                contigs.append((name, "".join(chunks).upper()))
            hdr = line[1:].split()
            base = hdr[0] if hdr else f"contig_{len(contigs) + 1}"
            n = seen_names.get(base, 0)
            seen_names[base] = n + 1
            name = base if n == 0 else f"{base}.{n + 1}"
            chunks = []
        else:
            chunks.append(_CLEAN.sub("N", line.upper()))
    if name is not None and chunks:
        contigs.append((name, "".join(chunks).upper()))
    return contigs


def write_fasta(path, records, width=70):
    """Write records as a wrapped FASTA file (default 70 columns)."""
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(">" + name + "\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")

# -----------------------------------------------------------------------------
# Reference database loading
# -----------------------------------------------------------------------------
class ReferenceDB:
    """ResFinder alleles (+ phenotypes) and PointFinder wild-type/mutation data."""

    def __init__(self, refdb_dir="refdb", pfdb_dir="pfdb",
                 include_classes=None, pointfinder_species=None):
        self.alleles = []          # dicts: name, family, seq, cls
        self.phenotypes = {}       # allele name -> {class, phenotype, mechanism, pmids}
        self._load_resfinder(refdb_dir, include_classes)
        self.species_tables = {}   # species -> {gene -> wt seq}
        self.mutation_tables = {}  # species -> list of mutation dicts
        if pointfinder_species:
            self._load_pointfinder(pfdb_dir, pointfinder_species)
        # family -> list of allele indices
        self.family_index = defaultdict(list)
        for i, a in enumerate(self.alleles):
            self.family_index[a["family"]].append(i)

    @staticmethod
    def parse_allele_name(header):
        """ResFinder header: gene_alleleNo_accession, e.g. mcr-1.1_1_KP347127.
        Returns (family, gene, accession): family is the gene WITHOUT its trailing
        allele number (mcr-1.1 -> mcr-1, blaCTX-M-15 -> blaCTX-M); gene keeps it."""
        parts = header.split("_")
        if len(parts) >= 3:
            gene = "_".join(parts[:-2])
            accession = parts[-1]
        else:
            gene, accession = header, ""
        family = re.sub(r"[-.]\d+$", "", gene)
        return family, gene, accession

    def _load_resfinder(self, refdb_dir, include_classes):
        pheno_path = os.path.join(refdb_dir, "phenotypes.txt")
        if not os.path.exists(pheno_path):
            raise FileNotFoundError(
                f"{pheno_path} is missing: the ResFinder database looks incomplete. "
                "Re-extract the bundled refdb archive.")
        pheno = pd.read_csv(pheno_path, sep="\t", dtype=str, keep_default_na=False,
                            encoding="utf-8")
        for _, row in pheno.iterrows():
            self.phenotypes[row["Gene_accession no."]] = {
                "class": row["Class"],
                "phenotype": row["Phenotype"],
                "mechanism": row["Mechanism of resistance"],
                "pmids": row["PMID"],
            }
        fsa_files = sorted(f for f in os.listdir(refdb_dir) if f.endswith(".fsa")
                           and f != "all.fsa")
        seen_names = set()
        classes = set()
        n_skipped_short = n_skipped_nheavy = 0
        for fn in fsa_files:
            cls = fn[:-4]
            if include_classes and cls not in include_classes:
                continue
            classes.add(cls)
            for name, seq in read_fasta(os.path.join(refdb_dir, fn), is_path=True):
                if len(seq) < 200:
                    n_skipped_short += 1
                    continue
                if "N" * 15 in seq:
                    n_skipped_nheavy += 1
                    continue
                if name in seen_names:      # the same allele twice would double-vote
                    continue
                seen_names.add(name)
                family, gene, accession = self.parse_allele_name(name)
                self.alleles.append({"name": name, "family": family, "gene": gene,
                                     "accession": accession, "seq": seq,
                                     "cls": cls,
                                     "pheno": self.phenotypes.get(name, {})})
        self.n_alleles = len(self.alleles)
        self.classes = sorted(classes)
        self.n_skipped_alleles = n_skipped_short + n_skipped_nheavy
        self.db_skips = {"too_short": n_skipped_short, "n_heavy": n_skipped_nheavy}

    def _load_pointfinder(self, pfdb_dir, species_list):
        self.pf_species_requested = list(species_list)
        self.pf_tables_missing = []
        self.pf_rows_skipped = 0
        for sp in species_list:
            sp_dir = os.path.join(pfdb_dir, sp)
            if not os.path.isdir(sp_dir):
                self.pf_tables_missing.append(sp)
                continue
            wts = {}
            genes_txt = os.path.join(sp_dir, "genes.txt")
            gene_whitelist = None
            if os.path.exists(genes_txt):
                with open(genes_txt, encoding="utf-8", errors="replace") as fh:
                    gene_whitelist = {ln.strip().split("#")[0].strip()
                                      for ln in fh if ln.strip()}
            for fn in os.listdir(sp_dir):
                if not fn.endswith(".fsa") or "promoter" in fn:
                    continue
                gene = fn[:-4]
                if gene_whitelist and gene not in gene_whitelist:
                    continue
                recs = read_fasta(os.path.join(sp_dir, fn), is_path=True)
                if recs:
                    wts[gene] = recs[0][1]
            pheno_file = os.path.join(sp_dir, "phenotypes.txt")
            muts = []
            if os.path.exists(pheno_file):
                pf = pd.read_csv(pheno_file, sep="\t", dtype=str, keep_default_na=False)
                pf.columns = [c.lstrip("#") for c in pf.columns]
                for _, row in pf.iterrows():
                    if row.get("TypeGene", "AA") != "AA":
                        self.pf_rows_skipped += 1
                        continue
                    if row.get("Ref_codon", "") not in _AA_LETTERS:
                        # 'ins' rows and nucleotide insertions: not codon-level
                        self.pf_rows_skipped += 1
                        continue
                    acc = row.get("Gene_accession", "")
                    gene = acc.split("_")[0] if acc else ""
                    muts.append({
                        "gene": gene,
                        "acc": row.get("Gene_accession", ""),
                        "codon": int(re.sub(r"\D", "", row["Codon_pos"]) or 0),
                        "ref_aa": row["Ref_codon"],
                        "res_aa": row["Res_codon"],
                        "class": row.get("Class", ""),
                        "phenotype": row["Phenotype"],
                        "pmids": row.get("PMID", ""),
                        "notes": row.get("Notes", ""),
                    })
            self.species_tables[sp] = wts
            self.mutation_tables[sp] = muts

# -----------------------------------------------------------------------------
# Stage A: k-mer seeding index
# -----------------------------------------------------------------------------
_LUT = np.full(256, 5, dtype=np.uint8)
for _c, _v in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
    _LUT[ord(_c)] = _v

def _pack_kmers(codes):
    """All forward k-mers packed into uint64 (0 for k-mers containing N)."""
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

class GenomeIndex:
    """Canonical k-mer index over a list of contigs: strand-resolved lookup in
    stage B. Memory scales with genome size; k-mers matching more than
    MAX_POS_PER_KMER positions are treated as low-complexity noise and dropped."""

    def __init__(self, contigs):
        self.contigs = contigs
        self.skipped_short_contigs = 0   # contigs shorter than K can hold no seeds
        keys_all, pos_all, cidx_all = [], [], []
        for ci, (name, seq) in enumerate(contigs):
            codes = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
            pf, badf = _pack_kmers(codes)
            if pf is None:
                self.skipped_short_contigs += 1
                continue
            # reverse-strand codes without materializing a revcomp string:
            # complementing A<->T and C<->G is (3 - code) for ACGT, then reverse
            codes_r = np.where(codes <= 3, 3 - codes, codes)[::-1]
            pr, badr = _pack_kmers(codes_r)
            # Q[i] = reverse-strand kmer hash for fwd position i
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
        """Return (key_idx, pos, cidx) arrays for each matching query k-mer.
        K-mers matching more than MAX_POS_PER_KMER positions are dropped as
        low-complexity noise."""
        if len(query_hashes) == 0 or len(self.keys) == 0:
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int32)
        qi = np.searchsorted(self.keys, query_hashes)
        qi_c = np.clip(qi, 0, len(self.keys) - 1)
        hit = self.keys[qi_c] == query_hashes
        idx = np.flatnonzero(hit)
        if idx.size:
            # seeds that light up thousands of positions (low-complexity k-mers)
            # cost memory and add no specificity: drop them
            uq, inv = np.unique(query_hashes[idx], return_inverse=True)
            cnt = np.bincount(inv)
            idx = idx[cnt[inv] <= 2000]
        return idx, self.pos[qi_c[idx]], self.cidx[qi_c[idx]]

def allele_kmers(seq, stride=1):
    codes = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    packed, bad = _pack_kmers(codes)
    if packed is None:
        return np.zeros(0, dtype=np.uint64)
    codes_r = np.where(codes <= 3, 3 - codes, codes)[::-1]
    pr, badr = _pack_kmers(codes_r)
    q = pr[::-1].copy()
    bad = bad | badr[::-1].copy()
    canon = np.minimum(packed, q)
    canon[bad] = 0
    return canon[::stride]

def _cluster_positions(positions, gap=800):
    """Split sorted positions into clusters."""
    if len(positions) == 0:
        return []
    positions = np.sort(np.unique(positions))
    breaks = np.flatnonzero(np.diff(positions) > gap)
    starts = np.concatenate(([0], breaks + 1))
    ends = np.concatenate((breaks + 1, [len(positions)]))
    return [(positions[s], positions[e - 1], e - s) for s, e in zip(starts, ends)]

# -----------------------------------------------------------------------------
# Stage B: alignment
# -----------------------------------------------------------------------------
# match/mismatch/gap scores tuned like BLASTN rewards-vs-penalties and verified
# on the 7-record benchmark (they separate true alleles from ~80% homologs)
_ALIGNER = PairwiseAligner(mode="local",
                           match_score=2.0, mismatch_score=-1.37,
                           open_gap_score=-5.13, extend_gap_score=-0.47)
# gene-level scoring is looser on purpose: short protein-coding wild types need
# milder gap penalties than full alleles, and this pair separates true codon
# spans from paralog noise in the benchmark
_POINT_ALIGNER = PairwiseAligner(mode="local", match_score=2.0, mismatch_score=-1.0,
                                 open_gap_score=-5.0, extend_gap_score=-0.5)

def _align_stats(allele, region):
    """Local alignment allele vs region -> (identity, coverage, aligned_len, t_start, t_end)."""
    a = _ALIGNER.align(allele, region)
    try:
        aln = a[0]
    except (OverflowError, IndexError):
        # astronomically many optimal alignments (repetitive region): treat as no confident call
        return 0.0, 0.0, 0, 0, 0
    matches = 0
    aligned = 0
    a_arr = np.frombuffer(allele.encode(), dtype=np.uint8)
    r_arr = np.frombuffer(region.encode(), dtype=np.uint8)
    for (qs, qe), (ts, te) in zip(*aln.aligned):
        matches += int(np.sum(a_arr[qs:qe] == r_arr[ts:te]))
        aligned += qe - qs
    if aligned == 0:
        return 0.0, 0.0, 0, 0, 0
    identity = matches / aligned
    coverage = aligned / len(allele)
    t0, t1 = aln.aligned[1][0][0], aln.aligned[1][-1][1]
    return identity, coverage, aligned, t0, t1

def _region_stats(allele, contigs, ci, start, end):
    """Best local match of allele in contig slice [start,end).
    Returns start/end as a 0-based half-open span on the FORWARD contig strand,
    regardless of which orientation matched (the strand field says which)."""
    seq = contigs[ci][1]
    lo = max(0, start); hi = min(len(seq), end)
    region = seq[lo:hi]
    fwd = _align_stats(allele, region)
    rev = _align_stats(_rc_cached(allele), region)
    identity, coverage, aligned, t0, t1 = (fwd if (fwd[0], fwd[1]) >= (rev[0], rev[1]) else rev)
    strand = "+" if (fwd[0], fwd[1]) >= (rev[0], rev[1]) else "-"
    # t0..t1 is already the forward-contig span where the matching orientation sits
    return {"identity": identity, "coverage": coverage,
            "contig": contigs[ci][0], "ci": ci, "start": lo + t0, "end": lo + t1,
            "strand": strand}

# -----------------------------------------------------------------------------
# The detector
# -----------------------------------------------------------------------------
def detect_alleles(genome_index, refdb, max_alleles_per_family=60):
    """Stage A+B: k-mer seeding, then Smith-Waterman confirmation.
    max_alleles_per_family caps how many of a family's alleles (ranked by seed
    density) get aligned per candidate region. Returns (hits, scan_stats)."""
    families = sorted(refdb.family_index.items())  # deterministic order across runs
    # 1. gather family k-mer queries
    fam_ids, hashes = [], []
    for fi, (fam, idxs) in enumerate(families):
        seen = set()
        stride = STRIDE_SMALL if len(idxs) <= 60 else (STRIDE_MEDIUM if len(idxs) <= 150 else STRIDE_LARGE)
        for ai in idxs:
            for h in allele_kmers(refdb.alleles[ai]["seq"], stride=stride):
                if h:
                    seen.add(int(h))
        if not seen:
            continue
        arr = np.fromiter(seen, dtype=np.uint64, count=len(seen))
        fam_ids.append(fi)
        hashes.append(arr)
    if not hashes:
        return [], {"families_total": len(families), "families_with_seeds": 0,
                    "alignments_done": 0, "regions_skipped_too_large": 0,
                    "seeds_looked_up": 0}
    hash_cat = np.concatenate(hashes)
    fam_of = np.concatenate([np.full(len(h), f, dtype=np.int32)
                             for f, h in zip(fam_ids, hashes)])
    hit_idx, positions, cidx = genome_index.lookup(hash_cat)

    # 2. per family, cluster matched genome positions
    fam_positions = defaultdict(list)
    for hi_pos, pos, ci in zip(hit_idx, positions, cidx):
        fam_positions[int(fam_of[hi_pos])].append((pos, int(ci)))

    hits = []
    alignments_done = 0
    regions_skipped = 0
    clusters_skipped = 0
    alleles_shortlisted = 0
    loci_deduped = 0
    for fi, plist in fam_positions.items():
        fam, idxs = families[fi]
        fam_len = max(len(refdb.alleles[i]["seq"]) for i in idxs)
        by_contig = defaultdict(list)
        for pos, ci in plist:
            by_contig[ci].append(pos)
        # 3. rank the family's alleles by seed density ONCE per family,
        # not once per seed cluster (the old code re-ran every lookup per cluster)
        scored = []
        for ai in idxs:
            allele = refdb.alleles[ai]
            km = allele_kmers(allele["seq"], stride=1)
            m = genome_index.lookup(km)[0].size
            scored.append((m, ai))
        scored.sort(reverse=True)
        scored = scored[:max_alleles_per_family]
        alleles_shortlisted += len(scored[:MAX_ALLELE_SHORTLIST])
        for ci, positions_c in by_contig.items():
            for c0, c1, cnt in _cluster_positions(np.array(positions_c), gap=SEED_CLUSTER_GAP_GENE):
                span = c1 - c0
                if cnt < MIN_FAMILY_SEEDS or span > 1.5 * fam_len + 1500:
                    clusters_skipped += 1
                    continue
                lo = max(0, c0 - REGION_FLANK_GENE); hi = c1 + fam_len + REGION_FLANK_GENE
                seq = genome_index.contigs[ci][1]
                region = seq[lo:hi]
                if len(region) > MAX_REGION_BP:
                    regions_skipped += 1
                    continue
                best = None
                for _, ai in scored[:MAX_ALLELE_SHORTLIST]:
                    allele = refdb.alleles[ai]
                    alignments_done += 1
                    st = _region_stats(allele["seq"], genome_index.contigs, ci, lo, hi)
                    st["allele"] = allele
                    if best is None or st["identity"] > best["identity"]:
                        best = st
                if best and best["identity"] >= MIN_REPORT_IDENTITY:
                    a = best["allele"]
                    hits.append({
                        "gene_family": fam,
                        "gene": a["gene"],
                        "allele": a["name"],
                        "accession": a["accession"],
                        "drug_class": a["pheno"].get("class", a["cls"]),
                        "phenotype": a["pheno"].get("phenotype", ""),
                        "mechanism": a["pheno"].get("mechanism", ""),
                        "pmids": a["pheno"].get("pmids", ""),
                        "identity_pct": round(100 * best["identity"], 1),
                        "coverage_pct": round(100 * best["coverage"], 1),
                        "contig": best["contig"],
                        "start": int(best["start"]),
                        "end": int(best["end"]),
                        "strand": best["strand"],
                        "call": ("detected" if (best["identity"] >= MIN_IDENTITY and
                                                best["coverage"] >= MIN_COVERAGE)
                                 else ("partial" if (best["coverage"] >= PARTIAL_COVERAGE and
                                                     (best["identity"] >= MIN_IDENTITY or
                                                      best["coverage"] >= MIN_COVERAGE))
                                       else "low-confidence")),
                    })
    # dedupe: keep the best call per genomic locus. Same gene family merges on any
    # overlap; different families must overlap >=50% of the shorter span (co-located
    # distinct genes in integrons/transposons must both survive).
    tier = {"detected": 2, "partial": 1, "low-confidence": 0}
    rank = lambda h: (tier[h["call"]], h["identity_pct"], h["coverage_pct"])
    hits.sort(key=lambda h: (h["contig"], h["start"]))
    kept = []
    for h in hits:
        drop_i = None
        for i, k in enumerate(kept):
            if k["contig"] != h["contig"]:
                continue
            ov = min(h["end"], k["end"]) - max(h["start"], k["start"])
            if ov <= 0:
                continue
            shorter = min(h["end"] - h["start"], k["end"] - k["start"])
            if h["gene_family"] == k["gene_family"] or (shorter and ov >= 0.5 * shorter):
                drop_i = i
                break
        if drop_i is None:
            kept.append(h)
        else:
            loci_deduped += 1
        if drop_i is not None and drop_i < len(kept) and rank(h) > rank(kept[drop_i]):
            old = kept[drop_i]
            kept[drop_i] = h
            # the promoted hit may now dominate other kept entries: re-check them
            # (the old code stopped after one swap, leaving a dominated call alive)
            survivors = []
            for k in kept:
                if k is h:
                    survivors.append(k)
                    continue
                if k["contig"] == h["contig"]:
                    ov = min(h["end"], k["end"]) - max(h["start"], k["start"])
                    shorter = min(h["end"] - h["start"], k["end"] - k["start"])
                    if (ov > 0 and shorter
                            and (h["gene_family"] == k["gene_family"] or ov >= 0.5 * shorter)
                            and rank(k) < rank(h)):
                        continue      # dominated by the promoted hit: drop it
                survivors.append(k)
            kept = survivors
    stats = {"families_total": len(families),
             "families_with_seeds": len(fam_ids),
             "families_without_genome_hits": len(families) - len(fam_positions),
             "alleles_shortlisted": alleles_shortlisted,
             "clusters_skipped": clusters_skipped,
             "alignments_done": alignments_done,
             "regions_skipped_too_large": regions_skipped,
             "seeds_looked_up": int(hash_cat.size),
             "loci_deduped": loci_deduped}
    return sorted(kept, key=lambda h: (-tier[h["call"]], -h["identity_pct"], h["gene"])), stats


def detect_point_mutations(genome_index, refdb):
    """Stage C. Map each species' wild-type gene to the genome, then read the
    annotated resistance codons off the alignment.
    species selection happens in ReferenceDB (pointfinder_species); tables whose
    directory is missing are reported, not fatal.
    Returns (mutation_hits, mapped_genes, point_stats) so callers can show the
    machinery ran: point_stats names missing tables, skipped rows and skipped
    clusters. mutation_hits carry coverage and locus coordinates per mutation."""
    results = []
    mapped_genes = []
    p_regions_skipped = 0
    p_weak_clusters_skipped = 0
    aligner = _POINT_ALIGNER
    codon_table = {}
    for sp, wts in refdb.species_tables.items():
        for gene, seq in wts.items():
            km = allele_kmers(seq, stride=3)
            if km.size == 0:
                continue
            hit_idx, positions, cidx = genome_index.lookup(km)
            if hit_idx.size < MIN_POINT_SEEDS:
                continue
            by_contig = defaultdict(list)
            for pos, ci in zip(positions, cidx):
                by_contig[int(ci)].append(int(pos))
            mapped = None
            clusters = []
            for ci, plist in by_contig.items():
                for c0, c1, cnt in _cluster_positions(np.array(plist), gap=SEED_CLUSTER_GAP_POINT):
                    clusters.append((cnt, ci, c0, c1))
            clusters.sort(reverse=True)
            best_cnt = clusters[0][0] if clusters else 0
            for cnt, ci, c0, c1 in clusters:
                # weak secondary clusters only ever cross-map; never pay to align them
                if cnt < max(15, 0.3 * best_cnt):
                    p_weak_clusters_skipped += 1
                    continue
                span = c1 - c0
                if span > POINT_SPAN_FACTOR * len(seq) + POINT_SPAN_PAD:
                    continue
                lo = max(0, c0 - REGION_FLANK_POINT)
                hi = min(len(genome_index.contigs[ci][1]), c1 + len(seq) + REGION_FLANK_POINT)
                region = genome_index.contigs[ci][1][lo:hi]
                if len(region) > MAX_REGION_BP:
                    p_regions_skipped += 1
                    continue
                st = _region_stats(seq, genome_index.contigs, ci, lo, hi)
                if st["identity"] >= 0.80 and (mapped is None or st["identity"] > mapped["identity"]):
                    mapped = st
                    if st["identity"] >= 0.99 and st["coverage"] >= 0.9:
                        break  # species-exact locus found; nothing better exists
            if not mapped:
                continue
            mapped_genes.append({"species_ref": sp, "gene": gene,
                                 "identity_pct": round(100 * mapped["identity"], 1),
                                 "coverage_pct": round(100 * mapped["coverage"], 1),
                                 "contig": mapped["contig"],
                                 "start": int(mapped["start"]), "end": int(mapped["end"])})
            # mutation readout needs a same-species mapping; cross-species
            # hits must never vote on resistance codons
            if mapped["identity"] < 0.95 or mapped["coverage"] < 0.90:
                continue
            # extract aligned genome stretch in reference orientation
            contig_seq = genome_index.contigs[mapped["ci"]][1]
            seg = contig_seq[mapped["start"]:mapped["end"]]
            if mapped["strand"] == "-":
                seg = revcomp(seg)
            # walk the wild-type against seg, but only track the codon starts
            # the species' mutation table actually asks about (not every base)
            muts = refdb.mutation_tables[sp]
            needed_starts = {(m["codon"] - 1) * 3 for m in muts
                             if m["gene"] == gene and m["codon"] > 0}
            if not needed_starts:
                continue
            try:
                aln = aligner.align(seq, seg)[0]
            except (OverflowError, IndexError):
                continue
            wt_pos_to_seg = {}
            for (qs, qe), (ts, te) in zip(*aln.aligned):
                for w in range(qs, qe):
                    if w in needed_starts:
                        wt_pos_to_seg[w] = ts + (w - qs)
            for m in muts:
                if m["gene"] != gene:
                    continue
                codon = m["codon"]
                if codon <= 0:
                    continue
                wt_codon_start = (codon - 1) * 3
                seg_idx = wt_pos_to_seg.get(wt_codon_start)
                if seg_idx is None or seg_idx + 3 > len(seg):
                    continue
                obs_codon = seg[seg_idx:seg_idx + 3]
                if "N" in obs_codon or len(obs_codon) < 3:
                    continue
                try:
                    obs_aa = str(Seq(obs_codon).translate())
                except Exception:
                    continue
                if obs_aa == m["ref_aa"]:
                    continue
                if obs_aa not in [a.strip() for a in m["res_aa"].split(",")]:
                    continue
                results.append({
                        "species_ref": sp.replace("_", " "),
                        "gene": gene,
                        "codon": codon,
                        "change": f'{m["ref_aa"]}{codon}{obs_aa}',
                        "gene_ref": m["acc"] or f"{gene}_wt",
                        "identity_pct": round(100 * mapped["identity"], 1),
                        "coverage_pct": round(100 * mapped["coverage"], 1),
                        "start": int(mapped["start"]), "end": int(mapped["end"]),
                        "drug_class": m["class"],
                        "phenotype": m["phenotype"],
                        "pmids": m["pmids"],
                        "notes": m["notes"],
                        "contig": mapped["contig"],
                        "call": "detected",
                    })
    point_stats = {
        "tables_requested": list(getattr(refdb, "pf_species_requested", [])),
        "tables_missing": sorted(getattr(refdb, "pf_tables_missing", [])),
        "genes_mapped": len(mapped_genes),
        "mutation_rows_skipped": int(getattr(refdb, "pf_rows_skipped", 0)),
        "regions_skipped_too_large": p_regions_skipped,
        "weak_clusters_skipped": p_weak_clusters_skipped,
    }
    return results, mapped_genes, point_stats

# -----------------------------------------------------------------------------
# Interpretation
# -----------------------------------------------------------------------------
CARBAPENEM_OXA = {"blaOXA-48", "blaOXA-181", "blaOXA-232", "blaOXA-231",
                  "blaOXA-244", "blaOXA-245", "blaOXA-439", "blaOXA-483",
                  "blaOXA-23", "blaOXA-58"}

def is_critical(gene):
    """True for WHO critical-priority markers: carbapenemases and colistin genes,
    plus gram-positive anchors (mecA/mecc, vanA/vanB, optrA/poxtA/cfr) and tet(X4)."""
    g = gene.lower()
    return (g.startswith(("blandm", "blakpc", "blavim", "blaimp", "mcr-"))
            or g in ("vana", "vanb", "meca", "mecc", "optra", "poxta", "cfr", "tet(x4)")
            or gene in CARBAPENEM_OXA)

def dedupe_mutations(muts):
    """One call per (gene, change): species tables overlap (E. coli and K. pneumoniae
    share gyrA numbering), so the same biological mutation fires from two tables."""
    out = {}
    for mu in muts:
        key = (mu["gene"], mu["change"])
        if key in out:
            have = {p.strip() for p in re.split(r",\s*", out[key]["phenotype"])}
            for p in re.split(r",\s*", mu["phenotype"]):
                if p and p not in have:
                    out[key]["phenotype"] += ", " + p
                    have.add(p)
            have_c = {c.strip() for c in out[key].get("drug_class", "").split(",")}
            for c in re.split(r",\s*", mu.get("drug_class", "")):
                if c and c not in have_c:
                    out[key]["drug_class"] = (out[key].get("drug_class", "") + ", " + c).strip(", ")
                    have_c.add(c)
            pm_have = {q.strip() for q in re.split(r"[;\s]+", out[key].get("pmids", "")) if q.strip()}
            for q in re.split(r"[;\s]+", mu.get("pmids", "")):
                if q and q not in pm_have:
                    out[key]["pmids"] = (out[key].get("pmids", "") + " " + q).strip()
                    pm_have.add(q)
            nt = mu.get("notes", "")
            if nt and nt not in out[key].get("notes", ""):
                out[key]["notes"] = (out[key].get("notes", "") + " | " + nt).strip(" |")
            continue
        out[key] = dict(mu)
    return sorted(out.values(), key=lambda m: (m["gene"], m["codon"]))

def interpret(hits, mutations):
    """Bucket detector output into detected/partial/low-confidence/critical plus a
    drug-class summary. UI-neutral: no rendering, only report structure."""
    detected = [h for h in hits if h["call"] == "detected"]
    partial = [h for h in hits if h["call"] == "partial"]
    low = [h for h in hits if h["call"] == "low-confidence"]
    crit = [h for h in detected if is_critical(h["gene"])]
    lines = []
    by_class = defaultdict(list)
    for h in detected:
        by_class[h["drug_class"] or "unknown"].append(h)
    for cls, hs in sorted(by_class.items()):
        drugs = sorted({d.strip() for h in hs for d in h["phenotype"].split(",") if d.strip()})
        genes = sorted({h["gene"] for h in hs})
        lines.append({"drug_class": cls, "drugs": drugs, "genes": genes})
    mutations = sorted(mutations, key=lambda m: (m.get("gene", ""), m.get("codon", 0),
                                                 m.get("change", "")))
    return {"detected": detected, "partial": partial, "critical": crit,
            "low_confidence": low, "by_class": lines, "mutations": mutations}
