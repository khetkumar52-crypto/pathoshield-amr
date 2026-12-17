#!/usr/bin/env python3
"""
PathoShield 2.0 -- genomic antimicrobial-resistance (AMR) detection engine.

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

import os, re
from collections import defaultdict
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

K = 15                       # seed length: 4^15 space keeps random hits ~1e-6/genome-base
MIN_FAMILY_SEEDS = 20        # stage-A trigger
MIN_POINT_SEEDS = 25         # wild-type gene trigger
MIN_IDENTITY = 0.90          # ResFinder convention
MIN_COVERAGE = 0.90
PARTIAL_COVERAGE = 0.60
_AA_LETTERS = set("ACDEFGHIKLMNPQRSTVWY")

REVCMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

def revcomp(s):
    return s.translate(REVCMP)[::-1]

_CLEAN = re.compile(r"[^ACGTacgtNn]")

# ----------------------------------------------------------------------------- 
# FASTA I/O
# -----------------------------------------------------------------------------
def read_fasta(path_or_text, is_path=True):
    """Return list of (contig_name, sequence_upper)."""
    if is_path:
        with open(path_or_text, "r") as fh:
            raw = fh.read()
    else:
        raw = path_or_text
    contigs, name, chunks = [], None, []
    for line in raw.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                contigs.append((name, "".join(chunks).upper()))
            hdr = line[1:].split()
            name, chunks = (hdr[0] if hdr else f"contig_{len(contigs) + 1}"), []
        else:
            chunks.append(_CLEAN.sub("N", line.upper()))
    if name is not None:
        contigs.append((name, "".join(chunks).upper()))
    return contigs


def write_fasta(path, records, width=70):
    with open(path, "w") as fh:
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
        pheno = pd.read_csv(os.path.join(refdb_dir, "phenotypes.txt"), sep="\t",
                            dtype=str, keep_default_na=False)
        for _, row in pheno.iterrows():
            self.phenotypes[row["Gene_accession no."]] = {
                "class": row["Class"],
                "phenotype": row["Phenotype"],
                "mechanism": row["Mechanism of resistance"],
                "pmids": row["PMID"],
            }
        fsa_files = sorted(f for f in os.listdir(refdb_dir) if f.endswith(".fsa")
                           and f != "all.fsa")
        for fn in fsa_files:
            cls = fn[:-4]
            if include_classes and cls not in include_classes:
                continue
            for name, seq in read_fasta(os.path.join(refdb_dir, fn), is_path=True):
                if len(seq) < 200 or "N" * 15 in seq:
                    continue
                family, gene, accession = self.parse_allele_name(name)
                self.alleles.append({"name": name, "family": family, "gene": gene,
                                     "accession": accession, "seq": seq,
                                     "cls": cls,
                                     "pheno": self.phenotypes.get(name, {})})

    def _load_pointfinder(self, pfdb_dir, species_list):
        for sp in species_list:
            sp_dir = os.path.join(pfdb_dir, sp)
            if not os.path.isdir(sp_dir):
                continue
            wts = {}
            genes_txt = os.path.join(sp_dir, "genes.txt")
            gene_whitelist = None
            if os.path.exists(genes_txt):
                with open(genes_txt) as fh:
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
                        continue
                    if row.get("Ref_codon", "") not in _AA_LETTERS:
                        continue  # 'ins' rows and nucleotide insertions: not codon-level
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
    """Canonical k-mer index over a list of contigs. fwd lookup, strand resolved in stage B."""

    def __init__(self, contigs):
        self.contigs = contigs
        keys_all, pos_all, cidx_all = [], [], []
        for ci, (name, seq) in enumerate(contigs):
            codes = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
            pf, badf = _pack_kmers(codes)
            if pf is None:
                continue
            rc = np.frombuffer(revcomp(seq).encode(), dtype=np.uint8)
            codes_r = _LUT[rc]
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
        """Return (key_idx, pos, cidx) arrays for each matching query k-mer."""
        if len(query_hashes) == 0 or len(self.keys) == 0:
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int32)
        qi = np.searchsorted(self.keys, query_hashes)
        qi_c = np.clip(qi, 0, len(self.keys) - 1)
        hit = self.keys[qi_c] == query_hashes
        return np.flatnonzero(hit), self.pos[qi_c[hit]], self.cidx[qi_c[hit]]

def allele_kmers(seq, stride=1):
    codes = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    packed, bad = _pack_kmers(codes)
    if packed is None:
        return np.zeros(0, dtype=np.uint64)
    rc = np.frombuffer(revcomp(seq).encode(), dtype=np.uint8)
    pr, badr = _pack_kmers(_LUT[rc])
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
_ALIGNER = PairwiseAligner(mode="local",
                           match_score=2.0, mismatch_score=-1.37,
                           open_gap_score=-5.13, extend_gap_score=-0.47)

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
    for (qs, qe), (ts, te) in zip(*aln.aligned):
        block = aligned + (qe - qs)
        matches += sum(1 for i in range(qe - qs)
                       if allele[qs + i] == region[ts + i])
        aligned += qe - qs
    if aligned == 0:
        return 0.0, 0.0, 0, 0, 0
    identity = matches / aligned
    coverage = aligned / len(allele)
    t0, t1 = aln.aligned[1][0][0], aln.aligned[1][-1][1]
    return identity, coverage, aligned, t0, t1

def _region_stats(allele, contigs, ci, start, end):
    """Best local match of allele in contig slice [start,end).
    Returns start/end as 0-based half-open FORWARD-contig span of the match:
    for '-' strand the caller extracts seq[start:end] and revcomps it."""
    seq = contigs[ci][1]
    lo = max(0, start); hi = min(len(seq), end)
    region = seq[lo:hi]
    fwd = _align_stats(allele, region)
    rev = _align_stats(revcomp(allele), region)
    identity, coverage, aligned, t0, t1 = (fwd if (fwd[0], fwd[1]) >= (rev[0], rev[1]) else rev)
    strand = "+" if (fwd[0], fwd[1]) >= (rev[0], rev[1]) else "-"
    # t0..t1 is already the forward-contig span where the matching orientation sits
    return {"identity": identity, "coverage": coverage,
            "contig": contigs[ci][0], "start": lo + t0, "end": lo + t1,
            "strand": strand}

# -----------------------------------------------------------------------------
# The detector
# -----------------------------------------------------------------------------
def detect_alleles(genome_index, refdb, max_alleles_per_family=60):
    """Stage A+B. Returns list of hit dicts."""
    families = list(refdb.family_index.items())
    # 1. gather family k-mer queries
    fam_ids, hashes = [], []
    for fi, (fam, idxs) in enumerate(families):
        seen = set()
        stride = 2 if len(idxs) <= 60 else (5 if len(idxs) <= 150 else 10)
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
        return []
    hash_cat = np.concatenate(hashes)
    fam_of = np.concatenate([np.full(len(h), f, dtype=np.int32)
                             for f, h in zip(fam_ids, hashes)])
    hit_idx, positions, cidx = genome_index.lookup(hash_cat)

    # 2. per family, cluster matched genome positions
    fam_positions = defaultdict(list)
    for hi_pos, pos, ci in zip(hit_idx, positions, cidx):
        fam_positions[int(fam_of[hi_pos])].append((pos, int(ci)))

    hits = []
    for fi, plist in fam_positions.items():
        fam, idxs = families[fi]
        fam_len = max(len(refdb.alleles[i]["seq"]) for i in idxs)
        by_contig = defaultdict(list)
        for pos, ci in plist:
            by_contig[ci].append(pos)
        for ci, positions_c in by_contig.items():
            for c0, c1, cnt in _cluster_positions(np.array(positions_c), gap=800):
                span = c1 - c0
                if cnt < MIN_FAMILY_SEEDS or span > 1.5 * fam_len + 1500:
                    continue
                lo = max(0, c0 - 300); hi = c1 + fam_len + 300
                seq = genome_index.contigs[ci][1]
                region = seq[lo:hi]
                if len(region) > 40000:
                    continue
                # 3. align top alleles for this family by seed density
                scored = []
                for ai in idxs:
                    allele = refdb.alleles[ai]
                    km = allele_kmers(allele["seq"], stride=1)
                    m = genome_index.lookup(km)[0].size
                    scored.append((m, ai))
                scored.sort(reverse=True)
                best = None
                for _, ai in scored[:5]:
                    allele = refdb.alleles[ai]
                    st = _region_stats(allele["seq"], genome_index.contigs, ci, lo, hi)
                    st["allele"] = allele
                    if best is None or st["identity"] > best["identity"]:
                        best = st
                if best and best["identity"] >= 0.70:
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
                                                      best["coverage"] >= 0.90))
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
        elif rank(h) > rank(kept[drop_i]):
            kept[drop_i] = h
    return sorted(kept, key=lambda h: (-tier[h["call"]], -h["identity_pct"], h["gene"]))

def detect_point_mutations(genome_index, refdb):
    """Stage C. Map wild-type genes, read annotated resistance codons.
    Returns (mutation_hits, mapped_genes) so callers can show the machinery ran."""
    results = []
    mapped_genes = []
    aligner = PairwiseAligner(mode="local", match_score=2.0, mismatch_score=-1.0,
                              open_gap_score=-5.0, extend_gap_score=-0.5)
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
                for c0, c1, cnt in _cluster_positions(np.array(plist), gap=1000):
                    clusters.append((cnt, ci, c0, c1))
            clusters.sort(reverse=True)
            best_cnt = clusters[0][0] if clusters else 0
            for cnt, ci, c0, c1 in clusters:
                # weak secondary clusters only ever cross-map; never pay to align them
                if cnt < max(15, 0.3 * best_cnt):
                    continue
                span = c1 - c0
                if span > 2.5 * len(seq) + 2000:
                    continue
                lo = max(0, c0 - 500); hi = min(len(genome_index.contigs[ci][1]), c1 + len(seq) + 500)
                region = genome_index.contigs[ci][1][lo:hi]
                if len(region) > 60000:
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
                                 "contig": mapped["contig"]})
            # mutation readout needs a same-species mapping; cross-species
            # hits must never vote on resistance codons
            if mapped["identity"] < 0.95 or mapped["coverage"] < 0.90:
                continue
            # extract aligned genome stretch in reference orientation
            contig_seq = None
            for nm, s in genome_index.contigs:
                if nm == mapped["contig"]:
                    contig_seq = s
                    break
            if contig_seq is None:
                continue
            seg = contig_seq[mapped["start"]:mapped["end"]]
            if mapped["strand"] == "-":
                seg = revcomp(seg)
            # walk the wild-type against seg to build coordinate map
            try:
                aln = aligner.align(seq, seg)[0]
            except (OverflowError, IndexError):
                continue
            wt_pos_to_seg = {}
            for (qs, qe), (ts, te) in zip(*aln.aligned):
                for off in range(qe - qs):
                    wt_pos_to_seg[qs + off] = ts + off
            muts = refdb.mutation_tables[sp]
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
                        "drug_class": m["class"],
                        "phenotype": m["phenotype"],
                        "pmids": m["pmids"],
                        "notes": m["notes"],
                        "contig": mapped["contig"],
                        "call": "detected",
                    })
    return results, mapped_genes

# -----------------------------------------------------------------------------
# Interpretation
# -----------------------------------------------------------------------------
CARBAPENEM_OXA = {"blaOXA-48", "blaOXA-181", "blaOXA-232", "blaOXA-231",
                  "blaOXA-244", "blaOXA-245", "blaOXA-439", "blaOXA-483"}

def is_critical(gene):
    g = gene.lower()
    return (g.startswith(("blandm", "blakpc", "blavim", "blaimp", "mcr-"))
            or g in ("vana", "vanb", "meca", "mecc", "optra", "poxta", "cfr")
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
            continue
        out[key] = dict(mu)
    return sorted(out.values(), key=lambda m: (m["gene"], m["codon"]))

def interpret(hits, mutations):
    detected = [h for h in hits if h["call"] == "detected"]
    partial = [h for h in hits if h["call"] == "partial"]
    crit = [h for h in detected if is_critical(h["gene"])]
    lines = []
    by_class = defaultdict(list)
    for h in detected:
        by_class[h["drug_class"] or h["phenotype"] or "unknown"].append(h)
    for cls, hs in sorted(by_class.items()):
        drugs = sorted({d.strip() for h in hs for d in h["phenotype"].split(",") if d.strip()})
        genes = ", ".join(sorted({h["allele"].rsplit("_", 1)[0] if h["allele"].count("_") >= 2 else h["allele"] for h in hs}))
        lines.append({"drug_class": cls, "drugs": ", ".join(drugs) or "(see alleles)",
                      "genes": genes})
    return {"detected": detected, "partial": partial, "critical": crit,
            "by_class": lines, "mutations": mutations}
