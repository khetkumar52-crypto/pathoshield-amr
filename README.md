---
title: PathoShield 3.0
emoji: 🧬
colorFrom: blue
colorTo: indigo
sdk: gradio
app_file: app.py
pinned: false
license: mit
short_description: Screen raw bacterial genomes for antimicrobial resistance genes
tags:
  - biology
  - genomics
  - antimicrobial-resistance
  - bioinformatics
---

# PathoShield 3.0 — AMR screening from raw genome sequence

[![CI](https://github.com/khetkumar52-crypto/pathoshield-amr/actions/workflows/ci.yml/badge.svg)](https://github.com/khetkumar52-crypto/pathoshield-amr/actions/workflows/ci.yml)

**What's new in 3.0** (third, 500-item self-audit, zero repeats of 2.1 or 2.2): the
reverse-complement table now covers the full IUPAC alphabet (R, Y, S, W, K, M, B, D,
H, V and N, plus U folded to T), sequence cleaning strips alignment gaps, dots, digits
and stars and keeps valid IUPAC codes instead of turning them into N, the database
archive is extracted to a validated temp directory before anything replaces a live
database, uploads get an empty-file message, every IUPAC ambiguity code (not just N)
is counted in the ambiguity stat, point-mutation readouts record coverage, locations
and ten new machinery counters, duplicate mutations are keyed by gene+codon+change with
species references merged, the app's thresholds come from the engine's constants so the
two can never disagree, a broken-database check can no longer leave a half-extracted
refdb/ or pfdb/, example runs and demo plasmids are committed as real files, and the
flaw ledger grew to FLAW_AUDIT_3.md (500 items).

**What's new in 2.2** (second 150-item self-audit, zero repeats of 2.1): the CRITICAL
badge is now actually rendered in the tables, evidence (PMIDs) and database notes are
new columns, gzip inputs are detected by magic bytes not extension, CSV exports are
Excel-safe (BOM + formula-injection guard) and row-aligned, uploads refuse zip/tar
archives with a plain message, the point-mutation scan reports its machinery (tables
missing, rows skipped, weak clusters skipped), thread-safe database loading, a benchmark
that guards per-record errors and flags regressions against the previous run, the queue
limit documented, accessibility fixes (focus outline, column scopes), repo health files
(CONTRIBUTING, SECURITY, issue/PR templates), and export-format tests.

**What changed in 2.1**: rebuilt results page, CSV and TXT exports alongside JSON,
honest reporting of every dropped or skipped event, memory-efficient reverse
complements, a benchmark harness reading one truth file, regression tests, CI,
MIT license, and full documentation of every known limitation.
Paste or upload a FASTA (contigs or complete genome). PathoShield screens it against
curated reference databases of acquired antimicrobial resistance genes (ResFinder-style
alleles) and species-specific resistance point mutations (PointFinder-style), then
reports detected genes, partial hits, resistance point mutations, drug classes
concerned, and a plain-language verdict.

Pipeline: canonicalized k-mer seeding → seed-cluster confirmation by Smith-Waterman
alignment (>=90% identity, >=90% allele coverage) → codon-level point mutation
translation on properly oriented gene spans.

Call tiers: "detected" needs the full threshold. A "partial" hit needs >=60% allele
coverage AND (>=90% identity, i.e. a truncated real gene, OR >=90% coverage, i.e. a
full-length divergent homolog such as E. coli ampC vs blaTEM). Anything else is
low-confidence and appears only in a collapsed "low-confidence seed clusters"
section, never as a call.

Point mutations are read only from a species table whose wildtype gene maps to the
genome at >=95% nucleotide identity and >=90% coverage. Closely related species
(e.g. E. coli and K. pneumoniae gyrA/parC, ~98% DNA identity) share codon numbering,
so their tables may both vote; identical (gene, codon, change) calls are merged
into one record with the union of phenotype, drug class and PMID evidence.

Notes:
- The bundled demo plasmid (Klebsiella pneumoniae pmcr1_IncX4) screens in seconds.
  A full ~3-5 Mbp bacterial genome took about 25-45 seconds in testing; expect a
  couple of minutes at most on a free CPU tier.
- Research-use screening tool. Not a clinical diagnostic.
- Reference data: ResFinder / PointFinder (CGE, DTU), bundled in assets/*.tar.gz and
  extracted on first boot.

## ⚡ One-click examples (no account needed)
Open the Space and click any example button: it loads AND runs the screen immediately,
results in seconds (the full-genome example takes about a minute). Nothing is uploaded,
no sign-up, no token.

| Example | Size | Expected result |
|---|---|---|
| pmcr1 IncX4 plasmid (KU761327.1) | 33 kb | mcr-1 (colistin) |
| pEK499, E. coli ST131 ESBL plasmid (NC_013122) | 118 kb | blaCTX-M-15, blaTEM, blaOXA-1, aac(6')-Ib-cr, aadA5, dfrA, mph(A), catB3, sul1, tet(A) |
| pNDM-JN02 (KM210088) | 41 kb | blaNDM + aminoglycoside phosphotransferase |
| pOXA-48 (NZ_CP124814) | 64 kb | blaOXA-48 |
| SCCmec type 2 element (LC946664) | 35 kb | mecA, aadD (ant(4')-Ia), bleO |
| pACA-S-CCP522.4 vanA plasmid (NZ_CP200476) | 62 kb | vanA-type operon (VanHAX), erm(B) |
| E. coli K-12 control (NC_000913.3:1-60000) | 60 kb | no acquired resistance genes |
| Full clinical isolate E. hormaechei TV1575ECL (GCA_003363215.1) | 5.2 Mb | 18 resistance-gene families incl. blaCTX-M-15 |

## 📊 Benchmark vs documented ground truth (Dec 17, 2026)
The engine ran on 7 public NCBI records whose resistance content is documented in the
records themselves and, for pEK499, in the peer-reviewed literature
(Woodford et al., Antimicrob. Agents Chemother. 2009, doi:10.1128/aac.00688-09).
Raw results: `benchmark_results.json`; harness: `benchmark.py` (regression-checked
against `examples/truth.json` so the record identities are defined in one place).
Timings are on a 4-vCPU local sandbox; free Hugging Face Spaces may be slower. The six plasmid/segment rows are the automated harness run; the full-genome row's time is from an earlier complete run and is not re-timed on every audit.

| Sample (NCBI) | Size | Documented genes | PathoShield calls | Time |
|---|---|---|---|---|
| pNDM-JN02 (KM210088) | 41 kb | blaNDM-1, aphA | blaNDM-18, aph(3')-VI - all found | 4.7 s |
| pEK499 (NC_013122) | 118 kb | blaCTX-M-15, blaOXA-1, blaTEM-1, aac(6')-Ib-cr, mph(A), catB, tet(A), dfrA, aadA5, sul1 (10 documented) | all 10 found (blaCTX-M-15, blaOXA-1, blaTEM-104, aac(6')-Ib-cr, mph(A), catB3, tet(A), dfrA17, aadA5, sul1) | 17 s |
| pOXA-48 (NZ_CP124814) | 64 kb | blaOXA-48 | blaOXA-48 - found, no other calls | 4.2 s |
| SCCmec T2 (LC946664) | 35 kb | mecA, ant(4')-Ia | mecA found; aadD found (= ant(4')-Ia in ResFinder naming); bleO (extra, real SCCmec gene) | 16 s |
| pACA-S-CCP522.4 (NZ_CP200476) | 62 kb | vanA operon | VanHAX found (= CGE's merged vanH-vanA-vanX entry); erm(B) extra | 13 s |
| E. coli K-12 control (NC_000913.3:1-60000) | 60 kb | none | 0 calls | 1.7 s |
| E. hormaechei TV1575ECL full genome (GCA_003363215.1) | 5.2 Mb | blaCTX-M-15 + chromosomal AmpC expected | 18 families: blaCTX-M-15, blaTEM-1B, blaOXA-1, blaACT-16 (chromosomal), aac(6')-Ib-cr, aac(3)-IIa, ant(3'')-Ia, aph(3'')-Ib, aph(3')-VIa, aph(6)-Id, catA1, dfrA1, dfrA14, fosA, qnrB1, sul1, sul2, tet(A) | 60-82 s |

**Verdict: every resistance gene documented in these 7 records was detected; the negative
control produced zero calls; the extra calls are genes documented for these same plasmids
in the literature or the record.**

Honest reading notes:
- "Detected" means >=90% identity AND >=90% coverage of a bundled CGE ResFinder allele.
  This Space bundles 3,212 alleles across 17 drug classes (count from the bundled ResFinder snapshot; the Space's own db line reports the live number); rare families outside the
  bundled panel are out of scope.
- Naming follows CGE ResFinder: aadD is ant(4')-Ia; the vanA-type Tn1546 operon is the
  VanHAX entry; dfrA17/dfrA7 and catB3/catB4 are close alleles that different studies of
  pEK499 report differently.
- Partial hits (below threshold) are listed but never called resistance.
- One call per locus: multi-copy genes (for example sul2 on multiple contigs) report
  their best locus and count the merged duplicates in the run panel.
- Point mutations are read from the coding/gene alleles CGE ships; promoter regions
  around them are not analyzed.
- Circular plasmids: a gene spanning the end-to-start wrap of a linearized plasmid may
  be missed; split it at a different origin if you suspect this.
- Species coverage for point mutations: CGE PointFinder tables are bundled for 10
  organisms (E. coli, Klebsiella, Salmonella, S. aureus, E. faecium/faecalis,
  Campylobacter, N. gonorrhoeae, H. pylori, M. tuberculosis); all are selectable in the UI.
- Research-use screening tool. Not a clinical diagnostic.

## 🧪 Run it locally
```bash
git clone https://github.com/khetkumar52-crypto/pathoshield-amr
cd pathoshield-amr
pip install -r requirements.txt          # includes gradio>=4.0 for the web app
python test_engine.py                    # engine tests (run without the databases)
python test_exports.py                   # export-format tests
```
Databases: download the CGE ResFinder and PointFinder archives once and extract them as
`refdb/` and `pfdb/` next to the code (the Hugging Face Space ships them pre-bundled).
Then `python app.py` starts the same interface on localhost.

Tested on Python 3.11 and 3.12 (CI matrix).

## 📚 References
- ResFinder: Zankari E, et al. J Antimicrob Chemother 2012 (PMID 22737547; CGE, DTU Denmark)
- PointFinder: Clausen PTLC, et al. J Antimicrob Chemother 2016 (PMID 27378281)
- pEK499 gene content: Woodford N, et al. Antimicrob Agents Chemother 2009, doi:10.1128/aac.00688-09
- Flaw-audit trails: [FLAW_AUDIT.md](FLAW_AUDIT.md) (2.1, 150 items, all fixed) and
  [FLAW_AUDIT_2.md](FLAW_AUDIT_2.md) (2.2, 150 more, none repeated) and
  [FLAW_AUDIT_3.md](FLAW_AUDIT_3.md) (3.0, 500 more, none repeated)
- Credits: built on CGE ResFinder / PointFinder reference data (DTU, Denmark), Biopython,
  Pandas, NumPy, and Gradio.
