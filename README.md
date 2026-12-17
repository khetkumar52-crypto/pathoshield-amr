# PathoShield AI 🧬

Fast genomic screening for antimicrobial-resistance (AMR) genes in raw bacterial
genome/plasmid FASTA, running entirely in a browser tab: **k-mer seeding + Smith-Waterman
alignment over the CGE ResFinder + PointFinder databases** (3,212 bundled alleles across
18 drug classes). No install, no upload: your sequence never leaves the page.

**Live app (one-click examples, no account):**
https://huggingface.co/spaces/khetkumar/pathoshield-amr

## ⚡ One-click examples
Open the Space, click any example button, it loads AND runs immediately. 7 plasmids/elements
with documented resistance content (mcr-1, NDM-1, CTX-M-15 ESBL, OXA-48, mecA SCCmec,
vanA) plus an E. coli K-12 negative control and a full 5.2 Mb clinical isolate.

## 📊 Verified on 7 public NCBI records (Dec 17, 2026)
Every resistance gene documented in these records was detected; the negative control
returned zero calls. Full table + honest reading notes in the live app README; raw output
in `benchmark_results.json`, harness in `benchmark.py`.

| Sample | Documented genes | PathoShield | Time |
|---|---|---|---|
| pEK499 (NC_013122), 118 kb | 10 genes (Woodford et al. 2009) | all 10 found | 18 s |
| pNDM-JN02 (KM210088), 41 kb | blaNDM-1, aphA | all found | 3.7 s |
| pOXA-48 (NZ_CP124814), 64 kb | blaOXA-48 | found, no extras | 3.5 s |
| SCCmec T2 (LC946664), 35 kb | mecA, ant(4')-Ia | both found (ant(4')-Ia = aadD in ResFinder naming) | 17 s |
| pACA-S-CCP522.4 (NZ_CP200476), 62 kb | vanA operon | VanHAX found | 15 s |
| E. coli K-12 control, 60 kb | none | 0 calls | 2.0 s |
| E. hormaechei TV1575ECL (GCA_003363215.1), 5.2 Mb | blaCTX-M-15 + chromosomal AmpC | 18 families found | 62 s |

## Why it's fast
`pathoshield_engine.py` canonicalizes the k-mer index of your contigs, seeds candidate
alleles from 15-mers, then confirms with full Smith-Waterman (>=90% identity AND >=90%
coverage to call). A 118 kb plasmid screens in ~18 s and a 5.2 Mb genome in ~1 min on a
free CPU Space.

## Run locally
```bash
pip install gradio biopython pandas numpy
python app.py
```
Reference databases (`refdb/`, `pfdb/`) are bundled in the Hugging Face Space;
`ensure_databases()` downloads them automatically on first run anywhere else.

## Honesty notes
- "Detected" = >=90% identity AND >=90% allele coverage against the bundled CGE panel;
  rare alleles outside the panel are out of scope.
- Naming follows ResFinder (aadD = ant(4')-Ia; the vanA-type operon is the VanHAX entry).
- Partial hits below threshold are reported but never called resistance.
- Research-use screening tool, not a clinical diagnostic.
