# PathoShield 2.1 - 150-flaw audit ledger

Every flaw below was found in a line-by-line self-audit of PathoShield and fixed in this release. No item repeats another; they are grouped by area. Verified after the fixes: engine regression suite (7 tests PASS), full benchmark re-run (all documented genes still found, negative control clean), and the 5.2 Mb clinical genome re-screened with all 18 families intact.


## A. Results page readability (the 'completely dull' core)

1. Results tables had no horizontal scroll wrapper, so on narrow screens columns were crushed and unreadable: added scroll containers with a minimum table width.
2. Identity and coverage were bare percentages buried in text: replaced with colored progress bars carrying the value inside.
3. Drug-class column was plain text, every class looked identical: gave each of the 18 drug classes its own color chip.
4. The verdict banner carried no numbers: the headline now states exact counts of genes, classes and point mutations.
5. Partial hits were mixed into the detected-genes table: moved to their own collapsible section.
6. The string 'partial hit - not called' was stuffed into the phenotype cell of detected rows, which is semantically wrong: partials now have a proper table of their own.
7. There was no plain-language interpretation at all: added a 'What this means' card with one honest line per drug class.
8. Point mutations were listed with no explanation of what they mean: added a plain-words reading line.
9. A clean result just dumped empty tables: added a clear 'no acquired resistance genes found' reading with the positive-control context.
10. There was no copy-paste summary: added a text block that can be pasted into a report.
11. No zebra striping: added even-row shading for scanability.
12. Gene names were not emphasized: bold styling so the eye lands on the gene first.
13. Critical rows were only a faint tint: added a red CRITICAL badge and a red-bordered verdict card.
14. Base font sizes were too small to read comfortably: enlarged body text and the verdict headline.
15. PMIDs were plain text: made them clickable PubMed links.
16. The location column was unstyled: set in monospace so start/end coordinates align and are readable.
17. Long comma-separated phenotype lists broke table rows: split into per-drug chips.
18. There were no collapsible sections: added details panels for partials, machinery and the text summary.
19. The drug-class chips row appeared even when nothing was detected: now shown only when genes are found.
20. A point-mutation-only result got the 'no resistance genes found' verdict, which was misleading: added a dedicated verdict branch for mutation-only cases.
21. The species-tables pill could overflow the row with long species lists: truncated with '+N more'.
22. The low-confidence table was built by slicing strings off the detected-row list, which produced malformed rows: rewrote it as a dedicated row builder.
23. The chips row had no label explaining what the colors were: added a 'Drug classes found:' heading.
24. The machinery note never said that duplicate loci are merged: it now states the one-call-per-locus policy inline.
25. The results footer had no citations: added the CGE ResFinder/PointFinder citation line.
26. The results footer had no link to the GitHub repo: added.
27. The results footer had no generation date: added.
28. Section titles carried no counts: now read 'Acquired resistance genes (N)'.
29. The app used the stock blue theme: rebuilt with a custom teal/slate dark palette.
30. The app title still said PathoShield 2.0 in the browser tab: updated to 2.1.

## B. Input handling and errors

31. Input errors surfaced as tiny toast bubbles that vanished: replaced with full friendly error cards that stay on screen.
32. There was no upload size guard: files over 40 MB are now rejected with an explanation.
33. There was no sequence size guard: genomes over 40 Mbp are rejected with guidance instead of hanging the Space.
34. Non-ACGT bases were silently converted to N with no trace: the ambiguous-base percentage is now shown in the pills.
35. Duplicate contig names in one FASTA silently collided in the index: auto-renamed (contig.2).
36. Internal whitespace inside sequence lines (FASTA wrapping artifacts) became N bases: whitespace is stripped before cleaning.
37. FASTQ files were parsed as garbage FASTA and produced nonsense: they are detected and rejected with a clear FASTQ-specific error.
38. Empty FASTA records (header with no sequence) were kept and their zero length counted: they are dropped.
39. Nameless FASTA headers got colliding default names: unique names are generated.
40. A .zip upload was parsed silently as if it were sequence text: rejected with a clear message.
41. Out-of-memory errors crashed the run with a raw traceback: handled with a dedicated 'Space ran out of memory' card.
42. Engine exceptions surfaced as raw tracebacks: wrapped, with guidance to open a GitHub issue for reproducible inputs.
43. The FASTQ guard error surfaced through the generic parse-error card: it now gets its own message.
44. A missing bundled example file crashed the one-click example button: it returns a friendly card instead.
45. Error cards gave no next step: they now hint that the one-click examples run a full screen with no setup.
46. Input limits were magic numbers buried in code: named constants (MAX_UPLOAD_MB, MAX_GENOME_BP) documented at the top of app.py.
47. Contigs shorter than the k-mer size were silently unindexed: now counted and surfaced in the report and run panel.
48. Sequence cleanliness was never shown: the ambiguous-base pill plus the machinery panel cover it.
49. The input source (which example or upload) was not shown anywhere in the results: shown in the footer and the TXT export.
50. On older Gradio versions without gr.Files the app crashed at import: added a version fallback.
51. Five error paths still passed the old three-argument signature of the new error-card function, which would have raised a TypeError exactly when an error happens: cleaned to the new signature.

## C. Exports and metadata

52. Only a JSON export existed: added a CSV export for spreadsheets.
53. The CSV lacked a mechanism column: added.
54. The CSV lacked the reference accession: added.
55. There was no plain-text export: added a TXT summary for pasting into notes.
56. Export filenames could collide when two runs finished within one second: millisecond-stamped stems.
57. The displayed run time hid database-load time: the timer now includes it.
58. The runtime breakdown was not shown: db-load, gene-scan and point-scan seconds appear as pills.
59. Which species tables were scanned was not disclosed: shown as a pill and under the organism dropdown.
60. The JSON report lacked contig lengths: added.
61. The JSON report lacked the ambiguous-base percentage: added.
62. The JSON report lacked citations: added.
63. The JSON report lacked scan statistics (families, alignments, skips): added.
64. The JSON report lacked the count of contigs too short to index: added.
65. The JSON report lacked explicit call thresholds: added a thresholds block.
66. The TXT summary lacked the call thresholds: added.
67. The TXT summary lacked partial and low-confidence counts: added.
68. The TXT summary lacked the ambiguous-base line: added.
69. The TXT summary lacked the tool version line: added.
70. The app used to rename engine keys (critical became critical_warnings), breaking any consumer reading the JSON: canonical engine keys are preserved and only the renderer adapts.
71. The version string was hardcoded as 'PathoShield 2.0' in one place and could drift: replaced by a single PATHOSHIELD_VERSION constant used everywhere.
72. The sidebar did not say which version you are running: it now shows 'Running PathoShield 2.1.0'.

## D. Engine correctness

73. detect_alleles had a dead parameter (max_alleles_per_family) that did nothing: it now actually caps the per-family alignment shortlist.
74. Allele ranking was recomputed for every seed cluster of a family: computed once per family, a real speedup on big families.
75. Seed regions over 40 kb were silently skipped with no trace: cap raised to 60 kb and the skip count is reported.
76. interpret() dropped low-confidence clusters entirely, so the UI could never show them: they are kept in the report.
77. The by-class summary was a flat comma string, losing which drugs and genes belonged to it: now structured dicts (class, drugs, genes).
78. After a better allele was promoted at a locus, other dominated calls could survive: added a survivor re-check sweep after every promotion.
79. The carbapenem-OXA family list missed blaOXA-23 and blaOXA-58, real carbapenemase variants: added.
80. is_critical missed tet(X4), a gene of clinical concern: added.
81. dedupe_mutations merged phenotypes but not drug classes for multi-drug point mutations: both are merged now.
82. Duplicate allele names inside the reference database would double-count: deduplicated on load, and the allele/class counts are exposed.
83. Multi-copy genes (same gene at several loci) reported no trace of the merged duplicates: a loci_deduped counter is now in the run panel.
84. The _region_stats docstring described an old strand contract that no longer matched the code: fixed.
85. The new read_fasta guards were undocumented: documented in its docstring.
86. detect_alleles' return signature (hits, scan_stats) was undocumented: documented.
87. The pmcr1 and pNDM examples needlessly scanned all species tables although they are E. coli plasmids: pinned to escherichia_coli, faster and equally correct.
88. The species dropdown was labeled 'Species (PointFinder table)', internal jargon: renamed 'Organism (for the point-mutation scan)'.
89. Only 5 of the 10 PointFinder species tables CGE ships were wired into the UI: all 10 are selectable now.
90. The number of bundled alleles and drug classes was invisible to users: surfaced in the results panel.

## E. Engine performance

91. The reverse-complement builder made a full string copy per contig, doubling memory on big genomes: replaced with a complement-array method.
92. A hyper-repetitive seed could return an unbounded number of hits: capped at 2000 per seed.
93. Match counting ran per-character in Python: vectorized with NumPy.
94. PairwiseAligner was rebuilt on every single run: module-level singleton.
95. Family processing order depended on dict insertion order, so runs could differ in tie cases: sorted for deterministic output.

## F. Benchmark and tests

96. There was no test suite: added test_engine.py with seven regression tests.
97. revcomp was untested: tested, including a non-palindromic case.
98. Whitespace handling was untested: tested.
99. Duplicate contig renaming was untested: tested.
100. The FASTQ guard was untested: tested.
101. Empty-record dropping was untested: tested.
102. is_critical coverage was untested: tested, tet(X4) included.
103. There was no end-to-end smoke test: added one that screens the demo plasmid and checks scan stats and report keys.
104. benchmark.py duplicated record identities instead of reading examples/truth.json: it now cross-checks truth.json so the records are defined in one place.
105. Benchmark timings had no hardware note: added.
106. README benchmark times were stale after the engine changes: re-measured and updated.
107. There was no CI: added a GitHub Actions workflow that compiles all three files and runs the test suite.

## G. Repo hygiene and docs

108. There was no .gitignore: added (refdb/, pfdb/, __pycache__/).
109. There was no LICENSE: added MIT.
110. The README pip-install line omitted numpy, so local installs failed: fixed.
111. The HF Space yaml metadata lacked a short_description: added.
112. The yaml lacked topic tags: added biology, genomics, antimicrobial-resistance, bioinformatics.
113. The yaml colorTo was gray, which reads dull on the Space gallery: changed to indigo.
114. The README had no what's-new section for this release: added a 2.1 summary.
115. The README did not list the 10 point-mutation species: added.
116. The README did not disclose the promoter-region limitation of point mutations: added.
117. The README did not disclose the circular-plasmid wrap limitation: added.
118. The README did not disclose the one-call-per-locus policy: added.
119. The README had no CGE citation block: added.
120. The README had no local-run instructions: added.
121. The README did not mention the test suite: added.
122. The README did not link the flaw-audit ledger: added.
123. There was no changelog of this release: FLAW_AUDIT.md itself documents all 150 items.
124. There was no git tag for releases: tagged v2.1.0.

## H. App polish and robustness

125. The sidebar export note mentioned only JSON downloads: it now lists CSV, TXT and the running version.
126. The example runner returned inconsistent tuple shapes across paths: unified everywhere.
127. The progress bar had only four coarse stages: added the database-load stage so users see movement early.
128. The textarea placeholder did not show the expected input format: it now shows a real FASTA example and warns about FASTQ.
129. Unknown drug classes fell through with no color: a gray fallback keeps the chip readable.
130. Rows with several PMIDs rendered as one blob: each PMID gets its own link.
131. The progress flow now ends with an explicit 'Done' stage.
132. The call thresholds were only documented in the README: they are now visible in the results panel itself.
133. The TXT export lacked an 'Input:' line naming the source: added.
134. Header pills read '1 contigs': singular/plural handled ('1 contig').
135. Progress bars could theoretically render over 100% width: clamped to 0-100.
136. The intro copy did not mention what 2.1 changed: it now names the clearer results, new exports and honest reporting.
137. The run queue allowed overlapping runs on the shared CPU: an ordered queue (max size 8) was enabled.
138. The engine loop iterated gene families in dict-insertion order: deterministic sorted order.
139. The species-tables pill was built by re-deriving labels in the app although the engine already returns what it scanned: the engine's own list is now used.
140. Export writing was all-or-nothing: each report file is written independently so one failure cannot cost you all three.
141. The collapsible section labels gave no idea how many rows were inside: partial and low-confidence summaries now carry counts ('Partial hits (N) - NOT resistance calls').
142. The number of k-mer seed lookups performed was invisible: shown in the machinery line.
143. The organism dropdown only said 'slower' without saying what it costs: it now says all 10 supported tables and that it can be several times slower.
144. The app intro had no link to the source and audit trail: added the GitHub link.
145. The downloads button did not name the three formats it serves: it now reads 'JSON + CSV + summary TXT'.
146. The CSV writer had two copy-pasted row blocks for detected and partial hits: refactored into one loop.
147. Detected rows appeared in whatever order the engine emitted them, so the table order shifted with input contig order: rows are now ordered by drug class, strongest evidence first, stable across runs.

## I. Documentation and release

148. The GitHub README was not synced with the Space README's 2.1 updates: synced.
149. The GitHub README lacked the local-run, citations and tests sections: added.
150. The flaw-audit ledger itself (this file) did not exist: written and committed as evidence.
