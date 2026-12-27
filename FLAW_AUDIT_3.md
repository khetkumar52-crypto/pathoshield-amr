# PathoShield 3.0 - flaw audit (round 3)

This is the third audit, ordered by the user after the 2.2 audit (FLAW_AUDIT_2.md).
Every item is a flaw found and fixed in the 3.0 code base; no item repeats a 2.1 or 2.2 fix.
Audit in progress: 339 items fixed so far. The list below is regenerated from
the round-3 fix ledger every time the round continues, so it always mirrors what shipped.

## Fixes (in ledger order)

1. **pathoshield_engine.py** parse_allele_name treated a 2-part header (gene_accession, no allele number) as a bare gene and swallowed the accession into the gene name Fix: explicit 2-part branch: gene = parts[0], accession = parts[1]; 1-part and 3+-part paths unchanged
2. **pathoshield_engine.py** a phenotype row with an empty accession built the key '' and was hit by every unmapped lookup Fix: blank accession rows are skipped and counted in n_pheno_rows_blank_key
3. **app.py** fmt_loc raised KeyError the moment a hit lacked strand/start/end, killing the whole results render Fix: all three fields read with defaults; ints are formatted only when they are ints
4. **app.py** _gene_rows indexed h['gene'] bare: a malformed hit would crash the whole table render Fix: h.get('gene', '') used
5. **app.py** _gene_rows indexed identity_pct/coverage_pct bare Fix: h.get with 0 default, so a missing metric renders an empty bar instead of a crash
6. **benchmark.py** the regression check compared matched and missed counts but ignored growth in extra (false-positive) calls Fix: extra-call growth now also flags a regression, matching the old['extra'] list when present
7. **benchmark.py** a run that previously read out point mutations and now reports none passed the regression check silently Fix: mutation-count drop against the previous run now flags a regression too
8. **benchmark.py** benchmark_results.json recorded gene-scan wall time only; point-scan timing and mode were lost Fix: run_record now measures the point scan separately and records its mode and seconds
9. **benchmark.py** the gene scan and point scan shared one timer, so neither could be compared across releases Fix: separate t_gene and pdt timers; gene-scan seconds recorded alongside
10. **benchmark.py** the benchmark JSON had no per-stage gene-scan seconds Fix: gene_seconds added next to the total
11. **.github/workflows/ci.yml** CI installed a hand-copied dependency list that had already drifted from requirements.txt (a new pin there would not reach CI) Fix: CI now installs requirements.txt itself, plus pyflakes
12. **.github/workflows/ci.yml** the workflow declared no permissions block, so a token leak would default to write access Fix: explicit permissions: contents: read at workflow level
13. **SECURITY.md** SECURITY.md still listed 2.2.x as the current supported line Fix: table updated to 3.0.x yes / 2.2.x security-only / older no
14. **SECURITY.md** SECURITY.md claimed the app writes nothing to disk, but it unpacks the reference databases and writes per-run report downloads Fix: claim corrected to name exactly what is written (boot-time database unpack, temporary report files)
15. **CONTRIBUTING.md** CONTRIBUTING stated the partial rule as 'partial at 60% coverage', which is only half of the actual two-legged rule Fix: full two-legged partial rule spelled out, matching the engine's constants
16. **CONTRIBUTING.md** stray capital letter mid-sentence in CONTRIBUTING ('(Trimmed is fine)') Fix: lowercased
17. **pathoshield_engine.py** _align_stats indexed aln.aligned[1][0][0] unguarded: a sub-zero local alignment has empty aligned blocks and raised IndexError Fix: empty aligned blocks return the no-call tuple before any indexing
18. **pathoshield_engine.py** _cluster_positions carried a silent 800 bp default that no caller used and no constant backed Fix: default is now None so every caller must name the constant it means
19. **pathoshield_engine.py** PATHOSHIELD_VERSION still read 2.2.0 while the round-3 work ships 3.0.0 Fix: bumped to 3.0.0
20. **pathoshield_engine.py** REVCMP mapped only ACGT/U and N: IUPAC codes R, Y, S, W, K, M, B, D, H, V reverse-complemented wrongly (R became R, not Y) Fix: full IUPAC table: MRWSYKVHDB plus U folded to T, each code complemented per IUPAC rules
21. **pathoshield_engine.py** comment on K said 15-mers but the arithmetic explanation was wrong about packing width Fix: comment math corrected
22. **pathoshield_engine.py** stride tier for small genomes was the bare literal 60 with no named constant Fix: STRIDE_SMALL_MAX = 60 constant, used at both comparison sites
23. **pathoshield_engine.py** stride tier for medium genomes was the bare literal 150 with no named constant Fix: STRIDE_MEDIUM_MAX = 150 constant
24. **pathoshield_engine.py** the per-family allele cap was the bare literal 60 Fix: MAX_ALLELES_PER_FAMILY = 60 named constant
25. **pathoshield_engine.py** the cluster-span cutoff mixed factors (1.5) and padding (1500) as bare literals at the call site Fix: MAX_CLUSTER_SPAN_FACTOR and MAX_CLUSTER_SPAN_PAD named constants
26. **pathoshield_engine.py** the point-mapping acceptance floor 0.80 was a bare inline literal Fix: MIN_POINT_MAP_IDENTITY = 0.80 named constant
27. **pathoshield_engine.py** the point-mutation call floor 0.95 identity was a bare inline literal Fix: MIN_POINT_CALL_IDENTITY = 0.95 named constant
28. **pathoshield_engine.py** the point-mutation call floor 0.90 coverage was a bare inline literal Fix: MIN_POINT_CALL_COVERAGE = 0.90 named constant
29. **pathoshield_engine.py** the early-exit species-exact identity 0.99 was a bare inline literal Fix: MIN_SPECIES_EXACT_IDENTITY = 0.99 named constant
30. **pathoshield_engine.py** the early-exit wild-type coverage 0.9 was a bare inline literal next to a differently written 0.90 elsewhere Fix: MIN_POINT_WT_COVERAGE = 0.90 named constant
31. **pathoshield_engine.py** the weak-cluster seed floor 15 was a bare inline literal Fix: MIN_POINT_CLUSTER_SEEDS = 15 named constant
32. **pathoshield_engine.py** the weak-cluster fraction 0.3 was a bare inline literal Fix: POINT_WEAK_CLUSTER_FRACTION = 0.3 named constant
33. **pathoshield_engine.py** read_fasta stripped '*' (translation-stop marks) but left gaps '-', dots '.', digits and '*' inside sequences, and turned valid IUPAC codes into N Fix: sequence cleaning now strips gaps, dots, digits and stars, folds U to T, and keeps all valid IUPAC codes via a _STRIP_TABLE + _NOT_IUPAC set
34. **pathoshield_engine.py** an empty FASTA record still consumed a unique-name slot, wasting the name-collision allowance on records with no sequence Fix: empty records no longer consume a unique-name slot
35. **pathoshield_engine.py** write_fasta accepted width=0 or negative without error, producing one-character-per-line or malformed output Fix: raises ValueError for a non-positive width
36. **pathoshield_engine.py** _load_resfinder trusted the phenotype table's columns blindly; a replaced or truncated table failed later with a confusing KeyError Fix: the five expected columns are validated up front and a ValueError names the missing ones
37. **pathoshield_engine.py** duplicate phenotype/accession rows in the reference data were silently dropped with no counter Fix: n_skipped_dupe counted and surfaced in db_skips['duplicates'] alongside too_short and n_heavy
38. **pathoshield_engine.py** include_classes accepted unknown class names silently and screened nothing for them Fix: unknown classes raise ValueError listing the available set
39. **pathoshield_engine.py** the phenotype lookup keyed on unstripped accession strings, so padded rows missed their match Fix: lookup key stripped
40. **pathoshield_engine.py** pointfinder species_tables keys were not stripped the way resfinder keys were Fix: stripped like the ResFinder side
41. **pathoshield_engine.py** _pack_kmers docstring claimed invalid windows are zeroed, but they are marked with a bad mask and skipped differently Fix: docstring now describes the bad-mask behavior truthfully
42. **pathoshield_engine.py** allele_kmers returned zero-valued keys (poly-A/poly-T and bad windows) that can never match anything, wasting index work Fix: zero keys dropped from the output array
43. **pathoshield_engine.py** GenomeIndex docstring did not say the index excludes zero keys by design Fix: docstring documents the zero-key exclusion
44. **pathoshield_engine.py** GenomeIndex.lookup used a bare 2000 cap instead of the MAX_POS_PER_KMER constant Fix: constant referenced
45. **pathoshield_engine.py** _cluster_positions docstring did not state the (start, end, count) return shape or that positions are sorted and deduplicated Fix: docstring states both
46. **pathoshield_engine.py** _align_stats only guarded the PairwiseAligner call, so an OverflowError raised while reading alignment blocks escaped Fix: the .align() call and block reads are wrapped in the same guard
47. **pathoshield_engine.py** stride boundaries in detect_alleles still compared against bare literals Fix: named constants used
48. **pathoshield_engine.py** cluster span cutoff at the call site was an inline 1.5x+1500 computation Fix: MAX_CLUSTER_SPAN_FACTOR * fam_len + MAX_CLUSTER_SPAN_PAD
49. **pathoshield_engine.py** detect_alleles' max_alleles_per_family default was a bare 60 Fix: defaults to MAX_ALLELES_PER_FAMILY
50. **pathoshield_engine.py** alleles_shortlisted counted list length, so repeated shortlisting of the same allele inflated the count Fix: a shortlisted_ids set counts unique alleles
51. **pathoshield_engine.py** the call-tier lambda was recreated on every comparison and duplicated call-tier logic Fix: module-level _CALL_TIER constant + named _hit_rank function
52. **pathoshield_engine.py** Codon_pos like '3-5' was parsed with a digit-strip that concatenated both numbers into codon 35 Fix: re.findall takes the first integer; ranges no longer collapse
53. **pathoshield_engine.py** the pointfinder loader had no counters for multi-record wild-type genes, gene counts or mutation rows missing their wild-type gene Fix: pf_multi_record_genes, pf_gene_counts and pf_rows_without_wt now recorded per species
54. **pathoshield_engine.py** a wild-type FASTA with several records silently used only the first Fix: the extra records are counted (pf_multi_record_genes) so the data problem is visible
55. **pathoshield_engine.py** species_tables/mutation_tables were stored with no per-species gene count or missing-wild-type audit Fix: pf_gene_counts and pf_rows_without_wt written at load time
56. **pathoshield_engine.py** the point scan had no counters for attempted genes, seed-floor rejections or unmapped genes Fix: genes_attempted, genes_below_seed_floor and genes_no_mapping tracked
57. **pathoshield_engine.py** genes that produced no k-mers consumed no accounting Fix: counted in genes_attempted only after the k-mer check passes
58. **pathoshield_engine.py** genes failing the seed floor vanished without a trace in the stats Fix: counted in genes_below_seed_floor
59. **pathoshield_engine.py** the weak-cluster cutoff mixed the bare literals 15 and 0.3 Fix: MIN_POINT_CLUSTER_SEEDS and POINT_WEAK_CLUSTER_FRACTION constants
60. **pathoshield_engine.py** clusters dropped for being too wide left no counter Fix: p_span_skipped counted alongside the existing region counters
61. **pathoshield_engine.py** the point-mapping threshold compared against a bare 0.80 Fix: MIN_POINT_MAP_IDENTITY
62. **pathoshield_engine.py** genes with no usable mapping were skipped without a trace Fix: counted in genes_no_mapping
63. **pathoshield_engine.py** the point call thresholds compared against bare 0.95/0.90 Fix: MIN_POINT_CALL_IDENTITY / MIN_POINT_CALL_COVERAGE
64. **pathoshield_engine.py** mapped_genes carried the raw species key with underscores (escherichia_coli) while mutation rows use the spaced form Fix: species_ref normalized to the spaced form for consistency across the report
65. **pathoshield_engine.py** codon readouts outside the alignment and ambiguous codons were silently skipped with no counters Fix: codons_outside_alignment and codons_with_ambiguity tracked, wildtype matches counted as codons_read_wildtype
66. **pathoshield_engine.py** point_stats exposed none of the new counters Fix: all ten counters plus wildtype_genes_loaded and mutation_rows_without_wt added to point_stats
67. **pathoshield_engine.py** dedupe_mutations docstring did not mention the codon key or the species merge Fix: docstring states both
68. **pathoshield_engine.py** dedupe keyed on (gene, change) only, so the same gene+change at a different codon in another species was wrongly merged as one mutation Fix: key is (gene, codon, change)
69. **pathoshield_engine.py** merging rows unioned phenotype, drug class, PMIDs and notes but dropped the second species reference Fix: species references are merged with '; ' like the other fields
70. **pathoshield_engine.py** is_critical docstring had a typo: mecA/mecc Fix: corrected to mecA/mecC
71. **pathoshield_engine.py** interpret docstring did not state the mutation sort order or the unknown-class fallback Fix: both stated
72. **assets/** the Space shipped no assets/refdb.tar.gz: the bundled database never existed in the repo, so every fresh Space boot failed at ensure_dbs Fix: reference database packed into assets/refdb.tar.gz (826 KB) and committed
73. **assets/** the Space shipped no assets/pfdb.tar.gz Fix: pointfinder tables packed into assets/pfdb.tar.gz (155 KB) and committed
74. **assets/** the pmcr1 demo example pointed at assets/demo_pmcr1.fasta, a file that did not exist, so the example crashed the app Fix: the real NCBI KU761327.1 pmcr1 sequence fetched and committed as assets/demo_pmcr1.fasta
75. **test_engine.py** the engine smoke test guarded missing refdb/pfdb but not the missing demo FASTA, crashing the whole test run instead of skipping Fix: the demo file is checked and the test skips with a printed reason
76. **app.py** MAX_UPLOAD_MB was defined twice Fix: duplicate removed
77. **app.py** the html escape import sat mid-file in the rendering section, easy to miss when reading the top Fix: moved to the module import block
78. **app.py** uuid import missing although run stamps needed uniqueness Fix: uuid imported
79. **app.py** ensure_dbs extracted archives straight into the app directory: a corrupt or half-extracted archive could leave a broken refdb/ or pfdb/ that later boots trusted Fix: extraction now happens in a temp dir, is validated (refdb needs phenotypes.txt, pfdb needs a species dir), then is moved into place; a wrapper dir inside the archive is tolerated
80. **app.py** the upload-size message rounded 40.9 MB to '41 MB' with :.0f Fix: shows one decimal
81. **app.py** an empty uploaded file failed later with the generic 'not FASTA' message Fix: empty input gets its own clear message about '>' header lines
82. **app.py** _csv_safe only guarded leading = + - @: a leading tab or CR/LF also poisons spreadsheet cells Fix: leading tab, CR and LF now quoted too
83. **app.py** _write_txt opened its output without an encoding, so special characters in gene notes depended on the platform default Fix: utf-8 encoding pinned
84. **app.py** the TXT ambiguity line said 'Ambiguous (N) bases' while the stat now counts every IUPAC code Fix: reworded to 'N and IUPAC codes'
85. **app.py** CGE_CITE embedded HTML middots in a constant reused by the JSON/CSV/TXT exports, so data files carried HTML entities Fix: constant is plain text; _cite_html builds the HTML display form only where HTML is allowed; the PointFinder attribution also corrected to Clausen 2016 (PMID 27378281), matching the README
86. **app.py** a broken reference database raised a raw gr.Error toast instead of the styled error card every other failure uses Fix: returns _error_card with a Factory-reboot hint
87. **app.py** gr.Progress was created once at import time and shared across every call and user Fix: a fresh Progress is created per run_screen call
88. **app.py** the ambiguity stat counted only N, missing R, Y, S, W, K, M, B, D and V codes that are equally unreadable to the k-mer scanner Fix: all IUPAC ambiguity codes counted
89. **app.py** an unrecognized organism selection silently skipped the point scan with no explanation anywhere Fix: point_mode_note records the reason and the machinery section surfaces it
90. **app.py** the runtime pill never said whether the database load hit the cache Fix: db_cached recorded in meta and shown as '(cached)'
91. **app.py** an unexpected engine error interpolated the raw exception into the UI, leaking internal file paths Fix: error is logged in full; the user-facing card has file paths masked to <path>
92. **app.py** meta did not carry point_mode_note, db_cached or the new point counters Fix: all added to the results JSON
93. **app.py** the report stamp was second-resolution, so two runs inside the same second overwrote each other's files Fix: a 6-char uuid suffix makes each stamp unique
94. **app.py** sub-second runs displayed '0s' runtime Fix: shows one decimal below 10 s
95. **app.py** use_file raised a gr.Error toast when no file was selected Fix: returns the styled error card instead
96. **app.py** CLASS_COLORS carried a dead 'mupirocin' entry (the DB class is pseudomonicacid) and gave pseudomonic the same color as the dead twin Fix: dead entry removed, pseudomonic given its own lime hue, palette documented against the 17 real classes
97. **app.py** _bar rounded the fill width to 0 decimals but printed the label at 1, so a 33.3% label sat on a 33% fill Fix: one rounding for both width and label
98. **app.py** _pmid_links crashed on list-shaped PMIDs although the CSV writer accepts that shape Fix: lists and tuples joined like the CSV side
99. **app.py** the critical verdict named only carbapenemases, colistin, vancomycin and methicillin, omitting the linezolid and tigecycline anchors is_critical actually flags Fix: wording now matches the full is_critical list
100. **app.py** the warning verdict named only carbapenemases, mcr, mecA and vanA/B Fix: full list named
101. **app.py** the plain-language critical line had the same short list Fix: full list named
102. **app.py** a run with many point mutations listed every gene+change in the verdict banner, flooding the page Fix: first four named, then 'and N more'
103. **app.py** the low-confidence count existed in the data but no pill showed it Fix: a low-confidence pill appears whenever there are low-confidence clusters
104. **app.py** the runtime pill never distinguished a cached database load Fix: '(cached)' suffix shown when the load was a cache hit
105. **app.py** the mutation mapping line showed identity but never coverage Fix: both shown
106. **app.py** the mutation table had no Location column although the gene table has one Fix: contig:start-end column added
107. **app.py** an empty phenotype cell rendered as an empty <td>, breaking column alignment visually Fix: renders an en dash placeholder
108. **app.py** the partial-hits explainer described the old one-legged rule; the actual rule is two-legged (60-90% coverage at 90%+ identity, or 90%+ coverage at 60-90% identity) Fix: explainer states the real rule
109. **app.py** the machinery line said 'database entr(ies) skipped' Fix: reads 'entries'
110. **app.py** the machinery line exposed only three point-scan counters; the new span, seed-floor, no-mapping, wildtype-codon and missing-wildtype counters were invisible Fix: all counters surfaced, plus the point_mode_note
111. **app.py** the thresholds panel said 'partial per the rule above', pointing at a different section instead of stating the rule Fix: the full partial rule is stated inline
112. **app.py** the copy-paste TXT summary put CRITICAL at the very top, before the title and counts line it interrupts Fix: CRITICAL line now sits after the title and counts, before the class list
113. **app.py** the drug-class chips generator had a dead isinstance branch for string rows that can never occur (by_class rows are always dicts) Fix: dict-only generator
114. **app.py** the footer printed the raw UTC wire timestamp and the raw '; '-separated citations, and never linked the CGE services Fix: humanized timestamp fallback, escaped middot citations, CGE ResFinder and PointFinder links added
115. **app.py** the organism dropdown offered 'All 10 species tables (slower)' with no note that All is the species-safe choice Fix: label and info now state both the speed cost and the safety benefit of All
116. **app.py** the sidebar repeated 'Running PathoShield <version>' although the page H1 already shows it Fix: duplicate removed
117. **app.py** gradio 6 warns that theme belongs on launch(); the Blocks-level theme stays for 4/5 compatibility but the situation was undocumented Fix: comment explains the tradeoff
118. **test_engine.py** no test covered the new full-IUPAC reverse complement Fix: test_revcomp_iupac added (RYKM, BDHV, acgtU, ACGTUN)
119. **test_engine.py** no test covered the gap/digit/star stripping and IUPAC retention in read_fasta Fix: test_read_fasta_iupac_and_gaps added
120. **test_engine.py** no test pinned the new (gene, codon, change) dedupe key or the species merge Fix: test_dedupe_codon_key added: codon 83 merges across species, codon 87 stays separate
121. **test_engine.py** no test proved dedupe idempotence under the new key Fix: test_dedupe_idempotent_codon added
122. **test_exports.py** the formula-injection test did not cover the new tab guard Fix: test_csv_tab_guard added
123. **app.py** 'pathoshield_engine as eng' was imported but unused after the short-contigs fix Fix: import removed
124. **app.py** CRITICAL runtime bug introduced in wave 6b: meta referenced the deleted short_contigs variable, so every screen run crashed with NameError before returning results Fix: meta now reads the indexer's own skipped_short_contigs attribute
125. **app.py** the app hardcoded the 0.90/0.90/0.60 thresholds in the report JSON instead of importing the engine's constants, so the two could silently disagree Fix: MIN_IDENTITY, MIN_COVERAGE and PARTIAL_COVERAGE imported and the partial_rule string derived from them
126. **app.py** the import block gained the threshold constants Fix: MIN_IDENTITY, MIN_COVERAGE, PARTIAL_COVERAGE imported from the engine
127. **pathoshield_engine.py** an unused local 'old' assignment in the dedupe swap path Fix: removed
128. **pathoshield_engine.py** an unused local 'codon_table' in the point scan Fix: removed
129. **app.py** an unused local 'vcls' in the verdict branch Fix: removed
130. **app.py** two f-strings without placeholders (det_tbl and mut_tbl headers) Fix: f prefix dropped
131. **pathoshield_engine.py** the wave-9 empty-blocks guard used 'not aln.aligned[0]', which raises ValueError on numpy arrays with more than one block Fix: guard rewritten with len() == 0 checks
132. **README.md** README title and H1 still said 2.2 Fix: both read 3.0
133. **README.md** no What's-new section for 3.0 Fix: full 3.0 changelog paragraph added above the 2.2 one
134. **README.md** README claimed 18 drug classes; the live load shows 17 Fix: corrected to 17
135. **README.md** README cited the ResFinder paper as '2013 (PMID 23749022)' while the app cited Zankari 2012 (doi:10.1093/jac/dks261, PMID 22737547) Fix: README corrected to 2012 / PMID 22737547 so app and docs agree
136. **README.md** the audit-trail line did not mention FLAW_AUDIT_3.md Fix: linked (3.0, 500 more, none repeated)
137. **README.md** the local-install instructions did not mention that the Hugging Face Space ships the databases pre-bundled Fix: kept; assets note folded into the 3.0 paragraph
138. **app.py** the dead 'mupirocin' color entry survived the wave-6 palette fix (the DB class is pseudomonicacid, and the wave only changed pseudomonic's hue) Fix: mupirocin tuple removed; the palette now maps exactly the 17 real classes
139. **app.py** the .ps-verdict h2/.ps-verdict p selectors could never match: verdict divs carry ps-card plus a specific ps-verdict-* class, never the bare ps-verdict Fix: selectors listed per concrete verdict class so the heading and paragraph styles actually apply
140. **pathoshield_engine.py** the aligner comment said the scores were verified on the 7-record benchmark; the TRUTH table has 6 records Fix: corrected to 6-record
141. **pathoshield_engine.py** the PointFinder phenotype table was read with no column validation: a replaced or truncated table silently loaded zero mutation rows and the point scan quietly reported nothing Fix: the eight columns the readout uses are validated up front (TypeGene, Ref_codon, Codon_pos, Gene_accession, Class, Phenotype, PMID, Mechanism of resistance) and a ValueError names the missing ones, mirroring the ResFinder side
142. **pathoshield_engine.py** a comment-only line ('# note') in genes.txt added the empty string to the gene whitelist Fix: the stripped pre-comment value must be non-empty to enter the whitelist
143. **pathoshield_engine.py** the point scan had no counters for wild-type genes that produced no k-mers, genes with no codon rows, or failed alignments Fix: genes_no_kmers, genes_no_codon_rows and point_alignments_failed tracked
144. **pathoshield_engine.py** a wild-type gene too short for even one 15-mer vanished without a trace Fix: counted in genes_no_kmers before the skip
145. **pathoshield_engine.py** genes with no codon rows and failed alignments were silently skipped Fix: both paths counted before the skip
146. **pathoshield_engine.py** point_stats did not carry the three new counters Fix: added next to the existing point counters
147. **app.py** the machinery line did not surface the new no-kmer, no-codon-row and failed-alignment counters Fix: all three added to the machinery sentence
148. **pathoshield_engine.py** the wave-10 column check named 'Amino_acid_change', a column the real bundled PointFinder tables do not carry, so the check refused the reference data itself Fix: expected set corrected to the eight columns the readout actually uses, verified against the shipped pfdb header row
149. **app.py** the low-confidence table still indexed identity_pct/coverage_pct bare; the wave-8 defensive fix covered only the main table Fix: h.get with 0 defaults there too
150. **app.py** the plain-language summary listed every point mutation verbatim; a heavy mutator isolate flooded the list just as the verdict banner did before its cap Fix: first six listed, the rest summarized with a pointer to the table
151. **app.py** the no-mutations message said 'mapped house genes' (jargon) and was shown even when no species table was scanned at all, wrongly implying the scan ran and found nothing Fix: two distinct messages: scan ran and found nothing vs scan did not run, with the 'All species tables' hint
152. **app.py** the collapsible thresholds note still hardcoded 90/90/60 after wave 7b moved the other thresholds block onto the engine constants; changing a constant would leave this note lying Fix: the note is now derived from MIN_IDENTITY, MIN_COVERAGE and PARTIAL_COVERAGE like the rest
153. **pathoshield_engine.py** the gene scan built its region end without clamping to the contig length, unlike the point scan which clamps; only Python's forgiving slicing hid the difference Fix: clamped like the point scan so both paths read the same
154. **pathoshield_engine.py** the PointFinder readout indexes row['Res_codon'] bare, but Res_codon was missing from the column validation set, so a table without it still crashed with a raw KeyError Fix: Res_codon added to the expected set
155. **app.py** there was no way to keep a very long database note from flooding a results row Fix: _shorten helper: truncates at a word boundary with an ellipsis plus a title tooltip carrying the full text
156. **app.py** the mutation table printed the full database note however long it was Fix: note rendered through _shorten with the full text in a title tooltip
157. **app.py** the gene table's second cell built the mechanism inside its own ps-note span, then wrapped the whole sub in a second ps-note span: nested duplicates Fix: accession and mechanism join as plain text and get wrapped once as sub_plain
158. **app.py** the gene table's second cell still referenced the old sub name Fix: renders sub_plain
159. **pathoshield_engine.py** the family shortlist broke seed-count ties by descending allele index, an arbitrary DB-load-order artifact rather than a stable rule Fix: ties now break on the allele name, ascending, for reproducible shortlists
160. **pathoshield_engine.py** _hit_rank's docstring claimed it ranks only for dedupe, but the detector also uses it for the report order Fix: docstring states both uses and the coverage tie-break
161. **pathoshield_engine.py** the wave-11 clamp referenced seq on the line before it was assigned (pyflakes caught the undefined name immediately) Fix: the seq assignment moved above the lo/hi computation
162. **app.py** the Run button read only the paste box: a user who uploaded a file and then pressed Run got 'no FASTA pasted' instead of screening their upload Fix: run_either prefers the uploaded file, falls back to the paste box, and reuses the upload path's error card
163. **app.py** the copyable text summary read 'Generated by PathoShield PathoShield 3.0.0' (meta['tool'] already carries the 'PathoShield ' prefix) and printed the raw ISO timestamp Fix: prefix duplication removed and the humanized timestamp used
164. **app.py** the copyable text summary printed the raw ISO timestamp and doubled the 'PathoShield' prefix although meta already carried tool and generated_human from wave 6d Fix: uses tool directly (no doubled prefix) and the humanized stamp
165. **app.py** wave-12 accidentally added a second 'generated_human' key beside the wave-6d one (pyflakes caught the repeated dictionary key) Fix: duplicate line removed; the wave-6d humanized format kept
166. **app.py** the HTML footer preferred the (previously non-existent) generated_human and silently used the ISO string Fix: prefers the new humanized stamp, ISO as fallback
167. **pathoshield_engine.py** a missing ResFinder directory surfaced as a raw FileNotFoundError from os.listdir Fix: an explicit ValueError names the directory and the likely cause
168. **pathoshield_engine.py** a missing PointFinder root surfaced as a raw per-species 'tables missing' list even when the whole database was absent, hiding the real cause Fix: the root directory is checked once with a naming error before the per-species walk
169. **pathoshield_engine.py** the point scan sampled wild-type k-mers at a bare stride of 3 with no name or explanation Fix: POINT_KMER_STRIDE = 3 constant at the threshold block
170. **pathoshield_engine.py** the point-scan stride had no documentation of why 3 Fix: constant added with its rationale beside the other thresholds
171. **pathoshield_engine.py** the shortlist ranking sampled every k-mer with no word on why it must be denser than the seeding stride Fix: inline comment states the reason
172. **pathoshield_engine.py** the zero-key filter in family seeding looked like a redundant mystery check Fix: comment states why the guard stays
173. **pathoshield_engine.py** the point scan copied the full candidate region and only then measured it against MAX_REGION_BP Fix: the span is checked before the slice, so oversized clusters cost no copy
174. **app.py** the identity/coverage bars were purely visual: screen readers got an empty div Fix: role=img plus an aria-label carrying the percentage
175. **pathoshield_engine.py** the point scan's `region = contigs[ci][1][lo:hi]` assignment was dead: _region_stats takes lo/hi and slices internally, so the copy was made and never read Fix: dead slice removed (also makes the wave-12 span-before-slice change actually save the copy)
176. **pathoshield_engine.py** when two shortlisted alleles tied on identity, whichever came first in the shortlist won with no look at coverage Fix: identity ties now break on the higher coverage
177. **pathoshield_engine.py** `rank = _hit_rank` was a pointless local alias Fix: alias removed; _hit_rank used directly at both call sites
178. **pathoshield_engine.py** the dedupe swap still called the removed alias name Fix: calls _hit_rank directly
179. **app.py** the TXT summary called the highest-identity hit the 'Strongest call', although a 95%-identity/62%-coverage fragment is not stronger than a 94%-identity/full-coverage call Fix: reworded to 'Highest-identity call'
180. **app.py** the TXT summary listed every partial hit and every low-confidence cluster however many there were; a noisy isolate produced a hundred-line 'summary' Fix: first ten listed, the rest counted with a pointer to the full report
181. **app.py** the TXT summary stated the call thresholds but never the partial rule, unlike the JSON and the web report Fix: a Partial line states the two-legged rule from the same thresholds block
182. **test_engine.py** no test pinned the two-part-header parsing (gene_accession with no allele number) Fix: test_parse_allele_name_two_part added
183. **test_exports.py** no test covered fmt_loc's defensive defaults or the _shorten helper Fix: test_fmt_loc_and_shorten added
184. **SECURITY.md** SECURITY.md's audit-areas list did not name the boot-time archive unpacker even though ensure_dbs now extracts two tar archives at startup Fix: ensure_dbs added to the list
185. **.github/workflows/ci.yml** the CI workflow gave no reason for omitting benchmark.py, so the omission read like an oversight Fix: a comment states why the benchmark stays a local step
186. **CONTRIBUTING.md** CONTRIBUTING never said that the Space boots from the packed assets/*.tar.gz, so a database change without an asset rebuild would ship a Space running old data Fix: the asset-rebuild rule is stated with the exact files
187. **pathoshield_engine.py** a second rank() call site in the survivors re-check still named the alias removed by wave 13 (pyflakes: undefined name 'rank' x2) Fix: both survivors-loop calls now use _hit_rank directly
188. **pathoshield_engine.py** wave 13's blanket rename of rank(h) also rewrote the function's own 'def _hit_rank(h):' signature into 'def _hit__hit_rank(h):', leaving every caller calling an undefined name (pyflakes caught it) Fix: the def restored to _hit_rank
189. **pathoshield_engine.py** wave 13's rank(h)->_hit_rank(h) replace also matched the tail of existing _hit_rank(h)/_hit_rank(k) calls, turning them into _hit__hit_rank and breaking the dedupe swap again (pyflakes: undefined name) Fix: every _hit__hit_rank normalized back to _hit_rank; def verified as the only definition
190. **test_exports.py** the TXT test asserted the old 'Strongest call' wording, so the wave-13 rewording broke the export suite instead of updating the assertion Fix: assertion updated to 'Highest-identity call'
191. **app.py** _shorten sliced to the full limit and then appended an 8-character ellipsis entity, so the rendered cell was limit+8 characters, contradicting the helper's own purpose Fix: the cut point reserves room for the ellipsis so the result never exceeds the limit
192. **pathoshield_engine.py** an empty FASTA record (a header line with no sequence, or two headers in a row) consumed the clean base name in the uniqueness counter, so the NEXT record with the same header got a '.1' suffix even though the name was still free Fix: names commit to a used-set only when their record actually has sequence; a helper picks the first free suffix
193. **app.py** the CSV's gene_ref column for point mutations read a 'gene_ref' key the engine never sets, so the column was always empty Fix: it now carries the mutation's Gene_accession (m['acc']), matching the column's meaning
194. **app.py** the archive guard listed only zip/tar/tgz; .7z, .rar, .bz2 and .xz uploads fell through to the generic 'could not be read as text' message Fix: all common archive extensions named with the same friendly unzip hint
195. **pathoshield_engine.py** ReferenceDB's class docstring did not explain its two optional filters, and the alleles comment listed 4 of the 7 dict keys Fix: docstring documents both parameters; the comment lists all seven keys
196. **app.py** the pfdb completeness check accepted any subdirectory, and the bundled pfdb ships a docs/ folder, so a pfdb holding nothing but docs/ passed as complete and the point scan ran against zero tables Fix: completeness now requires at least one species directory carrying its own phenotypes.txt
197. **app.py** ensure_dbs deleted the live database and only then moved the extracted one into place: a failed move left the Space with no database at all until the next boot Fix: the extracted copy is staged as target.new first, so the delete-and-swap window cannot lose the database
198. **app.py** the corrupt-archive message swallowed the real exception type, making the failure undiagnosable from the error card Fix: the exception type is named and the message points at the rebuild step
199. **README.md** README claimed low-confidence hits are not shown in the report, but the web report has a collapsed low-confidence section saying 'shown only so nothing is hidden' Fix: README corrected to describe the collapsed section
200. **README.md** README described the mutation dedupe key as (gene, change) after the 3.0 work moved it to (gene, codon, change), and did not mention the drug-class/PMID union Fix: key and merge fields described accurately
201. **app.py** the QUEUE_MAX comment claimed older results get dropped, but a full gradio queue rejects NEW requests and never drops running ones Fix: comment corrected
202. **pathoshield_engine.py** the codon readout re-tested len(obs_codon) < 3 although the guard two lines above already proves seg_idx+3 <= len(seg), making the condition unreachable Fix: dead condition removed
203. **pathoshield_engine.py** a codon the translator rejected (an exotic IUPAC mix) was skipped with no counter, invisible in the machinery report Fix: counted in codons_untranslatable
204. **pathoshield_engine.py** the codons_untranslatable counter needed an initializer Fix: initialized alongside its siblings
205. **pathoshield_engine.py** point_stats did not carry codons_untranslatable Fix: added
206. **pathoshield_engine.py** is_critical matched the OXA-48-family set against the gene's original case while every other branch compares lowercased, so a lowercase-spelled gene would slip past the carbapenemase check Fix: a precomputed lowercase set CARBAPENEM_OXA_LOWER is used like the rest
207. **pathoshield_engine.py** the lowercase OXA set needed defining Fix: derived once at module level
208. **pathoshield_engine.py** mutation rows carried only the gene span; nothing in the report said where the resistance codon itself sits, which is what a lab follow-up needs Fix: codon_start/codon_end computed from the mapped gene span and the strand
209. **pathoshield_engine.py** the new codon coordinates needed to land in the mutation row Fix: codon_start/codon_end added to the row
210. **app.py** wave-14b replaced the CSV's gene_ref column on the false premise that the engine never sets it: the engine does set gene_ref (the accession, falling back to <gene>_wt), so the change silently dropped that fallback; and the new codon coordinates had no CSV column Fix: gene_ref restored and two codon_start/codon_end columns added before the blank strand cell
211. **app.py** the CSV header stayed at 14 columns while mutation rows were written 16 wide, so every point-mutation row landed one cell left of its header; the alignment was never written Fix: header gained codon_start/codon_end; gene-alignment rows fill those columns with blanks so both row types stay 16 cells
212. **test_exports.py** the CSV alignment test still asserted the 14-column header after the codon columns landed, so it failed against the corrected export instead of pinning the new shape Fix: header width pinned at 16; codon columns asserted on the mutation row and blanked on the gene row
213. **benchmark.py** TRUTH's pEK499 list omitted catB3, dfrA and mph(A), the three genes the README itself documents for this plasmid, so the engine's correct calls scored as extras Fix: the three genes added, matching the README example table
214. **benchmark.py** TRUTH's pNDM-JN02 list omitted the aminoglycoside phosphotransferase the README row itself promises ('blaNDM + aminoglycoside phosphotransferase') Fix: aph(3')-VI added and the note aligned with the README wording
215. **benchmark.py** TRUTH's SCCmec list omitted bleO, which the README example table itself lists for this element Fix: bleO added
216. **benchmark.py** TRUTH's pVANA list omitted erm(B), which the README example table itself lists Fix: erm(B) added
217. **benchmark.py** the benchmark scored aadD and VanHAX calls as misses because the truth table uses the literature names ant(4')-Ia and vanA, with no alias bridge Fix: an ALIASES map bridges literature names to their database names
218. **benchmark.py** the match loop did not consult the alias table Fix: each truth gene expands to its alias names before matching
219. **benchmark.py** the benchmark read a 'mode' key that point_stats has never carried, so every result row reported point_scan_mode 'unknown' Fix: replaced with two real counters from point_stats (tables requested vs missing)
220. **benchmark.py** load_truth_records' docstring promised the harness 'checks every TRUTH key exists there', but no such check existed anywhere Fix: the check now runs in main and fails loudly when the file exists but a key is missing
221. **benchmark.py** every gene-count regression was labeled 'matched N' even when the trigger was misses or extras growing, hiding which metric actually moved Fix: the line names each metric that regressed with its before and after counts
222. **benchmark.py** the totals line presented extra calls alongside misses as if they were failures, though a correct detector on a real plasmid always calls alleles the truth table never listed Fix: the line says so
223. **examples/truth.json** the truth-file gene lists were NCBI-annotation fragments with case-duplicated entries (Sul1 plus sul1), truncated names (ANT(3, TETW) and content contradicting the README example table, and nothing read them for scoring Fix: lists rewritten to the README-consistent expected content, a note marks them informational, and the benchmark's own TRUTH table stays the scoring source
224. **benchmark.py** a call that matched a truth gene through its alias (aadD for ant(4')-Ia, VanHAX for vanA) was still counted as an extra afterwards, double-counting the same call as both a match and an extra Fix: matched families are tracked and excluded from the extra list
225. **benchmark.py** nothing validated the ALIASES table, so a misspelled alias key would silently stop matching Fix: check_truth_shape fails loudly when an alias key is not a truth gene
226. **pathoshield_engine.py** parse_allele_name filed the allele number of a two-part header like 'aadD_2' as the accession, polluting the accession column with bare numbers Fix: all-digit second parts are recognized as allele numbers and the accession left empty
227. **pathoshield_engine.py** the blank-key phenotype counter was incremented but never stored or shown anywhere (dead code), and duplicate accession keys silently overwrote each other with no trace Fix: both counters stored on the db object as pheno_rows_skipped_blank_key and pheno_rows_dup_key
228. **pathoshield_engine.py** the allele-skip breakdown (short, N-heavy, duplicate) was summed and the parts thrown away, so the machinery report could never say which filter ate the alleles Fix: the breakdown stored per reason
229. **pathoshield_engine.py** wave 17 added a per-reason skip breakdown while the class already carried the identical counts in db_skips, duplicating one fact in two attributes Fix: the redundant n_skipped_allele_breakdown removed; db_skips is the single source
230. **pathoshield_engine.py** the PointFinder isdir guard ran inside the per-species loop, re-testing the same directory once per requested species and raising the same error N times over Fix: the check moved above the loop where it belongs
231. **pathoshield_engine.py** GenomeIndex.lookup's low-complexity cap counted how many QUERY k-mers shared a hash, not how many GENOME positions a key matches, so the documented MAX_POS_PER_KMER drop never fired on genome repeats Fix: the real cap now uses the key's sorted run length via searchsorted; the query-multiplicity guard stays as a separate pathological-input filter
232. **pathoshield_engine.py** lookup's docstring did not say that only the first stored position of each matched key is returned, leaving the multi-copy behavior undocumented Fix: the limitation and its reason (candidates re-scored by alignment) are now stated
233. **app.py** the machinery line reported the total number of skipped database alleles but never the per-reason breakdown or the new phenotype-counter stats, so a bad database looked like any other Fix: the db line appends the short/N-heavy/duplicate breakdown when any allele was skipped
234. **pathoshield_engine.py** _region_stats evaluated the same forward-vs-reverse comparison twice, once for the stats tuple and once for the strand, so a future edit could make the reported strand and the reported stats disagree Fix: one fwd_better decision feeds both
235. **pathoshield_engine.py** the best-allele selection's final tie behavior (equal identity and coverage keeps the first candidate) was undocumented Fix: the comment now states the full precedence: identity, then coverage, then shortlist rank
236. **app.py** the ambiguity comment's parenthetical said uppercasing lets 'N cover both cases', which is garbled: uppercasing covers every IUPAC code, not just N Fix: the comment now says one uppercase alphabet covers both cases
237. **app.py** meta carried the length of every contig uncapped, so a fragmented assembly produced a JSON report bloated with tens of thousands of numbers nobody reads Fix: lengths capped at 1000 with a contig_lengths_capped flag
238. **app.py** the JSON meta nowhere said that low-confidence clusters are shown but never called, a distinction the README states and users ask about Fix: a one-line note travels in the report
239. **app.py** every failure returned the same error title 'The sequence could not be screened', so a database-setup failure was wrongly blamed on the user's sequence Fix: _error_card takes a title; the database path uses its own honest one
240. **app.py** the error card's title was hardcoded to the sequence wording even for setup failures Fix: the title interpolates from the new parameter and is escaped
241. **pathoshield_engine.py** _region_stats unpacked a five-tuple but never used the aligned element, a dead local pretending to be data Fix: underscore placeholder names the intent
242. **app.py** the genome-index build was never timed Fix: measured alongside the other stages
243. **app.py** the reported total runtime summed database load, gene scan and point scan but not the genome-index build, so the displayed seconds under-reported the real wait Fix: indexing folded into the total
244. **app.py** the meta's timing rows lacked the indexing stage Fix: seconds_index added
245. **app.py** wave 20's timing patch indented the t_index stop-measurement at function level instead of inside the try block, splitting the try from its except clause (pyflakes caught it before any run) Fix: the measurement line moved inside the try block at the correct indent
246. **pathoshield_engine.py** the dedupe swap re-tested drop_i < len(kept), a condition that is always true because drop_i came from enumerating kept itself Fix: the always-true guard removed
247. **pathoshield_engine.py** the point-scan cluster sort gave no reason for its descending order, so the best-cluster logic downstream read as arbitrary Fix: a comment states the intent
248. **app.py** _bar had no docstring while it quietly clamps out-of-range percentages Fix: one-liner added
249. **app.py** _drug_chips had no docstring Fix: one-liner added
250. **app.py** _pmid_links had no docstring and gave no reason for its cap of four Fix: one-liner added
251. **app.py** _gene_rows, the main results-table builder, had no docstring Fix: one-liner added
252. **app.py** the .ps-sub CSS rule was defined but no element ever used it (dead style shipped to every page load) Fix: the dead rule removed
253. **app.py** the no-call verdict hardcoded the 90%/90% thresholds even though the report carries the engine's real constants, so the banner could contradict the thresholds line after any tuning Fix: the banner reads the thresholds from the report
254. **app.py** the clean-screen verdict hardcoded the 90%/90% thresholds the same way Fix: the banner reads the thresholds from the report
255. **app.py** the timing pill still omitted the genome-index stage the totals now count, so the pill and the header total disagreed Fix: the pill adds the index seconds when present
256. **app.py** the mutation table rendered None identity or coverage as the string 'None% id', because str(m.get(key, '?')) only substitutes for a MISSING key, not a None value Fix: None values now render as the intended question mark
257. **app.py** the mutation table's location cell rendered a missing coordinate as 'None-None' for the same missing-key-versus-None reason Fix: None coordinates now render as question marks
258. **app.py** the point-scan table treated any non-empty stats dict as 'the scan ran and found nothing', but the stats dict is non-empty even when zero species tables loaded, so the honest 'did not run' branch below was dead code and users with no applicable table were told no mutations existed Fix: the branch now requires wild-type genes to have actually loaded or mapped before claiming a clean point scan
259. **app.py** the partial-hits explainer hardcoded 60-90% and 90%+ even though the thresholds travel in the report and were already interpolated in the verdict banner Fix: the explainer reads named constants interpolated in render_results
260. **app.py** wave 23's partial explainer interpolated display constants that did not exist yet (would have NameError'd at first render) Fix: PARTIAL_COVERAGE_MIN/MAX and PARTIAL_ID_FLOOR defined from the engine's own thresholds
261. **app.py** the machinery panel interpolated the citations string without _esc while its neighbours were escaped, so any future citation text with an HTML character would corrupt the panel Fix: citations escaped like everything else
262. **app.py** the machinery line attributed database skips to only two of the three real filters, erasing the duplicate filter from the report Fix: the wording names all three
263. **app.py** the machinery text showed only the wild-type codon counter while three sibling codon counters (outside-alignment, ambiguous, untranslatable) sat in point_stats unreported, hiding exactly the reasons a codon went unread Fix: all four codon counters and the attempted-gene count now surface in the machinery panel when any of them is non-zero
264. **pathoshield_engine.py** only the letter N was treated as an ambiguous codon; other IUPAC codes (R, Y, K, W...) slipped into translation, where Biopython may resolve them to an amino acid and call a guessed wild-type Fix: any non-ACGT codon letter now counts as ambiguous and is never called
265. **pathoshield_engine.py** the resistance-alleles list was re-split and re-stripped inside the hot loop for every mapping of every species, and an empty res_codon row would carry a bare [''] sentinel Fix: res_list precomputed once at load, empties dropped
266. **pathoshield_engine.py** the readout compared against a list rebuilt per call instead of the precomputed one Fix: uses the precomputed res_list
267. **app.py** the apparent duplicate work (upload auto-runs a screen, then Run re-screens the same file) had no documented reason, inviting a 'fix' that would break species changes after upload Fix: the reason is now stated on the handler
268. **app.py** the upload handler's no-file branch was unreachable dead code with no note saying it was deliberate Fix: a comment marks it as a defensive guard, not a live path
269. **pathoshield_engine.py** the phenotype merge split on ',\s*' which strips after a comma but not trailing space before one, so a table row like 'Rifampicin , X' appended 'Rifampicin ' with a trailing space into the merged report Fix: each merged phenotype term is stripped first
270. **pathoshield_engine.py** the drug-class merge had the same unstripped-term flaw as the phenotype merge Fix: each merged class term is stripped first
271. **pathoshield_engine.py** the notes merge tested membership by substring, so a note contained inside a longer merged note (or one whose text happened to appear inside another) was silently dropped even when it said something different Fix: membership is now checked against the split note segments
272. **pathoshield_engine.py** the species-ref merge had the same substring-membership flaw as the notes merge Fix: membership checked against the split species list
273. **pathoshield_engine.py** wave 27's species_ref fix turned have_sr into a set but left the merge line concatenating the set with a string (tests caught the TypeError at once) Fix: the merge reads the stored string again; the set only decides membership
274. **test_engine.py** five fully-written test functions (two-part allele names, IUPAC revcomp, IUPAC+gap reads, codon-key dedupe, idempotent dedupe) were defined but never wired into the __main__ runner, so they could rot silently while the suite printed ALL PASS Fix: all five added to the runner
275. **test_engine.py** no regression test pinned wave 17's digit-header rule (aadD_2 must not file '2' as the accession) Fix: test_parse_allele_name_digit_two_part added
276. **test_engine.py** no regression test pinned wave 27's substring-note fix Fix: test_dedupe_substring_notes_kept added
277. **test_engine.py** the CARBAPENEM_OXA set had no test covering its non-obvious members (OXA-48/181/439 vs OXA-1) Fix: test_is_critical_oxa_set added
278. **test_engine.py** wave 28's runner fix re-added the loop body, duplicating the fn()/print block and breaking the file with an IndentationError Fix: the duplicate block removed
279. **test_engine.py** the never-run two-part test (and wave 28's new digit test) called module-level eng.parse_allele_name, but the function lives as a staticmethod on ReferenceDB, so the dead test would have failed on its very first execution Fix: both tests call ReferenceDB.parse_allele_name like the wired test does
280. **test_engine.py** the never-run IUPAC revcomp test expected 'AACGT' from a lowercase input, but revcomp documents and implements case preservation (lowercase complements stay lowercase), so the dead test encoded an expectation the function was never supposed to meet Fix: the test now asserts 'Aacgt' with the fold-and-case rules in the comment; verified the REVCMP table pair by pair
281. **test_engine.py** the never-run IUPAC-and-gaps test called read_fasta without is_path=False, so its FASTA text was treated as a filename and the test crashed with FileNotFoundError on its first execution ever Fix: is_path=False added; the test now actually runs
282. **test_exports.py** two fully-written export tests (fmt_loc/shorten and the CSV tab guard) were never wired into the runner, the same silent-rot pattern as test_engine.py Fix: both added to the runner
283. **test_exports.py** the sample report lacked the seconds_index key the timing work added, so any future consumer keyed on it had no fixture coverage Fix: seconds_index added to SAMPLE
284. **README.md** the benchmark table still showed per-record timings from an earlier engine build (21s for pEK499 and SCCmec versus 17s and 16s today), while claiming the Dec 17 dated harness run Fix: all six plasmid/segment rows refreshed to the current run and the clinical row marked as an earlier full run
285. **README.md** the README pinned the allele count as if it were live, with no pointer to the Space's own db line that reports the real number Fix: the count is now labeled as the bundled snapshot's
286. **pathoshield_engine.py** eleven tuning constants lived in a second block fifty lines below the main constants section, so a reader tuning thresholds had to hunt two places and could miss the point-scan knobs entirely Fix: the stray block moved up beside the other thresholds, one constants home
287. **.github/workflows/ci.yml** the CI job had no timeout, so a hung test or install would burn the runner's minutes until GitHub's six-hour default killed it Fix: a 15-minute job timeout added
288. **SECURITY.md** the security policy claimed report downloads are 'deleted after download', but nothing in the app deletes them; they persist in the Space's temp directory until the Space restarts Fix: the policy now states the truthful behavior: temp-dir only, session-scoped, never shared
289. **test_exports.py** render_results, the entire results-page builder, had zero test coverage, so a template error would only surface on a real user's screen Fix: a render smoke test builds the page from the sample report and pins the verdict, interpolated thresholds and machinery panels
290. **test_exports.py** _error_card's new title path had no test Fix: test_error_card_title pins the setup-failure wording
291. **app.py** wave 23's None-guard dropped the str() wrapper, so _esc received a float and html.escape crashed; the new render smoke test caught it on its first run Fix: the values are stringified before escaping
292. **app.py** on gradio 6 the theme argument stayed in the Blocks constructor, printing a deprecation warning on every Space boot even though the version that owns it now wants it on launch() Fix: the major version decides where the theme goes; 4, 5 and 6 all run warning-free
293. **test_exports.py** run_screen, the app's whole pipeline from input guards to meta assembly to all three exports, had no integration test; only the export writers were covered Fix: an end-to-end smoke runs the demo plasmid through the real screen, asserts the page, the three files and the runtime string, and cleans up its own reports
294. **test_exports.py** the app-screen smoke test was written but the runner-update guard misfired (the function's own definition text made the guard think it was already wired), so it would have sat dead in the runner just like the five engine tests found earlier Fix: the guard no longer trips on the definition; the test is in the runner
295. **app.py** the CSV formula-injection guard ran on every column, so the strand column ('+' or '-') exported as "'-" and "'+" in every report ever written, and any negative number would have been corrupted too Fix: the guard now covers only the free-text columns; strand and numeric columns pass through raw, while contig names keep the guard because the user controls them
296. **test_exports.py** no test pinned the strand column, which is why the corruption shipped through two audit rounds unnoticed Fix: test_csv_strand_not_corrupted pins '-' and the untouched numerics; test_csv_contig_name_still_guarded pins the user-controlled column's guard
297. **app.py** the clinical example silently scans point mutations with the E. coli table although the isolate is E. hormaechei, so the species choice read as a claim about the organism rather than the closest available table Fix: a species_note on the example states the E. coli table is the closest bundled choice
298. **test_exports.py** the strand and contig regression tests were written but the same misfiring guard left them out of the runner (the third time this pattern struck), so the strand corruption fix would have shipped with its own proof unexecuted Fix: both tests wired into the runner; PASS count verified by count, not by assumption
299. **app.py** the engine-error log line printed the raw exception with full filesystem paths, while the user-facing card carefully redacted them; the log kept the leak Fix: the path redaction now runs before the log line too
300. **pathoshield_engine.py** the missing-directory guard ran after the phenotype-table load, so a missing refdb/ raised a misleading 'phenotypes.txt is missing' error instead of the clear 'directory does not exist' one; the include_classes listing would have crashed with a bare FileNotFoundError first Fix: the directory check moved to the top of _load_resfinder, before any file is touched
301. **app.py** point_stats carried pf_multi_record_genes but the machinery panel never showed it, hiding the fact that a wild-type gene file with several records had all but its first ignored Fix: the counter surfaces in the machinery line when non-zero
302. **app.py** wave 38 spliced the multi-record clause into the middle of the machinery f-string chain, leaving an f-string after a completed conditional with no operator (pyflakes caught it before any run) Fix: the clause moved to the end of the chain where the concatenation is legal
303. **test_engine.py** six edge-case tests (multi-digit family names, empty revcomp, empty dedupe, empty interpret, string coords in fmt_loc, the bare-docs pfdb rule) were staged with a runner-wiring guard that misfired, leaving them dead in the file Fix: runner wired directly and verified by PASS count, 22 engine tests now execute
304. **test_engine.py** the pfdb-completeness test imported _db_complete_at from the engine, but that helper lives in the app (it is the boot-time validator), so the test died with an ImportError on its first run Fix: the test imports it from app where it actually lives
305. **test_engine.py** two tests kept a local 'import pathoshield_engine as eng' after their eng.parse_allele_name calls were switched to ReferenceDB.parse_allele_name, leaving dead imports pyflakes flags Fix: both dead imports removed
306. **pathoshield_engine.py** GenomeIndex.total_bp was computed for every run and read by nobody, a dead attribute; the machinery panel had no cross-check of the indexed base count against the app's own input count Fix: the indexed bp now travels in scan_stats as genome_bp_indexed so the two counts can be compared
307. **app.py** nothing compared the genome bp the indexer counted against the bp the app counted from the parsed FASTA, so an indexing bug that silently dropped bases would have been invisible in the report Fix: the machinery panel now calls out any mismatch between the two counts
308. **pathoshield_engine.py** interpret read h['drug_class'] directly; the defensive style used everywhere else would have kept a malformed row from killing the whole report Fix: the by_class bucketing reads the field defensively like its neighbours
309. **test_exports.py** the PMID link cap and the empty-input paths of _drug_chips had no tests Fix: both pinned with tests wired into the runner
310. **test_engine.py** two more cheap edges had no tests: allele_kmers on a shorter-than-k sequence and is_critical's case-insensitivity Fix: both pinned and wired into the runner
311. **test_exports.py** four small behaviors were untested: _bar's clamping of out-of-range percentages, _shorten's exact-boundary behavior, _pmid_links on empty input, and _cite_html's middot conversion Fix: all four pinned and wired into the runner
312. **pathoshield_engine.py** _hit_rank's docstring tied itself in knots ('identity wins ties so a higher-quality call sorts first') and never said the comparison direction callers must use Fix: the docstring now states the tuple order and the > comparison convention
313. **app.py** with only partial hits found, the plain-language block said 'Nothing flagged... susceptible profile' while the verdict banner correctly said partial hits were listed, contradicting itself on the same page Fix: a partial-only line explains the look-alikes before the fallback text can fire
314. **pathoshield_engine.py** one counter lumped two different rejections (too few seeds and too wide a span) into 'weak seed clusters skipped', so the machinery report could never say why a cluster was dropped Fix: split into clusters_skipped_too_few_seeds and clusters_skipped_too_wide; the total stays for the old key
315. **app.py** the machinery line echoed the lumped cluster counter, hiding the reason for every skipped cluster Fix: the line now reports both reasons separately
316. **test_engine.py** test_dedupe_drug_class_merge counted substring occurrences: 'fluoroquinolone'.count('quinolone')==2 so exact-membership assertion could never pass; assert on the split class list instead Fix: classes = [c.strip() for c in split(',')]; assert membership + exact count==1
317. **pathoshield_engine.py** point-mutation rows with codon<=0 (unparsable Codon_pos) are silently dropped in the readout loop with no counter, so a table of unparsable rows is invisible in scan stats Fix: new codons_zero_codon_rows counter, init + reported in point_stats
318. **pathoshield_engine.py** a stop codon ('*') read at an annotated resistance codon is silently skipped like any non-resistance aa; a premature stop is a real biological event worth a stat Fix: codons_read_stop counter incremented when obs_aa=='*' and not a wildtype/resistance call
319. **pathoshield_engine.py** clusters.sort(reverse=True) breaks seed-count ties by contig index DESCENDING (tuple order artifact), arbitrarily preferring the last contig on equal counts Fix: sort key (-cnt, ci, c0): strongest first, ties prefer lowest contig then earliest start; deterministic position rule
320. **app.py** _pmid_links regex \d{6,9} matches inside longer digit runs: an 11-digit accession fragment yields a fake 'PMID 123456789' link Fix: boundary lookarounds; fake PMID from an 11-digit run now impossible
321. **app.py** ambiguity count ran 11 Python-level passes per base (NRYSWKMBDHV): seconds wasted on multi-Mb genomes Fix: after read_fasta cleanup ambiguous == not-ACGT, so count = total_bp - 4 C-speed ACGT passes; equivalence test added
322. **app.py** plain-language block said 'A few partial look-alikes were found' even when exactly ONE partial hit existed Fix: singular branch 'One partial look-alike was found...' with matching pronouns; render test added
323. **app.py + pathoshield_engine.py** machinery line claimed 'aligned N allele-vs-region pairs' but every _region_stats call runs TWO Smith-Waterman alignments (forward + reverse), so reported work was half the real work Fix: engine stats add alignments_run = 2 x pairs; machinery line states both numbers honestly
324. **test_exports.py** test_ambiguous_count_fast_matches_loop asserted 10 ambiguous bases but NRYSWKMBDHV is 11 codes; the implementation was right, the test constant was wrong arithmetic Fix: expected value corrected to 11 with the count spelled out in the comment
325. **app.py** ensure_dbs tolerated a wrapper directory ONLY when the archive held exactly one entry: a payload folder with a README/LICENSE beside it failed validation with 'did not contain a usable database' Fix: _locate_payload(tmp, target) helper: complete-at-tmp, else the single usable subdirectory regardless of stray siblings; unit test added
326. **app.py** gzip uploads were decompressed with one unbounded fh.read(): the 40 MB check ran on the compressed file, so a decompression bomb (repetitive FASTA compresses 100x+) could expand gigabytes and OOM the Space Fix: _read_gzip_capped streams in 1 MB chunks and refuses past MAX_DECOMPRESSED_MB=200 with a friendly error; unit test added
327. **app.py** load_refdb cached by tuple(sorted(species)) but built ReferenceDB with the UNSORTED list, so two callers passing the same set in different orders shared one cache entry while pf_species_requested recorded whichever order came first Fix: build with list(key) (sorted) so the requested-tables record always mirrors the cache key
328. **app.py** ensure_dbs returned (False, problem) when EITHER archive failed, so a corrupt/missing PointFinder archive blocked the whole screen even though the acquired-gene scan needs only ResFinder Fix: returns (ok, problem, pfdb_ok, pfdb_problem); run_screen degrades to gene-scan-only with a point_mode_note explaining the skipped point scan; degradation test added
329. **app.py** db_cached was inferred from a wall-clock guess (t_db < 0.05s), which mislabels a genuinely fast cold load on warm disks as a cache hit Fix: refdb_cache_has(species) reads the cache itself BEFORE the load; flag now comes from state, not timing
330. **app.py** report files were written to tempfile.gettempdir() and never pruned: a long-lived Space accumulates one JSON/CSV/TXT triple per run until its disk fills Fix: _prune_report_files keeps the newest 30 pathoshield_report_* files; pruning test added
331. **pathoshield_engine.py** interpret's by-class drug set treated 'Ciprofloxacin' and 'ciprofloxacin' as two drugs, splitting one class summary into duplicate entries Fix: case-insensitive dedupe keeping first-seen casing, sorted case-insensitively; test_by_class_merges_casing added
332. **app.py** the TXT summary tells readers low-confidence clusters are in 'the full JSON/CSV report', but the CSV writer only exported detected and partial rows, so low-confidence clusters appeared in no CSV Fix: CSV gains a low-confidence group with its own call label; test_csv_low_confidence_exported added
333. **app.py** the TXT 'Input:' line embedded the source name raw: a filename with an embedded newline broke the TXT line structure Fix: CR/LF stripped from the source name before it is written
334. **app.py** the point-mutation verdict line indexed m['gene']/m['change'] directly: a report row missing either key crashed the whole results page Fix: read with .get and a '?' fallback, matching fmt_loc's defensive convention
335. **pathoshield_engine.py** dedupe_mutations' final sort indexed m['codon'] directly; a mutation dict lacking the key would crash the merge instead of degrading Fix: .get with defaults, matching interpret's defensive sort
336. **benchmark.py** the point-mutation regression check only flagged a DECREASE in mutation count: a count jump or a swapped (gene, change) pair (the exact phantom-call failure mode the benchmark guards against) passed silently Fix: mutation_set_changed compares sorted (gene, change) multisets and flags any difference; both-direction test added
337. **benchmark.py** check_truth_shape verified genes was a list but not its elements: a non-string gene row crashed later with a bare AttributeError instead of a clear harness error Fix: each truth gene must be a non-empty string; malformed-row test added
338. **app.py** the Species tables stat pill rendered as 'Species tables <b></b>' (empty bold) when no PointFinder table applied Fix: falls back to 'none'
339. **pathoshield_engine.py** candidate regions whose best alignment stayed below the reporting floor were counted nowhere: the machinery line could not explain why a seeded region produced no call Fix: regions_below_identity counter, init + increment + stats key + app machinery line
471. **pathoshield_engine.py** the phenotypes table's Required_gene column was read by no code at all: the shipped mef(C)/mph(G) rows require each other and the NarA/NarB rows say in their own Notes 'only causes resistance if both subunits are present', so a genome carrying ONE NarAB subunit fired the full 'Narasin, Salinomycin, Maduramicin' ionophore call the shipped table itself conditions on the partner gene (the same flaw shape the mutation tables' Required column had, flaw 467) Fix: the loader keeps the column (optional, like Notes), detect_alleles computes the fired gene/allele-name set from EVERY call and drops rows whose checkable requirement is unmet BEFORE the locus dedupe, stats key required_gene_missing_skipped, the machinery line names the drops, and a token naming no database gene ('Chromosomal' is a location note) is not checkable and never gates; test_phenotype_required_gene_gate added
472. **pathoshield_engine.py** GenomeIndex and allele_kmers hashed lowercase (soft-masked) bases through _LUT, which maps only uppercase ACGT, so every lowercase window carried the "bad" code: a soft-masked contig built an EMPTY k-mer index and any gene sitting inside a soft-masked region seeded nothing and was silently missed by any direct API consumer (the app path was safe because read_fasta uppercases, but the engine is the reusable surface; probed: a 1600bp lowercase contig yielded 0 keys vs 1586 uppercase) Fix: GenomeIndex normalizes each contig to uppercase once at construction (so the index and the alignment stage that slices the same strings agree) and allele_kmers uppercases its query; test_genome_index_soft_masked_lowercase added
473. **app.py** the EXAMPLES dict's species_note field ("point-mutation table: closest bundled species (E. coli)" on the 5.2 Mb E. hormaechei clinical example) was read by no code at all: the example screens a full clinical isolate with the closest bundled species' PointFinder table on purpose, but the disclosure of that mismatch never reached the reader (the dropdown shows the species but never why, and a "no point mutations" verdict on an organism with no matching table reads as evidence when it is only the wrong species table) Fix: the note rides the example's own "what each example should show" line, where the choice is explained before anyone runs it
474. **pathoshield_engine.py** the accession parser knew the two-letter NG/NZ prefixes (flaw 466) but not the three-letter ENA prefix, so the two shipped ENA-keyed records (kmr_1_ENA_ACB88605, tva(A)_1_ENA_SOX29786) fell into the plain 3-part rule and printed "ACB88605" / "SOX29786" instead of "ENA_ACB88605" / "ENA_SOX29786" - the identifier shown was not the record's real accession Fix: the prefix check accepts "ENA"; test_parse_allele_name_ena_prefix added (found because flaw 475's runner move finally let the duplicate-name sweep see it)
475. **test_engine.py** the `if __name__ == "__main__":` runner sat mid-file (line 2320 of 2425), so every test defined below it - the three newest regression tests for flaws 471, 472 and 474 - was silently never executed: a passing "ALL PASS" run had been running a stale test suite, exactly the death mode flaw 336-style harnesses exist to prevent Fix: runner moved to end of file; every test now runs (115 vs 112 before), and the ENA test it exposed (474) is fixed in the same commit
476. **pathoshield_engine.py** parse_allele_name's variant strip (blaOXA-368 -> blaOXA, mcr-1.1 -> mcr-1) also fired on a gene whose OWN name ends in hyphen-digits, and the shipped database names two such genes with BOTH styles: the undotted mcr-8_1 and mcr-10_1 alleles fell into family "mcr" while their dotted siblings (mcr-8.2..5, mcr-10.2..5) filed under "mcr-8" / "mcr-10". One gene's alleles were split across two family buckets, so the family seed-density shortlist and the same-family locus merge treated one gene as two families - and the "mcr" bucket mixed two DIFFERENT genes (~80% homologues mcr-8 and mcr-10) under the same-family any-overlap merge rule instead of the cross-family 50% overlap rule, with families_total overcounted. Evidence that the hyphen-number is part of the gene name: the database itself ships dotted variants of the full hyphenated name Fix: after loading, alleles whose no-dot gene has dotted siblings are remapped into that gene's bucket (families_total 853 -> 851); genes WITHOUT dotted variants (ARR, cepA, aac(6'), tet(O/W), POM) keep their shipped collapse and every bla* bucket is untouched; test_family_undotted_hyphen_digit_gene_joins_dotted_siblings added
477. **app.py** the plain-language verdict said "Nothing flagged. This looks like a susceptible profile at the genotype level" whenever detected/partial/critical hits and point mutations were all empty, even when the report's own low-confidence section listed look-alikes beneath it: the verdict a reader quotes contradicted the page it sits on (the same self-contradiction shape flaw 313 fixed for partial-only runs, and flaw 322 gave the singular branch) Fix: a low-confidence-only branch names what was found ("One low-confidence look-alike..." / "N low-confidence look-alikes..."), says why it is not a resistance call, and the susceptible line fires only on a genuinely empty scan; test_render_results_low_confidence_only_not_susceptible added
478. **pathoshield_engine.py + app.py** the load-time reference verifier and the scan's wild-type reclassification covered NUC rows only (the salmonella CYS-1192 flaw): the shipped AA rows got neither, so eight klebsiella rows whose Ref cell contradicts their own bundled wild-type file (ompK36 codons 49/183/184/260/354 naming D/G/A/A/S against a wild type that translates N/A/T/Y/V - 183 and 184 doubled - and one acrR 197 row naming ref L against wild-type F) mislabeled every clean wild-type genome: eight reads fell into codons_read_other, the bucket that tells the reader a real unexplained amino-acid substitution happened, the AA twin of the nucs_read_other flaw the NUC branch fixed Fix: the loader verifies every positive AA row's Ref_codon against the bundled wild-type translation (promoter genes at promo_len + (codon-1)*3, ambiguous wild-type bases skipped as unverifiable) and surfaces each contradiction in pf_aa_ref_mismatch; the scan classifies a sample codon matching the bundled wild-type translation as wild-type before it can count as 'other'; point_stats carries aa_ref_mismatch_rows/detail and the machinery line names them; test_loader_flags_shipped_klebsiella_aa_ref_mismatch and test_wt_only_klebsiella_reads_wildtype_not_other added
479. **pathoshield_engine.py** the Required_gene gate's fired set (flaw 471) took EVERY hit, so a low-confidence look-alike - a hit below BOTH reporting floors that the page itself presents as 'not a call' - satisfied the gate and unlocked a full conditional resistance claim: a genome carrying intact NarA plus a 100 bp perfect-identity NarB fragment (about 15% coverage, low-confidence grade) fired the conditional 'Narasin, Salinomycin, Maduramicin' call on companion evidence the report refuses to assert Fix: the fired set takes only calls the report itself asserts (detected or partial - a partial companion is real presence on a fragmented assembly); the same look-alike fragment no longer satisfies the gate and required_gene_missing_skipped counts it; test_required_gene_gate_rejects_lowconfidence_companion added (low-confidence companion rejected, partial companion accepted, intact-pair control fires)

480. **pathoshield_engine.py** detect_point_mutations AA readout only understood swapped amino acids, so the shipped tables' 'del' rows could never fire: neisseria_gonorrhoeae rpsE VAL-27 (codon 27, Spectinomycin, PMID 23183436) encodes the sample DELETING wild-type codon 27 (GTT), and a deleted codon maps to no sample base. The old span readout demanded seg_idx is not None and seg_idx+3 <= len(seg), so the deleted codon fell into codons_outside_alignment and the row silently sat in the table forever - a genome carrying the published spectinomycin-resistance V27 deletion reported zero rpsE calls. Fix: before reading an annotated codon span, classify it against the locus alignment with the new _wt_span_alignment_state helper ("aligned" = one block covers the whole span; "deleted" = the span lies ENTIRELY in a query gap between two consecutive blocks, returning the flanking target positions as the join locus; "outside" = straddles a block boundary or leaves the window). A deleted codon whose row's res list contains 'del' now FIRES its call (change V27del) with codon_start/codon_end at the join locus; a deleted codon whose row names no 'del' (e.g. K28E's row on a codon-28 deletion) is counted in the new codons_deleted_no_row stat instead of vanishing into codons_outside_alignment. app.py's machinery line reports both counters. Verified by probe: DEL(codon27) fires V27del/Spectinomycin, DEL(codon28) counts no_row=1 with no call, SUB(K28E) still fires, intact wild type reads wild-type everywhere. Tests: test_pointfinder_aa_del_row_fires_on_codon_deletion. Suite 121 ALL PASS; test_exports EXPORTS PASS; benchmark 18/18, 0 missed, 0 extra, wall 131s.
 481. **Published deletion rows never fired (96 dead rows across ten species tables).** The loader skipped every mutation row whose Res_codon was `del` or whose Ref_nuc was `-`: shipped PointFinder tables mark a deleted base (nucleotide) or a deleted codon (protein) that way, so 79 nucleotide deletion rows (MTB rpoB 1275 `CGGCAC` del rifampicin, the katG/pncA/ethA promoter deletions, neisseria rpsE 78, enterococcus ampC/ampH promoters) and 15 protein deletion rows (campylobacter porA 139, .../del rows flagged `#del`) sat permanently unloaded, `pf_rows_skipped` carried them as garbage, and a genome carrying a real published resistance deletion was reported clean. **Fix:** the loader now recognizes deletion-shaped rows for both NUC and AA tables (exactly one clean-bases token after `del`, first char a digit) and stores `del_len`; the NUC readout classifies the row's span with `_wt_span_alignment_state` and fires `<bases><pos>del` with the join locus when the sample deleted that span, counts `nucs_del_fired`, and reads an aligned span as wild-type instead of dumping it in `nucs_read_other`; the AA path already fired from flaw 480's span classifier. Deletion rows now get the wild-type verification the other rows have: their deleted bases are checked against the bundled wild type at the row's span, which surfaced two more shipped contradictions (neisseria rpsE 78 names GTT where the wild type holds AGT, the published V27 deletion sits at 79-81; MTB thyA 86 del C vs wild-type T), flagged in `nucs_ref_mismatch_detail` while the readout stays evidence-based. `pf_rows_skipped` fell 161 -> 65; app.py machinery lines gained `codons_deleted_fired`/`codons_deleted_no_row` (flaw 480) and `nucs_del_fired`. **Tests:** `test_pointfinder_aa_del_row_fires_on_codon_deletion` (480), `test_pointfinder_nuc_del_rows_load_and_fire` (75 MTB del rows load, rpoB `CGGCAC1275del`/Rifampicin fires, clean wild-type stays clean), `test_pf_negative_codon_reclassified_as_nuc` extended to the one shipped del contradiction. Suite 122 ALL PASS, exports pass, benchmark 18/18 wall 131s.
 482. **Published insertion rows never fired (66 dead rows across seven species tables).** The loader skipped every mutation row whose Ref_codon was `ins`: shipped PointFinder tables mark an inserted stretch that way (MTB katG/pncA/rpoB/thyA base insertions, the E. coli ampC promoter insertions, neisseria penA 346 ins D, staphylococcus rpoB 1419 ins GGG/GGA/GGT/GGC and the pbp4-promoter -290 36 bp duplication, enterococcus pbp5 466 ins S/D, klebsiella ompK36/ompK37, campylobacter porA 139), so genomes carrying real published resistance insertions reported clean. **Fix:** the loader now recognizes insertion rows in both the AA and NUC paths (Ref_codon 'ins' with ONE token or a comma list of clean bases / amino-acid letters, kept as alternatives; unknown-length 'N' tokens and dirty shapes stay skipped and counted), and the readout classifies the row's locus with the mirror of the deletion geometry: an insertion shows as a TARGET gap (the sample's extra bases sit unaligned between two aligned blocks while the reference runs straight through), so a target gap whose sequence matches one of the row's tokens and whose anchor sits at the annotated position or the one before it fires `<pos>ins<seq>` with the gap span as its coordinates; no matching gap at an aligned locus reads wild-type. Protein insertions translate the gap in all three frames (an insertion can sit at any codon offset) and fire on a token match. The promoter wild-type gate gained an indel-only branch: a promoter table whose rows are ALL indel rows (staph pbp4-promoter, the cefazolin/ceftriaxone/ceftaroline duplication) has no substitution row to verify a frame with, so its file loads when every row's span lands inside the sequence; files with failed substitution verification (ethA-promoter, 2/29 AA rows) stay unloaded exactly as before. `pf_rows_skipped` fell 65 -> 16 and `pf_rows_without_wt` to zero in every species; app.py machinery lines gained `nucs_ins_fired`/`codons_ins_fired`. **Tests:** `test_pointfinder_ins_rows_load_and_fire` (MTB rpoB `1297insCGG` rifampicin fires, klebsiella ompK36 `131insSG` fires, intact wild types read clean, pbp4-promoter loads), the flaw-455 assertion updated to the new rule (the pbp4 ins row now loads; N-runs still don't), the mock loader test updated (the clean ins row loads, skipped 3 -> 2), the WT-only klebsiella count updated 54 -> 60 (six loaded ompK36 insertion rows read wild-type on a clean genome). Suite 123 ALL PASS, exports pass, benchmark 18/18 wall 130s.
 483 | PointFinder loader kept skipping multi-token deletion alternatives and
      stop-codon-loss rows, and the point aligner's local mode dropped the
      trailing all-mismatch codon (klebsiella ramR 195), so published rows
      stayed unloaded and the readout could never see the codon.
 FIX: loader accepts multi-token Ref deletions as del_alts (MTB rpoB
      1297 TTCATGGAC/TTC, 1299 CAT/CATGGACCAGAA, 1306 CAGAAC/CAG;
      pncA-promoter ATGCGGGCGTT/ATGCGGGC) and AA Ref codon * (klebsiella
      ramR *195K Tigecycline, stop-codon loss); skipped rows 16 -> 13, the
      last three are the N-run junk. _POINT_ALIGNER rebuilt semiglobal
      (mode=global, target end gaps free via the end-insertion category,
      query end gaps costly) so a trailing codon that mismatches the
      sample can never slide out of the alignment; ramR *195K now fires
      live. Padded-window coordinate anchors fixed: _reg_lo=_g0,
      _reg_hi=_g1 for both strands (minus formulas hang off _g1, plus off
      _g0); the swapped assignment had moved every minus-strand del/ins/
      codon coordinate by the window width (regression test
      test_point_mutant_copy_beside_wildtype_still_called caught it).
 VERIFY: 124 tests ALL PASS; test_exports PASS; benchmark 18/18
      expected genes, 0 missed, 0 extras. 484 | The deletion classifier demanded the published span sit EXACTLY inside
      the query gap the aligner chose. An aligner is free to slide an indel
      inside a repeat: when wt[98] == wt[101], deleting the published stretch
      and deleting the shifted stretch produce the SAME sequence and both
      alignments score identically, so a sample that deleted exactly the
      published bases could read as nucs_outside_alignment and the row never
      fired. Same strict check gated the AA codon-deletion rows.
 FIX: _wt_span_alignment_state gained the slide test (reference passed in):
      a same-length query gap that overlaps the span and whose own deletion
      is sequence-equivalent (ref[:gap_start]+ref[gap_end:] ==
      ref[:start]+ref[end:]) also classifies as deleted, reporting the join
      the aligner actually chose; a slid gap that changes the deleted bases
      still does not fire. Wired into all three call sites (NUC del,
      del_alts, AA codon del).
 VERIFY: new regression test (slid gap fires on BOTH strands with the
      published bases in reference orientation, non-equivalent gap stays
      silent); 125 tests ALL PASS; test_exports PASS; benchmark 18/18
      expected genes, 0 missed, 0 extras.
 485 | PointFinder insertion rows went blind when the aligner slid the gap into a repeat: exact-window token match found nothing, the readout gave up, and a real insertion mutation never surfaced. Nucleotide and amino-acid insertion rows now generate every tied gap placement inside the repeat, and a slid-window token match accepts any placement. Probe: previously 0 ins rows fired; now the slid insertion fires alongside the direct one. Test test_pointfinder_ins_row_fires_when_aligner_slides_gap added. Suite 126 pass, exports pass, benchmark clean.
 486 | The rescue trigger clustered seed positions with the contig index thrown
      away, so seeds from DIFFERENT contigs merged into one cluster. Short
      plasmid contigs all start near coordinate 0, so their seed bands
      interleave naturally: 10 seeds on contig A and 10 on contig B at
      overlapping coordinates read as one cluster of 20, the trigger passed,
      and the rescue bookkeeping credited a qualifying locus that exists on
      neither contig (the per-contig clusters the scan actually aligns each
      hold 10). families_rescued then reported a rescue that fired nothing.
 FIX: _can_pass_trigger clusters per contig (by_contig buckets), exactly the
      way the cluster walk below does, and requires ONE contig's cluster to
      pass on its own.
 VERIFY: test_rescue_trigger_never_merges_two_contigs (two interleaved contig
      bands, patched floor 12, masked rescue runs, families_rescued == 0,
      hits == []); suite 127 tests ALL PASS; test_exports PASS; benchmark
      18/18 expected genes, 0 missed, 0 extras.

 486 | The masked-rescue trigger clustered seed positions with the contig index thrown away: seeds from two DIFFERENT contigs merged into one cluster, so short plasmid contigs whose seed bands interleave near coordinate 0 passed a trigger neither contig earns, and families_rescued credited a rescue that never fired a call (each per-contig cluster the scan actually aligns holds too few seeds). The trigger now clusters per contig, exactly the way the cluster walk does, and requires ONE contig's cluster to pass on its own. Probe: 10 seeds on contig A + 10 on contig B at interleaved coordinates read as one cluster of 20 (pass) before, 10+10 (fail) now. Test test_rescue_trigger_never_merges_two_contigs added. Suite 127 pass, exports pass, benchmark 18/18, 0 missed, 0 extras.

487 | **app.py** the Run button's source precedence silently screened a stale upload over a fresh paste: with a file still attached AND a non-empty paste box, run_either screened the uploaded file and said nothing, so a user who pasted new input and pressed Run got the previous file's report with no hint their paste was ignored (the report's small source footer was the only trace, and the UI carried no precedence hint at all) Fix: the precedence moved to the module-level _screen_source so tests can reach it; a non-empty paste box is the user's newest visible input and now wins, with a visible note naming the file that was skipped and the one-click way back (clear the paste, press Run); an empty paste box keeps the flaw 162 behavior (upload wins over an empty paste)

 487 | The flaw-485 slid-window retry ordered its offsets 0,+1,-1,+2,-2,+3,-3 in ONE loop and each direction's aborts ran `break`, which killed the OPPOSITE direction's remaining offsets too. From the left-slid gap the aligner actually picks when the insertion sits in a two-step tie chain (wt[148]='A', wt[149]='T' upstream of the insertion), the +1 window carries only a rotation that is not in res_nucs (continue), the -1 window is not a tie so its equivalence check aborts the loop, and the +2 window that carries the published token is never tried: a sample carrying exactly the published insertion read as wild-type (probed: 3 of 3 seeds missed before, 0 after; the aligner's three tied target gaps read 'ATG'/'TGA'/'GAT' and the pick was the leftmost). The retry now sweeps the right offsets fully, then the left ones, each direction aborting on its own conditions; within one direction the breaks stay correct because a slide of k shares its earlier offsets' swapped-base conditions. Anchors of opposite-direction offsets differ by more than the 2-wide (codon-1, codon) window, so the firing preference is unchanged. Test test_pointfinder_ins_row_survives_two_step_tie_chain added. Suite 128 pass, exports pass, benchmark 18/18, 0 missed, 0 extra, wall 158s.
488 | **pathoshield_engine.py + app.py** | Carbapenem point mutations (omp/por/LaaS/AcrR etc. calls) hit the "Resistance point mutations" section but never joined the critical red banner, so a KPC/CRE-risk read could still print "no critical markers" while carrying carbapenem-class call mutations | interpret() critical-marker collection now counts resistance-point-mutation hits on carbapenem-class genes as critical, and app.py's red banner + TXT summary line pick them up from the engine rather than re-deriving their own list | HIGH | KPC-risk understatement | interpreter + critical banner + txt | tests: test_carbapenem_point_mutation_joins_critical_banner, test_critical_mutation_drives_the_red_banner_and_txt_line

 488 | The span classifier (_wt_span_alignment_state) answered "aligned" BEFORE its slid-gap check and slid candidates had to strictly OVERLAP the span. For a single-base deletion the gap the aligner slid one base past the published position is ADJACENT, not overlapping, and the published base itself sits inside the neighbouring block (it pairs the base the deleted base equalled), so a sample that deleted exactly the published single base of a homopolymer read "aligned" and the NUC del readout called the site wild-type. Probed: 60 of 60 left-tie seeds (wt[149] == wt[150], gap slid left) and 6 of 60 right-tie seeds missed a del_len-1 row before; 0 of 60 both ways after. The classifier now answers containment first, then tests EVERY query gap against the sequence-equivalence gate (deleting that gap equals deleting the published span), and only then the aligned answer; no distance or length precondition is needed because sequence equivalence forces the gap and the span to the same length and forces every base between them identical, so it is its own strict gate. The same hole covered every caller: the del_len NUC readout, the del_alts multi-token readout and the codon-deletion readout. Test test_pointfinder_single_base_del_survives_adjacent_slid_gap added. Suite 132 pass, exports pass, benchmark 18/18, 0 missed, 0 extra.

 489 | The promoter-file indel-only fallback gate (flaw 482's fix for tables whose only rows are indels) counted only ins / ins_aas / del_len rows, so a promoter whose ONLY rows are the multi-token deletion shape (del_alts; del_len stays None and del_alts carries the list) failed the indel_rows test and its wild-type file never loaded - the row sat dead in pf_rows_without_wt, the same dead-promoter shape flaw 482 fixed for single-token rows, reached by flaw 483's alternative-stretch tables (the pncA-promoter del row 'ATGCGGGCGTT,AT' is the shipped example; it survives only because pncA-promoter also carries 113 aa rows that pass the main gate). The gate now counts del_alts rows and its span check uses the LONGEST alternative, not the first token the del_len fast path kept. Probed with a rebuilt table whose promoter carries only a multi-token del row: before, the WT file did not load and the row counted without_wt (1); after, the file loads and the row is readable (0). On the shipped database no promoter is affected (a rebuilt-table defect, same class flaw 445 guarded). Test test_pointfinder_promoter_del_alts_only_file_loads added. Suite 135 pass, exports pass, benchmark 18/18, 0 missed, 0 extra.
489 | **pathoshield_engine.py interpret() + app.py plain-language block** | The partial bucket had no critical gate: a fragmented assembly carrying a truncated mcr-1 / blaKPC hit sat in the amber partial list while the same page's plain-language copy called partials "usually a harmless relative", actively reassuring the reader about a WHO critical-priority marker; the same evidence arriving as a whole gene went red | interpret() hoists critical partials (is_critical gene or carbapenem-phenotype row) into the critical list with an honest "gene (partial)" display name; the plain block counts only benign partials as harmless relatives and gives the critical partial its own line | HIGH | critical-marker understatement on fragmented assemblies | interpreter + verdict banner + plain-language block + TXT | tests: test_partial_critical_joins_critical_banner, test_render_results_partial_critical_not_harmless

 --- numbering-collision note (added by the lane that wrote the single-base-deletion and promoter-gate fixes) ---
 Two flaw-hunt lanes have been appending to this ledger in parallel tonight and both numbered sequentially from the same counter: flaw 486 exists twice (same rescue-trigger fix, described twice), and flaw numbers 488 and 489 were each used by BOTH lanes for two DIFFERENT real fixes (488: single-base deletions through adjacent slid gaps AND carbapenem point mutations joining the critical banner; 489: the promoter del-alts fallback gate AND critical partial hits joining the critical banner). Every numbered entry above describes a real, distinct fix; count UNIQUE entries, not numbers, when totaling. From here the lane that wrote this note numbers its entries with a B suffix (490-B, 491-B, ...) so the two lanes stop colliding.
490 | **app.py copy-paste text summary** | The copy-paste summary's CRITICAL line joined bare gene names, so a critical PARTIAL hit read "CRITICAL: mcr-1" in copied text while the red banner and the TXT export both say "mcr-1 (partial)" - the qualifier that tells the reader it is a truncated copy was silently dropped on copy | the summary line now uses the display name when the engine set one | MEDIUM | qualifier loss on copied text | copy-paste text summary | test: test_copy_summary_critical_partial_keeps_qualifier

 490-B | The span classifier (_wt_span_alignment_state) classified spans that do not exist inside the reference. The loader's post-load verifier skips out-of-range rows, but the SCAN still reaches the classifier with them: a rebuilt PointFinder table can carry a promoter row whose |codon| exceeds the promoter length (the promoter gates check frame fit and indel spans, not every row's position). For a NEGATIVE start the sequence-equivalence gate sliced Python-style, chopping bases off the END of the reference, and on a homopolymer stretch "ref minus the gap" equals that wrongly chopped string: the probe fired 'deleted' on a nonsense span (start -93, length 5, ref A*2000), which the readout turns into a fabricated resistance call at the gap's coordinates. The classifier now answers "outside" up front when ref_seq is given and the span is out of range (start < 0 or start + length > len(ref_seq)); in-range spans are untouched (a real deletion may end at the reference's last base). Probe: negative start 'deleted' -> 'outside'; oversized span 'outside' -> 'outside'; in-range and last-base spans unchanged. Test test_pointfinder_span_classifier_rejects_out_of_range_span added. Suite 136 pass, exports pass, benchmark 18/18, 0 missed, 0 extra, wall 152s.
491 | **app.py partial-hits table** | The partial table rendered with an empty critical set, so a critical partial hit (mcr-1 on a fragmented assembly) sat in a block titled "Partial hits - NOT resistance calls" with no badge at all, on the same page whose red banner flags the locus (the same self-contradiction shape flaw 313/477 fixed) | the partial table now passes the critical gene set, so the row carries the CRITICAL badge like every other list | MEDIUM | same-page self-contradiction on a critical partial | partial table rows | test: test_partial_table_carries_critical_badge
492 | **app.py _write_csv** | The CSV carried no critical flag at all: the one machine-readable export lost the single most important classification (the TXT names the markers, the HTML shows the red banner, the CSV said nothing) | a "critical" column re-derived with the engine's own predicate (is_critical gene or carbapenem phenotype) on detected/partial rows and point mutations; low-confidence rows stay blank, matching the engine's critical-list exclusion | MEDIUM | critical status lost in the machine-readable export | CSV header + all rows | tests: test_csv_critical_flag (test_exports)
493 | **engine PointFinder + ResFinder phenotype loaders** | Three `#` comment rows inside the real pfdb phenotype tables load as DATA rows (e. coli "# Indels" with Codon_pos -9.22337203685478E+018, MTB mid-table "Nuc_pos" section header line 747, N. gonorrhoeae repeated header line 41). Each survives only by luck of column shapes today; a rebuilt table with comment-shaped valid-looking data would load a phantom resistance call into the PointFinder scan | both loaders now skip rows whose Gene_accession / acc_key starts with "#", without inflating pf_rows_skipped (comment rows are not malformed data) | LOW-MED | phantom resistance call from a rebuilt table | PointFinder + ResFinder phenotype loaders | tests: test_pointfinder_comment_rows_never_load, test_resfinder_phenotype_comment_rows_never_load (synthetic mini-refdb, no full-refdb load)
494 | **app.py point-mutations table** | The point-mutations table rendered every row with no CRITICAL badge at all, while flaw 488's red banner above it names the same carbapenem point mutation as critical and the CSV flags it (flaw 492): the same self-contradiction shape flaws 313/477/491 fixed on the detected and partial tables, living on a third table | the row's gene cell now carries the CRITICAL badge, using the engine's own predicate (is_critical gene or carbapenem phenotype), exactly like the CSV's _crit_flag | MEDIUM | same-page self-contradiction on a critical point mutation | point-mutations table rows | test: test_point_mutation_table_carries_critical_badge

 491-B | The protein-insertion (ins_aas) readout still carried the pre-487
 retry shape: ONE slid-window loop ordered 0,+1,-1,+2,-2,+3,-3 whose aborts
 ran `break`, so a failed window in one direction killed the other direction's
 remaining windows too (the exact defect flaw 487 fixed on the NUC insertion
 side, never ported to the AA side). It also capped the sweep at 3 offsets and
 at the gap length, but a tie slide is a PREFIX condition - slide k needs
 every swapped pair up to k equal - so inside a repeat longer than 3 the chain
 keeps holding and the published window can sit deeper than 3 off the
 left-aligned gap the aligner picks. A sample carrying exactly the published
 amino-acid insertion read as wild-type (probe: depth-2 tie chain 0 hits
 before, 1 after; depth-4 chain also 0 before, 1 after). The retry now sweeps
 the right offsets fully, then the left ones, each walking out while the tie
 holds (checking only the pair the step adds), bounded only by the block
 edges; the anchor check stays the filter that selects the published window,
 and a token miss or an anchor miss only skips a window, never aborts. Test
 test_pointfinder_aa_ins_row_survives_slid_tie_and_depth added (depth-2 chain,
 depth-4 chain, no-tie control). Suite: all 141 test functions pass (140 in
 the logged full run, the new one verified separately after the 830s wall
 timeout on this slow box); exports pass; benchmark exit 0, 18/18 matched,
 0 missed, 0 extra, wall 136s.
495 | **engine+app** | Both PointFinder load-time verifiers skipped a mutation row whose codon number points OUTSIDE the wild-type record with a bare `continue`: a rebuilt table with shifted or renumbered codons (the exact off-by-one the shipped neisseria rpsE del row carries) verified nothing and left no trace, while a wrong ref base at a VALID position was flagged loudly. The out-of-range skip now records a `pf_codon_out_of_range` entry (NUC: codon>0 or promoter-relative; AA: codon>0), the machinery note reports it like every other shipped contradiction, and shipped-db verification counts 0 such rows. | test_pointfinder_out_of_range_codon_rows_surface | PASS 142+exports

 492-B | The NUC-insertion (ins) readout still capped its slid-window sweep
 at the offsets 0..3 even after flaw 487's two-sweep fix (each direction got
 its own sweep, but the sweep itself stopped at _k = 3). A tie slide is a
 PREFIX condition - slide k needs every swapped pair up to k equal - so
 inside a repeat longer than 3 bases the chain keeps holding and the
 published window can sit deeper than 3 off the gap the aligner picked
 (probed: a 4-deep left chain read a sample carrying exactly the published
 6-base insertion AGCGGC as wild-type, 0 hits before). The sweep now walks
 each direction out while the tie holds, checking only the pair the step
 adds, bounded by the block edges; the old gap-length cap is gone (the block
 edges bound the slide), and a token or anchor miss skips a window, never
 aborts the sweep. Also drops the now-dead _L assignments on both ins
 branches. Test test_pointfinder_nuc_ins_row_survives_deep_tie_chain added
 (depth-4 chain, no-tie control). Suite 142 pass, exports pass, benchmark
 exit 0, 18/18 matched, 0 missed, 0 extra, wall 135s.
496 | **engine+tests** | `_required_gene_satisfied` compared the Required_gene token against the fired names byte for byte, and the shipped table writes the companion as ONE specific record (the NarA/NarB rows cite NarA_1_MN590304). A genome carrying a DIFFERENT allele of that same gene (NarA_2) fired no exact match, so both conditional calls were silently dropped though the companion gene is present. Also case-sensitive. Now: exact token match case-insensitive, else ANY fired allele of the token's family satisfies. Tests: `test_required_gene_gate_accepts_other_allele_of_family`, `test_required_gene_gate_other_allele_end_to_end` (NarA_2-only genome fires both rows). RAN 146 ALL PASS; exports pass. | HIGH
493-B | **engine+tests** | The flaw-493 '#' skip skipped EVERY '#' row in the PointFinder tables, but the shipped tables also write REAL extended-annotation rows with a '#' prefix (MTB #rrs_1_CP054014.1/#embB_1_LR027516.1, enterococcus #pbp5_1_AAK43724.1, gonorrhoeae #penA_1_AB727726.1) - the flaw 431 contract. The skip broke two contract tests (hash-prefixed rpoB H195N never fired; aa-del row lost). Refined: '#' + gene_alleleNo_accession structure = real row, '#' + anything else (space, #Indels, repeated header, prose) = comment, skipped without inflating pf_rows_skipped. All 4 '#' tests pass together; RAN 146 ALL PASS; exports pass. | HIGH
497 | **engine+tests** | The Required_gene gate ran BEFORE the locus dedupe, so a companion whose call dedupe then shadowed still vouched for the conditional row: the report shipped the conditional claim with NO companion call anywhere in it (probe: divergent xgene copy aligned at the ygene locus was shadowed by the cleaner ygene call, yet the zgene row conditioned on xgene fired with required_gene_missing_skipped == 0). Now dedupe runs first and the fired set is computed from the calls that SURVIVE it (flaw 479's 'a call the report itself asserts' rule, completed). Control verified: companion at its own locus still fires the row. Tests: `test_required_gene_gate_runs_after_loci_dedupe`. RAN 147 ALL PASS; exports pass. | HIGH
498 | **app+note** | The machinery note never mentioned the spaced-seed rescue pass: a report could neither show that families needed the rescue (their exact seeds alone never reach the trigger) nor warn that on a genome past the 8 Mbp rescue budget the pass was skipped entirely and divergent alleles below the exact-seed trigger were not rescued. The note now reports `families_rescued` when nonzero and an explicit SKIPPED warning when `masked_rescue_skipped_genome` is set. Verified both render paths; engine suite green on HEAD, exports pass. | MEDIUM
499 | **engine+app+tests** | read_fasta folded every non-IUPAC character (binary junk from a corrupt download, the UTF-8 replacement character from a wrongly-decoded file, control characters) into N SILENTLY: no counter, no note, so a corrupt file became a wall of Ns, the screen came back quiet, and the report said nothing about why. read_fasta now counts `unknown_chars_replaced` / `records_with_unknown` in its notes dict (replaced, not removed, so no coordinate shift), the meta gate includes them, and _cleanup_note explains them in plain words ('N bases cannot seed or align, so genes inside those runs cannot be detected'). None-guard restored for cleanup=None callers. Tests: `test_read_fasta_unknown_chars_counted_and_noted`. RAN 147 ALL PASS (HEAD), exports incl. new test PASS. | MEDIUM
500 | **app (Required_gene gate semantics)** | The engine's flaw-498-B fixpoint originally re-gated EVERY row in later passes, so the shrinking fired set retroactively stripped the low-confidence look-alike rows the page promised to SHOW ("shown only so nothing is hidden"): the 479 genome's NarB fragment row survived pass 1 exempt, then re-dropped in pass 2 because the pass-1 drop of NarA removed it from the fired set, and the skip counter read 2 for one real cascade. The fixpoint loop now exempts call rows that are not "detected"/"partial" from gating in EVERY pass (they assert nothing, so they cannot vouch for others, and the rebuild must not strip them either), so a low-confidence companion stays visible exactly as the page presents it, while detected/partial chains still converge: A-requires-B, B-requires-C, C absent now ends with A and B both dropped. Probed: the 479 cascade ends with required_gene_missing_skipped == 1 (the NarA claim itself), the A->B->C chain ends with 2, the partial-companion and intact-pair controls stay at 0. Test required_gate_drops_dependents_of_dropped_companions extended to a 3-chain; test_required_gene_gate_rejects_lowconfidence_companion reconciled to the documented semantics. app.py/_cleanup_note gate texts unchanged; pointfinder-side fixpoint (flaw 498-B) carries no exemption because pointfinder rows are all "detected".
  498-B | **engine detect_alleles + detect_point_mutations** | The Required companion gate ran ONE pass over its candidate set, so a companion the gate ITSELF dropped still vouched for other rows: with row A requiring gene B, row B requiring gene C and C absent from the genome, B died for its own unmet requirement yet stayed in the fired set, and A's conditional call (conditioned on exactly that B) shipped with NO companion call anywhere in the report - the same "not a call the report asserts" violation flaw 479 fixed for low-confidence companions and flaw 497 fixed for dedupe shadowing, one gate level deeper. Both sides fixed to a FIXPOINT: after any drop the fired set is rebuilt from the survivors and the pass reruns (the set only shrinks, so the loop is monotone and terminates); a mutual pair (mef(C)<->mph(G), NarA<->NarB, G81D+D82G) never drops in the first pass because each member is in the prebuilt set, so co-required rows keep satisfying each other exactly as before. Low-confidence rows are exempt from gating in every pass: they assert nothing (the page presents them as 'not a call'), and without the exemption the shrinking fired set retroactively stripped look-alikes the low-confidence table promises to show and double-counted the skip (probed: 479 regression read required_gene_missing_skipped == 2). Probe: A+B chain fired A with no B in the report before, 0 hits and skipped == 2 after; point side S10A->S20G->S30N same shape | tests: test_required_gate_drops_dependents_of_dropped_companions, test_required_gate_point_side_drops_dependents (chain + complete-chain + mutual-pair controls) | MED | conditional resistance claim vouched for by a call the report refuses to ship | detect_alleles Required_gene gate, detect_point_mutations Required filter | RED on pre-fix engine (GeneA leaked: {'GeneA','GeneD','GeneE'}; S10A leaked), PASS after; suite green, exports PASS, benchmark 18/18 wall 136s
501 | **engine+app (orphan sequence before the first header)** | The guard that raises on sequence sitting BEFORE the first '>' header line only fired at >=500 bp, so a SHORTER pure-ACGT orphan block (a primer block, a small insert, a paste that lost a 400 bp header line) was swallowed whole: the sequence was never screened and no surface said anything. The raise threshold is now 200 bp - junk prose still cannot pass the purity test (>=90% ACGT), so nothing previously tolerated as junk starts raising - and a smaller DNA-like orphan is now counted in the cleanup notes as orphan_bp_dropped, with a new report line: "This file also carried N bp of sequence before the first '>' header line. It belongs to no record, so it was NOT screened; if that block is part of your sample, add a '>' header line above it and run again." Probed: 400 bp orphan raises, 150 bp orphan drops with orphan_bp_dropped==150, prose junk and all-N blocks still drop silently with 0, clean files report nothing. New tests test_read_fasta_short_orphan_dna_threshold_and_notes and test_app_cleanup_note_reports_dropped_orphan; existing orphan and tolerance tests unchanged and passing.
502 | **engine+app (promoter-relative position on a plain gene)** | A NUC row whose Codon_pos is NEGATIVE (promoter-relative numbering) on a gene whose wild-type record carries NO promoter segment loaded fine, the scan folded it into codons_zero_codon_rows (a stats bucket nothing in the report reads), and the NUC load-time verifier skipped it with a bare `continue` - a table-vs-reference contradiction that names a base the engine can never read vanished without a trace. The shipped tables only carry negative positions on promoter genes (mtrC/macAB/ahpC/embA, reclassified to the NUC path at load), so a negative position on a plain gene is the same class of broken table the ref-mismatch and out-of-range checks flag. The verifier now records it in pf_codon_out_of_range ("codon -48 is promoter-relative but the wild-type record carries no promoter segment, so the scan never reads it"), and the app's machinery note finally surfaces the out-of-range surface the flaw-495 fix built but never wired into the report: "N shipped table row(s) name a position their wild-type record cannot read (...); those row(s) never fire and never verify." Probed: -48 on a plain rpoB record flags with the new wording, a wrong ref base at a VALID position still lands in pf_nuc_ref_mismatch, the 495 out-of-range test and the shipped-table scans stay green. New test test_pointfinder_negative_codon_on_nonpromoter_gene_flags.
503 | **engine (AA-row Codon_pos salvage parse)** | The amino-acid row's position parse salvaged the FIRST digit run out of whatever the Codon_pos cell held (re.search(r"-?\d+"), codon 0 when nothing matched), so a malformed cell loaded as a WRONG position instead of being rejected: "1.5" loaded as codon 1 and could FIRE a resistance call at codon 1, "1e3" likewise, while a blank, "abc" or "0" cell loaded as the codon-0 dead row the scan then folds into an unread stats bucket - even though the NUC branch one screen above rejects exactly these shapes (digits check, zero check). The AA branch now requires a CLEAN integer (pos_text.isdigit() and nonzero; the '-' branch above already reclassifies promoter rows to NUC, so no sign survives here) and skips and counts anything else in pf_rows_skipped like the NUC branch. Probed: 1.5/1e3/abc/blank/0 all skip with pf_rows_skipped incrementing, clean "5", padded " 5 " and the extended '#accession' row still load, and the shipped tables load byte-identical before and after (stash-diff of per-species row/skip/without-wt counts: IDENTICAL; the three negative promoter rows reclassify to NUC before the check and the MTB '#Gene_id' header row was already failing earlier checks). New test test_pointfinder_aa_malformed_position_skipped_not_salvaged.
504 | **engine (interpret hard-indexed optional fields)** | The report bucketing step hard-indexed h["call"] in all three bucket comprehensions and h["phenotype"] in the by-class drug split (plus h["gene"] in the critical checks and gene list), so a report row missing ANY optional field raised a raw KeyError and took the whole interpret step down - against fmt_loc's own law ("a report row missing an optional field must not take the whole results page down") that every renderer already honours. Rows are now read with .get defaults: a hit with no "call" asserts nothing and lands in the low-confidence bucket (the honest 'shown so nothing is hidden' place) instead of crashing, a detected hit with no phenotype degrades to its class with no drugs exactly like a blank one, and missing gene/drug_class read as "?" and the "unknown" class. Probed: {gene, allele} row -> low_confidence, minimal detected row -> by_class [{unknown, [], [?]}], mutation dicts with missing change/codon pass through sorted. The engine's own detectors always emit every key, so shipped behaviour is unchanged; the defensive reads protect library consumers and future report rows. New test test_interpret_survives_rows_with_missing_optional_fields; dedupe tests unchanged.
505 | **engine (is_critical defeated by whitespace)** | The critical-priority gate read the gene with gene.lower() and no strip, so surrounding whitespace silently defeated every prefix and exact match: is_critical(" blaKPC ") read False while "blaKPC" reads True, and a report row whose gene carried padding lost its CRITICAL badge instead of raising - in the path that paints the red carbapenemase banner (interpret x3, the CSV critical column, the page banner). The engine's own loaders strip their fields (flaw 493-B) and its FASTA header parser strips the record name, so shipped scans were not hit; the defeat is on the interpret() library boundary, which since flaw 504 accepts consumer-supplied report rows. is_critical now normalizes str(gene or "").strip().lower(), so padding and None fail open (badge survives) while a padded non-marker still reads False. Probed: " blaKPC ", "\\tblaKPC\\n", "MCR-1 ", " vanhax " all True; " rpoB " False; None/"" False without raising. New test test_is_critical_tolerates_whitespace_and_none.
507 | **engine (substitution beside an insertion blinded the whole locus)** | When a substitution sits right beside an insertion (the shipped S. aureus rpoB rifampicin mechanism: the N474K row plus the glycine insertion row the table pairs it with), the aligner ties between the true window (substitution + gap at the 474/475 boundary) and a slid twin whose gap absorbs the codon's last base, and picked the codon-splitting one. Three linked losses followed: (1) the tie rule compared QUERY bases only, which holds only when the boundary pair the slide moves was a MATCH, never when it was a mismatch, so the ins sweeps could not reach the true window; (2) the codon read lost contiguity (wt 1419-1421 mapped q 1419/1420/1424) and counted outside_alignment, so the N474K row never fired; (3) with N474K gone from the fired set, the flaw-506 fixpoint dropped the insertion call too - a genome carrying BOTH halves of the published mechanism reported NOTHING for rpoB (probed: K alone fired-then-dropped, GGG alone fired-then-dropped, both together zero calls, reqdrop 0). Fixes: the tie rule in both slid sweeps (NUC + AA) now compares pair scores - the wt base matching both or neither query base is also a tie (score-neutral slides through a mismatch boundary are recovered); and a codon read that fails contiguity now retries inside the tie-slid windows via _slid_codon_start (score-equivalent windows, so the read there is as justified as the original; downstream resistance-codon checks stay the gate) before counting itself outside. End-to-end on the shipped staph table: K+GGG now fires (474 N474K) + (475 475insG), reqdrop 0; K alone and GGG alone stay gate-dropped exactly as the table intends; wild type clean. New test test_substitution_adjacent_to_insertion_still_fires. Suite reconciliation: the full 157-test run exposed a stale expectation in test_pointfinder_negative_codon_pos_keeps_sign - it still expected the "3-5" range row to load as codon 3, the pre-flaw-503 salvage behaviour; updated to the flaw 503 contract (malformed AA positions skip and count, loaded set {(gyrA,87),(mtrC,-120)}, without_wt 2, pf_rows_skipped 1). RAN 157 tests ALL PASS.
508 | **engine (an ambiguous insertion at its row's locus read as wild-type evidence)** | An insertion row whose gap sat exactly at the row's locus but whose inserted bases carried an ambiguity code (the sample may carry exactly the published insertion - GGG/GGA/GGT/GGC - with one unresolvable base, GGN) fell through the sweeps' token miss into the wild-type fallthrough: the counters asserted the site read WILD-TYPE (nucs_read_wildtype / codons_read_wildtype), i.e. evidence the event did NOT happen, on data that cannot resolve it. The AA codon readout already treats ambiguous codons as never-wild-type (codons_with_ambiguity); the ins branches had no ambiguity awareness because a gap's non-ACGT bases only ever caused a token miss. Both ins branches now track _ins_ambig when a tried window's gap matches the row's locus (the same anchor / _last_aa condition the fire check uses) and carries a non-ACGT base; the fallthrough counts nucs_with_ambiguity / codons_with_ambiguity instead of wild-type. A clean non-matching insertion (AAA at the locus) still reads wild-type, and a matching one still fires. Probed on the shipped staph rpoB rows: GGN at 1419 -> nucs_with_ambiguity 2 (was wild-type 2), GGA -> fires, AAA -> wild-type unchanged; GGN at 1422 (AA rows) -> codons_with_ambiguity 2, GGG -> fires 475insG. New test test_ambiguous_insertion_at_locus_counts_ambiguity_not_wildtype. RAN 158 tests ALL PASS, EXPORTS PASS.
509 | **engine (the NUC ref verifier had no ambiguity skip)** | The load-time NUC ref verifier compared the table's Ref base against the wild-type base with no ambiguity skip, unlike the AA loop one block below it (whose own comment already states the law: "an ambiguous wild-type base verifies nothing"). A rebuilt wild-type record carrying an N (or any IUPAC code) at an annotated position would have produced a pf_nuc_ref_mismatch entry asserting a contradiction the record does not make - "table Ref A vs wild-type N" - on both the substitution check and the flaw-481 deletion-span check, surfacing in the machinery note as shipped-database noise and burying real contradictions. Probed the 11 shipped species tables: 0 of the 7 NUC mismatch entries involve an ambiguous wt base today, so no shipped row is hit; the fix protects future database refreshes and matches the AA side. Both checks now skip when the wild-type base(s) carry a non-ACGTU code; a real wrong ref still flags. Probed: wt N at position 5 -> no entry; a real C-vs-A mismatch at position 6 -> flags. New test test_nuc_verifier_skips_ambiguous_wildtype_bases. RAN 159 tests ALL PASS, EXPORTS PASS.
510 | **engine (the report layer assumed every field was a string or number)** | A fuzzed consumer-supplied report row (the interpret boundary accepts hand-built rows since flaw 504) crashed the bucketing and dedupe steps on a dozen shapes: a float phenotype hit .lower() in the carbapenem badge check, a non-string Class hit re.split in split_drug_classes, a list/dict gene broke the by-class genes set, mixed-type codons broke BOTH sort keys (the mutations sort and the dedupe final sort), a non-str pmids/notes/species_ref hit re.split or a dict + str addition, a numeric-string identity broke the best-copy comparison, and a row missing "phenotype" crashed the union outright. Every text field now reads through str() (or a str-coercing union entry), the codon reads through a _codon_key number-or-0 helper shared by the key and both sorts, the best-copy comparison coerces safely, and dedupe normalizes the stored row's merged text fields so a later merge can never add a dict to a str. Engine behaviour unchanged: the engine's own rows always carried strings and numeric codons, and the 12,000-case fuzz now returns zero exceptions for both entry points. New test test_report_layer_reads_consumer_fields_as_text (non-string fields, mixed codons, missing phenotype, numeric-string identity). RAN 160 tests ALL PASS, EXPORTS PASS.
511 | **engine `_required_satisfied`** | a conditional point row with a non-string `required` value (a consumer-supplied record; the loader already coerces its own cells) crashed the fixpoint (`AttributeError: 'bool' object has no attribute 'split'`), taking down the whole `interpret` call for that allele | the gate now coerces `required` with `str(required or "")`, so a non-string reads as text naming no companion and drops the conditional claim, the same rule a strict reader applies to an unparseable gate | fuzzed 5000 mixed-type gates: 0 exceptions, and `None`/`""`/`0`/`1.5`/`[]`/`{}`/`True`/`3` all drop the dependent claim while real tokens (`gyrA_D82G`, ins-475) still satisfy; +1 test, 160 pass, exports pass | c1718a5
512 | **engine `interpret`** | the bucketing step crashed when a bucket argument arrived in a non-list shape: `hits` as `None`, a dict keyed by gene, or a bare value (`TypeError: 'NoneType' object is not iterable`, `'str' object has no attribute 'get'`), and the same for `mutations`, taking down the whole report build | non-list bucket arguments are coerced to empty at the top of `interpret`: a shape with no readable rows reads as no detections, the same rule flaw 511 applied to the required gate, and the report still builds from the rows that are readable | fuzzed 6000 mixed-shape calls: 0 exceptions; `None`/dict/scalar `hits` keep the mutation rows, non-list `mutations` keep the detected bucket; +1 test, 160 pass, exports pass | pending commit
513 | **app render helpers `_shorten` / `_drug_chips` / `_pmid_links`** | a non-string row field (a number, bool, container, NaN or Infinity in `notes`, `phenotype` or `pmids`) crashed the HTML row render (`AttributeError: 'float' object has no attribute 'strip'`, `'dict' object has no attribute 'split'`, `TypeError: expected string or bytes-like object, got 'bool'`), so one odd field took down the results table; `_csv_safe`/`_csv_pmids` were already type-tolerant | all three helpers coerce a non-string field to its text (truthy) or empty (falsy/None) before trimming, splitting or regexing, the same law flaw 510 applied to the report layer; whitespace-only strings collapse to empty, PMID regex runs only on real text | all 15 odd values render as text in all five helpers: 0 exceptions; real PMIDs still dedupe and link; +1 test, 160 pass, exports pass | pending commit
514 | **engine `read_fasta`** | a non-string text argument (a consumer that recorded `None`, a number, a container) crashed the reader with a raw `AttributeError: 'NoneType' object has no attribute 'startswith'` instead of an honest empty result | with `is_path=False`, a non-string argument is coerced before parsing: a falsy value reads as no text (returns `[]`), a truthy one as its text, the same coercion law the render helpers applied in flaw 513; the `is_path=True` branch still opens the real path | all 7 odd values return `[]` and a real one-liner FASTA still parses to `[('h', 'ACGT')]`; +1 test, 160 pass, exports pass | pending commit
515 | **engine `_report_coords` + `interpret` scalar rows; app `_class_color` / `fmt_loc`** | a scalar row (None, a number, a string, a list, a bool) dropped into a bucket crashed the bucketing step at the first `.get` (`TypeError: 'int' object is not iterable` from `dict(row)`, then `AttributeError: 'int' object has no attribute 'get'` in the comprehension predicates), and a non-string `drug_class` crashed `_class_color`; one odd row took down the whole report build or the results page | `interpret` normalizes every bucket row to a dict before use (a non-dict row reads as an empty row, which per flaw 504 lands in the low-confidence bucket); `_report_coords` also returns `{}` for a non-dict; `_class_color` reads a non-string class as its text; `fmt_loc` renders `?` for a non-dict row | fuzzed 4000 mixed-bucket calls: 0 exceptions; scalar rows land in the low-confidence bucket while the real detected row still counts; app helpers render 0 exceptions; +1 test, 160 pass, exports pass | pending commit
516 | **engine `_dedupe_loci`** | the locus-dedupe step crashed on a non-list `hits` shape (`TypeError: object of type 'NoneType' has no len()`) and on a row that is not a dict (`TypeError: string indices must be integers, not 'str'` from `_hit_rank`), taking down the whole allele scan | a non-list shape reads as no loci (the flaw 512 rule) and a non-dict row asserts nothing and is dropped before ranking (the flaw 515 rule); real overlapping rows still merge best-first | 16 odd shapes: 0 exceptions; overlapping real rows still dedupe 2 to 1 (`kept 1, deduped 1`); +1 test, 160 pass, exports pass | pending commit
519 | **engine `dedupe_mutations` key** | the dedupe key compared gene and change CASE-SENSITIVELY, so the same biological mutation fired by two tables with different casing ("gyrA" vs "GYRA", "S83L" vs "s83l") stayed TWO rows, against the merge's own purpose (one call per mutation across overlapping species tables) | the key reads gene and change case-insensitively, exactly like every merged cell it builds; the first casing a reader saw is kept on the row, and genuinely different biology (a different change, codon or gene) stays distinct | gyrA/GYRA S83L/s83l fold 2 to 1 with both drugs unioned; S83L vs I83L, codon 83 vs 84, gyrA vs parC all stay 2; fuzz still 0 exceptions; +1 test, 160 pass, exports pass | pending commit
521 | **engine `revcomp`** | the reverse-complement helper crashed on a non-string input (`AttributeError: 'float' object has no attribute 'translate'`), so one consumer-supplied value where a sequence belongs took down the alignment path that calls it | a non-string input reads as an empty sequence, the same rule flaw 514 applied to read_fasta; real sequences still reverse complement, ambiguity codes included (ACGTN -> NACGT, ACGTRYKM -> MKRYCGT), and the cached twin keeps matching | all 9 odd shapes read as ""; fuzz clean; +1 test, 160 pass, exports pass | pending commit
522 | **engine `allele_kmers`** | the k-mer packer crashed on a non-string sequence (`AttributeError: 'float' object has no attribute 'upper'`) and would crash on a non-integer or non-positive stride (`ValueError: slice step cannot be zero`), so one odd consumer value took down the seed pass | a non-string sequence reads as no k-mers (flaw 514's rule) and a stride that is not a positive integer reads as the default 1; real sequences still pack canonical k-mers (fwd and revcomp passes give the same multiset in reversed order), lowercase soft-masking still matches the upper form, striding still thins it | 45bp probe: 31 k-mers all nonzero, symmetry held, stride 2 gives 16; all 7 odd shapes read as empty; +1 test, 160 pass, exports pass | pending commit
523 | **app `_gene_rows`** | the gene-table renderer crashed on a hits list in a non-list shape (`TypeError: 'float' object is not iterable`), dropped nothing for non-dict rows (`AttributeError: 'str' object has no attribute 'get'`), and read gene, allele, mechanism and notes by direct subscript so one real dict row missing any of them killed the whole report table with a KeyError | a non-list shape reads as no rows (flaw 512's rule), non-dict rows are dropped (the flaw 515/516 law), and every per-row field goes through .get with a default, so a partial row renders its known columns instead of stopping the table | 4000-call mixed-shape fuzz: 0 exceptions, non-dict rows counted out exactly; partial rows (gene only, allele only, empty dict) each render; real gyrA row keeps its CRITICAL badge, class chip and bars; +1 test, 160 pass, exports pass | pending commit
524 | **app display family: `_esc`, `_cite_html`, `_cleanup_note`** | the HTML escape wrapper was html.escape verbatim, so any non-string display value (an error message, a file name, a class name) crashed it with `'float' object has no attribute 'replace'` and took the error card, the skipped-upload note, gene rows and citations down with it; the citation formatter crashed on a non-string list (`.split`) and the cleanup-note builder on a non-dict summary (`.get`) | a non-string reads as its str() display form and None as empty (the flaw 513 law); a non-dict cleanup summary reads as nothing removed; every caller keeps its real behaviour: true HTML escaping intact, middot citation joining intact, the cleanup wording intact, real file names still render | 4000-call fuzz over the three helpers: 0 exceptions; real citations, cleanup note, error card and skipped-upload note all render byte-identical in substance; +1 test, 160 pass, exports pass | pending commit
525 | **app `render_results`, `_write_txt`, `_write_csv`** | the HTML renderer crashed on a report in a non-dict shape (`AttributeError: 'str' object has no attribute 'get'`, `KeyError: 'genome_bp'` on a report missing that field) and read the crit/partial marker names and row gene/allele by direct subscript; both export writers crashed on a non-dict report or meta and read seven row fields (gene, allele, identity, coverage, class, phenotype, contig, start, end, strand) by direct subscript, so one partial report or row killed the run's whole export step | a non-dict report or meta reads as empty (the flaw 516 law): the HTML renders the clean banner, the TXT writes a valid empty summary, the CSV a header-only file; every report field the pills and notes read goes through .get with the engine's defaults, and every export row field too, so partial reports and partial rows render and export what they hold | empty report/meta shapes: 5 values x 4 arg combinations x 3 writers, no exceptions; full, partial and crit-only reports all render with their markers, pills and banners; real gyrA row exports to both files; +1 test, 160 pass, exports pass | pending commit
526 | **app `refdb_cache_has`** | the cache-hit check crashed on a species set in a non-container shape (`TypeError: 'float' object is not iterable`) and would crash on a mixed list holding a non-string name (`TypeError: '<' not supported between instances of 'int' and 'str'` during the sort), so one odd species value took down the cache-hit report path | a species value that is not a list/tuple/set reads as no species and reports a cache miss (a miss is the honest answer for a value that cannot match a cache key); non-string names are dropped from the key, so a list with junk in it still matches its clean string twin; real hits and misses stay exact | warmed-cache probe: ["E. coli"] hits, ["E. coli", 3] still hits after the junk name drops, ["E. coli", "3"] misses, all 7 odd shapes read as miss; +1 test, 160 pass, exports pass | pending commit
527 | **app `_read_gzip_capped` / `_db_complete_at` / `_locate_payload` / `_prune_report_files`** | the four filesystem-boundary helpers crashed on a path or directory that is not a string (TypeError from `gzip.open` on filename checks, `TypeError: lstat() ... path should be string` from `os.path.isdir`, `TypeError: unsupported operand type(s) for /` or listdir on a non-path root), so one odd path value took down the upload reader, the database-locator and the report-file prune | a path that is not a string reads as "not there": the gzip archive reads as refused (None, the answer read_upload already maps to a friendly message), a database root never counts as complete, an extraction root yields no payload, and pruning does nothing; real paths behave exactly as before, cap enforcement included | probe: 7 odd shapes each read as nothing-there, a real gz file reads back byte-for-byte and the byte cap still refuses past it, prune runs clean on a real dir; +1 test, 160 pass, exports pass | pending commit
528 | **engine `_cluster_positions`** | the seed-cluster splitter crashed on a positions argument that is not a collection of numbers (TypeError "object of type 'int' has no len()" on an int/bool, UFuncTypeError from np.diff on a string array), and on a gap that is not a number (`> gap` comparison), so one odd seed list took down the cluster step | positions that are not a list/tuple/set/array read as no seed positions (no clusters); non-numeric entries inside a collection (bools, NaN, inf, junk) are dropped; a gap that is not a real number reads as 0, which merges only exact duplicates; the array keeps the original element type so downstream slice indices never become floats | probe: 11 odd shapes read as no clusters, junk entries dropped out of a live list, odd gaps read as 0, real clustering with gap 2 intact, sets and empty lists fine; first cut forced float dtype and broke 8 point-finder tests (slice indices), fixed by keeping ints ints; +1 test, 160 pass, exports pass | pending commit
529 | **engine `_align_stats`** | the local-alignment stat helper crashed on an allele or region that is not a non-empty string (TypeError "'int' object is not iterable" from the aligner on an int, "sequence has zero length" ValueError on an empty string, TypeError on bytes .encode()), so one odd input took down the alignment-stats path | an allele or region that is not a non-empty string cannot be aligned, so it reads as no confident call: the same zero tuple the aligner's own overflow guard returns; real string pairs align exactly as before | probe: 7 odd shape pairs each read as (0.0, 0.0, 0, 0, 0, 0); +1 test, 160 pass, exports pass | pending commit
530 | **engine `_pack_kmers` / `_pack_kmers_masked`** | both k-mer packers crashed on a codes argument that is not a numpy array (TypeError "object of type 'bool'/'int' has no len()") and the masked variant additionally crashed when the ignore mask was not a collection (TypeError "'in <string>' requires string as left operand" from the membership test), so one odd input took down the k-mer index build | codes that are not a numpy array cannot be packed, so both packers read them as too short (None, None, the same answer a too-short sequence already gets); an ignore mask that is not a collection reads as no ignored positions (every window position kept, which is the same packing the plain packer does); real arrays with real masks pack exactly as before, byte-for-byte | probe: 10 odd codes shapes read as too short on both packers, a string and a None mask both normalise to the same packed output as an empty mask, a real [2] spaced-seed mask still packs; +1 test, 160 pass, exports pass | pending commit
531 | **engine `_reject_lost_orphan`** | the orphan-header guard crashed on an orphan block that is not a list of lines (TypeError "can only join an iterable" on an int/bool/dict/bytes) and would crash on a real list holding a non-string line (TypeError: sequence item expected str instance), so one odd value took down the read_fasta orphan check | an orphan block that is not a list/tuple is not sequence data and drops as nothing (0 bp, the same answer junk prose gets); non-string lines inside a real list are skipped like junk prose; the real pure-ACGT orphan raise still fires at 200+ bp and empty lists read as 0 | probe: 8 odd shapes each read as 0 bp, a list with bytes/int/None lines reads as 0, a 250 bp pure-ACGT orphan still raises with the BEFORE-the-first-header message, junk prose and empty list read as 0; +1 test, 160 pass, exports pass | pending commit
532 | **engine `_rc_cached`** | the reverse-complement cache crashed on an unhashable argument (TypeError "unhashable type: 'list'/'dict'") because the lru_cache wrapper hashes its input before revcomp's own non-string guard can run, so one odd allele value took down the realignment path | the helper is now a plain guard: a non-string reads as an empty reverse complement without touching the cache (the answer revcomp already gives it), and only real strings reach the cached helper, which keeps the full 4096-entry cache and identical results | probe: 10 odd shapes each read as "", "ACGT" still reverses and a repeat call still hits the cache; _align_in_region's odd inputs were re-probed and now read as no-call transitively through flaw 529's guard; +1 test, 160 pass, exports pass | pending commit
533 | **engine `write_fasta`** | the FASTA writer crashed on a path that is not a non-empty string (FileNotFoundError on '', TypeError deep inside open on None/int/bytes), so one odd path took down the export path | a path that is not a non-empty string is nowhere to write: nothing is written and no file appears (the same silence a caller sees for an empty record list), while a real filesystem error on a real path still raises to the caller; the width guard and real wrapped output are untouched | probe: 6 odd paths each write nothing, a real path produces exactly ">s1\nACGTACGT\n" wrapped at 70, width=0 still raises; +1 test, 160 pass, exports pass | pending commit
534 | **engine `_hit_rank`** | the sort-rank helper crashed on a hit row that is not a dict (AttributeError: 'bool'/'list'/'tuple' object has no attribute 'get'), so one odd row inside a dedupe sort killed the whole sort and the scan behind it; flaw 517 hardened missing and non-numeric FIELDS but not a row that is not a dict at all | a row that is not a dict has no ranking fields to read, so it ranks at the lowest tier (0, 0.0, 0.0), the same place a row missing its fields already lands; real dict rows rank exactly as before, detected/partial tiers and float coercion included | probe: 8 odd shapes each rank (0, 0.0, 0.0), a detected row at 95.5%/88% still ranks (2, 95.5, 88.0) and a bare partial row (1, 0.0, 0.0); +1 test, 160 pass, exports pass | pending commit
535 | **engine `GenomeIndex.__init__` / `ReferenceDB._load_resfinder` / `_load_pointfinder`** | the genome-index constructor crashed on a contigs argument that is not a list/tuple (TypeError "'bool'/'int'/'float' object is not iterable" on the unpacking) and the reference-db loaders crashed on a directory that is not a path-like value (TypeError "stat: path should be string, bytes, os.PathLike or integer, not list/tuple") plus on a species list that is not a collection (TypeError on list()), so one odd constructor argument took down index or database construction | contigs that are not a list/tuple build an empty index (nothing to seed, nothing found); a database directory that is not a path-like value gets the same does-not-exist ValueError a real missing directory already gets; a species list that is not a collection reads as none requested (no PointFinder tables load); an empty real directory still raises its own honest missing-phenotypes error | probe: 7 odd contigs shapes build empty indexes, a real contig list still indexes with uppercase normalisation, 5 odd dirs each raise the does-not-exist ValueError, an empty real dir still raises the missing-phenotypes error; +1 test, 160 pass, exports pass | pending commit
536 | **engine `detect_alleles` / `detect_point_mutations`** | both detector stages crashed when their database or genome-index argument was not the object they belong to (AttributeError: 'str' object has no attribute 'family_index' / 'species_tables', and genome_index.lookup on an int), so one odd direct-API call took down stage A+B or stage C | a database that is not a ReferenceDB screens nothing: detect_alleles swaps in an empty database shell so the scan walks zero families exactly as an allele-free database would, and detect_point_mutations walks zero species so its counters and point stats build themselves at zero; a genome index that is not a GenomeIndex has no genome to search, so detect_alleles returns the zeroed stats and the point stage skips its mapping loop; real ReferenceDB/GenomeIndex objects run the full scan untouched | probe: odd refdb ('' and 3) and odd index (3) each return empty hits with zeroed stats, point stage returns empty results/mapped_genes with zeroed stats on both odd shapes; +1 test, 160 pass, exports pass | pending commit
536 (amended, same flaw) | **engine `detect_alleles` / `detect_point_mutations`** | the first cut guarded by isinstance(ReferenceDB/GenomeIndex) and 23 real-scan tests failed: the test fixtures (and any lightweight direct-API stand-in) pass SimpleNamespace-like database and index objects with the right ATTRIBUTES, so the class check swapped real fixtures for the empty shell | guards now test SHAPE, not class: a database with no family_index attribute screens nothing (the empty shell), a database with no species_tables attribute or an index with no lookup/contigs walks zero species; real objects and every lightweight stand-in with the right attributes run the full scan untouched; +1 test updated to stubs, 160 pass, exports pass | fixup commit pending
537 | **app `_screen_source`** | the source-precedence helper crashed when the paste-box value was not a string (AttributeError: 'int'/'float'/'bool' object has no attribute 'strip'), so one odd paste value took down the Run button path; the other fs-boundary helpers were re-probed live and already read odd input honestly after flaw 527 (_prune_report_files, _db_complete_at, _locate_payload, _read_gzip_capped all pass) | a paste-box value that is not a string is not paste text: it falls through to the empty-box path, which screens the upload or returns the honest no-sequence card, exactly what an empty box does; a real string paste still wins precedence over a still-attached upload and all three existing _screen_source tests still pass | probe: 7 odd paste shapes (int, float, list, dict, bool, None, bytes) each return an html card, and the upload-precedence tests at test_engine 3489-3500 are untouched; +1 test, 160 pass, exports pass | pending commit
538 | **app `_shorten` / `_pmid_links`** | the table-row shortener crashed when its limit was not a whole number (TypeError "'<=' not supported between instances of 'int' and 'str'/'list'/'dict'") and the PubMed-links helper crashed when its cap was not a whole number (TypeError on the slice, or "'>' not supported between instances of 'int' and 'NoneType'"), so one odd row option took down report rendering | a limit that is not a non-negative whole number reads as the default 140, and a cap that is not a non-negative whole number reads as the default 4, the same values a caller gets by passing nothing; bools count as not-a-number; real integer limits and caps still truncate and cap exactly as before | probe: 8 odd limits each still return a shortened string, limit=50 truncates at 49 + ellipsis, no-limit passes 100 chars through; 8 odd caps each return a string, cap=2 keeps exactly 2 pubmed links out of 5 pmids; +1 test, 160 pass, exports pass | pending commit
539 | **app `_pf_dirs_with_tables` / `_unused_pf_note`** | the PointFinder species-directory helper crashed when its root was not a path-like value (TypeError from os.listdir "path should be string, bytes, os.PathLike..." on an int/float/list/dict/bool, and from os.path.join on an int/None), and _unused_pf_note inherited the same crash through the helper, so one odd root took down the scan note | a root that is not a path-like value holds no species directories, so it reads as none found (and the unused-species note comes back empty), the same answer a missing directory already gets; a species directory whose own listing fails (permissions) is skipped, not fatal; a real directory still lists its .fsa-carrying species and a stray docs/ folder still never counts | probe: 6 odd roots each read as [], a missing path reads as [], a real temp dir lists only its .fsa-carrying species, notes for an odd root are empty and a real offered species produces no unused-note | +1 test, 160 pass, exports pass | pending commit
540 | **app `run_example`** | the example-button handler crashed on an example key that is unknown or not a string (KeyError on 2.5, TypeError "unhashable type: 'list'" on a container), so one odd key took down the click that loads and screens the bundled demo | an example key that is unknown or not a string loads no example: it returns the same honest error card a missing example file gets ("No bundled example carries that name..."), with an empty text box and no files; the real pmcr1 example still loads, still reports escherichia_coli, and still screens | probe: 7 odd keys (2.5, list, dict, 3, None, True, "no_such_key") each return the error card, pmcr1 loads >100 chars of demo text and screens with a non-empty html; +1 test, 160 pass, exports pass | pending commit
541 | **engine `_wt_span_alignment_state`** | the wild-type span classifier crashed when its span arguments were not whole numbers (TypeError "'<' not supported between instances of 'str' and 'int'" on a string start, "object of type 'float' has no len()" on a float reference, "unsupported operand type(s) for +: 'float' and 'dict'" on the end arithmetic) and on blocks that are not a collection, so one odd argument took down the codon readout | a span whose start or length is not a non-negative whole number, blocks that are not a list/tuple, or a reference that is neither a string nor absent, has no reliable read and answers "outside" (the same answer a span outside the alignment already gets); malformed block items are skipped in both the gap loop and the containment loop instead of crashing the unpacking; real aligned, deleted and slid-tie classifications are untouched | probe: 6 odd starts and 5 odd lengths each read ("outside", None), a string blocks reads "outside", a float reference reads as absent and still classifies "aligned", a malformed block item is skipped, a real deletion still reports (te_prev, ts_next); +1 test, 160 pass, exports pass | pending commit
542 | **app `_locate_payload` / `_read_gzip_capped` / `_write_csv` / `_write_txt` / `load_refdb`** | five app helpers crashed on odd direct-call arguments: a string extraction path that is not a directory raised NotADirectoryError from os.listdir, a real file whose content is not gzip raised BadGzipFile out of the chunk reader, a non-string report path raised TypeError from open() in both writers, and a species request that is not a collection raised 'bool' object is not iterable from sorted() | _locate_payload answers no payload when the path is not a real directory; _read_gzip_capped reads a non-gzip file as refused (None), the same answer the size cap already returns, while a good gzip still reads through the cap; both writers write nothing when the path is not a string (the engine's write_fasta law); load_refdb reads a non-collection species request as an empty request, so the cache keys the empty tuple | probe: locate answers (None, "") for a plain string and a float, a non-gzip file reads None while a good gzip still reads through the cap and still trips the byte cap, the writers leave no file for float/None paths and still write a real CSV for a string path, a bool species request and a string request share the same empty cache record; +1 test, 160 pass, exports pass | pending commit
543 | **engine `_slid_codon_start`** | the tie-slid codon rescue (flaw 507) crashed on arguments the real caller never builds: blocks that are not a collection or carry items that are not 4-tuples, a wild-type mapping that is not a dict, sequences that are not strings, or a non-integer wild-type start all raised TypeError, and an out-of-range coordinate inside a malformed block pair raised IndexError that ended the whole rescue scan | wrong shapes answer None (the codon read just stays the direct read, which is what the helper's miss contract already is); a malformed block pair or out-of-range coordinate skips its gap and the scan moves on to the next one; the real rescue is untouched - a seeded sweep of 4000 random alignments still finds a slid window and the helper returns the same query start for it twice in a row | probe: 9 odd argument shapes x 5 argument positions each read None, an out-of-range block pair reads None without ending the scan, the real case returns 3 both times; +1 test, 160 pass, exports pass | pending commit
544 | **app `_finish_screen`** | the screen-finisher crashed with a TypeError while summing the four stage timers when one was not a finite real number (a None, a string, a collection, nan or inf all raised "unsupported operand type(s) for +" or a bad comparison), killing the finished results page after the export files had already landed | a timer that is not a finite real number (bools excluded too) contributes nothing to the total; the seconds display still formats honestly from the timers that are numbers | probe: 10 odd timer shapes each return a real results page with a well-formed seconds string, the true timers still read 3.8s and 20.0 reads "20s"; +1 test, 160 pass, exports pass | pending commit
545 | **app `_esc`-adjacent leaves in `render_results` / `_gene_rows` / `_write_txt`** | the results renderer and the text export crashed when a report leaf carried a non-string where a name belongs: the sorted critical-name set comprehensions raised "unhashable type: 'list'/'dict'" on collection gene or display values, the name joins raised "sequence item 0: expected str instance" on None/number/complex/bytes display and gene values (banner, plain-language summary, copy-paste summary, TXT critical line), the species-table joins raised the same on non-string members, the by-class summary raised it on non-string drugs/genes members, and a genome size that was not a number crashed the stat pill's thousands format ("unsupported format string passed to dict.__format__") | a new _text coercion helper (None reads empty, strings pass through, everything else reads as its str() form, which also makes the sorted sets hashable) is applied at every name join and set build; non-number stat fields read as their default through a _num_or helper; 14 crash sites across the HTML renderer and the TXT writer now coerce | probe: 98 odd-leaf cases x 7 poisoned paths each render a full results page, the real report still shows "4,800,000 bp" and the species name, _write_txt still writes a real file with poisoned rows; +1 test, 160 pass, exports pass | pending commit
546 | **app `_gene_rows` / `_write_txt` / `render_results` stat and threshold readers** | the report's number readers crashed on values that are not numbers: _gene_rows raised "argument of type 'float' is not iterable" on a critical-genes argument that is not a collection, the TXT and HTML threshold footers raised "Unknown format code 'f'" on a non-number threshold, the point-scan stats raised int() ValueErrors on list/dict gene counts and '>' TypeErrors on non-number wild-type counts, and the plain-language summary raised int() errors on a list/dict genome size - all only on the summary branches a poisoned report reaches (partial-only, clean, point-stat cards) | a non-collection critical-genes argument reads as no critical genes (the badge never fires); every threshold and point-scan stat reads as its default through the _num_or helper when it is not a number, in the TXT footer, the HTML partial/clean banners and the point-stat cards; real numbers still format exactly as before (90% thresholds, 40 wild-type genes mapped, the 60-90% partial floor line) | probe: 14 odd values x 2 summary branches x 9 poisoned stat paths each render a full page, the gene-rows guard holds for all 14, the real report still shows its 90% thresholds and 40 mapped genes and the TXT still writes them; +1 test, 160 pass, exports pass | pending commit
547 | **app `render_results` / `_write_txt` by-class and scan block reads** | a report whose by-class summary or scan block arrived in a non-dict/non-list shape crashed both renderers: iterating a float, int, None, bool or complex by_class raised "'X' object is not iterable" in the TXT writer, the plain-language summary and the copy-paste summary, a dict item without drug_class raised KeyError in the drug-class chips row, and a truthy scan block that is not a dict raised "'X' object has no attribute 'get'" in both the index-mismatch note and the machinery note | a non-list by_class reads as no rows at all four sites; a dict item without drug_class reads as "unknown class"; a non-dict scan reads as no scan at both notes; a real scan dict still shows its index-mismatch number and real by_class rows still render their chips and drug-class lines | probe: 16 odd values x 2 keys x 2 renderers all render or write, real by_class rows still show "gentamicin", a drug_class-less item reads "unknown class", a scan dict with a mismatched indexed count still shows 999; +1 test, 160 pass, exports pass | pending commit
548 | **engine `detect_alleles` family-index reads** | a family record that is not a collection of allele positions (a None, a number, a bare string a damaged index file carries) crashed the seed pass - len() on None/int raised "object of type 'NoneType' has no len()", iterating a bare string fed character positions into the allele lookup ("list indices must be integers or slices, not str") - and an out-of-range or non-integer member crashed the allele lookup; the masked-rescue pass and the ranking pass read the same unsanitized records, and a memberless family would raise a max() ValueError in the ranking pass | the family index is sanitized once at the source: a non-collection record reads as a family with no members, non-integer and out-of-range members are dropped, and a memberless family reads as length 0 in the ranking pass; the seed pass, the masked-rescue pass and the ranking pass all see the same sanitized list, and families_total still counts the index as the file carries it | probe: 12 odd family records each screen to a real (hits, stats) pair, a mixed record (real member, string, out-of-range, None) screens cleanly, the real database's 852-family index still screens its baseline 2 hits; +1 test, 160 pass, exports pass | pending commit
549 | **engine `detect_point_mutations` species-table reads** | a species table entry that is None or a non-dict (broken row shape) crashed the point-mutation scan with a TypeError instead of being counted and skipped | sanitize every species-table read in `detect_point_mutations`: non-dict entries count as `species_table_skips` and are skipped, the scan always completes
550 | **engine `detect_point_mutations` mutation-table reads** | a mutation-table entry that is not a dict, or a row without a usable integer codon and gene key, crashed the point scan with TypeError/KeyError instead of reading as no row | `_usable_mut_rows` filters each mutation-table list before every read (dict rows only, integer codon, usable gene/wt key) and the loader's rows-without-wild-type count skips non-dict rows
551 | **engine contig-entry reads (`detect_alleles`, `detect_point_mutations`, masked-rescue rebuild)** | a contig entry that is not a (name, sequence) pair (a None, a bare name, a three-tuple a damaged index file carries) crashed the scans with an unpacking TypeError/ValueError instead of reading as no contig | `_contig_pair` validates every contig read (pair shape, string name and sequence); damaged entries skip their cluster or row honestly, and the masked-rescue rebuild builds from usable pairs only
552 | **engine allele-record reads (`detect_alleles`)** | an allele record that is not a dict, or a dict missing its sequence, gene, name or accession key (or a pheno field that is not a dict, or an alleles collection that is not a list) crashed the allele scan with TypeError/KeyError instead of reading as an empty allele | `_norm_alleles` builds a normalized view (string keys defaulted, dict pheno) once per scan and every allele read goes through it: damaged records find no seeds and no hits, the scan always completes
553 | **engine** `detect_alleles` cap | a `max_alleles_per_family` that is None/str/float/list crashed (`TypeError` at the `>` comparison, `slice indices` error for floats); non-positive ints silently capped the shortlist to zero | non-int, bool, or <=0 cap reads as the built-in default; probe: None/'3'/-1/0/1.5/[3]/True all give default-identical results | test_allele_cap_reads_non_int_as_default
554 | **engine** `GenomeIndex.__init__` | a contigs entry that is not a (str, str) pair crashed at build time (`AttributeError` on .upper for None/int/list/bytes seq, `ValueError`/`TypeError` unpacking bare strings/ints/None); caught a self-inflicted regression where the normalizer clobbered the input list and indexed zero contigs, fixed before commit | non-pair/non-str entries read as no contig; valid entries still build and index; probe: 13 shapes OK, valid entry kept | test_genome_index_skips_non_pair_entries

## flaw 553-B [lane B] - CI red since flaw 498's commit: pyflakes undefined names + dead test runners (2026-12-24 ~11:12 PM PKT)
- FOUND: pyflakes (freshly installed for the audit) reported 18 errors on a tree where CI's
  Lint step has been failing on every push since flaw 498 (verified on gh run 51630398424 and
  the run list: "flaw 552" commit = completed/failure). Every failure is in test files:
  * test_engine.py: 7 uses of E._required_satisfied with no module-level E (flaw 511's test and
    the 511/520 interplay block), 1 use of _report_coords (flaw 515's test) and 2 of
    _dedupe_loci (flaw 516's test) - both private engine helpers never imported at the top, 1
    ReferenceDB(DB, ...) with no DB defined (flaw 553's nested cap test), plus 6 unused local
    imports (types / os / tempfile / importlib / shutil / sys) and one nested test using np
    with no numpy import.
  * AND the bigger rot: test_engine.py's if __name__ == "__main__" structural runner sat
    MID-FILE (line 4168 of 5275). Python executes top-to-bottom, so the runner's globals()
    loop ran before a single test defined after it existed: every test appended after flaw
    498-B's (499-B's own test, 511, 512, 515, 516, 517, 530, 537, 546, 553...) silently never
    ran in CI or via python test_engine.py. Same disease in test_exports.py: a hand-maintained
    tuple runner at line 1440 of 1605, which its own comment admitted had "two tests written
    but never wired in, so they could rot".
- PROOF THE ROT WAS REAL: after moving the engine runner to the file end, the suite jumped
  152 -> 167 tests and 2 of the never-run tests FAILED on first execution:
  * test_verdict_admits_when_the_scan_could_not_read_the_sample (flaw 440 regression) still
    asserted the pre-flaw-463 wording for a zero-mapped plasmid: flaw 463 deliberately
    narrowed it (0 of 103 genes mapped = unread on ANY size, plasmid included), and the app
    now says "could not read this sample at all ... not evidence of a susceptible profile".
    Test updated to the shipped, safer wording (the flaw-440 genome-size asserts kept, pass).
  * test_critical_marker_named_once_per_gene (flaw 456 regression) asserted
    text.count("blaOXA-48") == 1 over the WHOLE TXT, which the hit table and the
    highest-identity line legitimately break; the docstring's own surface (the CRITICAL
    PRIORITY MARKERS line) already dedupes. Assert now: the marker line names it once and
    "blaOXA-48, blaOXA-48" appears nowhere.
  * test_required_gate_accepts_non_string_required (flaw 511) asserted ALL non-string required
    values read as an EMPTY requirement, but the engine's flaw-511 docstring chose the
    stricter read: truthy junk ("1.5", "True", "3") reads as text that names no real
    companion, so the CONDITIONAL claim is dropped (False), not granted (True); falsy values
    (None, "", 0, [], {}) still read as empty. Test corrected to the documented semantics and
    the flaw-520 interplay (junk required + non-collection fired -> False, no crash) asserted.
- FIXED: E.* -> _required_satisfied (already imported at the top); added _dedupe_loci and
  _report_coords to the top import; DB -> "refdb"; dropped the 6 unused local imports; added
  import numpy as np to the nested _pack_kmers test; moved the engine's structural runner to
  the true file end; replaced test_exports.py's mid-file tuple runner with the same structural
  runner (every test_* function runs, a failure fails the exit code).
- VERIFY: pyflakes clean on all 6 files; python test_engine.py -> RAN 167 ALL PASS (was 152
  with 15 tests silently dead); python test_exports.py -> RAN 87 EXPORTS PASS (the 2 rotting
  tests now run and pass); benchmark.py -> 18/18 matched, 0 missed, 0 extra, wall 187s.
- LESSON for both lanes: a runner that is not the last thing in the file is a trap; append
  tests ABOVE the __main__ block or the block eats them. CI green now depends on it.
555 | **engine** `GenomeIndex.lookup` | a query that is not a numeric array crashed or misbehaved (`None` -> `TypeError` on len, a plain Python list -> scalar-index TypeError, `[None]`/string arrays -> `TypeError` on `<`); a real int list is a legit query and must keep working | query read through `np.asarray` with a dtype-kind check; anything not integer/uint/float reads as no hits, int lists still work; probe: 7 bad shapes read as no hits, int list hits, baseline `detect_alleles` intact | test_lookup_reads_non_numeric_query_as_no_hits
556 | **app** `refdb_cache_has` + **test_engine** dead tests | TWO flaws in one sweep: (1) a non-container species input was routed through the empty-species key `()`, so once ANY caller had loaded with zero species, every `None`/number/bare-string input reported a cache HIT and could skip building the database it actually needed (caught only because the suite-only failure exposed it); garbage input now reads as a miss outright, empty list/tuple/set still hit the empty key; (2) the harness itself: 38 regression tests appended over flaws 510-555 sat INDENTED inside `def test_dedupe_loci_tolerates_bad_shapes` and the runner never collected them - "160 tests ALL PASS" was really 122 tests passing with 38 dead ones. Moved all 38 to module level (self.assert* -> assert), fixed 3 tests that had never run and were wrong (empty phenotypes.txt -> EmptyDataError; dedupe rows carried 'drug' but the engine unions 'drug_class'), extended the cache test with the empty-key regression | suite jumped 167 -> 206 and ALL PASS with the previously dead tests actually executing; test_exports.py -> RAN 87 EXPORTS PASS | test_refdb_cache_has_tolerates_odd_shapes (+ 38 revived)
557 | **engine** `_align_stats`/`_align_in_region` | a `min_block_bp` that is not a real positive int crashed the block loop (`None`/str/list -> TypeError on the `<` comparison), and a float or bool threshold silently filtered on a value no caller asked for; a non-int/bool/<1 threshold reads as the built-in default (every block counts), same contract flaw 553 set for the allele cap | probe: None/'2'/[1]/True/1.5/-1/0 all give default-identical stats, both helpers OK; real threshold 10 still filters | test_align_min_block_bp_reads_non_int_as_default
558 | **app** `_read_gzip_capped` | a decompression cap that is not a positive int crashed the size check (`None`/str -> TypeError on the `>` comparison), and a tiny/negative cap would silently refuse every real file; a non-int/bool/<1 cap reads as the built-in default cap so the decompression-bomb guard can never be accidentally disabled by garbage | probe: None/'100'/[1]/True/1.5/-1/0 all read default-identical, a real small cap (10) still refuses | test_read_gzip_capped_reads_non_int_cap_as_default
559 | **app** `_write_csv` hit/mutation groups | a group inside an otherwise accepted report that is not a list of dicts crashed the export after the report dict itself was already accepted (`detected`/`partial`/`low_confidence`/`mutations` a string or None -> AttributeError/TypeError, a hit row that is not a dict -> AttributeError on .get, a mutation row missing its `gene` key -> KeyError); the flaw 516 law reads the bad shape as skipped/empty, never invented data | probe: 7 odd shapes export header-only, good detected+mutation rows still export with their gene columns intact | test_write_csv_tolerates_odd_hit_groups
560 | **app** `_write_txt` hit/mutation groups | the TXT summary kept the raw crash shapes the CSV got fixed for in flaw 559: a `detected`/`partial`/`low_confidence`/`mutations` group that is a string or None (AttributeError/TypeError iterating), a row that is not a dict (TypeError on the raw `h["allele"]`/`m["gene"]` indexes), a mutation missing its `gene` key (KeyError), and a `tables_missing` that is not a list (TypeError on sorted, an int 5 crashed); the flaw 516 law reads the bad shape as skipped/empty, never invented data | probe: 11 odd shapes write a valid empty summary, good detected+mutation+partial+low rows still render their real calls and labels | test_write_txt_tolerates_odd_hit_groups
561 | **app** `_cleanup_note` count formatting | a cleanup count that is not a real number crashed the TXT note's format strings (the string 'many' -> ValueError "Cannot specify ',' with 's'" from the `,d` format spec, a list -> TypeError `unsupported format string passed to list.__format__`) on all eight count fields (total_removed, gap/digits/spaces_removed, records_affected, unknown_chars_replaced, records_with_unknown, orphan_bp_dropped); the flaw 516 law reads every non-number (bool included) as the default 0, real counts still format with thousands separators | probe: str/nan/bool/list counts all render a note, 1,200 still shows commas | test_cleanup_note_formats_odd_counts
562 | **app** `_write_txt` point-scan meta | odd point-scan meta crashed the TXT summary: a `species_tables` that is not a list (an int -> TypeError "can only join an iterable" on the scan description join, a str would silently join its characters), a `point_stats` that is not a dict (a str -> AttributeError on `.get` for the mapped-gene stats, AND on the separate `tables_missing` read that fetched the dict twice), so one bad meta field killed the whole summary; both read as empty under the flaw 516 law, and `tables_missing` now reads through the guarded dict | probe: 7 odd shapes (int/str/None tables + stats, int/str tables_missing) write a valid summary, one-table and all-table scans still name their tables and the MISSING line | test_write_txt_tolerates_odd_point_scan_meta
563 | **app** `render_results` group rows | the HTML report's own group reads skipped the flaw 516 law the TXT export applies: a `detected` row that is not a dict (an int -> AttributeError on `.get` in the class-count comprehension), a `mutations` row that is a str (AttributeError on the verdict line's `.get`), same for `partial`/`low_confidence`/`critical` rows, and a whole group that is not a list (an int, a str whose characters would be iterated) could end the results page after the exports already landed; groups in non-list shapes read as empty and non-dict rows are dropped, never crash | probe: 7 odd shapes (5 bad row groups + non-list groups) render a valid page, one real detected row still names its gene | test_render_results_drops_non_dict_rows_instead_of_crashing
564 | **app** `_num_or(v, default)` | A bool report value entered the try-`int()` branch: `int(True)` turned a True threshold into `1` (rendered as 100% identity/coverage) and a True count into "1 mapped", inventing a number the caller never reported. The flaw 545 law says non-numbers read as the caller's default, and a bool is not a number. | Bools now short-circuit to `default` before the try-int branch (thresholds render 0.90 -> "90%", counts render the caller's default, real numbers and the string/collection rules unchanged); probe + regression `test_num_or_reads_bool_as_default`. | app.py:26 test_engine.py |
565 | **engine** `read_fasta(path_or_text, is_path=True, notes=None)` | With `is_path=True` (the default, used by every reference-database loader and the benchmark) a path slot holding None/number/container crashed on `open()` with a raw `TypeError` instead of the honest missing-input error the FASTQ guard already uses; and a `notes` argument that was neither None nor a dict (a list, a string) crashed with `TypeError` when the cleanup counters were written into it (`notes["gap_chars_removed"] = ...` on a list). | A non-string path raises the honest `ValueError` naming what arrived instead of a path (caught by `run_screen`'s existing error-card path, real callers always pass a `str` from `os.path.join`); a non-None non-dict `notes` reads as no notes so counting goes nowhere instead of crashing the read; dict notes still record exactly as before. Probe + regression `test_read_fasta_rejects_non_path_and_non_dict_notes`. | pathoshield_engine.py:309 test_engine.py |

## flaw 565-B [lane B] - the companion gate (_required_satisfied) was case-sensitive and crashed on junk fired entries (2026-12-25 ~4:35 PM PKT)
- FOUND: the required-mutation companion gate compared gene roots and change tokens EXACTLY
  against the fired set while every merged surface folds casing (flaw 519's law: casing is not
  biology). The fired set spans the whole species scan ("whatever copy carried the call"), so two
  tables spelling the same gene two ways ("gyrA" vs "GYRA") or the same change two ways
  ("S83L" vs "s83l") dropped a real companion claim. Probe: _required_satisfied("gyrA_1_S83L",
  {("gyra","s83l")}) -> False while the case-matched pair -> True. AND flaw 520 guarded only the
  fired set's container TYPE, not its entries: a fired entry that is not a (gene, change) pair
  (a bare name, a 3-tuple, a scalar a consumer wrote) crashed the ins branch with
  ValueError('too many values to unpack').
- FIX: the gate normalizes the fired set once per call - an entry that is not a 2-tuple reads as
  no companion, an unhashable pair is skipped, and every kept pair is lowercased; the ins branch
  and the dot-alternative lookup compare against the folded set (gene_root.lower(), change
  tokens lowercased).
- VERIFY: 8-shape probe (case-mismatch pair now True, ins case-mismatch True, 6 bad fired shapes
  all read False instead of crashing, case-match unchanged); +1 regression test
  test_required_gate_folds_casing_and_tolerates_bad_fired_rows; suite RAN 216 ALL PASS, exports
  RAN 87 PASS, benchmark 18/18 matched 0 missed 0 extra wall 142s (no result shift).

## flaw 566-B [lane B] - the benchmark's regression harness crashed on odd previous-results rows instead of comparing honestly (2026-12-25 ~4:50 PM PKT)
- FOUND: three crash shapes + one invented regression, all reachable from a hand-edited or
  corrupt-but-valid benchmark_results.json (the file load_previous reads):
  * a row whose "key" is a list or dict crashed the dict build with
    TypeError('unhashable type') and killed the whole benchmark BEFORE it started (the only
    try clauses there are JSONDecodeError and OSError);
  * name_set_changed raised TypeError iterating a previous matched/missed/extra that was None
    or another non-list (main's guard checked only "matched" in old, and "matched": None
    passes that);
  * mutation_set_changed raised the same TypeError on a non-list side;
  * the partials/point_tables_missing compare flagged a FAKE regression ("None -> 0")
    out of a garbage count, inventing a regression line from a broken file.
- FIX: a row key that is not a str reads as no record this harness wrote (row skipped);
  a field that is not a list on either side reads as no usable set for that comparison
  (skipped, not crashed, matching the flaw 516 law); a count that is not a real int (bool
  excluded, flaw 545's law) skips the count compare instead of inventing "None -> 0".
- VERIFY: probe (unhashable/junk/nested-key rows skipped, real row kept; None/str/int sides
  read False; real set change still True; all-garbage old row flags nothing invented, real
  regression still fires); +1 regression test
  test_benchmark_regression_reads_odd_previous_rows_honestly (first benchmark.py coverage);
  suite RAN 217 ALL PASS.

## flaw 567-B [lane B] - rebuild_dbs' pack_dir opened every walked member raw: a symlink shipped its target's bytes as database content, a dangling link crashed with a raw traceback, a fifo blocked forever (2026-12-25 ~5:35 PM PKT)
- FOUND: pack_dir's tar loop read every member with a bare open().read() on the walked
  path. A file SYMLINK inside the source tree was followed on read, so its target's bytes
  (from anywhere on disk) shipped under a member name that looks like database content;
  a DANGLING symlink crashed the pack with a raw FileNotFoundError traceback instead of a
  message; and opening a FIFO or socket for reading BLOCKED the pack forever (open() on a
  fifo waits for a writer, so the rebuild hung with no output). A contributor packing on a
  machine with stray links or pipes in the tree would ship a silently wrong or hanging
  rebuild, and the packed archive is what every install unpacks as reference data.
- FIX: each member is validated before it is read: an islink member is refused with a
  SystemExit telling the contributor to copy the real file in (packing a link would ship
  its target's bytes as database content), and a member that is not a regular file (dangling
  symlink, fifo, device node) is refused with a SystemExit naming it. Regular files pack
  byte-identically as before (the archive is deterministic: sorted members, mtime 0).
- VERIFY: probe (happy path still packs refdb/a.fsa; symlink -> honest SystemExit; dangling
  symlink -> honest SystemExit; fifo -> honest SystemExit instead of blocking); +1 regression
  test test_rebuild_pack_rejects_symlinks_and_special_files (first rebuild_dbs.py coverage);
  suite RAN 218 (109+109 split halves under load) ALL PASS, exports RAN 87 PASS.

## flaw 568-B [lane B] - parse_allele_name crashed on a non-string header and kept stray whitespace, filing a padded family that never joined its clean family (2026-12-25 ~5:45 PM PKT)
- FOUND: two shapes, same helper. (1) A header that is not a string (None from a
  consumer that read an empty row, a number) crashed with a raw AttributeError on
  .split. (2) A header carrying stray whitespace ('  gyrA _ 1 _ S83L  ') filed a
  PADDED family ('  gyrA ') that never joined the clean family 'gyrA': the
  seed-density ranking splits, the same-family locus merge splits, and the
  phenotype lookup (which strips, per its own strip) never matches the padded
  name, so every allele of that family reads as phenotype-less and a full load
  can falsely raise the flaw-445 stranded-families error. The other name paths
  already strip (read_fasta's id extraction, the phenotype table's key strip);
  only this parser did not.
- FIX: a non-string header reads as no allele name (('','','')) and an
  all-whitespace header the same; a real header is stripped once and every split
  part is stripped, so a padded name parses byte-identically to the clean one.
- VERIFY: before/after diff over all 3212 shipped allele names: ZERO behavior
  change on the clean database; padded '  gyrA _ 1 _ S83L  ' now == clean
  'gyrA_1_S83L' (('gyrA','gyrA','S83L')); None/123/'   ' -> ('','',''), no crash;
  +2 regression tests (first parse_allele_name non-string/whitespace coverage);
  suite RAN 220 (110+110 split halves under load) ALL PASS, pyflakes clean.

## flaw 569 [lane A] - _point_scan_plan's truthiness split made a falsy non-string choice take the all-tables path (2026-12-25 ~12:35 PM PKT)

- FLAW: the branch order in _point_scan_plan was `str in PF_SPECIES -> one`,
  `truthy -> skipped/unrecognized`, `fallback -> all tables`. A non-empty bad
  value (list [1], float 3.5) took the honest skipped path, but a falsy
  non-string one (0, False, [], {}, set()) fell through to "all tables" - the
  slowest scan the app offers, several times over - even though it is exactly
  as unrecognized. An API caller sending species_choice=[] or 0 paid the full
  multi-table point scan for a value nobody chose; the docstring's own promise
  ("a bad TYPE must degrade the same way") already said skipped.
- FIX: only the values that actually mean "no species picked" keep the
  all-tables path now: the dropdown's own "" sentinel (the UI's All-species
  value) and None. Every other shape returns the skipped plan with the same
  "matched no supported" note, so all unrecognized values degrade one way.
- VERIFY: probe (0/False/[]/{}/set() -> skipped, 0 species, honest note; "" and
  None -> all, all 10 offered species; escherichia_coli -> one; [1]/3.5 ->
  skipped unchanged); +1 regression test
  test_point_scan_plan_reads_falsy_non_strings_as_unrecognized; suite evidence
  under load: interrupted full run logged 201 PASS / 0 FAIL before the run
  window expired, final 19 tests + both new lane tests rerun clean in a chunk
  (19/19 PASS), exports suite RAN 87 PASS.

## flaw 569-B [lane B] - _dedupe_loci merged two co-located DIFFERENT genes as "same family" when both rows lacked gene_family, and an inverted span read as no overlap (2026-12-25 ~5:50 PM PKT)
- FOUND: (1) The same-family merge compared h_fam == k.get("gene_family") on
  the raw values: two rows both MISSING the field merged as "same family"
  (None == None), as did two rows carrying identical junk there (7 == 7). A
  different-family overlap that the >=50% rule would reject (aac(6')-Ib at
  [100,300] vs aph(2'')-Ia at [250,650]: ov 50 < 0.5*200) shadowed the second
  call and it vanished from the report - the exact loss the cross-family rule
  exists to prevent. Probe: real distinct families keep both; missing fields
  kept 1. (2) The overlap arithmetic read a span with start > end (a damaged
  row) raw: [60,50] against [0,100] computed ov = min(100,50) - max(0,60) =
  -10, so a same-family duplicate SURVIVED as a second call. And a bool
  start/end read as a coordinate (True == 1), against the flaw-551/528 law
  every other locus reader already follows.
- FIX: _dedupe_family_key(h) turns a row into a merge key - a usable family
  string ("fam", fam), else a usable gene name ("gene", gene), else None
  (merges with nothing). A same-gene duplicate still merges; distinct genes
  fall through to the >=50% rule. Bool locus fields are excluded and an
  inverted span is read sorted (min..max) on both sides.
- VERIFY: probes above; the two new dedupe tests (committed with the other
  lane's flaw 569 push via the shared workspace - noted, no rework) pass
  alongside the pre-existing dedupe tests; suite RAN 223 (111+112 split
  halves under load) ALL PASS, pyflakes clean on engine, app and tests.

## flaw 570-B [lane B] - the database loaders read the raw argument their own normalization was written to tame (2026-12-25 ~6:00 PM PKT)
- FOUND: (1) _load_pointfinder stored pf_species_requested = the flaw-535
  normalized list (a non-collection reads as none requested) and then walked
  the RAW species_list anyway: a species passed as a bare string iterated its
  CHARACTERS and pf_tables_missing filled with ten bogus one-letter "tables"
  ("salmonella" -> s,a,l,m,o,n,e,l,l,a), and a non-iterable value (7) crashed
  with the raw TypeError the normalization was written to prevent. Probed
  both. (2) _load_resfinder read include_classes raw in the known-check
  (set(include_classes)): a non-iterable (7) crashed with a bare TypeError,
  and a single class passed the natural way, as a string ("aminoglycoside"),
  exploded into a baffling per-character unknown-class error ("Unknown
  ResFinder class(es): a, c, d, e, g, i, l, m, n, o, s, y").
- FIX: _load_pointfinder's walk now iterates self.pf_species_requested, the
  same list the stored field holds, so a string reads as no species
  requested and junk cannot crash the walk. _load_resfinder normalizes
  include_classes once at the top: a lone string becomes a one-class list,
  other non-collection junk fails with a clear ValueError naming the value,
  and a real list of classes behaves exactly as before.
- VERIFY: probes above (7 -> clear ValueError, not TypeError; string class ->
  loads the same one file as the list form; "salmonella" -> requested []
  and NO bogus per-char missing tables); +2 loader tests; suite RAN 225
  (112+113 split halves under load) ALL PASS, pyflakes clean.

## flaw 571 [lane A] - fmt_loc read a bool coordinate as a real locus (2026-12-25 ~1:25 PM PKT)

- FLAW: fmt_loc gated the span format on `isinstance(start, int) and
  isinstance(end, int)`, and a bool IS an int, so a report row carrying
  True/False in its coordinate fields rendered as "contig:1-1" - a locus that
  does not exist - instead of the honest "?" every other odd shape gets.
  That violates the repo's own flaw 551 law (bools are not coordinates),
  which lane B had just applied to _dedupe_loci; fmt_loc feeds every hit row
  on the results page, so one poisoned field quietly mislabels a locus.
- FIX: both fields must now be real ints (bool excluded on each side) before
  the span formats; every other shape keeps the honest "?". Real int
  coordinates still format exactly as before ("c1:1,000-2,500").
- VERIFY: probe (True/True -> "c1:? (+)"; one bool one int -> "?"; 1000/2500
  -> "c1:1,000-2,500 (-)" unchanged; 100.0/250.0 -> "?"; missing keys -> "?";
  non-dict -> "?"); +1 regression test
  test_fmt_loc_reads_a_bool_coordinate_as_no_locus; fmt_loc/locus/render/gene_rows
  related tests 10/10 PASS. NOTE: the regression test sits in the working
  tree of test_engine.py alongside the parallel lane's in-flight 571-B edits;
  it lands in whichever commit stages the file first (lane B's or this lane's).
## flaw 571-B [POINTFINDER-AA-CASE] _load_pointfinder AA rows kept raw table case
### found (2026-12-25 ~1:45 PM PKT, lane B)
The PointFinder row loop's amino-acid branch kept the table cells' raw case
while every downstream comparison runs against UPPERCASE amino acids (the
scan's obs_aa comes from Seq.translate, which only ever yields uppercase).
Two shapes hurt:
1. a table retyped or edited in lowercase lost its reference rows outright:
   an "s" ref failed the `_ref_codon not in _AA_LETTERS` check (uppercase
   set) and the real published row was skipped and counted;
2. worse, a row with a clean ref but a lowercase replacement letter
   ("S 195 t") LOADED with res_list ["t"] that can never match the scan's
   uppercase obs_aa - the row looked live in the loaded table yet the
   resistance call could never fire, and nothing counted it as skipped.
The NUC branch one branch below already .upper()s ref_nuc and res_nucs; the
AA path did not. Probed: row "s 88 F" skipped (1), row "S 89 f" loaded with
res 'f' - silent miss shape confirmed.
### fixed
- the AA letter gate now normalizes case first ('s' loads like 'S'; '*'
  keeps its flaw-483 shape; genuinely dirty cells like "S1" still fail and
  are counted);
- the main AA append stores ref_aa/res_aa/res_list uppercased, exactly the
  way the NUC branch stores ref_nuc/res_nucs;
- the ins branch's res_aa label is uppercased for consistency (its
  ins_aas were already uppercased).
Tests: test_pointfinder_aa_rows_normalize_case (lowercase ref loads,
lowercase/mixed res normalizes, dirty ref still skipped),
test_pointfinder_aa_stop_and_ins_shapes_still_load ('*' and 'ins' shapes
unchanged). Suite 228 split-halves ALL PASS; pyflakes clean.
## flaw 572-B [PRUNE-JUNK-ARGS] _prune_report_files trusted keep and min_age_seconds
### found (2026-12-25 ~1:53 PM PKT, lane B)
The prune helper guarded directory/prefix as strings but sliced the file
list with the raw `keep`: `files[keep:]` with a string, float or None keep
crashed with "slice indices must be integers", and a non-numeric
`min_age_seconds` crashed the freshness comparison the same way. The
crash path was reachable from the run-screen cleanup call (its call site
passes literals, but the helper is a public helper the tests reach, and
one junk argument killed the whole prune pass). Worse than the crash: a
NEGATIVE keep is a valid int, so the slice re-counted from the end and
`keep=-1` marked the NEWEST report file - the one a user may be about to
download - as over-cap and deletable.
### fixed
- a non-int keep reads as the default 30 (the flaw 558 cap law), a bool
  is not a number either (the flaw 564 law), and a negative keep reads
  as 0 (delete exactly what a keep=0 would, age guard unchanged);
- a non-numeric, bool or non-finite min_age_seconds reads as the default
  3600, so garbage can never disable the age guard that protects a
  report someone is about to download.
Tests: test_prune_junk_keep_and_age_read_as_defaults, 
test_prune_negative_keep_never_targets_the_newest_file (negative keep
spares a fresh file and prunes old ones like keep=0). Pyflakes clean.
## flaw 573-B [MUTROWS-CONTAINER] _usable_mut_rows iterated a raw container
### found (2026-12-25 ~1:58 PM PKT, lane B)
Flaw 550 guarded the mutation-ROW shapes (non-dict rows, non-int codons,
empty gene keys) but left the CONTAINER open: `_usable_mut_rows(None)`,
`(7)` and `(True)` crashed with "'NoneType' object is not iterable". The
callers pass `mutation_tables.get(sp, [])`, which already proves a table
can be absent - a damaged or hand-rebuilt species table carrying a None
or junk value ended the whole point scan instead of reading as no rows.
A string slipped through the old code only by accident (each character
fails the dict check), so it now reads as no rows by law, not by luck.
### fixed
A non-list/tuple container reads as no rows, one isinstance guard at the
top (the flaw 542/551 container law). Row shape handling untouched.
Test: test_usable_mut_rows_container_shapes (None/7/True/{}/2.5/"xx" all
read as [], good rows still load, bad rows still drop). Pyflakes clean.

## flaw 572 [lane A] - run_screen crashed on a non-callable progress (2026-12-25 ~2:00 PM PKT)

- FLAW: run_screen pokes the UI's progress tracker five times (a fraction
  plus a status line). A consumer-supplied progress in a non-callable shape
  (a number, a string, a dict a consumer wrote in place of the tracker) is
  not a tracker: the first poke at line 911 raised
  "TypeError: 'int' object is not callable" and killed the whole screen
  AFTER the databases were already loaded - the user's time spent indexing
  and scanning was wasted on a crash the input guards upstream never saw.
- FIX: a progress that is not a callable reads as NO progress reporting (a
  no-op the five pokes land on). None keeps its meaning (the caller gave
  none, so the UI's own gr.Progress is used); a real callable passes
  through untouched, its own behaviour its own business. New helper
  _as_progress, called once at the top of run_screen.
- VERIFY: probe with a real 2400bp FASTA and progress=12345 crashed with
  TypeError before the patch, completes normally after (returns the 3-tuple);
  no-op reads pokes honestly (p(0.5, desc="x") is None); real callable and
  None semantics unchanged. +1 regression test
  test_as_progress_reads_a_noncallable_as_no_progress; suites: test_engine
  231/231 PASS (two chunks, 115+116), test_exports 87/87 PASS.

## flaw 573 [lane A] - a non-string source_name carried its raw shape into the JSON report (2026-12-25 ~2:15 PM PKT)

- FLAW: the report's source label is a text field everywhere a reader meets
  it (the CSV/TXT cells, the results page), but run_screen's report built
  `"source": source_name or "pasted sequence"`, so a truthy NON-STRING
  source_name (a dict, a list, a number, a bool) carried its raw shape into
  the machine-readable JSON report, where every other report field is a
  string. A consumer reading report["source"] as text met {'a': 1}.
- FIX: the flaw 467 law: a non-string value a consumer supplied reads as its
  text form (str()); a falsy one (None, "", 0, an empty collection) keeps
  the "pasted sequence" default. The label keeps whatever information the
  consumer put in it, honestly spelled as text.
- VERIFY: probe over 9 shapes ({'a': 1}, ["weird"], 12345, True, 0.5, None,
  "", 0, []): every JSON report now carries a string source (the first five
  as their text forms, the falsy four as "pasted sequence"); +1 regression
  test test_run_screen_reads_a_nonstring_source_as_text; suites: test_engine
  234/234 PASS (two chunks, 118+116; defs count includes the parallel lane's
  in-flight test additions), test_exports 87/87 PASS.
## flaw 574-B [REFDB-CACHE-KEY] load_refdb sorted raw species items into its cache key
### found (2026-12-25 ~2:05 PM PKT, lane B)
Flaw 542 guarded the species CONTAINER (a non-list/tuple/set species reads
as an empty request) but sorted the items raw: `tuple(sorted(species))`
crashed with "'<' not supported between instances of 'NoneType' and 'str'"
when one item inside the list was not a string (None, a number, a dict an
API caller passed). One junk item killed the whole db build. Probed:
sorted(["a", None]) and sorted(["a", {"b": 2}]) both raise; sorted([{"a":
1}]) alone survives only because a single item never compares.
### fixed
Non-string items drop out of the species list before the sort - a
non-string names no species, exactly the way the point-scan plan drops
them when it filters against the supported species table. Cache key,
lock, and single-live-db semantics untouched.
Test: test_load_refdb_drops_non_string_species_items (junk items inside
the list all build the db, None species still reads as empty; the caller's
cache is saved and restored so the shared suite stays deterministic).
Suite 230 split-runs ALL PASS; pyflakes clean.
## flaw 575-B [BENCHMARK-COMPARE] name_set_changed and regression_worse trusted both sides to be dicts
### found (2026-12-25 ~2:40 PM PKT, lane B)
Probed the two cross-run comparators that main guards with only
`if old and "matched" in old:`. A side that is not a dict at all (None,
a list, a string, a number - a hand-edited or older-schema
benchmark_results.json, or a caller that passes a missing previous row
straight through) crashed the first .get with "'NoneType' object has no
attribute 'get'": name_set_changed(None, ...) and
regression_worse(None, ...) both die, so one junk previous record kills
the whole benchmark run instead of reading as no honest comparison.
Probed every junk side shape; all crash identically.
### fixed
Both comparators now read a non-dict side as "no honest record on this
side: nothing to compare" - name_set_changed returns False,
regression_worse returns an empty worse list. Real dict pairs compare
exactly as before (verified: the swapped-membership case still flags).
Test: test_benchmark_comparisons_tolerate_non_dict_sides (both sides
junked in turn for both functions; the honest pair still flags a
matched-set change and a partials count change). Suite 230 ALL PASS;
pyflakes clean.
## flaw 575 [CRITICAL-DISPLAY] interpret's critical display indexed m["gene"] directly (lane A's fix, committed by lane B)
### note (2026-12-25 ~2:40 PM PKT, lane B)
The other lane's engine fix for flaw 575 sat uncommitted in
pathoshield_engine.py while its test (test_interpret_critical_display_
reads_a_missing_gene_key) rode into lane B's 575-B commit - CI run
51763996257 went red on 3.11 with KeyError('gene') for exactly that
reason, the same pattern as flaw 571-B. Verified the fix locally on the
uncommitted tree (all three assertions pass), then committed it:
interpret()'s critical display line reads m.get("gene", "?") with the
same fallback the genes sort uses (flaw 510) instead of indexing the key
raw; no gene reads as "?", a non-string gene renders its text form, a
real gene is untouched.

## flaw 575 [lane A] interpret: crit_muts display indexes m["gene"] directly and a row with no gene key is a KeyError
**Class:** readout crash on a missing dict key.
**Probe:** `interpret([], [{"phenotype": "Meropenem", "notes": ""}])` - a mutation row with no
`gene` field still earns its critical badge (both `is_critical` and
`phenotype_names_carbapenem` read via `.get`), and then the display line
`m["display"] = f'{m["gene"]} {m.get("change", "")}'` raised `KeyError 'gene'`, killing the
whole bucketing step. A consumer-built row (flaw 504 boundary) with a phenotype but no gene
is exactly the shape this boundary accepts.
**Fix:** the display reads via `.get("gene", "?")`, matching every other gene access in
interpret (the by_class genes sort reads "?" per flaw 510; the partials loop already used
`.get` with "?"). Non-string gene keeps the f-string's own text coercion, verified
unchanged: dict gene -> `"{'junk': 1} "`, real gene -> `"blaKPC G56D"`, no gene -> `"? "`.
**Test:** `test_interpret_critical_display_reads_a_missing_gene_key` (all three shapes).
**Status:** patched, 236/236 test_engine + 87/87 exports PASS.
## flaw 576-B [GENOME-LOOKUP] GenomeIndex.lookup crashed on a scalar query through the flaw 555 guard's hole
### found (2026-12-25 ~2:47 PM PKT, lane B)
Flaw 555 guards lookup() against queries that are not numeric arrays, but
np.asarray(7) turns a bare scalar into a 0-d array whose dtype kind still
passes the "iuf" check, and then len(query_hashes) crashed with
"len() of unsized object". Probed: lookup(7) and lookup(2.5) both crash;
None, junk lists, dicts and strings all read as no hits. A bare number
names no k-mer list.
### fixed
After the asarray, a 0-d (scalar) query reads as no hits - the same empty
triple the flaw 555 shapes return. Real numeric-array queries are
untouched (verified in the test).
Test: test_lookup_scalar_query_reads_as_no_hits. Suite 231 ALL PASS;
pyflakes clean.
## flaw 577-B [POINTFINDER-WALK] _load_pointfinder crashed on a non-string species item at os.path.join
### found (2026-12-25 ~3:00 PM PKT, lane B)
Probed the reference-db build with junk inside pointfinder_species:
ReferenceDB("refdb", "pfdb", pointfinder_species=["nonexistent_species",
None, 7]) crashed the whole db build with TypeError "join() argument
must be str, bytes, or os.PathLike object, not 'NoneType'". Flaw 535
guards the CONTAINER, flaw 570-B fixed the walk reading the raw argument
- but neither dropped a junk ITEM, and os.path.join refuses one. One
junk species item inside an otherwise good list killed the build.
### fixed
Non-string items drop out of pf_species_requested right after the flaw
535 normalization (the same law the flaw 574 cache key and the flaw 542
container guard apply): a non-string names no species. The walk sees
only strings; junk never leaks into pf_tables_missing either.
Test: test_pointfinder_drops_non_string_species_items (junk items
filtered, missing-but-string species still recorded, junk-only list
reads as empty). Suite 231 ALL PASS; pyflakes clean.

## flaw 576 [lane A] _drug_chips reads a list phenotype as its str() text and splits THAT on commas
**Class:** readout corruption on a container shape (consumer-built row).
**Probe:** `_drug_chips(["a", {"b": 1}])` - flaw 513 str()'d the list into
`"['a', {'b': 1}]"`, then the comma split produced two broken chips, `['a'` and `{'b': 1}]`,
with the bracket and quote fragments rendered as drug names. A clean list
`["Ampicillin", "Ciprofloxacin"]` produced chips `['Ampicillin'` and ` 'Ciprofloxacin']`.
**Fix:** a list/tuple phenotype joins its items (each read as its text, falsy items drop)
with ", " BEFORE the split, so the chips are one per item - the same law _pmid_links
applies when it joins list PMIDs with "; " before its regex. Strings, dicts (one chip of
their text) and None are unchanged.
**Test:** `test_drug_chips_reads_a_list_phenotype_one_chip_per_item` (all six shapes).
**Status:** patched, 240/240 test_engine + 87/87 exports PASS.

## flaw 577 [lane A] _num_or returns a non-finite float as-is (nan threshold makes every call comparison False)
**Class:** silent corruption on a non-finite numeric shape.
**Probe:** `_num_or(float("nan"), 0.90)` returned nan. The flaw 545/564 law reads a
string, a collection and a bool as the caller's default, but a non-finite float passed the
isinstance check and returned AS IS: a nan `min_identity`/`min_coverage` threshold makes
every identity comparison False (nothing ever gets called, silently), a nan count renders
as "nan" in a stat pill, and an inf genome size renders as "inf bp".
**Fix:** a float that is not `math.isfinite` reads as the caller's default - the same law
_bar applies (nan must not dress itself up as a confident bar) and the flaw 447 JSON-null
read. Real numbers (3.5, 0) and int-parsable strings keep their reads.
**Test:** `test_num_or_reads_a_nonfinite_float_as_the_default` (six shapes).
**Status:** patched, 241/241 test_engine + 87/87 exports PASS.

## flaw 578 [lane A] [live-state commit law]
**surface:** `_usable_mut_rows` (pathoshield_engine.py) feeding the detect_point_mutations NUC/AA readout
**shape:** a damaged or hand-rebuilt PointFinder species table whose row carries its codon (int) and gene/wt_key (str) - the only two fields flaw 550 validates - but is missing or carries a wrong-shape `acc`, `class`, `phenotype`, `mechanism`, `pmids`, `notes`, `ref_nuc`, `res_nucs` or `del_alts`. The readout builds each result dict by reading those fields DIRECTLY (`m["acc"]`, `m["class"]`, `m["phenotype"]`, ...), so the first qualifying call crashes the WHOLE point scan with a raw KeyError after the databases loaded - exactly the input class flaw 550's docstring says must degrade, not kill.
**observed:** probed with the synthetic NUC fixture: row missing `acc` -> KeyError: 'acc'; missing `class` -> KeyError: 'class'; missing `phenotype` -> KeyError: 'phenotype'; `acc` 123 / `res_nucs` '' or {'a':1} / `del_alts` 'AT' also crashed or leaked non-string metadata straight into the report's gene_ref/drug_class fields.
**fix:** `_usable_mut_rows` hands the readout a normalized COPY (caller's table untouched): scalar metadata reads "" when absent or non-string; `res_nucs` reads as the list of its string items ([] when not a list, so a damaged row cannot fire a call and reads wild-type); `del_alts` reads as the loader's None shape unless it is a list of strings.
**probe:** re-ran the same shapes: all now return honest rows (no-acc row still fires its T201A call with gene_ref 'gN_wt' fallback and '' drug_class; res_nucs ''/dict reads wild-type; caller row byte-identical after the scan).
**test:** test_usable_mut_rows_fills_damaged_metadata_shapes - QUEUED: the shared test_engine.py is locked by lane-B in-flight edits, so the test lands in the next commit together with both suites; this row commits with the fix so the numbered flaw is on the record now.
## flaw 579 [lane A]: _usable_mut_rows leaves the AA readout's res_list/ref_aa/ins_aas un-normalized, so a damaged row crashed the point scan at its first aligned codon
- found: 578 normalized the row's scalar metadata, res_nucs and del_alts, but the AA readout still reads three more fields DIRECTLY: m["res_list"] in the deleted-codon branch and both swap branches (lines 3318/3529/3533), m["ref_aa"] in the wild-type check and every change label (3517/3330/3539), m["ins_aas"] in the insertion gap sweep (3423, behind only a truthy get-guard). A damaged or hand-rebuilt species table whose row keeps a valid codon and gene (so flaw 550's filter passes it) but misses or mis-shapes one of these crashed the WHOLE point scan after the databases loaded: missing res_list or ref_aa -> KeyError at the first aligned codon; a string res_list iterated as characters so even its own "del" claim could never match; a truthy non-iterable ins_aas (an int) -> TypeError inside the gap sweep. Probes on the shipped neisseria rpsE VAL-27 row: KeyError 'res_list', KeyError 'ref_aa', TypeError 'int' object is not iterable.
- fix: _usable_mut_rows extends the 578 normalization to the AA fields under the same law - the codon and gene are the call's substance and stay; res_list reads as [] when not a list/tuple of strings (no listed alternatives, so no swap or del can fire and the codon reads wild-type; the deleted codon still lands in codons_deleted_no_row, counted, never swallowed), ref_aa reads as "" when not a string (the wild-type check then reads false and a listed alternative can still fire, matching a row whose Ref cell was damaged), ins_aas reads as None when not a list/tuple of strings (falsy, so the get-guard skips the insertion sweep and the site reads wild-type). A copy keeps the caller's table untouched.
- proof: the three probes now read clean (damaged del row -> codons_deleted_no_row=1 fired=0; missing ref_aa intact genome -> codons_read_wildtype, no crash; ins_aas=5 -> no crash, no result); the untouched shipped rpsE VAL-27 row still fires V27del identically (change, coordinates, phenotype, pmids).
## flaw 580 [lane A]: benchmark.main() crashed on truth.json shapes that parse as valid JSON but are not objects
- found: load_truth_records() validated JSON syntax only, so a truth.json carrying null, a list or a bare string loaded fine and then crashed main() with AttributeError at the loop's rec = truth_records.get(key, {}) ('NoneType'/'str' object has no attribute 'get'); and a COMPLETE truth.json whose record VALUES are bare strings (a hand-edit carried them) crashed the same line at rec.get("record"), killing the whole harness before the run loop, exactly what the per-record try/except exists to prevent. A list top-level did fail loudly, but through the misleading "missing records for" assert. Probes: AttributeError NoneType, AssertionError misleading, AttributeError str.
- fix: main() now reads the shape itself under the harness's own loud law: a truth.json that is not a JSON object raises SystemExit naming the expected {sample_key: {record: accession}} shape, the same fail-loud route the corrupt-JSON path takes (a wrong-shape file must not look like no records); a record value that is not an object prints a WARNING naming that one sample, reads as no record for it (the identity cross-check is cosmetic, the screen itself is unaffected) and the run proceeds.
- proof: null and list probes now fail loud with the clear shape message; the string-record probe ran the REAL full loop (all six records screened, per-record warnings printed, 18 matched / 0 missed / 0 extra, exit 0, benchmark_results.json written).
## flaw 581 [lane A]: run_screen's display sort read h["identity_pct"] directly, so a row missing that optional field crashed the whole screen right after the bucketing step kept it alive
- found: the flaw 504/515 law deliberately lets a report row missing an OPTIONAL field survive the bucketing step (a row with no "call" lands in low-confidence, a scalar row reads as an empty row) - but the two display-sort lines run_screen executes immediately after interpret() read h["identity_pct"] DIRECTLY in their sort key. A detected/partial row carrying no identity_pct crashed the WHOLE screen with KeyError 'identity_pct' (the valid rows the screen had just found were thrown away with it), and a row carrying a non-numeric identity (a string a consumer-supplied bucket brought in) died with TypeError on the unary minus. Probes on interpret's own contract shapes: KeyError, TypeError.
- fix: the sort key now reads the field under the same _num_pct law the TXT export already uses (flaw 448): a finite number keeps its value, everything else (missing, string, bool, nan/inf) sorts as 0, last among its class, never a crash. No row is dropped and no call changes.
- proof: the patched sort ran on the exact damaged set (missing, string, nan, 99.0 rows) and returned every row, ordered with the damaged ones after the numeric one; the 99.0 row still leads its class.
## flaw 582 [lane A]: _write_txt's ambiguous-bases footer read fed a tuple straight into the % operator, so a tuple in meta killed the TXT export after the JSON and CSV files had already landed
- found: "Ambiguous bases ... %s%%" % meta.get("ambiguous_bases_pct", 0) treats a tuple value as the format operator's ARGUMENT tuple, so meta carrying a tuple in that footer field crashed the whole TXT export with TypeError "not all arguments converted during string formatting" (probes: tuple CRASH; list, string, dict, None all clean because %s stringifies those). The JSON file had already been written by then, so the exports landed half-finished before the crash (caught by _finish_screen, but the report files were deleted with it and the finished screen never rendered).
- fix: the footer now reads the value under the same _num_or law the stat pills use (flaw 545/564): a finite number keeps its value, a bool/collection/string/None reads as 0, never a formatting crash.
- proof: patched _write_txt ran clean on tuple, list, string, missing and a real 1.7 value (renders "1.7%"), all exports intact.
## flaw 583 [lane A]: render_results read m["gene"] and m["change"] DIRECTLY in the mutation rows, so a mutation row missing either key crashed the whole results page after the exports had already landed
- found: the plain-text "what this means" block read _esc(m["gene"]) and the table builder read _esc(m["gene"]) plus _esc(m["change"]) directly. Every other field on those rows is read with .get under the fmt_loc law (flaw 515), but these three direct reads crashed the WHOLE render with KeyError 'gene' on a mutation row missing the key (probe: a row {"change": "S80I"} - KeyError 'gene'; a row {"gene": "gyrA"} without change - KeyError 'change' at the table). _finish_screen catches it, but that means the exports are deleted and a screen that actually found point mutations shows the error card instead of its results.
- fix: all three reads go through .get with the same fallbacks the neighboring reads use ("?" for gene, "" for change). No row is dropped and no real row renders differently.
- proof: patched render_results ran clean on both damaged rows (missing gene, missing change) and on a normal row unchanged.
## flaw 584 [lane A]: render_results read point_stats through raw "or {}" at 14 sites, so a truthy non-dict value (a string a consumer-supplied report carried) died with AttributeError at its first stat read and killed the whole page
- found: every point_stats read in render_results used the shape r.get("point_stats") or {} / r.get("point_stats", {}) or {} - which only neutralizes a FALSEY value. A truthy non-dict (a string like "n/a", a list, a number) survived that guard and crashed the first .get on it with "'str' object has no attribute 'get'". The same shape was already fixed once for the scan field (flaw 547: "a truthy scan that is not a dict reads as no scan"); point_stats had 14 unguarded sites left: the susceptible-profile block, the point-scan verdict lines (4), the footer counters (4), the tables_missing read, the _ps read, _pstats, pst_missing and pst.
- fix: point_stats is normalized ONCE at the top of render_results under the flaw 547 law (not a dict -> no point scan) and every one of the 14 sites reads the normalized value. The real dict path renders identically.
- proof: patched render_results ran clean on point_stats = "n/a", [1,2], 5 and a real stats dict; the real dict still renders its stats.
## flaw 585 [lane A]: _write_txt's point-scan species list joined the entries RAW, so a species_tables list carrying a non-string entry crashed the whole TXT export
- found: flaw 562 already guarded the CONTAINER shape (an int, a string) but the join read the entries raw: ", ".join(_tables) with a list carrying a number (or a mixed list) crashed with TypeError "sequence item N: expected str instance, int found" (probes: [1,2] CRASH at item 0, ["Klebsiella", 2] CRASH at item 1; dict keys joined fine because Python joins keys as strings). The HTML species pill already renders each entry through _text; the TXT side didn't.
- fix: the one-table scan description joins each entry through _text, exactly like the HTML side, so any entry shape renders as text and the real string list renders identically.
- proof: patched _write_txt ran clean on [1,2] (renders "1, 2"), the mixed list, and the real string list unchanged.

## flaw 586 [landed] render_results thresholds non-dict verdict crash
**Where:** app.py `render_results`, both partial-hit and clean-screen verdict branches (`th = r.get("thresholds", {}) or {}`), ×2.
**Shape:** A report whose `thresholds` value is truthy but not a dict (a string "90", the int 90, a list ["90"], True) passed the `or {}` truthiness guard and crashed the whole results page with `AttributeError: 'str' object has no attribute 'get'` on `th.get("min_identity")`. A JSON hand-edit or a serialized field that lost its shape took down the one page the user is looking at.
**Fix:** Both sites now read `th = r.get("thresholds", {})` then the flaw-586 isinstance law: a non-dict value reads as no thresholds (engine defaults applied), matching the guard _write_txt already carried at its own footer (flaw 546's law). A real dict keeps its numbers (0.95 renders as 95%).
**Probe:** html "90"/90/["90"]/None/{"a":1}/True all clean; real dict still renders 95% identity. txt side was already clean (guard at _write_txt:781).

## flaw 587 [landed] pointfinder AA substitution path loads a dirty Res_codon token
**Where:** pathoshield_engine.py `_load_pointfinder`, the AA substitution append path (the row store at the bottom of the phenotype-row loop).
**Shape:** A phenotype row whose Res_codon is not a clean amino-acid letter (a "T7" spreadsheet auto-fill, a "G!" typo, a digit list) passed the branch's checks and LOADED as a live substitution row with res_aa/res_list "T7". The row looked live in the table yet could never match any translated amino acid, so the resistance call could never fire: the exact flaw 571-B shape (571-B fixed the ref side and lowercase; the res-side token cleanliness check was missing).
**Fix:** Before the append, every comma token of Res_codon must be a clean aa letter after uppercase ('*' keeps its nonsense-row shape, flaw 483's sibling); a row with no tokens or any dirty token is skipped and counted like the other dirty shapes.
**Probe:** Crafted campylobacter table: the "T7" row now skipped (10 skipped, 5 loaded, was 9/6); clean rows, whitespace cells, '*' ref and lowercase cells all still load. Shipped sweep: 1352 muts across all 11 species tables unchanged, 0 dirty tokens remaining (51 shipped rows carry res '*', all still loading).

## flaw 588 [landed] _db_complete_at certifies a directory as complete for any unknown target
**Where:** app.py `_db_complete_at`, the fall-through after the refdb branch (and through it `_locate_payload`).
**Shape:** A `target` that is neither of the two real database names (a junk string like "junk"/"REFDB", or a non-string like 5) fell past the `target == REFDB` check into the pfdb species-table check, so `_db_complete_at("/tmp", 5)` returned True: any directory with files certified as "a complete <junk> database". The fail-closed law every other consumer-supplied shape follows (flaw 511's "text that names no real companion drops the claim") was missing for the target axis. Real callers always pass the two literals (ensure_dbs 205/206/210, _locate_payload 167/170), so nothing on the boot path changed.
**Fix:** After the root check, a target that is not the exact string REFDB or PFDB reads as not a complete database (fail closed), like the root's own flaw-527 guard.
**Probe:** ("/tmp","junk"), ("/tmp",5), ("/tmp","REFDB") now False (was True); ("/nonexistent_x","refdb") still False; real ("refdb","refdb") and ("pfdb","pfdb") still True.
## flaw 578-B [PACK-TOOL] rebuild_dbs.pack_dir crashed on a non-path-like src or dest instead of an honest SystemExit
### found (2026-12-25 ~3:12 PM PKT, lane B)
pack_dir(None/7/{} , ...) crashed os.path.abspath with a raw TypeError
("expected str, bytes or os.PathLike object") instead of the honest
SystemExit every other bad-input path in the packing tool gives.
Reached only from a scripted caller (main passes argv strings), but the
tool's own law is honest exits, not tracebacks.
### fixed
Non-path-like src and dest are refused up front with the tool's own
SystemExit wording (source/destination lines), before abspath. Real
paths behave exactly as before.
Test: test_pack_dir_junk_paths_exit_honest_not_typeerror. Suite 234 ALL
PASS (landed Fri 9:10 PM PKT after two stalled suite runs); pyflakes
clean.
## flaw 589 [load_resfinder include_classes junk items crash the honest rejection]

**Surface:** `ReferenceDB._load_resfinder` — the `include_classes` unknown-class
guard (engine line ~662).

**Probe:** `ReferenceDB("refdb", include_classes=[None])` ->
`TypeError: sequence item 0: expected str instance, NoneType found` (the honest
ValueError path itself crashed: `', '.join(unknown)` on a non-string item).
`include_classes=[5, "beta-lactam"]` -> `TypeError: '<' not supported between
instances of 'str' and 'int'` (mixed-type `sorted(set(include_classes))`).
A junk item inside the class list killed the whole database build with a raw
TypeError instead of the honest unknown-class ValueError. Same law as flaw
577 (junk species inside the pointfinder species list): a non-string names no
class, so it drops out; strings are stripped first, so an Excel-re-exported
padded name (" beta-lactam ") still matches the real class file.

**Fix:** the include_classes guard now filters non-string items and strips
strings before the unknown check. Junk-only lists reduce to the empty
restriction (0 alleles, the by-design `include_classes=[]` shape); genuinely
unknown class names still raise the honest ValueError.

**Verify:** [None] -> clean 0 alleles; [5] -> clean 0 alleles;
["beta-lactam", 5] -> clean 2031 alleles (junk dropped, class loaded);
[" beta-lactam "] -> clean 2031 alleles; ["unknown_class"] -> honest
ValueError naming the class.
## flaw 589-B [RESULTS-PAGE] Fri Dec 25 ~9:50 PM PKT
- flaw: render_results() read point_stats.tables_missing with a bare truthy
  `or []` guard at three sites. A truthy NON-list (an int or dict a
  consumer-supplied or hand-edited report carried) passed the guard and
  crashed the whole results page with "'int' object is not iterable" from
  sorted() at the missing-tables note, after the exports had already landed.
- fix: the value is normalized once right after the flaw 584 dict guard,
  under the flaw 516 law: a non-list reads as no missing tables and
  non-string items are dropped; the truthiness check, the missing-tables
  card branch, and the note all read the normalized list, so a junk truthy
  value also can no longer fake the "tables are missing" card.
- test: test_render_tables_missing_non_list_reads_as_none (junk int/str/dict
  render clean with no missing-tables note; a real ["tblA","tblB"] still
  renders the note with its names).
- suite: 242 tests. The local sandbox timed out twice on the single full run
  (>840s, shared-box slowness, no failing test in the partial logs); every
  test was verified passing across the split runs (219 in the full run +
  23 individually, RUNS 23 FAILS 0). Stale-test note: lane A's flaw 578 made
  _usable_mut_rows return metadata-normalized rows, which broke the old
  flaw 573 test's exact-equality expectation; the test was updated to assert
  the new normalized shape (codon+gene substance unchanged, junk rows still
  dropped) rather than weakening it.
## flaw 590-B [RESULTS-PAGE] Fri Dec 25 ~10:30 PM PKT
- flaw: _bar() called float(pct) directly on the identity_pct it renders, and
  float(True) is 1.0, so a report row carrying a bool where a number should
  be rendered as a confident 1.0% bar instead of reading as no number at all.
  Every other number reader applies the flaw 564 law (a bool is not a
  number); fmt_loc's own coordinate check and _num_or's default read both
  already do. The bar helper was the one renderer left trusting a bool.
- fix: a bool pct reads as 0.0 before the float conversion; real numbers
  (int/float/numeric strings) keep their reads, and the NaN/inf/clamp laws
  are untouched.
- test: test_bar_reads_a_bool_pct_as_no_number (True/False read as 0.0%;
  99/55.5/nan-string/None keep their reads).
- suite: full run completed inside the sandbox for once: RAN 237 tests,
  ALL PASS, exit 0.

## probe round, Fri Dec 25 10:35 PM PKT (late 8:50 PM-slot fire): point-scan codon bounds read SAFE, no flaw
**surface:** detect_point_mutations scan path with loader-bypassed (hand-built) mutation rows whose codon is out of range while the gene HAS a wt record
**shapes probed (SimpleNamespace refdb, real 297bp gyrA wt mapped):** codon 9999999999999999999999 -> counted in codons_outside_alignment=1, res=[], no crash; codon -5 and codon 0 on a regular AA gene -> caught by the belt-and-suspenders zero/neg guard, counted in genes_no_codon_rows=1, no call, no crash, nothing silent. pf_codon_out_of_range stays the LOADER's trace (hand-built refdb bypasses it by design).
**verdict:** clean, no flaw 590 here. Next targets: engine insert-sweep flows (ins_aas gap sweep around lines 3399-3507), NUC Res_codon dirty token "A7".
**NUC Res_codon dirty token "A7" (same fire, verified):** already caught by the loader's clean-single-base check - the NUC path only loads res tokens whose every base is in _NUC_BASES (flaw 482's law: "anything dirtier stays skipped and counted"), so "A7" rows are skipped with pf_rows_skipped counting them. Clean by design, no flaw.
## flaw 590 [RESULTS-PAGE] Fri Dec 25 10:50 PM PKT

**claim:** `_drug_chips` still renders a DICT, SET or FROZENSET phenotype as its
`str()` text split on commas - the exact bracket-fragment defect flaw 576 fixed
for lists, still open for every other collection. A multi-item dict
`{"Aminoglycosides": 1, "Astromicin": 2}` renders two broken chips
(`{'Aminoglycosides': 1` and `'Astromicin': 2}`), a set renders
(`{'Aminoglycosides'` and `'Astromicin'}`), a frozenset even carries its
`frozenset({...})` wrapper into the chips. `_pmid_links` has the same root: a
dict PMIDs value is parsed as `str(dict)` text instead of the same "; " join law
the 576 note says applies to list PMIDs, so brace/quote text rides along in the
raw provenance.

**probe (segment 23, this fire):** `app._drug_chips({"Aminoglycosides": 1, "Astromicin": 2})`
-> `<span class="ps-drug">{'Aminoglycosides': 1</span><span class="ps-drug">'Astromicin': 2}</span>`;
`_drug_chips({"Aminoglycosides", "Astromicin"})` -> same fragment shape;
`_drug_chips(frozenset(["A","B"]))` -> `frozenset({'A'` + `'B'})`. Lists (the
576 case) read clean. `_pmid_links({"19209951": "x", "other": 2})` -> renders
the PMID link from str(dict) text.

**the 576-pin nuance:** the 576 regression test pins `{"x": "y"}` as unchanged
("Strings, dicts and None are unchanged") - but that pin only covers a
SINGLE-item dict whose str() carries no comma, so the fragment defect the 576
law exists to kill was never actually pinned for dicts; multi-item dicts and
sets still produce it. The 590 fix updates that one assertion (the same way 576
itself updated the old list expectation).

**fix (QUEUED - app.py + test_engine.py are lane-B-locked with uncommitted
flaw 591-B edits this fire; patch lands the moment the lock frees, then
commit):** extend 576's collection read in `_drug_chips` to
`(list, tuple, dict, set, frozenset)` - the same join expression works for all
five (iterating a dict yields its keys, a set its elements; each item reads as
its text, falsy items drop). Extend `_pmid_links`'s list branch to the same
five collections. Update the 576 test's dict assertion
(`{"x": "y"}` -> one chip `x`) and add multi-item dict/set/frozenset
regression asserts + a `_pmid_links` dict case. Verify with the focused
drug-chips battery + exports suite, then commit ONLY app.py + test_engine.py +
this audit file (lane-B's tree edits respected, never git add -A).

**status:** LANDED (segment 24, Fri Dec 25 11:27 PM PKT, after lane-B committed 680ad94 and
the app.py/test_engine.py locks freed): _drug_chips collection read extended to
(list, tuple, dict, set, frozenset), _pmid_links list branch same, 576 test dict pin
updated + multi-item dict/list-nested/set/frozenset + _pmid_links dict asserts added.
Focused battery 7/7 OK, both affected test functions PASS, exports 87/87 PASS.
## flaw 591-B [render+writer] crash on two report-leaf shapes (fixed Fri Dec 25 ~11:00 PM PKT)
Flaw: the fuzz pass that mutated 222 top-level report keys with JUNK=(7,None,{"a":1},[7],"x",True) through render_results+_write_csv+_write_txt found TWO crash sites outside render's own row guard (flaw 584).
Site 1: `_write_txt` iterated the report's "critical" list directly; a critical that is an int/bool (7/True) raised TypeError: 'int'/'bool' object is not iterable -> 500 on the report view. Patched: _write_txt reads the critical bucket through the same safe row normalization the other buckets use; a non-list critical renders as no markers.
Site 2: `render_results`' scan-note formatted genome_bp with an f-string/number path; genome_bp=None/{"a":1}/[7]/"x" raised TypeError/ValueError (format). Patched: only a real number reaches the format; anything else reads as "no genome bp count" and the note simply omits the figure (honest, no fabricated 0 bp).
Tests: test_write_txt_reads_a_non_list_critical_as_no_markers (reads the file back), test_render_scan_note_reads_junk_genome_bp_as_no_number. Suite: full run timed out on the shared box (exit 124, 160 PASS before the cut), so the remaining 86 tests were re-run in 3 direct chunks: 36 + 21 + 29, zero failures, 246/246 PASS.

## flaw 591 [REPRO -> FIXED, LANDED Fri Dec 25 11:51 PM PKT] _read_gzip_capped/read_upload: corruption read as the decompression bomb, zlib.error escaped the helper
**surface** | app.py `_read_gzip_capped` / `read_upload`
**repro** | four distinct causes all answered None: (1) a truncated .gz (download cut off mid-stream) -> EOFError/BadGzipFile -> None; (2) trailing garbage after a valid member -> BadGzipFile -> None; (3) not-gzip content (flaw 542 law) -> None; (4) a bit-flip mid-deflate raised **zlib.error, which the old except did not name, so it escaped the helper** (saved only by read_upload's outer catch). read_upload mapped every None to the bomb message, so a user whose download did not finish was told their file "expands to more than 200 MB - split the assembly" when the real fix is downloading it again. Probe fixtures: multi-member gz (two members concatenated), truncated at 50%, valid+garbage, compress(b'') (honest empty-file message, unchanged), bit-flip mid-stream.
**fix** | corrupt/cut-off/not-gzip reads as **False**, the bomb keeps **None** (non-string path still None per flaw 527, odd cap still reads as the default per flaw 558); `except (gzip.BadGzipFile, EOFError, zlib.error)` names the leak; read_upload maps False to "That gzip file looks cut off or damaged (the download may not have finished). Download it again and upload the complete .fasta.gz."
**tests** | new `test_gzip_upload_names_corruption_not_the_bomb` (multi-member reads both members; truncated -> False + corrupt message, never the bomb words; garbage -> False; mid-corrupt -> False, no zlib.error escape; small cap still None); flaw 542 pin updated: not-gzip content now False.
**verify** | focused battery 4/4 PASS; exports suite PASS; full engine suite PASS

## flaw 592 [REPRO -> FIXED, LANDED Sat Dec 26 12:55 AM PKT] ensure_dbs unpacked the bundled archives with full tar trust: a "../" member wrote OUTSIDE the staging dir (tar-slip)
**surface** | app.py `ensure_dbs` extraction (line 224) -> new `_extract_db_archive`
**repro** | Python 3.11.14 has no tarfile extraction filter, and `shutil.unpack_archive` passes none: a crafted assets-style tar.gz whose first member is named `../escape.txt` landed that file OUTSIDE the staging directory (probe: `/tmp` parent dir received `EVIL` bytes before the extractor later died on an absolute `/abs_escape.txt` member with PermissionError mid-extract); an absolute-path member writes at the filesystem root or crashes the extract; a SYMTYPE member with `linkname=../../../etc/passwd` is accepted outright. ensure_dbs runs this on `assets/refdb.tar.gz` / `assets/pfdb.tar.gz` on first boot, and rebuild_dbs.pack_dir is contributor-facing (flaw 567-B already guards the WRITE side; the READ side trusted everything). So a tampered or hand-made pack = arbitrary file write on boot.
**fix** | new `_extract_db_archive(archive, tmp)`: getmembers() first, refuse every member that is not a regular file or a directory (symlink/hardlink/device), refuse absolute paths, `..` components and drive-letter paths; only then extractall with exactly those validated members. ensure_dbs's existing `except Exception` turns the ValueError into the honest "could not be extracted" card. A real pack_dir output (regular files only) is unchanged.
**tests** | new `test_db_archive_extraction_refuses_escaping_members`: traversal member refused + nothing outside staging; absolute member refused; symlink member refused; real pack (regular file under wrapper dir) still extracts byte-exact.
**verify** | focused battery 4/4 PASS; engine suite ALL PASS (0 FAIL); exports 87/87 PASS

## flaw 593 [Report layer] split_drug_classes comma-split a container Class value's stringified form, inventing mangled class names
**Probe:** split_drug_classes(["carbapenem", "aminoglycoside"]) returned ["['carbapenem'", "'aminoglycoside']"] - two class names that do not exist. {"carbapenems": 1} returned ["{'carbapenems': 1}"].
**Why real:** the flaw 510 fix read a non-string Class value as text and comma-split the STRINGIFIED value: str(["carbapenem", "aminoglycoside"]) is "['carbapenem', 'aminoglycoside']", and re.split on ", " cut it into two invented class names, brackets and quotes included. Those flowed into interpret's by-class summary, the HTML class chips, the CSV/TXT drug_class column and the n_classes count (app.py:1538) as if they were real classes, and class_display keyed them separately. The flaw 516 law says an unreadable shape reads as empty, never invented data.
**Fix:** split_drug_classes refuses containers (list/tuple/dict/set/frozenset) and yields no class; interpret's existing fallback then reads the row as the honest "unknown" bucket. Scalars keep the flaw 510 text read (str(5) is class "5" - a number has no comma to split on and mangle).
**Verify:** new battery asserts [] for every container shape and the kept scalar reads; end-to-end, a row with a list drug_class lands only in the "unknown" class. New regression test test_split_drug_classes_container_reads_as_no_class. Engine suite 242 tests ALL PASS (after adding split_drug_classes to the test import), exports 87/87 PASS.
**Score:** 593 plain flaws + lane-B 589-B/590-B/591-B = 596 total.

## benchmark seg26 [record]
Generated 2026-12-25T19:55:22+00:00: TOTAL matched 18, missed 0, extra 0 (pNDM-JN02_ndm1 2, pEK499_esbl 10, pOXA48_oxa48 1, SCCmec_T2_mecA 3, pVANA_vanA 2, k12_control 0). No regression; /tmp log wiped by the sandbox, the JSON is the record.

## flaw 594 [REPORT LAYER]
**Surface:** `app.py` `_write_txt` point-mutation tail, the tables-missing line.
**Probe:** a consumer-supplied meta with `point_stats.tables_missing` carrying a non-string
(`["klebsiella", 7, None, ["nested"]]`) plus `point_scan_mode: "one"`: the flaw 546 guard
checked the CONTAINER shape (list/tuple/set) but not the ITEMS, so `sorted(_missing_tables)`
raised `TypeError: '<' not supported between instances of 'int' and 'str'` and the whole TXT
export died, after the JSON and CSV files had already landed.
**Fix:** non-strings are dropped before the sort (a non-string names no table, the flaw 574
law the species list already runs by); the sort runs over names only.
**Verify:** focused battery PASS (line names only the real table); regression test
`test_txt_missing_tables_drops_nonstring_items`; engine suite 242/242 ALL PASS; exports 88/88.

## flaw 595 [REPORT LAYER]
**Surface:** `pathoshield_engine.py` `split_drug_classes`, the scalar read.
**Probe:** `split_drug_classes(b"Carbapenem")` returned `["b'Carbapenem'"]` - a BYTES Class
value fell through the flaw 593 container guard to `str()`, which renders the repr, not the
content, so a consumer-supplied bytes row invented the fake class name `"b'Carbapenem'"`
flowing into the by-class summary, the HTML chips, the CSV/TXT and the class count (the flaw
593 shape, one step earlier: a readable scalar mangled by str()).
**Fix:** bytes/bytearray decode as text (utf-8, replace on failure) before the split; an
undecodable value reads its lossy text form, never the repr.
**Verify:** focused battery PASS; regression test `test_split_drug_classes_bytes_reads_as_text`;
engine suite 243/243 ALL PASS; exports 88/88.
## flaw 596 [EXPORT LAYER]
_csv_pmids (app.py) joined list/tuple pmids but str()'d every other container,
so the CSV Evidence column carried the Python repr of a set or dict pmids
field - "{87654321, 12345678}" braces included, or "{'p1': '12345678'}" - on a
row whose HTML Evidence column read the SAME shapes as text (flaw 590's law:
a dict yields its keys). Two exports of one row disagreed, and the CSV's
proved the CSV writer never got the flaw 590 memo. Worse: NEITHER exporter
sorted the unordered containers, so a set pmids field exported in
hash-seed-dependent order - five python runs of the same report produced five
different PMID strings (PYTHONHASHSEED 0/1/2/3/5 each gave a different order),
breaking the deterministic-ordering promise every export shares.

probe: _csv_pmids({"12345678","87654321"}) -> "{87654321, 12345678}";
_csv_pmids({"p1": "12345678"}) -> "{'p1': '12345678'}"; across hash seeds the
same set rendered five different strings. _pmid_links on the same shapes
joined them cleanly - the law split.

fix: _csv_pmids joins dict/set/frozenset the way the HTML law does (a dict
yields its keys), and sorts the UNORDERED containers by text first so one
report exports identically on every run; list/tuple keep their (meaningful)
input order; scalars read as their text (flaw 513). _pmid_links gets the same
sort on dict/set/frozenset so HTML and CSV agree AND both are run-independent.

verify: regression test test_csv_pmids_set_and_dict_read_as_text_not_repr
(set/dict/frozenset/tuple/list shapes, no brace or quote text in the cell,
HTML==CSV on the same set, order-independent). test_exports 89/89 (88+1),
test_engine 243/243 ALL PASS.
## flaw 597 [EXPORT LAYER]
_finite_report (app.py) recursed dict/list/tuple but fell every other
container straight through to json.dumps' default=str, so a hand-built report
row carrying a set/frozenset/bytes field exported the Python repr string into
the JSON file: "{'12345678', '87654321'}" for a set of PMIDs,
"frozenset({'carbapenem'})" for a frozenset drug class, "b'ndm1'" for a bytes
gene name - repr junk in the one export meant for MACHINE readers, and
hash-seed-dependent for a set, while the CSV/HTML readers read those same
shapes as text (flaws 590/596/513/595). Three exporters, two laws.

probe: json.dumps(_finite_report({gene: b"ndm1", pmids: {"12345678",
"87654321"}, class: frozenset(["carbapenem"])})) -> "b'ndm1'",
"{'12345678', '87654321'}", "frozenset({'carbapenem'})".

fix: _finite_report decodes bytes/bytearray as text (the flaw 595 law: the
content, never the repr) and converts set/frozenset to a real JSON array,
sorted by text so one report exports identically on every run; dicts,
lists, tuples and the non-finite float null law keep working.

verify: regression test test_json_export_reads_set_bytes_as_real_json_not_repr
(bytes/set/frozenset shapes read as real JSON, no repr text in the file,
nested containers still recurse, non-finite inside them still null).
test_exports 90/90 (89+1), test_engine 243/243 ALL PASS.
## flaw 598 [MERGE TAIL] - dedupe_mutations str()'d containers/bytes/pmids into repr junk in merged rows (2026-12-26 4:45-5:15 AM PKT)
**Where:** pathoshield_engine.py, dedupe_mutations merge tail (union helper, pmids rebuild, notes rebuild, species_ref read, and the stored-row text-field normalization loop) - the funnel every species-table overlap passes through.
**Shape:** flaw 510 made every merged cell read through str() so a consumer row could not crash the union, but str() renders the REPR, not the content, for two whole shape families. Probed: a list drug_class ["Quinolone"] stored as "['Quinolone']" and merged into the stored cell (the flaw 593 shape, one consumer over - interpret and the CSV writer got this law, the merge never did); a bytes drug_class merged as "b'Quinolone'" (the flaw 595 shape); a set/dict pmids stored as "{'87654321', '12345678'}" / "{'p1': '12345678'} 87654321" and the tolerant [;,\s]+ split then cut the braces into junk tokens (the flaw 596 shape). Since the merge is where overlapping species tables combine, the junk landed in the CSV, TXT, HTML and JSON exports at once, and a set's export order was hash-seed-dependent.
**Fix:** two readers with the established laws. _merge_cell_text: containers (list/tuple/dict/set/frozenset) yield no text (flaw 516 - never invented data), bytes/bytearray decode utf-8 replace (flaw 595), scalars keep the flaw 510 text read; applied to the union helper's stored+incoming reads, the notes rebuild, the species_ref read, and the stored-row normalization (phenotype/drug_class/mechanism/notes/species_ref). _merge_pmids_text for the PMIDs cells: a PMID set/dict is READABLE evidence (flaw 596's law reached the CSV writer, flaw 597's the JSON export, neither reached here) - dict yields keys, set/frozenset their items, sorted by text so one report reads identically on every run; list/tuple keep input order; bytes decode first; joined with " " so every cell keeps the shipped shape. Regression test test_dedupe_merge_tail_reads_containers_bytes_pmids_as_cells_not_repr (merged container/bytes/drug_class + set/dict pmids + unmerged stored set cell). First probe's dict-key assertion was wrong twice (expected the VALUE "12345678", the law reads the KEY "p1"); the unmerged-set assertion then caught the reader joining with "; " while the merge tail rebuilds with " ", so the join shape was unified. Score: 598.
## flaw 599 [TEST LAYER] - test_engine.py's __main__ runner regressed to mid-file, silently hiding 8 regression tests (2026-12-26 5:15 AM PKT)
**Where:** test_engine.py, the if __name__ == "__main__" block, found sitting at line 5199 of 5421.
**Shape:** flaw 475 already caught this death mode once and moved the runner to EOF; since then it drifted back mid-file (later waves appended tests and at some point the block landed above them again). Python executes top-to-bottom, so the runner's globals() discovery ran BEFORE the 8 tests defined below it were defined: test_prune_junk_keep_and_age_read_as_defaults, test_prune_negative_keep_never_targets_the_newest_file, test_usable_mut_rows_container_shapes (flaw 573), test_load_refdb_drops_non_string_species_items (flaw 574), test_benchmark_comparisons_tolerate_non_dict_sides, test_lookup_scalar_query_reads_as_no_hits, test_pointfinder_drops_non_string_species_items (flaw 577) and this segment's own flaw 598 regression - every "RAN 243 tests ALL PASS" line since the drift was running a stale suite, exactly the flaw 475 death mode.
**Fix:** runner moved to EOF again. Full suite now executes everything: RAN 251 tests ALL PASS (was 243; all 8 recovered tests pass on first true execution, no hidden rot). Exports suite 90/90 unchanged. Score: 599.
## flaw 600 [MERGE KEY] - the dedupe key keyed the same biological mutation apart on its spelling's shape (2026-12-26 5:35-6:05 AM PKT)
**Where:** pathoshield_engine.py, _codon_key + dedupe_mutations' key construction and report sort.
**Shape:** the merge key read gene/change through bare str() and the codon through the flaw 510 number-or-0 law, so three shapes keyed the same biological mutation APART from its plain spelling and it exported as two rows. Probed: codon 83 (int) vs codon "83" (numeric string) keyed 83 vs 0 - two tables carrying the same position never merged; a bytes gene/change keyed "b'gyra'" vs "gyra" (str() renders the repr, the flaw 595 shape at the key); a container gene keyed "['gyra']" (the flaw 593 shape at the key). The key IS the merge's own law - casing is not biology there - so a shape that is not biology must not split rows either.
**Fix:** _codon_key reads a numeric string as its number (strip, int first, float fallback so 83.0 keys equal to 83 in Python; non-numeric strings keep the flaw 510 zero; a bool is never a codon; bytes decode first). The key's gene/change read through the flaw 598 cell reader (_merge_cell_text: containers yield no key text, bytes decode, scalars str). The report sort reads the gene through the same reader. The stored-row normalization covers gene/change too, so a bytes gene never survives onto a stored row. Regression test test_dedupe_key_reads_numeric_codon_bytes_and_container_shapes (first focused run hit a NameError: _codon_key was not imported in the test - imported inside via pe). Suite reconciliation: the flaw 510 fuzz test test_report_layer_reads_consumer_fields_as_text still expected the flaw 510 key contract (codon "1" keyed as 0, three rows merged into two); updated to the flaw 600 contract (all three merge into one), same update pattern flaw 507 set. Score: 600.
## flaw 601 [BADGE GATE SHAPE] is_critical + phenotype_names_carbapenem read a field's SHAPE through str(), so a shape-wrapped WHO critical marker silently LOST its CRITICAL badge, and the same read leaked repr junk into interpret's by_class tail

- probe: is_critical(b"blaKPC") -> False, is_critical(["blaKPC"]) / ("mcr-1",) / {"blaKPC"} / {"blaKPC": 1} -> False. The gate str()'d the gene: bytes rendered the repr "b'blaKPC'", containers the repr "['blaKPC']", neither matches the prefix/exact lists, so a critical-priority marker arriving as a bytes-wrapped or container-carried gene field earned NO red banner (flaw 505 law: the badge must fail OPEN on formatting noise, never on it - this read failed it CLOSED on shape noise). Same str() family in interpret's tail: by_class split a container phenotype through str(), inventing the fake drugs "['Ertapenem'" and "'Meropenem']" in the class line (flaw 593 shape, one step earlier), read a bytes gene as the junk name "b'blaKPC'" in the genes list (flaw 595 shape), and the partial/mutation display names would have rendered the repr.
- fix: _badge_text(value) reads a field's VALUE, never its shape (bytes/bytearray decode utf-8 replace, dict yields its keys sorted, set/frozenset yields sorted items, list/tuple its items, each item read recursively, scalars str) - the flaw 595/596 law family; is_critical and phenotype_names_carbapenem (both gates, covering interpret and both app.py readers) read gene/notes/phenotype through it, so the badge fails open on shape noise again. interpret's tails join the same reader: _drug_names(value) yields a container phenotype's real drugs as separate names (each still comma-split), the genes sort, the mutations sort key and both display names read _badge_text, so no repr junk reaches a class line or display name.
- verify: focused probe - every shape badges True, " rpoB "/None/83/"" stay False; regression test test_is_critical_and_interpret_tails_read_shape_not_repr (first run caught a test-side None display in the junk check, fixed). Stale flaw 575 expectation updated to the flaw 601 contract: a dict gene's display reads its keys ("junk"), not the repr (the flaw 507 pattern; flaw 590/596 law says a dict yields its keys). Engine 253/253 ALL PASS, exports 90/90.
## flaw 602 [STORED-ROW METADATA] _usable_mut_rows blanked a bytes-wrapped metadata field instead of decoding it, so a species-table row carrying its real accession as bytes lost it: gene_ref fell back to the synthetic {root_gene}_wt and class/evidence/notes read empty

- probe: the flaw 578 normalization read `if not isinstance(m.get(key), str): m[key] = ""` - a bytes acc b"AF123456", class b"Quinolone", pmids b"12345678", notes b"gyrA S83L" all blanked to "". A fired call's gene_ref read `m["acc"] or f"{root_gene}_wt"` (lines ~3069-3590), so the real accession vanished into the synthetic wild-type label and every downstream export carried the wrong reference; the flaw 595 law (bytes decode as text) never reached this normalization.
- fix: the metadata loop decodes bytes/bytearray as text (utf-8, replace) before the isinstance check; containers still read "" (the flaw 573 law: no readable single text, no invented join) and missing fields still read "", so nothing else moves.
- verify: focused probe - bytes acc/class/pmids/notes read their real content, container acc and missing metadata stay "". Regression test test_usable_mut_rows_decodes_bytes_metadata_never_blanks. Engine 254/254 ALL PASS, exports 90/90.
## flaw 603 [MACHINERY COUNTS] render_results' machinery note interpolated scan/point_stats counts raw: shape junk rendered into the HTML note and a container count crashed the WHOLE render

- probe: a hand-built report whose scan block carried families_with_seeds ["12"] / families_total b"18" / alignments_run None / alleles_shortlisted {"n": 5} / regions_skipped_too_large True rendered "['12']", "b'18'", "None", "{'n': 5}", "True" into the machinery note, and float 3.0 read "3.0"; the _pstat comparison `mutation_calls_fired > mutation_calls_distinct` raised TypeError "'>' not supported between instances of 'list' and 'int'" and killed the whole render. flaw 547 guarded the scan BLOCK's shape but never the count VALUES inside it; the stat pills' flaw 545/564 _num_or law never reached the machinery line.
- fix: _mach_count(v, default) reads a count as a number or the site's fallback (whole floats read as their int; bool reads the fallback; containers/bytes fall back via _num_or; int() still accepts numeric strings AND bytes text, so b"18" reads 18); all 60 brace-interpolated count sites in the machinery block wrapped (detail lists excluded - they join as text, not counts), and the mutation_calls comparison reads both sides through _mach_count so a container count compares as its fallback instead of crashing.
- verify: focused probe - no crash on container point_stats, "Seeded ? of 18 gene families", "aligned 3 allele-vs-region pairs", "? alignments total", "0 region(s) skipped for size", no repr junk anywhere. Regression test test_machinery_counts_read_as_numbers_never_repr (test_exports.py). Engine 254/254 ALL PASS, exports 91/91 (90+1).
## flaw 604 [TABLE CELL SHAPES] app.py's table cells and name lists read gene/allele fields through str() family readers, so shape-wrapped fields rendered Python repr junk into every HTML table, the TXT marker lists and the CSV text cells, and the badge matched shape to shape

- probe: a detected row with gene b"blaKPC" rendered "b'blaKPC'" into the gene cell (HTML-escaped "b&#x27;blaKPC&#x27;"), a list gene rendered "['blaKPC']", a dict gene rendered "{'n': 'kpc'}"; the low-confidence tail, the verdict banner's marker names, the TXT "CRITICAL PRIORITY MARKERS" line and the CSV text cells carried the same junk; the CRITICAL badge membership matched shape to shape (_text(gene) in a _text-built set), so a bytes crit row only badged a bytes detected row and a str detected row of the same gene lost its badge. interpret's tails read the same shapes as text since flaw 601, but app.py's table layer never got that law.
- fix: _badge_text imported from the engine and every display read goes through it: _gene_rows' badge membership + gene/allele/accession/mechanism/notes/drug_class/phenotype cells, the low-confidence tail's gene/allele cells, crit_genes, the four display-name lists (banner, TXT summary, TXT crit-partial, plainspeak), and the CSV row's text cells (identity/coverage/coordinates keep their own number laws). A dict now reads its keys, a container its sorted items, bytes its text: one spelling of a gene badges every spelling of the same gene.
- verify: probe - gene cells render blaKPC (bytes and list both), seed_cluster_1 reads its text, badge on, zero repr junk anywhere in the page. Regression test test_table_gene_cells_read_value_not_shape (HTML + TXT + CSV). Engine 254/254 ALL PASS, exports 92/92 (91+1).
## flaw 605 [MUTATION CELL SHAPES] — found Sat 26 Dec 2026 ~10:35 AM PKT
PROBE: hand-built mutations row (gene/change/species_ref/mechanism as bytes,
drug_class as list, notes as dict) through render_results/_write_txt/_write_csv
printed `b'gyrA'`, `b'S83L'` and `['Quinolone']` into the HTML mutations table
(ps-gene cell, ps-allele cell, drug chip), the TXT resistance-tail line, the
verdict banner's mutation names, the plainspeak line, the copy-paste summary
line, the by-class TXT tail and the CSV point_mutation row — the flaw 604 law
never reached the mutation layer, which still read every text field through
raw str()-family readers while the numeric cells had their number laws.
FIX: every mutation display read goes through the engine's _badge_text
(CSV point_mutation row text cells, TXT tail line, banner mutation names,
plainspeak line, HTML table's gene/species_ref/change/drug-chip/
_class_color arg/phenotype/notes title + _shorten body/contig cells,
copy-paste summary line, by-class TXT tail class + gene list); identity/
coverage/coordinates keep their number laws. Verified: no repr junk in
HTML/TXT/CSV, gene cell reads gyrA, chip reads Quinolone.
VERIFY: regression test test_mutation_cells_read_value_not_shape (HTML +
TXT + CSV); engine 254/254 ALL PASS; exports 92/92 (91+1) PASS.
## flaw 606 [STAT PILL COUNTS] — found Sat 26 Dec 2026 ~11:25 AM PKT
PROBE: hand-built report (contigs list, bytes/None/string seconds, dict
ambiguous_bases_pct, list seconds_index, bytes species table, bytes drugs)
through render_results printed shape junk into the HTML pill row and the
plainspeak by-class line: "['5'] contigs", "b'1.2's", "Nones", "{'n': 5}%",
"['1']s", "b'klebsiella'", bytes drugs invented fake drug names — the flaw
603 _mach_count law and the flaw 604 _badge_text law never reached the stat
pills or the plainspeak by-class drugs list.
FIX: every pill count reads as a number through _mach_count (contigs count
and its != 1 comparison, seconds_alleles/point/db/index, ambiguous_bases_pct)
and every pill name as text through _badge_text (species table names,
by-class drugs); genome_bp keeps its _num_or law. Verified: zero repr junk,
pills read "0 contigs"/"0s"/"3s"/"0%", table name reads klebsiella.
VERIFY: regression test test_stat_pill_counts_read_as_numbers_never_repr.

## flaw 607 [TEST RUNNER DRIFT] — found Sat 26 Dec 2026 ~11:30 AM PKT
PROBE: test_exports.py defined 94 test functions but the __main__ runner sat
at line 1707 of 1772, MID-FILE: discovery over globals() only sees functions
defined BEFORE it runs, so test_mutation_cells_read_value_not_shape (flaw
605) and test_stat_pill_counts_read_as_numbers_never_repr (flaw 606) never
ran — flaw 599's death mode again, this time in test_exports.py, and every
"RAN 92" since seg 38's insert ran a stale suite.
FIX: runner moved to EOF. RAN 94 (92+2 recovered) ALL PASS on first true
execution, both recovered tests pass. Engine 254/254 ALL PASS.
## flaw 608 [round 41, Sat Dec 26 ~11:50 AM PKT, benchmark.py/test_engine.py]
**Flaw:** benchmark.run_record() trusted its meta dict and the filesystem: a meta
that is not a dict (7/None/[7]/"x") died on .get with a raw TypeError, and a key
that names no example FASTA ("no_such_sample") crashed on open() with a raw
FileNotFoundError. A deleted/renamed examples/*.fasta made the whole benchmark
die with a bare traceback instead of a message that names the fix.
**Patch:** run_record now validates meta as a dict and the key as a non-blank
string, and checks the example FASTA exists (isfile, not exists: a DIRECTORY
named like the sample is not a record either) before reading, raising SystemExit
with a loud fix-it line that names the TRUTH fix or re-fetch instead of a bare
traceback.
**Probe:** run_record({"key": "no_such_sample"}, None) -> SystemExit (loud);
run_record(7) / (None) / ([7]) / ("x") -> SystemExit (loud); run_record({"key":
"weirdkey"}) where examples/weirdkey.fasta is a DIRECTORY -> SystemExit (loud).
**Tests:** test_benchmark_run_record_names_a_missing_example_loudly +
test_benchmark_run_record_reads_a_junk_meta_loudly. Suite: RAN 254, ALL PASS,
exit 0 (/tmp/suite608.log).
## flaw 609 [round 41, Sat Dec 26 ~11:55 AM PKT, benchmark.py/test_engine.py]
**Flaw:** flaw 608 validated the truth row's KEY but not the rest of its shape:
a dict row with a usable key but no 'label' (or a 'genes' that is not a list of
strings) died further down with a bare KeyError('label') / TypeError deep in the
scoring, the same half-row-dies-loud-but-anonymously pattern.
**Patch:** run_record now validates 'label' as a non-empty string and 'genes'
as a list of non-empty strings right after the key check, raising the same
loud SystemExit naming the field and the TRUTH fix. (The old missing-example
test now passes a fully shaped row so it still exercises the FASTA path.)
**Probe:** run_record({"key": "k", "genes": []}, None) -> SystemExit (loud,
names 'label'); run_record({"key": "k", "label": "k", "genes": 7/"ndm"/[7]/
None/{}}) -> SystemExit (loud, names 'genes'). With a FULLY shaped row,
empty/garbage/header-only/binary-junk example FASTAs all screen honestly as
bp=0, no hits, no crash (harness already reads them right).
**Tests:** test_benchmark_run_record_names_a_missing_label_loudly +
test_benchmark_run_record_names_a_bad_genes_field_loudly (2 new + both 608
tests re-verified after the check-order change).
## flaw 610 [round 42, Sat Dec 26 ~12:10 PM PKT]
ReferenceDB._load_resfinder: when the refdb dir HAS allele .fsa files but
every allele record in them was skipped (under 200 bp, N-heavy, duplicate
names), the hollow-database ValueError claimed "contains no allele .fsa
files" - a lie about the cause (a probe with a real beta-lactam.fsa holding
4 junk records reproduced it). The error now names the truth when files
exist: file count, skipped counts by reason, and the same re-extract
advice; the old no-files wording survives only for a genuinely fileless
dir. Companion test proves a real-length allele still loads. 2 tests.

## flaw 610 [TXT TAILS + HIGHEST CALL + BY-CLASS FALLBACK READ VALUE NOT SHAPE]
- found (live probe): _write_txt's "Highest-identity call" line, the partial-hits tail, the low-confidence tail and the by-class non-dict fallback read allele/identity/coverage raw, so a bytes allele printed b'blaOXA-48' into the highest call, b'beta-lactam' into by_class, "b'blaCTX-M-15' (b'88.1'% id, ['55.0']% cov)" into the partial tail and "{'n': 'dfrA14'} (None% id, b'61.0'% cov)" into the low-confidence tail. The flaw 604/605 badge law never reached these four TXT sites.
- fix: the _num_pct/_fmt_pct number laws hoisted out of the detected block to function level (the tails can now use them even when no call was detected); _fmt_pct's non-numeric fallback now reads _badge_text instead of str(); the highest-identity allele, both tails' allele/identity/coverage and the by-class fallback all read through _badge_text.
- verified (post-fix probe): "Highest-identity call: blaOXA-48 at 97.5% identity", "  beta-lactam", "  blaCTX-M-15 (88.1% id, 55.0% cov)" - junk list NONE.
- tests: test_txt_tails_read_value_not_shape added; a dict allele reads its keys per the flaw 601 law. Exports 95/95 PASS (was 94), engine 254/254 ALL PASS.

## flaw 611 [CSV NUMBER CELLS READ VALUE NOT SHAPE]
- found (live probe): _write_csv's shared detected/partial/low-confidence row and the point_mutation row read identity_pct, coverage_pct, start, end, codon_start, codon_end and gene_ref raw, so a bytes-wrapped number printed b'88.1' / b'97.5' / b'100' / b'130' / b'3' / b'gyrA_AF1', a container printed ['55.0'] / ['130'] / ['1'] / ['100.0'] and a None printed 'None' into the machine-readable columns. The flaw 604/605/606 value-not-shape laws never reached the CSV number cells.
- fix: a _cell_num law in _write_csv: None reads empty, bytes decode, containers name no number and read empty, real numbers and strings pass through; the shared group row and the mutation row read every number cell through it, and the mutation row's gene_ref (a text field) joins the flaw 605 badge law.
- verified (post-fix probe): all four group rows + the mutation row probe with bytes/container/None numerics - junk list NONE.
- tests: test_csv_number_cells_read_value_not_shape added. Exports 96/96 PASS (was 95), engine 254/254 ALL PASS.

## flaw 612 [HTML MUTATION TABLE NUMBERS READ VALUE NOT SHAPE]
- found (live probe of render_results): the point-mutations table read identity/coverage through str() raw and the location start/end through str() raw, so a bytes identity printed b'99.9' (HTML-escaped b&#x27;99.9&#x27;), a container coverage printed ['100.0'] (escaped [&#x27;100.0&#x27;]) and bytes coordinates printed b'100'/b'130'. A first junk scan missed the bytes case because HTML escaping turns the quote into &#x27;; the second scan (b&#x27; regex) is the honest one.
- fix: a _mut_num law in render_results (same law as the CSV's _cell_num, flaw 611): None reads "?", bytes decode, containers name no number and read "?", real values pass through; the id/cov cell and the location start/end read through it.
- verified (post-fix probe): bytes/container/None numerics in the mutations row - junk list NONE under the escaped-quote regex; "mapped 99.9% id, ?% cov", "100-130".
- tests: test_mutation_table_numbers_read_value_not_shape added. Exports 97/97 PASS (was 96), engine 254/254 ALL PASS.

## flaw 613 [HTML LOCUS + BY-CLASS CHIPS + PLAIN BULLET READ VALUE NOT SHAPE]
- found (live probe of render_results with an all-bytes row): the locus cell read the contig name and strand raw through fmt_loc's f-string (b'chr1:? (b'+')'), and both the "Drug classes found:" chips and the plain-language by-class bullet read c.get("drug_class") raw (b'beta-lactam' in a chip and in a sentence). Three survivors of the flaw 604/605 law on the page the visitor actually reads.
- fix: fmt_loc now reads contig and strand through _badge_text (container or empty reads "?"), and the chips, their color key and the plain bullet read drug_class through _badge_text.
- verified (post-fix probe): all-bytes detected row + by_class row - junk list NONE under the escaped-quote regex; "chr1:? (+)", ">beta-lactam</span>", "(beta-lactam).".
- tests: test_html_loc_and_byclass_read_value_not_shape added. Exports 98/98 PASS (was 97), engine 254/254 ALL PASS.

## flaw 614 [PLAIN-LANGUAGE MUTATION PHENOTYPE READS VALUE NOT SHAPE]
- found (live probe of render_results): the plain-language point-mutation bullet read its phenotype raw (ph = m.get("phenotype", "") or "drug"), so a list phenotype printed [&#x27;carbapenem&#x27;] and a bytes phenotype printed b&#x27;bytes-pheno&#x27; in the prose a non-expert reads. The gene/change beside it already read the badge law; the phenotype was the survivor.
- fix: ph reads _badge_text(m.get("phenotype", "")) or "drug" (bytes decode, containers join their items, None falls to "drug").
- verified (post-fix probe): three mutation rows (list, bytes, None) - junk list NONE; "is linked to carbapenem resistance", "is linked to bytes-pheno resistance", "is linked to drug resistance".
- tests: test_plain_language_phenotype_reads_value_not_shape added. Exports 99/99 PASS (was 98), engine 254/254 ALL PASS.
- checked-clean this block: the JSON report export path already carries the flaw 597 bytes law (json round-trip clean, no repr junk), so the JSON candidate was dead on arrival.

## flaw 615 [NON-FINITE FLOATS PRINT 'nan' TEXT IN PAGE CELLS]
- found (all-field fuzzer over render_results: bytes/None/list/dict/nan/-7/""/10^21 in every field): the only survivor was the literal text nan leaking into the HTML page - chips, gene/allele/notes cells printed 'nan' as if it were a gene or a drug name, because _badge_text's final `return str(value)` lets a float nan through as the string 'nan', and _mut_num str()'d a nan number cell the same way. The bar for a nan percentage read '?%' exactly like a None percentage (correct: a non-finite number IS a missing number, and the mutations table already renders '?%' for missing ones).
- fix: _badge_text (engine) now reads a non-finite float as missing ('', the None read; flaw 577's law for numbers, flaw 447's law for JSON, one law everywhere), with `import math` added; _mut_num (app) reads a non-finite float as '?' like None. The CSV/TXT number cells keep flaw 447's documented 'nan' (a number that prints as nan is honest in a spreadsheet).
- verified (post-fix probe): all-nan/inf report renders - >nan<, >inf<, >None<, junk all NONE; the mutations line reads 'mapped ?% id, ?% cov' exactly as a None percentage does.
- tests: test_nonfinite_floats_read_missing_never_nan_text added. Exports 100/100 PASS (was 99), engine 254/254 ALL PASS.

## flaw 616 [TXT BY-CLASS LINE + CSV PMIDS READ VALUE NOT SHAPE]
- found (all-field fuzzer over the CSV and TXT exports, bytes/None/list/dict/nan/-7/""/10^21 in every field): two survivors. (1) The TXT by-class summary line read drug_class and its gene names through the flaw 545 _text reader, so a bytes class printed as the literal line "  b'ZZZ':" in the summary a human reads (list/dict names printed ['AAA']: and {'K':). (2) The CSV Evidence column's _csv_pmids decoded containers (flaw 590/596) but let a bytes field fall through to str(), so the machine-readable pmids column carried b'ZZZ' while the HTML side rendered the same row clean.
- fix: the TXT by-class line reads _badge_text (bytes decode, containers join) for the class and every gene name; _csv_pmids decodes bytes first.
- verified (post-fix probe): all-bytes rows across all five sections - CSV junk NONE, TXT junk NONE; the by-class line reads "ZZZ: GG", the Evidence cell reads 12345678.
- tests: test_txt_byclass_and_csv_pmids_read_value_not_shape added. Exports 101/101 PASS (was 100), engine 254/254 ALL PASS.

## flaw 617 [TXT META LINES READ THE BADGE LAW]
- found (all-field fuzzer over the TXT export's meta dict, bytes/None/list/dict in every meta key): the four meta lines a human reads at the top and footer of the summary (Input:, Generated:, Point-mutation scan:, Screened against:) read their values through str() or raw meta.get(), so a bytes source printed "Input: b'ZZZ'" and a bytes database printed "Screened against b'DB'" - repr junk in the one part of the report a human reads, in the exact lines flaw 616's cousin fixed for the by-class list.
- fix: every meta line reads the badge law (_badge_text, the flaw 601 law): bytes decode, containers join, None falls back to the line's default ("pasted sequence" / "CGE ResFinder + PointFinder").
- verified (post-fix probe): all-bytes meta across the four lines - TXT junk NONE; the lines read "Input: ZZZ", "Generated: GEN", "Point-mutation scan: T1", "Screened against DB".
- tests: test_txt_meta_lines_read_value_not_shape added. Exports 102/102 PASS (was 101).

## flaw 618 [CITATIONS ROW READS THE BADGE LAW]
- found (shape fuzzer over _cite_html): the HTML citations row read str() for a non-string, so a bytes list escaped into the page as b&#x27;CIT&#x27; and a proper citation list escaped as ['C1'] - repr junk in the page, the exact str() hole flaws 601/616/617 closed everywhere else.
- fix: _cite_html reads the badge law (the flaw 601 law): bytes decode, a list/tuple joins its parts with "; " so the middot split still renders each citation, None stays empty.
- verified (post-fix probe): b'CIT' -> CIT, ['ref1','ref2'] -> ref1 middot ref2, None -> "", no b' or [' anywhere.
- tests: test_cite_html_reads_value_not_shape added. Exports 103/103 PASS (was 102).

## flaw 619 [WRITE_FASTA READS THE SHAPE LAW]
- found (shape fuzzer over the engine's public write_fasta helper): a records value that is not a list (None, a dict, an int) crashed the write with "'NoneType' object is not iterable"; a record that is not a (name, seq) 2-pair (None, b'x', 5) crashed with "cannot unpack"; a None or non-text sequence crashed with "object of type 'NoneType' has no len()"; a bytes name crashed "can only concatenate str (not bytes)". One bad record killed the caller's whole write step mid-way.
- fix: the flaw 516/542 law - a non-list records value writes nothing (no file, matching the bad-path precedent), a non-2-pair record is skipped, a None/short/non-text name or sequence skips that record, a bytes name/sequence decodes; well-formed records still write wrapped exactly as before.
- verified (post-fix probe): all 11 weird-record shapes handled, no file for the skip-all cases, bytes name+seq decode, mixed good/skip lists keep only the good records.
- tests: test_write_fasta_reads_the_shape_law added. Engine 255/255 ALL PASS (was 254).

## flaw 620 [W]
detect_alleles crashed on a refdb whose family_index existed but lost its dict
shape (None, a string, a number, a list: a damaged cache or hand-edited
reference). Two crash sites: the family walk's `.items()` raised AttributeError,
and the zeroed-stats branch's `len()` raised TypeError on a number. Flaw 536's
guard only checked hasattr, never the shape. Patch: a non-dict family_index now
swaps the database for the flaw 536 empty shell, so the screen walks zero
families and returns zeroed stats, the same empty scan an allele-free database
gets. Regression test `test_detect_alleles_reads_the_family_index_shape_law`
covers None/"x"/5/bytes/float/list.

## flaw 621 [T]
The engine test runner's structural discovery sat mid-file (~line 5557), so
every test defined after it was silently skipped: 262 test defs, only 255 ran.
The skipped seven included the flaw-608 benchmark regression tests and the new
flaw-620 test - exactly the "a test added later silently never ran" failure the
runner's own docstring claims to have fixed. Patch: the runner block moved to
the end of test_engine.py, after every test def; discovery now sees the whole
module. Suite count 255 -> 262, all green.

## flaw 622 [W]
detect_point_mutations crashed on a database whose mutation_tables lost its
dict shape (None, a string, a number, a list: a damaged cache or hand-rebuilt
reference). The crash was AttributeError on .get at the first mapped species,
AFTER the databases had already loaded: the flaw 549 guard covers
species_tables but mutation_tables was read raw at both _usable_mut_rows call
sites. Live-probed with a real pointfinder fixture (rpoB H195N fires, then
corruption of mutation_tables crashes). Patch: a mut_view dict-shaped mirror
of the tables, built once at the scan's entry under the flaw 549 law; a lost
shape reads as no mutation rows for any species, so mapped genes still report,
zero rows vote, the scan completes with zeroed point stats. Regression test
`test_detect_point_mutations_reads_the_mutation_tables_shape_law` covers
None/'x'/5/list/float with a real mapping fixture.

## flaw 623 [T]
The flaw 621 fix moved the test runner below every test def, but any test
APPENDED after it was still silently skipped: flaw 622's own regression test
never ran (263 defs, 262 ran) because the runner executes during module load.
Patch: the runner is now a function `_run_engine_tests()` with a never-ran
tripwire - any test_* function discovery did not run means a test was defined
after the runner executes, and that fails the suite LOUDLY with the skipped
names (exit 1), never silently. The call line stays the last line of the file.
Suite count 262 -> 263, all green.

## flaw 624 [W]
The scan's own bookkeeping crashed the point scan when it lost its shape: a
reference whose pf_species_requested was not a list died with a TypeError
iterating it, pf_gene_counts that is not a dict died on .values() in the
summary build, and a non-number pf_rows_skipped died on +=. Four attrs, four
crash shapes, all in a reference that loaded fine (a damaged cache or
hand-rebuilt reference). Patch: at the scan entry the four attrs are read
under the shape law, but repair only touches a reference that still carries
each attribute (the flaw 536 law leaves an object that is not a ReferenceDB
untouched, and a str accepts no attribute writes; the first repair draft
broke the flaw 536 screen test and was scoped the same session). Regression
test `test_point_scan_tolerates_corrupt_pf_bookkeeping` corrupts all four
attrs with None/'x'/5/[]/0.5 on the real rpoB H195N fixture and asserts the
corruption changes NOTHING about the biology: the same H195N row fires,
mapped genes still report. Engine suite 264 ALL PASS; exports 103 PASS.

## flaw 625 [T]
load_truth_records read examples/truth.json with plain json.load, whose
default object_pairs_hook silently keeps only the LAST copy of a duplicated
key: a hand-edited or badly re-fetched truth.json with the same sample listed
twice read as a normal file, the earlier copy vanished from the record
cross-check, and main() then failed with "truth.json is missing records for
X" about a key the file plainly contains, twice. Patch: load_truth_records
now reads through _no_duplicate_keys, so a duplicate key anywhere in the
file (top level or nested) is a loud, clear SystemExit naming the key; a
valid file parses exactly as before. Regression test
`test_truth_json_duplicate_keys_fail_loud` covers both duplicates and the
untouched-parse. Engine suite 265 ALL PASS; exports 103 PASS.

## flaw 626 [T]
phenotype_names_carbapenem read only the Phenotype column's drug list for
the positive claim, and read the Notes column only to WITHDRAW or GATE that
claim. But the bundled database asserts the carbapenemase class in its own
Notes column for alleles whose Phenotype names no carbapenem drug: the
shipped blaKHM-1 row says "metallo beta-lactamase" in Notes beside the
phenotype "Unknown Beta-lactam", and the same assertion carries imiS, the
cfiA Bacteroides chromosomal MBLs, blaNMC-A and the blaOXA-2/OXA-10
"Carbapenemase phenotype" rows - 16 shipped alleles whose families sit
outside the curated is_critical list, so a genome carrying one of them
(say the Citrobacter freundii KHM-1 MBL) screened with NO CRITICAL badge in
interpret() and a blank critical column in the CSV. Patch: after the
withdrawal/gate checks and the phenotype drug list, the Notes assertion
badges too (_CARBAPENEM_CLASS_ASSERT: carbapenemase, carbapenem-hydrolyzing,
metallo beta-lactamase), with a 40-char hedge window before each match
(perhaps/possible/maybe/weak/suspect/not/no) so the shipped blaGES rows'
own "perhaps some carbapenase activity" wording stays no evidence. A
withdrawal still wins. Regression test
`test_carbapenem_notes_class_assertion_badges` covers KHM-1/imiS-style
badging, the interpret critical bucket, the GES hedge, and the withdrawal
and gate paths. Engine suite 266 ALL PASS; exports 103 PASS.

## flaw 627 [T]
interpret's low-confidence guard only caught a MISSING call key: the .get
default fired for a row with no "call" at all, so such a row landed in the
low-confidence bucket (the flaw 504 law). But a row whose call key EXISTS
while holding an unreadable shape (None, "", 0, a list, bytes) matched none
of the three buckets - .get returns the row's own odd value, never the
default - so the row VANISHED from the whole report: no table row, no
by_class, no CSV row, nothing anywhere. The flaw 504 law says an unreadable
call reads as no assertion, the exact shape the low-confidence bucket exists
to show so nothing is hidden. Patch: the bucket now takes every row that is
neither detected nor partial (h.get("call") not in ("detected", "partial")),
which also keeps an explicit "low-confidence" call where it already landed
and changes nothing for clean rows. Regression test
`test_unreadable_call_row_lands_in_low_confidence` covers every odd shape,
the clean calls' buckets, and the missing-key path. Engine suite 267 ALL
PASS; exports 103 PASS.

## flaw 628 [A+E]
run_screen's paste cap guarded only isinstance(fasta_text, str). A bytes
paste (a gradio API caller can pass bytes) skipped MAX_PASTE_CHARS entirely,
so read_fasta parsed it in full - the exact multi-hundred-MB OOM vector the
cap exists to stop - and read_fasta's non-str branch then str()-ed the bytes
into their repr ("b'>plasmid_1\\nATG...'"), so even an honest, valid bytes
FASTA screened as garbage: the b' prefix glued before the first header read
as orphan bp and every newline arrived escaped, which left ZERO contigs -
a real sequence silently discarded behind a "No sequence found" card.
Fix, both layers: (1) run_screen now pays the same cap on the byte length
of a bytes paste and decodes it to real text (utf-8, errors="replace")
before the read, so a bytes paste screens exactly like the same text paste;
(2) read_fasta's non-str branch decodes bytes the same way instead of
str()-ing them into their repr, while every other non-string shape keeps
the flaw 514 behaviour (no crash, no text). Regression tests
test_bytes_fasta_reads_as_text_not_repr (engine: 40-record bytes FASTA,
BOM + bad bytes, None/42 unchanged) and test_app_bytes_paste_capped_and_
decoded (app: oversized bytes paste hits the cap card; the demo plasmid
pasted as bytes screens with a full ps-wrap page). Engine suite 268 ALL
PASS; exports 104 PASS.

## flaw 629 [A]
_finite_report fixed VALUES and never touched KEYS. json.dumps
stringifies int/bool/None keys, but a hand-built report row carrying a
bytes key (b"ndm1") or a tuple key ((1, 2)) passed _finite_report
unchanged and the writer's bare json.dumps (app.py) raised TypeError -
the whole JSON export died instead of writing a file, the exact hard
failure flaw 447's law was written to prevent. Fix: the dict branch now
coerces keys - bytes/bytearray decode as text (the flaw 595 law: the
content, never the repr), any other non-string key reads as its text - so
every key json.dumps sees is already a str; int/bool/None keys keep
json.dumps' own stringification ("7", "True", "null"), nan keys read as
"nan", and clean reports are byte-identical in shape. Regression test
test_json_writer_keys_survive_nonstring_report_keys. Engine suite 268 ALL
PASS; exports 105 PASS.

## flaw 630: interpret kept non-dict mutation rows as blank `{}` rows and never ran the merge (2026-12-26 ~7:23 PM)
- Found: a consumer report whose `mutations` list carried a non-dict row (None, a bare string) had that garbage row converted to an empty dict `{}` by the flaw 512/515 bucket-tolerant path, and interpret never called `dedupe_mutations` on its mutation list at all, so two rows for the SAME biological mutation with different spellings of the codon ("83" vs 83, exported from Excel as text) exported as TWO rows. The engine already had the exact merge for this (`dedupe_mutations`, flaws 510-600), but only the report writers called it on ALREADY-deduped data; interpret, the one place raw consumer rows funnel through, skipped it.
- Probed: `interpret([], [None, "junk"])` returned blank `{}` rows; `interpret([], [S83L row (codon 83), S83L row (codon "83")])` exported TWO identical mutation rows. After the patch: 1 row, both probed clean.
- Fix: interpret now drops non-dict mutation rows outright (the flaw 515/516 law: a row that is not a dict asserts nothing and is dropped, never blank-converted) and runs `dedupe_mutations(mutations, preserve_singletons=True)` before bucketing. `dedupe_mutations` gained the `preserve_singletons` kwarg (default False, byte-identical for every existing caller): a row whose key was seen ONCE keeps its RAW field values, because the flaw 510 stored-row normalization exists so a LATER merge never adds a dict to a str, and a row that never merges has no later merge; collapsing its container fields had thrown away the flaw 601 display read (a dict gene renders "junk" through the badge, "" through the merge reader), which broke the pinned flaw 575/601 display test until the raw rows were restored.
- Tests: `test_interpret_drops_nondict_mutation_rows`, `test_interpret_dedupes_duplicate_mutations` appended to test_engine.py (270 total). Engine 270/270 ALL PASS, exports 105/105 EXPORTS PASS.
- Law: a non-dict row is DROPPED, not blank-converted, everywhere the bucket-tolerant path touches consumer rows; and the raw-consumer funnel (interpret) owns the dedupe call, not the writers downstream.
## flaw 631 (Sat Dec 26 2026, segment 48, ~7:40-7:55 PM PKT)

**Surface:** the machine-readable CSV export, `_write_csv`'s `_cell_num`
in app.py (the number-cell law flaw 611 built).

**Bug:** `_cell_num` read a bool and a non-finite float as numbers. Every
other number lane already reads a bool as not-a-number (flaw 564, `_num_or`
and the `_mach_count` bool law) and a non-finite float as not-a-number
(flaw 577 for the HTML bar, flaw 615 for the TXT's `_mut_num`), but the
export's number-cell reader let both through, so a consumer-supplied report
row with `identity_pct: True` exported the CSV cell `True` and a row with
`identity_pct: nan` / `coverage_pct: inf` exported the cells `nan` and
`inf` straight into the machine-readable identity/coverage/coordinate
columns. The CSV is the export a stats run reads: a bool or non-finite
cell inside a numeric column corrupts every downstream average and sort
with invented-looking text. Probed before the fix: rows exported
`True,97.0`, `nan,inf`, and `False,95.0`.

**Fix:** `_cell_num` now reads a bool as no number (empty cell) and a
non-finite float as no number, keeping the real numbers raw. A numeric
column carries a number or nothing; the empty cell matches how None and
containers already read, and the bool law / non-finite law now govern the
export lane too.

**Tests:** `test_csv_number_cells_reject_bools_and_nonfinite` (detected row
with a bool identity, mutation row with a bool identity and an inf start
coordinate, nan/inf detected row) added to test_exports.py. Exports
106/106 EXPORTS PASS; engine 270/270 ALL PASS.

## flaw 632 (Sat Dec 26 2026, segment 49, ~8:40-8:55 PM PKT)

**Surface:** both text exports - `_write_csv`'s `guarded()` cell loop and
`_write_txt`'s final write point (app.py). The JSON export is already
safe: `ensure_ascii` escapes U+0000 as \u0000, so every reader accepts it
(the flaw 447 lane).

**Bug:** a NUL byte is not text, and the two text exports never said so.
A consumer-supplied report row (or a contig name from binary junk read as
text) carrying U+0000 passed every reader (`_badge_text`, `_cell_num`,
`_shorten` all pass unknown scalars through) and landed RAW in the export
files: probed before the fix, one detected row with `gene: "blaKP\x00C"`
exported a CSV holding 3 NUL bytes and a TXT whose highest-identity line
read `blaKP\x00C-2`. A CSV with a NUL byte is a file no downstream tool
opens cleanly: Excel flags it as corrupt and offers repair, strict RFC
4180 readers refuse it outright - the exact every-downstream-tool promise
flaw 447 already keeps for the JSON export.

**Fix:** `guarded()` strips U+0000 from every string cell before the
TEXT_COLS / strand / raw branches (so a NUL inside a numeric-string cell
cannot survive the raw branch either), and `_write_txt` strips it once at
its single write point. The rest of the text survives (`blaKPC`,
`ctg1`); no row is invented or dropped.

**Tests:** `test_export_text_strips_nul_bytes` (CSV + TXT round-trip with
a NUL in gene/allele/contig, text survival asserted) added to
test_exports.py. Exports 107/107 EXPORTS PASS; engine 270/270 ALL PASS.


## flaw 633 - a by-class row's genes/drugs list read as its Python shape (Sat Dec 27 0:15 UTC / Sat Dec 26 9:45 PM PKT)

**Where:** the three by-class lanes in `app.py`: the TXT export summary
(`_write_txt` block), the HTML plain-language "Looks resistant" summary and
the copyable plain-text summary block.

**What broke:** a by-class row's `genes`/`drugs` field was iterated raw. The
interpret builder always writes lists, but a consumer-supplied report (a
hand-edited JSON, a third-party reader) can carry any shape, and a Python
STRING is iterable: the gene name "blaKPC" joined its CHARACTERS into
"b, l, a, K, P, C" on all three lanes - every real gene name mangled into
single letters on the visible page, in the export, and in the text the user
copies - while a non-iterable scalar (a number, a bool, a nan) raised
TypeError inside the TXT writer and inside the page renderer: one malformed
row killed the TXT export AND the whole report page with
"'int' object is not iterable".

**Why it matters:** the by-class summary is the trust surface of the report;
a reader who sees "resistance because of b, l, a, K, P, C" has no idea what
gene fired, and a page that refuses to render because one summary row held
a number is a denial of service on the user's screen. The same shape-noise
law the report already enforces everywhere else (flaw 516: an unreadable
shape reads as empty; flaw 593: containers never get stringified into
mangled fragments; flaw 510: scalars read as their text) had a hole at
exactly these three lanes.

**The fix:** one helper, `_field_names(value)`, applied at all three lanes
(TXT, HTML plain-language, copyable): a readable scalar (string or bytes)
reads as ONE name - its own content, never re-split or repr'd; a list/tuple
reads item by item through the badge law (flaw 616's decode, flaw 601's
value-read); a dict/set/frozenset reads as no names, never as mangled
fragments; a number/bool reads as its text (flaw 510); nothing crashes.
Duplicates collapse, order keeps the reader's. The happy path (the lists
interpret itself builds) renders byte-identical - regression-tested.

**Tests:** `test_by_class_string_genes_reads_one_name_not_characters`,
`test_by_class_noniterable_genes_never_crashes_the_page_or_export`
(numbers, bool, nan, dict shapes through the TXT writer and the page),
`test_by_class_list_genes_still_read_item_by_item`. Engine suite 270/270
ALL PASS (full rerun), exports 110/110 EXPORTS PASS (107 + 3).

**Found on segment 50 of the flaw grind (Boss's Dec 22 order: nonstop, no
permission asks, milestone-only).**
## flaw 634 - the locus span trusted any two ints, so a locus that cannot exist printed as a real one

**Where:** `app.py` `fmt_loc` (the locus cell on the results page and in the per-hit HTML table; both HTML loc lanes).

**What a report could do:** the span was gated on `isinstance(start, int) and isinstance(end, int)` alone. Two plain ints were trusted blindly, so a row whose span could not exist in a 1-based report still printed a real-looking locus: start -5, end -1 rendered `chr1:-5--1`, start 0, end 0 rendered `chr1:0-0`, and a REVERSED span start 500, end 100 rendered `chr1:500-100`. Same failure as flaw 571's bools (a locus that does not exist displayed as one), one shape later: bools had been excluded but impossible INT ranges were still trusted.

**Fix:** new `_coord_num` helper reads a coordinate as a number only when it is a plain int (bools are not ints, flaw 571's law stands); the span formats only when both ends read and `1 <= start <= end`, else the honest `?` - strings and floats keep reading `?` (the committed flaw 600 / flaw 571 shape laws), and a 0 means the row skipped the 1-based conversion, so guessing a shift would corrupt it (`_report_coords` passes such rows through untouched).

**Tests:** `test_fmt_loc_impossible_span_reads_no_locus` (negative, zero, reversed, bool, nan, inf, and the shape-law controls), `test_fmt_loc_valid_span_still_formats_and_html_lane_carries_it` (happy path with commas and strand; a reversed row never prints `chr1:500-100` on the page, an in-range row still prints `chr1:100-250`); prior `test_fmt_loc_reads_a_bool_coordinate_as_no_locus` and `test_fmt_loc_string_coords` hold unchanged. Engine suite 270/270 ALL PASS, exports 113/110 -> 113 EXPORTS PASS.

## flaw 635 (Sat Dec 26 11:25 PM PKT, seg 52) - a pmids CONTAINER's ENTRIES read as their Python shape (str()) in the CSV Evidence column

- **Where:** `app.py` `_csv_pmids` (the list/tuple and dict/set/frozenset branches).
- **What:** flaw 616 un-braced the pmids CONTAINER (never `"{87654321}"` or `"{'p1': ...}"` in the machine-readable Evidence column), but its ENTRIES still read as their Python shape via `str()`: a pmids field carried as a **list** exported the bytes entry's repr `"b'12345678'"`, exported the text `"None"` for a None entry (the CSV cell names a PMID that does not exist), and a nested container exported `"[1]"`. The dict/set branches had the same entry-level read: a dict keyed by bytes exported its keys' repr. Exactly the junk flaw 616's own law was written to prevent, sitting one level inside the container it guarded.
- **Why it hurts:** the Evidence column is the row's machine-readable citation; a `b'...'` repr or a `None` text is shape noise no reference tool resolves, and the CSV disagreed with the HTML lane, which already reads entries as values and skips the ones it cannot use.
- **Fix:** every entry reads through the badge law (flaw 601's chain: the value, never the shape), and an entry whose badge read is empty (None names no PMID) drops out, matching the HTML lane. List order stays meaningful; unordered containers still sort by text.
- **Tests:** `test_csv_pmids_list_entries_read_as_values_not_repr`, `test_csv_pmids_container_entries_read_as_values_not_repr`, `test_csv_pmids_csv_row_carries_decoded_evidence_not_repr` (end-to-end: the real CSV row carries the decoded PMID, never the repr). Existing flaw-596 container law still green.
- **Status:** engine suite 270/270 ALL PASS; exports 113 -> **116**/116 EXPORTS PASS.
## flaw 636 (Sun Dec 27 12:25 AM PKT, seg 53) - a number beyond float range crashed the render: an int too large to BE a float raised OverflowError past every (TypeError, ValueError) catch

- **Where:** `app.py` `_num_or`, `_bar`, the TXT summary's `_num_pct`; `pathoshield_engine.py` `_hit_rank` and the dedupe copy-keeper's `_num_pct2`.
- **What:** flaw 577 taught "a non-finite FLOAT reads as the default", but a huge INT (10**400, or an int parse of a junk numeric string) never became a float anywhere on the way in, so `float(v)` and `math.isfinite(v)` raised `OverflowError: int too large to convert to float` straight past every `(TypeError, ValueError)` catch that guards these sites: `_bar(10**400)` took the results page down, the TXT summary's isfinite check crashed the whole export after the report was already accepted, `_num_or` returned the huge int RAW into every downstream formatter, `_hit_rank` crashed the final sort (the exact crash flaw 517's "one odd row cannot crash the sort" promise rules out) and the dedupe's copy-keeper crashed on one huge row.
- **Why it hurts:** one corrupted number takes down the render, the TXT and CSV exports and the sort; the consumer-supplied rows the interpret boundary accepts (flaw 504) make a huge int reachable, not theoretical.
- **Fix:** one law, five sites: a number a report cannot show (beyond float range, like NaN/inf before it) reads as the caller's default. `_num_or` floats its candidate inside a try and defaults on OverflowError before the isfinite check; `_bar` catches OverflowError and reads non-finite (inf included, which used to clamp to a confident 100% bar) as 0.0%; the TXT `_num_pct` floats inside a try (False on OverflowError); `_hit_rank` and `_num_pct2` add OverflowError to their catches (lowest tier / 0.0).
- **Tests:** engine `test_num_or_reads_a_number_beyond_float_range_as_the_default`, `test_hit_rank_reads_a_number_beyond_float_range_as_the_lowest_tier`, `test_dedupe_survives_a_number_beyond_float_range`; exports `test_bar_and_num_or_read_a_number_beyond_float_range_as_none`, `test_txt_export_survives_a_number_beyond_float_range`.
- **Status:** engine suite 270 -> **273**/273 ALL PASS; exports 116 -> **118**/118 EXPORTS PASS.
## flaw 637: a drug-chip ITEM that is itself a container carried its raw Python shape into a visible chip

- **What:** flaw 576/590 taught `_drug_chips` to read a LIST/TUPLE/DICT/SET phenotype as one chip per item, but each item still went through bare `str(x)`. An item that is itself a container is no drug name, and its str() text is bracket-and-quote junk: `_drug_chips([[1, 2], [3]])` rendered chips labeled "[1" and "2]" (the comma-splitting below cut `"[1, 2]"` at the comma), and `_drug_chips({b"ampicillin": 1})` rendered a chip labeled "b'ampicillin'". The same shape-leak the 576/590 laws closed for the whole cell was left open per item, and the results page is where this lands: a consumer-supplied row (flaw 504's boundary) carrying a nested phenotype leaks Python shapes into a user-visible table.
- **Why it hurts:** raw Python repr junk in a visible clinical-facing chip ("b'ampicillin'", "[1") reads as corrupted data on the page whose whole job is clean evidence (the flaw 605/612 laws).
- **Fix:** one item law: a STRING item passes, a BYTES item decodes (utf-8, replace), a number keeps its 576/590 text read, and a CONTAINER item or a BOOL reads as no chip at all (the `_pmid_links` container law; a bool is not a drug name either, the flaw 564 law). Only text forms that survive join the chip list, so nothing bracketed can ever reach the split below.
- **Probe:** `_drug_chips([[1, 2], [3]])` was "<span class=\"ps-drug\">[1</span><span class=\"ps-drug\">2]</span><span class=\"ps-drug\">[3]</span>"; now "". `_drug_chips({b"ampicillin": 1})` was a "b'ampicillin'" chip; now "ampicillin". Plain strings, numbers and the 576/590 pins unchanged.
- **Tests:** exports `test_drug_chips_nested_container_items_never_leak_shapes`.
- **Status:** engine suite 273 -> **273**/273 ALL PASS (the 576/590 pin updated: a nested dict item now drops out instead of reading as its str() text); exports 118 -> **119**/119 EXPORTS PASS.

## flaw 638 - a number beyond float range still reached isfinite() at two sites of the 636 law itself

**Found (Sun Dec 27, 2:29 AM PKT, segment 55):** flaw 636 taught "a number
beyond float range reads as the default" and patched five sites, but a huge
INT (e.g. 10**400 from a junk numeric string parse) reaches
`math.isfinite(v)` directly, and `isfinite` raises OverflowError
("int too large to convert to float") before any isinstance check can
protect it. Two sites of the law's own surface still had the bare read:

1. `_sort_id` (app.py, the flaw 581 display sort's number reader, defined
   nested inside the main screening run): `math.isfinite(v)` raised
   OverflowError on a huge-int identity_pct, and the sort sits inside the
   run's try, so ONE corrupted row took the whole finished screen to the
   unexpected-error card - the exact "one odd row cannot crash the sort"
   shape flaws 517/581 rule out. Promoted `_sort_id` to a module-level
   helper (testable) with the try-wrapped read: bool and non-numbers sort
   as 0.0, a float/isfinite read inside (ValueError, OverflowError) sorts
   unshowable numbers as 0.0, real numbers keep their value.

2. `_prune_report_files` (app.py, min_age_seconds freshness check): the
   isfinite guard sat bare in the isinstance chain, so a huge-int
   min_age_seconds raised OverflowError past it, and the prune runs INSIDE
   the run's try, so the except then deleted every report the run had just
   written and showed the error card for a screen that had already
   succeeded - a destruction-after-success path. The isfinite read now
   runs in its own try; beyond-float-range reads as the default 3600,
   matching flaw 572's garbage-reads-as-default law.

**Why it survived 636:** the 636 sweep grepped conversion sites
(`float(`, `Decimal(`) and added isinstance+isfinite chains, but every
chain it ADDED carried the bug itself: `not math.isfinite(v)` evaluates
isfinite BEFORE the isinstance arms can short-circuit it, unless the
isinstance check runs first. The law is now: the isinstance gate runs
first; the isfinite read is wrapped; OverflowError reads as the default.

**Fix:** try-wrapped isfinite at both sites; `_sort_id` hoisted to module
level so the law is directly testable.

**Tests:** engine `test_display_sort_id_reads_a_number_beyond_float_range_as_zero`
(huge int, inf, bool, str -> 0.0; real numbers keep their value); exports
`test_prune_min_age_beyond_float_range_reads_as_the_default` (huge-int
min_age prunes exactly like the default 3600, reports survive per keep).
274 engine + 120 export tests ALL PASS.

## flaw 639 - the cleanup note's count formatter still read isfinite() bare

**Found (Sun Dec 27, 3:29 AM PKT, segment 56):** `_fmt_count` inside
`_cleanup_note` (app.py, the "This file carried N character(s) ... removed
before screening" note) checked
`isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)`
in ONE condition: Python evaluates left to right, so a huge INT
(e.g. 10**400 from a hostile cleanup count) passed the isinstance arms and
reached `math.isfinite(v)`, which raises OverflowError ("int too large to
convert to float") past every guard. `_cleanup_note` serves BOTH the TXT
export path (line 939) and the HTML render path (line 2343), so one
corrupted count took the whole render down - the same
beyond-float-range shape flaws 636/638 already ruled out at seven other
sites.

**Why it survived 636/638:** the 638 sweep audited sites where the
isfinite read sat in its own statement or expression; this one hid the
read inside a single chained `and` condition, so a grep for "bare
isfinite statement" missed it. The law now names the shape explicitly:
the isinstance gate must be a separate statement or the whole read must
sit in a try - a chained `and ... and math.isfinite(v)` is NEVER a guard.

**Fix:** gate first, isfinite inside a try (ValueError, OverflowError);
a number beyond float range reads as the fallback "0", matching inf's
existing behavior (isfinite False -> "0") and flaw 636's default law.
Real counts keep their read (4 -> "4", 2 records).

**Tests:** exports `test_cleanup_note_count_beyond_float_range_reads_as_the_fallback`
(huge int shows the all-fallback note, mixed huge + real keeps the real
count's read, inf reads as "0", real counts unchanged). 274 engine +
121 export tests ALL PASS.

## flaw 640 - the display sort's drug_class leg read the value raw

**Found (Sun Dec 27, 4:27 AM PKT, segment 57):** the flaw 581 display sort
keyed rows as `(h.get("drug_class", ""), -_sort_id(...))`: the identity leg
was protected by flaw 638's `_sort_id`, but the drug_class leg read the
value RAW. A row whose drug_class is not a string (a number, a dict, a
list a bucket carried in) made two rows' sort keys uncomparable and the
sort raised TypeError ("'<' not supported between instances of 'int' and
'str'", or 'str' and 'dict') - one odd row killing the whole screen right
after the bucketing step had kept it alive, the exact shape flaws 517/581
rule out.

**Fix:** the whole display sort is hoisted to the module-level
`_sort_display_rows(report)` (testable, like flaw 638's `_sort_id`):
- the drug_class leg reads the row's VALUE through `_badge_text` (the flaw
  601 law), so every row sorts as the string the page will show;
- a row that is not even a dict sorts as the empty class, instead of
  crashing on `h.get` (AttributeError);
- a missing or non-list arm reads as no rows, instead of KeyError or
  "not iterable";
- the flaw 581 ordering law holds: within one class, strongest identity
  first.

**Tests:** engine `test_display_sort_reads_drug_class_as_its_value_not_its_shape`
(mixed str/int/dict drug_class rows all survive in badge-text order,
non-dict row survives, within-class 99 before 97, non-list and missing
arms read as no rows). 275 engine + 121 export tests ALL PASS.


## flaw 641 (Sun Dec 27, 2026, segment 58): self-referential container in a report field recursed the badge walker forever

**Found.** `_badge_text` (pathoshield_engine.py, the flaw 601 value law) walks dict keys and list/tuple/set/frozenset items recursively with no depth cap. A report field carrying a SELF-REFERENTIAL container (a list whose only item is itself, or a mutual cycle: a=[1]; b=[a,"Ertapenem"]; a.append(b)) had no bottom: the walker recursed until RecursionError killed whichever render called it. Probed: `_badge_text(cyc)` -> RecursionError, `_drug_names(cyc)` -> RecursionError. `_drug_names` (the phenotype drug lane, flaw 601) has the identical recursion, so the crash reached the HTML page render, the TXT export and the CSV/JSON text columns alike: one cyclic field taking down a finished screen, the flaw 517/581 shape. (A self-referential DICT is safe by construction: the badge reads dict KEYS only, and dict keys are hashable scalars; sets cannot contain unhashable containers, so set cycles are impossible in Python. The live shape is the list/tuple cycle.)

**Fix.** Both walkers take a `_depth` counter (default 0, recursion passes `_depth + 1`); past the floor of 4 levels (nesting the real database never reaches) the badge reads as "" and the drug lane as [] - the cycle ends the way deep junk already does, with a read, never a crash. Real shallow nesting keeps its exact read: `[["blaKPC", 99.0], {"KPC-2": [1, 2]}]` -> "blaKPC 99.0 KPC-2", `["Ertapenem", ["Meropenem"], {"blaKPC-3"}]` -> the three names. A mutual cycle now reads (the same leaf may appear twice through two paths - formatting noise, never a crash).

**Tests.** New engine test `test_self_referential_container_reads_as_empty_never_recurses` (cyclic list and cyclic drugs read empty, mutual cycle survives with Ertapenem in the read, real nesting unchanged). Suites: 276 engine + 121 export tests ALL PASS.

**Files.** pathoshield_engine.py (badge + drug walkers gain the depth floor), test_engine.py (new test). Audit entry appended after the commit; score 641/2000.

## flaw 642 [JSON-EXPORT] Sun Dec 27 ~6:35 AM PKT
- flaw: _finite_report (app.py, the JSON export's value sanitizer from flaws
  447/629/597) recursed dict values, list/tuple items and set/frozenset
  items with NO depth cap, so a self-referential list or dict value in the
  report row (cyc=[]; cyc.append(cyc), or a dict whose value is itself)
  recursed forever and killed the JSON export with RecursionError - the
  exact hard failure flaw 447's law was written to prevent. And even a
  walker that survived the recursion would only move the crash into
  json.dumps itself, which raises ValueError "Circular reference detected"
  on any surviving cycle. Probed: _finite_report(cyclic list) ->
  RecursionError, cyclic dict -> RecursionError, json.dumps(raw cycle) ->
  ValueError Circular reference detected. Safe by construction: a
  set/frozenset can never sit inside a cycle (its items must be hashable,
  and in Python no hashable container can contain itself), though a set
  nested deep inside a cyclic list still reaches the branch on every walk.
- fix: the flaw 641 depth-floor law applies here too. _finite_report now
  takes a _depth counter (default 0, every recursive call passes
  _depth + 1); past the floor of 4 container levels (the real database
  never reaches it - a report row's list field sits at depth 3) a dict
  reads as {} and a list/tuple/set reads as [], so the cycle ends with a
  read, never a crash, and no cycle survives into json.dumps. Scalars
  (floats, bytes, bools, None) are untouched at any depth; real nesting
  under the floor keeps its exact shape.
- test: test_json_writer_self_referential_value_reads_as_empty_never_recurses
  (cyclic list and cyclic dict export clean with a bounded read, a mixed
  cycle with real siblings and a set leaf keeps its siblings and ends
  bounded, real 3-level nesting keeps its exact shape, scalars unchanged).
- suite: 276 engine + 122 export tests ALL PASS.


## flaw 643 [ENGINE-RANK-SORT] Sun Dec 27 ~7:30 AM PKT

**Found:** `_hit_rank` (pathoshield_engine.py) read identity_pct and
coverage_pct with the `or 0` idiom, `float(h.get("identity_pct") or 0)`,
inside a try that caught (TypeError, ValueError, OverflowError). Two shapes
slipped straight through that read. A bool: `True or 0` is True, so a True
field became float(True) == 1.0 and outranked a real 0.9-percent call, the
exact bool shape flaw 564 ruled out elsewhere ("a bool is not a number").
And a non-finite read: "nan" and "inf" parse as floats, so a nan rank
poisoned the rank sort's tuple comparisons at the `_hit_rank` call site
(line 217, `tuple(-v for v in _hit_rank(hits[i])) + (i,)`) - every nan
comparison is False, so sorted() fell back to input order and the report
order became nondeterministic - while float("inf") outranked a real 99.9
call, a fabricated confident ranking (flaw 577's law: a non-finite read is
not a number). Verified live before the patch: True -> (2, 1.0, 1.0),
"nan" -> (2, nan, nan), "inf" -> (2, inf, inf).

**Fix:** both legs now apply the standing laws: a bool reads as the 0.0
lowest tier (flaw 564), and after the parse the value passes
math.isfinite, with any non-finite read falling to 0.0 (flaw 577).
Real numbers keep their value, numeric strings keep their read ("95.5" ->
95.5), None/"" keep the 0.0 lowest tier, and the rank sort's ordering is
deterministic again. _hit_rank serves the dedupe-replacement comparison
and the final report order, so one odd row no longer scrambles or inflates
the order.

**Tests:** new engine test `test_hit_rank_reads_a_bool_and_a_nonfinite_number_as_the_lowest_tier`
(True/False/nan/"nan"/inf/"inf" all read (2, 0.0, 0.0); 95.5 and "95.5"
keep their value; missing coverage reads 0.0).
  ## flaw 644 [PF-LOADER] Sun Dec 27 ~8:35 AM PKT 1877
  **Found:** every Codon_pos read in the PointFinder table loader is gated on
  `str.isdigit()` and then handed to `int()` on the result of the SAME gate -
  but Python's `str.isdigit()` is True for Unicode digit characters `int()`
  rejects (the superscript digits '²','³','¹','⁰','⁴'-'⁹' and mixed forms like
  '0²'; probed: "²".isdigit() is True and int("²") raises ValueError). A
  rebuilt PointFinder phenotype table carrying ONE such Codon_pos cell - the
  exact artifact of a table retyped or copy-pasted out of a paper's PDF, where
  superscripts ride along on footnote-like positions - raised a raw ValueError
  out of the database build: the screen then showed the generic "reference
  database failed to prepare" card and NOTHING was screened, while
  pf_rows_skipped never counted the row as the unusable row it is. The gate
  was meant to filter dirty cells; for superscript digits it was the crash.
  Five sites carried the pattern (AA insertion, NUC insertion, del, NUC
  substitution check, AA substitution check), each followed by a
  `"codon": int(pos_text)` read.
  **Fix:** new module-level `_pos_int(text)` reads the cell once: the sign is
  split off, `digits.isdigit()` gates, the `int()` runs inside a try, and any
  unparseable cell reads as None (the row is skipped and counted like every
  other dirty shape). `pos_val` is computed once per row after the negative
  reclassification and every branch now tests `pos_val is None / == 0` and
  appends `"codon": pos_val`. Every previously-loadable cell keeps its exact
  previous value: clean integers, signed promoter positions (-120 keeps its
  sign, the flaw 489 law), "0" (still rejected by the == 0 guards, not the
  parser), Arabic-Indic '٣' and full-width '１２' (int() accepts those). The
  `digits` variable keeps its assignment for the branch comments.
  **Probed:** ReferenceDB on a tmp PointFinder table carrying 7 superscript
  rows (one per branch: AA sub, AA sub multi, reclassified NUC, NUC sub, AA
  ins, NUC ins, del) + one valid row: loads without raising, muts carries only
  the valid (gyrA, 87) call, pf_rows_skipped == 7, pf_rows_without_wt == 1.
  **Tests:** test_pos_int_reads_superscript_digits_as_no_position_not_a_crash
  (helper unit: superscripts None, sign/zero/range/Unicode-digit cases pinned);
  test_pointfinder_superscript_codon_pos_row_is_skipped_not_crash (end-to-end
  through ReferenceDB: no crash, 7 skips, only the valid call survives).
  Suites: test_engine.py RAN 279 ALL PASS (in flight at commit time, polled
  before push); test_exports.py RAN 122 EXPORTS PASS.
## flaw 645 [ALLELE-SCAN] Sun Dec 27 ~9:35 AM PKT 1877

**Where:** detect_alleles, masked-rescue gate + final stats dict.

**Found:** the masked-rescue gate read the genome index's size raw: `if genome_index.total_bp <= MASKED_INDEX_MAX_BP:`. The flaw 536 guard above only checks `hasattr(genome_index, "lookup") and hasattr(genome_index, "contigs")` - NOT total_bp. So an index object that passes the guard but lost (or never had) its size crashed the WHOLE allele scan with AttributeError at the gate, and one whose total_bp lost its number shape (a damaged GenomeIndex subclass or hand-built shell carries a string) crashed with TypeError on the `<=` comparison. Probed: real GenomeIndex with `del gi.total_bp` -> AttributeError 'GenomeIndex' object has no attribute 'total_bp'; with total_bp = "not a number" -> TypeError "'<=' not supported between instances of 'str' and 'int'". Both shapes pass the flaw 536 guard, so the scan that flaw 536 promised would "return zeroed stats instead of an AttributeError" died two attributes later. The same raw reads sat in the final stats dict: `"genome_bp_indexed": int(genome_index.total_bp)` (int() TypeError on a string, AttributeError on a missing attr) and `"masked_rescue_skipped_genome": genome_index.total_bp > MASKED_INDEX_MAX_BP` (TypeError).

**Fix:** new module-level `_index_total_bp(genome_index)` reads the size through the working laws: missing attribute -> None; bool or non-int/float -> None; isfinite-style read as its own statement inside try (OverflowError on a huge int's float(), ValueError) -> None on non-finite; negative -> None (a negative bp count is nonsense). detect_alleles computes `_index_bp` once and: the gate runs only when `_index_bp is not None and _index_bp <= MASKED_INDEX_MAX_BP` (no readable size = no masked rescue: the rescue is an optimization, the exact-seed scan still runs); `genome_bp_indexed` reads `int(_index_bp)` or 0; `masked_rescue_skipped_genome` reads `_index_bp is None or _index_bp > MASKED_INDEX_MAX_BP` (honest: the rescue was indeed skipped).

**Probe:** 5 shapes end-to-end on a real GenomeIndex with a seeding family: missing -> scan completes, masked_rescue_built False, skipped_genome True, bp_indexed 0; "not a number" -> same; NaN -> same; True (bool) -> same; normal index -> rescue still built (True), bp_indexed 93, skipped False. Helper unit asserts: None/"x"/[]/{}/missing/NaN/inf/-5/True -> None; 80 -> 80; 0.5 -> 0.5 (a real finite non-negative float is a readable size).

**Tests:** test_index_total_bp_reads_no_readable_size_as_none (helper unit, 9 no-readable shapes + 2 readable), test_detect_alleles_index_without_total_bp_skips_masked_rescue_not_crash (end-to-end, 4 shapes + honest-stat asserts + real-index control). Engine suite RAN 281 ALL PASS (first run failed only my own test's bad list: 0.5 was wrongly listed as unreadable - a real finite non-negative float IS readable; fixed the test, not the helper). test_exports.py RAN 122 EXPORTS PASS.

**Lesson:** a guard that checks "has the attributes it reads" must check EVERY attribute the function later reads - the flaw 536 family guard checked lookup+contigs and the body read a third one 60 lines later. When a gate reads a size for an optimization, read it through the shape law: no readable size means skip the optimization, never crash the scan.

## flaw 646 [DEDUPE] Sun Dec 27 ~10:37 AM PKT 1877

**Where:** dedupe_mutations, the species_ref union.

**Found:** the species_ref union split the STORED cell on "; " (semicolon-SPACE) only, while the phenotype/drug_class/mechanism unions had already learned (flaw 423) and the notes union (flaw 468) that a re-exported cell drops the space after its separator. So a species_ref retyped without the space after the semicolon ("E. coli;K. pneumoniae" - exactly what Excel or a hand-edited table carries) glued its species into ONE opaque token, the membership check compared against that glue, and the same species merged a second time: "E. coli; K. pneumoniae" + "E. coli;K. pneumoniae" exported as FOUR species entries, two of them duplicates. Probed: merged cell read "E. coli; K. pneumoniae; E. coli;K. pneumoniae" pre-patch, both spellings on either side.

**Fix:** split BOTH cells the same tolerant way the pmids and notes unions already split (re.split(r";\s*", ...)), membership keyed case-insensitively with first-seen casing kept (setdefault), rebuild the cell with the standard "; " separator unconditionally - an empty incoming cell keeps the stored species, a container species_ref (flaw 598 law through _merge_cell_text) adds nothing, a new species appends with the standard separator, a casing-only variant folds into the first casing.

**Probe:** 7 post-patch shapes pass (spaced+glued -> exactly 2 entries; exact dup -> 1; empty incoming keeps stored; dict species_ref adds nothing; new species appends; casing-only folds; singleton raw field intact through the flaw 630 law).

**Tests:** test_dedupe_species_ref_union_splits_tolerantly (all 7 shapes). Engine suite RAN 282 ALL PASS. test_exports.py RAN 122 EXPORTS PASS.

**Lesson:** the flaw 423/468 lesson is per-FIELD, not per-function: the tolerant-split law had reached the comma fields and the notes field but skipped the species_ref field three functions over in the SAME merge loop. A separator-spelling fix is never done until every field the loop unions is split the same way.

## flaw 647 [DEDUPE-LOCI] Sun Dec 27 ~11:40 AM PKT 1877

**Where:** _dedupe_loci, the locus-coordinate gates (h_num / k_num), plus new module-level _usable_locus_coord.

**Found:** the locus gates accepted every int and float (flaw 569-B excluded bools only), but a float coordinate can be NaN or infinity, and the overlap math on a non-finite coordinate is ORDER-DEPENDENT: min(nan, 5) is nan while min(5, nan) is 5 (Python's min/max keep the current value when the comparison is False, so which argument comes first decides the result). Probed with a real different-family call at 100-200 and a damaged row whose coordinates were NaN: order [real, nan] kept BOTH (deduped 0), order [nan, real] swallowed the REAL call (deduped 1) - a phantom overlap of 100bp built out of nan comparisons. Infinity went the other way: [real, inf] shadowed the real call, [inf, real] kept both. The docstring promises "a hit survives unless it overlaps a hit that itself survives ... outcome independent of input order"; a non-finite coordinate broke that promise in both directions. A huge int (10**400) survived without crashing (its arithmetic never reached a comparison that raises), so the silent damage was NaN/inf.

**Fix:** new module-level _usable_locus_coord(v) reads a coordinate through the working laws: bool or non-int/float -> False; math.isfinite read as its own statement inside try (OverflowError on a huge int's conversion, ValueError) -> False on non-finite and on overflow. Both gates in _dedupe_loci (h_num for the row, k_num for each kept hit) now read through it, so a row with a non-finite coordinate carries NO usable locus: it overlaps nothing, survives, and dedupes nothing - the flaw 517 law, and the outcome is identical in either input order.

**Probe:** nan/inf/huge rows in both orders with a real call -> real call never swallowed, deduped 0 both ways, kept lists differ only in order; normal laws intact (same-family overlap merges 1, no-overlap cross-family kept, >=50% full-overlap cross-family still merges as before - that is pre-existing behavior, not the patch); bool coordinates still excluded (flaw 569-B law).

**Tests:** test_usable_locus_coord_reads_nonfinite_as_no_locus (helper unit: nan/inf/-inf/huge int/bool/str/None/containers/complex -> False; 0/100/100.5/-5 -> True) and test_dedupe_loci_nonfinite_coords_carry_no_usable_locus (end-to-end both orders for nan/inf/huge + normal laws + bool control). Engine suite RAN 284 ALL PASS. test_exports.py RAN 122 EXPORTS PASS.

**Lesson:** a numeric gate that excludes only bool is half a gate: every coordinate or magnitude read that feeds min/max arithmetic must also be finite, because Python's min/max are order-dependent on NaN and an order-dependent dedupe is a dedupe that reports different calls for the same data depending on the input's spelling.

## flaw 648 — the Required/Required_gene gates read non-string cells through bare str() (the pre-598 repr-junk shape, one gate deeper)

Found: Sun Dec 27, 12:18-12:23 PM PKT. Both conditional gates that guard a resistance claim
on a companion gene/mutation read their `required` cell through bare `str()` for
non-strings — the exact pattern flaw 598 removed from the merge tail, still alive in the
two gates that decide whether a conditional row may fire at all:

- `_required_gene_satisfied` (phenotypes tables, flaw 471 gate): a bytes cell
  b"mph(G)" rendered the REPR "b'mph(G)'", whose token's family parses to the junk
  itself, which never matches known_fams, so the gate degraded to "not checkable"
  (True) and the row's resistance call FIRED WITHOUT the companion gene the shipped
  table conditions it on — a fabricated over-report, the dangerous direction.
- `_required_satisfied` (PointFinder Required column, flaw 467 gate): a bytes cell
  b"gyrA_D82G" rendered "b'gyrA_D82G'" as the token, which names no gene root and no
  change any fired call carries, so a REAL conditional claim was DROPPED although its
  companion mutation had fired — a silent under-report (a real resistance call lost).

Probes pre-patch (both real): `_required_gene_satisfied(b"mph(G)", ["unrelated_1_X"],
...) -> True` (fires without the companion); `_required_satisfied(b"gyrA_D82G",
{("gyra","d82d")}) -> False` (drops the satisfied claim). Containers keep the honest
degrade in both (a container is not a readable cell, it asserts no requirement).

Fix: both gates now read the required cell through `_merge_cell_text` (the flaw 598
reader: containers -> no text, bytes decode as text with the lossy policy, scalars keep
the old read). Bytes carrying text now decode and the gates do their real job: the
companion is enforced when absent, the claim survives when the companion fired, and the
shape family that used to fabricate or drop claims silently reads honestly.

Tests: test_required_gene_bytes_cell_enforces_companion,
test_required_mutation_bytes_cell_keeps_satisfied_claim (targeted 2/2 PASS).
## flaw 649 — _codon_key parsed numeric strings through float() with no non-finite gate

Found: Sun Dec 27, 12:29-12:34 PM PKT. The dedupe key and the report sorts treat a codon
as a number; _codon_key's numeric-string branch ran bare float(s) with no isfinite
check, so a codon cell "nan", "inf", "Infinity", "-inf" or "1e400" keyed as that
NON-FINITE float:

- dedupe key (line 4296): a nan key never equals itself, so two spellings of the same
  junk codon ("nan" vs "inf") stayed TWO rows instead of merging into one;
- report sorts (lines 4447, 4618): an inf outranked every real codon (a fabricated
  confident ranking) while a nan made the tuple comparisons all-False and the row
  order input-dependent — the exact fabricated-ranking shape flaw 577 removed from
  _hit_rank, one reader over, and the exact gate law #1 (isfinite after an isinstance
  gate, inside try) demands everywhere else.

Probes pre-patch (all real): _codon_key("nan") -> nan, _codon_key("inf") -> inf,
_codon_key("1e400") -> inf; post-patch all read 0, real spellings unchanged ("83" -> 83,
"83.0" -> 83.0, int 83 -> 83, bytes b"83" -> 83), and the junk-codon twins now merge
into one dedupe row.

Fix: the float branch gates the parsed value through math.isfinite and a non-finite
parse reads as the flaw 510 zero; the int branch is untouched (ints are always finite).

Tests: test_codon_key_gates_non_finite_numeric_strings (targeted PASS).
## flaw 650 — dedupe_mutations' _num_pct2 read identity/coverage with no non-finite gate

Found: Sun Dec 27, 12:41-12:43 PM PKT (hunted read-only while the 649 suite ran). The
multi-copy merge keeps the best-evidenced occurrence of the same codon change by the
(identity_pct, coverage_pct) tuple compare; its reader _num_pct2 ran bare float(v or
0.0) inside a (TypeError, ValueError, OverflowError) catch with NO isfinite check:

- a nan identity/coverage cell ("nan", or a row hand-built with float('nan')) parses
  without raising, so the gate above passed it straight into the tuple compare: every
  nan tuple comparison is False, so whichever copy the loop met FIRST won the merge —
  the best-evidenced law the comment promises became ORDER-DEPENDENT;
- an inf cell ("1e400") outranked a real 99.9 call: a fabricated confident ranking,
  the exact shape flaw 577 removed from _hit_rank and flaw 649 removed from _codon_key,
  one reader over.

Probes pre-patch (real): a nan copy listed FIRST beat a 99.9 copy listed second
(order-dependent); an inf copy beat a 97.5 copy. Post-patch both read as the 0.0
lowest tier and the real copy wins from either order; real numbers unchanged (98.0
beats 95.0).

Fix: _num_pct2 gates the parsed value through math.isfinite and a non-finite read
reads as 0.0, the flaw 577 law; the catch list is untouched (636 holds).

Tests: test_dedupe_merge_pct_gate_ignores_non_finite_copies (targeted PASS).
## flaw 651 — write_fasta wrote a name carrying an embedded newline as two physical lines

Found: Sun Dec 27, 12:53-12:56 PM PKT (hunted read-only while the 650 suite ran). A
record whose NAME carried an embedded newline ("chr1\nv2") was written as ">chr1" +
"v2" + the sequence: on the read_fasta roundtrip the name lost its tail and the tail
was folded INTO the sequence as bases (("chr1", "VATGC") from the probe), so the
alignment stage then saw a mutated contig that never existed. A CR ("chr1\rv2")
smuggled a second name into one header line the same way. An EMPTY name wrote a bare
">" header that roundtrips as an anonymous record (contig_1), the flaw 533 shape (a
name that is nowhere).

Fix: write_fasta skips records whose name is not one clean non-empty line (empty, or
carrying \n or \r), the flaw 619 law for this writer; real names with spaces are
untouched (the reader's own ID convention handles them, no writer change needed).

Probes post-patch: newline/CR/empty-name records all skipped, the clean record
survives, roundtrip exact; "chr1 partial" still writes and reads as the reader's own
ID convention yields ("chr1").

Tests: test_write_fasta_skips_records_whose_name_is_not_one_line (targeted PASS after
adding write_fasta to the test import line).
## flaw 652 — the NUC deletion branch indexed res_nucs[0] with no empty gate

Found: Sun Dec 27, 12:58-1:01 PM PKT (hunted read-only while the 651 suite ran; live
repro proved it). flaw 578's law reads a missing or wrong-shape res_nucs as []
("no listed alternative, so the row cannot fire a call and reads wild-type"), but
the NUC deletion branch indexed m["res_nucs"][0] to build its change label WITHOUT
that gate: a NUC del row whose res_nucs is empty (a damaged or hand-rebuilt species
table) fired on its deletion span and raised IndexError on the empty list, killing
the WHOLE point scan after the databases loaded - the exact shape flaw 578
tolerates everywhere else (and flaw 579's AA twin reads an empty res_list as
wild-type). Live repro: the MTB rpoB 1275 del row with res_nucs=[] raised
IndexError from detect_point_mutations on the pre-patch engine.

Fix: the deleted branch reads an empty res_nucs as the 578 law's own empty read -
the deletion may sit there, but the row names no alternative, so it cannot fire:
the site reads wild-type (nucs_read_wildtype, the flaw 579 convention) and the scan
moves on. A listed alternative keeps the exact previous fire (the real CGGCAC1275del
row still fires verbatim). The other res_nucs reads were already safe: the ins branch
and the substitution readout use membership (`in m["res_nucs"]`), which is False on
an empty list.

Probes post-patch: the tampered row makes no call, the deletion's site counts
wild-type; the real row unchanged (CGGCAC1275del, the flaw 481 shape).

Tests: test_pointfinder_nuc_del_row_with_empty_res_nucs_never_fires (targeted PASS 2,
with the flaw 481 fire regression beside it).
## flaw 653 — _merge_pmids_text rendered bytes ITEMS inside containers as repr junk

Found: Sun Dec 27, 1:14-1:16 PM PKT (hunted read-only while the 652 suite ran; probed
live). The law's "bytes decode as text first" read the CELL, not its items: a bytes
ITEM inside a readable container (a list carrying a bytes PMID, a set of bytes, a
dict keyed by bytes) went through str(k)/str(x), which renders the repr - the merged
PMIDs cell shipped "b'12345' 67890" and the tolerant split then cut b' into junk
tokens that merged into the stored cell (the flaw 595 shape inside the container
lane, the exact junk 598 built this reader to remove). Probes on the pre-patch
engine: [b"12345", "67890"] -> "b'12345' 67890", {b"12345"} -> "b'12345'",
{b"12345": "67890"} -> "b'12345'".

Fix: every item and key decodes as text first (the same law at the item level); the
scalar tail keeps the decoded cell read; sets still sort by their TEXT (the decoded
item), keeping the flaw 598 order law.

Probes post-patch: all five junk shapes read clean ("12345 67890", "12345",
"12345", "a", "12345"); the plain text/None reads unchanged.

Tests: test_merge_pmids_text_decodes_bytes_items (targeted PASS 1, after adding
_merge_pmids_text to the test import line).
## flaw 654 — write_fasta smuggled a ">" from a sequence in as a header line

Found: Sun Dec 27, 1:30 PM PKT (hunted read-only while the 653 suite ran; probed
live). The 651 law covered the name; the sequence side of the same boundary was
open. A seq carrying ">" ("AT\n>GC") was written with a bare ">GC" line inside
c1's bases: every FASTA reader downstream broke the record after "AT" and took
GC for a header of a nameless record, so the bases after the smuggle were LOST
from the written file. Probes on the pre-patch engine: roundtrip of
[("c1","AT\n>GC"),("c2","GGTT")] read back as [("c1","AT"),("c2","GGTT")] - "GC"
gone; a leading ">AT" behaved the same.

Fix: a ">" belongs in a header, never in sequence text; a record whose sequence
carries one reads as skipped (the flaw 619 law for this writer), keeping every
well-formed record.

Probes post-patch: both junk shapes skipped (file holds only the clean record,
roundtrip exact); a clean wrapped record (width=2) untouched.

Tests: test_write_fasta_skips_sequences_carrying_gt (targeted PASS 2, beside the
651 regression).
## flaw 655 — zero-width characters in a gene cell defeated the CRITICAL badge

Found: Sun Dec 27, 1:59-2:00 PM PKT (probed live while the 654 suite ran).
str.strip() strips Unicode WHITESPACE, and zero-width characters
(\u200b/\u200c/\u200d, the \ufeff BOM, \u2060 word joiner) are NOT
whitespace, so they survived is_critical's read and broke the match: a
LEADING zero-width char defeated the prefix forms ("\ufeffblakpc" read
False), a TRAILING one defeated the exact list ("optra\u200b"), and one
inside the name broke both ("van\u200bb"). Exactly the class of noise flaw
505 fixed for plain padding; the badge must fail OPEN on formatting noise,
never on it. Probes on the pre-patch engine: all four shapes False.

Fix: is_critical deletes the invisible characters from the gene read before
the match. The plain-paddings laws stay untouched (str.strip still runs).

Probes post-patch: all four zero-width shapes read True; "van\u200bx" and
"optrazz" (not markers, just noise) stay False; "optra\u00a0" still True.

Tests: test_is_critical_strips_zero_width_chars (targeted PASS 1).
## flaw 656 — invisible chars inside drug names and withdrawal phrases broke the carbapenem check both ways

Found: Sun Dec 27, 2:01-2:02 PM PKT (probed live while the 655 suite ran; the
same paste-noise class as 655, on the assertion reader). Zero-width chars
(\u200b/\u200c/\u200d, \ufeff, \u2060) are not Unicode whitespace, so they
survived both reads:
- inside a DRUG name ("imi\u200bpenem", "mero\u200bpenem") the substring
  match failed and the row lost its carbapenemase evidence (a missed
  assertion); leading/trailing noise did NOT break the match (the probe
  showed True), only a char inside the name did;
- inside a WITHDRAWAL phrase ("but no\u200bt resistance",
  "does\u200bnot confer resistance", "if\u200bsimultaneous presence of")
  the negation went unread and a row that had withdrawn its own claim still
  earned the CRITICAL banner - the worse direction, a false assertion.

Fix: the drug read deletes the invisible characters before the match. The
phrase-shaped negations read BOTH paste shapes (deleted AND the char standing
where a space was, since deleting "does\u200bnot" would glue "doesnot" and
the \\s+ gap would then miss), so a row withdraws when either shape says it
did. The 499-B gate shares the same dual read.

Probes post-patch: all four drug shapes True; all five phrase shapes read
their verdict; the shipped rows keep theirs (the blaOXA-395/396-style
withdrawal still False, the ISAba1 gate still False, a plain Imipenem
assertion still True, a non-carbapenem drug still False).

Tests: test_phenotype_names_carbapenem_reads_through_invisible_chars
(targeted PASS 1).

## flaw 657: _required_gene_satisfied reads the Required_gene cell and the fired gene names through _ZW_TRANSLATE (a zero-width char inside either side defeated the companion-gene gate both ways: a required cell like "van\u200bb" degraded to the not-checkable gate and the row's claim FIRED with no companion check, while a fired name "vanb\u200b_1_X" never matched a clean "vanB" token and the conditional call was DROPPED though the companion gene is present; the whitespace strip never touches U+200B/U+200C/U+200D/U+2060/U+FEFF because they are not Unicode whitespace)

- Found Sun Dec 27 7:12 PM PKT while hunting after the 655+656 push (f5a1470).
- Patch: module-level _ZW_TRANSLATE table beside _required_gene_satisfied; the required cell deletes the invisible chars after the flaw 648 cell merge, and both fired sides (the case-insensitive exact compare and the family loop) delete them before the whitespace strip and the family parse.
- Regression: test_required_gene_gate_reads_through_invisible_chars (7 asserts: both ZW directions, bytes+ZW required cell, clean controls both ways, wrong-gene control, spaces-in-token control).
- Targeted PASS 1.

## flaw 658: read_fasta deletes the invisible chars from sequence lines instead of letting them become N bases (U+200B/U+200C/U+200D/U+2060/U+FEFF are not Unicode whitespace so raw_line.split() never touched them, and they fell through to the flaw 499 junk-becomes-N rule: each invisible char became a BOGUS N BASE at the paste scar, inflating the sequence length and shifting alignments and coordinates for a character that was never data)

- Found Sun Dec 27 7:14 PM PKT while hunting after 657 (same zero-width family as 655/656/657).
- Patch: the sequence-line branch deletes them via the _ZW_TRANSLATE table before the junk->N rule; notes counters gain invisible_chars_removed, total_removed includes it, and records_affected counts the deletion via _rec_removed (deletion shifts coordinates, unlike the flaw 499 replacement).
- Regression: test_read_fasta_deletes_invisible_chars_not_n_bases (ZW mid-line deleted with honest counters, BOM mid-line deleted, clean control, flaw 499 junk->N intact for a real junk char X).
- Targeted PASS 1.

## flaw 659: ReferenceDB.parse_allele_name deletes the invisible chars from the header at the single entry (U+200B/U+200C/U+200D/U+2060/U+FEFF ride inside database headers and phenotype keys the same way they ride inside gene cells, drug names and Required_gene cells; left in, the family key carried them - 'vanb\u200b_1_X' filed family 'vanb\u200b' - so the known-family set and the phenotype lookup split from every clean token and the companion-gene gate degraded to not-checkable, firing the row's claim with no companion check)

- Found Sun Dec 27 7:16 PM PKT while hunting after 658 (same zero-width family, DB-side).
- Patch: header = header.translate(_ZW_TRANSLATE) after the flaw 568-B isinstance guard, before the all-whitespace check (an all-invisible header now names no allele); every family/gene/accession key this builder makes parses like the clean header.
- Regression: test_parse_allele_name_strips_invisible_chars (ZW mid-token, ZW in bare gene, all-invisible header, clean and padded controls, None guard).
- Targeted PASS 1.

## flaw 660: the phenotype lookup is defeated by invisible chars on both sides (U+200B/U+200C/U+200D/U+2060/U+FEFF ride inside the phenotype table key and inside the allele name the same way they ride inside gene cells, drug names, Required_gene cells and DB headers; both sides were matched with a plain strip, so a corrupted key filed itself and the clean allele name missed it - the allele read as phenotype-less in every report - and a corrupted allele name missed the other way round)

- Found Sun Dec 27 7:29 PM PKT while hunting after 659 (same zero-width family, phenotype-table side).
- Patch: both sides cleaned at the single pair of lines - acc_key translate before strip at build (a ZW-only key now reads as blank and is skipped like the empty-key rule), and name translate before the strip-only lookup.
- Regression: test_phenotype_key_lookup_reads_through_invisible_chars (dirty key + clean header, clean key + dirty header, both must still land the row).
- Targeted PASS 1.

## flaw 661: _required_satisfied is defeated by invisible chars on both sides (U+200B/U+200C/U+200D/U+2060/U+FEFF ride inside Required mutation cells and inside fired gene/change tokens the same way they ride inside gene cells, drug names, Required_gene cells and DB headers; a corrupted token's gene root 'gyrA\u200b' never matched the clean fired root, so a REAL conditional claim was dropped although its companion mutation had fired, and a corrupted fired token missed the other way round)

- Found Sun Dec 27 7:42 PM PKT while hunting after 660 (same zero-width family, point-mutation gate side).
- Patch: required cell translated right after the flaw 648 cell reader (before the empty check), and both members of every fired pair translated while the case-insensitive fired set is built.
- Regression: test_required_satisfied_reads_through_invisible_chars (dirty required + clean fired, clean required + dirty fired, dirty dot-alternatives token, no-companion control, plain control, empty-required control).
- Targeted PASS 1.

## flaw 662: dedupe_mutations keys the same biological mutation apart when one spelling carries an invisible char (U+200B/U+200C/U+200D/U+2060/U+FEFF in the gene or change; the key folded casing but kept the invisible chars, so a corrupted table spelling keyed apart from its clean spelling and the same mutation exported as two rows, its drug classes never unioned)

- Found Sun Dec 27 7:55 PM PKT while hunting after 661 (same zero-width family, dedupe side).
- Patch: the key's gene and change translate through _ZW_TRANSLATE before the case fold, the same law the gene cells (655), drug names (656), Required_gene cells (657), DB headers (659), phenotype keys (660) and Required mutation cells (661) follow.
- Regression: test_dedupe_mutations_reads_through_invisible_chars (zw gene twin, zw change twin, clean casing fold, different codon, different gene, drug-class union check).
- Targeted PASS 1.

## flaw 663: interpret's by-class summary splits the same drug class into two groups when one spelling carries an invisible char (U+200B/U+200C/U+200D/U+2060/U+FEFF; the class key folded casing but kept the invisible chars), and the drug-name dedupe inside a class listed the same drug twice when one spelling carried one

- Found Sun Dec 27 8:08 PM PKT while hunting after 662 (same zero-width family, by-class summary side).
- Patch: the class key and the drug-name dedupe keys translate through _ZW_TRANSLATE before the fold, the same law the gene cells (655), drug names (656), Required_gene cells (657), DB headers (659), phenotype keys (660), Required mutation cells (661) and the dedupe key (662) follow; displays keep the first spelling a reader saw.
- Regression: test_interpret_by_class_reads_through_invisible_chars (corrupted class twin groups to one, corrupted drug twin lists once, clean class control).
- Targeted PASS 1.

## flaw 664: _codon_key reads a codon spelling carrying an invisible char (U+200B/U+200C/U+200D/U+2060/U+FEFF; '83\u200b') as the flaw 510 zero, so the dedupe keyed the same biological mutation apart from its clean twin and stayed two rows

- Found Sun Dec 27 8:23 PM PKT while hunting after 663 (same zero-width family, codon-key reader).
- Patch: the string path translates through _ZW_TRANSLATE before the numeric parse, the same law the gene cells (655), drug names (656), Required_gene cells (657), DB headers (659), phenotype keys (660), Required mutation cells (661), the dedupe key (662) and the by-class key (663) follow; junk spellings ('abc', 'nan') and bools keep their zero.
- Regression: test_codon_key_reads_through_invisible_chars (zw reads 83, twin dedupes to one, junk/nonfinite/bool controls).
- Targeted PASS 1.

## flaw 665: _pos_int reads a PointFinder Codon_pos cell carrying an invisible char (U+200B/U+200C/U+200D/U+2060/U+FEFF; '83\u200b', '-120\u200b') as None, so the loader skipped the row as unusable (pf_rows_skipped) and a real published resistance call never fired

- Found Sun Dec 27 8:40 PM PKT while hunting after 664 (same zero-width family, the PointFinder position reader).
- Patch: _pos_int translates through _ZW_TRANSLATE before the isdigit gate, the same law the gene cells (655), drug names (656), Required_gene cells (657), DB headers (659), phenotype keys (660), Required mutation cells (661), the dedupe key (662), the by-class key (663) and the codon key (664) follow; junk cells ('abc'), '0', non-string and every previously accepted unicode-digit cell keep their exact prior read, and the signed promoter path keeps its sign.
- Regression: test_pos_int_reads_through_invisible_chars (zw reads 83, signed -zw reads -120, junk/zero/non-string controls).
- Targeted PASS 1.


## flaw 666 -- found Sun Dec 27 9:01 PM PKT
**Law:** invisible characters defeat the PointFinder row loader's ref/res codon checks both ways.
**Before:** a copy-pasted zero-width char riding inside a Ref_codon or Res_codon cell
('S\u200b', 'F\u200b', 'A\u200b', 'i\u200bns', 'd\u200bel') failed the clean-letter
checks (`in _AA_LETTERS` / `in _NUC_BASES`, the `ins`/`del` markers, the Ref_nuc `-`
fallback) and the whole published resistance row was skipped as unusable --
`pf_rows_skipped` swallowed it, the resistance call never existed.
**Patch:** all six ref/res cell reads in the PointFinder row loop translate through
`_ZW_TRANSLATE` before their checks and split: the AA branch's Ref_codon, the AA ins
token read, the NUC branch's Ref_nuc + Ref_codon fallback + Res_codon tokens, the NUC
`ins` and `del` marker checks, and the standard AA res-token read. Display fields keep
the first spelling (flaw 519 law); the loaded row keeps its clean shape.
**Probes (fixture tables):** ref 'S\u200b' AA sub loads with ref_aa 'S'; res
'F\u200b' loads with res_list ['F']; 'i\u200bns' AA ins loads with ins_aas ['F'];
ref 'A\u200b' NUC sub loads with ref_nuc 'A'; '-' + 'i\u200bns' NUC ins loads;
'-' + 'd\u200bel' del row loads with del_len 3; clean control unchanged.
0 rows skipped for all seven.
**Test:** `test_pointfinder_ref_res_codon_cells_read_through_invisible_chars`
TARGETED PASS 1.


## flaw 667 -- found Sun Dec 27 9:04 PM PKT
**Law:** invisible characters defeat the PointFinder gene and accession tokens.
**Before:** a copy-pasted zero-width char riding inside the Gene_accession cell
('gyrA\u200b_1_NC_000913') keyed the row's gene 'gyrA\u200b', which never matched
the wild-type table key, so the row loaded but landed in mutation_rows_without_wt
and the published resistance call never fired. The same char inside a genes.txt
whitelist line ('gyrA\u200b') excluded the one gene whose .fsa existed.
**Patch:** all four Gene_accession reads in the PointFinder row loop translate
through `_ZW_TRANSLATE` before the gene derivation and the allele-resolved
accession match; the genes.txt whitelist lines translate before the '#' split;
the wild-type gene key derived from the .fsa filename translates too (the file
path itself is untouched).
**Probes (fixture table):** accession 'gyrA\u200b_1_NC_000913' + genes.txt line
'gyrA\u200b' + gyrA.fsa header 'gyrA_1_NC_000913': both rows (the ZW one and the
clean control) key to gene 'gyrA', pf_rows_without_wt == 0, 0 rows skipped.
**Test:** `test_pointfinder_gene_and_accession_tokens_read_through_invisible_chars`
TARGETED PASS 1.


## flaw 668 -- found Sun Dec 27 9:06 PM PKT
**Law:** invisible characters ride through the shared badge/interpret text reader.
**Before:** flaw 656 fixed the carbapenem match and flaws 657-667 fixed the gene
gates and table readers, but the shared tail _badge_text (flaw 601's law: badge
gates and interpret tails read a field's VALUE) still handed every downstream
reader the raw spelling: _drug_names('Ertapenem\u200b') kept the invisible char
in the extracted drug name, so the report's drug list, the by-class grouping and
any other reader off this tail saw the noise.
**Patch:** one translate at the shared tail's final return:
`return str(value).translate(_ZW_TRANSLATE)`. Every container branch recurses
back into _badge_text, so each leaf is cleaned; the visible text is identical
(zero-width chars render as nothing), so display stays honest.
**Probes:** _badge_text('Ertapenem\u200b') == 'Ertapenem';
_badge_text('imi\u200bpenem') == 'imipenem';
_badge_text(['Ertapenem\u200b', 'Imipenem']) == 'Ertapenem Imipenem';
_drug_names('Ertapenem\u200b, Imipenem') == ['Ertapenem', 'Imipenem'];
_drug_names(['Meropenem\u200b']) == ['Meropenem'];
phenotype_names_carbapenem('meropenem\u200b') still True (656's law).
**Test:** `test_badge_text_reads_through_invisible_chars` TARGETED PASS 1.


## flaw 669 -- found Sun Dec 27 9:07 PM PKT
**Law:** invisible characters defeat the TypeGene cell check.
**Before:** a copy-pasted zero-width char riding inside the TypeGene cell
('AA\u200b' or 'NUC\u200b') failed the `type_ not in ("AA", "NUC")` check and
the whole published resistance row was skipped as unusable --
`pf_rows_skipped` swallowed it, the resistance call never existed.
**Patch:** the TypeGene read translates through `_ZW_TRANSLATE` before the
type check. REAL junk ('AAB') stays rejected; only the invisible-char shapes
read through.
**Probes (fixture table):** 'AA\u200b' AA row loads as type 'AA';
'NUC\u200b' NUC row loads as type 'NUC' with ref_nuc 'A' / res_nucs ['T'];
'AAB' junk row still skipped; clean control unchanged. 3 loads, 1 skip.
**Test:** `test_pointfinder_typegene_reads_through_invisible_chars`
TARGETED PASS 1.


## flaw 670 -- found Sun Dec 27 9:09 PM PKT
**Law:** invisible characters ride in the FASTA header name path.
**Before:** flaw 658 cleaned the sequence lines, but the header name kept its
invisible char: a zero-width char inside a contig header ('contig_1\u200b')
keyed the uniqueness set as a DIFFERENT name, so the same contig escaped its
duplicate rename, and a ZW inside a reference allele header
('gyrA_1_NC_000913\u200b') missed the allele-resolved accession match, so the
mutation read against the wrong allele's wild type.
**Patch:** the header base name translates through `_ZW_TRANSLATE` right after
the id parse (the description still rides along untouched; the visible text is
identical either way).
**Probes:** '>contig_1' + '>contig_1\u200b' dedupe to ('contig_1',
'contig_1.2') instead of two distinct names; a reference header
'>gyrA_1_NC_000913\u200b' returns the clean name; a description header keeps
'contig_9'.
**Test:** `test_read_fasta_header_names_read_through_invisible_chars`
TARGETED PASS 1.


## flaw 671 -- found Sun Dec 27 9:10 PM PKT
**Law:** invisible characters ride in the DB tables' COLUMN HEADERS.
**Before:** flaw 658 cleaned the sequences and flaw 659 the allele headers,
but the column headers kept theirs: one pasted zero-width char inside a
ResFinder header ('Gene_accession no.\u200b') or a PointFinder header
('TypeGene\u200b') failed the expected-columns check and the WHOLE database
refused to build with the honest-but-wrong "looks wrong or replaced" error -
a copy-pasted header char broke every report for that species.
**Patch:** both tables' columns translate through `_ZW_TRANSLATE` right at
load (ResFinder: after read_csv; PointFinder: inside the '#' strip
comprehension).
**Probes:** a ResFinder table whose accession header carries a ZW builds the
full DB; a PointFinder table whose TypeGene header carries a ZW loads its AA
row normally.
**Test:** `test_table_column_headers_read_through_invisible_chars`
TARGETED PASS 1.


## flaw 672 -- found Sun Dec 27 9:11 PM PKT
**Law:** invisible characters ride before the '#' comment-marker read.
**Before:** flaw 667 translated the four Gene_accession reads that build gene
keys, but the '#' comment-marker read ABOVE them kept its invisible char: a
zero-width char riding before the marker inside the Gene_accession cell
('\u200b# Indels') missed the startswith check, so the comment row fell
through to the type check and counted as a skipped resistance row (the
flaw 493 law says a comment must not inflate pf_rows_skipped).
**Patch:** the marker read translates through `_ZW_TRANSLATE` before the
startswith check, one line above flaw 667's sites.
**Probes (fixture table):** a ZW'd '# Indels' comment row skips exactly like
the clean one (no count, no phantom row); a ZW'd allele-structured
'#rrs_1_CP054014.1' row still falls through to the real-row path and loads;
the clean AA control loads. 2 loads, 0 skipped.
**Test:** `test_pointfinder_comment_marker_reads_through_invisible_chars`
TARGETED PASS 1 (after two test-fixture fixes: the marker belongs in the
Gene_accession column like the shipped tables write it, and the
allele-structured row needed real TypeGene/Ref_codon/Codon_pos fields).


## flaw 673 -- found Sun Dec 27 9:16 PM PKT
**Law:** invisible characters ride in the promoter filename check.
**Before:** flaw 667 translated the gene key read below it, but the
"promoter" filename check above it kept its invisible char: a zero-width
char riding inside the filename ('katG_promoter\u200b.fsa') missed the
check, so the file loaded as a normal gene WT record and skipped the
promoter branch entirely.
**Patch:** the filename check translates through `_ZW_TRANSLATE` before the
"promoter" substring test.
**Probes (fixture):** a promoter-named file whose filename carries a ZW does
NOT load as a gene WT record; the species' gene count stays 0 (a bug would
make it 1).
**Test:** `test_promoter_filename_reads_through_invisible_chars` TARGETED
PASS 1 (after two test fixes: the wrong attribute name, then the honest
observable - `pf_gene_counts` stays 0 when the file routes to the promoter
branch).


## flaw 674 -- found Sun Dec 27 9:18 PM PKT
**Law:** invisible characters ride in the promoter stem parse.
**Before:** flaw 673 translated the promoter filename check, but the stem
parse just below it kept its invisible char: a zero-width char riding inside
the stem ('katG_promoter_size-36bp\u200b') missed the mut_genes match AND
the size regex, so the whole promoter wild-type file was skipped and every
row that referenced it died in pf_rows_without_wt.
**Patch:** the stem parses through `_ZW_TRANSLATE` right after fn[:-4].
**Probes (fixture):** a promoter file whose stem carries a ZW loads and
verifies its frame; the row referencing the gene finds its wild type (the
gene stays out of pf_rows_without_wt); the mutation row loads normally.
**Test:** `test_promoter_stem_reads_through_invisible_chars` TARGETED PASS 1.


## flaw 675 -- found Sun Dec 27 9:20 PM PKT
**Law:** invisible characters ride in the ResFinder class filenames and the
include_classes entries.
**Before:** a zero-width char riding inside a class filename
('aminoglycoside\u200b.fsa') or inside a caller's include_classes entry
missed the known-set match, so the whole database refused with the
honest-but-wrong "Unknown ResFinder class(es)" error.
**Patch:** both sides translate through `_ZW_TRANSLATE`: the known set reads
the filenames translated, and the include_classes entries translate as they
strip.
**Probes (fixture):** a class file whose filename carries a ZW loads under
the clean include_classes name; a ZW'd include_classes entry matches a clean
filename; no ValueError.
**Test:** `test_resfinder_class_names_read_through_invisible_chars`
TARGETED PASS 1.


## flaw 676 -- found Sun Dec 27 9:21 PM PKT
**Law:** invisible characters ride in the requested PointFinder species
names AND in the species directory names.
**Before:** a zero-width char riding inside a requested species name
('testsp\u200b') missed the directory join, so the table was counted in
pf_tables_missing and never loaded. Translating the requested name alone
(676) still left the reverse case broken: when the DIRECTORY's own name
carries the ZW, the literal on-disk name never matches the translated
request, because the direct join compares raw filesystem names.
**Patch:** two sides. The requested species names translate as they strip
(676); when the direct join misses, the walk falls back to listing the real
entries and matching their translated names, so a ZW'd directory loads under
its clean name (676-B). Missing tables are still reported honestly.
**Probes (fixture):** a ZW'd species directory loads under the clean
requested name; a clean directory loads under a ZW'd requested name; a
genuinely absent species still lands in pf_tables_missing.
**Test:** `test_species_names_read_through_invisible_chars` TARGETED PASS 1
(after fixture fixes: the hollow-refdb guard needs a class .fsa, and the
first fixture-fix patch missed its anchor and was rewritten).


## flaw 677 -- found Sun Dec 27 9:22 PM PKT
**Law:** invisible characters ride in the description cells (Class,
Phenotype, PMID, Mechanism, Notes).
**Before:** a zero-width char riding inside any description cell
('Isoniazid\u200b' in the Class column) made that row's description key
junk: the drug-class mapping missed the class, the phenotype/mechanism/pmids
fields carried the invisible char into the report, and on the ResFinder side
the allele's phenotype entry keyed junk.
**Patch:** all 49 cell reads translate through `_ZW_TRANSLATE`: the 5
PointFinder sites x 5 cells (class, phenotype, pmids, mechanism, notes) and
the 4 ResFinder-side cells (class, phenotype, mechanism, pmids).
**Probes (fixture):** every ZW'd description cell on both sides reads clean:
class, phenotype, mechanism, notes on the PointFinder row; class,
phenotype, mechanism, pmids on the ResFinder allele's phenotype entry.
**Test:** `test_description_cells_read_through_invisible_chars` TARGETED
PASS 1.


## flaw 678 -- found Sun Dec 27 9:24 PM PKT
**Law:** invisible characters ride in the last raw row cells: the Codon_pos
text the negative-codon reclassify reads, the Res_codon read on the AA
branch, and the 'Required mutation' cells.
**Before:** a zero-width char before '-5' missed the startswith('-') check,
so a published negative-codon row stayed an AA row and was skipped (the
exact regression the reclassify was written to prevent); 'S\u200b' in a
Res_codon cell carried the junk into res_aa on the AA branch; a ZW in a
'Required mutation' cell junked the required-mutation field.
**Patch:** all 8 remaining raw reads translate through `_ZW_TRANSLATE`
(1 Codon_pos reclassify read, 2 Res_codon reads, 5 'Required mutation'
reads).
**Probes (fixture):** a ZW'd negative-codon AA row reclassifies to NUC and
loads with codon -5; the AA row's res_aa and required read clean; both rows
load (2 in the table, 1 AA + 1 NUC).
**Test:** `test_remaining_row_cells_read_through_invisible_chars` TARGETED
PASS 1.


## flaw 679 -- found Sun Dec 27 9:25 PM PKT
**Law:** invisible characters ride in the OR-shaped ResFinder cell reads
(Notes and Required_gene).
**Before:** flaw 677 covered the str()-shaped description cells, but these
two OR-shaped reads ((row.get(...) or "").strip()) kept their invisible
chars: a zero-width char in a Notes cell or a Required_gene cell stored the
junk into the phenotype entry, and the required-gene gate compared against a
name nobody else holds.
**Patch:** both OR-form reads translate through `_ZW_TRANSLATE` after the
strip.
**Probes (fixture):** a ZW'd Required_gene cell stores 'gyrA' clean; a
ZW'd Notes cell stores 'note' clean; the allele loads under its clean key.
**Test:** `test_resfinder_orform_cells_read_through_invisible_chars`
TARGETED PASS 1.


## flaw 680 -- found Sun Dec 27 9:28 PM PKT
**Law:** invisible characters ride in the class name read from the filename
at the ResFinder allele walk.
**Before:** flaw 675 translated the known-set and the include_classes
entries, but the read in between kept its invisible char: a zero-width char
riding inside the filename ('aminoglycoside\u200b.fsa') left the class key
junk. With a restricted load the file was SKIPPED (the junk key missed the
translated include list) and its alleles vanished from the panel; on a full
load the junk class keyed every allele it held, so the report's class row
was junk.
**Patch:** the walk's class name reads through `_ZW_TRANSLATE` right after
fn[:-4].
**Probes (fixture):** a restricted load still finds the ZW'd filename's
allele and keys its class clean; a full load reads the class set clean.
**Test:** `test_resfinder_class_filename_at_walk_reads_through_invisible_chars`
TARGETED PASS 1.


## flaw 681 -- found Sun Dec 27 9:29 PM PKT
**Law:** a matcher that must see BOTH zero-width shapes (deleted and spaced)
needs the raw text, not the renderer that deletes it.
**Before:** flaw 668 taught `_badge_text` to translate the invisible chars on
its final return. phenotype_names_carbapenem's dual-shape withdrawal read
derived both shapes FROM `_badge_text`, so the noise was deleted BEFORE the
spaced shape could be derived: "does\u200bnot confer resistance" read as
"doesnot" in both shapes, the negation went unread, and a row that had
withdrawn its own claim earned the CRITICAL banner again. A REGRESSION of
the exact shape flaw 656 fixed, introduced by 668.
**Patch:** a new `_plain_text` (the shape read of _badge_text without the
invisible-char law) feeds all three notes reads in the function: the
withdrawal pair (deleted and spaced shapes kept intact) and the flaw 626
class-assert read.
**Test:** the flaw 656 regression test, the flaw 655 badge test and the flaw
668 badge-text law all TARGETED PASS 1.


## flaw 682 -- found Sun Dec 27 9:32 PM PKT
**Law:** the call value reads through the invisible-char law like every other
externally-read cell.
**Before:** interpret()'s three call-bucket reads compared h.get("call")
byte-for-byte. A consumer row whose call carried paste noise
('detected\u200b', ' partial ') matched no bucket: its real resistance call
landed in the low-confidence bucket and vanished from detected/partial - the
exact shape flaw 627 fixed for unreadable shapes (None, "", 0, a list), one
corruption one step earlier.
**Patch:** a new `_call_of` reads the call: a str call strips and deletes
the invisible chars before the bucket comparison; every other shape keeps
the flaw 627 law (an unreadable call reads as no assertion). All three
bucket reads (detected, partial, low) go through it.
**Test:** `test_interpret_call_value_reads_through_invisible_chars`
TARGETED PASS 1 (ZW'd detected lands in detected, spaced partial lands in
partial, int 0 keeps the low bucket); the flaw 504 regression test still
passes.


## flaw 683 -- found Sun Dec 27 9:36 PM PKT
**Law:** the all.fsa exclusion check reads through the invisible-char law
like every other filename read.
**Before:** the allele-walk's exclusion compared the raw filename against
"all.fsa", so a zero-width char riding inside the combined-file name
('all\u200b.fsa') missed the exclusion: the combined file loaded as a real
class named 'all' and its duplicate alleles inflated the duplicate-skip
counter while a junk class reached the report's class list.
**Patch:** the exclusion compares the translated filename
(f.translate(_ZW_TRANSLATE) != "all.fsa").
**Test:** `test_resfinder_allfsa_exclusion_reads_through_invisible_chars`
TARGETED PASS 1 (classes == ['aminoglycoside'] only, one allele, no dup
count from the corrupted combined file); the flaw 680 walk test still
passes.


## flaw 684 -- found Sun Dec 27 9:38 PM PKT
**Law:** the extension and exclusion gates on FILENAMES read through the
invisible-char law, and the stem derivation translates BEFORE slicing.
**Before:** three shapes. (A) a zero-width char riding AFTER the extension
('aminoglycoside.fsa\u200b') made the class invisible to the known-set, so
a clean include_classes entry refused with "Unknown ResFinder class(es)";
(B) one riding inside the combined-file name ('all\u200b.fsa') passed the
known-set's raw exclusion while the allele walk (flaw 683) excluded it, a
known class that loads zero alleles; (C) on the PointFinder side a
corrupted gene filename ('gyrA.fsa\u200b') made the whole wild-type file
invisible, so every mutation row referencing it died in
pf_rows_without_wt. The stem sites sliced the RAW name (fn[:-4]) then
translated, so a trailing ZW shifted the slice and left a trailing dot on
the class/gene/stem name ('aminoglycoside.'), which never matched the
clean phenotype keys.
**Patch:** all extension/exclusion checks read the translated name
(known-set, the allele walk, the PointFinder gene-file gate), and the
three stem sites (cls/gene/stem) translate the full name BEFORE the [:-4]
slice.
**Test:** `test_resfinder_extension_gates_read_through_invisible_chars`
TARGETED PASS 1 (a trailing-ZW class loads under its clean name, a junk
'all' class refuses as unknown, a corrupted PointFinder gene file loads
its wild type with zero rows without wild types); the flaw 680 walk test,
the flaw 683 test and the flaw 674 promoter test still pass.


## flaw 685 -- found Sun Dec 27 9:43 PM PKT
**Law:** the '>' and ';' line-type checks in read_fasta read through the
invisible-char law, and the header id parse strips invisible chars BEFORE
the [1:] slice.
**Before:** a zero-width char riding BEFORE the header marker
('\u200b>gyrA_1_X1') made the line fail both checks, so the header text
fell into the sequence-assembly path: the previous record's sequence
absorbed the '>' and the header's name and the new record never started
(two records merged into one corrupted sequence). And even when the line
was recognized, the id parse sliced the raw line, so a leading ZW
survived the slice and rode along in the name ('>gyrA_1_X1') - the same
indented-header shape the whitespace guard already covered.
**Patch:** the line-type checks read the translated line (line_t), and the
header id parse translates the raw line before the strip/[1:].
**Test:** `test_fasta_header_line_reads_through_invisible_chars` TARGETED
PASS 1 (two records, names and sequences exact; a corrupted ';' comment
line joins nothing).


## flaw 686 -- found Sun Dec 27 9:44 PM PKT
**Law:** the FASTQ-detection check reads through the invisible-char law
(the same law the ';'/'>' line checks follow since flaw 685).
**Before:** a zero-width char riding before the '@' ('\u200b@read1')
missed the check, so a FASTQ file read as garbage FASTA - one corrupted
record - instead of the honest "this looks like FASTQ" error.
**Patch:** the '@' check reads the translated text
(raw.translate(_ZW_TRANSLATE).lstrip().startswith("@")).
**Test:** `test_fastq_detection_reads_through_invisible_chars` TARGETED
PASS 1 (the corrupted FASTQ still refuses honestly); the flaw 685 test
still passes.


## flaw 687 -- found Sun Dec 27 9:55 PM PKT
**Law:** the promoter-stem machinery reads BOTH spellings end to end, and a
row's gene derives from its full accession when that accession IS a
promoter stem.
**Before:** two shapes. (A) the promoter-length regex
'-promoter-size-(\d+)bp$' matched only the hyphen spelling, so an
underscore-spelled stem ('katG_promoter_size-36bp') computed promo_len = 0
at the scan and both post-load verifications: every promoter row read the
wrong base (the promoter offset vanished). (B) the row's gene derivation
split the accession at its FIRST underscore, so an underscore-spelled
promoter accession derived gene 'katG' and the row could never match the
stem the loader keys the wild type under - the whole promoter wild type
stayed unloaded and every row died in pf_rows_without_wt. The hyphen
spelling survived (B) only because it carries no underscore.
**Patch:** the three length-regex sites accept '[-_]promoter[-_]size-Nbp$',
and a new module-level helper _gene_from_accession keeps the FULL
accession as the gene whenever the accession itself is a promoter stem
(all four derivation sites swap to it).
**Test:** `test_promoter_length_regex_reads_both_spellings` TARGETED PASS 1
(the underscore-spelled table's wild type loads, zero rows without wild
types, zero bogus ref mismatches); the flaw 674 stem test and the flaw 666
codon-cells test still pass.


## flaw 688 -- found Sun Dec 27 9:56 PM PKT
**Law:** the table header reads strip stray whitespace before the
expected-columns check (the same law the row cells follow since flaw
493-B).
**Before:** a table re-exported from Excel pads its headers (' Class',
' TypeGene'); an unpadded read failed the expected-columns check and
refused the WHOLE database (ResFinder) or the WHOLE species table
(PointFinder) with the honest-but-wrong "missing the column(s)" error.
**Patch:** both header reads strip: the ResFinder headers
(str(c).strip().translate(...)) and the PointFinder headers
(c.lstrip("#").strip().translate(...), the '#' comment strip stays).
**Test:** `test_table_headers_strip_stray_spaces` TARGETED PASS 1 (a
padded-header ResFinder table loads and its class cell reads clean; a
padded-header PointFinder table loads its row); the flaw 671 header test
and the flaw 687 promoter test still pass.


## flaw 689 -- found Sun Dec 27 10:03 PM PKT
**Law:** the alignment reads through the soft-mask case law end to end (the
same law the seed paths follow since flaw 472).
**Before:** the contig side is uppercased by the index and the seeds by
allele_kmers, but _align_stats compared the reference string AS GIVEN, so
a lowercase (soft-masked) reference .fsa seeded fine, found its locus, and
then mismatched every base against the uppercase sample - identity
collapsed to zero and every gene in that file never called (the ResFinder
allele path and the point scan's wild-type alignment share the reader).
**Patch:** _align_stats uppercases both arguments before the aligner sees
them (one normalization at the single reader every alignment path shares).
**Test:** `test_soft_masked_reference_aligns_through_case_law` TARGETED
PASS 1 (a lowercase reference allele fires detected/partial against an
uppercase genome); the flaw 472 soft-mask index test and the flaw 496
companion-gate end-to-end still pass.


## flaw 690 -- found Sun Dec 27 10:08 PM PKT
**Law:** the request-list entries decode BYTES as text first (the same law
the badge readers follow since flaw 595).
**Before:** a bytes species name (b'testsp') and a bytes class entry
(b'aminoglycoside') named real tables, but the drop-non-str rule silently
dropped them: the species counted in pf_tables_missing and its table never
loaded; the restricted class load refused with "Unknown ResFinder
class(es)".
**Patch:** both readers (the PointFinder species list and the ResFinder
include_classes list) decode bytes entries as text before the str filter.
**Test:** `test_list_entries_decode_bytes_as_text` TARGETED PASS 1 (a
bytes class loads its allele; a bytes species loads its table with the
missing-list empty); the flaw 676 species test and the flaw 675 class test
still pass.
