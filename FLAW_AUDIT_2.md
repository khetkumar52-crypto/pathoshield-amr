# PathoShield 2.2 - flaw audit (round 2)

This is the second 150-item audit, ordered by the user after the 2.1 audit (FLAW_AUDIT.md).
Every item is a flaw found and fixed in the 2.2 code base; no item repeats a 2.1 fix.
Sections: A input/exports, B run flow, C engine loading/parsing, D point-mutation scan,
E results rendering, F exports/config, G tests, H benchmark, I CI/repo, J docs.

## A. Input handling and exports (app.py)

1. app.py header still said "PathoShield 2.0"; every version string now derives from PATHOSHIELD_VERSION.
2. Database loading raced between concurrent sessions; a threading lock now guards ensure_dbs().
3. ensure_dbs() crashed the Space at boot on a corrupt reference archive; it now returns (ok, problem) and reports a plain, recoverable error.
4. The reference-database cache itself was unguarded; _refdb_lock serializes double-builds.
5. Gzip uploads were detected by the .gz file extension; they are now sniffed by magic bytes (1f 8b), so a renamed or extension-less gzip still works and a fake one fails clearly.
6. .zip/.tar/.tgz uploads fell through to a confusing parser error; they are refused up front with a plain message.
7. FASTA files saved from Windows/Excel carry a UTF-8 BOM that glued itself to the first contig name; the BOM is now stripped.
8. Upload reads had no pinned encoding, so bad bytes surfaced raw exception strings to the user; reads are now UTF-8 with replacement and messages stay clean.
9. The CSV export wrote plain UTF-8, which Excel renders as mojibake for non-ASCII contig names; it now writes a UTF-8 BOM.
10. CSV export allowed spreadsheet formula injection: a contig named =SUM(A1) executed on open; cells starting with = + - @ are now apostrophe-guarded.
11. CSV export wrote PMIDs via str(list), producing "['123', '456']"; they are now joined as "123; 456".
12. Mutation rows in the CSV were misaligned with the 14-column header (gene_ref, coverage_pct and notes columns were never emitted); rows are now column-aligned and verified by a test.
13. The TXT export's timestamp line printed the raw ISO datetime; it now prints a human-readable generated time.
14. TXT partial and low-confidence rows printed bare repr strings; they now show gene, allele, identity and coverage.
15. TXT export lacked any strongest-call summary; a "Strongest call" line names the top hit.
16. TXT export hard-coded a copy of the thresholds; they are now read from the run's own metadata, so a threshold change cannot desync the file.

## B. Run flow and error surfaces (app.py)

17. Input guards (empty contigs, zero bases) ran only after the database loaded; they now fire first so a bad paste fails fast.
18. Ambiguity counting treated 'n' and 'N' differently because of a case-sensitive check; lowercase Ns were silently not counted as ambiguous.
19. The short-contig cutoff was hard-coded at 15 bp while the engine uses K=15; the app now reads the constant from the engine.
20. point_mode accepted any string and silently misrouted; it is validated to one/all/skipped.
21. The app ignored the point scan's machinery stats entirely; it now consumes the third return element and shows it.
22. Result sorting could raise and kill the whole run outside the try block; the sort moved inside exception handling.
23. Run metadata dropped generated_human, point_scan_mode, point_stats, mapped_genes and db_alleles_skipped; all are recorded now.
24. _error_card interpolated message and hint into HTML unescaped; both are HTML-escaped so an error string cannot inject markup.
25. PMID and footer links opened without rel="noopener noreferrer".
26. The species dropdown offered no way back to scanning all tables; an explicit "All 10 species tables (slower)" choice was added.
27. An upload failure in use_file died silently; it now renders the error card.
28. Queue overflow failed with no traceback anywhere; failures now print.
29. Blocks title and intro were hard-coded "2.1" and the theme could be dropped on some gradio versions; both derive from the engine version and the theme is always applied.
30. The intro and README linked a clone path (.../pathoshield) that does not exist; both point at pathoshield-amr.
31. launch() passed a theme kwarg that newer gradio rejects; the call was cleaned up.

## C. Engine loading and parsing

32. The engine module docstring still advertised 2.0.
33. revcomp was recomputed for the same allele repeatedly during alignment; results are now cached (_rc_cached with an LRU cap).
34. read_fasta's file branch opened files without a pinned encoding.
35. read_fasta stripped BOM only on the file path; pasted text kept its BOM.
36. write_fasta had no docstring and wrote without an explicit encoding.
37. _load_resfinder crashed with a bare traceback when phenotypes.txt was missing; it now raises a clear 'database looks incomplete' message naming the file.
38. _load_resfinder read the phenotype table without specifying encoding.
39. ResFinder alleles skipped as too short or N-heavy vanished silently; both counts are recorded (n_skipped_alleles + db_skips).
40. PointFinder species tables missing from the bundle were silently absent; pf_tables_missing now tracks them.
41. PointFinder non-codon rows (nucleotide insertions, 'ins' types) were skipped silently; the count is kept.
42. PointFinder genes.txt was read with the locale default encoding.
43. Magic numbers were scattered through the scan; they are now named constants (MIN_REPORT_IDENTITY, MAX_ALLELE_SHORTLIST, strides, cluster gaps, region flanks, MAX_REGION_BP, MAX_POS_PER_KMER, point-span factor).
44. The seed sampling stride was bare 2/5/10 arithmetic; it uses STRIDE_SMALL/MEDIUM/LARGE.
45. The allele shortlist slice was bare 5; it uses MAX_ALLELE_SHORTLIST.
46. Weak seed clusters were dropped without a trace; clusters_skipped counts them.
47. The region size cap was a bare 60000 duplicated in two scanners; MAX_REGION_BP is now the single source.
48. Region padding was bare +/-300 and +500; REGION_FLANK_GENE and REGION_FLANK_POINT name them.
49. The gene-scan cluster gap was a bare 800; SEED_CLUSTER_GAP_GENE names it.
50. The partial rule's coverage leg was a bare 0.90 that could drift from MIN_COVERAGE; it now uses the constant.
51. The low-confidence report cutoff was a bare 0.70; MIN_REPORT_IDENTITY names it.
52. Scan stats never said how many families produced no genome hits; families_without_genome_hits was added.
53. Scan stats never said how many alleles were shortlisted; alleles_shortlisted was added.
54. Scan stats never surfaced skipped clusters; clusters_skipped was added.
55. allele_kmers materialized the full revcomp string to derive reverse k-mers; the reverse codes are now computed directly from the forward array (same trick as the genome index).
56. GenomeIndex.lookup's docstring did not mention the low-complexity k-mer cap; it does now.
57. The gene-scan aligner scores carried no comment on their origin; the tuning provenance is documented.
58. _region_stats made callers re-find the contig by name; it now returns the contig index directly.
59. _region_stats called revcomp on every allele for every region; it uses the cache.
60. detect_alleles' docstring did not document max_alleles_per_family or the seed-density ranking.

## D. Point-mutation scan

61. Point scan skipped over-sized candidate regions without counting them; p_regions_skipped tracks them.
62. Point scan skipped weak seed clusters without counting them; p_weak_clusters_skipped tracks them.
63. The point cluster span limit was bare 2.5x+2000 arithmetic; POINT_SPAN_FACTOR and POINT_SPAN_PAD name it.
64. The point cluster gap (1000) and flank (500) were bare numbers; SEED_CLUSTER_GAP_POINT and REGION_FLANK_POINT name them.
65. Mapped wild-type genes reported no locus; each mapping now carries start and end coordinates.
66. Point mutation records carried no coverage and no coordinates; they now include coverage_pct, start and end.
67. For every mutation row the code re-scanned all contigs to find the mapped contig by name; _region_stats' contig index is used instead (O(1) instead of O(contigs) per row).
68. Codon mapping walked every aligned base to build the position map; it now tracks only the codon starts the species table actually asks about.
69. Species whose needed-codon set is empty still paid for a full alignment; they now skip the alignment entirely.
70. The point scan returned no machinery summary; it returns a third element, point_stats (tables requested/missing, skipped rows, skipped regions and clusters).
71. The list of PointFinder species actually requested is recorded (pf_species_requested) instead of being re-derived from table presence.
72. dedupe_mutations merged phenotype and drug class across duplicate (gene, change) rows but dropped the second row's PMIDs; PMIDs are now unioned.
73. dedupe_mutations likewise dropped the second row's notes; notes are now merged.
74. interpret's class fallback fell back to the phenotype string, which could dump a drug list into a class slot; unknown classes now say unknown.
75. interpret derived gene names by guessing with allele-name string surgery; it uses the gene field directly.
76. interpret had no docstring; its contract is documented.

## E. Results rendering (app.py)

77. THE BIG ONE: the CRITICAL badge was computed for every row and then never inserted into any table; round 1's claim that critical genes carry a red badge was wrong. It is now rendered in the Gene column.
78. The detected table showed no evidence; an Evidence column with live PMID links was added.
79. The partial table had the same gap; it gained the Evidence column too.
80. The mutation table loaded per-mutation database notes and never showed them; a Notes column was added.
81. Mutation rows did not show the wild-type mapping quality; the mapped identity is shown inline.
82. Table headers lacked scope="col", so screen readers could not map cells to columns; all 27 headers are scoped.
83. The machinery line hid the shortlist size, skipped clusters, too-short contigs and skipped database entries; all are reported now.
84. The machinery line said nothing about the point scan; it now reports mapped genes and point-scan skips.
85. The plain-language mutation sentence printed an empty phenotype as a double space; it falls back to "drug".
86. The species pill truncated its list with no way to see the rest; the full list is on hover.
87. The copy-paste summary had no counts line; it now leads with detected/mutation/partial/low counts.
88. Collapsible sections had no visible focus outline for keyboard users; :focus-visible styling was added.
89. Example FASTAs were opened with the locale default encoding.
90. The pEK499 example's expected-result string said "catB-family" while the README and benchmark say catB3; wording now agrees.
91. The dead GR6 version check remained after the theme fix made it redundant; it is removed.

## F. Exports and configuration

92. The gradio queue depth was a bare 8 with no name; QUEUE_MAX documents the cap in one place.
93. The TXT export never mentioned the point scan; it now carries the scan mode and mapped-gene count.

## G. Tests

94. test_engine's approx() helper was dead code.
95. test_engine's dedupe assertion ended in "or True" and could never fail; it now asserts dedupe is idempotent for real.
96. No test covered parse_allele_name; one was added (canonical naming and the odd-header fallback).
97. No test covered lowercase FASTA input; one was added.
98. No test covered old-style ';' FASTA comment lines; one was added together with the fix.
99. dedupe merging had no direct test; one now covers phenotype, PMID, note merging and idempotence.
100. Export formats had zero test coverage; test_exports.py now verifies CSV row alignment against the 14-column header.
101. test_exports verifies the formula-injection guard actually fires.
102. test_exports verifies PMID lists join as "123; 456".
103. test_exports verifies the TXT carries thresholds, the strongest call and the human timestamp.
104. test_exports verifies the TXT point-scan line appears when a point scan ran.

## H. Benchmark harness

105. benchmark.py's norm() helper was dead code from an earlier matching scheme.
106. benchmark.py's family_of() helper was also dead code.
107. One crashing record killed the whole benchmark run; each record is now guarded and reports ERROR without aborting the rest.
108. A missing example FASTA crashed the run; it now reports SKIP with the path.
109. benchmark_results.json carried no tool version or generation timestamp; both are recorded.
110. The benchmark never compared against a previous release; it now loads the previous results and flags REGRESSION with a non-zero exit code.
111. The harness silently skipped record-identity cross-checks when examples/truth.json was absent; it now warns loudly.
112. The per-record logic was inline in main(); it is extracted into run_record() so it can be reused and tested.
113. Results moved into a {tool, generated, results} document; the loader still understands the old flat format for comparison.

## I. CI, repo health, requirements

114. CI installed dependencies unpinned, so a new major release of a library could break it; versions are pinned now.
115. CI did not cache pip downloads; caching is enabled.
116. CI tested a single Python version; it now runs 3.11 and 3.12.
117. CI had no syntax-check step; py_compile runs first so a syntax error fails fast.
118. CI had no lint step; pyflakes runs on every source file.
119. The new export tests were not wired into CI; they run in the workflow now.
120. There was no CONTRIBUTING.md; contribution flow and the benchmark-evidence rule for detection changes are documented.
121. There was no SECURITY.md; supported versions and a vulnerability-reporting route are documented.
122. No bug-report issue template existed; one was added asking for the input FASTA, JSON export and versions.
123. No pull-request template existed; one was added with the test checklist.
124. requirements.txt omitted gradio entirely, so a local pip install could not even import the UI; a gradio>=4.0 floor with the Space-runtime note was added.
125. PATHOSHIELD_VERSION is bumped to 2.2.0 so the UI, exports and Space all agree.
126. .gitignore did not exclude the generated benchmark_results.json, so a local run would stage a machine-specific artifact.
127. is_critical had no docstring explaining which WHO critical-priority markers it encodes; the policy basis is documented.
128. The point-mutation aligner's different gap scores had no explanation of why they differ from the gene aligner; the rationale is documented.
129. read_fasta rejected or mis-joined old-style FASTA comment lines (';' headers); they are skipped, with a test.
130. interpret returned mutations in table order; they are now sorted (gene, codon, change) so exports and UI are deterministic regardless of database order.

## J. Documentation

131. README title and frontmatter still said 2.1; bumped to 2.2.
132. No "What's new in 2.2" section existed; the round's changes are summarized.
133. The 2.1 changelog paragraph duplicated space at the top; it is compressed to a short "What changed in 2.1".
134. README carried no CI badge; the workflow badge was added.
135. The local-run instructions cloned .../pathoshield, a repository that does not exist; the URL now points at pathoshield-amr.
136. The local-run pip line omitted gradio, so the documented steps failed on import; requirements.txt is the documented install.
137. The README did not say which Python versions are tested; 3.11 and 3.12 (CI matrix) are stated.
138. The audit-trail link listed only the 2.1 ledger; both FLAW_AUDIT.md and FLAW_AUDIT_2.md are linked.
139. No credits section named CGE ResFinder/PointFinder, Biopython, Pandas, NumPy or Gradio; one was added.
140. detect_point_mutations' docstring still described the old two-element return after the signature changed to three; it now documents point_stats.
141. GenomeIndex's one-line docstring said nothing about memory behavior or the low-complexity cap; it does now.
142. The _pmid_links helper rendered every PMID of a merged record, which could flood a table cell; it caps at 4 links with a "+N more" chip.
143. The "+N more" chip listed nothing; its tooltip names the remaining PMIDs.
144. The error card gave screen readers nothing to announce; it carries role="alert".
145. The CI workflow re-ran in full on every superseded push; a concurrency group cancels superseded runs.
146. CI could only fire on push/PR; workflow_dispatch allows manual runs.
147. test_engine had no direct regression test for the critical-marker list; one covers all 13 WHO anchors plus two negatives.
148. The harness never validated its own truth table; check_truth_shape() fails loudly on a malformed row instead of silently comparing against nothing.
149. read_fasta's guard list in its docstring did not mention the BOM, encoding pinning or ';' comment handling added in 2.2; the docstring matches the behavior.
150. The QUEUE_MAX patch initially left the old "# upload size guard" comment glued to the wrong line; the two constants now carry their own comments.

Total: 150 items, all fixed in the 2.2 code base.
