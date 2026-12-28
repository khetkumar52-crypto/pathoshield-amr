## flaw 691 (Sun Dec 27, 2026 ~10:14 PM PKT) - the union fields' case-folds read through the invisible-char law
WHERE: dedupe_mutations' four union lanes in pathoshield_engine.py - the comma unions
(phenotype/drug_class/mechanism, the flaw 423/510/519 rebuild), the PMIDs union
(flaw 468's rebuild lane), the notes union (flaw 468) and the species_ref union
(flaw 646). Each builds a membership map keyed by t.lower() (pmids: exact q).
LAW: flaw 662 put the invisible-char law into the dedupe KEY (gene/change) but the
union VALUES' case-fold still carried the noise: a table spelling its class
"Quinolone\u200b" while another says "quinolone" is the same value, and .lower()
alone left U+200B in the fold, so the membership check keyed them apart and the
merged export read "Quinolone, Quinolone" with one invisible copy - same story for
a phenotype drug, a mechanism, a note, a PMID and a species ref (the exact shapes
the 519/468/646 laws exist to merge). FIX: every fold key in all four lanes
translates through _ZW_TRANSLATE before the lower/exact compare, and the stored
token is the cleaned spelling too (the flaw 668 display law: invisible chars render
as nothing, so the visible text is identical and nothing is lost; first-seen raw
casing still wins via setdefault). TEST: test_dedupe_union_folds_read_through_invisible_chars
(two same-key rows whose drug_class/phenotype/mechanism/notes/species_ref/pmids all
carry the invisible variant: one merged row, every cell clean; sanity: a genuinely
different second class still unions). TARGETED PASS x3.
## flaw 692 (Sun Dec 27, 2026 ~10:21 PM PKT) - the upload probe's FASTA/FASTQ detection reads through the invisible-char law
WHERE: app.py read_upload's paste-vs-FASTA probe (the legacy ';' filter, the
probe.startswith(">") and probe.startswith("@") checks).
LAW: read_fasta's own line-type checks read the translated line (flaw 685's
header law, flaw 686's FASTQ '@' law), but the UPLOAD path's probe joined the
raw lines and checked them untranslated: a zero-width char riding BEFORE the
'>' header ('\u200b>chr1') made the probe see a non-FASTA file, and
read_upload refused an upload whose paste-path twin parses fine - the same
file accepted or refused depending on the door it came in through. FIX: the
probe string translates through _ZW_TRANSLATE (imported from the engine)
before the startswith checks; the text itself is untouched (read_fasta cleans
it at its own readers, so the parse is unchanged). TEST:
test_read_upload_probe_reads_through_invisible_chars (the ZW-prefixed header
upload now parses; the ZW-prefixed FASTQ still reads as FASTQ; a clean file
still parses). TARGETED PASS x3.
## flaw 693 (Sun Dec 27, 2026 ~10:24 PM PKT) - the machinery note's two codon counts read through the flaw 603 law
WHERE: app.py render_results, the mapped-genes machinery note that renders when the
point scan ran and mapped genes exist but no resistance point mutation fired - the
two codon-count reads (_stops / codons_read_stop, codons_read_other).
LAW: flaw 603 gave the machinery note's counts the _mach_count law (a container
count reads as the site's fallback, a whole float its int, a bool not a number),
covering the mutation_calls / alignment counts; these TWO codon counts read the
raw .get() values, so a container count rendered "['12'] codon read(s)", a bytes
count "b'18'" and a bool "True codon read(s)" - the exact shape leak flaw 603
closed one note over. FIX: both counts read through _mach_count(..., 0); an
unreadable count reads as 0, and a 0 stop count skips its sentence entirely (a 0
count means no reads happened), the same honest render a real 0 already got.
TEST: test_render_results_codon_counts_read_the_mach_count_law (the corrupted
container/bool counts render no shape junk and no fabricated sentences; a real
12/4 pair still renders). TARGETED PASS x3.
## flaw 694 (Sun Dec 27, 2026 ~10:28 PM PKT) - the usable-mutation-row reader's string items read through the invisible-char law
WHERE: _usable_mut_rows in pathoshield_engine.py - the consumer-row boundary the
578/579 laws built: the metadata loop (acc/class/phenotype/mechanism/pmids/
notes/ref_nuc), the res_list / res_nucs / del_alts / ins_aas item filters and
ref_aa.
LAW: the 578/579 laws read those fields' SHAPES (bytes decode, containers empty,
missing empty) but their STRING items kept the raw spelling: a hand-rebuilt table
whose res token spells "del\u200b" or whose res_nuc/ref_aa carries one zero-width
char never matched the clean comparison downstream (the del branch's
str(x).strip().lower() and the base/AA letter checks), so the row's own claim
went unread and the codon read wild-type - a real resistance call lost, the same
loss shape flaw 669 closed for the TypeGene cell. The loader already translates
the shipped tables' cells at their source; this cleans the consumer rows those
laws let through. FIX: every string the reader keeps translates through
_ZW_TRANSLATE (metadata str items, res_list/res_nucs/del_alts/ins_aas items,
ref_aa); the container and bytes laws are unchanged. TEST:
test_usable_mut_rows_items_read_through_invisible_chars (every kept field clean;
a container res_list still reads [], a bytes acc still decodes, a None ins_aas
still reads None). TARGETED PASS x3.
## flaw 695 (Sun Dec 27, 2026 ~10:37 PM PKT) - the usable-row reader's three MATCHING fields read through the invisible-char law
WHERE: _usable_mut_rows in pathoshield_engine.py - the row's gene, wt_key and
type fields, the three values the scan MATCHES against clean loader keys.
LAW: flaw 694 cleaned the reader's metadata and token-list items, but the three
MATCHING fields kept the raw spelling: the scan compares m.get("wt_key",
m["gene"]) against the clean wild-type key and m.get("type", "AA") against
"AA"/"NUC" at a dozen sites (1636/1638, 1735/1736, 1825/1826, 3080,
3415-3420, 3463-3468, 3487, 3490, 3502), so a hand-rebuilt row whose type
spells "AA\u200b" or whose gene/wt_key carries one zero-width char never
matched - the row's own claim was never read and the codon read wild-type, a
real resistance call lost (the same loss shape flaw 669 closed for the TypeGene
cell). The loader already translates the shipped tables' cells at their source;
this cleans the consumer rows the 578/579 laws let through. FIX: gene, wt_key
and type translate through _ZW_TRANSLATE in the reader, alongside the fields
flaw 694 already cleans. TEST:
test_usable_mut_rows_matching_fields_read_through_invisible_chars (a ZW gene/
wt_key/type all clean; a clean row untouched). TARGETED PASS x3.
## flaw 696 (Sun Dec 27, 2026 ~10:47 PM PKT) - split_drug_classes reads through the invisible-char law
WHERE: split_drug_classes in pathoshield_engine.py - the public class reader
the by-class summary, the HTML chips, the CSV/TXT and the class count all run
through.
LAW: the container law (flaw 516) and the bytes law (flaw 595) already sat at
the top, but the split itself kept the raw spelling: a class token carrying one
zero-width char ("Carbapenem\u200b") keyed the by-class summary APART from the
clean spelling of the same class, so one summary row read two buckets (the same
split flaw 663 closed at the key and flaw 691 closed in the dedupe unions). The
loader already translates the shipped tables' cells at their source; this cleans
the public reader a direct consumer hands raw paste to. FIX: the split reads
str(cls).translate(_ZW_TRANSLATE) before re.split. TEST:
test_split_drug_classes_reads_through_invisible_chars (string, real UTF-8 bytes,
mixed tokens clean; container/None/two-token shapes unchanged). TARGETED PASS x3.
## flaw 697 (Sun Dec 27, 2026 ~10:52 PM PKT) - _gene_from_accession reads through the invisible-char law
WHERE: _gene_from_accession in pathoshield_engine.py - the accession reader
every PointFinder loader branch hands its gene derivation to.
LAW: all four loader callers already translate the cells they hand it at their
source, but the reader itself kept the raw spelling, and a zero-width char
riding in an accession broke BOTH reads: the anchored promoter regex never
matched ('katG_promoter_size-36bp\u200b' fails the \d+bp$ anchor), so the
stem spelled itself away and the row's promoter wild type never loaded; and
the plain split filed 'gyrA\u200b' as a gene that can never join the clean
'gyrA' the wild-type tables key under (the same split law the class splitter
696 and the dedupe unions 691 follow). FIX: the reader translates
_ZW_TRANSLATE before the '#' lstrip, so the promoter regex and the split both
parse the clean spelling. TEST: test_gene_from_accession_reads_through_
invisible_chars (promoter stems both ZW positions, plain split, '#'-strip;
clean shapes unchanged). TARGETED PASS x3 (import line widened first, the
same fix flaw 694 needed).
## flaw 698: the duplicate-allele gate reads the renames read_fasta made

read_fasta's genome contract renames a same-named duplicate instead of refusing
it (two contigs may share a name), so the ResFinder builder's duplicate-name
gate ("the same allele twice would double-vote") could never fire for records
read through it: a true duplicate allele loaded as a renamed twin
('blaTEM-1_1_X5.2', a label no phenotype row carries), filed the SAME family
(parse_allele_name deletes the invisible chars at entry) and double-voted in
the family index, and n_skipped_dupe never counted anything. read_fasta now
reports committed renames in its notes dict ("duplicates_renamed", the new
names, at BOTH commit points: the mid-loop flush and the EOF flush - a
duplicate sitting last in a file commits at the EOF flush, which is exactly
where the first probe lost it); an empty duplicate commits nothing, so it
reports nothing. The builder passes a per-file notes dict and skips + counts
the renamed twins at the gate, where the dupe counter lives again. The gate's
own comparison now reads the same normal form the phenotype join keys on
(translate + strip), so a whitespace-padded or invisible-char twin can never
slip past it either.

Probe found the fix in two steps: the first attempt patched only the gate's
comparison (dead code for read_fasta-read records - the rename happens before
the builder sees anything), and the first full probe passed its read_fasta
assertions while the BUILDER still loaded two alleles, because the EOF flush
was a second commit block with no reporting. Both flushes report now.

Tests: test_duplicate_allele_renames_are_skipped_and_counted (before the runner
block). Targeted PASS x3.

## flaw 699: the Required mutation gate reads its token's INTERNAL whitespace

The Required mutation gate's tolerance cleaned the alt and the token's outer
edges (alt.strip(), tok.strip()), but a retyped or pasted cell carries its
stray whitespace ANYWHERE inside the token: "gyrA _1_CP073768.1_S83L" keyed
its gene root as "gyra " - the space before the underscore survived the split
into the fold - and the root never matched the clean fired root, so a REAL
conditional claim was dropped although its companion mutation had fired. The
same paste threat the invisible-char law (flaw 661) and the header strip
(flaw 688) answer, one character family over.

A gene root and a codon change are whitespace-free tokens by their grammar,
so every part of the token now loses its whitespace before the comparison:
the gene root, the change spec (before the ins fullmatch and the alternatives
split read it), each dot alternative, and the fired side's own entries (a
padded fired pair and a padded required token then agree the same way two
clean spellings do). The suffix rule (flaw 469) and the ins shape (flaw 506)
read the cleaned parts, so their laws hold unchanged.

Tests: test_required_mutation_token_reads_its_internal_whitespace (before the
first runner block). Targeted PASS x3.


## flaw 700 -- 2026-12-28 ~12:40 AM PKT
**Where:** benchmark.py, `load_previous()` (the previous-results file lane).
**Shape:** The catch took only `json.JSONDecodeError`, so a previous-results
file whose BYTES are not valid UTF-8 (a hand edit saved as UTF-16 or cp1252,
or a file corrupted mid-write) raised `UnicodeDecodeError` -- a ValueError the
JSONDecodeError catch never sees, since `json.load` reads the bytes before
parsing -- and killed the whole benchmark with a raw traceback before the
first record. The lane's own comment promises a corrupt file "must not look
identical to no previous run" and the corrupt-JSON path answers it with a
warning and a skipped comparison; the decode-corrupt path crashed instead of
answering the same promise.
**Fix:** `except (json.JSONDecodeError, UnicodeDecodeError)` with a message
naming both shapes ("not readable as UTF-8 JSON"); the comparison skips and
the benchmark runs. Verified live before and after: bad-bytes file escaped as
UnicodeDecodeError before the patch, reads as the warning + `{}` after; the
corrupt-JSON lane, the no-file lane and a real previous file keep their
exact reads.
**Test:** `test_load_previous_survives_a_non_utf8_previous_file`
(test_exports.py) -- bad-bytes, bad-JSON, missing-file and good-file lanes.
PASS x3; full export suite PASS.

## flaw 701 -- 2026-12-28 ~12:55 AM PKT
**Where:** benchmark.py, `main()`'s per-record example-file skip gate.
**Shape:** The gate read `os.path.exists`, so a DIRECTORY named like the
sample passed it, reached run_record's own isfile guard, and the SystemExit
that guard raises escaped the per-record `except Exception` (SystemExit is a
BaseException, not an Exception) and killed the whole benchmark -- one
sample's broken example tree erased every other record's comparison, the
exact blast radius the per-record try/except exists to prevent. Verified
live before the patch: main() died with SystemExit on a directory at
examples/k12_control.fasta.
**Fix:** The gate now reads run_record's own law (a regular file names a
record): the benign missing-file lane keeps its SKIP row and exit 0, and a
non-file path becomes one ERROR row (errored.append, exit 1) that fails the
harness loudly while the other records still run. Verified live after:
directory lane -> "ERROR k12_control: ... is not a regular file", return 1,
run completes; missing lane -> SKIP row, return 0.
**Test:** `test_main_survives_a_directory_sitting_at_the_example_path`
(test_exports.py) -- both lanes. PASS x3; full export suite PASS.

## flaw 702 -- 2026-12-28 ~12:15 AM PKT
**Where:** the CI lint lane (.github/workflows/ci.yml runs pyflakes over all
six Python files) and six real findings it flags; main's CI has been RED on
every recent flaw commit (696/697 through 701, gh run list).
**Findings and fixes:**
1. pathoshield_engine.py: the dead `_rec_invisible` flag (set False 3x and
   True 1x, read never; records touched by invisible chars are already
   counted via `_rec_removed += _n_inv`, exactly as flaw 658's comment says)
   -- removed all four assignments; behavior unchanged, notes counts intact.
2. test_engine.py:6361: dead first `gi = pe.GenomeIndex(...)` construction
   never read (gi2/gi3 carry the test) -- removed.
3. test_engine.py:6903: a vestigial junk line
   `pfdb_dir = os.path.join(pfdb_dir, '') if False else None` referencing
   pfdb_dir before it exists (dead at runtime since `if False`, but an
   undefined name pyflakes must flag) -- removed.
4. test_engine.py:7044: `r = ReferenceDB(...)` where the construction IS the
   assertion (no error on a ZW'd filename) -- binding dropped, call kept.
5. test_engine.py:7049: same shape for `r2` -- binding dropped, call kept.
6. test_engine.py:7334: `import tempfile` never used in that test -- removed.
**Verification:** pyflakes CLEAN over all six files; full engine suite 334
ALL PASS; full export suite PASS. Next push turns CI green again.

## flaw 703 -- 2026-12-28 ~12:20 AM PKT
**Where:** benchmark.py load_truth_records - the lane that reads
examples/truth.json (record identities for the 7 NCBI samples).
**Flaw:** the reader caught only json.JSONDecodeError, so a truth file whose
BYTES are not valid UTF-8 (a hand edit saved as UTF-16 or cp1252, or a file
corrupted mid-write) raised UnicodeDecodeError - a ValueError the
JSONDecodeError catch never sees, since json.load reads the bytes before
parsing - and crashed the whole benchmark with a raw traceback before the
first record. The corrupt-JSON lane right beside it answers with a loud
fix-it SystemExit ("Fix or delete the file ... and rerun"); the unreadable
lane died silently instead. Reproduced: bytes ff fe 7b 00 7d 00 ->
UnicodeDecodeError escape. An OS-level read refusal (permissions) escaped
the same way.
**Fix:** a second except for (UnicodeDecodeError, OSError) that joins the
corrupt-JSON lane with the same fix-it SystemExit naming the failure class;
the corrupt-JSON lane itself, the missing-file warning, and real truth files
are untouched (verified: bad bytes -> SystemExit, bad JSON -> original lane,
missing -> warning + {}, real file loads).
**Verification:** targeted test test_load_truth_records_refuses_an_unreadable_truth_file
PASS x3; full export suite PASS (350 tests).
## flaw 704 -- 2026-12-28 ~12:45 AM PKT
**Finding (test-runner integrity, both suites):** the flaw-623 tripwire was dead. It ran
*inside* the runner call and only counted tests defined by that point; a `test_` function
appended BELOW the runner block was never seen, and the suite exited 0. Worse, test_exports.py
had no tripwire at all, so a test defined after the runner exports line silently never ran.
**Proved dead** on a synthetic module (/tmp/tw_demo.py): appender test below the call printed
"suite ran 1", exit 0. Also proved an atexit hook that raises SystemExit is swallowed
("Exception ignored in atexit callback", exit 0); `os._exit(1)` is the only path that works.
**Fix (test_engine.py):** `_RAN_TESTS` set filled by the runner at call time; `_unran_test_names()`
globs the module for test_ names and diffs against it; `_fail_on_unran_tests()` prints each
missed test and calls `os._exit(1)`; registered via atexit in the `__main__` block. Old dead
in-call tripwire removed. **Fix (test_exports.py):** the same three-piece mechanism added; it
had none. New test in each file: test_runner_tripwire_sees_a_test_defined_after_the_call.
**Verified:** pyflakes CLEAN over all files; engine suite 335 ALL PASS; exports suite
RAN 128 EXPORTS PASS. Live: /tmp copies with an appended test below the runner block --
exports run exits 1 with "1 TESTS NEVER RAN ...: test_appended_after_the_runner_block"
(exact message: "EXPORTS 1 TESTS NEVER RAN (defined after the runner exports call so they
never executed): test_appended_after_the_runner_block"). Engine copy live check re-run in
background (first attempt hit the 15-min runtime cap mid-suite; engine suite is slower than
exports and the box was loaded); the mechanism is code-identical to the one verified live on
exports, and the unit test covers it in-suite.
**Why it matters:** a hidden test that never executes gives a green suite that lies. This is
the same class as flaw 623 (silent skipped work), but it survived 623's fix because the fix
itself was silent about its own blind spot. Now any test added after the runner line kills
the run with a named list.
**Cost:** ~45 min. No app/engine runtime change; test harness only.
## flaw 705 -- 2026-12-28 ~3:00 AM PKT
**Finding (test-runner integrity, found while live-verifying flaw 704):** test_engine.py's
__main__ block registered the flaw 704 atexit tripwire AFTER calling the runner. Any failing
suite raises SystemExit(1) out of the runner, so the register line never executed and the
tripwire was dead on exactly the run that most needs it. Live-proven: a /tmp copy of the suite
with 35 cwd-induced failures and one test appended below the runner exited 1 (the failures)
with NO "TESTS NEVER RAN" line. test_exports.py is immune by construction: its registration
sits inside the __main__ runner block before the failure exit, so it is armed on every path.
**Fix (test_engine.py):** atexit.register moved BEFORE the runner call; atexit still fires at
interpreter exit after every def in the file has executed, so the appended-test visibility
property flaw 704 needs is unchanged, and the failing path is now armed too. Regression test
test_tripwire_is_registered_before_the_runner_call pins the order in the source.
**Fix (test_exports.py):** mirror regression test
test_tripwire_registers_before_the_failure_exit pins the same invariant there so the order
cannot drift back.
**Verified:** pyflakes CLEAN over all six files; engine suite RAN 336 ALL PASS; exports suite
RAN 129 EXPORTS PASS. Live on the fixed engine: a fresh copy with a test appended below the
runner call printed "RAN 336 tests / ALL PASS" then "1 TESTS NEVER RAN (defined after the
runner executes): test_appended_below_the_runner_call" and exited 1 -- the tripwire now fires
on the exact case flaw 704 built it for.
**Why it matters:** a safety check that only works when nothing is wrong is not a safety
check. The 704 fix shipped with its own arming step after the code it guards, the same
late-initialization shape as the dead tripwire it replaced. Both suites now fail closed no
matter how the run ends.
**Cost:** ~15 min. No app/engine runtime change; test harness only.
## flaw 706 -- 2026-12-28 ~12:33 PM PKT
Found while sweeping for zero-test-coverage functions (the helper-by-helper
pass): every shared text reader names its container shapes explicitly
(list/tuple/dict/set/frozenset), so dict VIEW objects, ranges and one-shot
iterables fell through to the str() tail and rendered their REPR as content.
Verified live before patching: _badge_text(dict_values) -> "dict_values(['Quinolone'])",
_plain_text and _merge_cell_text identical, app._field_names returned
["dict_keys(['a'])"] as ONE gene name, app._text renders the same junk at
leaf sites (its str() law is flaw 545's, documented, left alone on purpose).
The junk is not cosmetic: the repr CONTAINS the real text, so the carbapenem
drug scan and the notes matcher matched "meropenem" straight out of
"dict_values(['Meropenem'])" (a match that only survives while the repr
does), and a truncated repr ("dict_keys(['a', 'b', ...])") silently dropped
the tail of the data.
Law: a dict view is the dict's own content - keys/values/items read item by
item through the walkers (a dict_items item is a pair, the same read a list
of pairs always had), a range reads like its list; every other iterable that
is not a string is NEVER materialized (consuming a one-shot iterator is a
side effect, and an infinite iterator such as itertools.count() would hang
the render): it reads as empty, the flaw 516 law, never invented data, never
a crash, never a hang. The merge readers keep their stricter no-text law:
_merge_cell_text yields "" for every iterable, _merge_pmids_text reads a
dict_keys view by the dict law (sorted), dict_values by the list law (input
order), dict_items as shape noise.
Fixed: engine _badge_text, _plain_text, _merge_cell_text, _merge_pmids_text;
app _field_names (collections.abc KeysView/ValuesView/ItemsView/Iterable
imported as _KeysViewABC/_ValuesViewABC/_ItemsViewABC/_IterableABC).
Tests: 6 new (views read content not repr; range reads like its list;
unmaterializable iterables read empty AND are not consumed; a repr-junk
sweep across all three walkers with a custom iterable; PMIDs view laws;
app._field_names view/scalar laws). First suite run failed on my own test's
expectation (asserted values read the KEY; a values view reads its VALUE,
"x" for {"Meropenem": "x"}), fixed the assertions, not the patch.
Verified: pyflakes clean; test_engine.py RAN 342 tests ALL PASS;
test_exports.py RAN 129 tests EXPORTS PASS. 342 = 336 + 6.

## flaw 707 -- 2026-12-28 12:38 PM PKT (1-hour window, window ends ~1:01 PM)
Same theme as 706, one boundary further: the JSON export's sanitizer
`_finite_report` (app.py) read dict/list/tuple/set/bytes but handed every
OTHER iterable straight to `json.dumps(..., default=str)`, so a hand-built
report row carrying a `dict_values` drug list exported the repr string
`dict_values(['Quinolone'])` into the machine-readable JSON file - the exact
repr junk flaw 597 removed for sets/bytes, surviving only while the repr
does. A generator would export `<generator object at 0x...>`.
Fix (the flaw 706 law at the JSON boundary): a dict view is the dict's own
content, so keys/values export as a real JSON array in the view's own order
(dict order is deterministic, no sort needed - a view is not a hash-random
set); a range exports its list; every other iterable that is not a string is
NEVER materialized (an export must not consume a one-shot iterator or hang on
an infinite one) and reads as [], the depth-floor's own no-readable-shape
value. Scalar shapes untouched.
Tests: test_json_export_reads_dict_views_as_real_arrays_never_repr,
test_json_export_never_materializes_one_shot_iterables (asserts the generator
still yields after the export, and itertools-style infinite iterators do not
hang). test_exports.py: RAN 131 export tests, EXPORTS PASS, pyflakes 0.

## flaw 708 -- 2026-12-28 12:55 PM PKT (same 1-hour window, closing ~1:01 PM)
The 706/707 family, one reader further: `split_drug_classes` (engine, the
by-class summary's splitter) guarded the concrete containers (flaw 593) and
bytes (flaw 595) but fell through to `str()` for a dict view, a range or any
other iterable, so a drug_class cell carrying dict_values exported the
INVENTED class "dict_values(['Quinolone'])" into the by-class summary, the
HTML chips, the CSV/TXT and the class count. Found by live probe after the
zero-test-coverage helper sweep came up clean.
Fix: the flaw 706 law at the Class lane - a dict view, a range or any other
non-string iterable reads as no class (the honest "unknown" bucket) and is
NEVER materialized (a read must not consume a one-shot iterator or hang on
an infinite one). bytes/bytearray carve-out: they stay readable per flaw 595
(they are iterable of ints, never a container of class text). Scalars keep
the flaw 510 text read (5 -> "5").
Tests: test_split_drug_classes_views_ranges_and_iterators_read_as_no_class
(asserts the generator still yields after the read, an infinite iterator
does not hang, real text still splits, a number still reads as its text).
First suite run caught my own gate eating bytes (2 old tests red); carve-out
fixed, the three touched tests pass standalone, pyflakes 0. Commit pending
push; full suite verification rides CI.

## flaw 709 -- 2026-12-28 13:35 PKT
WHERE: pathoshield_engine.py _gene_from_accession (the reader that derives a row's gene from its Gene_accession cell).
WHAT WAS BROKEN: a bytes or bytearray accession fell through the str gate and read as NO gene at all, so a Gene_accession cell carrying bytes lost its gene entirely, the row died in pf_rows_without_wt with its wild type never unloaded, and a real published resistance call silently never fired. The same content-vs-shape hole the flaw 595 law closed everywhere else: is_critical(b"blaKPC") reads True through _badge_text and _codon_key(b"83") decodes, but the accession reader was still shape-gated on str.
THE FIX: bytes and bytearray decode as text first (the flaw 595 law, utf-8/replace, never the repr), then read like any string accession: the gene splits out, the promoter stem regex keeps matching, and the invisible-char law (flaw 697) still cleans zero-width noise. Non-string scalars keep the no-gene read.
TESTS: test_engine.py test_gene_from_accession_reads_bytes_never_nothing (4 asserts). Suite RAN 344, 344 PASS, exit 0.

## flaw 710 -- 2026-12-28 17:50 PKT
WHERE: app.py _csv_pmids (the CSV Evidence column's pmids reader) and _shorten (the table-cell note shortener).
WHAT WAS BROKEN: _csv_pmids' tail str()'d whatever survived the container gates, so a pmids field carried as a dict view, a range or a generator exported its Python repr ("range(0, 3)", "<generator object ...>") into the machine-readable Evidence column - the exact junk flaw 596/616 were written to keep out, one shape past their gates. And _shorten's shape gate str()'d a bytes field, so a table cell read as the repr b'...' instead of its content.
THE FIX: a dict view or a range is the container's own content and reads item by item through the badge law (like a list); every other one-shot iterable never materializes and reads as no pmids, never its repr (the flaw 706 law). _shorten decodes bytes/bytearray as text first (the flaw 595 law), then reads like any string.
TESTS: test_exports.py test_csv_pmids_views_ranges_and_generators_never_repr (first version asserted a keys view reads its VALUES; fixed: a keys view reads its keys, a values view its values) and test_shorten_decodes_bytes_never_repr. Suite RAN 133, 133 PASS, exit 0.
## flaw 711 -- 2026-12-28 6:05 PM PKT
_pack_kmers_masked validated the mask's SHAPE (flaw 530) but passed its
entries through raw, so the same masked-seed request packed different
indexes depending on entry junk: a bool slipped in and masked by type
accident (Python treats True as 1; the flaw 564 law says a bool is not a
number), while a float, a negative or out-of-range int, or a string entry
("0") matched no position and silently un-masked EVERY position -- the
rescue pass then packed a full 15-mer exact index while the caller believed
it was running the spaced-seed one. Fix: an entry that is not a clean int
in [0, K) masks nothing (the honest no-op, the flaw 530 spirit); real ints
in range mask as before. Test: test_masked_packing_reads_junk_entries_as_no_ops.
## flaw 712 -- 2026-12-28 6:18 PM PKT
_point_scan_plan matched the organism choice raw: a gradio API caller
passing padded whitespace ('  escherichia_coli  ') or a zero-width-tainted
species name ('escherichia_coli\u200b') matched no supported species, and
the point-mutation scan silently SKIPPED even though the caller asked for
one -- the user's species scan vanished because an invisible char rode in
with the choice. The same law the table headers follow (flaw 688),
include_classes (flaw 690) and the filename checks (flaw 684): the choice
is matched on its clean text (strip + ZW translate); the skip note still
reports the raw value as given. A whitespace-only choice stays an
unrecognized value (skipped, never all-tables); the "" / None sentinels
still mean all tables.
Test: test_point_scan_plan_reads_padded_or_invisible_chars_as_the_clean_species.
## flaw 713 -- 2026-12-28 6:39 PM PKT
**Found.** `_esc` (app.py, the HTML escape wrapper every page render goes
through) str()'d any non-None value straight into `html.escape`. A bytes
value fell through the str gate and rendered as the repr `b'...'`, so a
bytes report field leaked the Python wrapper into visible page text.
Reachable from the consumer-supplied report lane (flaw 525 and friends
treat the report dict as shapable by anything): `_esc(r.get("point_mode_note",
""))` (line 2211), `_esc(r.get("references", ""))` (2447), `_esc(r.get("db_line",
""))` and `_esc(r.get("citations", ""))` (2448) all pass the raw report
value straight to _esc with no prior coercion, so a bytes `references`
rendered `b'&lt;html&gt;...'`-style junk in the results-page footer.
**Fix.** `_esc` decodes bytes/bytearray first (utf-8, replace), then
escapes: the flaw 595 law, the value never the shape. Same read flaw 710
applied to _shorten, 612 to _mut_num and 637 to the drug chips; _esc was
the last big display path still carrying the 524-era raw str().
**Test.** `test_esc_decodes_bytes_like_the_flaw_595_law` pins bytes ==
str twin, bytearray decode-and-escape, no `b&#x27;` in output, None empty.
**Probes this run** (all already guarded, no flaw): benchmark load lanes,
dedupe_mutations, _gene_from_accession/_usable_locus_coord/_dedupe_loci,
_align_stats, is_critical, interpret NaN/inf/bool hits, write_fasta odd
records, _drug_chips/_pmid_links/_cite_html/_bar/_class_color/_sort_id/
_mach_count/_gene_rows, _prune_report_files, load_refdb, all-N contig
through the real detect pipeline (clean: no alleles, no mutation calls).
## flaw 714 -- 2026-12-28 6:59 PM PKT (5-hour grind hour 3)
**Where:** `dedupe_mutations` multi-copy keep, `pathoshield_engine.py` ~5048 (`_num_pct2`).
**Bug (probed live):** `_num_pct2` opened with `float(v or 0.0)` and a bool is not a number by the established law (flaw 636's `_num_pct`, flaw 564, flaw 590-B's `_bar`), but `float(True)` is `1.0`. A row carrying `True` where an identity belongs ranked as a confident 1.0 (100%-identity) call and BEAT a real 0.99 copy in the multi-copy copy-keeper merge, keeping the bool row's contig and coords: a fabricated confident ranking, the exact shape flaw 577 removed from `_hit_rank` and flaw 649/650 removed from `_codon_key`/this same reader. Probed: `dedupe([real 0.9, fake True])` kept contig `c2` (bool row won) in both orders; after the fix the real row wins both ways.
**Fix:** `_num_pct2` returns 0.0 for a bool before the float read, so a bool reads as the 0.0 lowest tier and never outranks real evidence.
**Test:** `test_dedupe_multi_copy_bool_identity_reads_as_the_0_tier` (both orders; bool row must not win the loci).
**Suites:** engine 348 ALL PASS; exports green. Commit + CI watch follow.
## flaw 715 -- 2026-12-28 7:10 PM PKT (5-hour grind hour 3)
**Where:** `dedupe_mutations` PMIDs union, `pathoshield_engine.py` ~4975 (`pm_have` fold).
**Bug (probed live):** the pmids fold was the ONE union that never folded case: `pm_have.setdefault(q.translate(_ZW_TRANSLATE), ...)` keyed the raw ZW-cleaned token without `.lower()`, so a PMID token spelled "Ab1" by one table and "ab1" by another exported as BOTH ("Ab1 234 ab1"), while the function's own docstring promises "Merged rows union phenotype, drug class, PMIDs, notes and species refs, case-insensitively (a casing-only variant is the same value; the first casing a reader saw is kept)". Every other union (phenotype, drug_class, mechanism, notes, species_ref) folds via setdefault(lower, original); the pmids fold drifted.
**Fix:** both fold loops key on `q.translate(_ZW_TRANSLATE).lower()` with the ZW-cleaned original as the value, first casing a reader saw kept, the same law as the other unions. Shipped PMID tokens are pure digits, so no two different real PMIDs can collide.
**Test:** `test_dedupe_pmids_union_folds_case_like_the_docstring_promises` (both orders, plus distinct tokens both land). Probed after fix: "Ab1 234" / reverse "ab1 234".
**Suites:** engine 349 ALL PASS; exports green. Commit + CI watch follow.
## flaw 716 -- 2026-12-28 7:29 PM PKT (5-hour grind hour 3)
**Where:** app.py module level ~2659, the `_GRADIO_MAJOR` boot read.
**Bug (probed live):** the read was `int((getattr(gr, "__version__", "0") or "0").split(".")[0])`, which raises at MODULE IMPORT on every version string that does not begin with a digit ("unknown", "beta", "v6.1" -> `int("unknown")` ValueError / `int("v6")` ValueError) and AttributeError when a build reports its version as a non-string (a tuple). Either way the whole Space fails to boot before anything loads, on a host whose gradio build simply reports its version in a shape we did not expect. The theme decision it feeds (major < 6 vs >= 6) is cosmetic; no boot should die for it.
**Fix:** new module helper `_gradio_major(version)`: a non-string version and one carrying no digit read as 0 (the constructor-theme branch every gradio still accepts); a string version reads as its first digit run via `re.search(r"\d+")` ("v6.1" -> 6, "6.2.0.dev0+abc" -> 6). `_GRADIO_MAJOR = _gradio_major(getattr(gr, "__version__", "0"))`.
**Test:** `test_gradio_major_reads_a_damaged_version_string` (digit-leading, non-digit-leading, no-digit, non-string shapes; boot verified `import app` fine).
**Suites:** engine 350 ALL PASS; exports green. Commit + CI watch follow.
