"""
PathoShield - AMR screening from raw genome sequence
Research-use screening tool. Not a clinical diagnostic.
Version string lives in pathoshield_engine.PATHOSHIELD_VERSION.
"""
import functools
from collections.abc import Iterable as _IterableABC, KeysView as _KeysViewABC, ValuesView as _ValuesViewABC, ItemsView as _ItemsViewABC
import os, csv, gzip, json, math, re, time, tempfile, shutil, threading, uuid, zlib, tarfile
from datetime import datetime, timezone
from html import escape as _escape
import gradio as gr


def _field_names(value):
    """flaw 633: a by-class row's gene or drug list (the interpret builder
    writes lists, but a consumer-supplied report can carry any shape) must
    read as NAMES, never as its Python shape. The by-class lanes iterated
    the raw field: a STRING "blaKPC" is iterable in Python, so the HTML
    plain-language summary, the TXT export and the copyable summary joined
    its CHARACTERS into "b, l, a, K, P, C" - every real gene name mangled
    into single letters on the page - and a non-iterable scalar (a number)
    raised TypeError and killed the whole page render and the TXT export
    with it. The laws that already govern every other field apply here too
    (flaw 516/593/510): a readable scalar reads as ONE name (its own
    content, never re-split or stringified into fragments), a list/tuple
    reads item by item through the badge law, a container whose iteration
    is shape noise (dict, set) reads as empty, and nothing crashes.
    Duplicates collapse; order keeps the reader's."""
    if isinstance(value, (bytes, bytearray)):
        value = value.decode("utf-8", "replace")
    if isinstance(value, str):
        s = value.strip()
        return [s] if s else []
    if isinstance(value, (list, tuple)):
        out = []
        for v in value:
            t = _badge_text(v)
            if t and t not in out:
                out.append(t)
        return out
    if isinstance(value, (dict, set, frozenset)):
        return []
    # flaw 706: the flaw 633 law named dict/set (shape noise) and
    # list/tuple (items); a dict view fell through to the scalar tail and a
    # gene/drug field carrying dict_keys(...)/dict_values(...) read as ONE
    # repr-junk name on the page ("dict_values(['blaKPC'])"). A dict view is
    # the dict's own content: keys/values read item by item through the
    # badge law like a list (a dict_items item is a pair, and a pair
    # reads the way a list of pairs always has), a range reads like its
    # list, and every other iterable that is not a string
    # reads as NO names (never materialized - the flaw 706 law).
    if isinstance(value, (_KeysViewABC, _ValuesViewABC, _ItemsViewABC, range)):
        out = []
        for v in list(value):
            t = _badge_text(v)
            if t and t not in out:
                out.append(t)
        return out
    if isinstance(value, _IterableABC) and not isinstance(value, str):
        return []
    t = _badge_text(value)
    return [t] if t else []


def _text(v):
    """flaw 545: a report leaf that is not a string (a number a caller wrote,
    a None for an optional field, a collection that should have been a name)
    still has to render: None reads as empty, a string passes through, and
    anything else reads as its str() form, which also makes it hashable for
    the sorted name sets."""
    if v is None:
        return ""
    if isinstance(v, str):
        return v
    return str(v)


def _num_or(v, default):
    """flaw 545: a report number (a genome size, a percentage, a count) that
    arrived as a collection or a string reads as the caller's default in the
    stat pills instead of a format crash; a real number keeps its value.
    flaw 564: a bool is not a number either - int(True) used to turn a True
    threshold into 1 (rendered as 100%) and a True count into "1 mapped",
    inventing a value. A bool now reads as the caller's default like any
    other non-number."""
    if isinstance(v, bool):
        return default
    if not isinstance(v, (int, float)):
        try:
            v = int(v)
        except (TypeError, ValueError):
            return default
    # flaw 577: a non-finite float (nan, inf) is not a number a report can
    # show either - it passed the isinstance check and returned AS IS, so a
    # nan threshold made every identity comparison False (nothing ever gets
    # called) and an inf genome size rendered as "inf bp". The same law _bar
    # applies (nan must not dress itself up as a confident bar, flaw 447's
    # JSON null): a non-finite value reads as the caller's default.
    # flaw 636: an int beyond float range (10**400, an int parse of a junk
    # numeric string) is too big to BE a float: math.isfinite crashed with
    # OverflowError on it and float() conversion sites too, so one huge
    # number took the render/export down. flaw 577's law, one step wider: a
    # number a report cannot show reads as the caller's default.
    try:
        f = float(v)
    except OverflowError:
        return default
    if not math.isfinite(f):
        return default
    return v


def _mach_count(v, default):
    """flaw 603: a machinery-note count reads as a NUMBER or the site's
    fallback, never its shape: the raw interpolation rendered a container
    count as "['12']", a bytes count as "b'18'", a dict as "{'n': 5}" and a
    bool as "True" inside the note, and the mutation_calls comparison
    crashed the whole render with TypeError on a list count. Whole floats
    read as their int (the engine emits ints; 3.0 is a round-off shape, not
    "3.0" alignments); _num_or keeps its own law for the rest."""
    if isinstance(v, float) and not isinstance(v, bool) and v.is_integer():
        v = int(v)
    return _num_or(v, default)



def _esc(v):
    """flaw 524: the HTML escape wrapper. html.escape crashes on a non-string
    ('float' object has no attribute 'replace'), and a display value such as a
    message, a file name or a class came from a caller or a record that can
    hold anything, so a non-string reads as its str() form and None reads as
    an empty string (the flaw 513 law)."""
    # flaw 713: a bytes value fell through the str gate and rendered as the
    # repr b'...' in the page text; report values (references, db_line,
    # citations, point_mode_note, source) reach _esc raw, so a bytes field a
    # consumer-supplied report carried leaked the b'' wrapper into visible
    # HTML. Bytes carrying text decode as text (the flaw 595 law, the value
    # never the shape) - the same read flaw 710 applied to _shorten, 612 to
    # _mut_num and 637 to the drug chips - then escape like any string.
    if isinstance(v, (bytes, bytearray)):
        v = v.decode("utf-8", "replace")
    return _escape(str(v) if v is not None else "")


try:
    import spaces  # ZeroGPU runtime on Hugging Face; not installed locally
except ImportError:
    spaces = None

if spaces is not None:
    @spaces.GPU(duration=10)
    def _zerogpu_stub():  # satisfies ZeroGPU's startup check; never called
        return None

from pathoshield_engine import (
    PATHOSHIELD_VERSION,
    MIN_IDENTITY, MIN_COVERAGE, PARTIAL_COVERAGE, MIN_REPORT_IDENTITY,
    ReferenceDB, GenomeIndex, read_fasta,
    detect_alleles, detect_point_mutations, dedupe_mutations, interpret,
    split_drug_classes, is_critical, phenotype_names_carbapenem,
    _badge_text, _ZW_TRANSLATE,
)

# display-ready partial-call bounds derived from the engine's thresholds, so the
# HTML explainer and the thresholds line can never disagree
PARTIAL_COVERAGE_MIN = int(round(100 * PARTIAL_COVERAGE))
PARTIAL_COVERAGE_MAX = int(round(100 * MIN_COVERAGE))
PARTIAL_ID_FLOOR = int(round(100 * MIN_IDENTITY))
# the identity floor under which no hit is even listed: the
# high-coverage partial arm inherits THIS floor, not PARTIAL_ID_FLOOR
REPORT_ID_FLOOR = int(round(100 * MIN_REPORT_IDENTITY))

# ------------------------------------------------------------------ constants
PF_SPECIES = [
    "escherichia_coli", "klebsiella", "staphylococcus_aureus",
    "enterococcus_faecium", "enterococcus_faecalis", "salmonella",
    "campylobacter", "neisseria_gonorrhoeae", "helicobacter_pylori",
    "mycobacterium_tuberculosis",
]
SPECIES_LABELS = {
    "escherichia_coli": "Escherichia coli",
    "klebsiella": "Klebsiella pneumoniae",
    "staphylococcus_aureus": "Staphylococcus aureus",
    "enterococcus_faecium": "Enterococcus faecium",
    "enterococcus_faecalis": "Enterococcus faecalis",
    "salmonella": "Salmonella enterica",
    "campylobacter": "Campylobacter (jejuni/coli)",
    "neisseria_gonorrhoeae": "Neisseria gonorrhoeae",
    "helicobacter_pylori": "Helicobacter pylori",
    "mycobacterium_tuberculosis": "Mycobacterium tuberculosis",
}

MAX_UPLOAD_MB = 40             # upload size guard
MAX_DECOMPRESSED_MB = 200      # gzip cap: 40 MB of .gz can expand >100x, so the
                               # decompressed text is capped before it eats the Space's RAM
QUEUE_MAX = 8                  # gradio queue depth; requests past this are turned away
                               # (nothing already running is ever dropped)
MAX_GENOME_BP = 40_000_000  # sequence size guard (plasmid/isolate screener, not a pangenome tool)
MAX_PASTE_CHARS = MAX_DECOMPRESSED_MB * 1_000_000  # paste-path cap: the same
                               # ceiling the gzip upload path already enforces

REFDB, PFDB = "refdb", "pfdb"
# Plain text only: HTML middots are added at render time, so the JSON, CSV and
# TXT exports never carry an HTML entity inside a data field.
CGE_CITE = ("CGE ResFinder: Zankari et al. 2012, J Antimicrob Chemother, "
            "doi:10.1093/jac/dks261; CGE PointFinder: Clausen et al. 2016, "
            "J Antimicrob Chemother, PMID 27378281")

def _cite_html(text):
    """Escape a plain-text citation list and show '; ' separators as middots.
    flaw 524: a non-string citation list reads as its str() form (None reads
    as empty), so one odd value cannot stop the citations row.
    Splitting FIRST, then escaping each part, keeps the replace from landing
    inside an escaped entity: _esc('x "y" z; tail') ends '&quot; ', whose '; '
    the old single replace mangled into a broken '&quot' plus a stray middot."""
    # flaw 618: the citations row reads the badge law (the flaw 601 law, the
    # flaw 616/617 law for the TXT): a bytes list decodes and a container
    # joins its parts with "; " so the middot split still renders each one -
    # never str()'s b'x' / ['x'] repr junk in the page's citations row
    if isinstance(text, (list, tuple)):
        text = "; ".join(_badge_text(part) for part in text)
    else:
        text = _badge_text(text)
    return " &middot; ".join(_esc(part) for part in text.split("; "))

def _db_complete_at(root, target):
    """A database folder is usable only with its manifest present (refdb) or at
    least one species table (pfdb); a bare empty directory must not count."""
    # flaw 527: a root that is not a string is not a directory and never
    # counts as a complete database, instead of a TypeError from os.path
    if not isinstance(root, str) or not os.path.isdir(root):
        return False
    # flaw 588: a target that is neither of the two real database names (a
    # consumer-supplied string or a non-string) must fail closed, not fall
    # through to the species-table check and certify a directory that holds
    # neither database's shape as "complete"
    if not (isinstance(target, str) and (target == REFDB or target == PFDB)):
        return False
    if target == REFDB:
        if not os.path.isfile(os.path.join(root, "phenotypes.txt")):
            return False
        # a manifest alone is not a database: the completeness check must also
        # see at least one allele file, else a hollow archive (stripped to its
        # phenotype table) passes validation, the fast path boots it forever,
        # and every screen ships a silent "0 alleles, clean" report
        return any(f.endswith(".fsa") and f != "all.fsa" for f in os.listdir(root))
    # a species table means a directory carrying its own phenotypes.txt AND at
    # least one wild-type .fsa; a stray docs/ folder must not make an empty
    # pfdb look complete
    return any(os.path.isfile(os.path.join(root, d, "phenotypes.txt"))
               and any(f.endswith(".fsa") for f in os.listdir(os.path.join(root, d)))
               for d in os.listdir(root))

def _locate_payload(tmp, target):
    """Where the usable database root sits inside a freshly extracted archive:
    (root, note). The extraction dir itself when complete, else its single
    usable subdirectory; note explains why nothing was chosen when none or
    several were. A wrapper archive that carries a README or LICENSE beside the
    payload folder used to fail validation on the stray-file count alone."""
    # flaw 527: an extraction root that is not a string is not a directory,
    # so no payload is found there, instead of a TypeError from os.listdir
    if not isinstance(tmp, str) or not os.path.isdir(tmp):
        return None, ""
    if _db_complete_at(tmp, target):
        return tmp, ""
    usable = [d for d in os.listdir(tmp)
              if _db_complete_at(os.path.join(tmp, d), target)]
    if len(usable) == 1:
        return os.path.join(tmp, usable[0]), ""
    if len(usable) > 1:
        return None, (f"{len(usable)} directories inside the archive each look like a "
                      f"complete {target} database ({', '.join(sorted(usable)[:3])}); "
                      "which one to use is ambiguous, so none was staged.")
    return None, ""

def _extract_db_archive(archive, tmp):
    """Extract a bundled database archive with member validation. flaw 592:
    shutil.unpack_archive extracted tar members with tarfile's fully-trusted
    default (Python 3.11 has no extraction filter): a member named "../x"
    wrote OUTSIDE the staging directory (probed: a crafted assets-style tar
    landed a file one level up), an absolute-path member wrote at the
    filesystem root or crashed mid-extract, and a symlink member pointed
    staged database content at any file on disk. The write side already
    refuses symlinks and non-regular files (flaw 567-B, rebuild_dbs
    pack_dir); the read side refuses them too: only regular files and
    directories, and only member paths that stay inside the staging
    directory. A real pack built by pack_dir carries regular files only, so
    nothing legitimate changes."""
    with tarfile.open(archive, "r:*") as tar:
        members = tar.getmembers()
        for m in members:
            if not (m.isreg() or m.isdir()):
                raise ValueError(
                    f"{os.path.basename(archive)} member {m.name!r} is not a regular "
                    "file or directory (a symlink, a hardlink or a device node); "
                    "refusing to extract. Rebuild the archive from refdb/ or pfdb/ "
                    "with rebuild_dbs.py and re-commit.")
            name = m.name.replace("\\", "/")
            if (os.path.isabs(name) or ".." in name.split("/")
                    or (len(name) > 1 and name[1] == ":")):
                raise ValueError(
                    f"{os.path.basename(archive)} member {m.name!r} escapes the "
                    "staging directory (a ../ or absolute path); refusing to "
                    "extract. Rebuild the archive from refdb/ or pfdb/ with "
                    "rebuild_dbs.py and re-commit.")
        tar.extractall(tmp, members=members)


class SwapError(Exception):
    """The fresh database extracted fine but could not be swapped into place."""


def ensure_dbs():
    """Extract bundled reference databases on first boot.

    Returns (ok, problem, pfdb_ok, pfdb_problem). A broken or missing
    PointFinder archive only costs the point-mutation scan: the acquired-gene
    scan runs on ResFinder alone, so pfdb trouble degrades the scan instead of
    failing the whole screen. Only a ResFinder failure returns ok=False.

    Extraction happens in a temp directory and is validated before anything is
    moved into place, so a corrupt or partially extracted archive can never
    leave a half-built refdb/ or pfdb/ that later boots would trust. A wrapper
    directory inside the archive is tolerated; the payload is located either way.
    """
    pfdb_ok, pfdb_problem = True, ""
    # unlocked fast path: both databases already complete -> nothing to swap.
    # Everything past this point mutates shared filesystem state through FIXED
    # paths (refdb.new / refdb.old), so it must hold the lock: gradio runs its
    # event listeners (the Run button, the upload event, the example buttons)
    # on separate threads, and two first-boot screens racing the same staged
    # path deleted each other's payload mid-swap - one thread got a spurious
    # "archive looks corrupt" card and, in repeated runs, the swap could END
    # with no complete database in place at all until another run rebuilt it.
    if (os.path.isdir(REFDB) and _db_complete_at(REFDB, REFDB)
            and os.path.isdir(PFDB) and _db_complete_at(PFDB, PFDB)):
        return True, "", True, ""
    with _db_lock:
        for archive, target in (("assets/refdb.tar.gz", REFDB), ("assets/pfdb.tar.gz", PFDB)):
            if os.path.isdir(target) and _db_complete_at(target, target):
                continue
            fail = None
            if not os.path.exists(archive):
                fail = f"{archive} is missing from the Space."
            else:
                tmp = tempfile.mkdtemp(prefix="pathoshield-db-")
                try:
                    _extract_db_archive(archive, tmp)
                    root, locate_note = _locate_payload(tmp, target)
                    if root is None:
                        fail = locate_note or (f"{archive} did not contain a usable {target} "
                                "database (its manifest or species tables are missing).")
                    else:
                        staged = target + ".new"
                        shutil.rmtree(staged, ignore_errors=True)
                        shutil.move(root, staged)
                        # swap in two guarded hops: the old db moves aside FIRST
                        # (not deleted), so a failed second hop restores it instead
                        # of leaving the Space with neither old nor new database
                        swap_old = target + ".old"
                        shutil.rmtree(swap_old, ignore_errors=True)
                        if os.path.isdir(target):
                            shutil.move(target, swap_old)
                        try:
                            shutil.move(staged, target)
                        except Exception:
                            shutil.rmtree(staged, ignore_errors=True)
                            if os.path.isdir(swap_old) and not os.path.isdir(target):
                                shutil.move(swap_old, target)   # put the old db back
                            raise SwapError(f"{target}: the fresh database could not "
                                            "be moved into place. The old database "
                                            "was kept; free disk space or check "
                                            "permissions and reboot the Space.")
                        shutil.rmtree(swap_old, ignore_errors=True)
                except SwapError as se:
                    fail = str(se)
                except Exception as xe:
                    fail = (f"{archive} is present but could not be extracted "
                            f"({type(xe).__name__}). The archive looks corrupt; rebuild it "
                            "from refdb/ or pfdb/ and re-commit.")
                finally:
                    shutil.rmtree(tmp, ignore_errors=True)
            if fail is None:
                continue
            if target == REFDB:
                return False, fail, False, ""
            pfdb_ok, pfdb_problem = False, fail
        return True, "", pfdb_ok, pfdb_problem

_refdb_cache = {}
_refdb_lock = threading.Lock()
# guards ensure_dbs's extraction-and-swap: gradio event listeners run on
# separate threads, so two first-boot screens can race the fixed staged paths
_db_lock = threading.Lock()

def refdb_cache_has(species):
    """True when this exact species set is already loaded, so the caller can
    report a cache hit from state instead of guessing from timing."""
    # flaw 526: a species set in a non-container shape (or one holding
    # non-string names) can never match the cache, so it reads as no species
    # and reports a miss, never a crash on the sort
    # flaw 556: garbage input must never read as a cache HIT. Routing a
    # non-container through the empty-species key made every None/number/
    # string input report "already loaded" the moment the empty species set
    # itself was ever loaded (a real caller can create that key), so a
    # garbage call could skip building the database it actually needed.
    # A non-container reads as a miss outright; a genuinely empty LIST,
    # TUPLE or SET still matches the empty key, because that caller asked
    # for exactly that.
    if not isinstance(species, (list, tuple, set, frozenset)):
        return False
    names = sorted({s for s in species if isinstance(s, str)})
    key = tuple(names)
    with _refdb_lock:
        return key in _refdb_cache

def _sort_id(v):
    """The flaw 581 display sort's number reader. The flaw 581/504/515 law: a
    finite number keeps its value, everything else sorts as 0 (last among its
    class), never a crash.
    flaw 638: flaw 636 taught "a number beyond float range reads as the
    default" and fixed five sites, but missed this one: a huge INT passed
    isfinite(v) directly, which raises OverflowError (int too large to
    convert to float) past every guard, and the sort sits inside the main
    screening run, so ONE corrupted row took the whole finished screen to the
    unexpected-error card - the exact one-odd-row-kills-the-screen shape
    flaws 517/581 rule out. The float/isfinite read now runs inside a try;
    an unshowable number sorts as 0 like every other unreadable value."""
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return 0.0
    try:
        return float(v) if math.isfinite(v) else 0.0
    except (ValueError, OverflowError):
        return 0.0


def _sort_display_rows(report):
    """The flaw 581 display sort, hoisted so the law is directly testable:
    detected and partial rows present in a stable, scannable order (drug
    class, then strongest evidence first).
    flaw 640: the sort's drug_class leg read the value RAW, so a row whose
    drug_class is not a string (a number, a dict or list a bucket carried
    in) made two rows' sort keys uncomparable and the sort raised TypeError
    ("'<' not supported between instances of 'int' and 'str'") past
    _sort_id's protection - one odd row killing the whole screen, the exact
    shape flaws 517/581 rule out. The drug_class leg now reads the row's
    VALUE through _badge_text (the flaw 601 law), so every row sorts as the
    string the page will show; a row that is not even a dict sorts as the
    empty class, and a missing or non-list arm reads as no rows."""
    for key in ("detected", "partial"):
        rows = report.get(key)
        if isinstance(rows, list):
            report[key] = sorted(
                rows,
                key=lambda h: (_badge_text(h.get("drug_class", "")) if isinstance(h, dict) else "",
                               -_sort_id(h.get("identity_pct") if isinstance(h, dict) else None)))
    return report


def _prune_report_files(directory, prefix, keep=30, min_age_seconds=3600):
    """Keep only the newest `keep` report files: a long-lived Space otherwise
    accumulates one JSON/CSV/TXT triple per run until its disk fills.

    The prune is age-guarded: a report younger than `min_age_seconds` is never
    deleted, even over the cap. On a busy Space the count alone can blow past
    `keep` in the minutes between one user's screen finishing and their
    download click, and the old count-only prune deleted exactly that file:
    the run's own user pressed download onto a vanished file."""
    # flaw 527: a directory or prefix that is not a string is not a
    # report dir: pruning does nothing there, instead of a TypeError
    if not isinstance(directory, str) or not isinstance(prefix, str):
        return
    # flaw 572: a keep that is not a whole number (a string, a float, a
    # None, a bool) crashed the slice with "slice indices must be
    # integers", and a NEGATIVE keep is worse than a crash: files[keep:]
    # re-counts from the end, so keep=-1 marked the newest file - the one
    # a user is about to download - for deletion. A non-int reads as the
    # default 30 (the flaw 558 cap law, flaw 538 before it), a bool is
    # not a number either (the flaw 564 law), and a negative reads as 0
    # (delete every file the age guard releases).
    if isinstance(keep, bool) or not isinstance(keep, int):
        keep = 30
    elif keep < 0:
        keep = 0
    # and a min_age_seconds that is not a real number crashed the
    # freshness comparison (now - mtime < 'nan' is a TypeError): it reads
    # as the default 3600, so a caller passing garbage can never disable
    # the age guard that protects a report someone is about to download
    if isinstance(min_age_seconds, bool) or not isinstance(min_age_seconds, (int, float)):
        min_age_seconds = 3600
    else:
        # flaw 638: a huge INT min_age passed isfinite() directly, which
        # raises OverflowError past this guard, and the prune runs INSIDE the
        # run's try, so the except then deleted every report the run had just
        # written and showed the error card for a screen that had already
        # succeeded. The 636 law: a number beyond float range reads as the
        # default 3600.
        try:
            if not math.isfinite(min_age_seconds):
                min_age_seconds = 3600
        except (ValueError, OverflowError):
            min_age_seconds = 3600

    try:
        import time as _time
        now = _time.time()
        files = [os.path.join(directory, f) for f in os.listdir(directory)
                 if f.startswith(prefix)]
        # a file vanishing between listdir and getmtime must not kill the
        # whole prune pass: treat the vanished file as oldest (0)
        def _mtime(p):
            try:
                return os.path.getmtime(p)
            except OSError:
                return 0.0
        files.sort(key=_mtime, reverse=True)
        pruned = 0
        for stale in files[keep:]:
            if now - _mtime(stale) < min_age_seconds:
                continue        # fresh report: somebody may still be about to download it
            os.remove(stale)
            pruned += 1
        return pruned
    except OSError:
        return 0
def load_refdb(species):
    # flaw 542: a species request that is not a list/tuple/set (a bool, a
    # string, a dict) is not iterable, so it reads as an empty request and
    # the cache keys the empty tuple instead of a TypeError from sorted()
    if not isinstance(species, (list, tuple, set, frozenset)):
        species = []
    # flaw 574: an ITEM inside the species list that is not a string (None,
    # a number, a dict an API caller passed) crashed the cache key with
    # "'<' not supported between instances..." from sorted(), killing the
    # db build instead of reading as no species requested. A non-string
    # names no species, so it drops out here, the same way the point-scan
    # plan drops it when it filters against the supported table.
    species = [s for s in species if isinstance(s, str)]
    key = tuple(sorted(species))
    with _refdb_lock:
        if key not in _refdb_cache:
            _refdb_cache.clear()  # one live db at a time; memory matters on free CPU tiers
            # sorted order: pf_species_requested then always mirrors the cache key,
            # so two callers passing the same set in different orders share one
            # record of what was requested instead of keeping whichever came first
            _refdb_cache[key] = ReferenceDB(REFDB, PFDB, pointfinder_species=list(key))
        return _refdb_cache[key]

def _read_gzip_capped(path, cap_bytes):
    """Decompress gzip text in chunks, refusing anything past cap_bytes. Reading
    the whole archive in one fh.read() trusted the 40 MB compressed-size check
    while a decompression bomb (highly repetitive FASTA) expands 100x+. The cap
    counts real decompressed BYTES: a text-mode read returns characters, and a
    multi-byte-encoded file slips ~4x past a character-counted cap."""
    # flaw 527: a path that is not a string cannot be opened, so the
    # archive reads as refused (None), the same answer read_upload already
    # maps to a friendly message, instead of a raw TypeError
    if not isinstance(path, str):
        return None
    # flaw 558: a cap that is not a positive int (None, a string, a bool,
    # a list) crashed the size check with a TypeError on the `>` comparison,
    # and a tiny or negative cap would silently refuse every file. It reads
    # as the built-in default cap, so the decompression-bomb guard can never
    # be accidentally disabled by a caller passing garbage
    if not isinstance(cap_bytes, int) or isinstance(cap_bytes, bool) or cap_bytes < 1:
        cap_bytes = MAX_DECOMPRESSED_MB * 1_000_000
    chunks, total = [], 0
    # flaw 542: a real file whose content is not gzip at all used to raise
    # BadGzipFile out of the helper; read_upload only calls it after its
    # magic-byte check, but a direct call on a plain file now reads as
    # refused (None), the same answer the size cap already returns
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                total += len(chunk.encode("utf-8"))
                if total > cap_bytes:
                    return None
                chunks.append(chunk)
    # flaw 591: truncation, trailing garbage, not-gzip content and a
    # corrupted deflate stream (zlib.error escaped the old except) all read
    # as False, cut off or damaged, while the decompression bomb keeps the
    # None answer. The old single None answer made read_upload tell a user
    # whose download was cut off to split the assembly instead of
    # downloading the file again.
    except (gzip.BadGzipFile, EOFError, zlib.error):
        return False
    return "".join(chunks)

def read_upload(path):
    """FASTA from file upload: plain text or gzip (detected by content, not extension).
    Bad inputs get a friendly message, never a raw exception string."""
    if path is None:
        return None, "No file uploaded."
    # gradio hands the UI callback a plain temp path, but dict payloads
    # (FileData: {"path": ...}, what gradio 4+ returns over the API) and
    # temp-file objects arrive too: os.path.basename on a dict used to die
    # with a raw TypeError before any friendly error could form (flaw 382)
    if not isinstance(path, (str, os.PathLike)):
        if isinstance(path, dict) and isinstance(path.get("path"), str):
            path = path["path"]
        elif isinstance(getattr(path, "name", None), str):
            path = path.name
        else:
            return None, ("That upload could not be read as a file. Save it as "
                          ".fasta/.fna/.fsa/.gz and upload it again.")
    name = os.path.basename(path).lower()
    if name.endswith((".zip", ".tar", ".tar.gz", ".tgz", ".7z", ".rar",
                      ".bz2", ".xz", ".zipx")):
        return None, ("That is an archive, not a sequence file. Unzip it and upload the "
                      ".fasta/.fna inside (gzip-compressed FASTA, .fasta.gz, is fine).")
    try:
        size_mb = os.path.getsize(path) / 1e6
        if size_mb > MAX_UPLOAD_MB:
            return None, (f"That file is {size_mb:.1f} MB. PathoShield screens genomes and plasmids, "
                          f"so uploads are capped at {MAX_UPLOAD_MB} MB. If this is a whole-genome "
                          "shotgun run, screen one assembly at a time.")
        with open(path, "rb") as fh:
            magic = fh.read(2)
        if magic == b"\x1f\x8b":                 # gzip by content: a renamed .gz still parses
            text = _read_gzip_capped(path, MAX_DECOMPRESSED_MB * 1_000_000)
            if text is None:
                return None, (f"That gzip file expands to more than {MAX_DECOMPRESSED_MB} MB of "
                              "sequence text. Uncompress it, split the assembly, and upload "
                              "one part at a time.")
            # flaw 591: False means the archive itself is cut off or damaged
            # (a download that did not finish, trailing garbage, not gzip at
            # all). The old None answer read this as the bomb and told the
            # user to split an assembly whose real fix is downloading the
            # file again, so the message now names the real cause.
            if text is False:
                return None, ("That gzip file looks cut off or damaged (the download may "
                              "not have finished). Download it again and upload the "
                              "complete .fasta.gz.")
        else:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
    except Exception:
        return None, ("That file could not be read as text or gzip. Upload an uncompressed "
                      "or gzip-compressed FASTA (.fasta, .fna, .fsa, .fasta.gz).")
    if text.startswith("\ufeff"):
        text = text.lstrip("\ufeff")            # Windows/Excel BOM before the first '>' header
    if not text.strip():
        return None, ("That file is empty. A FASTA file needs '>' header lines with the "
                      "sequence underneath them.")
    # legacy ';' comment lines: the paste path (read_fasta) skips them, so an
    # upload of the same file must not be rejected as non-FASTA just because
    # its first comments sit before the first header line
    # flaw 692: the probe reads through the invisible-char law, the same law
    # read_fasta's own FASTA/FASTQ detection follows (flaws 685/686): a
    # zero-width char riding BEFORE the '>' header ('\u200b>chr1') made the
    # probe see a non-FASTA file, and read_upload refused an upload whose
    # paste-path twin parses fine (read_fasta's header law reads the noise
    # through). One translate here puts both paths back in agreement; the
    # text itself is untouched (read_fasta cleans it at its own readers).
    probe = "\n".join(ln for ln in text.splitlines()
                      if ln.strip() and not ln.strip().startswith(";"))
    probe = probe.translate(_ZW_TRANSLATE).lstrip()
    if not probe.startswith(">"):
        if probe.startswith("@"):
            return None, ("That looks like FASTQ (reads with quality scores), not FASTA. "
                          "PathoShield needs an assembled genome or plasmid: a FASTA with '>' headers.")
        return None, "That does not look like FASTA (no '>' header line)."
    return text, None

# ------------------------------------------------------------------ outputs

def _coord_num(v):
    """flaw 634: a locus coordinate reads as its NUMBER, never as its Python
    shape - the flaw 551/571/600 law, applied to the locus. The OLD fmt_loc
    gated the span on isinstance(x, int) alone, so two plain ints were
    trusted blindly and a locus that cannot exist in a 1-based report
    printed as a real one: start -5 end -1 rendered "chr1:-5--1", 0-0
    rendered "chr1:0-0", and a REVERSED span 500-100 rendered
    "chr1:500-100". A coordinate reads as a number only when it is a plain
    int (bools are not ints, flaw 571's law); a span is real only when
    both ends read and 1 <= start <= end. Everything else keeps the "?"
    path - the range check is the same honesty flaw 571 gave bools, not a
    new shape law."""
    if isinstance(v, bool):
        return None
    return v if isinstance(v, int) else None


def fmt_loc(hit):
    # every key read defensively: a report row missing an optional field must not
    # take the whole results page down. flaw 515: a row that is not a dict
    # carries no locus at all and reads as "?", not as a crash.
    if not isinstance(hit, dict):
        return "?"
    contig = hit.get("contig", "?")
    start, end = hit.get("start"), hit.get("end")
    # flaw 571: a bool is an int to isinstance, so a report row carrying
    # True/False in its coordinate fields rendered as "contig:1-1" - a locus
    # that does not exist - instead of the honest "?" every other odd shape
    # gets (flaw 551's law: bools are not coordinates). Real coordinates,
    # ints included, still format as before.
    s_num, e_num = _coord_num(start), _coord_num(end)
    span = (f"{s_num:,}-{e_num:,}"
            if s_num is not None and e_num is not None
            and s_num >= 1 and s_num <= e_num else "?")  # flaw 634
    # flaw 613: the contig name and the strand read as VALUES not shapes
    # (the same law every export's text cells already follow): a bytes
    # contig name decodes, a container name reads "?", never b'chr1'
    return (f'{_badge_text(contig) or "?"}:{span} '
            f'({_badge_text(hit.get("strand", "?")) or "?"})')

def _csv_safe(value):
    """Neutralize spreadsheet formula injection: cells starting with = + - @,
    a tab, CR or LF (Excel treats those as formula or row-start hooks too)."""
    s = str(value)
    return "'" + s if s[:1] in ("=", "+", "-", "@", "\t", "\r", "\n") else s

def _csv_pmids(pmids):
    # flaw 596: the HTML side read a dict/set/frozenset pmids field as text
    # (flaw 590: a dict yields its keys, no str() brace text) but the CSV
    # writer still str()'d the whole container, so the same row exported BOTH
    # ways disagreed: the CSV Evidence cell carried the Python repr
    # "{87654321, 12345678}" or "{'p1': '12345678'}", braces and quotes
    # included. And NEITHER side sorted the unordered containers, so a set
    # exported in hash-seed-dependent order - five python runs of the same
    # report produced five different PMID strings, breaking the
    # deterministic-ordering promise every export shares. Containers join
    # like the HTML law joins them; the unordered ones sort by text first,
    # lists/tuples keep their (meaningful) input order. Scalars read as
    # their text (flaw 513).
    # flaw 616: a bytes-wrapped pmids field decodes like the HTML law decodes
    # it, never the b'...' repr in the machine-readable Evidence column
    if isinstance(pmids, (bytes, bytearray)):
        pmids = pmids.decode("utf-8", "replace")
    # flaw 635: flaw 616's own law, one level deeper. The CONTAINER was
    # un-braced, but its ENTRIES still read as their Python shape (str()):
    # a pmids field carried as a list exported the bytes entry's repr
    # "b'12345678'" and the text "None" for a None entry into the
    # machine-readable Evidence column, and a nested container exported
    # "[1]" - the exact junk flaw 616 was written to prevent, sitting one
    # level inside the container. Every entry reads through the badge law
    # (the value, never the shape, flaw 601's chain), and an entry whose
    # badge read is empty (None names no PMID) drops out, matching the
    # HTML lane which already skips entries it cannot use.
    if isinstance(pmids, (list, tuple)):
        return "; ".join(t for t in (_badge_text(p_) for p_ in pmids) if t)
    if isinstance(pmids, (dict, set, frozenset)):
        return "; ".join(t for t in (_badge_text(k) for k in sorted(pmids, key=str)) if t)
    # flaw 710: the tail below str()'d whatever survived the container gates,
    # so a pmids field carried as a dict view, a range or a generator
    # exported its Python repr ("range(0, 3)", "<generator object ...>") into
    # the machine-readable Evidence column - the exact junk flaw 596/616 were
    # written to keep out, one shape past their gates. A view or a range is
    # the dict's/counter's own content: it reads item by item through the
    # badge law like a list. Every other one-shot iterable (a generator, an
    # iterator) never materializes and reads as no pmids, never its repr.
    if isinstance(pmids, (_KeysViewABC, _ValuesViewABC, _ItemsViewABC, range)):
        return "; ".join(t for t in (_badge_text(p_) for p_ in list(pmids)) if t)
    if isinstance(pmids, _IterableABC) and not isinstance(pmids, str):
        return ""
    return str(pmids or "")

def _finite_report(obj, _depth=0):
    """flaw 447: json.dumps by default writes NaN and Infinity as bare tokens,
    which is NOT valid JSON: strict readers (jq, a browser's JSON.parse, R's
    fromJSON) refuse the whole file, so one non-finite number in a report row
    exported as a file no downstream tool can open. Non-finite floats become
    null instead, which every reader accepts and which honestly says 'no
    number here' (the same value prints as nan in the CSV/TXT)."""
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if isinstance(obj, dict):
        # flaw 629: the recursion above fixed VALUES and never touched KEYS.
        # json.dumps stringifies int/bool/None keys, but a hand-built report
        # row carrying a bytes key (b"ndm1") or a tuple key ((1, 2)) passed
        # _finite_report unchanged and the writer's bare json.dumps raised
        # TypeError - the whole JSON export died instead of writing a file,
        # the exact hard failure flaw 447's law was written to prevent.
        # A bytes key decodes as text (the flaw 595 law: the content, never
        # the repr) and any other non-string key reads as its text, so every
        # key json.dumps sees is already a str.
        def _report_key(k):
            if isinstance(k, (bytes, bytearray)):
                return bytes(k).decode("utf-8", "replace")
            if not isinstance(k, str):
                return str(k)
            return k
        # flaw 642: the walker above recursed VALUES (and since flaw 629
        # keys too) with NO depth cap, so a self-referential list or dict
        # value in the report row recursed forever and killed the JSON
        # export with RecursionError - the exact hard failure flaw 447's
        # law was written to prevent; and even a surviving cycle would only
        # move the crash into json.dumps itself ("ValueError: Circular
        # reference detected"). The flaw 641 depth-floor law applies here
        # too: past the floor (the real database never reaches 4 container
        # levels) a dict reads as {} and a sequence reads as [], so the
        # cycle ends with a read, never a crash, and no cycle survives
        # into json.dumps.
        if _depth > 4:
            return {}
        return {_report_key(k): _finite_report(v, _depth + 1) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        # flaw 642: the same depth-floor law the dict branch carries
        if _depth > 4:
            return []
        return [_finite_report(v, _depth + 1) for v in obj]
    # flaw 597: the CSV/HTML readers read set/frozenset/bytes row fields as
    # text (flaws 590/596/513/595), but the JSON writer's _finite_report
    # fell every other container straight through to json.dumps'
    # default=str, so a hand-built report row carrying a set of PMIDs
    # exported the Python repr string "{'12345678', '87654321'}", a
    # frozenset drug class exported "frozenset({'carbapenem'})", and a
    # bytes gene name exported "b'ndm1'" - repr junk in a file meant for
    # machine readers, and hash-seed-dependent for a set. Sets and
    # frozensets export as a real JSON array, sorted by text so one report
    # exports identically on every run; bytes and bytearrays decode as
    # text (the flaw 595 law: the content, never the repr).
    if isinstance(obj, (bytes, bytearray)):
        return obj.decode("utf-8", "replace")
    if isinstance(obj, (set, frozenset)):
        # flaw 642: same depth-floor law. A set itself can never sit inside a
        # cycle (its items must be hashable, and in Python no hashable
        # container can contain itself), but a set nested deep inside a
        # cyclic list or dict still reaches this branch on every walk, so
        # the floor caps it like every other walker.
        if _depth > 4:
            return []
        return [_finite_report(v, _depth + 1) for v in sorted(obj, key=str)]
    # flaw 707: the flaw 597 law reached sets and bytes but the walker still
    # handed every other iterable straight to the writer, where json.dumps'
    # default=str turned it into its REPR string in the machine-readable
    # file: a dict_values drug list exported "dict_values(['Quinolone'])", a
    # generator "<generator object at 0x...>" - the exact junk 597 removed,
    # surviving only while the repr does. The flaw 706 law applies at the
    # JSON boundary: a dict view is the dict's own content, so keys/values
    # export as a real JSON array in the view's own order (dict order is
    # already deterministic, no sort needed - a view is not a hash-random
    # set); a range exports its list; every other iterable that is not a
    # string is NEVER materialized (a one-shot iterator must not be consumed
    # by an export, and an infinite one must not hang it) and reads as [],
    # the depth-floor's own "no readable shape" value.
    if isinstance(obj, (_KeysViewABC, _ValuesViewABC, _ItemsViewABC, range)):
        if _depth > 4:
            return []
        return [_finite_report(v, _depth + 1) for v in obj]
    if isinstance(obj, _IterableABC) and not isinstance(obj, str):
        return []
    return obj


def _write_csv(report, meta, path):
    # flaw 525: a report or meta value in a non-dict shape reads as empty
    # (the flaw 516 law), so the export writes a header-only CSV instead of
    # crashing the run's export step
    if not isinstance(report, dict):
        report = {}
    if not isinstance(meta, dict):
        meta = {}
    # flaw 542: a path that is not a string names no destination, so the
    # export writes nothing instead of a TypeError from open()
    if not isinstance(path, str):
        return
    # utf-8-sig: the BOM makes Excel read the file as UTF-8 instead of mojibake
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        # flaw 492: the CSV carried no critical flag at all - the one
        # machine-readable export lost the single most important
        # classification (the TXT names the markers, the HTML shows the red
        # banner, the CSV said nothing). The flag is re-derived with the
        # engine's own predicate (is_critical gene, or the row's phenotype
        # names a carbapenem), which is exactly how interpret() builds its
        # critical list for detected and partial calls; low-confidence rows
        # stay blank, matching the engine's exclusion, and point mutations
        # use the same predicate.
        w.writerow(["call", "gene", "allele", "accession", "identity_pct",
                    "coverage_pct", "drug_class", "phenotype", "mechanism", "pmids",
                    "contig", "start", "end", "codon_start", "codon_end", "strand",
                    "species_ref", "notes", "critical"])

        def _crit_flag(row):
            return ("Yes" if (is_critical(row.get("gene", ""))
                              or phenotype_names_carbapenem(row.get("phenotype", ""),
                                                            row.get("notes")))
                    else "")
        # the injection guard covers only free-text columns: strand is always
        # '+' or '-' from the engine's enum and the numeric columns are numbers,
        # so guarding them corrupted every minus-strand row into "'-"
        # species_ref (col 16) is free text from the reference database's
        # phenotype tables, which the operator can rebuild with their own
        # content: it gets the same injection guard as every other text column
        # notes (col 17) is free text from the reference tables too: same guard
        TEXT_COLS = (0, 1, 2, 3, 6, 7, 8, 9, 10, 16, 17)

        # strand (col 15) is the engine's enum "+" or "-", so it stays raw;
        # anything else in that column (a corrupted reference row, a future
        # caller) is free text from an untrusted source and gets neutralized
        def guarded(row):
            out = []
            for i, c in enumerate(row):
                # flaw 632: a NUL byte is not text. A consumer-supplied row
                # (or a contig name from binary junk read as text) can carry
                # U+0000, and the writer passed it through RAW: the exported
                # CSV is a file no downstream tool can open cleanly (Excel
                # flags it as corrupt and offers repair, strict RFC 4180
                # readers refuse it), which breaks the same promise flaw 447
                # already keeps for the JSON export. A NUL is stripped and
                # the rest of the text survives; the read never invents or
                # silently drops the row.
                if isinstance(c, str) and "\x00" in c:
                    c = c.replace("\x00", "")
                if i in TEXT_COLS:
                    out.append(str(_csv_safe(c)))
                elif i == 15 and str(c) not in ("", "+", "-"):
                    out.append("'" + str(c))
                else:
                    out.append(str(c))
            return out
        # flaw 559: a group that is not a list of dicts (a string, None, a
        # hit row that is not a dict) crashed the export after the report
        # itself was already accepted; the flaw 516 law reads the bad shape
        # as empty/skipped, never invented data
        def _rows(group):
            return group if isinstance(group, (list, tuple)) else []
        # flaw 611: a CSV number cell reads its VALUE, never its shape: a
        # bytes-wrapped number decodes, a container names no number and reads
        # empty, so no repr junk lands in the machine-readable columns
        def _cell_num(v):
            if v is None:
                return ""
            if isinstance(v, (bytes, bytearray)):
                return v.decode("utf-8", "replace")
            if isinstance(v, (list, tuple, dict, set, frozenset)):
                return ""
            # flaw 631: a bool is not a number (the flaw 564 law) and a
            # non-finite float is not one either (the flaw 577/615 law): both
            # passed the shape checks and landed RAW in the machine-readable
            # columns as the cells "True" / "False" / "nan" / "inf", so a
            # stats run over the exported CSV hit a text cell inside a
            # numeric column. A numeric column carries a number or nothing:
            # the empty cell is the honest "no number here", matching how
            # None and containers already read.
            if isinstance(v, bool):
                return ""
            if isinstance(v, float) and not math.isfinite(v):
                return ""
            return v
        for call, group in (("detected", report.get("detected", [])),
                            ("partial", report.get("partial", [])),
                            # the TXT summary points readers at the CSV for the
                            # low-confidence clusters, so the CSV must carry them
                            ("low-confidence", report.get("low_confidence", []))):
            for h in _rows(group):
                if not isinstance(h, dict):
                    continue
                row = [call, _badge_text(h.get("gene", "")), _badge_text(h.get("allele", "")), _badge_text(h.get("accession", "")),
                       _cell_num(h.get("identity_pct", "")), _cell_num(h.get("coverage_pct", "")),
                       _badge_text(h.get("drug_class", "")),
                       _badge_text(h.get("phenotype", "")), _badge_text(h.get("mechanism", "")), _csv_pmids(h.get("pmids", "")),
                       _badge_text(h.get("contig", "")), _cell_num(h.get("start", "")), _cell_num(h.get("end", "")), "", "", _badge_text(h.get("strand", "")), "",
                       _badge_text(h.get("notes", "")),
                       _crit_flag(h) if call in ("detected", "partial") else ""]
                w.writerow(guarded(row))
        for m in _rows(report.get("mutations", [])):
            if not isinstance(m, dict):
                continue
            # flaw 605: the mutation row reads its text cells as VALUES not
            # shapes, same law as the detected row above (flaw 604); identity/
            # coverage/coordinates keep their number laws.
            row = ["point_mutation", _badge_text(m.get("gene", "")), _badge_text(m.get("change", "")),
                   _badge_text(m.get("gene_ref", "")), _cell_num(m.get("identity_pct", "")),
                   _cell_num(m.get("coverage_pct", "")), _badge_text(m.get("drug_class", "")),
                   _badge_text(m.get("phenotype", "")), _badge_text(m.get("mechanism", "")), _csv_pmids(m.get("pmids", "")),
                   _badge_text(m.get("contig", "")), _cell_num(m.get("start", "")), _cell_num(m.get("end", "")),
                   _cell_num(m.get("codon_start", "")), _cell_num(m.get("codon_end", "")),
                   _badge_text(m.get("strand", "")), _badge_text(m.get("species_ref", "")),
                   _badge_text(m.get("notes", "")), _crit_flag(m)]
            w.writerow(guarded(row))

def _cleanup_note(cleanup):
    """flaw 449: read_fasta removes gap characters ('-', '.', '*'), digits and
    internal whitespace from inside sequence lines, which SHIFTS every reported
    coordinate after a removed character relative to the caller's original
    file. A reader cross-checking a locus against the original FASTA in a
    genome browser would land on the wrong base and never learn why, so the
    report carries this note whenever anything was removed. Empty (nothing
    removed) returns "", so clean files render nothing new."""
    # flaw 524: a cleanup summary that is not a dict (None covered by the
    # falsy guard above) reads as nothing removed, never a crash
    if not isinstance(cleanup, dict):
        return ""
    parts = []
    # flaw 561: a cleanup count that is not a real number crashed the note
    # (the string 'many' -> ValueError from the ',' format spec, a list ->
    # TypeError); the flaw 516 law reads it as the default 0
    def _fmt_count(v):
        # flaw 639: a huge INT count reached math.isfinite() bare, which
        # raises OverflowError (int too large to convert to float) past the
        # isinstance gate; the note builder serves both the TXT and HTML
        # paths, so one corrupted count took the render down. The flaw
        # 636/638 law: the isinstance gate first, the isfinite read inside a
        # try, a number beyond float range reads as the fallback "0".
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            try:
                if math.isfinite(v):
                    return f"{v:,}"
            except (ValueError, OverflowError):
                pass
        return "0"
    if cleanup.get("total_removed"):
        parts.append("This file carried %s character(s) inside its sequence lines that were "
                     "removed before screening (gap/dot/star: %s, digits: %s, spaces: %s) "
                     "across %s record(s). Coordinates in this report count the cleaned "
                     "sequence, so a position after a removed character sits earlier than "
                     "in the original file."
                     % (_fmt_count(cleanup.get('total_removed', 0)),
                        _fmt_count(cleanup.get('gap_chars_removed', 0)),
                        _fmt_count(cleanup.get('digits_removed', 0)),
                        _fmt_count(cleanup.get('spaces_removed', 0)),
                        _fmt_count(cleanup.get('records_affected', 0))))
    # flaw 499: non-IUPAC junk (binary garbage from a corrupt download, the
    # UTF-8 replacement character from a wrongly-decoded file) folds into N.
    # That does NOT shift coordinates (replaced, not removed), but N breaks
    # k-mer seeds and reads as unknown in every alignment, so a file that
    # carried megabytes of junk screened quiet and the report said nothing
    # about why. Say it.
    if cleanup.get("unknown_chars_replaced"):
        parts.append("This file also carried %s character(s) that are not valid DNA letters "
                     "(corrupt bytes or symbols); they were read as N (unknown) across %s "
                     "record(s). N bases cannot seed or align, so genes inside those runs "
                     "cannot be detected."
                     % (_fmt_count(cleanup.get('unknown_chars_replaced', 0)),
                        _fmt_count(cleanup.get('records_with_unknown', 0))))
    # flaw 501: sequence found before the first '>' header line that was too
    # short to raise (under 200 bp) was dropped with no record anywhere. If it
    # looked like real DNA the reader deserves to know it was never screened.
    if cleanup.get("orphan_bp_dropped"):
        parts.append("This file also carried %s bp of sequence before the first '>' header "
                     "line. It belongs to no record, so it was NOT screened; if that block "
                     "is part of your sample, add a '>' header line above it (like >contig_1) "
                     "and run again."
                     % _fmt_count(cleanup.get('orphan_bp_dropped', 0)))
    return " ".join(parts)


def _write_txt(report, meta, path):
    # flaw 525: a report or meta value in a non-dict shape reads as empty
    # (the flaw 516 law), so the export writes a valid empty summary
    # instead of crashing the run's export step
    if not isinstance(report, dict):
        report = {}
    if not isinstance(meta, dict):
        meta = {}
    # flaw 542: a path that is not a string names no destination, so the
    # export writes nothing instead of a TypeError from open()
    if not isinstance(path, str):
        return
    L = []
    L.append("PathoShield %s - AMR screening summary" % PATHOSHIELD_VERSION)
    # flaw 617: every meta line a human reads reads the badge law - a bytes
    # or container value decoded, never str()'s b'x' / ['x'] repr junk in
    # the summary line (the flaw 601 law, flaw 616 for the by-class line)
    src_name = (_badge_text(meta.get("source")) or "pasted sequence").replace("\n", " ").replace("\r", " ")
    L.append("Input: %s" % src_name)
    _cl_note = _cleanup_note(meta.get("sequence_cleanup"))
    if _cl_note:
        L.append("Note: " + _cl_note)
    L.append("Generated: %s" % _badge_text(meta.get("generated_human", "")))
    L.append("")
    # flaw 560: the TXT has the same group-shape law the CSV got in flaw 559:
    # a group that is not a list of dicts, a row that is not a dict, a
    # mutation missing its gene, or a tables_missing that is not a list reads
    # as skipped/empty, never crash the run's export step
    def _rows(group):
        return [h for h in (group if isinstance(group, (list, tuple)) else [])
                if isinstance(h, dict)]
    det = _rows(report.get("detected", []))
    # flaw 591-B: the critical bucket read straight from the report, so a
    # truthy NON-list (an int or bool a hand-edited report carried) passed
    # `if crit:` and the comprehension below crashed the whole TXT export
    # with "'int' object is not iterable", even though every row is still
    # filtered - the container itself must apply the flaw 516 law
    crit = report.get("critical", [])
    if not isinstance(crit, (list, tuple)):
        crit = []
    muts = _rows(report.get("mutations", []))
    part = _rows(report.get("partial", []))
    if crit:
        # named once per marker, sorted: two copies of one gene fired two
        # rows, and the line used to read "blaOXA-48, blaOXA-48"
        L.append("CRITICAL PRIORITY MARKERS: "
                 + ", ".join(sorted({_badge_text(h.get("display") or h.get("gene", ""))
                                     for h in crit if isinstance(h, dict)})))
    # flaw 610: the number laws live at function level, so the highest-call
    # line and the partial and low-confidence tails all share them even when
    # no call was detected
    def _num_pct(v):
        # flaw 636: a huge int crashed math.isfinite with OverflowError
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            return False
        try:
            return math.isfinite(float(v))
        except OverflowError:
            return False
    def _fmt_pct(v):
        return ("%.2f" % float(v)) if _num_pct(v) else _badge_text(v)
    if det:
        L.append("Acquired resistance genes detected: %d" % len(det))
        # flaw 448: max() over identity_pct picks the FIRST row whenever a NaN
        # sits in the list (every NaN comparison is False, so later rows never
        # beat it), so the TXT named a wrong gene "Highest-identity call"; and
        # a non-numeric identity raised TypeError, killing the whole export.
        # Rank only rows whose identity is a finite number; fall back to the
        # first row when none is, and never crash on a string value.
        ranked = [h for h in det if _num_pct(h.get("identity_pct"))]
        best = max(ranked, key=lambda h: float(h["identity_pct"])) if ranked else det[0]
        L.append("Highest-identity call: %s at %s%% identity, %s%% allele coverage"
                 % (_badge_text(best.get("allele", "")), _fmt_pct(best.get("identity_pct")),
                    _fmt_pct(best.get("coverage_pct"))))
    # flaw 547: a by-class summary that is not a list reads as no rows
    # instead of "'float' object is not iterable" from the loop
    _bc = report.get("by_class", [])
    for c in (_bc if isinstance(_bc, (list, tuple)) else []):
        if isinstance(c, dict):
            # flaw 616: the by-class line reads the badge law like every other
            # text it prints - a bytes class/genes name decodes, never b'x'
            L.append("  %s: %s" % (_badge_text(c.get("drug_class", "")) or "unknown class",
                                    ", ".join(_field_names(c.get("genes", [])))))
        else:
            L.append("  %s" % _badge_text(c))
    if muts:
        L.append("Resistance point mutations: %d" % len(muts))
        for m in muts:
            L.append("  %s %s (%s)" % (_badge_text(m.get("gene", "")), _badge_text(m.get("change", "")), _badge_text(m.get("drug_class", ""))))
    psm = _badge_text(meta.get("point_scan_mode", "none")) or "none"
    if psm and psm != "none":
        # the internal mode word ("one"/"all") meant nothing to a reader of the
        # TXT: name the species table(s) the scan actually used, like the HTML
        # species pill does
        # flaw 562: a species-table list that is not a list crashed the join
        # (an int -> TypeError 'can only join an iterable') and a point_stats
        # that is not a dict crashed the stat reads (a str -> AttributeError
        # on .get); both read as empty, matching the flaw 516 law
        _tables = meta.get("species_tables", []) or []
        if not isinstance(_tables, (list, tuple, set)):
            _tables = []
        _pst = (meta.get("point_stats", {}) or {})
        if not isinstance(_pst, dict):
            _pst = {}
        if psm == "one":
            # flaw 585: the join read the entries RAW, so a list carrying a
            # non-string (a number or a mixed list a consumer-supplied meta
            # brought in) crashed the whole TXT export with TypeError
            # "expected str instance" - the HTML species pill already renders
            # each entry through _text, the TXT side does the same now
            _scan_desc = ", ".join(_badge_text(t) for t in _tables) or "one species table"
        elif psm == "all":
            _scan_desc = ("all %d species tables" % len(_tables)) if _tables else "all species tables"
        else:
            _scan_desc = str(psm)
        # flaw 546: a point-scan stat that is not a number reads as 0
        _gm = _num_or(_pst.get("genes_mapped"), 0)
        _gd = _num_or(_pst.get("genes_distinct", _gm), _gm)
        if _gd == _gm:
            L.append("Point-mutation scan: %s (%d wild-type gene(s) mapped)"
                     % (_scan_desc, _gm))
        else:
            # copies are not genes: say both numbers when they differ
            L.append("Point-mutation scan: %s (%d mapped copies across %d wild-type gene(s))"
                     % (_scan_desc, _gm, _gd))
        _missing_tables = (_pst.get("tables_missing") or [])
        if not isinstance(_missing_tables, (list, tuple, set)):
            _missing_tables = []
        if _missing_tables:
            # flaw 594: the flaw 546 guard checked the CONTAINER shape but not
            # the ITEMS, so a consumer-supplied meta carrying a non-string in
            # tables_missing (a number, None, a nested list) crashed the whole
            # TXT export with TypeError "'<' not supported between instances of
            # 'int' and 'str'" from sorted() - after the JSON and CSV files had
            # already landed. A non-string names no table (the flaw 574 law,
            # the species list's own fix): it drops out, the sort runs over
            # names only.
            _missing_tables = [t for t in _missing_tables if isinstance(t, str)]
        if _missing_tables:
            L.append("Point-mutation tables MISSING from the bundled database (scan skipped "
                     "for them): %s" % ", ".join(sorted(_missing_tables)))
    if part:
        L.append("Partial hits (not calls): %d" % len(part))
        for h in part[:10]:
            L.append("  %s (%s%% id, %s%% cov)" % (_badge_text(h.get("allele", "")), _fmt_pct(h.get("identity_pct", "")), _fmt_pct(h.get("coverage_pct", ""))))
        if len(part) > 10:
            L.append("  ...and %d more (see the full JSON/CSV report)" % (len(part) - 10))
    low = _rows(report.get("low_confidence", []))
    if low:
        L.append("Low-confidence clusters (hidden from calls): %d" % len(low))
        for h in low[:10]:
            L.append("  %s (%s%% id, %s%% cov)" % (_badge_text(h.get("allele", "")), _fmt_pct(h.get("identity_pct", "")), _fmt_pct(h.get("coverage_pct", ""))))
        if len(low) > 10:
            L.append("  ...and %d more (see the full JSON/CSV report)" % (len(low) - 10))
    L.append("")
    th = meta.get("thresholds", {})
    if not isinstance(th, dict):
        th = {}
    # flaw 546: a threshold that is not a number reads as its default in the
    # machine-readable footer instead of a "Unknown format code 'f'" crash
    _th_id = _num_or(th.get("min_identity"), 0.90)
    _th_cov = _num_or(th.get("min_coverage"), 0.90)
    _th_part = _num_or(th.get("partial_coverage"), 0.60)
    _th_rep = _num_or(th.get("min_report_identity"), 0.70)
    L.append("Call thresholds: >=%.0f%% identity AND >=%.0f%% allele coverage (CGE ResFinder convention)."
             % (100 * _th_id, 100 * _th_cov))
    L.append("Partial: %.0f-%.0f%% coverage at >=%.0f%% identity, or >=%.0f%% coverage at %.0f-%.0f%% identity (reporting floor)."
             % (100 * _th_part, 100 * _th_cov,
                100 * _th_id,
                100 * _th_cov, 100 * _th_rep,
                100 * _th_id))
    # flaw 582: the % operator reads a tuple value as its ARGUMENT tuple, so a
    # meta carrying a tuple in ambiguous_bases_pct ("(1, 2)" was meant as the
    # value, Python heard two format args) crashed the whole TXT export with
    # "not all arguments converted during string formatting" after the JSON
    # and CSV files had already landed. The stat pills read every report
    # number under the _num_or law (flaw 545/564); the footer line does too:
    # a finite number keeps its value, everything else reads as 0, never a
    # formatting crash.
    L.append("Ambiguous bases (N and IUPAC codes): %s%%" % _num_or(meta.get("ambiguous_bases_pct", 0), 0))
    L.append("Research-use in silico screen. Not a clinical diagnostic; confirm with phenotypic AST.")
    L.append("Screened against %s"
             % (_badge_text(meta.get("db_line")) or "CGE ResFinder + PointFinder"))
    with open(path, "w", encoding="utf-8") as fh:
        # flaw 632: the same NUL law the CSV applies, at the TXT's single
        # write point: a NUL byte a consumer-supplied row carried must not
        # land raw in the machine-readable summary text.
        fh.write("\n".join(L).replace("\x00", "") + "\n")

# ------------------------------------------------------------------ screening

def _pf_dirs_with_tables(root=PFDB):
    """Species directories in the bundled PointFinder database that carry at
    least one wild-type .fsa, whatever the curated species list offers. A
    stray folder like docs/ has no .fsa and never counts."""
    # flaw 539: a root that is not a path-like value holds no species
    # directories, so it reads as none found, instead of a TypeError from
    # os.listdir or os.path.join; a species directory whose own listing
    # fails (permissions) is skipped, not fatal
    if not isinstance(root, (str, bytes, os.PathLike)):
        return []
    try:
        names = os.listdir(root)
    except OSError:
        return []
    out = []
    for d in sorted(names):
        p = os.path.join(root, d)
        try:
            has_fsa = os.path.isdir(p) and any(
                f.endswith(".fsa") for f in os.listdir(p))
        except OSError:
            continue
        if has_fsa:
            out.append(d)
    return out


def _unused_pf_note(species_count, root=PFDB):
    """flaw 444: the bundled PointFinder database used to carry species tables
    the curated list never offers (it shipped with a complete plasmodium
    falciparum wild-type set), so the 'all species tables' claim was not
    literally true and nothing told anyone. The all-species scan note now
    names what sits on disk but is not offered."""
    extra = [d for d in _pf_dirs_with_tables(root) if d not in PF_SPECIES]
    if not extra:
        return ""
    return ("the bundled PointFinder database also carries wild-type tables for "
            + ", ".join(extra)
            + ", which this build does not offer as an organism choice, so "
            "'all species tables' means the "
            + str(species_count) + " offered species")


def _point_scan_plan(species_choice):
    """Turn the organism dropdown/API value into (species, point_mode, note).

    A non-string value (a JSON array or object sent through the gradio API)
    used to crash `species_choice in PF_SPECIES` with a raw TypeError
    (unhashable type) instead of taking the honest "unrecognized" path:
    the branch exists to tolerate bad choices, so a bad TYPE must degrade
    the same way, not kill the screen after the databases loaded.
    """
    # flaw 712: the organism choice reads through the invisible-char law and
    # strips stray padding, the same law the table headers follow (flaw 688)
    # and include_classes follows (flaw 690) and the filename checks follow
    # (flaw 684): a gradio API caller passing '  escherichia_coli  ' or a
    # zero-width-tainted 'escherichia_coli\u200b' matched nothing raw, and
    # the point-mutation scan silently SKIPPED even though the caller asked
    # for a supported species -- the user's species scan vanished because a
    # character nobody can see rode in with the choice. The match runs on
    # the clean text; the skip note still reports the raw value as given.
    _choice = (species_choice.strip().translate(_ZW_TRANSLATE)
               if isinstance(species_choice, str) else species_choice)
    if isinstance(_choice, str) and _choice in PF_SPECIES:
        return [_choice], "one", ""
    # flaw 569: truthiness made the branches disagree about what an
    # unrecognized choice is. A non-empty bad value (a list [1], a float 3.5)
    # took the honest "skipped" path, but a falsy non-string one (0, False,
    # [], {}, set()) fell through to "all tables" - the slowest scan the app
    # offers - even though it is exactly as unrecognized. Only the values that
    # actually mean "no species picked" take the all-tables path now: the
    # dropdown's own "" sentinel and None; every other shape degrades the same
    # way the docstring already promises.
    if species_choice is None or species_choice == "":
        return list(PF_SPECIES), "all", ""
    return [], "skipped", (f"the organism choice {species_choice!r} matched no supported "
                           "PointFinder species, so the point-mutation scan was skipped")


def _as_progress(progress):
    """flaw 572: the UI's progress tracker arrives as a callable the screen
    pokes five times (a fraction plus a status line). A consumer-supplied
    progress in a non-callable shape (a number, a string, a dict a consumer
    wrote in place of the tracker) is not a tracker: it reads as NO progress
    reporting, a no-op that swallows the five pokes, instead of a TypeError
    that killed the whole screen after the databases were already loaded.
    None keeps its meaning (the caller gave none, so the UI's own tracker is
    used); a real callable is passed through untouched, its own behaviour
    its own business."""
    if progress is None:              # a fresh Progress per call, never a module-level shared one
        return gr.Progress()
    if not callable(progress):
        def _noop(*_a, **_k):
            return None
        return _noop
    return progress


def run_screen(fasta_text, species_choice, source_name=None, progress=None):
    """Screen FASTA text; returns (results_html, report_files, runtime_text)."""
    progress = _as_progress(progress)
    dbs_ok, dbs_problem, pfdb_ok, pfdb_problem = ensure_dbs()
    if not dbs_ok:
        return _error_card(
            "PathoShield could not prepare its reference databases: " + dbs_problem,
            title="The reference databases could not be prepared",
            hint="This is a Space-side setup problem, not your input. A Settings > "
                 "Factory reboot on the Space usually clears it.")

    # ---- input guards run FIRST: bad input never pays the database-load cost
    # paste-path size cap: the upload path caps the file (40 MB) and its
    # decompressed content (200 MB), but a PASTED string arrived uncapped, so a
    # multi-GB paste through the paste box or the gradio API was parsed in full
    # -- and read_fasta holds several copies of the text at once (raw, split
    # lines, joined chunks, cleaned copy) -- which can OOM the whole Space.
    # flaw 628: the paste cap guarded only isinstance(fasta_text, str). A
    # bytes paste (a gradio API caller can pass bytes) skipped the cap
    # entirely, so read_fasta parsed it in full - the exact multi-hundred-MB
    # OOM vector the cap exists to stop - and read_fasta's non-str branch
    # then str()-ed the bytes into their repr ("b'>plasmid_1\\nATG...'"),
    # so even an honest, valid bytes FASTA screened as garbage: the b'
    # prefix glued before the first header read as orphan bp and every
    # newline arrived escaped, which left zero contigs - a real sequence
    # silently discarded. A bytes paste now pays the same cap on its byte
    # length and is decoded to real text before the read.
    if isinstance(fasta_text, (bytes, bytearray)):
        if len(fasta_text) > MAX_PASTE_CHARS:
            return _error_card(
                f"That paste is {len(fasta_text)/1e6:,.0f} MB of text. PathoShield screens "
                "genomes and plasmids, so sequence text is capped at "
                f"{MAX_PASTE_CHARS//1_000_000} MB. If this is a whole-genome shotgun run, "
                "screen one assembly at a time.",
                title="The pasted sequence is too large")
        fasta_text = fasta_text.decode("utf-8", errors="replace")
    if isinstance(fasta_text, str) and len(fasta_text) > MAX_PASTE_CHARS:
        return _error_card(
            f"That paste is {len(fasta_text)/1e6:,.0f} MB of text. PathoShield screens "
            "genomes and plasmids, so sequence text is capped at "
            f"{MAX_PASTE_CHARS//1_000_000} MB. If this is a whole-genome shotgun run, "
            "screen one assembly at a time.",
            title="The pasted sequence is too large")
    cleanup = {}
    try:
        contigs = read_fasta(fasta_text, is_path=False, notes=cleanup)
    except MemoryError:
        return _error_card("The Space ran out of memory reading this sequence. "
                           "Try a smaller plasmid or contig subset first.")
    except ValueError as e:
        return _error_card(str(e))
    except Exception as e:
        # flaw 464: the generic parse card used to swallow the real exception
        # with no log line, so a genuine bug inside read_fasta presented as
        # "is it plain FASTA text?" and left the Space log empty while the
        # database guard right below prints its own failures
        brief = re.sub(r"(?<!\w)/(?:[\w.\-]+/)+[\w.\-]+", "<path>",
                       f"{type(e).__name__}: {e}")
        print(f"[PathoShield] sequence parse error: {brief}")
        return _error_card("The sequence text could not be parsed. Is it plain FASTA text?")
    if not contigs:
        return _error_card(
            "No sequence found. A FASTA file starts with a '>' header line (like >contig_1) "
            "followed by the sequence on the next lines.")
    total_bp = sum(len(s) for _, s in contigs)
    if total_bp < 500:
        return _error_card(
            f"Only {total_bp:,} bp of sequence came through. A real plasmid or genome is "
            "thousands to millions of letters long - check the file wasn't truncated.")
    if total_bp > MAX_GENOME_BP:
        return _error_card(
            f"That is {total_bp/1e6:.1f} million bp. PathoShield is built for plasmids and "
            f"bacterial isolate assemblies (up to {MAX_GENOME_BP//1_000_000} Mb); larger "
            "pangenomes or eukaryote genomes need a different tool.")

    # every IUPAC ambiguity code counts as ambiguous, not just N: R/Y/K/M...
    # are equally unreadable to the k-mer scanner. read_fasta uppercases, so a
    # single uppercase alphabet covers both cases.
    # one C-speed pass per base letter instead of eleven: after read_fasta's
    # cleanup the only letters left are ACGT plus IUPAC codes, so the ambiguous
    # bases are exactly the bases that are NOT A, C, G or T
    n_ambiguous = total_bp - sum(s.count(c) for _, s in contigs for c in "ACGT")
    pct_amb = 100.0 * n_ambiguous / total_bp

    # a broken PointFinder archive skips the point scan without touching the
    # acquired-gene scan, which needs only ResFinder
    if not pfdb_ok:
        species, point_mode = [], "skipped"
        point_mode_note = ("the PointFinder database could not be prepared (" + pfdb_problem +
                           "), so the point-mutation scan was skipped; the "
                           "acquired-gene scan is unaffected")
    # species choice: one table (fast), all tables (slow), or an unrecognized value (skip)
    else:
        species, point_mode, point_mode_note = _point_scan_plan(species_choice)
        if point_mode == "all":
            point_mode_note = _unused_pf_note(len(species))
    progress(0.05, desc="Loading reference databases ...")
    # read BEFORE the load: a wall-clock guess cannot tell a cache hit from a
    # fast warm disk, so the flag comes from the cache itself
    db_cached = refdb_cache_has(species)
    t_db = time.time()
    # the db load sits outside the engine try/except below on purpose (the
    # engine needs a refdb to exist), so it carries its own guard: a corrupt or
    # unreadable bundled archive used to escape run_screen as a raw component
    # error instead of a card explaining what broke (flaw 381)
    try:
        refdb = load_refdb(species)
    except MemoryError:
        return _error_card("The Space ran out of memory preparing the reference "
                           "databases. Try again in a few minutes; if it keeps "
                           "failing, open an issue on the GitHub repo.")
    except Exception as e:
        brief = re.sub(r"(?<!\w)/(?:[\w.\-]+/)+[\w.\-]+", "<path>",
                       f"{type(e).__name__}: {e}")
        print(f"[PathoShield] reference database error: {brief}")
        return _error_card(
            "PathoShield's bundled reference database failed to prepare (" + brief +
            "). Both scans (acquired genes and point mutations) depend on it, so "
            "nothing can be screened until it is fixed. If this keeps happening, "
            "please open an issue on the GitHub repo.")
    t_db = time.time() - t_db

    t_index = time.time()
    try:
        progress(0.1, desc=f"Indexing {total_bp:,} bp ...")
        gi = GenomeIndex(contigs)
        t_index = time.time() - t_index
        # the k-mer scanner can only seed on unambiguous windows: an input
        # where no 15-letter unambiguous window exists anywhere (an all-N or
        # heavily gap-filled sequence, or a file shredded into sub-15 bp
        # contigs) builds an EMPTY index, and the old path ran the scan
        # anyway and reported a confident-looking clean verdict. Fail loudly.
        if len(gi.keys) == 0:
            if pct_amb >= 1:
                _why = (f"{pct_amb:.1f}% of the {total_bp:,} bases are ambiguous "
                        "(N and IUPAC codes)")
            elif any(len(s) >= 15 for _, s in contigs):
                # flaw 429: a long UNAMBIGUOUS contig can still empty the index:
                # a homopolymer (AAAA...) or a two-letter repeat (ATATAT...)
                # yields only a few distinct 15-letter windows, each lighting up
                # far more genome positions than MAX_POS_PER_KMER, so every
                # seed is dropped as low-complexity noise. The old card blamed
                # short contigs here, which was false for a 600bp poly-A file.
                _why = ("the sequence is highly repetitive (runs of the same or "
                        "two alternating letters), so its few distinct 15-letter "
                        "windows light up too many positions and are all skipped "
                        "as low-complexity seeds")
            else:
                _why = (f"every one of the {len(contigs)} contigs is shorter than "
                        f"the 15-base seed length")
            return _error_card(
                "The scanner could not index this sequence: " + _why + ", so no "
                "15-letter search window exists anywhere and nothing can be screened. "
                "Check the sequence itself: a gap-filled draft assembly may need "
                "re-calling or trimming before it can be screened.",
                title="The sequence cannot be indexed")

        progress(0.3, desc="Scanning for acquired resistance genes ...")
        t0 = time.time()
        hits, scan_stats = detect_alleles(gi, refdb)
        t_alleles = time.time() - t0

        progress(0.7, desc="Reading resistance point mutations ...")
        t1 = time.time()
        muts, mapped, point_stats = detect_point_mutations(gi, refdb)
        muts = dedupe_mutations(muts)
        t_point = time.time() - t1

        report = interpret(hits, muts)
        # present rows in a stable, scannable order: drug class, then strongest evidence first
        # flaw 581: the display sort read h["identity_pct"] DIRECTLY, so a report row
        # missing that optional field (the flaw 504/515 law says a row like that must
        # not take a whole step down) crashed the WHOLE screen with a KeyError right
        # after the bucketing step had carefully kept it alive, and a row carrying a
        # non-numeric identity (a string a consumer-supplied bucket brought in) died
        # with TypeError on the unary minus. The same _num_pct law the TXT export
        # uses reads the field: a finite number keeps its value, everything else
        # sorts as 0 (last among its class), never a crash.
        # flaw 638: the sort's number reader is the module-level _sort_id below
        # flaw 640: the whole display sort is the module-level _sort_display_rows
        report = _sort_display_rows(report)
    except MemoryError:
        return _error_card("The Space ran out of memory screening this input. "
                           "Try a smaller plasmid or contig subset first.")
    except Exception as e:
        brief = re.sub(r"(?<!\w)/(?:[\w.\-]+/)+[\w.\-]+", "<path>",
                       f"{type(e).__name__}: {e}")
        print(f"[PathoShield] unexpected engine error: {brief}")
        return _error_card(f"The screening engine hit an unexpected error ({brief}). "
                           "If this input is a normal plasmid/genome FASTA, please open an "
                           "issue on the GitHub repo with the file description.")

    gen_dt = datetime.now(timezone.utc)
    meta = {
        "tool": f"PathoShield {PATHOSHIELD_VERSION}",
        "generated": gen_dt.isoformat(timespec="seconds"),
        "generated_human": gen_dt.strftime("%a %b %d, %Y %H:%M UTC"),
        # flaw 573: the source label is a text field everywhere a reader
        # meets it (the CSV/TXT cells, the results page), but this line let a
        # truthy NON-STRING source_name (a dict, a list, a number) carry its
        # raw shape into the machine-readable JSON report, where every other
        # report field is a string. The flaw 467 law: a non-string value a
        # consumer supplied reads as its text form; a falsy one (None, "", 0,
        # an empty collection) keeps the "pasted sequence" default.
        "source": (source_name if isinstance(source_name, str)
                   else ("" if not source_name else str(source_name)))
        or "pasted sequence",
        "genome_bp": total_bp, "contigs": len(contigs),
        # capped: a fragmented assembly can carry tens of thousands of contigs
        # and the JSON report must not bloat with their lengths
        "contig_lengths": [len(s) for _, s in contigs][:1000],
        "contig_lengths_capped": len(contigs) > 1000,
        "ambiguous_bases_pct": round(pct_amb, 2),
        "seconds_alleles": round(t_alleles, 1), "seconds_point": round(t_point, 1),
        "seconds_index": round(t_index, 1),
        "seconds_db": round(t_db, 1),
        # .get keeps an unmapped species name from crashing the whole screen
        # into the generic unexpected-error card; the raw key still reports
        "species_tables": [SPECIES_LABELS.get(s, s) for s in species],
        "point_scan_mode": point_mode,
        "point_mode_note": point_mode_note,
        "db_cached": db_cached,
        "point_stats": point_stats,
        "mapped_genes": len(mapped),
        "db_alleles_skipped": int(getattr(refdb, "n_skipped_alleles", 0)),
        "db_pheno_gaps": int(getattr(refdb, "n_alleles_without_phenotype", 0)),
        "db_pheno_blank_keys": int(getattr(refdb, "pheno_rows_skipped_blank_key", 0)),
        "db_pheno_dup_keys": int(getattr(refdb, "pheno_rows_dup_key", 0)),
        "db_line": (f"{refdb.n_alleles:,} bundled ResFinder alleles across {len(refdb.classes)} "
                    f"drug classes, plus CGE PointFinder tables"
                    + (f"; skipped at load: {int(getattr(refdb, 'n_skipped_alleles', 0))} "
                       f"(short {skips.get('too_short', 0)}, N-heavy {skips.get('n_heavy', 0)}, "
                       f"duplicates {skips.get('duplicates', 0)})"
                       if (skips := getattr(refdb, "db_skips", None)) and refdb.n_skipped_alleles
                       else "")),
        "scan": scan_stats,
        "low_confidence_hidden_note": ("low-confidence seed clusters are listed in the report "
                                       "but never called"),
        # counts come from the indexer itself, never a re-derived copy
        "contigs_too_short_to_index": int(getattr(gi, "skipped_short_contigs", 0)),
        # thresholds are the engine's constants, so the app can never report a rule
        # the engine no longer uses
        "thresholds": {"min_identity": MIN_IDENTITY, "min_coverage": MIN_COVERAGE,
                       "partial_coverage": PARTIAL_COVERAGE,
                       "min_report_identity": MIN_REPORT_IDENTITY,
                       "partial_rule": (f"cov>={PARTIAL_COVERAGE:.2f} and "
                                        f"(id>={MIN_IDENTITY:.2f} or cov>={MIN_COVERAGE:.2f})")},
        "references": "CGE ResFinder + PointFinder allele and phenotype tables",
        "citations": CGE_CITE,
        "disclaimer": "Research-use in silico screen. Not a clinical diagnostic. "
                      "Every call is hypothesis-level and needs phenotypic AST confirmation.",
    }
    if cleanup.get("total_removed") or cleanup.get("unknown_chars_replaced"):
        meta["sequence_cleanup"] = dict(cleanup)
    report.update(meta)
    progress(1.0, desc="Done")

    return _finish_screen(report, meta, t_db, t_index, t_alleles, t_point)


def _finish_screen(report, meta, t_db, t_index, t_alleles, t_point):
    """Write the three export files and render the results page.

    Detection errors are caught upstream, but everything AFTER them (the JSON/
    CSV/TXT writers, the prune pass, the HTML renderer) used to run uncaught:
    one failure there escaped run_screen, the Space showed a raw component
    error instead of the error card, and the half-written report files stayed
    on disk as orphans. Failures here now return the error card and delete
    every file this call wrote, so no broken half-report is ever offered as a
    download."""
    stamp = (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S") + "Z"
             + "-" + uuid.uuid4().hex[:6])
    out_paths = []
    wrote = []
    try:
        for suffix, writer in (("json", None), ("csv", _write_csv), ("txt", _write_txt)):
            p = os.path.join(tempfile.gettempdir(),
                             f"pathoshield_report_{stamp}.{suffix}")
            wrote.append(p)      # before the write: a half-written file gets cleaned too
            if suffix == "json":
                # encoding pinned like the CSV/TXT writers: open() without an
                # encoding follows the machine's locale, so on a cp1252 host a
                # non-ASCII contig name (or database string) either mojibake'd
                # the JSON or killed the export with UnicodeEncodeError
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write(json.dumps(_finite_report(report), indent=1, default=str))
            else:
                writer(report, meta, p)
        out_paths = wrote
        _prune_report_files(tempfile.gettempdir(), "pathoshield_report_", keep=30)
        html = render_results(report)
    except Exception as e:
        for p in wrote:
            try:
                os.unlink(p)
            except OSError:
                pass
        brief = re.sub(r"(?<!\w)/(?:[\w.\-]+/)+[\w.\-]+", "<path>",
                       f"{type(e).__name__}: {e}")
        print(f"[PathoShield] report finishing error: {brief}")
        return _error_card(
            "The screen itself finished, but building the report files or the "
            f"results page failed ({brief}). Your sequence was screened fine; "
            "try again, and if it keeps failing please open an issue on the "
            "GitHub repo with the file description.",
            title="The report could not be assembled")
    # flaw 544: a stage timer that is not a finite real number (a None, a
    # string, a collection, nan or inf) contributes nothing to the total
    # instead of a TypeError that would kill the finished screen after the
    # exports already landed; the display still formats honestly
    _timers = [t for t in (t_db, t_index, t_alleles, t_point)
               if isinstance(t, (int, float)) and not isinstance(t, bool)
               and t == t and t != float("inf") and t != float("-inf")]
    total_secs = sum(_timers)
    secs = f"{total_secs:.1f}s" if total_secs < 10 else f"{total_secs:.0f}s"
    return html, out_paths, secs

def _error_card(message, hint=None, title="The sequence could not be screened"):
    """The title varies by failure kind; a database-setup failure must not be
    blamed on the user's sequence."""
    hint = hint or ("Tip: the one-click example buttons below run a full screen with "
                    "no setup, so you can see what a correct run looks like.")
    html = (f'''
    <div class="ps-wrap"><div class="ps-card ps-error" role="alert">
      <div class="ps-err-title">&#9940; {_esc(title)}</div>
      <p>{_esc(message)}</p>
      <p class="ps-note">{_esc(hint)}</p>
    </div></div>''')
    return html, None, ""

# ------------------------------------------------------------------ rendering
CLASS_COLORS = [
    ("beta-lactam", "#f472b6"), ("aminoglycoside", "#a78bfa"), ("quinolone", "#fb923c"),
    ("tetracycline", "#4ade80"), ("sulphonamide", "#facc15"), ("trimethoprim", "#22d3ee"),
    ("macrolide", "#fb7185"), ("colistin", "#f87171"), ("polymyxin", "#f87171"),
    ("glycopeptide", "#818cf8"), ("phenicol", "#38bdf8"), ("fosfomycin", "#2dd4bf"),
    ("rifampicin", "#fda4af"), ("rifamycin", "#fda4af"), ("nitroimidazole", "#fbbf24"),
    ("oxazolidinone", "#93c5fd"), ("fusidic", "#c4b5fd"), ("pseudomonic", "#d9f99d"),
    ("folate", "#d97706"), ("lincosamide", "#f0abfc"), ("streptogramin", "#a3e635"),
    ("pleuromutilin", "#0d9488"), ("steroid", "#c084fc"), ("ionophores", "#60a5fa"),
    ("misc", "#94a3b8"),
]

# The bundled ResFinder table exposes 22 distinct Class values; the palette
# maps every one of them (test_class_colors_cover_bundled_classes pins the
# list). _class_color matches by substring, so "fusidic" and "pseudomonic"
# also cover the DB's longer "fusidicacid"/"pseudomonicacid" spellings and
# "phenicol" covers "amphenicol"; families that share a drug share a color
# (colistin/polymyxin, rifampicin/rifamycin). Anything new falls back to gray.
def _class_color(cls):
    # flaw 515: a non-string class field reads as its text, like every other
    # row field, instead of crashing the row render
    if not isinstance(cls, str):
        cls = str(cls) if cls else ""
    c = cls.lower()
    for key, color in CLASS_COLORS:
        if key in c:
            return color
    return "#94a3b8"

CSS = """
<style>
  .ps-wrap { font-family: 'Segoe UI', system-ui, sans-serif; color: #e6eef7;
             background: #0b1220; border-radius: 14px; padding: 18px 18px 14px 18px; }
  .ps-card { border-radius: 12px; padding: 16px 20px; margin-bottom: 12px;
             border: 1px solid #24344d; background: #101b2d; }
  .ps-verdict-crit { border-color: #b91c1c; background: #2a0d12; }
  .ps-verdict-warn { border-color: #b45309; background: #241705; }
  .ps-verdict-clean { border-color: #15803d; background: #0c2416; }
  .ps-verdict-crit h2, .ps-verdict-warn h2, .ps-verdict-clean h2
    { margin: 0 0 4px 0; font-size: 1.35em; line-height: 1.3; }
  .ps-verdict-crit p, .ps-verdict-warn p, .ps-verdict-clean p
    { margin: 0; font-size: 0.98em; line-height: 1.5; color: #cbd9e8; }
  .ps-pills { display: flex; flex-wrap: wrap; gap: 8px; margin: 12px 0 4px 0; }
  .ps-pill { background: #16233a; border: 1px solid #2c4260; border-radius: 999px;
             padding: 6px 14px; font-size: 0.9em; color: #cfe0f2; }
  .ps-pill b { color: #ffffff; }
  .ps-chip { display: inline-block; border-radius: 999px; padding: 4px 12px; margin: 3px 6px 3px 0;
             font-size: 0.88em; color: #0b1220; font-weight: 600; }
  .ps-h { color: #7dd3fc; margin: 20px 0 6px 0; font-size: 1.12em; }
  .ps-scroll { overflow-x: auto; border: 1px solid #1d2c44; border-radius: 10px; }
  table.ps { width: 100%; min-width: 760px; border-collapse: collapse; font-size: 0.95em; }
  table.ps th { background: #16233a; color: #a9c4de; text-align: left; padding: 9px 12px;
                border-bottom: 2px solid #2c4260; white-space: nowrap; }
  table.ps td { padding: 9px 12px; border-bottom: 1px solid #1a2740; color: #dbe7f3;
                vertical-align: top; }
  table.ps tr:nth-child(even) td { background: #0e1828; }
  .ps-gene { font-weight: 700; color: #ffffff; font-size: 1.02em; }
  .ps-badge { display: inline-block; border-radius: 6px; padding: 2px 8px; font-size: 0.78em;
              font-weight: 700; margin-right: 6px; vertical-align: 1px; }
  .ps-badge-crit { background: #dc2626; color: #fff; }
  .ps-allele { font-family: ui-monospace, monospace; font-size: 0.92em; color: #93c5fd; }
  .ps-loc { font-family: ui-monospace, monospace; font-size: 0.88em; color: #9fb3c8; white-space: nowrap; }
  .ps-bar { background: #1b2a42; border-radius: 6px; height: 14px; width: 130px;
            position: relative; overflow: hidden; }
  .ps-bar span { position: absolute; left: 50%; top: 50%; transform: translate(-50%, -52%);
                 font-size: 0.78em; font-weight: 700; color: #fff; text-shadow: 0 0 3px #000; }
  .ps-bar-fill { height: 100%; border-radius: 6px 0 0 6px; }
  .ps-drug { display: inline-block; background: #182a44; border: 1px solid #27476e;
             color: #bcd7f2; border-radius: 6px; padding: 1px 7px; margin: 1px 3px 1px 0;
             font-size: 0.85em; }
  .ps-note { color: #8fa8c0; font-size: 0.87em; line-height: 1.45; }
  .ps-error { border-color: #b91c1c; background: #2a0d12; }
  .ps-err-title { font-weight: 700; font-size: 1.1em; margin-bottom: 6px; color: #fecaca; }
  details.ps-d { border: 1px solid #1d2c44; border-radius: 10px; margin: 10px 0; }
  details.ps-d summary { cursor: pointer; padding: 10px 14px; color: #7dd3fc; font-weight: 600; }
  details.ps-d > div { padding: 4px 14px 12px 14px; }
  pre.ps-plain { background: #0a1120; border: 1px solid #1d2c44; border-radius: 8px;
                 padding: 12px; color: #cfe0f2; font-size: 0.85em; overflow-x: auto;
                 white-space: pre-wrap; }
  .ps-foot { color: #6f8aa6; font-size: 0.82em; margin-top: 14px; line-height: 1.5; }
  .ps-foot a { color: #7dd3fc; }
  details.ps-d summary:focus-visible { outline: 2px solid #7dd3fc; outline-offset: 2px; }
  @media (max-width: 640px) { .ps-bar { width: 90px; } table.ps { min-width: 680px; } }
</style>"""

def _bar(pct, color):
    """A clamped percentage bar with an accessible label; the number is shown
    inside the fill so the bar stays readable without hover."""
    # a corrupted reference-table value (NaN, or text where a number should
    # be) must not take the results page down or dress itself up as a full
    # bar: float("nan") passes both clamps (nan < 100.0 is False) and used to
    # render as 100.0%, the most confident bar in the report
    # flaw 590-B: a bool where a number should be is not a number (the flaw
    # 564 law, already applied by fmt_loc's own check): float(True) is 1.0,
    # so an identity_pct of True used to render as a confident 1.0% bar
    # instead of reading as no number at all
    if isinstance(pct, bool):
        pct = 0.0
    try:
        pct = float(pct)
    except (TypeError, ValueError, OverflowError):
        pct = 0.0
    if not math.isfinite(pct):            # flaw 636: NaN and inf alike - a
        pct = 0.0                         # number no report can show reads as none
    pct = max(0.0, min(100.0, pct))
    shown = round(pct, 1)
    return (f'<div class="ps-bar" role="img" aria-label="{shown:.1f}% bar">'
            f'<div class="ps-bar-fill" style="width:{shown:.1f}%;'
            f'background:{color}"></div><span>{shown:.1f}%</span></div>')

def _shorten(text, limit=140):
    """One long database note must not flood a table row; the full text stays in
    the JSON/CSV exports and in the title tooltip. flaw 513: a row field that
    is not a string (a consumer-supplied number, bool or container) reads as
    its text, the same rule flaw 510 applied to the report layer; a string that
    is only whitespace collapses to empty."""
    # flaw 710: a bytes field fell through the str gate and read as the repr
    # b'...' in the table cell; bytes carrying text decode as text (the flaw
    # 595 law, the value never the shape), then read like any string.
    if isinstance(text, (bytes, bytearray)):
        text = text.decode("utf-8", "replace")
    if not isinstance(text, str):
        text = str(text) if text else ""
    # flaw 538: a limit that is not a whole number has no sensible length to
    # compare against, so it reads as the default 140, instead of a TypeError
    # on the <=
    if not isinstance(limit, int) or isinstance(limit, bool) or limit < 0:
        limit = 140
    text = text.strip()
    if len(text) <= limit:
        return text
    # the real unicode ellipsis, not the "&hellip;" entity: the only call site
    # escapes this output, and an escaped entity prints as literal "&hellip;"
    cut = max(0, limit - len("\u2026"))
    return text[:cut].rstrip() + "\u2026"

def _drug_chips(phenotype):
    """Phenotype strings are comma-separated drug lists from the database.
    flaw 513: a non-string row field reads as its text, like every other
    field, instead of crashing the row render."""
    if isinstance(phenotype, (list, tuple, dict, set, frozenset)):
        # flaw 576: a LIST phenotype must read as one chip per item, not as
        # its str() text split on commas - str(["a", {"b": 1}]) is
        # "['a', {'b': 1}]", and splitting THAT on "," produced two broken
        # chips ("['a'" and "{'b': 1}]") with the bracket and quote fragments
        # rendered as drug names. _pmid_links applies the same law: it joins
        # list PMIDs with "; " before its own regex. Items read as their text
        # (a falsy item drops out); a non-string non-list value keeps the
        # flaw 513 read of one chip with its text.
        # flaw 590: the 576 law covered only list/tuple, so a multi-item DICT
        # (str() carries commas: "{'Aminoglycosides': 1, 'Astromicin': 2}")
        # and a SET/FROZENSET still rendered the same bracket-fragment chips;
        # the 576 test's dict pin covered only a single-item dict with no
        # comma. Now every collection reads one chip per item (iterating a
        # dict yields its keys, a set its elements).
        # flaw 637: an ITEM that is itself a container is no drug name: str([1, 2])
        # is "[1, 2]" and str({b"a": 1}) is "{'a': 1}", and the comma-splitting below
        # then cut the bracket and quote text into fragments that rendered as visible
        # chip labels ("[1", "2]", "b'a'"), the shape-leak the 576/590 laws closed
        # for the whole cell but left open per item. A nested container and a bool
        # read as no chip at all (the _pmid_links container law; a bool is not a
        # drug name either, the flaw 564 law), a bytes item decodes, and a real
        # string or number keeps the 576/590 text read.
        def _chip_text(x):
            if isinstance(x, str):
                return x
            if isinstance(x, (bytes, bytearray)):
                return x.decode("utf-8", "replace")
            if isinstance(x, bool) or isinstance(x, (list, tuple, dict, set, frozenset)):
                return ""
            return str(x) if x else ""
        phenotype = ", ".join(t for t in (_chip_text(x) for x in phenotype) if t)
    elif not isinstance(phenotype, str):
        phenotype = str(phenotype) if phenotype else ""
    return "".join(f'<span class="ps-drug">{_esc(d.strip())}</span>'
                   for d in phenotype.split(",") if d.strip())

def _pmid_links(pmids, cap=4):
    """PubMed links for a row; cap keeps table rows short, the rest live in the
    exports. Accepts the same shapes the CSV writer accepts."""
    # flaw 538: a cap that is not a whole number keeps no rows short, so it
    # reads as the default 4, instead of a TypeError on the slice or the >
    if not isinstance(cap, int) or isinstance(cap, bool) or cap < 0:
        cap = 4
    if isinstance(pmids, (list, tuple, dict, set, frozenset)):
        # same input shapes the CSV writer accepts; flaw 590 extends the join
        # to dicts/sets/frozensets (a dict yields its keys) so no str() brace
        # text rides into the provenance parse; flaw 596 sorts the unordered
        # ones by text first so a set renders the same on every run, the way
        # the CSV writer now exports it
        if isinstance(pmids, (dict, set, frozenset)):
            pmids = "; ".join(str(x) for x in sorted(pmids, key=str))
        else:
            pmids = "; ".join(str(x) for x in pmids)
    elif not isinstance(pmids, str):          # flaw 513: a non-string row field reads as its text
        pmids = str(pmids) if pmids else ""
    raw = re.findall(r"(?<!\d)\d{6,9}(?!\d)", pmids)   # boundaries: never a fake PMID from a longer digit run
    # shipped tables repeat a PMID inside one cell (the MTB rpoB rows carry
    # "19209951,19209951;24731071", ~100 rows): the links then showed the same
    # paper twice AND the 4-link cap was eaten by repeats, so a genuinely new
    # citation hid behind "+N more" while a duplicate took its slot. Dedupe
    # keeping first-seen order; the exports keep the raw provenance.
    ids = list(dict.fromkeys(raw))
    out = [f'<a href="https://pubmed.ncbi.nlm.nih.gov/{p}/" target="_blank" '
           f'rel="noopener noreferrer">PMID {p}</a>' for p in ids[:cap]]
    if len(ids) > cap:
        out.append(f'<span class="ps-note" title="{_esc(", ".join("PMID " + p for p in ids[cap:]))}">'
                   f'+{len(ids) - cap} more</span>')
    return " &middot; ".join(out)

def _gene_rows(hits, critical_genes):
    """One <tr> per hit: gene (+CRITICAL badge), allele with accession and
    mechanism, identity and coverage bars, class chip, drug chips."""
    # flaw 523: a hits list in a non-list shape reads as no rows (the flaw
    # 512 rule) and a row that is not a dict asserts nothing and is dropped
    # (the flaw 515/516 law), so one odd row cannot crash the report table
    if not isinstance(hits, (list, tuple)):
        hits = []
    hits = [h for h in hits if isinstance(h, dict)]
    # flaw 546: a critical-genes argument that is not a collection reads as
    # no critical genes (the CRITICAL badge then never fires) instead of
    # "argument of type 'float' is not iterable" from the membership test
    if not isinstance(critical_genes, (set, frozenset, list, tuple)):
        critical_genes = set()
    rows = []
    for h in hits:
        crit = _badge_text(h.get("gene", "")) in critical_genes
        badge = '<span class="ps-badge ps-badge-crit">CRITICAL</span>' if crit else ""
        color = _class_color(_badge_text(h.get("drug_class", "")))
        sub_plain = _esc(_badge_text(h.get("accession", "")))
        if h.get("mechanism"):
            sub_plain += (("<br>" if sub_plain else "") + _esc(_badge_text(h.get("mechanism", ""))))
        if h.get("notes"):
            sub_plain += (("<br>" if sub_plain else "") + _esc(_shorten(_badge_text(h.get("notes", "")))))
        rows.append(
            "<tr>"
            f'<td>{badge}<span class="ps-gene">{_esc(_badge_text(h.get("gene", "")))}</span></td>'
            f'<td><span class="ps-allele">{_esc(_badge_text(h.get("allele", "")))}</span>'
            + (f'<br><span class="ps-note">{sub_plain}</span>' if sub_plain else "") + '</td>'
            f'<td>{_bar(h.get("identity_pct", 0), color)}</td>'
            f'<td>{_bar(h.get("coverage_pct", 0), "#34d399")}</td>'
            f'<td><span class="ps-chip" style="background:{color}">{_esc(_badge_text(h.get("drug_class", "")) or "?")}</span></td>'
            f'<td>{_drug_chips(_badge_text(h.get("phenotype", ""))) or "&ndash;"}</td>'
            f'<td>{_pmid_links(h.get("pmids", "")) or "&ndash;"}</td>'
            f'<td><span class="ps-loc">{_esc(fmt_loc(h))}</span></td>'
            "</tr>")
    return rows

def render_results(r):
    # flaw 525: a report in a non-dict shape reads as an empty report and
    # renders the clean banner, never a crash
    if not isinstance(r, dict):
        r = {}
    # flaw 563: a group in a non-list shape (an int, a str whose characters
    # would be iterated) or a row that is not a dict read as no group/row (the
    # flaw 516 law the TXT export already applies), instead of an AttributeError
    # on .get ending the whole results page after the exports landed
    def _html_rows(group):
        return [h for h in (group if isinstance(group, (list, tuple)) else [])
                if isinstance(h, dict)]
    # flaw 612: the point-mutations table reads its numbers as VALUES not
    # shapes, same law as the CSV's _cell_num (flaw 611): a bytes-wrapped
    # number decodes, a container or a None names no number and reads "?",
    # so no repr junk can land in the visible id/cov/loc cells
    def _mut_num(v):
        if v is None:
            return "?"
        # flaw 615: a non-finite float is no number either - '?' like None
        if isinstance(v, float) and not math.isfinite(v):
            return "?"
        if isinstance(v, (bytes, bytearray)):
            v = v.decode("utf-8", "replace")
        if isinstance(v, (list, tuple, dict, set, frozenset)):
            return "?"
        return str(v)
    crit = _html_rows(r.get("critical", []))
    det = _html_rows(r.get("detected", []))
    part = _html_rows(r.get("partial", []))
    low = _html_rows(r.get("low_confidence", []))
    muts = _html_rows(r.get("mutations", []))
    # flaw 584: a truthy point_stats that is not a dict (a string a
    # consumer-supplied report carried, the same shape flaw 547 fixed for
    # the scan field) read as a dict at a dozen sites below and died with
    # "'str' object has no attribute 'get'" at its first stat read, killing
    # the whole results page after the exports had already landed. It reads
    # as no point scan, once, here.
    _pstat = r.get("point_stats", {})
    if not isinstance(_pstat, dict):
        _pstat = {}
    # flaw 589-B: a tables_missing value that is not a list (a truthy int or
    # dict a consumer-supplied report carried) passed the bare truthy `or []`
    # guard at three sites below and crashed the whole results page with
    # "'int' object is not iterable" from sorted(), after the exports had
    # already landed. It is normalized once, here, under the flaw 516 law:
    # a non-list reads as no missing tables and non-string items are dropped.
    _pst_missing = _pstat.get("tables_missing") or []
    _pst_missing = ([_text(t) for t in _pst_missing
                     if isinstance(t, str) and t]
                    if isinstance(_pst_missing, (list, tuple, set)) else [])
    crit_genes = {_badge_text(h.get("gene", "")) for h in crit}
    # a multi-class Class column ("Macrolide, Lincosamide, ...") is several real
    # classes: count the split classes case-insensitively, never the raw string
    n_classes = len({c.lower() for h in det for c in split_drug_classes(h.get("drug_class")) if c})

    # ---- verdict banner
    if crit:
        # a multi-copy gene fires one row per locus, so the raw rows read
        # "blaOXA-48, blaOXA-48" and called one marker "markers": name each
        # MARKER once, sorted, and count the distinct names for the plural
        crit_names = sorted({_badge_text(h.get("display") or h.get("gene", ""))
                             for h in crit if isinstance(h, dict)})
        names = ", ".join(crit_names)
        verdict = (f'<div class="ps-card ps-verdict-crit"><h2>&#9888; Critical resistance marker'
                   f'{"s" if len(crit_names) > 1 else ""} detected</h2>'
                   f'<p><b style="color:#fecaca">{_esc(names)}</b><br>'
                   'Markers of high public-health concern: carbapenemases, colistin (mcr), '
                   'methicillin (mecA/mecC), vancomycin (vanA/B), linezolid (optrA/poxtA/cfr) '
                   'or tigecycline (tet(X4)) resistance. Check the table below for the exact '
                   'allele and evidence.</p></div>')
    elif det:
        verdict = (f'<div class="ps-card ps-verdict-warn"><h2>&#9878; Resistance genes found'
                   f'</h2><p><b style="color:#fde68a">{len(det)} acquired gene{"s" if len(det) > 1 else ""}'
                   f' across {n_classes} drug class{"es" if n_classes != 1 else ""}</b>, but none of '
                   'the critical-priority markers (carbapenemases, mcr, mecA/mecC, vanA/B, '
                   'optrA/poxtA/cfr, tet(X4)). Details below.</p></div>')
    elif muts:
        verdict = (f'<div class="ps-card ps-verdict-warn"><h2>&#9878; Resistance point mutation'
                   f'{"s" if len(muts) > 1 else ""} found</h2>'
                   f'<p><b style="color:#fde68a">{_esc(", ".join(_badge_text(m.get("gene", "?")) + " " + _badge_text(m.get("change", "?")) for m in muts[:4]))}'
                   f'{" and " + str(len(muts) - 4) + " more" if len(muts) > 4 else ""}</b> '
                   'in house genes (no acquired gene reached the threshold). Mutations are '
                   'organism-specific: check the species table used.</p></div>')
    elif part:
        th = r.get("thresholds", {})
        # flaw 586: a thresholds value that is not a dict read through .get()
        # with a bare truthiness guard - the `or {}` only catches None and "",
        # so a string, number or list the JSON layer or a hand-edited file
        # carried crashed the whole page with "'str' object has no attribute
        # 'get'" instead of reading as no thresholds (defaults applied)
        if not isinstance(th, dict):
            th = {}
        verdict = (f'<div class="ps-card ps-verdict-clean"><h2>&#10003; No resistance call</h2>'
                   f'<p>Nothing reached the call threshold (&ge;{100*_num_or(th.get("min_identity"), 0.90):.0f}% identity, '
                   f'&ge;{100*_num_or(th.get("min_coverage"), 0.90):.0f}% coverage), but '
                   f'{len(part)} partial similarit{"ies are" if len(part) > 1 else "y is"} listed below. '
                   'A partial hit often means a relative or homolog, not a resistance gene.</p></div>')
    else:
        th = r.get("thresholds", {})
        # flaw 586: a thresholds value that is not a dict read through .get()
        # with a bare truthiness guard - the `or {}` only catches None and "",
        # so a string, number or list the JSON layer or a hand-edited file
        # carried crashed the whole page with "'str' object has no attribute
        # 'get'" instead of reading as no thresholds (defaults applied)
        if not isinstance(th, dict):
            th = {}
        verdict = ('<div class="ps-card ps-verdict-clean"><h2>&#10003; Clean screen</h2>'
                   f'<p>No resistance allele reached the reporting threshold '
                   f'(&ge;{100*_num_or(th.get("min_identity"), 0.90):.0f}% identity, '
                   f'&ge;{100*_num_or(th.get("min_coverage"), 0.90):.0f}% allele coverage) and no resistance point mutation was read out. '
                   'Point-mutation reading is organism-dependent.</p></div>')

    # ---- stat pills
    # flaw 606: every pill count reads as a number (_mach_count, the flaw 603 law)
    # and every pill name reads as text (_badge_text), never as a shape: a list
    # contigs printed "['5'] contigs", bytes seconds printed "b'1.2's", a None
    # second printed "Nones".
    _tables = r.get("species_tables", [])
    _tables = [_badge_text(t) for t in _tables] if isinstance(_tables, (list, tuple)) else []
    species_str = ", ".join(_tables[:3]) or "none"
    if len(_tables) > 3:
        species_str += f" +{len(r['species_tables']) - 3} more"
    pills = (f'<div class="ps-pills">'
             f'<span class="ps-pill">Genome <b>{_num_or(r.get("genome_bp"), 0):,} bp</b> &middot; '
             f'{_mach_count(r.get("contigs"), 0)} contig{"s" if _mach_count(r.get("contigs"), 0) != 1 else ""}</span>'
             f'<span class="ps-pill">Genes <b>{len(det)}</b></span>'
             f'<span class="ps-pill">Classes <b>{n_classes}</b></span>'
             f'<span class="ps-pill">Point mutations <b>{len(muts)}</b></span>'
             f'<span class="ps-pill">Partial hits <b>{len(part)}</b></span>'
             + (f'<span class="ps-pill">Low-confidence <b>{len(low)}</b></span>' if low else "")
             + f'<span class="ps-pill">Gene scan <b>{_mach_count(r.get("seconds_alleles"), 0)}s</b> + point scan '
             f'<b>{_mach_count(r.get("seconds_point"), 0)}s</b> + db load <b>{_mach_count(r.get("seconds_db"), 0)}s</b>'
             + (f' + index <b>{_mach_count(r.get("seconds_index"), 0)}s</b>' if r.get("seconds_index") is not None else "")
             + (" (cached)" if r.get("db_cached") else "") + '</span>'
             f'<span class="ps-pill" title="N plus other IUPAC ambiguity codes (R, Y, K, M, ...)">Ambiguous bases <b>{_mach_count(r.get("ambiguous_bases_pct"), 0)}%</b></span>'
             f'<span class="ps-pill" title="{_esc(", ".join(_tables))}">Species tables <b>{_esc(species_str)}</b></span>'
             '</div>')

    # ---- plain-language summary
    plain = []
    if det:
        # flaw 547: a non-list by-class summary reads as no rows
        _bc_raw = r.get("by_class", [])
        by_class = [c for c in (_bc_raw if isinstance(_bc_raw, (list, tuple)) else [])
                    if isinstance(c, dict)]
        for c in by_class:
            plain.append(f'- Looks resistant to <b>{_esc(", ".join(_field_names(c.get("drugs", []))) or "(see alleles)")}</b> '
                         f'because of <b>{_esc(", ".join(_field_names(c.get("genes", []))))}</b> '
                         f'({_esc(_badge_text(c.get("drug_class", "")) or "unknown class")}).')
    for m in muts[:6]:
        # flaw 614: the plain-language phenotype reads as a VALUE not a shape
        # (the same law every other page cell follows): a bytes phenotype
        # decodes, a container joins its items, never ['x'] or b'x' in prose
        ph = _badge_text(m.get("phenotype", "")) or "drug"
        plain.append(f'- A point mutation <b>{_esc(_badge_text(m.get("gene", "?")))} {_esc(_badge_text(m.get("change", "")))}</b> is linked to '
                     f'{_esc(ph)} resistance in the literature.')
    if len(muts) > 6:
        plain.append(f'- ...and {len(muts) - 6} more point mutation(s), all listed in the table below.')
    if crit:
        plain.insert(0, f'- <b style="color:#fecaca">Stop and pay attention:</b> {_esc(", ".join(crit_names))} '
                        'means last-resort antibiotics (carbapenems, colistin, vancomycin, '
                        'methicillin, linezolid or tigecycline) may fail against this isolate.')
    if part and not det and not muts:
        # flaw 489: engine interpret() marks critical partial hits with a
        # "(partial)" display name and hoists them into the red banner. The
        # old copy called EVERY partial "usually a harmless relative", so the
        # same page reassured about a locus its own banner called critical.
        _crit_part = sorted({_badge_text(h.get("display") or h.get("gene", ""))
                             for h in part if isinstance(h, dict) and h.get("display")})
        _harm_n = len(part) - len(_crit_part)
        if _crit_part:
            _cn = ", ".join(_crit_part)
            plain.append(f"- {_esc(_cn)} is a partial match to a critical-priority marker, "
                         "not a harmless relative: a truncated copy can still be the real gene "
                         "on a fragmented assembly, and it is listed in red above.")
        if _harm_n == 1:
            plain.append("- One partial look-alike was found. It is usually a harmless relative "
                         "of a resistance gene, and the collapsed table below lists it.")
        elif _harm_n > 1:
            plain.append(f"- {_harm_n} partial look-alikes were found; these are usually harmless relatives "
                         "of resistance genes, but the collapsed table below lists every one.")
    if not plain:
        # flaw 440: "susceptible profile" needs the scan to have actually read
        # the sample. When the point scan could map almost none of the
        # species' wild-type genes on a genome-sized input, the scan cannot
        # support a susceptibility claim, so the verdict must say that instead.
        # Small inputs keep the old wording: for a plasmid-sized sample few
        # core genes are expected to map, and the size is already on the pills.
        _ps = _pstat
        # flaw 546: a stat that is not a number reads as 0 instead of an
        # int() ValueError on a list or dict
        _attempted = _num_or(_ps.get("genes_attempted"), 0)
        _mapped = _num_or(_ps.get("genes_mapped"), 0)
        _bp = _num_or(r.get("genome_bp"), 0)
        # flaw 463: zero mapped genes is a different claim from "few genes
        # expected to map". On a plasmid-sized sample the point scan can
        # legitimately miss the core genes, but when it maps NONE of the
        # species' wild-type genes, "nothing flagged" carries no point-scan
        # evidence at all: the verdict may not call that a susceptible
        # profile, whatever the sample size.
        if _attempted and _mapped == 0:
            plain.append(
                "- Nothing flagged, but the point-mutation scan could not read this sample at all "
                f"(0 of {_attempted} wild-type gene(s) mapped on a {_bp:,} bp genome), so no "
                "point-scan evidence was gathered: this is not evidence of a susceptible profile. "
                "The acquired-gene scan above still ran in full.")
        elif r.get("point_mode") == "skipped":
            # flaw 465: a SKIPPED point scan (an organism choice that matched no
            # table, or a PointFinder archive that would not load) leaves
            # genes_attempted at 0, so the flaw-463 branch cannot fire and the
            # verdict fell through to the plain "susceptible profile" line even
            # though the scan never read anything at all. The skip reason does
            # show in the machinery note, but the headline verdict is what a
            # reader quotes: it must carry the skip, and the reason why.
            _why = (r.get("point_mode_note") or "").strip()
            plain.append(
                "- Nothing flagged by the acquired-gene scan, but the point-mutation scan did NOT "
                "run" + (f" ({_why})" if _why else "") +
                ": no point-mutation evidence was gathered, so this is not evidence of a "
                "susceptible profile.")
        elif _attempted and _bp >= 1_000_000 and _mapped < 0.10 * _attempted:
            plain.append(
                "- Nothing flagged, but this scan read almost none of this sample's genes "
                f"({_mapped} of {_attempted} wild-type gene(s) mapped on a {_bp:,} bp genome), "
                "so this is not evidence of a susceptible profile. Check whether the sample "
                "really belongs to the species tables used: the point-scan stats below say "
                "exactly how many genes were read.")
        elif low:
            # flaw 477: the susceptible-profile line fired whenever detected/
            # partial/critical and point mutations were all empty, even when the
            # report's own low-confidence section listed look-alikes below it -
            # the same self-contradiction flaw 313 fixed for partial-only runs.
            # A low-confidence call is not a resistance call, but "Nothing
            # flagged" overstates a scan that DID see gene-shaped noise.
            if len(low) == 1:
                plain.append("- One low-confidence look-alike was found and is listed below. "
                             "It did not reach the call thresholds, so it is not a resistance call - "
                             "but 'nothing flagged' would overstate this scan.")
            else:
                plain.append(f"- {len(low)} low-confidence look-alikes were found and are listed below. "
                             "None reached the call thresholds, so none is a resistance call - "
                             "but 'nothing flagged' would overstate this scan.")
        else:
            plain.append("- Nothing flagged. This looks like a susceptible profile at the genotype level, "
                         "but only a lab culture test (AST) can confirm that.")
    plain_html = ('<h4 class="ps-h">What this means (plain language)</h4>'
                  '<div class="ps-card"><ul style="margin:0 0 0 18px; padding:0; line-height:1.65">'
                  + "".join(f"<li>{p}</li>" for p in plain) + "</ul></div>")

    # ---- chips (only when genes were found)
    chips = ""
    if det:
        chips = '<span class="ps-note" style="display:block;margin-bottom:2px">Drug classes found:</span>' + "".join(f'<span class="ps-chip" style="background:{_class_color(_badge_text(c.get("drug_class", "")))}">'
                        f'{_esc(_badge_text(c.get("drug_class", "")) or "unknown class")}</span>'
                        for c in (_bc_raw if isinstance(_bc_raw, (list, tuple)) else [])
                        if isinstance(c, dict))

    # ---- detected table
    if det:
        rows = _gene_rows(det, crit_genes)
        det_tbl = ('<div class="ps-scroll"><table class="ps">'
                   '<tr><th scope="col">Gene</th><th scope="col">Allele / accession</th><th scope="col">Identity</th><th scope="col">Coverage</th>'
                   '<th scope="col">Drug class</th><th scope="col">Drugs affected</th><th scope="col">Evidence</th><th scope="col">Location</th></tr>'
                   + "".join(rows) + "</table></div>")
    else:
        det_tbl = '<p class="ps-note">No acquired resistance gene reached the call threshold.</p>'

    # ---- point mutations table
    if muts:
        mrows = []
        for m in muts:
            # flaw 494: the point-mutations table rendered every row with no
            # CRITICAL badge at all, while the red banner above it (flaw 488)
            # names the same carbapenem point mutation as critical: the same
            # self-contradiction shape flaws 313/477/491 fixed on the other
            # tables. The badge uses the engine's own predicate, exactly like
            # the CSV's _crit_flag.
            mbadge = ('<span class="ps-badge ps-badge-crit">CRITICAL</span>'
                      if (is_critical(m.get("gene", ""))
                          or phenotype_names_carbapenem(m.get("phenotype", ""),
                                                        m.get("notes"))) else "")
            mrows.append("<tr>"
                         f'<td>{mbadge}<span class="ps-gene">{_esc(_badge_text(m.get("gene", "?")))}</span>'
                         f'<br><span class="ps-note">{_esc(_badge_text(m.get("species_ref", "")))}'
                         f' &middot; mapped {_esc(_mut_num(m.get("identity_pct")))}% id, '
                         f'{_esc(_mut_num(m.get("coverage_pct")))}% cov</span></td>'
                         f'<td><span class="ps-allele">{_esc(_badge_text(m.get("change", "")))}</span></td>'
                         f'<td><span class="ps-chip" style="background:{_class_color(_badge_text(m.get("drug_class", "")))}">'
                         f'{_esc(_badge_text(m.get("drug_class", "")) or "?")}</span></td>'
                         f'<td>{_esc(_badge_text(m.get("phenotype", ""))) or "&ndash;"}</td>'
                         f'<td>{_pmid_links(m.get("pmids", "")) or "&ndash;"}</td>'
                         f'<td class="ps-note" title="{_esc(_badge_text(m.get("notes", "")))}">'
                         f'{_esc(_shorten(_badge_text(m.get("notes", "")))) or "&ndash;"}</td>'
                         f'<td><span class="ps-loc">{_esc(_badge_text(m.get("contig", "")))}:'
                         f'{_esc(_mut_num(m.get("start")))}-'
                         f'{_esc(_mut_num(m.get("end")))}</span></td></tr>')
        mut_tbl = ('<div class="ps-scroll"><table class="ps">'
                   '<tr><th scope="col">Gene (species table)</th><th scope="col">Mutation</th><th scope="col">Drug class</th>'
                   '<th scope="col">Phenotype</th><th scope="col">Evidence</th><th scope="col">Notes</th>'
                   '<th scope="col">Location</th></tr>' + "".join(mrows) + "</table></div>")
    elif r.get("point_mode") == "skipped" and r.get("point_mode_note"):
        # the scan itself did not run (a broken PointFinder archive, or an
        # organism choice that matched no table): name the real reason. The
        # old fallback said "no PointFinder species table applies to this
        # selection. Choose All species tables", which is false twice when
        # the visitor already chose all species (the dropdown default) and
        # when the database, not the selection, is the problem; the honest
        # cause then only lived in the collapsed machinery note
        mut_tbl = f'<p class="ps-note">{_esc(r.get("point_mode_note", ""))}</p>'
    elif _pstat and (_num_or(_pstat.get("wildtype_genes_loaded"), 0) > 0
                                   or _num_or(r.get("mapped_genes"), 0) > 0
                                   or _pst_missing):
        if (_pst_missing
                and _num_or(_pstat.get("wildtype_genes_loaded"), 0) == 0
                and _num_or(_pstat.get("genes_mapped"), 0) == 0):
            # the scan ran but its species tables are missing from the bundle:
            # lead with that, not with "no species table applies", which the
            # appended missing-tables note below would then contradict
            mut_tbl = ('<p class="ps-note">The point-mutation scan ran, but its species table(s) '
                       'are missing from the bundled PointFinder database (named below), so no '
                       'wild-type gene loaded and no point mutation could be read.</p>')
        elif _num_or(_pstat.get("genes_mapped"), 0) == 0:
            mut_tbl = ('<p class="ps-note">No PointFinder wild-type gene mapped to this genome, '
                       'so no resistance point mutation could be read. If your isolate is not one '
                       'of the bundled PointFinder species, that is expected: the acquired-gene '
                       'scan above still covers it.</p>')
        else:
            _pstats = _pstat
            # flaw 693: the machinery note's two codon counts read through
            # the flaw 603 law (_mach_count), the same law every other
            # count in this note follows: the raw .get() reads rendered a
            # container count as "['12'] codon read(s)", a bytes count as
            # "b'18'" and a bool as "True codon read(s)" - the exact
            # shape leak flaw 603 closed one note over.
            _stops = _mach_count(_pstats.get("codons_read_stop", 0), 0)
            _stops = _stops if _stops != "?" else 0
            mut_tbl = ('<p class="ps-note">No resistance point mutation detected in the mapped '
                       'wild-type genes.'
                       + (f" {_stops} codon read(s) inside a mapped gene hit a premature stop "
                          f"codon (stop = translation ends there), so those gene copies look "
                          f"broken or pseudogenized rather than resistance-conferring."
                          if _stops else "")
                       + (f" {_mach_count(_pstats.get('codons_read_other', 0), 0)} codon read(s) carried a "
                          f"substitution the table does not list as resistance (a real change, "
                          f"just not a known resistance one)."
                          if _pstats.get('codons_read_other') else "") + '</p>')
    else:
        # reached only when a species table was requested but loaded nothing
        # readable (the skipped and missing-table cases have their own cards)
        mut_tbl = ('<p class="ps-note">No readable PointFinder wild-type genes came out of this '
                   'run: either no species table applies to this selection, or the bundled '
                   'tables loaded nothing. The run details below name what was requested and '
                   'loaded.</p>')
    pst_missing = _pst_missing
    if pst_missing:
        mut_tbl += ('<p class="ps-note">Point-mutation tables were missing from the bundled '
                    'database for: <b>' + _esc(", ".join(sorted(pst_missing))) + '</b>. '
                    "That selection's point scan was skipped, so a \"no mutations\" result here "
                    'does NOT cover the species named above; re-check the PointFinder archive '
                    'or run an updated bundle.</p>')

    # ---- collapsible extras
    extras = []
    if part:
        # flaw 491: the partial table always passed an EMPTY critical set, so
        # a critical partial hit (mcr-1 on a fragmented assembly) rendered
        # inside a block titled "Partial hits - NOT resistance calls" with no
        # badge at all, on the same page whose red banner flags the locus.
        # The table rows carry the CRITICAL badge like every other list.
        rows = _gene_rows(part, crit_genes)
        extras.append(
            f'<details class="ps-d"><summary>Partial hits ({len(part)}) - NOT resistance calls</summary><div>'
            '<p class="ps-note">Partial = below the full call threshold: the hit covers '
            f'{PARTIAL_COVERAGE_MIN:.0f}-{PARTIAL_COVERAGE_MAX:.0f}% '
            'of the allele at '
            f'{PARTIAL_ID_FLOOR:.0f}%+ identity (a truncated real gene), or covers '
            f'{PARTIAL_ID_FLOOR:.0f}%+ of the allele at '
            f'{REPORT_ID_FLOOR:.0f}-{PARTIAL_ID_FLOOR:.0f}% identity (a full-length but divergent relative). Reported for '
            'transparency, never called resistance.</p>'
            f'<div class="ps-scroll"><table class="ps">'
            '<tr><th scope="col">Gene</th><th scope="col">Allele</th><th scope="col">Identity</th><th scope="col">Coverage</th>'
            '<th scope="col">Drug class</th><th scope="col">Drugs affected</th><th scope="col">Evidence</th><th scope="col">Location</th></tr>'
            + "".join(rows) + "</table></div></div></details>")
    if low:
        lrows = []
        for h in low:
            lrows.append("<tr>"
                         f'<td><span class="ps-gene">{_esc(_badge_text(h.get("gene", "")))}</span></td>'
                         f'<td><span class="ps-allele">{_esc(_badge_text(h.get("allele", "")))}</span></td>'
                         f'<td>{_bar(h.get("identity_pct", 0), "#64748b")}</td>'
                         f'<td>{_bar(h.get("coverage_pct", 0), "#64748b")}</td>'
                         f'<td><span class="ps-loc">{_esc(fmt_loc(h))}</span></td>'
                         "</tr>")
        extras.append(
            f'<details class="ps-d"><summary>Low-confidence seed clusters ({len(low)})</summary><div>'
            '<p class="ps-note">K-mer seeds found a lookalike region but alignment did not support '
            'even a partial call. Shown only so nothing is hidden.</p>'
            f'<div class="ps-scroll"><table class="ps">'
            '<tr><th scope="col">Gene</th><th scope="col">Allele</th><th scope="col">Identity</th><th scope="col">Coverage</th>'
            '<th scope="col">Location</th></tr>'
            + "".join(lrows) + "</table></div></div></details>")
    # flaw 547: a truthy scan block that is not a dict reads as no scan in
    # the machinery note too, not just the index-mismatch note
    _scan_raw = r.get("scan", {})
    scan = _scan_raw if isinstance(_scan_raw, dict) else {}
    machinery = (f"Seeded {_mach_count(scan.get('families_with_seeds', '?'), '?')} of {_mach_count(scan.get('families_total', '?'), '?')} "
                 f"gene families; aligned {_mach_count(scan.get('alignments_done', '?'), '?')} allele-vs-region pairs "
                 f"(each scored forward and reverse, {_mach_count(scan.get('alignments_run', '?'), '?')} alignments total) "
                 f"from {_mach_count(scan.get('alleles_shortlisted', '?'), '?')} shortlisted alleles; "
                 f"{_mach_count(scan.get('regions_skipped_too_large', 0), 0)} region(s) skipped for size, "
                 f"{_mach_count(scan.get('regions_below_identity', 0), 0)} region(s) with no alignment above the reporting floor; "
                 f"{_mach_count(scan.get('clusters_skipped', 0), 0)} seed cluster(s) skipped "
                 f"({_mach_count(scan.get('clusters_skipped_too_few_seeds', 0), 0)} too few seeds, "
                 f"{_mach_count(scan.get('clusters_skipped_too_wide', 0), 0)} too wide); "
                 f"{_mach_count(scan.get('loci_deduped', 0), 0)} duplicate locus call(s) merged "
                 f"(multi-copy genes report their best locus)"
                 + (f"; {_mach_count(scan.get('families_alleles_capped', 0), 0)} gene family allele list(s) "
                    "capped at the 60-allele shortlist cap"
                    if scan.get("families_alleles_capped") else "")
                 + (f"; {_mach_count(_pstat.get('mutation_calls_fired', 0), 0)} point-mutation call(s) across copies"
                    f" merged into {_mach_count(_pstat.get('mutation_calls_distinct', 0), 0)} unique (gene, change) row(s)"
                    if _mach_count(_pstat.get("mutation_calls_fired", 0), 0)
                       > _mach_count(_pstat.get("mutation_calls_distinct", 0), 0)
                    else "")
                 + (f"; {_mach_count(scan.get('wide_clusters_split', 0), 0)} wide cluster(s) split into per-copy clusters"
                    if scan.get("wide_clusters_split") else "")
                 + (f"; {_mach_count(scan.get('tandem_arrays_accepted', 0), 0)} amplified copy array(s) walked copy by copy"
                    if scan.get("tandem_arrays_accepted") else "")
                 + (f"; copy reading stopped at the per-cluster cap for {_mach_count(scan.get('copies_capped', 0), 0)} cluster(s)"
                    if scan.get("copies_capped") else "")
                 + (f"; {_mach_count(scan.get('required_gene_missing_skipped', 0), 0)} conditional gene call(s) dropped "
                    "(their phenotype row requires a companion gene that did not fire)"
                    if scan.get("required_gene_missing_skipped") else "")
                 # flaw 498: the machinery note never mentioned the spaced-seed
                 # rescue pass at all, so a report could neither show that
                 # families were rescued (their exact seeds alone never reach
                 # the trigger) nor warn that on a genome past the rescue
                 # budget the pass was skipped entirely and divergent alleles
                 # below the exact-seed trigger were not rescued
                 + (f"; {_mach_count(scan.get('families_rescued', 0), 0)} gene family(ies) needed the "
                    "spaced-seed rescue pass (their exact seeds alone never reach the trigger)"
                    if scan.get("families_rescued") else "")
                 + ("; genome is past the rescue budget, so the spaced-seed rescue pass "
                    "was SKIPPED and divergent alleles whose exact seeds never reach the "
                    "trigger were not rescued"
                    if scan.get("masked_rescue_skipped_genome") else "") + "; "
                 + f"{_mach_count(scan.get('seeds_looked_up', 0), 0)} k-mer seed lookups."
                 + (f" {_mach_count(r.get('contigs_too_short_to_index', 0), 0)} input contig(s) too short to index."
                    if r.get("contigs_too_short_to_index") else "")
                 + (f" {_mach_count(r.get('db_alleles_skipped', 0), 0)} database entries skipped (short, N-heavy or duplicate)."
                    if r.get("db_alleles_skipped") else "")
                 + (f" {_mach_count(r.get('db_pheno_gaps', 0), 0)} allele(s) with no phenotype-table match, "
                    f"{_mach_count(r.get('db_pheno_blank_keys', 0), 0)} blank-key and {_mach_count(r.get('db_pheno_dup_keys', 0), 0)} "
                    "duplicate phenotype row(s)."
                    if (r.get("db_pheno_gaps") or r.get("db_pheno_blank_keys")
                        or r.get("db_pheno_dup_keys")) else "")
                 + (f" Note: the index counted {_num_or(indexed, 0):,} bp but the input "
                    f"carries {_num_or(r.get('genome_bp'), 0):,} bp."
                    # r['scan'] and r['genome_bp'] direct indexing crashed the
                    # whole render when a hand-built report lacked either key
                    # flaw 547: a truthy scan that is not a dict reads as
                    # no scan instead of "X object has no attribute 'get'"
                    if (indexed := (r.get("scan") if isinstance(r.get("scan"), dict) else {}).get("genome_bp_indexed"))
                    not in (None, r.get("genome_bp"))
                    else ""))
    pst = _pstat
    if pst:
        _gd2 = pst.get('genes_distinct', pst.get('genes_mapped', 0))
        # copies are not genes: say both numbers when they differ
        _ps_head = (f" Point scan: {_mach_count(pst.get('genes_mapped', 0), 0)} wild-type gene(s) mapped,"
                    if _gd2 == pst.get('genes_mapped', 0) else
                    f" Point scan: {_mach_count(pst.get('genes_mapped', 0), 0)} mapped copies across {_gd2} wild-type gene(s),")
        _ps_extra = (f" {_mach_count(pst.get('wide_clusters_split', 0), 0)} wide cluster(s) split into per-copy clusters,"
                     if pst.get("wide_clusters_split") else "")
        _ps_extra += (f" {_mach_count(pst.get('tandem_arrays_accepted', 0), 0)} amplified copy array(s) walked copy by copy,"
                      if pst.get("tandem_arrays_accepted") else "")
        _ps_extra += (f" copy reading stopped at the per-cluster cap for {_mach_count(pst.get('copies_capped', 0), 0)} cluster(s),"
                      if pst.get("copies_capped") else "")
        machinery += (_ps_head +
                      f" {_mach_count(pst.get('mutation_rows_skipped', 0), 0)} non-codon table row(s) skipped,"
                      f" {_mach_count(pst.get('weak_clusters_skipped', 0), 0)} weak cluster(s) skipped,"
                      f" {_mach_count(pst.get('span_skipped_too_large', 0), 0)} cluster(s) dropped as too wide,"
                      f" {_mach_count(pst.get('genes_below_seed_floor', 0), 0)} gene(s) too few seed hits,"
                      f" {_mach_count(pst.get('genes_no_mapping', 0), 0)} gene(s) below the mapping threshold,"
                      f" {_mach_count(pst.get('mutation_rows_without_wt', 0), 0)} mutation row(s) with no wild-type gene,"
                      f" {_mach_count(pst.get('genes_no_kmers', 0), 0)} gene(s) too short for a seed,"
                      f" {_mach_count(pst.get('genes_no_codon_rows', 0), 0)} gene(s) with no codon rows,"
                      f" {_mach_count(pst.get('point_alignments_failed', 0), 0)} failed alignment(s),"
                      f" {_mach_count(pst.get('required_companion_missing_skipped', 0), 0)} conditional resistance claim(s) dropped"
                      " (their required companion mutation was absent)." + _ps_extra
                      + (f" {_mach_count(pst.get('codons_read_wildtype', 0), 0)} codon read(s) matched the wild-type codon,"
                         f" {_mach_count(pst.get('codons_outside_alignment', 0), 0)} outside the alignment,"
                         f" {_mach_count(pst.get('codons_with_ambiguity', 0), 0)} ambiguous,"
                         f" {_mach_count(pst.get('codons_untranslatable', 0), 0)} untranslatable; "
                         f"{_mach_count(pst.get('codons_read_stop', 0), 0)} codon read(s) hit a premature stop codon, "
                         f"{_mach_count(pst.get('codons_read_other', 0), 0)} read(s) carried another amino-acid substitution the table does not list as resistance,"
                         f" {_mach_count(pst.get('codons_deleted_fired', 0), 0)} in-frame codon deletion(s) fired their table's del row,"
                         f" {_mach_count(pst.get('codons_deleted_no_row', 0), 0)} deleted codon(s) had no matching del row,"
                         f" {_mach_count(pst.get('codons_ins_fired', 0), 0)} protein insertion row(s) fired;"
                         f" {_mach_count(pst.get('genes_attempted', 0), 0)} wild-type gene(s) attempted."
                         if (pst.get('codons_read_wildtype') or pst.get('codons_outside_alignment')
                             or pst.get('codons_with_ambiguity') or pst.get('codons_untranslatable')
                             or pst.get('codons_read_stop') or pst.get('codons_read_other')
                             or pst.get('codons_deleted_fired') or pst.get('codons_deleted_no_row')
                             or pst.get('codons_ins_fired')) else "")
                      + (f" {_mach_count(pst.get('nucs_read_wildtype', 0), 0)} NUC resistance position(s) read the wild-type base,"
                         f" {_mach_count(pst.get('nucs_outside_alignment', 0), 0)} outside the alignment,"
                         f" {_mach_count(pst.get('nucs_with_ambiguity', 0), 0)} ambiguous,"
                         f" {_mach_count(pst.get('nucs_read_other', 0), 0)} carried a base change the table does not list as resistance,"
                         f" {_mach_count(pst.get('nucs_del_fired', 0), 0)} NUC deletion row(s) fired,"
                         f" {_mach_count(pst.get('nucs_ins_fired', 0), 0)} NUC insertion row(s) fired."
                         if (pst.get('nucs_read_wildtype') or pst.get('nucs_outside_alignment')
                             or pst.get('nucs_with_ambiguity') or pst.get('nucs_read_other')
                             or pst.get('nucs_del_fired') or pst.get('nucs_ins_fired')) else "")
                      + (f" {_mach_count(pst.get('nucs_ref_mismatch_rows', 0), 0)} shipped table row(s) name a reference base"
                         f" their own wild-type file does not hold"
                         + (f" ({_esc('; '.join(pst.get('nucs_ref_mismatch_detail', []) or []))})"
                            if pst.get('nucs_ref_mismatch_detail') else "")
                         + "; a sample matching the wild-type allele there reads as wild-type."
                         if pst.get('nucs_ref_mismatch_rows') else "")
                      + (f" {_mach_count(pst.get('aa_ref_mismatch_rows', 0), 0)} shipped table row(s) name a reference amino acid"
                         f" their own wild-type codon does not translate to"
                         + (f" ({_esc('; '.join(pst.get('aa_ref_mismatch_detail', []) or []))})"
                            if pst.get('aa_ref_mismatch_detail') else "")
                         + "; a sample matching the wild-type codon there reads as wild-type."
                         if pst.get('aa_ref_mismatch_rows') else "")
                      + (f" {_mach_count(pst.get('codon_out_of_range_rows', 0), 0)} shipped table row(s) name a position"
                         f" their wild-type record cannot read"
                         + (f" ({_esc('; '.join(pst.get('codon_out_of_range_detail', []) or []))})"
                            if pst.get('codon_out_of_range_detail') else "")
                         + "; those row(s) never fire and never verify."
                         if pst.get('codon_out_of_range_rows') else "")
                      + (f" {_mach_count(pst.get('pf_multi_record_genes', 0), 0)} wild-type gene file(s) carried multiple"
                         f" records (the first was used)." if pst.get('pf_multi_record_genes') else ""))
    if r.get("point_mode_note"):
        machinery += f" Note: {r['point_mode_note']}."
    extras.append(
        '<details class="ps-d"><summary>How this result was computed</summary><div>'
        f'<p class="ps-note">{_esc(machinery)}</p>'
        f'<p class="ps-note">Thresholds: detected &ge;{MIN_IDENTITY * 100:.0f}% identity AND '
        f'&ge;{MIN_COVERAGE * 100:.0f}% allele coverage; '
        f'partial = {PARTIAL_COVERAGE * 100:.0f}-{MIN_COVERAGE * 100:.0f}% allele coverage at '
        f'{MIN_IDENTITY * 100:.0f}%+ identity, or {MIN_COVERAGE * 100:.0f}%+ coverage at '
        f'{REPORT_ID_FLOOR:.0f}-{MIN_IDENTITY * 100:.0f}% identity; references '
        + _esc(r.get("references", "")) + '.<br>'
        'Databases: ' + _esc(r.get("db_line", "")) + '<br>Citations: ' + _esc(r.get("citations", "")) + '</p>'
        '</div></details>')

    # ---- plain-text summary block (copyable)
    txt_lines = ["PathoShield AMR screening summary",
                 f"Genes detected: {len(det)}; point mutations: {len(muts)}; "
                 f"partial: {len(part)}; low-confidence: {len(low)}"]
    # flaw 547: a non-list by-class summary reads as no rows here too
    _bc2 = r.get("by_class", [])
    for c in (_bc2 if isinstance(_bc2, (list, tuple)) else []):
        if isinstance(c, dict):
            txt_lines.append("  %s: %s" % (_badge_text(c.get("drug_class", "")),
                                            ", ".join(_field_names(c.get("genes", [])))))
    if muts:
        txt_lines.append("  Point mutations: "
                         + "; ".join(f'{_badge_text(m.get("gene", ""))} {_badge_text(m.get("change", ""))}' for m in muts))
    if crit:
        # flaw 490: the copy-paste summary used the bare gene name, so a
        # critical PARTIAL hit read "CRITICAL: mcr-1" in copied text while
        # the red banner and the TXT export both say "mcr-1 (partial)" -
        # the qualifier that tells the reader it is a truncated copy, not a
        # whole-gene call, was silently dropped on copy
        txt_lines.insert(2, "CRITICAL: "
                      + ", ".join(sorted({_badge_text(h.get("display") or h.get("gene", ""))
                        for h in crit if isinstance(h, dict)})))
    txt_lines.append("Generated by %s on %s" % (r.get("tool", "PathoShield"),
                                                r.get("generated_human", r.get("generated", ""))))
    extras.append('<details class="ps-d"><summary>Copy-paste text summary</summary><div>'
                  '<pre class="ps-plain">' + _esc("\n".join(txt_lines)) + "</pre></div></details>")

    _cl_note = _cleanup_note(r.get("sequence_cleanup"))
    _cl_html = f'<p class="ps-note">{_esc(_cl_note)}</p>' if _cl_note else ""
    generated_human = r.get("generated_human") or r.get("generated") or "an unknown timestamp"
    foot = (f'<p class="ps-foot">&#9432; Research-use in silico screen. Not a clinical diagnostic; '
            f'confirm every call with phenotypic AST. Report generated {_esc(generated_human)} '
            f'from &ldquo;{_esc(r.get("source") or "pasted sequence")}&rdquo;.<br>{_cite_html(CGE_CITE)}<br>'
            'Reference data: <a href="https://cge.food.dtu.dk/services/ResFinder/" target="_blank" rel="noopener noreferrer">CGE ResFinder</a> '
            '&middot; <a href="https://cge.food.dtu.dk/services/PointFinder/" target="_blank" rel="noopener noreferrer">CGE PointFinder</a><br>'
            'Open source: <a href="https://github.com/khetkumar52-crypto/pathoshield-amr" target="_blank" rel="noopener noreferrer">'
            'github.com/khetkumar52-crypto/pathoshield-amr</a></p>')

    return (CSS + f'<div class="ps-wrap">{verdict}{pills}{chips and "<div>" + chips + "</div>"}'
            f'{plain_html}<h4 class="ps-h">Acquired resistance genes ({len(det)})</h4>{det_tbl}'
            f'<h4 class="ps-h">Resistance point mutations ({len(muts)})</h4>{mut_tbl}'
            + "".join(extras) + _cl_html + foot + "</div>")

# ------------------------------------------------------------------ UI

EXAMPLES = {
    "pmcr1": {
        "file": "assets/demo_pmcr1.fasta",
        "label": "pmcr1 IncX4 - mcr-1 colistin plasmid (33 kb)",
        "species": "escherichia_coli",
        "expected": "mcr-1",
    },
    "pEK499": {
        "file": "examples/pEK499_esbl.fasta",
        "label": "pEK499 - E. coli ST131 ESBL plasmid (118 kb)",
        "species": "escherichia_coli",
        "expected": "blaCTX-M-15, blaTEM, blaOXA-1, aac(6')-Ib-cr, aadA5, dfrA, mph(A), catB3, sul1, tet(A)",
    },
    "pNDM-JN02": {
        "file": "examples/pNDM-JN02_ndm1.fasta",
        "label": "pNDM-JN02 - NDM-1 carbapenemase plasmid (41 kb)",
        "species": "escherichia_coli",
        "expected": "blaNDM + aminoglycoside phosphotransferase (aph)",
    },
    "pOXA-48": {
        "file": "examples/pOXA48_oxa48.fasta",
        "label": "pOXA-48 - carbapenemase plasmid (64 kb)",
        "species": "klebsiella",
        "expected": "blaOXA-48",
    },
    "SCCmec": {
        "file": "examples/SCCmec_T2_mecA.fasta",
        "label": "SCCmec T2 - MRSA mecA element (35 kb)",
        "species": "staphylococcus_aureus",
        "expected": "mecA, aadD (= ant(4')-Ia), bleO",
    },
    "pVANA": {
        "file": "examples/pVANA_vanA.fasta",
        "label": "pACA-S-CCP522.4 - vanA plasmid (62 kb)",
        "species": "enterococcus_faecium",
        "expected": "vanA-type operon (VanHAX) + erm(B)",
    },
    "k12": {
        "file": "examples/k12_control.fasta",
        "label": "E. coli K-12 control - expect NO resistance genes (60 kb)",
        "species": "escherichia_coli",
        "expected": "no acquired resistance genes",
    },
    "clinical": {
        "file": "examples/tv1575ecl_genome.fasta",
        "label": "Full clinical isolate - E. hormaechei TV1575ECL (5.2 Mb)",
        "species": "escherichia_coli",
        "expected": "18 resistance-gene families incl. blaCTX-M-15 (takes about 1 min)",
        # PointFinder ships no E. hormaechei table; E. coli is the closest
        # bundled species and the example's species choice is deliberate
        "species_note": "point-mutation table: closest bundled species (E. coli)",
    },
}

def _upload_name(f):
    """Display name for an upload's source line, tolerant of the payload shapes
    the upload callbacks receive: a plain temp path (UI), a FileData dict
    {"path": ...} (what gradio 4+ returns over the API), or an object with a
    .name. Calling os.path.basename directly on a dict payload crashed the
    handler with a raw TypeError even though read_upload had accepted the file.
    A dict payload that carries orig_name reports THAT (the user's real file
    name); falling back to the temp path put "tmpabc123.fasta" in the report's
    provenance line instead of the name the user actually knows. Returns ""
    when no usable name exists."""
    if isinstance(f, dict):
        orig = f.get("orig_name")
        if isinstance(orig, str) and orig.strip():
            return os.path.basename(orig)
        name = f.get("path")
        if isinstance(name, str):
            return os.path.basename(name)
        return ""
    if isinstance(f, (str, os.PathLike)):
        name = f
    else:
        name = getattr(f, "name", None)
        if not isinstance(name, str):
            return ""
    return os.path.basename(name)


def _ignored_upload_note(name):
    """flaw 487: visible note shown when the Run button screened the paste box
    while an uploaded file was still attached. Nothing else on the page says
    the file was skipped, so the note says it out loud and gives the one-click
    way back (clear the paste, press Run). The file name is escaped."""
    return ('<div class="ps-wrap"><div class="ps-card ps-error" role="status">'
            '<div class="ps-err-title">&#9888;&#xFE0F; This run screened your pasted '
            'FASTA, not the attached file</div>'
            f'<p>An uploaded file ({_esc(name)}) was still attached, but this run '
            'screened the text in the paste box. Clear the paste box and press '
            'Run to screen the file.</p></div></div>')


def _screen_source(f, fasta_text, species):
    """Source precedence shared by the Run button (and available to any caller
    that has both an upload handle and paste text). Extracted from run_either
    so tests can reach it.

    A non-empty paste box is the user's newest visible input: it wins over a
    still-attached upload, and the report carries a visible note naming the
    file that was skipped (flaw 487 - the old order screened the stale file
    silently, so a user who pasted new input and pressed Run got the previous
    file's report). An empty paste box screens the upload: the flaw 162 case,
    where uploading a file and pressing Run had screened the empty paste box
    instead. The upload event already screens the file on arrival, so a
    re-screen after a species change still happens through an empty paste
    box."""
    # flaw 537: a paste box value that is not a string is not paste text; it
    # falls through to the empty-box path (the upload, or the honest
    # no-sequence card), instead of an AttributeError on .strip
    if isinstance(fasta_text, str) and fasta_text.strip():
        html, paths, secs = run_screen(fasta_text, species)
        if f is not None:
            html = _ignored_upload_note(_upload_name(f)) + html
        return html, paths, secs
    if f is not None:
        text, err = read_upload(f)
        if err:
            return _error_card(err)
        return run_screen(text, species, source_name=_upload_name(f))
    return run_screen(fasta_text, species)


def run_example(key):
    """One click = load the bundled example AND run the screen immediately.
    Also returns the example's species so the dropdown shows the same choice
    the run used: it used to stay on whatever the visitor had picked, so a
    second Run press re-screened the loaded demo under a different species
    than the result on screen."""
    # flaw 540: an example key that is unknown or not a string loads no
    # example; it comes back as the honest error card (with an empty text box
    # and no files), instead of a KeyError on 2.5 or a TypeError on an
    # unhashable value
    meta = EXAMPLES.get(key) if isinstance(key, str) else None
    if meta is None:
        html, paths, secs = _error_card(
            "No bundled example carries that name. Pick one of the example buttons.")
        return "", "", html, paths, secs
    if not os.path.exists(meta["file"]):
        html, paths, secs = _error_card(
            f'The bundled example file {meta["file"]} is missing from the Space.')
        return "", meta["species"], html, paths, secs
    with open(meta["file"], encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    html, paths, secs = run_screen(text, meta["species"], source_name=meta["label"])
    return text, meta["species"], html, paths, secs

THEME = gr.themes.Soft(primary_hue="teal", neutral_hue="slate")
Downloads = gr.Files if hasattr(gr, "Files") else gr.File

# gradio 6 moved theme from the Blocks constructor to launch(); the constructor
# form still works there but prints a deprecation warning on every boot. Build
# the argument lists per major version so 4, 5 and 6 all get the theme warning-free.
def _gradio_major(version):
    """Read a gradio __version__ as its first number run, or 0 when none.
    flaw 716: the read used to be int(version.split(".")[0]), which raises at
    MODULE IMPORT on every version string that does not begin with a digit
    ("unknown", "beta", "v6.1") and AttributeError when the build reports its
    version as anything but a string (a tuple) - either way the whole Space
    fails to boot before anything loads, on a host whose gradio build simply
    reports its version in a shape we did not expect. The theme decision
    (major < 6 vs >= 6) is cosmetic; no boot should die for it. A version
    that is not a string, or that carries no digit at all, reads as 0 (the
    oldest major, the constructor-theme branch every gradio still accepts)."""
    if not isinstance(version, str):
        return 0
    m = re.search(r"\d+", version)
    return int(m.group(0)) if m else 0


_GRADIO_MAJOR = _gradio_major(getattr(gr, "__version__", "0"))
_blocks_kwargs = {"title": f"PathoShield {PATHOSHIELD_VERSION}"}
if _GRADIO_MAJOR < 6:
    _blocks_kwargs["theme"] = THEME
with gr.Blocks(**_blocks_kwargs) as demo:
    gr.Markdown(
        "# &#128737;\uFE0F PathoShield " + PATHOSHIELD_VERSION + "\n"
        "**Antimicrobial resistance screening from raw genome sequence.** "
        "Upload a bacterial genome or plasmid in FASTA format and get acquired resistance genes "
        "(CGE ResFinder alleles), resistance point mutations (CGE PointFinder) and a drug-class "
        "summary - computed locally, no data leaves the Space. "
        "[Source, tests and the audit ledgers on GitHub]"
        "(https://github.com/khetkumar52-crypto/pathoshield-amr).\n\n"
        "&#9432; *Research-use screening tool. Not a clinical diagnostic. Phenotype notes are "
        "inferences from genotype, not susceptibility results.*")
    with gr.Row():
        with gr.Column(scale=3):
            file_in = gr.File(label="Genome FASTA (.fasta, .fna, .fsa, .gz)",
                              file_types=[".fasta", ".fna", ".fsa", ".fa", ".txt", ".gz"])
            text_in = gr.Textbox(label="... or paste FASTA", lines=4,
                                 placeholder="Paste FASTA here, one or more records:\n"
                                             ">contig_1\nATGG...\n"
                                             "(plain DNA letters; FASTQ files get a clear error)")
            species_in = gr.Dropdown(
                [("All species tables (slower but species-safe)", "")] +
                [(SPECIES_LABELS[s], s) for s in PF_SPECIES],
                label="Organism (for the point-mutation scan)",
                value="",
                info="Pick the isolate's species to scan just its point-mutation table (faster "
                     "and more specific). 'All' scans every supported table: it can be several "
                     "times slower, but it is the safe choice when the species is uncertain.")
            with gr.Row():
                btn = gr.Button("Run AMR screen", variant="primary", scale=2)
        with gr.Column(scale=1):
            gr.Markdown(
                "**How it works**\n\n"
                "1. **K-mer seeding** - every reference allele's 15-mers are looked up in a "
                "canonicalized index of your contigs.\n"
                "2. **Alignment** - seed clusters are confirmed by Smith-Waterman alignment "
                "(&ge;90% identity, &ge;90% allele coverage to call).\n"
                "3. **Point mutations** - wild-type genes are mapped and annotated resistance "
                "codons are read out (gyrA 83, parC 80, rpoB 526, ...).\n\n"
                "References: CGE **ResFinder** + **PointFinder** databases (phenotypes with "
                "PMIDs). Everything runs in this Space - no upload of your sequence anywhere.\n\n"
                "**Exports:** every run gives a JSON (machine), CSV (spreadsheet) and TXT "
                "(plain summary) download.")
    out_html = gr.HTML()
    with gr.Row():
        timer = gr.Textbox(label="Runtime", interactive=False, scale=1)
        downloads = Downloads(label="Download report (JSON + CSV + summary TXT)", interactive=False)
    outputs = [out_html, downloads, timer]
    # flaw 487: the precedence lives in the module-level _screen_source, so
    # tests can reach it; see there for the paste-over-upload order
    btn.click(_screen_source, inputs=[file_in, text_in, species_in], outputs=outputs)
    try:
        demo.queue(max_size=QUEUE_MAX)
    except Exception as qe:
        print(f"[PathoShield] queue setup skipped ({qe}); concurrent runs unmanaged")
    # file upload feeds the same text pipeline
    def use_file(f, species):
        # the upload event only fires with a file attached; the None guard stays
        # defensive in case a gradio version widens the callback contract
        if f is None:
            return _error_card(
                "No file was uploaded. Choose a FASTA file (.fasta, .fna, .fsa, .gz) first.")
        text, err = read_upload(f)
        if err:
            return _error_card(err)      # same full error card as the paste path
        return run_screen(text, species, source_name=_upload_name(f))
    file_in.upload(use_file, inputs=[file_in, species_in], outputs=outputs)
    gr.Markdown("### \u26a1 One-click examples: one click loads AND runs, no account needed")
    # flaw 473: an example's species_note was defined but read by no code at
    # all. The clinical example screens a 5.2 Mb E. hormaechei genome with the
    # E. coli PointFinder table (the closest bundled species, chosen on
    # purpose), and the disclosure of that mismatch never reached the reader:
    # the dropdown shows the species but never why, and a "no point mutations"
    # verdict on an organism with no matching table reads as evidence when it
    # is only the wrong species table. The note now rides the example's own
    # "what each example should show" line, where the choice is explained
    # BEFORE anyone runs it.
    expected_md = "\n".join(
        "- **%s** \u2014 expected: %s%s" % (m["label"], m["expected"],
                                        (" (%s)" % m["species_note"]) if m.get("species_note") else "")
        for m in EXAMPLES.values())
    gr.Markdown("What each example should show:\n" + expected_md)
    example_keys = list(EXAMPLES.keys())
    for row_start in range(0, len(example_keys), 3):
        with gr.Row():
            for key in example_keys[row_start:row_start + 3]:
                b = gr.Button(EXAMPLES[key]["label"], variant="secondary", scale=1)
                # species_in is in the outputs: the demo's species choice is
                # deliberate (see species_note), so the dropdown must show it
                b.click(functools.partial(run_example, key), inputs=None,
                        outputs=[text_in, species_in] + outputs)

if __name__ == "__main__":
    _launch_kwargs = {"server_name": "0.0.0.0", "server_port": 7860, "ssr_mode": False}
    if _GRADIO_MAJOR >= 6:
        _launch_kwargs["theme"] = THEME
    try:
        demo.launch(**_launch_kwargs)
    except TypeError:
        # older gradio without one of the newer kwargs (e.g. ssr_mode)
        _launch_kwargs.pop("ssr_mode", None)
        _launch_kwargs.pop("theme", None)
        demo.launch(**_launch_kwargs)
