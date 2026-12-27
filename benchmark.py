#!/usr/bin/env python3
"""PathoShield benchmark: engine vs documented AMR gene content of public NCBI records."""
import json, os, sys, time
from datetime import datetime, timezone
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathoshield_engine import (ReferenceDB, GenomeIndex, read_fasta, detect_alleles,
                                detect_point_mutations, dedupe_mutations, interpret,
                                PATHOSHIELD_VERSION)

TRUTH = {
    "pNDM-JN02_ndm1":  {"label": "pNDM-JN02 (KM210088)", "species": "escherichia_coli",
                        "genes": ["blaNDM-1", "aph(3')-VI"],
                        "note": "Acinetobacter plasmid, blaNDM-1 + aminoglycoside phosphotransferase"},
    "pEK499_esbl":     {"label": "pEK499 (NC_013122)", "species": "escherichia_coli",
                        "genes": ["blaCTX-M", "blaTEM", "blaOXA", "aac(6')-Ib", "aadA", "sul", "tet",
                                  "catB3", "dfrA", "mph(A)"],
                        "note": "E. coli ST131 ESBL plasmid"},
    "pOXA48_oxa48":    {"label": "pOXA-48 (NZ_CP124814)", "species": "klebsiella",
                        "genes": ["blaOXA-48"], "note": "Citrobacter freundii plasmid"},
    "SCCmec_T2_mecA":  {"label": "SCCmec T2 (LC946664)", "species": "staphylococcus_aureus",
                        "genes": ["mecA", "ant(4')-Ia", "bleO"], "note": "S. aureus SCCmec element"},
    "pVANA_vanA":      {"label": "pACA-S-CCP522.4 (NZ_CP200476)", "species": "enterococcus_faecium",
                        "genes": ["vanA", "erm(B)"], "note": "E. faecium vanA plasmid"},
    "k12_control":     {"label": "E. coli K-12 segment (NC_000913.3:1-60000)", "species": "escherichia_coli",
                        "genes": [], "note": "negative control, no acquired genes"},
}

# ResFinder names differ from the literature names the truth table uses. Each
# alias below is the same biological gene/operon under its database name.
ALIASES = {
    "ant(4')-Ia": ["aadD"],      # aadD encodes the ant(4')-Ia adenyltransferase
    "vanA": ["VanHAX"],          # the bundled glycopeptide table stores the
                                 # vanA operon as its VanHAX cluster record
}

def mutation_set_changed(old, new):
    """True when this run's point mutations differ from the previous run's:
    a count drop, a count jump, or any swapped (gene, change) pair is a
    behavior change worth flagging, not just a loss."""
    # flaw 566-B: a side that is not a list read as no usable mutation set
    if not isinstance(old, list) or not isinstance(new, list):
        return False
    def norm(ms):
        return sorted(tuple(m) for m in ms
                      if isinstance(m, (list, tuple)) and len(m) == 2)
    return norm(old) != norm(new)

def name_set_changed(old, entry, field):
    """True when the gene list for `field` differs by membership, not just count:
    a same-count swap (gene A lost while gene B was found) is a behavior change
    just as much as a drop, and the old count-only checks could never see it.
    matched/missed hold truth-gene names, extra holds detected families; either
    way a sorted comparison is the honest check."""
    # flaw 566-B: a side whose field is not a list (None, a string, a number
    # a hand-edited previous file carries) crashed norm() with a TypeError
    # instead of reading as no usable set for that field
    # flaw 575-B: a side that is not a dict at all (None, a list, a string an
    # older-schema previous file carried) crashed right here with
    # "'NoneType' object has no attribute 'get'" instead of reading as no
    # honest record to compare
    if not isinstance(old, dict) or not isinstance(entry, dict):
        return False   # no honest record on one side: nothing to compare
    ov, ev = old.get(field), entry.get(field)
    if not isinstance(ov, list) or not isinstance(ev, list):
        return False   # no honest set on one side: nothing to compare
    def norm(xs):
        return sorted(x for x in xs if isinstance(x, str))
    return norm(ov) != norm(ev)


def check_truth_shape():
    """The harness fails loudly if a truth row is malformed, instead of silently
    comparing against nothing. Also validates the alias table: an alias whose
    truth-gene key is misspelled would silently stop matching."""
    all_genes = {g for meta in TRUTH.values() for g in meta["genes"]}
    for key, meta in TRUTH.items():
        assert meta.get("label"), f"TRUTH[{key}] missing label"
        assert isinstance(meta.get("genes"), list), f"TRUTH[{key}] genes must be a list"
        assert all(isinstance(g, str) and g.strip() for g in meta["genes"]), \
            f"TRUTH[{key}] genes must be non-empty strings"
    for alias_key, alias_vals in ALIASES.items():
        assert alias_key in all_genes, f"ALIASES key {alias_key!r} is not a truth gene"
        assert isinstance(alias_vals, list) and all(
            isinstance(v, str) and v.strip() for v in alias_vals), \
            f"ALIASES[{alias_key!r}] must be a list of non-empty strings"

def _no_duplicate_keys(pairs):
    """flaw 625: json.load's default hook silently keeps only the LAST copy
    of a duplicated key, so a hand-edited or badly re-fetched truth.json with
    the same sample listed twice read as a normal file, the earlier copy
    vanished from the record cross-check, and main() then failed with
    "truth.json is missing records for X" about a key the file plainly
    contains - twice. A duplicate key is now a loud, clear failure naming
    the key instead of a silent rewrite followed by a confusing error."""
    seen, out = set(), {}
    for key, value in pairs:
        if key in seen:
            raise SystemExit(f"examples/truth.json lists {key!r} twice; a "
                             "duplicated sample key silently dropped one copy "
                             "from the record cross-check. Remove the "
                             "duplicate and rerun the benchmark.")
        seen.add(key)
        out[key] = value
    return out


def load_truth_records():
    """examples/truth.json carries the NCBI record identity per sample; the harness
    checks every TRUTH key exists there so record data is never duplicated here."""
    tp = os.path.join("examples", "truth.json")
    if not os.path.exists(tp):
        print("WARNING: examples/truth.json not found; record identities not cross-checked")
        return {}
    try:
        with open(tp, encoding="utf-8") as fh:
            return json.load(fh, object_pairs_hook=_no_duplicate_keys)
    except json.JSONDecodeError as xe:
        raise SystemExit(f"examples/truth.json is not valid JSON at line {xe.lineno}: "
                         f"{xe.msg}. Fix or delete the file (it is re-fetched with the "
                         "example FASTAs) and rerun the benchmark.")
    # flaw 703: the corrupt-JSON lane above is the only reader this lane had,
    # so a file whose BYTES are not valid UTF-8 (a hand edit saved as UTF-16
    # or cp1252, or a file corrupted mid-write) raised UnicodeDecodeError -
    # a ValueError the JSONDecodeError catch never sees, since json.load
    # reads the bytes before parsing - and crashed the whole benchmark with
    # a raw traceback before the first record, the exact death this lane
    # exists to answer honestly. A file that cannot be decoded, or one the
    # OS refuses to open, joins the corrupt-JSON lane: the same loud
    # SystemExit naming the fix.
    except (UnicodeDecodeError, OSError) as e:
        raise SystemExit(f"examples/truth.json exists but cannot be read as "
                         f"UTF-8 JSON ({e.__class__.__name__}: {e}). Fix or "
                         "delete the file (it is re-fetched with the example "
                         "FASTAs) and rerun the benchmark.")

def load_previous():
    """Previous run's results, for cross-release regression comparison."""
    try:
        with open("benchmark_results.json", encoding="utf-8") as fh:
            prev = json.load(fh)
        rows = prev.get("results") if isinstance(prev, dict) else prev
        if isinstance(rows, list):
            # flaw 566-B: a row whose key is not a hashable scalar (a list, a
            # dict) crashed the dict build with "unhashable type" and killed the
            # whole benchmark before it started; a non-string key names no
            # record this harness wrote, so the row reads as no previous run
            return {r["key"]: r for r in rows
                    if isinstance(r, dict) and isinstance(r.get("key"), str)}
    except (json.JSONDecodeError, UnicodeDecodeError):
        # a corrupt previous file must not look identical to "no previous run":
        # the cross-release comparison would silently disappear. flaw 700: the
        # original catch took only json.JSONDecodeError, so a file whose BYTES
        # are not valid UTF-8 (a hand edit saved as UTF-16 or cp1252, or a
        # file corrupted mid-write) raised UnicodeDecodeError - a ValueError
        # the JSONDecodeError catch never sees, since json.load reads the
        # bytes before parsing - and killed the whole benchmark with a raw
        # traceback before the first record, the exact crash this lane exists
        # to refuse. A file that cannot be decoded joins the corrupt-JSON
        # lane: the warning prints, the comparison skips, the benchmark runs.
        print("  WARNING: benchmark_results.json exists but is not readable as "
              "UTF-8 JSON; previous-results comparison skipped")
        return {}
    except OSError:
        return {}   # no previous run yet: normal, not a warning
    return {}

def run_record(meta, refdb):
    # flaw 608: a TRUTH row whose example FASTA is missing (deleted, renamed,
    # or a fresh clone before the examples are fetched) crashed the harness
    # with a raw FileNotFoundError traceback. The harness's own law is to fail
    # LOUDLY with a message naming the fix (see load_truth_records' warning and
    # the truth.json SystemExit), not to dump a traceback. A non-dict meta or a
    # key that is not a non-empty string names no record this harness wrote,
    # so both now read as the same loud failure instead of TypeError/KeyError.
    if not isinstance(meta, dict):
        raise SystemExit("benchmark: a truth row is not a record "
                         "(expected a dict with a 'key'); fix the TRUTH table and rerun.")
    key = meta.get("key")
    if not isinstance(key, str) or not key.strip():
        raise SystemExit("benchmark: a truth row has no usable 'key' "
                         "(expected a non-empty string); fix the TRUTH table and rerun.")
    # flaw 609: a truth row that is a dict but is missing its shape fields
    # ("label", "genes") crashed further down with a bare KeyError ('label' /
    # 'genes'), the same half-row-dies-loud-but-anonymously pattern flaw 608
    # fixed for the key. The harness's law is a message that names the field
    # and the fix.
    if not isinstance(meta.get("label"), str) or not meta["label"].strip():
        raise SystemExit("benchmark: a truth row has no usable 'label' "
                         "(expected a non-empty string); fix the TRUTH table and rerun.")
    if not isinstance(meta.get("genes"), list) or not all(
            isinstance(g, str) and g.strip() for g in meta["genes"]):
        raise SystemExit("benchmark: a truth row has a bad 'genes' field "
                         "(expected a list of non-empty strings); fix the TRUTH "
                         "table and rerun.")
    path = os.path.join("examples", key + ".fasta")
    # isfile, not exists: a DIRECTORY named like the sample still names no
    # record this harness can screen, and os.path.exists would let it through
    # to read_fasta, which dies with a raw IsADirectoryError.
    if not os.path.isfile(path):
        raise SystemExit(f"examples/{key}.fasta is missing (deleted, renamed, or the "
                         "examples were never fetched). Re-fetch the example FASTAs or "
                         "fix the TRUTH key, then rerun the benchmark.")
    contigs = read_fasta(path, is_path=True)
    bp = sum(len(s) for _, s in contigs)
    t0 = time.time()
    gi = GenomeIndex(contigs)
    hits, scan_stats = detect_alleles(gi, refdb)
    t_gene = time.time() - t0
    t1 = time.time()
    muts, mapped, pstats = detect_point_mutations(gi, refdb)
    pdt = time.time() - t1
    muts = dedupe_mutations(muts)
    rep = interpret(hits, muts)
    dt = time.time() - t0
    det = rep["detected"]
    det_fams = sorted({h["allele"].rsplit("_", 1)[0] for h in det})
    # compare against truth by prefix, alias names included; remember which
    # detected families matched so an alias-matched call is not also scored extra
    matched, missed = [], []
    matched_fams = set()
    for tg in meta["genes"]:
        names = [tg.lower()] + [a.lower() for a in ALIASES.get(tg, [])]
        hit_fams = {d for d in det_fams
                    if any(d.lower().startswith(nm) or nm in d.lower() for nm in names)}
        if hit_fams:
            matched.append(tg)
            matched_fams |= hit_fams
        else:
            missed.append(tg)
    extra = [d for d in det_fams
             if d not in matched_fams
             and not any(d.lower().startswith(t.lower()) or t.lower() in d.lower()
                         for t in meta["genes"])]
    return {"key": meta["key"], "label": meta["label"], "bp": bp, "sec": round(dt, 1),
            "gene_seconds": round(t_gene, 2),
            "expected": meta["genes"], "detected": det_fams,
            "matched": matched, "missed": missed, "extra": extra,
            "partials": len(rep["partial"]),
            "mutations": [(m["gene"], m["change"]) for m in rep["mutations"]],
            "point_tables_requested": len(pstats.get("tables_requested", [])),
            "point_tables_missing": len(pstats.get("tables_missing", [])),
            "point_seconds": round(pdt, 2)}, dt

def regression_worse(old, entry):
    """Behavior changes between this run and the previous one, as message lines.

    Covers matched/missed/extra set changes, point-mutation set changes, and
    two count fields the old net ignored entirely: partials and
    point_tables_missing. A partials drift (same calls, different borderline
    rows) or a point table silently appearing/disappearing is a behavior
    change too; the old checks printed both counts every run but flagged
    neither, so a threshold-side regression could hide between two green
    matched/missed lines.
    """
    worse = []
    # flaw 575-B: a side that is not a dict (None, a list, a string from a
    # hand-edited or older-schema previous file) crashed the first .get with
    # "'NoneType' object has no attribute 'get'"; no honest record on a side
    # is no comparison, not a crash
    if not isinstance(old, dict) or not isinstance(entry, dict):
        return worse
    if isinstance(old.get("mutations"), list) and mutation_set_changed(
            old["mutations"], entry.get("mutations", [])):
        worse.append("point mutations changed %s -> %s"
                     % (len(old["mutations"]), len(entry.get("mutations", []))))
    for field in ("matched", "missed", "extra"):
        if name_set_changed(old, entry, field):
            worse.append("%s set changed %s -> %s"
                         % (field, old.get(field, []), entry.get(field, [])))
    for field in ("partials", "point_tables_missing"):
        # flaw 566-B: a previous count that is not a real number (None, a
        # string, a bool the flaw 545 law rejects) carries no honest count to
        # compare, so the field is skipped instead of inventing a regression
        # like "None -> 0" out of a broken file
        ov, ev = old.get(field), entry.get(field)
        if (isinstance(ov, int) and not isinstance(ov, bool)
                and isinstance(ev, int) and not isinstance(ev, bool)
                and ov != ev):
            worse.append("%s count changed %s -> %s" % (field, ov, ev))
    return worse

def final_exit(regressed, errored):
    """0 only when nothing regressed and no record errored: a record that dies
    (engine exception) used to leave exit code 0, so the harness looked green
    while a whole record silently vanished from the comparison."""
    return 1 if (regressed or errored) else 0

def main():
    check_truth_shape()
    truth_records = load_truth_records()
    # flaw 580: a truth.json that parsed as valid JSON but is not a JSON
    # object (null, a list, a string) crashed main() with AttributeError at
    # the loop's rec = truth_records.get(...) instead of failing loud and
    # clear the way the corrupt-JSON path does; and a truth.json whose record
    # VALUE is not an object (a bare string a hand-edit carried) crashed the
    # same line at rec.get("record"), killing the whole harness before the
    # run loop - exactly what the per-record try/except exists to prevent.
    # A non-object file fails loud and clear; a non-object record value reads
    # as no record for that one sample (the identity cross-check is cosmetic,
    # the screen itself is unaffected) with a warning naming the record.
    if not isinstance(truth_records, dict):
        raise SystemExit("examples/truth.json is not a JSON object (expected a "
                         "dict of {sample_key: {record: NCBI accession}}). Fix or "
                         "delete the file (it is re-fetched with the example FASTAs) "
                         "and rerun the benchmark.")
    if truth_records:
        missing_rec = [k for k in TRUTH if k not in truth_records]
        assert not missing_rec, (f"examples/truth.json is missing records for: "
                                 f"{', '.join(missing_rec)}")
    refdb = ReferenceDB("refdb", "pfdb", pointfinder_species=[
        "escherichia_coli", "klebsiella", "staphylococcus_aureus", "enterococcus_faecium", "salmonella"])
    out, total_hits, total_missed, total_extra, t_all = [], 0, 0, 0, 0.0
    errored = []
    prev = load_previous()
    regressed = []
    for key, meta in TRUTH.items():
        meta = dict(meta, key=key)
        rec = truth_records.get(key, {})
        if not isinstance(rec, dict):
            print(f"WARNING: truth record for {key} is not a JSON object; "
                  f"record identity not cross-checked for this sample")
            rec = {}
        if rec.get("record"):
            meta["record"] = rec["record"]
        path = os.path.join("examples", key + ".fasta")
        # flaw 701: the skip gate read os.path.exists, so a DIRECTORY named
        # like the sample passed it, reached run_record's own isfile guard,
        # and the SystemExit that guard raises escaped the per-record
        # `except Exception` (SystemExit is a BaseException, not an
        # Exception) and killed the whole benchmark - one sample's broken
        # example tree erased every other record's comparison, the exact
        # blast radius the per-record try/except exists to prevent. The gate
        # now reads run_record's own law (a regular file names a record):
        # the benign missing-file lane keeps its SKIP row, and a non-file
        # path becomes one ERROR row that fails the harness loudly while
        # the other records still run.
        if not os.path.isfile(path):
            if os.path.exists(path):
                print(f"ERROR {key}: {path} is not a regular file; no record to screen")
                out.append({"key": key, "label": meta["label"],
                            "error": "example path is not a regular file"})
                errored.append(key)
                continue
            print(f"SKIP {key}: {path} missing (example files not downloaded)")
            out.append({"key": key, "label": meta["label"], "error": "example file missing"})
            continue
        try:
            entry, dt = run_record(meta, refdb)
        except Exception as e:
            print(f"ERROR {key}: {type(e).__name__}: {e}")
            out.append({"key": key, "label": meta["label"],
                        "error": f"{type(e).__name__}: {e}"})
            errored.append(key)   # a dead record must fail the harness loudly
            continue
        out.append(entry)
        total_hits += len(entry["matched"]); total_missed += len(entry["missed"])
        total_extra += len(entry["extra"]); t_all += dt
        line = (f"{meta['label']:42s} {entry['bp']:>7,}bp {dt:5.1f}s  "
                f"matched={entry['matched']} missed={entry['missed']} extra={entry['extra']} "
                f"partials={entry['partials']} muts={entry['mutations']}")
        old = prev.get(key)
        if old and "matched" in old:
            worse = regression_worse(old, entry)
            if worse:
                line += "  REGRESSION vs previous run (" + "; ".join(worse) + ")"
                regressed.append(key)
        print(line)
    print(f"\nTOTALS: expected-genes matched {total_hits}, missed {total_missed}, "
          f"extra calls {total_extra}, wall {t_all:.0f}s "
          "(extras are usually real alleles the truth table does not enumerate)")
    if regressed:
        # a key can land twice (mutated set AND matched set both changed)
        regressed = list(dict.fromkeys(regressed))
        print(f"REGRESSION on {len(regressed)} record(s): {', '.join(regressed)}")
    with open("benchmark_results.json", "w", encoding="utf-8") as fh:
        json.dump({"tool": f"PathoShield {PATHOSHIELD_VERSION}",
                   "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "results": out}, fh, indent=1)
    print("wrote benchmark_results.json")
    return final_exit(regressed, errored)

if __name__ == "__main__":
    sys.exit(main())
