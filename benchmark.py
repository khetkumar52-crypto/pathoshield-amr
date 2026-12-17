#!/usr/bin/env python3
"""PathoShield benchmark: engine vs documented AMR gene content of public NCBI records."""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathoshield_engine import (ReferenceDB, GenomeIndex, read_fasta, detect_alleles,
                                detect_point_mutations, dedupe_mutations, interpret)

TRUTH = {
    "pNDM-JN02_ndm1":  {"label": "pNDM-JN02 (KM210088)", "species": "escherichia_coli",
                        "genes": ["blaNDM-1"], "note": "Acinetobacter plasmid, blaNDM-1"},
    "pEK499_esbl":     {"label": "pEK499 (NC_013122)", "species": "escherichia_coli",
                        "genes": ["blaCTX-M", "blaTEM", "blaOXA", "aac(6')-Ib", "aadA", "sul", "tet"],
                        "note": "E. coli ST131 ESBL plasmid"},
    "pOXA48_oxa48":    {"label": "pOXA-48 (NZ_CP124814)", "species": "klebsiella",
                        "genes": ["blaOXA-48"], "note": "Citrobacter freundii plasmid"},
    "SCCmec_T2_mecA":  {"label": "SCCmec T2 (LC946664)", "species": "staphylococcus_aureus",
                        "genes": ["mecA", "ant(4')-Ia"], "note": "S. aureus SCCmec element"},
    "pVANA_vanA":      {"label": "pACA-S-CCP522.4 (NZ_CP200476)", "species": "enterococcus_faecium",
                        "genes": ["vanA"], "note": "E. faecium vanA plasmid"},
    "k12_control":     {"label": "E. coli K-12 segment (NC_000913.3:1-60000)", "species": "escherichia_coli",
                        "genes": [], "note": "negative control, no acquired genes"},
}

def norm(g):
    return g.lower().replace("bla", "").replace("-", "")

def family_of(allele_name):
    a = allele_name.lower()
    for fam in ("blactx-m", "blatem", "bloxa", "blaoxa", "blandm", "mcr-", "van", "mec",
                "aac(6')", "aac(3)", "aph(", "ant(", "sul", "tet", "qnr", "dfr", "erm",
                "cat", "qepa", "oqxa", "oqxb", "flo", "ble", "mph", "ere", "lnu", "fos",
                "nim", "vga", "lsa", "cfr", "optr", "poxt", "tet(", "aad", "sat", "str"):
        if a.startswith(fam) or (fam in a and fam.startswith("bla")):
            if fam in a:
                return fam
    return a.split("_")[0]

def main():
    refdb = ReferenceDB("refdb", "pfdb", pointfinder_species=[
        "escherichia_coli", "klebsiella", "staphylococcus_aureus", "enterococcus_faecium", "salmonella"])
    out, total_hits, total_missed, total_extra, t_all = [], 0, 0, 0, 0.0
    for key, meta in TRUTH.items():
        path = os.path.join("examples", key + ".fasta")
        contigs = read_fasta(path, is_path=True)
        bp = sum(len(s) for _, s in contigs)
        t0 = time.time()
        gi = GenomeIndex(contigs)
        hits = detect_alleles(gi, refdb)
        muts, mapped = detect_point_mutations(gi, refdb)
        muts = dedupe_mutations(muts)
        rep = interpret(hits, muts)
        dt = time.time() - t0
        det = rep["detected"]
        det_fams = sorted({h["allele"].rsplit("_",1)[0] for h in det})
        # compare against truth by prefix
        matched, missed = [], []
        for tg in meta["genes"]:
            tg_l = tg.lower()
            if any(d.lower().startswith(tg_l) or tg_l in d.lower() for d in det_fams):
                matched.append(tg)
            else:
                missed.append(tg)
        extra = [d for d in det_fams if not any(d.lower().startswith(t.lower()) or t.lower() in d.lower() for t in meta["genes"])]
        out.append({"key": key, "label": meta["label"], "bp": bp, "sec": round(dt,1),
                    "expected": meta["genes"], "detected": det_fams,
                    "matched": matched, "missed": missed, "extra": extra,
                    "partials": len(rep["partial"]), "mutations": [(m["gene"], m["change"]) for m in rep["mutations"]]})
        total_hits += len(matched); total_missed += len(missed); total_extra += len(extra); t_all += dt
        print(f"{meta['label']:42s} {bp:>7,}bp {dt:5.1f}s  matched={matched} missed={missed} extra={extra} partials={len(rep['partial'])} muts={[(m['gene'],m['change']) for m in rep['mutations']]}")
    print(f"\nTOTALS: expected-genes matched {total_hits}, missed {total_missed}, extra calls {total_extra}, wall {t_all:.0f}s")
    json.dump(out, open("benchmark_results.json", "w"), indent=1)
    print("wrote benchmark_results.json")

if __name__ == "__main__":
    main()
