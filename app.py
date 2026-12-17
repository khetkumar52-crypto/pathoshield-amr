"""
PathoShield 2.0 - AMR screening from raw genome sequence
Research-use screening tool. Not a clinical diagnostic.
"""
import functools
import os, json, gzip, time, tempfile, shutil
import gradio as gr

try:
    import spaces  # ZeroGPU runtime on Hugging Face; not installed locally
except ImportError:
    spaces = None

if spaces is not None:
    @spaces.GPU(duration=10)
    def _zerogpu_stub():  # satisfies ZeroGPU's startup check; never called
        return None

from pathoshield_engine import (
    ReferenceDB, GenomeIndex, read_fasta,
    detect_alleles, detect_point_mutations, dedupe_mutations, interpret,
)

PF_SPECIES = [
    "escherichia_coli", "klebsiella", "staphylococcus_aureus",
    "enterococcus_faecium", "salmonella",
]
SPECIES_LABELS = {
    "escherichia_coli": "Escherichia coli",
    "klebsiella": "Klebsiella pneumoniae",
    "staphylococcus_aureus": "Staphylococcus aureus",
    "enterococcus_faecium": "Enterococcus faecium",
    "salmonella": "Salmonella enterica",
}

REFDB, PFDB = "refdb", "pfdb"

def ensure_dbs():
    """Extract bundled reference databases on first boot."""
    for archive, target in (("assets/refdb.tar.gz", REFDB), ("assets/pfdb.tar.gz", PFDB)):
        if not os.path.isdir(target) and os.path.exists(archive):
            shutil.unpack_archive(archive, ".")
    return os.path.isdir(REFDB) and os.path.isdir(PFDB)

_refdb_cache = {}

def load_refdb(species):
    key = tuple(sorted(species))
    if key not in _refdb_cache:
        _refdb_cache.clear()  # one live db at a time; memory matters on free CPU tiers
        _refdb_cache[key] = ReferenceDB(REFDB, PFDB, pointfinder_species=species)
    return _refdb_cache[key]

def read_upload(path):
    """FASTA from file upload, plain or gzip."""
    if path is None:
        return None, "No file uploaded."
    name = path.rsplit("/", 1)[-1].lower()
    try:
        if name.endswith(".gz"):
            with gzip.open(path, "rt") as fh:
                text = fh.read()
        else:
            with open(path, "r", errors="replace") as fh:
                text = fh.read()
    except Exception as e:
        return None, f"Could not read the file: {e}"
    if not text.startswith(">"):
        return None, "That does not look like FASTA (no '>' header line)."
    return text, None

def fmt_loc(hit):
    return f'{hit["contig"]}:{hit["start"]:,}-{hit["end"]:,} ({hit["strand"]})'

def run_screen(fasta_text, species_choice, progress=gr.Progress()):
    if not ensure_dbs():
        raise gr.Error("Reference databases missing from the Space. Re-upload assets.")
    species = [species_choice] if species_choice in PF_SPECIES else list(PF_SPECIES)
    refdb = load_refdb(species)

    contigs = read_fasta(fasta_text, is_path=False)
    if not contigs:
        raise gr.Error("Could not parse any contig. FASTA needs a '>' header line, "
                       "e.g. >contig_1, followed by the sequence.")
    total_bp = sum(len(s) for _, s in contigs)
    if total_bp < 500:
        raise gr.Error(f"Only {total_bp:,} bp of sequence. A real genome or plasmid is needed.")
    progress(0.1, desc=f"Indexing {total_bp:,} bp ...")
    gi = GenomeIndex(contigs)

    progress(0.3, desc="Scanning for acquired resistance genes ...")
    t0 = time.time()
    hits = detect_alleles(gi, refdb)
    t_alleles = time.time() - t0

    progress(0.7, desc="Reading resistance point mutations ...")
    t1 = time.time()
    muts, mapped = detect_point_mutations(gi, refdb)
    muts = dedupe_mutations(muts)
    t_point = time.time() - t1

    report = interpret(hits, muts)
    # reconcile engine report keys with the renderer
    report["critical_warnings"] = report.pop("critical")
    report["point_mutations"] = report.pop("mutations")
    report["drug_class_summary"] = [
        f'{c["drug_class"]}: {c["genes"]}' for c in report.pop("by_class")]
    report.update({
        "genome_bp": total_bp, "contigs": len(contigs),
        "seconds_alleles": round(t_alleles, 1), "seconds_point": round(t_point, 1),
        "species_tables": [SPECIES_LABELS[s] for s in species],
        "engine": "PathoShield 2.0",
        "thresholds": {"min_identity": 0.90, "min_coverage": 0.90,
                       "partial_coverage": 0.60,
                       "partial_rule": "cov>=0.60 and (id>=0.90 or cov>=0.90)"},
        "references": "CGE ResFinder + PointFinder allele and phenotype tables",
        "disclaimer": "Research-use in silico screen. Not a clinical diagnostic. "
                      "Every call is hypothesis-level and needs phenotypic AST confirmation.",
    })
    progress(1.0, desc="Done")
    out_path = os.path.join(tempfile.gettempdir(), f"pathoshield_report_{int(time.time())}.json")
    with open(out_path, "w") as fh:
        fh.write(json.dumps(report, indent=1, default=str))
    return (render_results(report), out_path, f"{t_alleles + t_point:.0f}s")

# ------------------------------------------------------------------ rendering
from html import escape as _esc

def render_results(r):
    css = """
    <style>
      .ps-wrap { font-family: 'Segoe UI', sans-serif; }
      .ps-verdict { border-radius: 12px; padding: 18px 22px; margin-bottom: 14px; }
      .ps-crit { background: #3d0a0a; border: 1px solid #e05252; color: #ffd9d9; }
      .ps-clean { background: #0d2b1a; border: 1px solid #3fae6a; color: #d3f5e0; }
      .ps-verdict h3 { margin: 0 0 6px 0; font-size: 1.15em; }
      .ps-verdict p { margin: 0; font-size: 0.95em; line-height: 1.45; }
      .ps-chips { margin: 10px 0 18px 0; }
      .ps-chip { display: inline-block; background: #1d2b3a; border: 1px solid #3a5a7a;
                 color: #cfe4ff; border-radius: 999px; padding: 4px 14px; margin: 3px 6px 3px 0;
                 font-size: 0.85em; }
      .ps-note { color: #9fb3c8; font-size: 0.85em; margin-top: 4px; }
      table.ps { width: 100%; border-collapse: collapse; font-size: 0.9em; margin: 8px 0 4px 0; }
      table.ps th { background: #16222f; color: #bcd3ea; text-align: left; padding: 8px 10px;
                    border-bottom: 2px solid #33506e; }
      table.ps td { padding: 7px 10px; border-bottom: 1px solid #223244; color: #e4edf5; }
      .ps-crit-row td { background: #33121a; }
      .ps-partial td { color: #c8a24b; }
      h4.ps-h { color: #8fc7ff; margin: 18px 0 2px 0; }
    </style>"""
    crit = r.get("critical_warnings", [])
    chips = "".join(f'<span class="ps-chip">{_esc(c)}</span>'
                    for c in r.get("drug_class_summary", []))
    meta = (f'{r["genome_bp"]:,} bp &middot; {r["contigs"]} contig(s) &middot; '
            f'gene scan {r["seconds_alleles"]}s &middot; point-mutation scan {r["seconds_point"]}s')

    if crit:
        names = _esc(", ".join(h["gene"] for h in crit))
        verdict = (f'<div class="ps-verdict ps-crit"><h3>&#9888; Critical resistance marker'
                   f'{"s" if len(crit) > 1 else ""} detected: {names}</h3>'
                   f'<p>Markers of high public-health concern were found. '
                   f'See the acquired-gene table below for allele, identity and evidence.</p></div>')
    elif r.get("detected"):
        verdict = ('<div class="ps-verdict ps-clean"><h3>&#10003; Resistant phenotype markers '
                   'detected</h3><p>No critical-priority markers (carbapenemases, mcr, mecA, vanA/B), '
                   'but acquired resistance genes were found. Review the table below.</p></div>')
    elif r.get("partial"):
        verdict = ('<div class="ps-verdict ps-clean"><h3>&#10003; No resistance call</h3>'
                   f'<p>Nothing reached the call threshold (&ge;90% identity, &ge;90% coverage), '
                   f'but {len(r["partial"])} partial similarity hit'
                   f'{"s" if len(r["partial"]) > 1 else ""} are listed below. A partial hit '
                   f'often means a relative or homolog, not a resistance gene.</p></div>')
    else:
        verdict = ('<div class="ps-verdict ps-clean"><h3>&#10003; No acquired resistance genes '
                   'detected</h3><p>No resistance allele reached the reporting threshold '
                   '(&ge;90% identity, &ge;90% allele coverage) and no resistance point mutation was '
                   'read out. Point-mutation mapping is organism-dependent.</p></div>')

    rows = []
    for h in r.get("detected", []):
        cls = ' class="ps-crit-row"' if any(h["gene"] == c["gene"] for c in crit) else ""
        rows.append(f'<tr{cls}><td><b>{_esc(h["gene"])}</b></td><td>{_esc(h["allele"])}</td>'
                    f'<td>{h["identity_pct"]}%</td><td>{h["coverage_pct"]}%</td>'
                    f'<td>{_esc(h["drug_class"])}</td><td>{_esc(h["phenotype"])}</td>'
                    f'<td>{_esc(fmt_loc(h))}</td></tr>')
    partials = r.get("partial", [])
    for h in partials[:15]:
        rows.append(f'<tr class="ps-partial"><td>{_esc(h["gene"])}</td><td>{_esc(h["allele"])}</td>'
                    f'<td>{h["identity_pct"]}%</td><td>{h["coverage_pct"]}%</td>'
                    f'<td>{_esc(h["drug_class"])}</td><td>partial hit - not called</td>'
                    f'<td>{_esc(fmt_loc(h))}</td></tr>')
    if len(partials) > 15:
        rows.append(f'<tr class="ps-partial"><td colspan="7">... and {len(partials) - 15} '
                    f'more partial hits (see JSON report)</td></tr>')
    gene_tbl = ("<table class='ps'><tr><th>Gene</th><th>Reference allele</th><th>Identity</th>"
                "<th>Coverage</th><th>Drug class</th><th>Phenotype</th><th>Location</th></tr>"
                + "".join(rows) + "</table>"
                + ("<p class='ps-note'>Partial = below the full call threshold, not a "
                   "resistance call: either coverage below 90% (a truncated gene) or identity "
                   "between 70 and 90% (a divergent homolog).</p>" if partials else "")
                ) if rows else "<p class='ps-note'>None.</p>"

    mrows = []
    for m in r.get("point_mutations", []):
        mrows.append(f'<tr><td><b>{_esc(m["gene"])}</b></td><td>{_esc(m["change"])}</td>'
                     f'<td>{_esc(m["drug_class"])}</td><td>{_esc(m["phenotype"])}</td>'
                     f'<td>PMID {_esc(m["pmids"])}</td></tr>')
    mut_tbl = ("<table class='ps'><tr><th>Gene</th><th>Change</th><th>Drug class</th>"
               "<th>Phenotype</th><th>Evidence</th></tr>" + "".join(mrows) + "</table>") \
        if mrows else "<p class='ps-note'>No resistance point mutation detected.</p>"

    return (css + f'<div class="ps-wrap">{verdict}'
            f'<div class="ps-chips">{chips}</div><p class="ps-note">{meta}</p>'
            f'<h4 class="ps-h">Acquired resistance genes</h4>{gene_tbl}'
            f'<h4 class="ps-h">Resistance point mutations</h4>{mut_tbl}</div>')

# ------------------------------------------------------------------ UI

EXAMPLES = {
    "pmcr1": {
        "file": "assets/demo_pmcr1.fasta",
        "label": "pmcr1 IncX4 - mcr-1 colistin plasmid (33 kb)",
        "species": None,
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
        "species": None,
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
    },
}

def run_example(key):
    """One click = load the bundled example AND run the screen immediately."""
    meta = EXAMPLES[key]
    with open(meta["file"]) as fh:
        text = fh.read()
    html, path, secs = run_screen(text, meta["species"])
    return text, html, path, secs

GR6 = int(gr.__version__.split(".")[0]) >= 6
THEME = gr.themes.Soft(primary_hue="blue")

with gr.Blocks(title="PathoShield 2.0", **({} if GR6 else {"theme": THEME})) as demo:
    gr.Markdown(
        "# &#128737;&#65039; PathoShield 2.0\n"
        "**Antimicrobial resistance screening from raw genome sequence.** "
        "Upload a bacterial genome or plasmid in FASTA format and get acquired resistance genes "
        "(CGE ResFinder alleles), resistance point mutations (CGE PointFinder) and a drug-class "
        "summary - computed locally, no data leaves the Space.\n\n"
        "&#9432; *Research-use screening tool. Not a clinical diagnostic. Phenotype notes are "
        "inferences from genotype, not susceptibility results.*")
    with gr.Row():
        with gr.Column(scale=3):
            file_in = gr.File(label="Genome FASTA (.fasta, .fna, .fsa, .gz)",
                              file_types=[".fasta", ".fna", ".fsa", ".fa", ".txt", ".gz"])
            text_in = gr.Textbox(label="... or paste FASTA", lines=4,
                                 placeholder=">contig_1\nATGG...")
            species_in = gr.Dropdown(
                [(SPECIES_LABELS[s], s) for s in PF_SPECIES],
                label="Species (PointFinder table)", value=None,
                info="Leave empty to screen all supported species (slower).")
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
                "PMIDs). Everything runs in this Space - no upload of your sequence anywhere.")
    out_html = gr.HTML()
    with gr.Row():
        timer = gr.Textbox(label="Runtime", interactive=False, scale=1)
        json_out = gr.File(label="Download full report (JSON)", interactive=False, scale=1)
    btn.click(run_screen,
              inputs=[text_in, species_in],
              outputs=[out_html, json_out, timer])
    # file upload feeds the same text pipeline
    def use_file(f, species):
        if f is None:
            raise gr.Error("Upload a FASTA file first.")
        text, err = read_upload(f)
        if err:
            raise gr.Error(err)
        return run_screen(text, species)
    file_in.upload(use_file, inputs=[file_in, species_in],
                   outputs=[out_html, json_out, timer])
    gr.Markdown("### \u26a1 One-click examples: one click loads AND runs, no account needed")
    expected_md = "\n".join("- **%s** \u2014 expected: %s" % (m["label"], m["expected"]) for m in EXAMPLES.values())
    gr.Markdown("What each example should show:\n" + expected_md)
    example_keys = list(EXAMPLES.keys())
    for row_start in range(0, len(example_keys), 3):
        with gr.Row():
            for key in example_keys[row_start:row_start + 3]:
                b = gr.Button(EXAMPLES[key]["label"], variant="secondary", scale=1)
                b.click(functools.partial(run_example, key), inputs=None,
                        outputs=[text_in, out_html, json_out, timer])

if __name__ == "__main__":
    launch_kwargs = {"theme": THEME} if GR6 else {}
    try:
        demo.launch(server_name="0.0.0.0", server_port=7860, ssr_mode=False, **launch_kwargs)
    except TypeError:
        demo.launch(server_name="0.0.0.0", server_port=7860, **launch_kwargs)
