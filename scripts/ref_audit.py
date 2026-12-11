#!/usr/bin/env python3
"""Step 10: reference audit. Flags breaks in stretches of a reference protein that the curated human protein lacks
(reference artefacts).

Usage: python3 ref_audit.py          (needs fetch_references.py in the same folder)
Output: $LENS_HOME/analysis/reference_audit.tsv, reference_audit_breaks.tsv
"""
import os, sys, time, importlib.util
from Bio import Align
from Bio.Align import substitution_matrices

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
P = f"{H}/data/gene_panel"
MINSEG = 5
HUMAN_AS = {"CRYGBL": "CRYGB", "CRYGB-like": "CRYGB"}
spec = importlib.util.spec_from_file_location("fr", os.path.join(os.path.dirname(os.path.abspath(__file__)), "fetch_references.py"))
fr = importlib.util.module_from_spec(spec); spec.loader.exec_module(fr)

def fasta(path):
    d, n = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = ""
        elif n: d[n] += l
    return d

def ref_only(ref, hum):
    al = Align.PairwiseAligner(); al.mode = "global"; al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score = -10, -0.5
    a = al.align(ref, hum)[0]; rb, hb = a.aligned
    segs, prev, same, pairs = [], 0, 0, 0
    for (rs, re_), (hs, he) in zip(rb, hb):
        if rs > prev: segs.append((prev + 1, int(rs)))
        prev = int(re_)
        for k in range(re_ - rs): pairs += 1; same += ref[rs + k] == hum[hs + k]
    if prev < len(ref): segs.append((prev + 1, len(ref)))
    return segs, same / max(1, pairs)

if __name__ == "__main__":
    refs = fasta(f"{P}/panel_proteins.faa")
    if os.path.exists(f"{P}/gamma_cluster_proteins.faa"):
        for g, s in fasta(f"{P}/gamma_cluster_proteins.faa").items(): refs.setdefault(g, s)
    brk = []
    for path in (f"{H}/analysis/breaks/breaks.tsv", f"{H}/analysis/gamma/gamma_breaks.tsv"):
        if os.path.exists(path):
            for i, l in enumerate(open(path)):
                f = l.rstrip("\n").split("\t")
                if i: brk.append((f[0], {"CRYGB-like": "CRYGBL"}.get(f[1], f[1]), f[4], f[5], int(f[6]), os.path.basename(path)))
    gene_rows, brk_rows = [], []
    print(f"{'gene':7} {'ref aa':>6} {'human aa':>8} {'identity':>8}  reference-only stretches (5+ aa)")
    for g in sorted(refs):
        hq = HUMAN_AS.get(g, g)
        tgt = fr.human_target(hq); time.sleep(0.3)
        if not tgt:
            gene_rows.append([g, len(refs[g]), "-", "-", "-", "not auditable (no human protein)", "-"])
            print(f"{g:7} {len(refs[g]):>6} {'-':>8} {'-':>8}  not auditable (no human protein)"); segs = []
        else:
            segs, ident = ref_only(refs[g], tgt[1])
            big = [s for s in segs if s[1] - s[0] + 1 >= MINSEG]
            txt = ", ".join(f"{a}-{b} ({b - a + 1} aa)" for a, b in big) or "none"
            gene_rows.append([g, len(refs[g]), tgt[0].split()[0], len(tgt[1]), f"{ident:.3f}", txt, max((b - a + 1 for a, b in segs), default=0)])
            print(f"{g:7} {len(refs[g]):>6} {len(tgt[1]):>8} {ident:>8.3f}  {txt}")
        for sp, bg, typ, det, res, src in brk:
            if bg != g: continue
            inside = [s for s in segs if s[0] <= res <= s[1]]
            brk_rows.append([sp, g, typ, det, res, src, "INSIDE reference-only stretch %d-%d" % inside[0] if inside else ("in the conserved protein" if tgt else "not auditable")])
    with open(f"{H}/analysis/reference_audit.tsv", "w") as f:
        f.write("gene\treference_aa\thuman_protein\thuman_aa\tidentity\treference_only_stretches_5aa_plus\tlongest_reference_only_stretch\n")
        for r in gene_rows: f.write("\t".join(map(str, r)) + "\n")
    with open(f"{H}/analysis/reference_audit_breaks.tsv", "w") as f:
        f.write("species\tgene\ttype\tdetail\tresidue\tbreak_list\tverdict\n")
        for r in brk_rows: f.write("\t".join(map(str, r)) + "\n")
    flagged = [r for r in brk_rows if r[6].startswith("INSIDE")]
    print(f"\nbreaks checked: {len(brk_rows)}; inside a reference-only stretch: {len(flagged)}")
    for r in flagged: print(f"  {r[0]:28} {r[1]:7} {r[2]:10} residue {r[4]:>5}  {r[6]}")
    print(f"written: {H}/analysis/reference_audit.tsv and reference_audit_breaks.tsv")
