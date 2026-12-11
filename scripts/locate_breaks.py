#!/usr/bin/env python3
"""Step 8: locate every frameshift and premature stop by residue, exon and chromosome position.

Candidate genes (lens genes called DISRUPTED; with --controls, also the published cone-gene lesions) are remapped with
Miniprot (--aln) and decoded from its cs code; codons split by an intron are rejoined. Severity from the first break:
severe (40% or more of the protein after it), moderate (10-40%), tail (under 10%).
Usage: python3 locate_breaks.py [--controls]      THREADS=4 (default); EXTRA=Species:GENE,... adds named genes
Output ($LENS_HOME/analysis/breaks/): breaks.tsv, breaks_summary.tsv, <species>.aln.gff (reused on reruns)
"""
import os, re, sys, subprocess, collections

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
P, C, B = f"{H}/data/gene_panel", f"{H}/analysis/gene_calls", f"{H}/analysis/breaks"
THREADS = os.environ.get("THREADS", "4")
STOPS = {"taa", "tag", "tga"}
CONTROLS = [("Pontoporia_blainvillei", "GUCY2F"), ("Kogia_breviceps", "CNGA3"), ("Mesoplodon_densirostris", "GRK7"),
            ("Balaenoptera_musculus", "PDE6C"), ("Balaenoptera_musculus", "CNGA3"), ("Eschrichtius_robustus", "GNAT2"),
            ("Eschrichtius_robustus", "CNGA3"), ("Eubalaena_glacialis", "CNGA3")]
TOK = re.compile(r":(\d+)|\*([acgtn]{1,5})([A-Z*])|-([acgtn]+)|\+([A-Z]+)|~([acgtn]{2})(\d+)([acgtn]{2})")

def events_from_cs(cs, qs, strand, ts, te):
    """Return (breaks, number_of_exons); each break is (type, detail, residue, genome_position, exon). Residues are 1-based; positions are 1-based genome coordinates
    of the first affected base in the gene's own orientation. A codon split by an intron appears as a short piece, the intron
    and the remaining bases (e.g. *cH ~gt1515ag -ac); together they make one ordinary codon, not a frameshift."""
    toks, used = [], 0
    for m in TOK.finditer(cs):
        if m.start() != used:                                   # guard: every character of the code must be read
            raise ValueError(f"unreadable cs code at character {used}: ...{cs[max(0, used - 10):used + 20]}...")
        used = m.end()
        if m.group(1): toks.append(("match", int(m.group(1))))
        elif m.group(2): toks.append(("codon", m.group(2), m.group(3)))
        elif m.group(4): toks.append(("extra", m.group(4)))
        elif m.group(5): toks.append(("qonly", m.group(5)))
        elif m.group(6): toks.append(("intron", int(m.group(7))))
    if used != len(cs):
        raise ValueError(f"unreadable cs code at character {used}: ...{cs[max(0, used - 10):used + 20]}...")
    out, q, t, i, nint = [], 0, 0, 0, 0
    gpos = lambda off: ts + off + 1 if strand == "+" else te - off
    while i < len(toks):
        k = toks[i]
        if k[0] == "match":
            q += k[1]; t += 3 * k[1]
        elif k[0] == "codon":
            nt, aa = k[1], k[2]
            if (len(nt) < 3 and i + 2 < len(toks) and toks[i + 1][0] == "intron" and toks[i + 2][0] == "extra"
                    and len(nt) + len(toks[i + 2][1]) == 3):
                full = nt + toks[i + 2][1]                       # codon split by an intron: rejoin it
                if full in STOPS and aa != "*": out.append(("stop", full.upper() + " (split by intron)", qs + q + 1, gpos(t), nint + 1))
                nint += 1; q += 1; t += len(nt) + toks[i + 1][1] + len(toks[i + 2][1]); i += 3; continue
            if len(nt) < 3: out.append(("frameshift", f"{3 - len(nt)}-nt deletion", qs + q + 1, gpos(t), nint + 1))
            elif len(nt) == 3 and nt in STOPS and aa != "*": out.append(("stop", nt.upper(), qs + q + 1, gpos(t), nint + 1))
            elif len(nt) > 3: out.append(("frameshift", f"{len(nt) - 3}-nt insertion", qs + q + 1, gpos(t), nint + 1))
            q += 1; t += len(nt)
        elif k[0] == "extra":
            if len(k[1]) % 3: out.append(("frameshift", f"{len(k[1])}-nt insertion", qs + q + 1, gpos(t), nint + 1))
            t += len(k[1])
        elif k[0] == "qonly":
            q += len(k[1])
        elif k[0] == "intron":
            t += k[1]; nint += 1
        i += 1
    return out, nint + 1

def read_selected(sp):
    sel = {}
    path = f"{C}/selected_{sp}.gff"
    if os.path.exists(path):
        for l in open(path):
            f = l.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "mRNA":
                g = re.search(r"ID=([^;]+)", f[8]).group(1)
                sel[g] = (f[0], int(f[3]), int(f[4]))
    return sel

def paf_records(path):
    for l in open(path):
        if l.startswith("##PAF"):
            f = l.rstrip("\n").split("\t")[1:]
            tags = {t[:2]: t[5:] for t in f[12:] if len(t) > 5 and t[2] == ":"}
            yield dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], ts=int(f[7]), te=int(f[8]),
                       AS=int(tags.get("AS", 0)), cs=tags.get("cs", ""), fs=int(tags.get("fs", -1)), st=int(tags.get("st", -1)))

if __name__ == "__main__" and "--selftest" not in sys.argv:
    os.makedirs(B, exist_ok=True)
    want = collections.defaultdict(set); tier = {}
    for i, l in enumerate(open(f"{C}/gene_status.tsv")):
        f = l.rstrip("\n").split("\t")
        if i and f[2] == "lens" and f[4] == "DISRUPTED": want[f[0]].add(f[1]); tier[f[1]] = f[3]
    if "--controls" in sys.argv:
        for sp, g in CONTROLS: want[sp].add(g); tier[g] = "positive_control"
    for x in filter(None, os.environ.get("EXTRA", "").split(",")):
        sp, g = x.split(":"); want[sp].add(g); tier.setdefault(g, "extra")
    prot, name = {}, None
    for l in open(f"{P}/panel_proteins.faa"):
        l = l.strip()
        if l.startswith(">"): name = l[1:].split()[0]; prot[name] = ""
        elif name: prot[name] += l
    rows, summ = [], []
    for sp in sorted(want):
        g = next(iter(sorted(os.listdir(f"{H}/data/genomes/{sp}"))), None) if os.path.isdir(f"{H}/data/genomes/{sp}") else None
        genome = [x for x in os.listdir(f"{H}/data/genomes/{sp}") if x.endswith(".fna.gz")] if g else []
        if not genome: print(f"== {sp}: genome not found, skipped"); continue
        aln = f"{B}/{sp}.aln.gff"
        faa = f"{B}/{sp}.candidates.faa"
        mapped = {h.split()[0] for h in open(faa).read().split(">")[1:]} if os.path.exists(faa) else set()
        needed = {x for x in want[sp] if x in prot}
        if not (os.path.exists(aln) and os.path.getsize(aln) > 0) or not needed <= mapped:
            open(faa, "w").write("".join(f">{x}\n{prot[x]}\n" for x in sorted(want[sp]) if x in prot))
            print(f"== {sp}: mapping {len(want[sp])} candidate genes ({', '.join(sorted(want[sp]))})", flush=True)
            with open(aln, "w") as out, open(f"{B}/{sp}.log", "w") as log:
                subprocess.run(["miniprot", "-t", THREADS, "--gff", "--aln", f"{H}/data/genomes/{sp}/{genome[0]}", faa], stdout=out, stderr=log, check=True)
        sel = read_selected(sp)
        recs = collections.defaultdict(list)
        for r in paf_records(aln): recs[r["q"]].append(r)
        for gene in sorted(want[sp]):
            cand = recs.get(gene, [])
            if gene in sel:
                sc, s, e = sel[gene]
                on_locus = [r for r in cand if r["t"] == sc and r["ts"] + 1 <= e and r["te"] >= s]
                cand = on_locus or cand
            if not cand:
                summ.append([sp, gene, tier.get(gene, ""), "no alignment", "", "", "", "", "", "", "", "", "", ""]); continue
            r = max(cand, key=lambda x: x["AS"])
            ev, nex = events_from_cs(r["cs"], r["qs"], r["strand"], r["ts"], r["te"])
            for i, (typ, det, res, pos, ex) in enumerate(ev, 1):
                rows.append([sp, gene, tier.get(gene, ""), i, typ, det, res, r["qlen"], f"{100 * (r['qlen'] - res + 1) / r['qlen']:.1f}", f"{ex} of {nex}", r["t"], pos, r["strand"]])
            nfs, nst = sum(e[0] == "frameshift" for e in ev), sum(e[0] == "stop" for e in ev)
            first = min((e[2] for e in ev), default=None)
            pct = 100 * (r["qlen"] - first + 1) / r["qlen"] if first else None
            sev = "-" if pct is None else ("severe" if pct >= 40 else "moderate" if pct >= 10 else "tail")
            fex = min(ev, key=lambda e: e[2])[4] if ev else "-"
            agree = "yes" if (nfs, nst) == (r["fs"], r["st"]) else f"NO (Miniprot {r['fs']}/{r['st']})"
            summ.append([sp, gene, tier.get(gene, ""), nfs, nst, first or "-", r["qlen"],
                         f"{pct:.1f}" if first else "-", r["t"],
                         min(ev, key=lambda e: e[2])[3] if ev else "-", agree, len(ev), f"{fex} of {nex}" if ev else "-", sev])
    with open(f"{B}/breaks.tsv", "w") as f:
        f.write("species\tgene\ttier\tbreak_no\ttype\tdetail\tresidue\tprotein_length\tpct_protein_from_break\texon\tscaffold\tgenome_position\tstrand\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")
    with open(f"{B}/breaks_summary.tsv", "w") as f:
        f.write("species\tgene\ttier\tframeshifts\tstops\tfirst_break_residue\tprotein_length\tpct_protein_from_first_break\tscaffold\tfirst_break_position\tagrees_with_miniprot\tbreaks\tfirst_break_exon\tseverity\n")
        for r in summ: f.write("\t".join(map(str, r)) + "\n")
    print(f"\n{'species':28} {'gene':7} {'fs':>3} {'stop':>4} {'first break':>11} {'exon':>9} {'% from break':>12} {'severity':>9}  {'agrees':7} position")
    for r in summ: print(f"{r[0]:28} {r[1]:7} {str(r[3]):>3} {str(r[4]):>4} {str(r[5]) + '/' + str(r[6]):>11} {str(r[12]):>9} {str(r[7]):>12} {str(r[13]):>9}  {str(r[10]):7} {r[8]}:{r[9]}")
    print(f"\nwritten: {B}/breaks.tsv and breaks_summary.tsv")
