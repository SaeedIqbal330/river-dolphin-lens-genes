#!/usr/bin/env python3
"""Step 6: call every gene in every genome from the Miniprot alignments, and each genome's false-break rate.

One gene per locus: best identity x coverage; two alignments conflict only if their coding exons overlap.
MISSING: no alignment. INCOMPLETE: under 80% aligned (INCOMPLETE_SCAFFOLD_END, uncertain, if within 5 kb of a scaffold
end). DISRUPTED: 80% or more aligned, with a frameshift or premature stop. INTACT: otherwise.
Land mammals (gamma_check_species.tsv) are called for the gamma-crystallins only.
Usage: python3 call_genes.py
Output ($LENS_HOME/analysis/gene_calls/): gene_status.tsv, genome_summary.tsv, lens_matrix.tsv, candidates.tsv,
  controls_report.txt, selected_<species>.gff, selected_bg_<species>.gff
"""
import os, re, collections

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
P, A, L, O = (f"{H}/data/gene_panel", f"{H}/analysis/miniprot", f"{H}/analysis/scaffold_lengths", f"{H}/analysis/gene_calls")
COV_MIN, EDGE = 0.8, 5000
GAMMA = ["CRYGB", "CRYGC", "CRYGD", "CRYGS", "CRYGF"]
os.makedirs(O, exist_ok=True)

def read_tsv(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    return rows[0], rows[1:]

def fasta_lengths(path):
    d, n = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = 0
        elif n: d[n] += len(l)
    return d

def parse_gff(path):
    mrna, cds, exons = {}, collections.defaultdict(list), collections.defaultdict(list)
    for l in open(path):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9: continue
        if f[2] == "mRNA":
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            tgt = a.get("Target", "").split()
            if len(tgt) < 3: continue
            mrna[a["ID"]] = dict(id=a["ID"], gene=tgt[0], qs=int(tgt[1]), qe=int(tgt[2]), sc=f[0], start=int(f[3]), end=int(f[4]),
                                 strand=f[6], ident=float(a.get("Identity", 0)), fs=int(a.get("Frameshift", 0)),
                                 stop=int(a.get("StopCodon", 0)), line=l)
        elif f[2] == "CDS":
            p = re.search(r"Parent=([^;]+)", f[8])
            if p: cds[p.group(1)].append(l); exons[p.group(1)].append((int(f[3]), int(f[4])))
    return mrna, cds, exons

def assign(mrna, exons, ref_len, wanted):
    # one gene per locus: best identity x coverage wins; two alignments conflict only if their CODING EXONS overlap
    alns = []
    for m in mrna.values():
        if m["gene"] not in wanted: continue
        m["cov"] = (m["qe"] - m["qs"] + 1) / ref_len.get(m["gene"], 1)
        alns.append(m)
    alns.sort(key=lambda m: m["ident"] * min(1.0, m["cov"]), reverse=True)
    taken, chosen = collections.defaultdict(list), {}
    for m in alns:
        if m["gene"] in chosen: continue
        ex = exons.get(m["id"]) or [(m["start"], m["end"])]
        if any(b <= e2 and e >= b2 for b, e in ex for b2, e2 in taken[m["sc"]]): continue
        chosen[m["gene"]] = m; taken[m["sc"]].extend(ex)
    return chosen

def status_of(m, near_edge):
    if m is None: return "MISSING"
    if m["cov"] < COV_MIN: return "INCOMPLETE_SCAFFOLD_END" if near_edge else "INCOMPLETE"
    if m["fs"] > 0 or m["stop"] > 0: return "DISRUPTED"
    return "INTACT"

# inputs
panel = {}
for fn, kind in [("lens_panel.tsv", "lens"), ("light_panel.tsv", "light")]:
    _, rows = read_tsv(f"{P}/{fn}")
    for r in rows: panel[r[0]] = (kind, r[2])
background = [r[0] for r in read_tsv(f"{P}/background_genes.tsv")[1]]
ref_len = fasta_lengths(f"{P}/panel_proteins.faa"); ref_len.update(fasta_lengths(f"{P}/background_proteins.faa"))
main = [r[0] for r in read_tsv(f"{H}/species_selection.tsv")[1] if r[0] != "Platanista_minor"]
gamma_sp = [r[0] for r in read_tsv(f"{H}/gamma_check_species.tsv")[1]] if os.path.exists(f"{H}/gamma_check_species.tsv") else []
roles = {r[0]: (r[2], r[3]) for r in read_tsv(f"{H}/species_selection.tsv")[1]}
for s in gamma_sp: roles[s] = ("gamma_check", "terrestrial")
species = [s for s in main + gamma_sp if os.path.exists(f"{A}/{s}.gff")]
print(f"species with alignments: {len(species)} of {len(main) + len(gamma_sp)}")

# calling
rows, summary, status = [], [], {}
for sp in species:
    is_gamma = sp in gamma_sp
    wanted = set(GAMMA) if is_gamma else set(panel) | set(background)
    lens_ = {}
    if os.path.exists(f"{L}/{sp}.tsv"):
        lens_ = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{L}/{sp}.tsv")}
    mrna, cds, exons = parse_gff(f"{A}/{sp}.gff")
    chosen = assign(mrna, exons, ref_len, wanted - set(background))
    chosen.update(assign(mrna, exons, ref_len, wanted & set(background)))
    bgset = set(background)
    with open(f"{O}/selected_{sp}.gff", "w") as sel, open(f"{O}/selected_bg_{sp}.gff", "w") as selbg:
        for g, m in chosen.items():
            out = selbg if g in bgset else sel
            out.write(m["line"].replace(f"ID={m['id']}", f"ID={g}", 1))
            for c in cds[m["id"]]: out.write(c.replace(f"Parent={m['id']}", f"Parent={g}"))
    counts = collections.defaultdict(lambda: collections.Counter())
    bg_len = {"INTACT": 0, "DISRUPTED": 0}
    for g in sorted(wanted):
        m = chosen.get(g)
        near, slen = "", ""
        if m:
            slen = lens_.get(m["sc"], 0)
            near = "yes" if slen and (m["start"] <= EDGE or slen - m["end"] <= EDGE) else "no"
        st = status_of(m, near == "yes")
        kind, tier = ("background", "-") if g in set(background) else panel.get(g, ("?", "?"))
        status[(sp, g)] = st
        counts[kind][st] += 1
        if kind == "background" and st in bg_len: bg_len[st] += ref_len[g]
        rows.append([sp, g, kind, tier, st] + ([m["sc"], m["start"], m["end"], m["strand"], f"{m['ident']:.3f}", f"{m['cov']:.2f}",
                     m["fs"], m["stop"], len(cds[m["id"]]), near, slen] if m else ["-"] * 11))
    bg = counts["background"]; called = bg["INTACT"] + bg["DISRUPTED"]
    rate = bg["DISRUPTED"] / called if called else float("nan")
    per_kaa = 1000 * bg["DISRUPTED"] / max(1, bg_len["INTACT"] + bg_len["DISRUPTED"])
    summary.append([sp, roles.get(sp, ("?", "?"))[0], roles.get(sp, ("?", "?"))[1],
                    bg["INTACT"], bg["DISRUPTED"], bg["INCOMPLETE"], bg["INCOMPLETE_SCAFFOLD_END"], bg["MISSING"],
                    f"{rate:.3f}" if called else "-", f"{per_kaa:.3f}" if called else "-",
                    counts["lens"]["INTACT"], counts["lens"]["DISRUPTED"], counts["lens"]["INCOMPLETE"] + counts["lens"]["INCOMPLETE_SCAFFOLD_END"], counts["lens"]["MISSING"],
                    counts["light"]["INTACT"], counts["light"]["DISRUPTED"], counts["light"]["INCOMPLETE"] + counts["light"]["INCOMPLETE_SCAFFOLD_END"], counts["light"]["MISSING"]])

head = ["species", "gene", "set", "tier", "status", "scaffold", "start", "end", "strand", "identity", "coverage", "frameshifts", "stop_codons", "exons", "near_scaffold_end", "scaffold_length"]
with open(f"{O}/gene_status.tsv", "w") as f:
    f.write("\t".join(head) + "\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
shead = ["species", "role", "habitat", "bg_intact", "bg_disrupted", "bg_incomplete", "bg_scaffold_end", "bg_missing", "false_break_rate", "false_breaks_per_1000aa",
         "lens_intact", "lens_disrupted", "lens_incomplete", "lens_missing", "light_intact", "light_disrupted", "light_incomplete", "light_missing"]
with open(f"{O}/genome_summary.tsv", "w") as f:
    f.write("\t".join(shead) + "\n")
    for r in summary: f.write("\t".join(map(str, r)) + "\n")

short = {"INTACT": "ok", "DISRUPTED": "LOSS?", "INCOMPLETE": "part", "INCOMPLETE_SCAFFOLD_END": "edge", "MISSING": "--"}
lens_genes = [g for g, (k, t) in panel.items() if k == "lens"]
with open(f"{O}/lens_matrix.tsv", "w") as f:
    f.write("gene\ttier\t" + "\t".join(species) + "\n")
    for g in lens_genes:
        f.write(f"{g}\t{panel[g][1]}\t" + "\t".join(short.get(status.get((s, g), ""), "n/a") for s in species) + "\n")
with open(f"{O}/candidates.tsv", "w") as f:
    f.write("\t".join(head) + "\n")
    for r in rows:
        if r[2] in ("lens", "light") and r[4] != "INTACT": f.write("\t".join(map(str, r)) + "\n")

# controls
toothed = [s for s in main if s not in ("Balaenoptera_musculus", "Eubalaena_glacialis", "Eschrichtius_robustus", "Hippopotamus_amphibius", "Bos_taurus")]
exp = [("Pontoporia_blainvillei", "GUCY2F", "4-bp insertion, exon 4"), ("Kogia_breviceps", "CNGA3", "1-bp deletion, exon 8"),
       ("Mesoplodon_densirostris", "GRK7", "13-bp deletion, exon 5"), ("Balaenoptera_musculus", "PDE6C", "4-bp deletion, exon 16"),
       ("Balaenoptera_musculus", "CNGA3", "1-bp deletion, exon 8"), ("Eschrichtius_robustus", "GNAT2", "2-bp deletion, exon 5"),
       ("Eschrichtius_robustus", "CNGA3", "1-bp deletion, exon 8"), ("Eubalaena_glacialis", "CNGA3", "1-bp deletion, exon 8 (polymorphic)")]
with open(f"{O}/controls_report.txt", "w") as f:
    f.write("Published cone-gene lesions (McGowen et al. 2020b, Table 1) and what this pipeline found\n")
    for sp, g, what in exp:
        f.write(f"  {sp:26} {g:7} expected: {what:34} found: {status.get((sp, g), 'n/a')}\n")
    f.write("\nOPN1SW in toothed whales (Meredith et al. 2013; Springer et al. 2016; frameshifts only are detectable here)\n")
    for sp in toothed: f.write(f"  {sp:28} {status.get((sp, 'OPN1SW'), 'n/a')}\n")
    f.write("\nHuman CRYGF is a documented pseudogene (gamma-check land mammals)\n")
    for sp in gamma_sp: f.write(f"  {sp:28} CRYGF {status.get((sp, 'CRYGF'), 'n/a')}\n")

# screen
print(f"\n{'species':28} {'false-break rate':>16} {'per 1000 aa':>11}   lens ok/loss/part/miss   light ok/loss/part/miss")
for r in summary:
    print(f"{r[0]:28} {r[8]:>16} {r[9]:>11}   {r[10]:>3}/{r[11]:>3}/{r[12]:>3}/{r[13]:>3}            {r[14]:>3}/{r[15]:>3}/{r[16]:>3}/{r[17]:>3}")
print(f"\nwritten to {O}/: gene_status.tsv, genome_summary.tsv, lens_matrix.tsv, candidates.tsv, controls_report.txt")
