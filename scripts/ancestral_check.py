#!/usr/bin/env python3
"""Step 15: false-break rates with BUSCO's ancestral background proteins, beside the orca rates (Table S5c).

The 500 ancestral proteins are mapped with Miniprot and called with the rules of call_genes.py (functions copied unchanged).
Usage: THREADS=6 python3 -u ancestral_check.py [species ...]
Output: analysis/gene_calls/ancestral_vs_orca_background.tsv; alignments in analysis/miniprot_ancestral/ (reused on reruns)
"""
import os, re, sys, glob, subprocess, collections

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
P, G, M = f"{H}/data/gene_panel", f"{H}/analysis/gene_calls", f"{H}/analysis/miniprot_ancestral"
THREADS, MINIPROT = os.environ.get("THREADS", "6"), os.environ.get("MINIPROT", "miniprot")
COV_MIN = 0.8
os.makedirs(M, exist_ok=True)

# copied unchanged from call_genes.py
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
# end of the copied code

def call(sp, ref_len, genes):
    gff = f"{M}/{sp}.gff"
    if not (os.path.exists(gff) and os.path.getsize(gff) > 0):
        genome = glob.glob(f"{H}/data/genomes/{sp}/*.fna.gz")
        if not genome: return None
        with open(gff + ".tmp", "w") as out, open(f"{M}/{sp}.log", "w") as log:
            subprocess.run([MINIPROT, "-t", THREADS, "--gff", genome[0], f"{P}/background_proteins.ancestral.faa"], stdout=out, stderr=log, check=True)
        os.replace(gff + ".tmp", gff)
    mrna, _, exons = parse_gff(gff)
    chosen = assign(mrna, exons, ref_len, set(genes))
    n = collections.Counter(); aa = 0
    for g in genes:
        m = chosen.get(g)
        if m is None: n["MISSING"] += 1; continue
        if m["cov"] < COV_MIN: n["INCOMPLETE"] += 1; continue
        st = "DISRUPTED" if (m["fs"] > 0 or m["stop"] > 0) else "INTACT"
        n[st] += 1; aa += ref_len[g]
    called = n["INTACT"] + n["DISRUPTED"]
    return n, (n["DISRUPTED"] / called if called else float("nan")), 1000 * n["DISRUPTED"] / max(1, aa)

if __name__ == "__main__":
    ref_len = fasta_lengths(f"{P}/background_proteins.ancestral.faa")
    genes = [r[0] for r in read_tsv(f"{P}/background_genes.ancestral.tsv")[1] if r[0] in ref_len]
    _, summ = read_tsv(f"{G}/genome_summary.tsv")
    final = {r[0]: r for r in summ if r[8] not in ("-", "")}
    species = sys.argv[1:] or list(final)
    print(f"{len(genes)} ancestral background proteins; {len(species)} genomes", flush=True)
    rows = []
    for sp in species:
        res = call(sp, ref_len, genes)
        if res is None: print(f"  {sp}: no genome found", flush=True); continue
        n, rate, kaa = res
        f = final.get(sp)
        rows.append([sp, n["INTACT"], n["DISRUPTED"], n["INCOMPLETE"], n["MISSING"], f"{rate:.3f}", f"{kaa:.3f}",
                     f[3] if f else "", f[4] if f else "", f[8] if f else "", f[9] if f else ""])
        print(f"  {sp:30} ancestral: {100*rate:5.1f}% disrupted ({kaa:.3f}/1000 aa)   orca: {100*float(f[8]) if f else float('nan'):5.1f}%", flush=True)
    head = ["species", "ancestral_intact", "ancestral_disrupted", "ancestral_incomplete", "ancestral_missing", "ancestral_share_disrupted",
            "ancestral_per_1000aa", "orca_intact", "orca_disrupted", "orca_share_disrupted", "orca_per_1000aa"]
    with open(f"{G}/ancestral_vs_orca_background.tsv", "w") as o:
        o.write("\t".join(head) + "\n")
        for r in rows: o.write("\t".join(map(str, r)) + "\n")
    print(f"\nwritten: {G}/ancestral_vs_orca_background.tsv")
