#!/usr/bin/env python3
"""Step 4b: the final 500 background genes, with real orca RefSeq proteins as references.

Same eligibility rules as Step 4a. Each orca locus is matched to the orca annotation, and the isoform closest to BUSCO's
protein length is kept if 50-4,000 aa and within 25% of that length. The Step 4a files are kept as *.ancestral.*.
Usage: python3 select_background_orca.py        N_BG=<number of genes> (default 500)
Input: busco_summaries/, the BUSCO gene set, data/orca_annotation/ (genomic.gff, protein.faa)
Output: $LENS_HOME/data/gene_panel/background_genes.tsv, background_proteins.faa
"""
import os, sys, glob, random, statistics, collections, bisect, shutil

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
SUM, OUT = f"{H}/busco_summaries", f"{H}/data/gene_panel"
LIN = f"{H}/busco_downloads/lineages/cetartiodactyla_odb10"
ANN = f"{H}/data/orca_annotation"
N, SEED, MIN_AA, MAX_AA, LEN_TOL, BIN = int(os.environ.get("N_BG", 500)), 20261026, 50, 4000, 0.25, 50000

def find(name):
    hits = glob.glob(f"{ANN}/**/{name}", recursive=True)
    if not hits: sys.exit(f"MISSING: {name} under {ANN}\nsee the download command in the instructions")
    return hits[0]

# 0. expected protein length of each BUSCO gene = length of its protein in the BUSCO gene set (always in amino acids)
if not os.path.exists(f"{LIN}/ancestral"): sys.exit(f"MISSING: {LIN}/ancestral")
exp_len, name = {}, None
for line in open(f"{LIN}/ancestral"):
    line = line.strip()
    if line.startswith(">"): name = line[1:].split()[0]; exp_len[name] = 0
    elif name: exp_len[name] += len(line)

# 1. genomes that passed QC, and genes complete and single-copy in all of them
species = [l.split("\t")[0] for i, l in enumerate(open(f"{SUM}/genome_qc.tsv")) if i and l.rstrip("\n").split("\t")[6:7] == ["OK"]]
complete_in, orca_row = {}, {}
for sp in species:
    status = {}
    for line in open(f"{SUM}/{sp}_full_table.tsv"):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 2: continue
        bid, st = f[0], f[1]
        if bid in status and status[bid] != st: status[bid] = "Duplicated"
        else: status.setdefault(bid, st)
        if sp == "Orcinus_orca" and st == "Complete" and len(f) >= 5 and bid in exp_len: orca_row[bid] = (f[2], int(f[3]), int(f[4]), exp_len[bid])
    for bid, st in status.items():
        if st == "Complete": complete_in[bid] = complete_in.get(bid, 0) + 1
eligible = sorted(b for b, n in complete_in.items() if n == len(species) and b in orca_row)
print(f"genomes used: {len(species)}; BUSCO genes complete and single-copy in all, with an orca locus: {len(eligible)}")

# 2. orca annotation: proteins and CDS intervals
prot, name, skipped = {}, None, 0
for line in open(find("protein.faa")):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]
        if "LOW QUALITY" in line.upper() or "PARTIAL" in line.upper():   # same rule as the panel references
            name = None; skipped += 1; continue
        prot[name] = []
    elif name: prot[name].append(line)
prot = {k: "".join(v) for k, v in prot.items()}
bins = collections.defaultdict(list)
for line in open(find("genomic.gff")):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS": continue
    pid = next((kv[11:] for kv in f[8].split(";") if kv.startswith("protein_id=")), None)
    if not pid or pid not in prot: continue
    s, e = int(f[3]), int(f[4])
    for b in range(s // BIN, e // BIN + 1): bins[(f[0], b)].append((s, e, pid))
print(f"orca proteins: {len(prot)} (skipped {skipped} marked LOW QUALITY or partial, as for the panel references)")

# 3. match each BUSCO gene to an orca protein
pool, rows = [], {}
for bid in eligible:
    sc, gs, ge, blen = orca_row[bid]
    ov = collections.Counter(); seen = set()
    for b in range(gs // BIN, ge // BIN + 1):
        for s, e, pid in bins.get((sc, b), []):
            if (s, e, pid) in seen: continue
            seen.add((s, e, pid))
            o = min(ge, e) - max(gs, s) + 1
            if o > 0: ov[pid] += o
    if not ov: continue
    top = max(ov.values())
    cands = [p for p, o in ov.items() if o >= 0.9 * top]
    best = sorted(cands, key=lambda p: (abs(len(prot[p]) - blen), -len(prot[p]), p))[0]
    L = len(prot[best])
    if MIN_AA <= L <= MAX_AA and abs(L - blen) <= LEN_TOL * blen:
        pool.append(bid); rows[bid] = (best, L)
print(f"matched to an orca protein of {MIN_AA}-{MAX_AA} aa within {int(LEN_TOL*100)}% of the BUSCO protein's length: {len(pool)}")
if len(pool) < N: sys.exit(f"only {len(pool)} genes available; lower N_BG or relax the rules")

# 4. random choice with a fixed seed; keep the old files
for fn in ("background_genes.tsv", "background_proteins.faa"):
    if os.path.exists(f"{OUT}/{fn}") and not os.path.exists(f"{OUT}/{fn.replace('.', '.ancestral.', 1)}"):
        shutil.copy(f"{OUT}/{fn}", f"{OUT}/{fn.replace('.', '.ancestral.', 1)}")
chosen = sorted(random.Random(SEED).sample(pool, N))
with open(f"{OUT}/background_genes.tsv", "w") as o:
    o.write("busco_id\torca_protein\tlength_aa\n")
    for b in chosen: o.write(f"{b}\t{rows[b][0]}\t{rows[b][1]}\n")
with open(f"{OUT}/background_proteins.faa", "w") as o:
    for b in chosen: o.write(f">{b}\n{prot[rows[b][0]]}\n")
lens = [rows[b][1] for b in chosen]
print(f"chosen: {N} genes (seed {SEED}); length min {min(lens)}, median {int(statistics.median(lens))}, max {max(lens)} aa")
print(f"written: {OUT}/background_genes.tsv and background_proteins.faa (previous versions kept as *.ancestral.*)")
