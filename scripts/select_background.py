#!/usr/bin/env python3
"""Step 4a: first background set, with BUSCO's ancestral proteins (compared with the orca set in Step 15).

500 BUSCO genes complete and single-copy in every QC-passed genome, 50-4,000 aa, drawn with a fixed seed.
BUSCO's stop-codon flag is not used as a filter.
Usage: python3 select_background.py
Output: $LENS_HOME/data/gene_panel/background_genes.tsv, background_proteins.faa
"""
import os, sys, random, statistics

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
SUM = f"{H}/busco_summaries"
LIN = f"{H}/busco_downloads/lineages/cetartiodactyla_odb10"
OUT = f"{H}/data/gene_panel"
N, SEED, MIN_AA, MAX_AA = int(os.environ.get("N_BG", 500)), 20261026, 50, 4000
os.makedirs(OUT, exist_ok=True)

# 1. genomes that passed QC
species = []
for i, line in enumerate(open(f"{SUM}/genome_qc.tsv")):
    f = line.rstrip("\n").split("\t")
    if i and len(f) >= 7 and f[6] == "OK":
        species.append(f[0])
print(f"genomes used: {len(species)}")

# 2. BUSCO status per genome
complete_in = {}
first_header = None
for sp in species:
    path = f"{SUM}/{sp}_full_table.tsv"
    if not os.path.exists(path):
        sys.exit(f"MISSING: {path} - check the file name in busco_summaries/")
    status = {}
    for line in open(path):
        if line.startswith("#"):
            if "Busco id" in line and first_header is None: first_header = line.strip()
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 2: continue
        bid, st = f[0], f[1]
        if bid in status and status[bid] != st: status[bid] = "Duplicated"
        else: status.setdefault(bid, st)
    for bid, st in status.items():
        if st == "Complete": complete_in[bid] = complete_in.get(bid, 0) + 1
print("full_table header:", first_header)
eligible = sorted(b for b, n in complete_in.items() if n == len(species))
print(f"BUSCO genes complete and single-copy in all {len(species)} genomes: {len(eligible)}")

# 3. protein sequences and lengths from the BUSCO gene set
fa = f"{LIN}/ancestral"
if not os.path.exists(fa):
    sys.exit(f"MISSING: {fa}\nlist the folder with:  ls {LIN}")
seqs, name = {}, None
for line in open(fa):
    line = line.strip()
    if line.startswith(">"): name = line[1:].split()[0]; seqs[name] = []
    elif name: seqs[name].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}
desc = {}
links = f"{LIN}/links_to_ODB10.txt"
if os.path.exists(links):
    for line in open(links):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2: desc[f[0]] = f[1]

pool = [b for b in eligible if b in seqs and MIN_AA <= len(seqs[b]) <= MAX_AA]
print(f"with a protein of {MIN_AA}-{MAX_AA} aa: {len(pool)}")
if len(pool) < N: sys.exit(f"only {len(pool)} genes available; lower N or relax the rules")

# 4. random choice with a fixed seed
chosen = sorted(random.Random(SEED).sample(pool, N))
lens = [len(seqs[b]) for b in chosen]
with open(f"{OUT}/background_genes.tsv", "w") as out:
    out.write("busco_id\tlength_aa\tdescription\n")
    for b in chosen: out.write(f"{b}\t{len(seqs[b])}\t{desc.get(b, '')}\n")
with open(f"{OUT}/background_proteins.faa", "w") as out:
    for b in chosen: out.write(f">{b}\n{seqs[b]}\n")
print(f"chosen: {len(chosen)} genes (seed {SEED})")
print(f"protein length: min {min(lens)}, median {int(statistics.median(lens))}, max {max(lens)} aa")
print(f"written: {OUT}/background_genes.tsv and background_proteins.faa")
