#!/usr/bin/env python3
"""Step 16: cut each chosen gene's coding sequence from every genome (exons joined in order, reverse strand
reverse-complemented, frameshifts and stops kept).

Usage: python3 extract_cds.py [species ...]       (default: every species in species_selection.tsv except P. minor)
Input: analysis/gene_calls/selected_<species>.gff, selected_bg_<species>.gff
Output ($LENS_HOME/analysis/cds/): <species>.fna, by_gene/<gene>.fna (one sequence per species)
"""
import os, re, sys, gzip, collections

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
C, O = f"{H}/analysis/gene_calls", f"{H}/analysis/cds"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def read_exons(sp):
    ex, strand = collections.defaultdict(list), {}
    for fn in (f"{C}/selected_{sp}.gff", f"{C}/selected_bg_{sp}.gff"):
        if not os.path.exists(fn): continue
        for l in open(fn):
            f = l.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS": continue
            g = re.search(r"Parent=([^;]+)", f[8]).group(1)
            ex[g].append((f[0], int(f[3]), int(f[4]))); strand[g] = f[6]
    return ex, strand

def extract(sp):
    ex, strand = read_exons(sp)
    if not ex: print(f"== {sp}: no selected alignments found, skipped"); return {}
    need = collections.defaultdict(list)
    for g, segs in ex.items():
        for sc, a, b in segs: need[sc].append((g, a, b))
    gz = [x for x in os.listdir(f"{H}/data/genomes/{sp}") if x.endswith(".fna.gz")][0]
    pieces = collections.defaultdict(dict)
    def harvest(name, buf):
        if name in need:
            s = "".join(buf)
            for g, a, b in need[name]: pieces[g][(name, a)] = s[a - 1:b]
    name, buf = None, []
    with gzip.open(f"{H}/data/genomes/{sp}/{gz}", "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                harvest(name, buf); name = line[1:].split()[0]; buf = []
            elif name in need: buf.append(line.strip())
        harvest(name, buf)
    seqs = {}
    for g, segs in ex.items():
        parts = [pieces[g][(sc, a)] for sc, a, b in sorted(segs, key=lambda x: x[1])]
        s = "".join(parts).upper()
        seqs[g] = s.translate(COMP)[::-1] if strand[g] == "-" else s
    return seqs

if __name__ == "__main__":
    os.makedirs(f"{O}/by_gene", exist_ok=True)
    rows = [l.rstrip("\n").split("\t") for l in open(f"{H}/species_selection.tsv")][1:]
    sps = sys.argv[1:] or [r[0] for r in rows if r[0] != "Platanista_minor"]
    for sp in sps:
        seqs = extract(sp)
        if not seqs: continue
        with open(f"{O}/{sp}.fna", "w") as f:
            for g in sorted(seqs): f.write(f">{g}\n{seqs[g]}\n")
        nonmult = sum(len(s) % 3 != 0 for s in seqs.values())
        print(f"== {sp}: {len(seqs)} genes extracted ({nonmult} with a length not a multiple of 3, i.e. frameshifted)", flush=True)
    bygene = collections.defaultdict(dict)
    for sp in [r[0] for r in rows if r[0] != "Platanista_minor"]:
        fn = f"{O}/{sp}.fna"
        if not os.path.exists(fn): continue
        g = None
        for l in open(fn):
            l = l.strip()
            if l.startswith(">"): g = l[1:]
            elif g: bygene[g][sp] = l
    for g, d in bygene.items():
        with open(f"{O}/by_gene/{g}.fna", "w") as f:
            for sp, s in d.items(): f.write(f">{sp}\n{s}\n")
    counts = collections.Counter(len(d) for d in bygene.values())
    print(f"\nper-gene files: {len(bygene)} genes in {O}/by_gene/; species per gene: " +
          ", ".join(f"{n} species: {k} genes" for n, k in sorted(counts.items(), reverse=True)))
