#!/usr/bin/env python3
"""Step 16: one tree per gene on the fixed species-tree topology; IQ-TREE estimates only the branch lengths (GTR+G4, -te).

Alignments are cleaned (characters other than ACGTN to gaps; sequences under 20 bases dropped); --keep-ident keeps
identical sequences in place; each tree's branching order is checked against the trimmed species tree (else FAILED).
Usage: python3 gene_trees.py [gene ...]     JOBS=6; IQTREE=<path to iqtree3>; DATA=NT (default, used) or AA (dropped)
Input: analysis/aln/<gene>.clean_NT.fasta, data/species_tree.nwk
Output: analysis/trees_nt/<gene>.treefile, all_gene_trees.tsv (for RERconverge); finished genes are skipped on reruns
"""
import os, re, io, sys, glob, subprocess, concurrent.futures
from Bio import Phylo

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
DATA = os.environ.get("DATA", "NT").upper()                          # NT = DNA (codon) alignments (used); AA = protein alignments
A = f"{H}/analysis/aln"
T = f"{H}/analysis/trees" if DATA == "AA" else f"{H}/analysis/trees_nt"
IQ = os.environ.get("IQTREE", os.path.expanduser("~/miniforge3/envs/phylo/bin/iqtree3"))
SPTREE = os.environ.get("SPECIES_TREE", f"{H}/data/species_tree.nwk")
JOBS, MINRES = int(os.environ.get("JOBS", "6")), 20
MODEL = os.environ.get("MODEL", "LG+G4" if DATA == "AA" else "GTR+G4")
OK = set("ACDEFGHIKLMNPQRSTVWYX-") if DATA == "AA" else set("ACGTN-")
SUFFIX, SEQTYPE, MISSING = (".clean_AA.fasta", "AA", "-X") if DATA == "AA" else (".clean_NT.fasta", "DNA", "-N")

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}

def pruned_tree(keep, out):
    t = Phylo.read(SPTREE, "newick")
    for tip in list(t.get_terminals()):
        if tip.name not in keep: t.prune(tip)
    Phylo.write(t, out, "newick")
    s = re.sub(r":[0-9.eE+-]+", "", open(out).read().strip())           # topology only
    open(out, "w").write(s + ("\n" if s.endswith(";") else ";\n"))

def splits(tree):
    tips = frozenset(x.name for x in tree.get_terminals()); out = set()
    for c in tree.find_clades():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(tips) - 1: out.add(min(s, tips - s, key=lambda z: sorted(z)))
    return out

def one(g):
    out = f"{T}/{g}"
    if os.path.exists(out + ".treefile"): return g, "SKIP"
    seqs = {s: "".join(c if c in OK else "-" for c in q.upper()) for s, q in read_fa(f"{A}/{g}{SUFFIX}").items()}
    seqs = {s: q for s, q in seqs.items() if sum(c not in MISSING for c in q) >= MINRES}
    if len(seqs) < 4: return g, f"SKIPPED: only {len(seqs)} usable sequences"
    with open(out + ".aa.fasta", "w") as f:
        for s, q in seqs.items(): f.write(f">{s}\n{q}\n")
    pruned_tree(set(seqs), out + ".species.nwk")
    r = subprocess.run([IQ, "-s", out + ".aa.fasta", "-st", SEQTYPE, "-m", MODEL, "-te", out + ".species.nwk", "-nt", "1",
                        "--prefix", out, "-redo", "-quiet", "--keep-ident"], capture_output=True, text=True)
    if not os.path.exists(out + ".treefile"): return g, "FAILED: " + (r.stderr or r.stdout).strip()[-300:]
    got = splits(Phylo.read(out + ".treefile", "newick")); want = splits(Phylo.read(out + ".species.nwk", "newick"))
    if got != want:
        os.rename(out + ".treefile", out + ".treefile.wrong_topology")
        return g, "FAILED: branching order differs from the species tree"
    return g, "OK"

if __name__ == "__main__":
    if not os.path.exists(IQ): sys.exit(f"IQ-TREE not found at {IQ}; set IQTREE=/path/to/iqtree3")
    if not os.path.exists(SPTREE): sys.exit(f"species tree not found: {SPTREE}")
    os.makedirs(T, exist_ok=True)
    genes = sorted(os.path.basename(p)[:-len(SUFFIX)] for p in glob.glob(f"{A}/*{SUFFIX}"))
    genes = [g for g in genes if not sys.argv[1:] or g in sys.argv[1:]]
    print(f"gene trees ({DATA}) for {len(genes)} genes, {JOBS} at a time, model {MODEL}, output {T}", flush=True)
    res = {}
    with concurrent.futures.ThreadPoolExecutor(JOBS) as ex:
        for k, (g, st) in enumerate(ex.map(one, genes), 1):
            res[g] = st
            if not st.startswith(("OK", "SKIP")) or k % 50 == 0: print(f"  [{k}/{len(genes)}] {g}: {st}", flush=True)
    done = sorted(g for g in res if os.path.exists(f"{T}/{g}.treefile"))
    with open(f"{T}/all_gene_trees.tsv", "w") as f:
        for g in done: f.write(f"{g}\t{open(f'{T}/{g}.treefile').read().strip()}\n")
    bad = [g for g, s in res.items() if not s.startswith(("OK", "SKIP"))]
    print(f"== done: {len(done)} gene trees in {T}/all_gene_trees.tsv; problems: {len(bad)}" + (f" ({', '.join(bad[:10])})" if bad else ""))
