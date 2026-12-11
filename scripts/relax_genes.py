#!/usr/bin/env python3
"""Step 18: HyPhy RELAX (Minimal models) for every gene, with the test species' terminal branch as {Test}.

K < 1: selection relaxed on the test branch; K > 1: intensified. Gene sets are compared with the 500 background genes by
the number significantly relaxed (K < 1, p < 0.05; one-sided Fisher test) and by the shift in branch-set dN/dS (MG94),
the direct signal for pseudogenes.
Usage: python3 relax_genes.py [gene ...]     TEST=Platanista_gangetica, TAG=platanista, JOBS=6 (defaults); HYPHY=<path>
Output: analysis/relax_<TAG>/<gene>.json, relax_results.tsv, relax_sets.tsv, relax_dnds_sets.tsv; finished genes are skipped
"""
import os, re, sys, json, glob, math, random, subprocess, concurrent.futures
from Bio import Phylo

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
A, P = f"{H}/analysis/aln", f"{H}/data/gene_panel"
TEST = [s for s in os.environ.get("TEST", "Platanista_gangetica").split(",") if s]
TAG = os.environ.get("TAG", "platanista")
O = f"{H}/analysis/relax_{TAG}"
HYPHY = os.environ.get("HYPHY", "hyphy")
JOBS = int(os.environ.get("JOBS", "6"))
SPTREE = os.environ.get("SPECIES_TREE", f"{H}/data/species_tree.nwk")

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l)
    return {k: "".join(v).upper() for k, v in d.items()}

def labelled_tree(keep):
    t = Phylo.read(SPTREE, "newick")
    for tip in list(t.get_terminals()):
        if tip.name not in keep: t.prune(tip)
    s = re.sub(r":[0-9.eE+-]+", "", t.format("newick").strip())
    for sp in TEST:
        s = re.sub(rf"(?<![A-Za-z0-9_]){re.escape(sp)}(?![A-Za-z0-9_])", sp + "{Test}", s)
    return s

def one(g):
    js = f"{O}/{g}.json"
    if os.path.exists(js) and os.path.getsize(js) > 0: return g
    seqs = {s: "".join(c if c in "ACGT-" else "N" for c in q) for s, q in read_fa(f"{A}/{g}.clean_NT.fasta").items()}
    seqs = {s: q for s, q in seqs.items() if sum(c in "ACGT" for c in q) >= 90}
    if not any(s in seqs for s in TEST) or len(seqs) < 5:
        json.dump({"skipped": "no test species or too few sequences"}, open(js, "w")); return g
    with open(f"{O}/{g}.fasta", "w") as f:
        for s, q in seqs.items(): f.write(f">{s}\n{q}\n")
    open(f"{O}/{g}.nwk", "w").write(labelled_tree(set(seqs)) + "\n")
    with open(f"{O}/{g}.log", "w") as log:
        subprocess.run([HYPHY, "CPU=1", "ENV=TOLERATE_NUMERICAL_ERRORS=1;", "relax", "--alignment", f"{O}/{g}.fasta", "--tree", f"{O}/{g}.nwk",
                        "--test", "Test", "--reference", "Unlabeled branches", "--models", "Minimal", "--output", js],
                       stdout=log, stderr=subprocess.STDOUT)
    return g

def result(g):
    """K and p of the RELAX test, plus the simple branch-set dN/dS (one for the test branches, one for the reference)."""
    try: j = json.load(open(f"{O}/{g}.json"))
    except Exception: return None, None, None, None, "FAILED (no readable output; see log)"
    if "skipped" in j: return None, None, None, None, "skipped: " + j["skipped"]
    tr = j.get("test results", {})
    k, p = tr.get("relaxation or intensification parameter"), tr.get("p-value")
    rd = j.get("fits", {}).get("MG94xREV with separate rates for branch sets", {}).get("Rate Distributions", {})
    try:
        wt = rd["non-synonymous/synonymous rate ratio for *Test*"][0][0]
        wr = rd["non-synonymous/synonymous rate ratio for *Reference*"][0][0]
    except (KeyError, IndexError, TypeError): wt = wr = None
    return k, p, wt, wr, "OK" if k is not None and p is not None else "FAILED (no test result)"

def auc(x, y):
    if len(x) < 1 or len(y) < 1: return float("nan")
    return sum((a > b) + 0.5 * (a == b) for a in x for b in y) / (len(x) * len(y))

def fisher_greater(a, b, c, d):
    """One-sided Fisher exact p for the set (a relaxed of a+b) having more relaxed genes than the background (c of c+d)."""
    n1, n2, k = a + b, c + d, a + c
    tot = math.comb(n1 + n2, k)
    return sum(math.comb(n1, x) * math.comb(n2, k - x) for x in range(a, min(n1, k) + 1)) / tot

if __name__ == "__main__":
    os.makedirs(O, exist_ok=True)
    genes = sorted(os.path.basename(p)[:-len(".clean_NT.fasta")] for p in glob.glob(f"{A}/*.clean_NT.fasta"))
    genes = [g for g in genes if not sys.argv[1:] or g in sys.argv[1:]]
    print(f"RELAX for {len(genes)} genes; test branches: {', '.join(TEST)}; output {O}; {JOBS} at a time", flush=True)
    with concurrent.futures.ThreadPoolExecutor(JOBS) as ex:
        for k, g in enumerate(ex.map(one, genes), 1):
            if k % 25 == 0: print(f"  [{k}/{len(genes)}]", flush=True)
    rows = [l.rstrip("\n").split("\t") for l in open(f"{P}/lens_panel.tsv")][1:]
    lrows = [l.rstrip("\n").split("\t") for l in open(f"{P}/light_panel.tsv")][1:]
    bg = {l.split("\t")[0] for l in list(open(f"{P}/background_genes.tsv"))[1:]}
    sets = {"lens_core": {r[0] for r in rows if r[2] == "core"}, "lens_gamma": {r[0] for r in rows if "gamma" in r[2]},
            "lens_all": {r[0] for r in rows if r[2] != "control"}, "light_rod": {r[0] for r in lrows if r[2].startswith("retention")},
            "light_cone_ctl": {r[0] for r in lrows if "control" in r[2]}}
    res = {g: result(g) for g in genes}
    with open(f"{O}/relax_results.tsv", "w") as f:
        f.write("gene\tset\tK\tp_value\tverdict\tdNdS_test\tdNdS_reference\tdNdS_ratio_test_vs_reference\tstatus\n")
        for g, (k, p, wt, wr, st) in res.items():
            s = ",".join(n for n, v in sets.items() if g in v) or ("background" if g in bg else "other")
            v = "-" if k is None else ("RELAXED" if p < 0.05 and k < 1 else "INTENSIFIED" if p < 0.05 and k > 1 else "no change")
            ratio = (wt + 0.001) / (wr + 0.001) if wt is not None and wr is not None else None
            fmt = lambda x: "NA" if x is None else f"{x:.4g}"
            f.write(f"{g}\t{s}\t{fmt(k)}\t{fmt(p)}\t{v}\t{fmt(wt)}\t{fmt(wr)}\t{fmt(ratio)}\t{st}\n")
    ok = {g: (v[0], v[1]) for g, v in res.items() if v[4] == "OK"}
    ratio = {g: math.log((v[2] + 0.001) / (v[3] + 0.001)) for g, v in res.items() if v[4] == "OK" and v[2] is not None and v[3] is not None}
    rel = lambda gs: sum(1 for g in gs if g in ok and ok[g][1] < 0.05 and ok[g][0] < 1)
    tested = lambda gs: sum(1 for g in gs if g in ok)
    bgt, bgr = tested(bg), rel(bg)
    with open(f"{O}/relax_sets.tsv", "w") as f:
        f.write("set\tgenes_tested\trelaxed\tpercent_relaxed\tbackground_tested\tbackground_relaxed\tbackground_percent\tfisher_p_greater\n")
        print(f"\n{'set':15} {'tested':>6} {'relaxed':>8} {'%':>6}   background: {bgr}/{bgt} relaxed ({100 * bgr / max(1, bgt):.1f}%)")
        for n, gs in sets.items():
            t, r = tested(gs), rel(gs)
            fp = fisher_greater(r, t - r, bgr, bgt - bgr) if t else float("nan")
            f.write(f"{n}\t{t}\t{r}\t{100 * r / max(1, t):.1f}\t{bgt}\t{bgr}\t{100 * bgr / max(1, bgt):.1f}\t{fp:.3g}\n")
            print(f"{n:15} {t:>6} {r:>8} {100 * r / max(1, t):>5.1f}%   Fisher p (more relaxed than background) = {fp:.3g}")
    # dN/dS shift: AUC of log(test/reference dN/dS), set vs background genes; p from 10,000 gene-label permutations
    rng = random.Random(20261102); bgr_ = [ratio[g] for g in bg if g in ratio]
    with open(f"{O}/relax_dnds_sets.tsv", "w") as f:
        f.write("set\tgenes\tmedian_ratio_set\tmedian_ratio_background\tAUC\tpermutation_p_greater\n")
        print(f"\ndN/dS on the test branches relative to the reference (ratio > 1 = higher dN/dS on the test branches):")
        print(f"{'set':15} {'genes':>5} {'median ratio':>13} {'background':>11} {'AUC':>6} {'permutation p':>14}")
        for n, gs in sets.items():
            x = [ratio[g] for g in gs if g in ratio]
            if len(x) < 2 or len(bgr_) < 2: continue
            a = auc(x, bgr_); pool = x + bgr_; hits = 0
            for _ in range(10000):
                rng.shuffle(pool)
                if auc(pool[:len(x)], pool[len(x):]) >= a: hits += 1
            pp = (1 + hits) / 10001
            mx, mb = math.exp(sorted(x)[len(x) // 2]), math.exp(sorted(bgr_)[len(bgr_) // 2])
            f.write(f"{n}\t{len(x)}\t{mx:.3g}\t{mb:.3g}\t{a:.3f}\t{pp:.3g}\n")
            print(f"{n:15} {len(x):>5} {mx:>13.3g} {mb:>11.3g} {a:>6.3f} {pp:>14.3g}")
    bad = [g for g, v in res.items() if v[4].startswith("FAILED")]
    print(f"\n== done: {len(ok)} genes with results; failed: {len(bad)}" + (f" ({', '.join(bad[:10])})" if bad else ""))
    print(f"written: {O}/relax_results.tsv, relax_sets.tsv and relax_dnds_sets.tsv")
