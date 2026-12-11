#!/usr/bin/env python3
"""Step 19: date the release from constraint on the Platanista branch (Meredith et al. 2009) with codeml branch models.

Models: M0 (one dN/dS), two-ratio (w0 elsewhere, w1 on the Platanista branch; SEs from a separate getSE run), and w1 = 1.
Fraction of the branch spent neutral f = (w1 - w0) / (1 - w0); time = f x branch age (BRANCH_MA, default 26,34 Ma).
LRTs: two-ratio vs M0, and two-ratio vs w1 = 1.
Usage: python3 date_losses.py [gene ...]      (default: the lens genes lost or relaxed in Platanista, and CNGB1)
  JOBS=6; CODEML=<path> (default ~/miniforge3/envs/phylo/bin/codeml)
Output: analysis/dating/<gene>/ (codeml runs), dating.tsv; fitted models are reused on reruns
"""
import os, re, sys, math, subprocess, concurrent.futures
from Bio import Phylo

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
A, O = f"{H}/analysis/aln", f"{H}/analysis/dating"
SPTREE = os.environ.get("SPECIES_TREE", f"{H}/data/species_tree.nwk")
CODEML = os.environ.get("CODEML", os.path.expanduser("~/miniforge3/envs/phylo/bin/codeml"))
FG = os.environ.get("FOREGROUND", "Platanista_gangetica")
T_LO, T_HI = (float(x) for x in os.environ.get("BRANCH_MA", "26,34").split(","))
DEFAULT = "LGSN BFSP2 CRYBB2 LIM2 CRYBA1 CRYBA2 CRYAA CRYBB1 BFSP1 GJA3 CNGB1".split()   # CRYGF excluded: gamma genes were named by best match in the main alignments, so other species may carry a different gamma paralog

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l)
    return {k: "".join(v).upper() for k, v in d.items()}

def unrooted_labelled_tree(keep):
    t = Phylo.read(SPTREE, "newick")
    for tip in list(t.get_terminals()):
        if tip.name not in keep: t.prune(tip)
    r = t.root
    if len(r.clades) == 2:                                   # make the root a trifurcation (codeml wants unrooted trees)
        inner = [c for c in r.clades if not c.is_terminal()]
        if inner:
            c = inner[0]; other = [x for x in r.clades if x is not c]
            r.clades = other + c.clades
    s = re.sub(r":[0-9.eE+-]+", "", t.format("newick").strip())
    return re.sub(rf"(?<![A-Za-z0-9_]){re.escape(FG)}(?![A-Za-z0-9_])", FG + " #1", s)

def ctl(d, name, model, fix_omega, omega, se):
    open(f"{d}/{name}.ctl", "w").write(f"""seqfile = aln.phy
treefile = tree.nwk
outfile = {name}.out
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
clock = 0
model = {model}
NSsites = 0
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = {fix_omega}
omega = {omega}
cleandata = 0
getSE = {se}
RateAncestor = 0
Small_Diff = .5e-6
method = 0
""")

def run(d, name):
    """Run one codeml model; a COMPLETE earlier output (ending with codeml's 'Time used' line) is reused, so stopped runs can
    resume. A cut-off output (e.g. codeml stopped while computing standard errors) is not reused: the model is fitted again."""
    out = f"{d}/{name}.out"
    if not (os.path.exists(out) and "Time used" in open(out).read()):
        subprocess.run([CODEML, f"{name}.ctl"], cwd=d, stdout=open(f"{d}/{name}.log", "w"), stderr=subprocess.STDOUT)
    txt = open(out).read() if os.path.exists(out) else ""
    m = re.search(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\):\s*(-?\d+\.\d+)", txt)
    return txt, (float(m.group(2)) if m else None)

def chi2_1df(x): return math.erfc(math.sqrt(max(x, 0) / 2)) if x is not None else float("nan")

def one(g):
    d = f"{O}/{g}"; os.makedirs(d, exist_ok=True)
    seqs = {s: "".join(c if c in "ACGT-" else "N" for c in q) for s, q in read_fa(f"{A}/{g}.clean_NT.fasta").items()}
    seqs = {s: q for s, q in seqs.items() if sum(c in "ACGT" for c in q) >= 90}
    if FG not in seqs: return dict(gene=g, note=f"{FG} absent")
    L = len(next(iter(seqs.values())))
    with open(f"{d}/aln.phy", "w") as f:
        f.write(f" {len(seqs)} {L}\n")
        for s, q in seqs.items(): f.write(f"{s}  {q}\n")
    open(f"{d}/tree.nwk", "w").write(f" {len(seqs)} 1\n{unrooted_labelled_tree(set(seqs))}\n")
    # estimates first; standard errors in a separate run, which can fail on zero-length branches (interval then NA)
    ctl(d, "m0", 0, 0, 0.5, 0); ctl(d, "two_ratio", 2, 0, 0.5, 0); ctl(d, "two_ratio_se", 2, 0, 0.5, 1); ctl(d, "w1_fixed_1", 2, 1, 1, 0)
    _, l0 = run(d, "m0"); txt, l2 = run(d, "two_ratio"); _, l1 = run(d, "w1_fixed_1"); txt_se, _ = run(d, "two_ratio_se")
    m = re.search(r"w \(dN/dS\) for branches:\s+([0-9.]+)\s+([0-9.]+)", txt)
    if not m or l2 is None: return dict(gene=g, note="codeml failed; see logs in " + d)
    w0, w1 = float(m.group(1)), float(m.group(2))
    se = None
    s = re.search(r"SEs for parameters:\s*\n\s*([^\n]+)", txt_se)
    m_se = re.search(r"w \(dN/dS\) for branches:\s+([0-9.]+)\s+([0-9.]+)", txt_se)
    if s and m_se and abs(float(m_se.group(2)) - w1) < 0.05 * max(w1, 0.01):   # the SE run must have reached the same optimum
        vals = [float(x) for x in s.group(1).split()]
        if vals and vals[-1] > 0: se = vals[-1]
    f = lambda w: min(1.0, max(0.0, (w - w0) / (1 - w0))) if w0 < 1 else float("nan")
    fr = f(w1); lo = f(w1 - 1.96 * se) if se else float("nan"); hi = f(w1 + 1.96 * se) if se else float("nan")
    return dict(gene=g, w0=w0, w1=w1, se=se, f=fr, f_lo=lo, f_hi=hi,
                ma_lo=fr * T_LO, ma_hi=fr * T_HI, ma_ci_lo=lo * T_LO if se else float("nan"), ma_ci_hi=hi * T_HI if se else float("nan"),
                p_w1_ne_w0=chi2_1df(2 * (l2 - l0)) if l0 is not None else float("nan"),
                p_w1_lt_1=chi2_1df(2 * (l2 - l1)) if l1 is not None else float("nan"),
                note=("" if w1 <= 1 else "w1 > 1 (capped at f = 1); ") + ("" if se else "no SE (unstable for zero-length branches): CI not available"))

if __name__ == "__main__":
    if not os.path.exists(CODEML): sys.exit(f"codeml not found at {CODEML}; set CODEML=/path/to/codeml")
    genes = sys.argv[1:] or DEFAULT
    os.makedirs(O, exist_ok=True)
    genes = [g for g in genes if os.path.exists(f"{A}/{g}.clean_NT.fasta") or print(f"  {g}: no alignment, skipped")]
    jobs = int(os.environ.get("JOBS", "6"))
    print(f"dating {len(genes)} genes, {jobs} at a time (3 codeml models each)", flush=True)
    rows = []
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:
        for r in ex.map(one, genes): rows.append(r); print(f"  {r['gene']}: done", flush=True)
    cols = ["gene", "w0", "w1", "se", "f", "f_lo", "f_hi", "ma_lo", "ma_hi", "ma_ci_lo", "ma_ci_hi", "p_w1_ne_w0", "p_w1_lt_1", "note"]
    with open(f"{O}/dating.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows: fh.write("\t".join(f"{r[c]:.4g}" if isinstance(r.get(c), float) else str(r.get(c, "")) for c in cols) + "\n")
    print(f"\nPlatanista branch age bracket: {T_LO:g}-{T_HI:g} Ma")
    print(f"{'gene':7} {'w0':>6} {'w1':>6} {'SE':>6}  {'fraction neutral (95% CI)':>26}  {'time since loss, Ma':>22}  {'p w1>w0':>8} {'p w1<1':>8}")
    for r in rows:
        if "w1" not in r: print(f"{r['gene']:7} {r.get('note')}"); continue
        ci = f"{r['f']:.2f} ({r['f_lo']:.2f}-{r['f_hi']:.2f})" if r["se"] else f"{r['f']:.2f}"
        tm = f"{r['ma_lo']:.1f}-{r['ma_hi']:.1f} ({r['ma_ci_lo']:.1f}-{r['ma_ci_hi']:.1f})" if r["se"] else f"{r['ma_lo']:.1f}-{r['ma_hi']:.1f}"
        print(f"{r['gene']:7} {r['w0']:>6.3f} {r['w1']:>6.3f} {r['se'] or float('nan'):>6.3f}  {ci:>26}  {tm:>22}  {r['p_w1_ne_w0']:>8.2g} {r['p_w1_lt_1']:>8.2g}  {r['note']}")
    print(f"\nwritten: {O}/dating.tsv   (time = fraction x {T_LO:g} to fraction x {T_HI:g} Ma; in brackets: the 95% CI of the fraction over the same bracket)")
