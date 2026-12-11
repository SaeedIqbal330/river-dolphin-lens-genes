#!/usr/bin/env python3
"""Step 7: the H2 test (Table 1).

For each genome, disrupted core lens genes against the number expected from its own false-break rate (Poisson upper
tail, Holm-corrected), then the chance that all read-confirmed losses fall in a single genome.
Usage: python3 h2_test.py         EXCLUDE=Species,Species leaves genomes out (robustness check)
Input: analysis/gene_calls/gene_status.tsv, genome_summary.tsv
"""
import os, csv
from math import exp, factorial, comb

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
G = f"{H}/analysis/gene_calls"
CORE = {"CRYAA": 173, "CRYBA1": 215, "CRYBA2": 197, "CRYBA4": 204, "CRYBB1": 242, "CRYBB2": 205, "CRYBB3": 211, "BFSP1": 643,
        "BFSP2": 415, "MIP": 263, "LIM2": 173, "GJA3": 410, "GJA8": 448, "LGSN": 502, "LENEP": 61, "FOXE3": 317}
EXCLUDE = set(filter(None, os.environ.get("EXCLUDE", "").split(",")))

def poisson_tail(lam, k):
    """P(X >= k) for a Poisson variable with mean lam."""
    return 1 - sum(exp(-lam) * lam ** i / factorial(i) for i in range(k))

total_aa = sum(CORE.values())
summary = {r["species"]: r for r in csv.DictReader(open(f"{G}/genome_summary.tsv"), delimiter="\t")}
disrupted = {}
for r in csv.DictReader(open(f"{G}/gene_status.tsv"), delimiter="\t"):
    if r["gene"] in CORE and r["status"] == "DISRUPTED":
        disrupted[r["species"]] = disrupted.get(r["species"], 0) + 1

results = []
for sp, r in summary.items():
    if sp in EXCLUDE or r["false_breaks_per_1000aa"] in ("-", ""): continue
    lam = float(r["false_breaks_per_1000aa"]) * total_aa / 1000
    k = disrupted.get(sp, 0)
    results.append((poisson_tail(lam, k) if k else 1.0, sp, k, lam))
results.sort()

m, previous = len(results), 0.0
print(f"core lens genes: {len(CORE)} ({total_aa} residues); genomes tested: {m}" + (f"; excluded: {', '.join(sorted(EXCLUDE))}" if EXCLUDE else ""))
print(f"{'species':30} {'disrupted':>9} {'expected':>8} {'p':>9} {'Holm p':>8}")
for i, (p, sp, k, lam) in enumerate(results):
    holm = min(1.0, max(previous, (m - i) * p)); previous = holm          # Holm: multiply the i-th smallest p by (m - i)
    if k: print(f"{sp:30} {k:>9} {lam:>8.2f} {p:>9.2g} {holm:>8.3f}")

# validated test: all confirmed losses in a single genome by chance
n_genomes = m
for k in (3, 4):
    p_one = comb(len(CORE), k) / comb(len(CORE) * n_genomes, k)
    print(f"{k} confirmed losses all in one pre-specified genome: {p_one:.1e}; in any one of {n_genomes} genomes: {p_one * n_genomes:.1e}")
