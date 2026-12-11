#!/usr/bin/env python3
"""Step 14: final call for every candidate loss, and a table of every panel gene in Platanista.

Final call, in order: REFERENCE_ARTIFACT (every break outside the conserved protein) > ASSEMBLY_GAP (an N within 50 bp)
> NOT_FIXED (over half the reads disagree in any animal of the species) > CONFIRMED (each checked break SUPPORTED in at
least one animal) > MIXED_EVIDENCE > CONTROL / UNVALIDATED (no reads).
Read verdicts: LOW_COVERAGE (under 4 reads), SUPPORTED (under 3 or under 20% of reads disagree), MIXED (20-80%),
CONTRADICTED (80% or more). P. minor reads test whether a break is shared; they do not change the P. gangetica call.
Reads every per-run check file (analysis/reads/*/<run>.checks.tsv); read_checks_all.tsv is incomplete.
Usage: python3 build_master_table.py
Output: $LENS_HOME/analysis/final/master_platanista.tsv, candidate_losses_all_species.tsv
"""
import os, re, csv, glob, gzip, collections

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
AN, OUT = f"{H}/analysis", f"{H}/analysis/final"
GAP_WINDOW = 50
RUNS = {"SRR39498552": ("Platanista_gangetica", "genome animal"), "SRR13005646": ("Platanista_gangetica", "second animal"),
        "SRR11431927": ("Platanista_gangetica", "P. minor"), "SRR8568866": ("Monodon_monoceros", "genome animal"),
        "SRR26534354": ("Monodon_monoceros", "second animal"), "SRR15435903": ("Phocoena_sinus", "genome animal"),
        "SRR15435913": ("Phocoena_sinus", "second animal"), "SRR6923834": ("Neophocaena_asiaeorientalis", "second animal"),
        "SRR4292240": ("Neophocaena_asiaeorientalis", "second animal")}

def tsv(path):
    if not os.path.exists(path): return []
    return list(csv.DictReader(open(path), delimiter="\t"))

def verdict(depth, bad):
    depth, bad = int(depth), min(int(bad), int(depth))
    if depth < 4: return "LOW_COVERAGE", depth, bad
    frac = bad / depth
    if bad < 3 or frac < 0.2: return "SUPPORTED", depth, bad
    return ("CONTRADICTED" if frac >= 0.8 else "MIXED"), depth, bad

def load_reads():
    """(species, gene, break_no, position) -> {role: (verdict, depth, disagree)}; for repeated checks the deepest is kept."""
    best = {}
    for f in glob.glob(f"{AN}/reads/*/*.checks.tsv"):
        for r in tsv(f):
            sp, role = r["species"], RUNS.get(r["run"], (r["species"], r["run"]))[1]
            key = (sp, r["gene"], r["type"], r["position"])
            v = verdict(r["reads"], r["reads_disagreeing"])
            if key not in best: best[key] = {}
            if role not in best[key] or v[1] > best[key][role][1]: best[key][role] = v
    return best

def gap_flags(breaks):
    """(species, scaffold, position) -> number of N within GAP_WINDOW bp, reading each species' genome once."""
    want = collections.defaultdict(set)
    for b in breaks: want[b["species"]].add((b["scaffold"], int(b["genome_position"])))
    out = {}
    for sp, pos in want.items():
        gz = glob.glob(f"{H}/data/genomes/{sp}/*.fna.gz")
        if not gz: continue
        need = collections.defaultdict(list)
        for sc, p in pos: need[sc].append(p)
        name, buf = None, []
        def harvest():
            if name in need:
                s = "".join(buf).upper()
                for p in need[name]: out[(sp, name, p)] = s[max(0, p - 1 - GAP_WINDOW):p - 1 + GAP_WINDOW + 1].count("N")
        with gzip.open(gz[0], "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    harvest(); name = line[1:].split()[0]; buf = []
                    if len([k for k in out if k[0] == sp]) == len(pos): break
                elif name in need: buf.append(line.strip())
            harvest()
    return out

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    status = {(r["species"], r["gene"]): r for r in tsv(f"{AN}/gene_calls/gene_status.tsv")}
    brk = [dict(r, source="main") for r in tsv(f"{AN}/breaks/breaks.tsv")] + [dict(r, source="gamma") for r in tsv(f"{AN}/gamma/gamma_breaks.tsv")]
    audit = {(r["species"], r["gene"], r["residue"]): r["verdict"] for r in tsv(f"{AN}/reference_audit_breaks.tsv")}
    reads = load_reads()
    print(f"breaks: {len(brk)}; read checks loaded for {len(reads)} breaks; computing assembly-gap flags ...", flush=True)
    gaps = gap_flags(brk)
    # every candidate loss in every species
    per_gene = collections.defaultdict(list)
    for b in brk:
        g = {"CRYGB-like": "CRYGBL"}.get(b["gene"], b["gene"])
        key = (b["species"], b["gene"], b["type"], f"{b['scaffold']}:{b['genome_position']}")
        rd = reads.get(key, {})
        per_gene[(b["species"], b["gene"], b["source"])].append(dict(
            b, audit=audit.get((b["species"], g, b["residue"]), "not audited"), gapN=gaps.get((b["species"], b["scaffold"], int(b["genome_position"])), "NA"), reads=rd))
    rows = []
    for (sp, gene, src), bb in sorted(per_gene.items()):
        inside = [x for x in bb if x["audit"].startswith("INSIDE")]
        gap = [x for x in bb if isinstance(x["gapN"], int) and x["gapN"] > 0]
        same_sp = lambda x: {r: v for r, v in x["reads"].items() if r != "P. minor"}        # P. minor tests sharing, not existence
        majority_against = lambda v: v[0] != "LOW_COVERAGE" and v[2] > v[1] / 2
        contra = [x for x in bb if any(majority_against(v) for v in same_sp(x).values())]
        checked = [x for x in bb if any(v[0] != "LOW_COVERAGE" for v in same_sp(x).values())]
        supported = [x for x in checked if any(v[0] == "SUPPORTED" for v in same_sp(x).values())]
        if inside and len(inside) == len(bb): final = "REFERENCE_ARTIFACT"
        elif gap: final = "ASSEMBLY_GAP"
        elif contra: final = "NOT_FIXED (most reads lack the break)"
        elif checked and len(supported) == len(checked): final = "CONFIRMED"
        elif checked: final = "MIXED_EVIDENCE"
        elif bb[0].get("tier", "") == "positive_control" or (sp, gene) == ("Homo_sapiens", "CRYGF"): final = "CONTROL (not read-checked)"
        else: final = "UNVALIDATED (no reads)"
        roles = sorted({r for x in bb for r in x["reads"]})
        rsum = "; ".join(f"{r}: " + ",".join(f"{x['reads'][r][0]}({x['reads'][r][2]}/{x['reads'][r][1]})" for x in bb if r in x["reads"]) for r in roles)
        tier = bb[0].get("tier", "")
        rows.append(dict(species=sp, gene=gene, tier=tier, source=src, breaks=len(bb),
                         types="; ".join(f"{x['type']} {x['detail']} @{x['residue']}" for x in bb),
                         audit="all inside conserved protein" if not inside else f"{len(inside)} of {len(bb)} outside the conserved protein",
                         assembly_gap="yes" if gap else "no", reads=rsum or "none", final_call=final))
    cols = ["species", "gene", "tier", "source", "breaks", "types", "audit", "assembly_gap", "reads", "final_call"]
    with open(f"{OUT}/candidate_losses_all_species.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows: f.write("\t".join(str(r[c]) for c in cols) + "\n")
    # master table: every panel gene in Platanista
    P = "Platanista_gangetica"
    lens = tsv(f"{H}/data/gene_panel/lens_panel.tsv"); light = tsv(f"{H}/data/gene_panel/light_panel.tsv")
    panel = [(r["gene"], "lens/" + r["tier"]) for r in lens] + [(r["gene"], "light/" + r["tier"]) for r in light]
    gam = {r["assigned"]: r for r in tsv(f"{AN}/gamma/gamma_cluster.tsv") if r["species"] == P}
    rerA = {r["gene"]: r for r in tsv(f"{AN}/rer_nt/gene_results_A_all_freshwater.tsv")}
    rerB = {r["gene"]: r for r in tsv(f"{AN}/rer_nt/gene_results_B_without_Platanista.tsv")}
    lin = {r["gene"]: r for r in tsv(f"{AN}/rer_nt/lineage_genes.tsv") if r["species"] == P}
    rel = {r["gene"]: r for r in tsv(f"{AN}/relax_platanista/relax_results.tsv")}
    dat = {r["gene"]: r for r in tsv(f"{AN}/dating/dating.tsv")}
    finals = {(r["species"], r["gene"]): r["final_call"] for r in rows}
    out = []
    for gene, tier in panel:
        gm = gam.get(gene) if gene.startswith("CRYG") and gene not in ("CRYGS", "CRYGN") else None
        st = status.get((P, gene), {})
        call = (gm["status"] + " (gamma cluster, by position)") if gm else (st.get("status", "NA") if not gene.startswith("CRYG") or gene in ("CRYGS", "CRYGN") else "absent from the gamma cluster")
        fc = finals.get((P, gene), "-" if "DISRUPTED" not in call else ("CONTROL (not read-checked)" if "control" in tier else "UNVALIDATED"))
        a, b, l, r, d = rerA.get(gene, {}), rerB.get(gene, {}), lin.get(gene, {}), rel.get(gene, {}), dat.get(gene, {})
        if gm is not None or (gene.startswith("CRYG") and gene not in ("CRYGS", "CRYGN")):
            # gamma genes were named by best match in the main alignments, so their rate, RELAX and dating values are not reported
            na = {k: "NA (gamma: main alignment not ortholog-safe)" for k in ("Rho", "permP", "percentile_among_background", "K",
                                                                              "p_value", "verdict", "dNdS_test", "dNdS_reference", "f", "ma_lo", "ma_hi")}
            a = b = l = r = d = na
        out.append([gene, tier, call, fc, a.get("Rho", "NA"), a.get("permP", "NA"), b.get("Rho", "NA"), b.get("permP", "NA"),
                    l.get("percentile_among_background", "NA"), r.get("K", "NA"), r.get("p_value", "NA"), r.get("verdict", "NA"),
                    r.get("dNdS_test", "NA"), r.get("dNdS_reference", "NA"), d.get("f", "NA"), d.get("ma_lo", "NA"), d.get("ma_hi", "NA")])
    head = ["gene", "panel", "Platanista_call", "loss_validation", "RER_rho_all_freshwater", "RER_permP_all", "RER_rho_without_Platanista",
            "RER_permP_without", "Platanista_branch_rate_percentile", "RELAX_K", "RELAX_p", "RELAX_verdict", "dNdS_Platanista",
            "dNdS_rest", "fraction_branch_neutral", "time_since_loss_Ma_low", "time_since_loss_Ma_high"]
    with open(f"{OUT}/master_platanista.tsv", "w") as f:
        f.write("\t".join(head) + "\n")
        for r in out: f.write("\t".join(str(x) for x in r) + "\n")
    print("\n== candidate losses, final calls (all species):")
    for k, v in sorted(collections.Counter((r["species"], r["final_call"]) for r in rows if not r["tier"].startswith("positive")).items()):
        print(f"   {k[0]:28} {k[1]:22} {v}")
    print(f"\n== Platanista: {sum('DISRUPTED' in r[2] for r in out)} panel genes disrupted; validation: " +
          ", ".join(f"{k} {v}" for k, v in collections.Counter(r[3] for r in out if 'DISRUPTED' in r[2]).items()))
    print(f"\nwritten: {OUT}/master_platanista.tsv and candidate_losses_all_species.tsv")
