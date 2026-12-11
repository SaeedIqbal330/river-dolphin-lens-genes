#!/usr/bin/env python3
"""Step 9: name the gamma-crystallin loci by position in the conserved cluster (F-D-C-B-like-B-A) and call each one.

The six gamma proteins (cow F, D, C, B, A; orca B-like) are mapped with permissive settings and alignments over 8 kb are
discarded. Loci are named by best match when the matches follow the conserved order, otherwise by position (or flagged
for checking).
Usage: python3 gamma_cluster.py [species ...]       THREADS=4 (default); needs locate_breaks.py in the same folder
Output ($LENS_HOME/analysis/gamma/): gamma_cluster.tsv, gamma_matrix.tsv, gamma_breaks.tsv
"""
import os, sys, subprocess, collections, importlib.util

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
P, G = f"{H}/data/gene_panel", f"{H}/analysis/gamma"
THREADS = os.environ.get("THREADS", "4")
MINCOV, GAP, MAXSPAN = 0.3, 60000, 8000
GROUP = {"CRYGF": 0, "CRYGD": 1, "CRYGC": 2, "CRYGBL": 3, "CRYGB": 3, "CRYGA": 4}
NAMES = ["CRYGF", "CRYGD", "CRYGC", "CRYGB", "CRYGA"]
spec = importlib.util.spec_from_file_location("lb", os.path.join(os.path.dirname(os.path.abspath(__file__)), "locate_breaks.py"))
lb = importlib.util.module_from_spec(spec); spec.loader.exec_module(lb)

def identity(cs):
    same = sum(int(m.group(1)) for m in lb.TOK.finditer(cs) if m.group(1))
    other = sum(1 for m in lb.TOK.finditer(cs) if m.group(2)) + sum(len(m.group(5)) for m in lb.TOK.finditer(cs) if m.group(5))
    return same / max(1, same + other)

def species_list():
    rows = [l.rstrip("\n").split("\t") for l in open(f"{H}/species_selection.tsv")][1:]
    sp = [r[0] for r in rows if r[0] != "Platanista_minor"]
    if os.path.exists(f"{H}/gamma_check_species.tsv"):
        sp += [l.split("\t")[0] for l in open(f"{H}/gamma_check_species.tsv")][1:]
    return sp

def name_loci(loci):
    best = [max(l["recs"], key=lambda r: r["AS"])["q"] for l in loci]
    g = [GROUP[b] for b in best]
    ordered = all(g[i] < g[i + 1] or (g[i] == g[i + 1] == 3) for i in range(len(g) - 1))
    if ordered:
        names = [NAMES[x] if x != 3 else "CRYGB" for x in g]
        for i in range(len(names) - 1):
            if g[i] == 3 and g[i + 1] == 3: names[i] = "CRYGB-like"
        return names, best, "best match, in conserved order"
    n = len(loci)
    if n >= 5:
        names = ["CRYGF", "CRYGD", "CRYGC"] + ["CRYGB-like"] * (n - 5) + ["CRYGB", "CRYGA"]
        return names, best, "position (best matches out of order)"
    return best, best, "CHECK BY HAND: best matches out of order and fewer than 5 loci"

def call(locus, name):
    want = {"CRYGB-like": ("CRYGBL", "CRYGB")}.get(name, (name,))
    recs = [r for w in want for r in locus["recs"] if r["q"] == w]
    r = max(recs, key=lambda x: x["AS"]) if recs else max(locus["recs"], key=lambda x: x["AS"])
    ev, nex = lb.events_from_cs(r["cs"], r["qs"], r["strand"], r["ts"], r["te"])
    cov = (r["qe"] - r["qs"]) / r["qlen"]
    st = "INCOMPLETE" if cov < 0.8 else ("DISRUPTED" if ev else "INTACT")
    first = min(ev, key=lambda e: e[2]) if ev else None
    pct = 100 * (r["qlen"] - first[2] + 1) / r["qlen"] if first else None
    sev = "-" if pct is None else ("severe" if pct >= 40 else "moderate" if pct >= 10 else "tail")
    det = "; ".join(f"{e[1] if e[0] == 'frameshift' else e[0] + ' ' + e[1]} @{e[2]}" for e in ev)
    return r["q"], identity(r["cs"]), cov, sum(e[0] == "frameshift" for e in ev), sum(e[0] == "stop" for e in ev), st, \
           (first[2] if first else "-"), (f"{pct:.1f}" if pct is not None else "-"), sev, det or "-", ev, nex, r

if __name__ == "__main__":
    os.makedirs(G, exist_ok=True)
    prot = f"{P}/gamma_cluster_proteins.faa"
    sps = sys.argv[1:] or species_list()
    out, matrix, brk = [], {}, []
    for sp in sps:
        gdir = f"{H}/data/genomes/{sp}"
        gz = [x for x in os.listdir(gdir) if x.endswith(".fna.gz")] if os.path.isdir(gdir) else []
        if not gz: print(f"== {sp}: genome not found, skipped"); continue
        gff = f"{G}/{sp}.gff"
        if not (os.path.exists(gff) and os.path.getsize(gff) > 0):
            print(f"== {sp}: mapping the gamma proteins", flush=True)
            with open(gff, "w") as o, open(f"{G}/{sp}.log", "w") as e:
                subprocess.run(["miniprot", "-t", THREADS, "-p", "0.3", "--outs=0.3", "--gff", "--aln", f"{gdir}/{gz[0]}", prot], stdout=o, stderr=e, check=True)
        recs = [r for r in lb.paf_records(gff) if (r["qe"] - r["qs"]) / r["qlen"] >= MINCOV and r["te"] - r["ts"] <= MAXSPAN]
        loci = []
        for r in sorted(recs, key=lambda r: (r["t"], r["ts"])):
            if loci and loci[-1]["t"] == r["t"] and r["ts"] <= loci[-1]["end"]:
                loci[-1]["end"] = max(loci[-1]["end"], r["te"]); loci[-1]["recs"].append(r)
            else: loci.append(dict(t=r["t"], start=r["ts"], end=r["te"], recs=[r]))
        groups = []
        for l in loci:
            if groups and groups[-1][-1]["t"] == l["t"] and l["start"] - groups[-1][-1]["end"] <= GAP: groups[-1].append(l)
            else: groups.append([l])
        if not groups: print(f"== {sp}: no gamma loci found"); matrix[sp] = {}; continue
        cl = max(groups, key=lambda g: (len(g), sum(max(r["AS"] for r in l["recs"]) for l in g)))
        minus = sum(max(l["recs"], key=lambda r: r["AS"])["strand"] == "-" for l in cl) >= len(cl) / 2
        cl = sorted(cl, key=lambda l: l["start"], reverse=not minus)
        names, best, method = name_loci(cl)
        matrix[sp] = collections.defaultdict(list)
        for i, (l, nm, b) in enumerate(zip(cl, names, best), 1):
            q, ident, cov, nfs, nst, st, first, pct, sev, det, ev, nex, rr = call(l, nm)
            for k, (typ, d2, res, pos, ex) in enumerate(ev, 1):
                brk.append([sp, nm, "gamma", k, typ, d2, res, rr["qlen"], f"{100 * (rr['qlen'] - res + 1) / rr['qlen']:.1f}", f"{ex} of {nex}", rr["t"], pos, rr["strand"]])
            out.append([sp, len(cl), l["t"], "F-end at lower coordinate" if minus else "F-end at higher coordinate", i, l["start"] + 1, l["end"],
                        nm, b, method, q, f"{ident:.3f}", f"{cov:.2f}", nfs, nst, st, first, pct, sev, det])
            matrix[sp][nm].append({"INTACT": "ok", "DISRUPTED": "LOSS?", "INCOMPLETE": "part"}[st])
        print(f"== {sp}: {len(cl)} loci on {cl[0]['t']}; " + " - ".join(f"{n}:{matrix[sp][n][-1] if n in matrix[sp] else ''}" for n in dict.fromkeys(names)) + f"   [{method}]")
    with open(f"{G}/gamma_cluster.tsv", "w") as f:
        f.write("species\tloci_in_cluster\tscaffold\torientation\tlocus\tstart\tend\tassigned\tbest_match\tnaming_method\tprotein_used\t"
                "identity\tcoverage\tframeshifts\tstops\tstatus\tfirst_break_residue\tpct_from_first_break\tseverity\tbreaks\n")
        for r in out: f.write("\t".join(map(str, r)) + "\n")
    with open(f"{G}/gamma_breaks.tsv", "w") as f:
        f.write("species\tgene\ttier\tbreak_no\ttype\tdetail\tresidue\tprotein_length\tpct_protein_from_break\texon\tscaffold\tgenome_position\tstrand\n")
        for r in brk: f.write("\t".join(map(str, r)) + "\n")
    cols = ["CRYGF", "CRYGD", "CRYGC", "CRYGB-like", "CRYGB", "CRYGA"]
    with open(f"{G}/gamma_matrix.tsv", "w") as f:
        f.write("species\t" + "\t".join(cols) + "\n")
        for sp, m in matrix.items(): f.write(sp + "\t" + "\t".join(",".join(m.get(c, ["--"])) for c in cols) + "\n")
    print(f"\nwritten: {G}/gamma_cluster.tsv, gamma_matrix.tsv and gamma_breaks.tsv (break positions, for check_reads.py)")
