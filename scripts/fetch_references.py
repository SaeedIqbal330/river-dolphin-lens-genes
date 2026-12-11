#!/usr/bin/env python3
"""Step 3: one RefSeq reference protein per panel gene.

The isoform closest in length to the longest curated human protein, accepted if within 10%, from orca, then bottlenose
dolphin, cow and human (cow, then human, for the gamma-crystallins and cone genes). LOW QUALITY and partial models are
skipped; the human protein is used if no species qualifies.
Usage: python3 fetch_references.py
Output: $LENS_HOME/data/gene_panel/panel_proteins.faa, panel_references.tsv
"""
import os, subprocess, tempfile, zipfile, time

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
P = f"{H}/data/gene_panel"
TOL = 0.10
# Documented exceptions (reasons in the Methods):
#   LIM2: orca, Tursiops and cow all encode 173 aa (MP20); the 215-aa human isoform is atypical.
#   CRYBA1: must be the full betaA3 form (215 aa); the 198-aa betaA1 form lacks the first 17 residues.
OVERRIDE = {"LIM2": (173, 0.02), "CRYBA1": (215, 0.02)}
CHAIN = {"Orcinus_orca": ["Orcinus orca", "Tursiops truncatus", "Bos taurus", "Homo sapiens"],
         "Bos_taurus": ["Bos taurus", "Homo sapiens"]}

def run(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout

def find_gene(sym, taxon):
    out = run(f'datasets summary gene symbol {sym} --taxon "{taxon}" --as-json-lines 2>/dev/null'
              f' | dataformat tsv gene --fields symbol,gene-id,description 2>/dev/null')
    rows = [l.split("\t") for l in out.strip().splitlines()[1:] if l.strip()]
    exact = [r for r in rows if r[0] == sym]
    if exact: return exact[0][1], exact[0][0], ""
    if len(rows) == 1 and rows[0][0].startswith("LOC"):
        return rows[0][1], rows[0][0], f"accepted unnamed {rows[0][0]} ({rows[0][2]})"
    return None, None, (f"no exact match; hits: {', '.join(r[0] for r in rows)}" if rows else "not found")

def proteins(gene_id):
    with tempfile.TemporaryDirectory() as d:
        z = f"{d}/g.zip"
        run(f"datasets download gene gene-id {gene_id} --include protein --filename {z} 2>/dev/null")
        if not os.path.exists(z): return []
        with zipfile.ZipFile(z) as zf:
            names = [n for n in zf.namelist() if n.endswith("protein.faa")]
            if not names: return []
            text = zf.read(names[0]).decode()
    recs, h, s = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if h: recs.append((h, "".join(s)))
            h, s = line[1:], []
        else: s.append(line.strip())
    if h: recs.append((h, "".join(s)))
    return [(h, s) for h, s in recs if "LOW QUALITY" not in h.upper() and "PARTIAL" not in h.upper()]

def human_target(sym):
    gid, _, _ = find_gene(sym, "Homo sapiens")
    if not gid: return None
    recs = proteins(gid)
    np_ = [r for r in recs if r[0].startswith("NP_")] or recs
    return sorted(np_, key=lambda r: (-len(r[1]), r[0]))[0] if np_ else None

if __name__ == "__main__":
    genes = []
    for f in ["lens_panel.tsv", "light_panel.tsv"]:
        for i, line in enumerate(open(f"{P}/{f}")):
            c = line.rstrip("\n").split("\t")
            if i and len(c) >= 4: genes.append((c[0], c[2], c[3]))
    print(f"panel genes: {len(genes)}")
    table, fasta = [], []
    for sym, tier, ref in genes:
        chain = CHAIN.get(ref, CHAIN["Orcinus_orca"])
        tgt = human_target(sym); time.sleep(0.3)
        T = len(tgt[1]) if tgt else None
        chosen, notes = None, []
        tol = TOL
        if sym in OVERRIDE:
            T, tol = OVERRIDE[sym]; notes.append(f"documented exception: target {T} aa")
        for taxon in chain:
            gid, found_sym, note = find_gene(sym, taxon); time.sleep(0.3)
            if note: notes.append(f"{taxon}: {note}")
            if not gid: continue
            recs = proteins(gid)
            if not recs: notes.append(f"{taxon}: no complete protein model"); continue
            if T:
                h, s = sorted(recs, key=lambda r: (abs(len(r[1]) - T), -len(r[1]), r[0]))[0]
                if abs(len(s) - T) / T > tol:
                    notes.append(f"{taxon}: closest isoform {len(s)} aa vs target {T} aa, outside {int(tol*100)}%"); continue
            else:
                h, s = sorted(recs, key=lambda r: (-len(r[1]), r[0]))[0]
                notes.append("no human isoform; longest used")
            chosen = (taxon, gid, h.split()[0], s); break
        if not chosen and tgt:
            chosen = ("Homo sapiens", "-", tgt[0].split()[0], tgt[1]); notes.append("human target used")
        if chosen:
            taxon, gid, acc, seq = chosen
            moved = "" if taxon == chain[0] else "MOVED"
            dev = f"{100*(len(seq)-T)/T:+.0f}%" if T else "n/a"
            table.append([sym, tier, ref, taxon, gid, acc, str(len(seq)), str(T or "-"), dev, "; ".join(notes + ([moved] if moved else []))])
            fasta.append(f">{sym}\n{seq}\n")
            print(f"  {sym:7} {taxon:20} {acc:16} {len(seq):5d} aa  (human {T or '-'}, {dev:>4})  {moved}")
        else:
            table.append([sym, tier, ref, "-", "-", "-", "-", str(T or "-"), "-", "NOT FOUND; " + "; ".join(notes)])
            print(f"  {sym:7} NOT FOUND  ({'; '.join(notes)})")
    with open(f"{P}/panel_references.tsv", "w") as o:
        o.write("gene\ttier\treference_rule\tspecies_used\tgene_id\tprotein\tlength_aa\thuman_target_aa\tdifference\tnotes\n")
        for r in table: o.write("\t".join(r) + "\n")
    open(f"{P}/panel_proteins.faa", "w").write("".join(fasta))
    print(f"\nproteins written: {len(fasta)} of {len(genes)}; moved to another species: {sum('MOVED' in r[9] for r in table)}; "
          f"not found: {sum(r[3] == '-' for r in table)}")
    print(f"files: {P}/panel_proteins.faa and panel_references.tsv")
