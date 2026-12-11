#!/usr/bin/env python3
"""Steps 11-13: check every break against raw reads streamed from the SRA.

Reads are mapped (minimap2) to assembly windows around the breaks; only alignments with MAPQ 20 or more and at most 3%
mismatches count. A read disagrees if it has another base in the stop codon, or a frame-restoring indel within 10 bases
of a frameshift. Verdicts: SUPPORTED (under 20% disagree), MIXED (20-80%), CONTRADICTED (80% or more), LOW_COVERAGE
(fewer than 4 reads).
Usage: python3 check_reads.py <Species> <SRA run> [read pairs, default 100000000]
Options: BREAKS=<file> (default analysis/breaks/breaks.tsv), TAG=<output suffix>, REGIONS=<scaffold:start-end,...>,
  DECOY_FASTA=<file> (mismatch limit MAXDIV_DECOY, default 0.15), THREADS (default 4)
Output: $LENS_HOME/analysis/reads/<Species><TAG>/<run>.checks.tsv; one line per break in analysis/reads/read_checks_all.tsv
"""
import os, re, sys, gzip, subprocess, collections

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
THREADS = os.environ.get("THREADS", "4")
FLANK, MERGE, NEAR, MINDEPTH = 1500, 3000, 10, 4
STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTN", "TGCAN")

def breaks_for(sp):
    out = []
    for i, l in enumerate(open(os.environ.get("BREAKS", f"{H}/analysis/breaks/breaks.tsv"))):
        f = l.rstrip("\n").split("\t")
        if i == 0 or f[0] != sp: continue
        out.append(dict(gene=f[1], no=f[3], type=f[4], detail=f[5], scaf=f[-3], pos=int(f[-2]), strand=f[-1]))
    return out

def make_windows(sp, brs, regs, path):
    """Merge breaks (and whole regions) that lie close together into one window each; write the windows from the assembly."""
    items = collections.defaultdict(list)
    for b in brs: items[b["scaf"]].append((b["pos"], b["pos"], [b]))
    for sc, a, e in regs: items[sc].append((a, e, []))
    regions = []
    for sc, it in items.items():
        it.sort(key=lambda x: x[0]); cur = None
        for s, e, bb in it:
            if cur and s - cur["end"] <= MERGE: cur["end"] = max(cur["end"], e); cur["brs"] += bb
            else: cur = dict(scaf=sc, start=s, end=e, brs=list(bb)); regions.append(cur)
    want = {r["scaf"] for r in regions}
    gdir = f"{H}/data/genomes/{sp}"
    gz = [x for x in os.listdir(gdir) if x.endswith(".fna.gz")][0]
    seqs, name, buf = {}, None, []
    with gzip.open(f"{gdir}/{gz}", "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name in want: seqs[name] = "".join(buf)
                name = line[1:].split()[0]; buf = []
                if len(seqs) == len(want): break
            elif name in want: buf.append(line.strip().upper())
        if name in want and name not in seqs: seqs[name] = "".join(buf)
    with open(path, "w") as out:
        for k, r in enumerate(regions, 1):
            s = seqs[r["scaf"]]
            a, e = max(1, r["start"] - FLANK - 2), min(len(s), r["end"] + FLANK + 2)
            r["name"], r["offset"] = f"W{k}_{r['scaf']}_{a}", a - 1
            out.write(f">{r['name']}\n{s[a - 1:e]}\n")
            for b in r["brs"]: b["win"], b["wpos"] = r["name"], b["pos"] - r["offset"]
    return regions

def pileup(bam, ref, win, a, b):
    cmd = ["samtools", "mpileup", "-B", "-Q", "0", "-q", "20", "-d", "100000", "-f", ref, "-r", f"{win}:{max(1, a)}-{b}", bam]
    rows = {}
    for l in subprocess.run(cmd, capture_output=True, text=True).stdout.splitlines():
        f = l.split("\t")
        if len(f) >= 5: rows[int(f[1])] = (f[2].upper(), int(f[3]), f[4])
    return rows

def parse_bases(s):
    """From one pileup column: counts of reference matches, mismatching bases, deletion placeholders, and indels that start here."""
    ref, alt, dele, indels, i = 0, collections.Counter(), 0, [], 0
    while i < len(s):
        c = s[i]
        if c == "^": i += 2; continue
        if c == "$": i += 1; continue
        if c in ".,": ref += 1
        elif c in "ACGTNacgtn": alt[c.upper()] += 1
        elif c == "*" or c == "#": dele += 1
        elif c in "+-":
            m = re.match(r"\d+", s[i + 1:]); n = int(m.group()); indels.append((c, n)); i += 1 + len(m.group()) + n; continue
        i += 1
    return ref, alt, dele, indels

def judge(b, rows):
    if b["type"] == "stop":
        cod = [b["wpos"] + k for k in range(3)] if b["strand"] == "+" else [b["wpos"] - 2 + k for k in range(3)]
        depth, worst, alts = 10**9, 0.0, []
        for p in cod:
            if p not in rows: depth = 0; continue
            r, alt, dele, _ = parse_bases(rows[p][2]); d = r + sum(alt.values()) + dele
            depth = min(depth, d)
            if d: worst = max(worst, (sum(alt.values()) + dele) / d)
            if alt: alts.append(f"{p - cod[0] + 1}:{'/'.join(f'{x}{n}' for x, n in alt.most_common(2))}")
        depth = 0 if depth == 10**9 else depth
        n_bad = round(worst * depth)
        detail = ("reads show " + "; ".join(alts)) if alts else "reads carry the same stop codon"
    else:
        site = rows.get(b["wpos"])
        if site:
            r, alt, dele, ind = parse_bases(site[2]); depth = r + sum(alt.values()) + dele
        else: depth = 0
        bad = collections.Counter()
        for p in range(b["wpos"] - NEAR, b["wpos"] + NEAR + 1):
            if p in rows:
                for sign, n in parse_bases(rows[p][2])[3]:
                    if n % 3: bad[f"{'ins' if sign == '+' else 'del'}{n}"] += 1
        n_bad = sum(bad.values())
        worst = n_bad / depth if depth else 0.0
        detail = ("reads show " + ", ".join(f"{k} x{v}" for k, v in bad.most_common(3)) + " nearby") if bad else "reads agree with the assembly"
    if depth < MINDEPTH: verdict = "LOW_COVERAGE"
    elif worst >= 0.8: verdict = "CONTRADICTED"
    elif worst >= 0.2: verdict = "MIXED"
    else: verdict = "SUPPORTED"
    return depth, n_bad, worst, verdict, detail

if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    sp, run = sys.argv[1], sys.argv[2]
    spots = sys.argv[3] if len(sys.argv) > 3 else "100000000"
    out = f"{H}/analysis/reads/{sp}{os.environ.get('TAG', '')}"; os.makedirs(out, exist_ok=True)
    brs = breaks_for(sp)
    regs = []
    for x in filter(None, os.environ.get("REGIONS", "").split(",")):
        sc, rng = x.rsplit(":", 1); a, e = rng.split("-"); regs.append((sc, int(a), int(e)))
    if not brs and not regs: sys.exit(f"no breaks for {sp} in the break list, and no REGIONS given")
    ref = f"{out}/windows.fa"
    regions = make_windows(sp, brs, regs, ref)
    if os.environ.get("DECOY_FASTA"):
        with open(ref, "a") as o:
            for line in open(os.environ["DECOY_FASTA"]):
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    o.write(">" + (name if name.startswith("DECOY_") else "DECOY_" + name) + "\n")
                else: o.write(line)
    maxdiv = float(os.environ.get("MAXDIV_DECOY", "0.15"))
    print(f"== {sp}: {len(brs)} breaks and {len(regs)} whole regions in {len(regions)} windows; streaming up to {spots} read pairs from {run}", flush=True)
    bam = f"{out}/{run}.bam"
    if not os.path.exists(bam + ".bai"):
        reads = os.environ.get("READS_CMD", f"fastq-dump --split-spot --stdout -X {spots} {run}")
        cmd = (f"{reads} 2> {out}/{run}.dump.log | minimap2 -ax sr -t {THREADS} {ref} - 2> {out}/{run}.mm2.log"
               f" | samtools view -b -F 0x904 -q 20 -e '[NM] <= qlen * 0.03 || (rname =~ \"^DECOY_\" && [NM] <= qlen * {maxdiv})' -"
               f" | samtools sort -o {bam} - && samtools index {bam}")
        subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    rows_out = []
    for b in brs:
        rows = pileup(bam, ref, b["win"], b["wpos"] - NEAR - 3, b["wpos"] + NEAR + 3)
        depth, n_bad, frac, verdict, detail = judge(b, rows)
        rows_out.append([sp, run, b["gene"], b["no"], b["type"], b["detail"], f"{b['scaf']}:{b['pos']}", depth, n_bad, f"{frac:.2f}", verdict, detail])
    head = "species\trun\tgene\tbreak_no\ttype\tdetail\tposition\treads\treads_disagreeing\tfraction_disagreeing\tverdict\tnote\n"
    with open(f"{out}/{run}.checks.tsv", "w") as f:
        f.write(head); [f.write("\t".join(map(str, r)) + "\n") for r in rows_out]
    allp = f"{H}/analysis/reads/read_checks_all.tsv"
    old = [l for l in open(allp)][1:] if os.path.exists(allp) else []
    old = [l for l in old if not l.startswith(f"{sp}\t{run}\t")]
    with open(allp, "w") as f:
        f.write(head); f.writelines(old); [f.write("\t".join(map(str, r)) + "\n") for r in rows_out]
    print(f"\n{'gene':8} {'#':>2} {'type':10} {'reads':>5} {'disagree':>8}  verdict       note")
    for r in rows_out: print(f"{r[2]:8} {r[3]:>2} {r[4]:10} {r[7]:>5} {r[8]:>8}  {r[10]:13} {r[11]}")
    print(f"\nwritten: {out}/{run}.checks.tsv  (and appended to analysis/reads/read_checks_all.tsv)")
