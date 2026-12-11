#!/usr/bin/env python3
"""Steps 12-13: read evidence for a gene missing from an assembly (after check_reads.py with REGIONS and DECOY_FASTA).

Counts reads matching the decoy gene (up to 3% mismatches: same gene; 3-8%: same gene from a relative; 8-15%: probably a
paralog), and read depth and clipped reads across the region (a missing piece shows as many reads clipped at one point).
Usage: TAG=<as for check_reads.py> python3 region_report.py <Species> <run> <scaffold:start-end>
Output: printed summary, and <run>.region_report.tsv next to the read checks
"""
import os, re, sys, subprocess, collections, statistics

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
BIN, CLIP = 500, 20

def sam(args):
    return subprocess.run(["samtools"] + args, capture_output=True, text=True).stdout.splitlines()

def cigar_ops(c): return [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", c)]

if __name__ == "__main__":
    if len(sys.argv) < 4: sys.exit(__doc__)
    sp, run, region = sys.argv[1:4]
    out = f"{H}/analysis/reads/{sp}{os.environ.get('TAG', '')}"
    bam, ref = f"{out}/{run}.bam", f"{out}/windows.fa"
    sc, rng = region.rsplit(":", 1); a, b = map(int, rng.split("-"))
    wins = [l[1:].split()[0] for l in open(ref) if l.startswith(">")]
    win = off = None
    for w in wins:
        m = re.match(r"^W\d+_(.+)_(\d+)$", w)
        if m and m.group(1) == sc and int(m.group(2)) <= a:
            win, off = w, int(m.group(2)) - 1
    if not win: sys.exit(f"no window covers {region}; run check_reads.py with REGIONS={region}")
    x, y = a - off, b - off
    depth = {int(f.split("\t")[1]): int(f.split("\t")[2]) for f in sam(["depth", "-a", "-r", f"{win}:{x}-{y}", bam])}
    clips = collections.Counter()
    for l in sam(["view", bam, f"{win}:{x}-{y}"]):
        f = l.split("\t"); pos, ops = int(f[3]), cigar_ops(f[5])
        if ops and ops[0][1] == "S" and ops[0][0] >= CLIP: clips[pos] += 1
        if ops and ops[-1][1] == "S" and ops[-1][0] >= CLIP:
            clips[pos + sum(n for n, o in ops if o in "MDN=X") - 1] += 1
    bins = []
    for s in range(x, y + 1, BIN):
        d = [depth.get(p, 0) for p in range(s, min(y, s + BIN - 1) + 1)]
        c = sum(v for p, v in clips.items() if s <= p < s + BIN)
        bins.append((s + off, statistics.mean(d), c, max((v for p, v in clips.items() if s <= p < s + BIN), default=0)))
    med = statistics.median(v[1] for v in bins) or 1
    print(f"== {sp} / {run}: region {region} ({b - a + 1} bp), median depth {med:.1f}")
    rows = []
    for start, mean, c, peak in bins:
        flag = []
        if mean < 0.3 * med: flag.append("LOW")
        if mean > 2.5 * med: flag.append("HIGH")
        if peak >= max(5, 0.4 * med): flag.append(f"CLIP-PILE({peak} reads cut at one point)")
        rows.append(["depth", f"{sc}:{start}-{start + BIN - 1}", f"{mean:.1f}", c, ";".join(flag) or "-"])
    flagged = [r for r in rows if r[4] != "-"]
    print(f"   coverage: {len(rows)} bins of {BIN} bp; flagged: {len(flagged)}")
    for r in flagged: print(f"      {r[1]}  depth {r[2]}  clipped {r[3]}  {r[4]}")
    for d in [w for w in wins if w.startswith("DECOY_")]:
        div = collections.Counter(); cov = set(); n = 0
        for l in sam(["view", bam, d]):
            f = l.split("\t"); ops = cigar_ops(f[5])
            alen = sum(k for k, o in ops if o in "MI=X"); nm = int(re.search(r"NM:i:(\d+)", l).group(1)) if "NM:i:" in l else 0
            dv = nm / max(1, alen); n += 1
            div["<=3%" if dv <= 0.03 else "3-8%" if dv <= 0.08 else "8-15%"] += 1
            p = int(f[3]); cov.update(range(p, p + sum(k for k, o in ops if o in "MDN=X")))
        dlen = sum(len(l.strip()) for l in open(ref) if False) or None
        seq, on = [], False
        for l in open(ref):
            if l.startswith(">"): on = l[1:].split()[0] == d; continue
            if on: seq.append(l.strip())
        L = len("".join(seq))
        verdict = ("PRESENT: reads contain this gene" if div["<=3%"] + div["3-8%"] >= 10 else
                   "ABSENT: no reads close to this gene" if div["<=3%"] + div["3-8%"] == 0 else "UNCLEAR: a few close reads")
        print(f"   {d}: {n} reads; mismatches <=3%: {div['<=3%']}, 3-8%: {div['3-8%']}, 8-15%: {div['8-15%']}; "
              f"{100 * len(cov) / max(1, L):.0f}% of its {L} bp covered  ->  {verdict}")
        rows.append(["decoy", d, n, f"<=3%:{div['<=3%']} 3-8%:{div['3-8%']} 8-15%:{div['8-15%']}", verdict])
    with open(f"{out}/{run}.region_report.tsv", "w") as f:
        f.write("kind\twhere\tdepth_or_reads\tclipped_or_mismatches\tflag_or_verdict\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")
    print(f"written: {out}/{run}.region_report.tsv")
