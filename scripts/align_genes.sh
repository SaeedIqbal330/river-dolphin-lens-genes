#!/bin/bash
# Step 16: codon alignment of every gene with MACSE, and a clean copy for IQ-TREE (internal stops -> NNN, frameshifts -> gaps).
# Usage: bash align_genes.sh [gene ...]      JOBS=6 (default); genes already aligned are skipped
# Input: analysis/cds/by_gene/<gene>.fna; output: analysis/aln/<gene>.NT.fasta, .AA.fasta, .clean_NT.fasta
set -u
H=${LENS_HOME:-$HOME/platanista_genomics}
export IN=$H/analysis/cds/by_gene
OUT=$H/analysis/aln
JOBS=${JOBS:-6}
export _JAVA_OPTIONS=${_JAVA_OPTIONS:--Xmx3g}
mkdir -p "$OUT/logs"
align_one() {
  g=$1; o=$2
  [ -s "$o/$g.clean_NT.fasta" ] && { echo "SKIP $g (already aligned)"; return 0; }
  if macse -prog alignSequences -seq "$IN/$g.fna" -out_NT "$o/$g.NT.fasta" -out_AA "$o/$g.AA.fasta" > "$o/logs/$g.align.log" 2>&1 \
     && macse -prog exportAlignment -align "$o/$g.NT.fasta" -codonForFinalStop --- -codonForInternalStop NNN \
          -codonForInternalFS --- -codonForExternalFS --- -charForRemainingFS - \
          -out_NT "$o/$g.clean_NT.fasta" -out_AA "$o/$g.clean_AA.fasta" > "$o/logs/$g.export.log" 2>&1 \
     && [ -s "$o/$g.clean_NT.fasta" ]; then
    echo "OK $g"
  else
    echo "FAILED $g (see logs/$g.align.log and logs/$g.export.log)"
  fi
}
export -f align_one
if [ $# -gt 0 ]; then genes="$*"; else genes=$(ls "$IN" | sed 's/\.fna$//'); fi
echo "aligning $(echo $genes | wc -w) genes, $JOBS at a time ($(date +%H:%M))"
RUNLOG=$OUT/logs/run_$(date +%Y%m%d_%H%M%S).log
printf "%s\n" $genes | xargs -P "$JOBS" -I{} bash -c 'align_one "$1" "$2"' _ {} "$OUT" | tee "$RUNLOG"
cat "$RUNLOG" >> "$OUT/align_progress.log"
echo "== done $(date +%H:%M): $(ls "$OUT"/*.clean_NT.fasta 2>/dev/null | wc -l) clean alignments; failures this run: $(grep -c FAILED "$RUNLOG")"
grep FAILED "$RUNLOG" || true
