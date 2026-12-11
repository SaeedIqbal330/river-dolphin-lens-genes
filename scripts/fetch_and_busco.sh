#!/bin/bash
# Step 2: download each genome, run BUSCO, keep its summary and compress the genome, one genome at a time.
# Usage: bash fetch_and_busco.sh 2>&1 | tee -a fetch_and_busco.log     (SPECIES_FILE and REPORT to change the files)
# Species already in the report are skipped.
set -u
H=${LENS_HOME:-$HOME/platanista_genomics}
CONDA=${CONDA:-$HOME/miniforge3/bin/conda}
LIN=$H/busco_downloads/lineages/cetartiodactyla_odb10
SUM=$H/busco_summaries
REPORT=${REPORT:-$SUM/genome_qc.tsv}
mkdir -p "$SUM"
[ -s "$REPORT" ] || printf "species\taccession\tcomplete\tfragmented\tmissing\tstop_in_complete\tstatus\n" > "$REPORT"

while IFS=$'\t' read -r sp acc role habitat <&3; do
  [ "$sp" = "Platanista_minor" ] && { echo "== $sp: skipped (reads only, BUSCO 73.8%)"; continue; }
  if awk -F'\t' -v s="$sp" '$1==s {f=1} END {exit !f}' "$REPORT"; then echo "== $sp: already in the report, skipped"; continue; fi
  D=$H/data/genomes/$sp; mkdir -p "$D"; cd "$D" || continue
  echo "== $sp ($acc): download started $(date +%H:%M)"
  ok=0
  for try in 1 2 3; do
    rm -f genome.zip
    if "$CONDA" run --no-capture-output -n river-dolphin-lens datasets download genome accession "$acc" --include genome --filename genome.zip < /dev/null \
       && unzip -tq genome.zip > /dev/null; then ok=1; break; fi
    echo "   download attempt $try failed; retrying in 60 s"; sleep 60
  done
  if [ $ok -ne 1 ]; then printf "%s\t%s\t-\t-\t-\t-\tDOWNLOAD_FAILED\n" "$sp" "$acc" >> "$REPORT"; continue; fi
  unzip -oq genome.zip
  fna=$(find ncbi_dataset -name "*.fna" | head -n 1)
  mv "$fna" "$acc.fna" && rm -rf ncbi_dataset genome.zip README.md md5sum.txt
  echo "== $sp: BUSCO started $(date +%H:%M)"
  "$CONDA" run --no-capture-output -n river-dolphin-busco busco -i "$acc.fna" -o "busco_$sp" -m genome \
       -l "$LIN" -c 6 --miniprot --offline -f < /dev/null > busco.log 2>&1
  s=$(ls busco_$sp/short_summary*.txt 2>/dev/null | head -n 1)
  if [ -n "$s" ]; then
    cp "$s" "$SUM/${sp}_${acc}.txt"
    cp "busco_$sp/run_cetartiodactyla_odb10/full_table.tsv" "$SUM/${sp}_full_table.tsv" 2>/dev/null
    line=$(grep -o "C:[^ ]*" "$s" | head -n 1)
    C=$(echo "$line" | sed -E 's/^C:([0-9.]+)%.*/\1/')
    F=$(echo "$line" | grep -o "F:[0-9.]*" | cut -d: -f2)
    M=$(echo "$line" | grep -o "M:[0-9.]*" | cut -d: -f2)
    E=$(echo "$line" | grep -o "E:[0-9.]*" | cut -d: -f2)
    printf "%s\t%s\t%s\t%s\t%s\t%s\tOK\n" "$sp" "$acc" "$C" "$F" "$M" "${E:-NA}" >> "$REPORT"
    rm -rf "busco_$sp" busco_downloads busco.log
  else
    printf "%s\t%s\t-\t-\t-\t-\tBUSCO_FAILED (log: %s/busco.log)\n" "$sp" "$acc" "$D" >> "$REPORT"
  fi
  pigz -f "$acc.fna"
  echo "== $sp: finished $(date +%H:%M); C=${C:-?}% E=${E:-?}%; free disk $(df -h ~ | tail -1 | awk '{print $4}')"
done 3< <(tail -n +2 "${SPECIES_FILE:-$H/species_selection.tsv}")
echo "== ALL DONE"
column -t -s "$(printf '\t')" "$REPORT" 2>/dev/null || cat "$REPORT"
