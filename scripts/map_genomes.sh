#!/bin/bash
# Step 5: map the 55 panel and 500 background proteins onto each genome with Miniprot (reads compressed genomes directly).
# Usage: bash map_genomes.sh [species ...]      THREADS=4 (default); species already mapped are skipped
#   GAMMA_CHECK=1: only the gamma-crystallin proteins, onto the land mammals in gamma_check_species.tsv
set -u
H=${LENS_HOME:-$HOME/platanista_genomics}
P=$H/data/gene_panel; A=$H/analysis/miniprot; L=$H/analysis/scaffold_lengths
THREADS=${THREADS:-4}
command -v miniprot > /dev/null || { echo "miniprot not found: run  conda activate river-dolphin-lens  first"; exit 1; }
mkdir -p "$A" "$L"

if [ "${GAMMA_CHECK:-0}" = "1" ]; then
  PROT=$P/gamma_proteins.faa; LIST=$H/gamma_check_species.tsv; REPORT=$A/map_report_gamma.tsv
  awk '/^>/{keep = ($1 ~ /^>(CRYGB|CRYGC|CRYGD|CRYGS|CRYGF)$/)} keep' "$P/panel_proteins.faa" > "$PROT"
else
  PROT=$P/all_proteins.faa; LIST=$H/species_selection.tsv; REPORT=$A/map_report.tsv
  cat "$P/panel_proteins.faa" "$P/background_proteins.faa" > "$PROT"
fi
echo "proteins to map: $(grep -c '>' "$PROT")  ($PROT)"
if [ $# -gt 0 ]; then species="$*"; else species=$(tail -n +2 "$LIST" | cut -f1); fi
[ -s "$REPORT" ] || printf "species\tgenome\tseconds\tpeak_RSS_GB\talignments\n" > "$REPORT"

for sp in $species; do
  [ "$sp" = "Platanista_minor" ] && { echo "== $sp: skipped (reads only)"; continue; }
  gff=$A/$sp.gff; log=$A/$sp.log
  if [ -s "$gff" ] && grep -q "Real time" "$log" 2>/dev/null; then echo "== $sp: already mapped, skipped"; continue; fi
  g=$(ls "$H"/data/genomes/"$sp"/*.fna.gz 2>/dev/null | head -n 1)
  [ -n "$g" ] || { echo "== $sp: no genome found in data/genomes/$sp"; continue; }
  echo "== $sp: mapping started $(date +%H:%M)"
  if ! miniprot -t "$THREADS" --gff "$g" "$PROT" > "$gff.tmp" 2> "$log"; then
    echo "== $sp: MINIPROT FAILED, see $log"; rm -f "$gff.tmp"; continue
  fi
  mv "$gff.tmp" "$gff"
  zcat "$g" | awk '/^>/{if(n!="")print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{if(n!="")print n"\t"l}' > "$L/$sp.tsv"
  t=$(grep -o "Real time: [0-9.]*" "$log" | awk '{print $3}'); m=$(grep -o "Peak RSS: [0-9.]*" "$log" | awk '{print $3}')
  n=$(grep -c -P '\tmRNA\t' "$gff")
  printf "%s\t%s\t%s\t%s\t%s\n" "$sp" "$(basename "$g")" "$t" "$m" "$n" >> "$REPORT"
  echo "== $sp: done in ${t} s; peak memory ${m} GB; ${n} alignments"
done
echo "== MAPPING DONE"
cat "$REPORT"
