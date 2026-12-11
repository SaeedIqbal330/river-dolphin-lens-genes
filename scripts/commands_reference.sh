# One-off commands for Steps 1-2 and the gene panels (reference only: run block by block, in river-dolphin-lens unless noted).

# Step 1: every cetacean assembly on NCBI, then the most contiguous per species
cd $LENS_HOME
datasets summary genome taxon cetacea --as-json-lines | dataformat tsv genome --fields accession,organism-name,assminfo-level,assmstats-total-sequence-len,assmstats-scaffold-n50 > cetacean_assemblies.tsv
datasets summary genome taxon cetacea --assembly-source refseq --as-json-lines | dataformat tsv genome --fields accession,organism-name,assminfo-level,assmstats-total-sequence-len,assmstats-scaffold-n50 > cetacean_refseq.tsv
awk -F'\t' 'NR>1 { if (!($2 in b) || $5+0 > n[$2]+0) { b[$2]=sprintf("%-32s %-14s %-11s %5.2f Gb  N50 %8.2f Mb", $2, $1, $3, $4/1e9, $5/1e6); n[$2]=$5 } } END { for (s in b) print b[s] }' cetacean_assemblies.tsv | sort > species_best.txt

# Step 1: outgroup and land-mammal reference genomes
for sp in "Hippopotamus amphibius" "Bos taurus" "Homo sapiens" "Sus scrofa" "Ovis aries" "Canis lupus familiaris"; do
  echo "== $sp"; datasets summary genome taxon "$sp" --reference --as-json-lines | dataformat tsv genome --fields accession,organism-name,assminfo-level,assmstats-scaffold-n50; done

# Step 1: P. minor assembly from CNCB
mkdir -p $LENS_HOME/data/genomes/Platanista_minor && cd $LENS_HOME/data/genomes/Platanista_minor
URL="https://download.cncb.ac.cn/gwh/Animals/Platanista_minor_PlMin_GML_GY_GWHEUUM00000000.1/GWHEUUM00000000.1.genome.fasta.gz"
until wget -c --tries=20 --waitretry=15 --timeout=60 --retry-connrefused "$URL" -O GWHEUUM00000000.1.genome.fasta.gz; do sleep 30; done
gzip -t GWHEUUM00000000.1.genome.fasta.gz && zcat GWHEUUM00000000.1.genome.fasta.gz | grep -c ">"     # expect 169139

# Step 1: the BUSCO gene set, downloaded by hand (BUSCO then runs offline)
mkdir -p $LENS_HOME/busco_downloads/lineages && cd $LENS_HOME/busco_downloads/lineages
until wget -c --tries=20 --waitretry=15 --timeout=60 --retry-connrefused https://busco-data.ezlab.org/v5/data/lineages/cetartiodactyla_odb10.2024-01-08.tar.gz; do sleep 20; done
tar -xzf cetartiodactyla_odb10.2024-01-08.tar.gz

# Step 1: BUSCO on P. minor
conda activate river-dolphin-busco
cd $LENS_HOME/data/genomes/Platanista_minor && pigz -dk GWHEUUM00000000.1.genome.fasta.gz
busco -i GWHEUUM00000000.1.genome.fasta -o busco_Platanista_minor -m genome -l $LENS_HOME/busco_downloads/lineages/cetartiodactyla_odb10 -c 6 --miniprot --offline -f
conda activate river-dolphin-lens

# Step 1: P. minor raw reads (position-sorted, 2 x 250 bp, about 27x)
vdb-dump --info SRR11431927

# Full QC table, after Step 2 (adds role, habitat and the 90% flag)
cd $LENS_HOME; S=busco_summaries
{ printf "species\taccession\trole\thabitat\tcomplete_pct\tfragmented_pct\tmissing_pct\tstop_in_complete_pct\tpeak_memory_GB\tpasses_90pct\tstatus\n"
  awk -F'\t' 'NR==FNR { if (FNR>1) { role[$1]=$3; hab[$1]=$4 } next }
              FNR>1 { f = "busco_summaries/" $1 "_time.log"; mem = "NA"
                      while ((getline l < f) > 0) if (l ~ /Maximum resident/) { n = split(l, a, " "); mem = sprintf("%.1f", a[n]/1048576) }
                      close(f); pass = ($3 ~ /^[0-9.]+$/) ? (($3 >= 90) ? "yes" : "NO") : "-"
                      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", $1, $2, role[$1], hab[$1], $3, $4, $5, $6, mem, pass, $7 }' species_selection.tsv $S/genome_qc.tsv
  printf "Platanista_minor\tGWHEUUM00000000.1\tfocal\tfreshwater\t73.8\t10.1\t16.0\t6.4\tNA\tNO\treads only (run separately)\n"; } > $S/genome_qc_full.tsv

# Gene panels: ortholog checks (same loop for the light-detection genes)
for sp in "Bos taurus" "Hippopotamus amphibius kiboko" "Orcinus orca" "Tursiops truncatus"; do
  echo "== $sp"
  datasets summary gene symbol CRYAA CRYBA1 CRYBA2 CRYBA4 CRYBB1 CRYBB2 CRYBB3 CRYGB CRYGC CRYGD CRYGF CRYGS BFSP1 BFSP2 MIP LIM2 GJA3 GJA8 LGSN LENEP FOXE3 CRYGN HSF4 TDRD7 CRYAB \
    --taxon "$sp" --as-json-lines | dataformat tsv gene --fields symbol,gene-id,description
done > lens_gene_check2.txt

# Panel files are tab-separated (gene, group, tier, reference species); check the column count:
awk -F'\t' '{print NF}' data/gene_panel/lens_panel.tsv | sort | uniq -c       # expect: 26 4
