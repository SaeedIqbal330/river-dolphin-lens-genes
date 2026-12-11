#!/bin/bash
# Every command of the study, in order, with the settings used. A reference list: run it block by block (long steps
# in tmux), not as a whole. Step numbers match the README; reconstructed commands are marked.
exit 0   # safety stop: this file is a list of commands, not a program

# Step 0. Project folder (every script reads LENS_HOME; default ~/platanista_genomics)
export LENS_HOME=~/platanista_genomics            # add this line to ~/.bashrc
mkdir -p $LENS_HOME/{scripts_v2,data/genomes,data/gene_panel,analysis,busco_summaries}
cd /path/to/river-dolphin-lens-genes              # this repository
cp scripts/*.py scripts/*.sh scripts/*.R $LENS_HOME/scripts_v2/ && cp -r scripts/supplement $LENS_HOME/scripts_v2/
cp data/species_selection.tsv data/gamma_check_species.tsv $LENS_HOME/
cp data/species_tree.nwk $LENS_HOME/data/
cp data/gene_panel/lens_panel.tsv data/gene_panel/light_panel.tsv $LENS_HOME/data/gene_panel/
# conda environments: see envs/ (river-dolphin-lens, river-dolphin-busco, phylo, rer)

# Step 1. Genome choice, P. minor and the BUSCO gene set: the Step 1 blocks of commands_reference.sh

# Step 2. Download the genomes and run BUSCO
cd $LENS_HOME/scripts_v2
bash fetch_and_busco.sh 2>&1 | tee -a fetch_and_busco.log
SPECIES_FILE=$LENS_HOME/gamma_check_species.tsv REPORT=$LENS_HOME/busco_summaries/gamma_check_qc.tsv bash fetch_and_busco.sh 2>&1 | tee gamma_check.log
# then the full QC table (genome_qc_full.tsv): see commands_reference.sh

# Step 3. Reference proteins for the 55 panel genes
cd $LENS_HOME/scripts_v2
python3 -u fetch_references.py | tee fetch_references.log

# Step 4. Background genes
# 4a. with BUSCO's ancestral proteins (kept for Table S5c)
python3 select_background.py
# 4b. with real orca proteins (final)
mkdir -p $LENS_HOME/data/orca_annotation && cd $LENS_HOME/data/orca_annotation
datasets download genome accession GCF_937001465.1 --include gff3,protein --filename orca_annot.zip
unzip -o -q orca_annot.zip
cd $LENS_HOME/scripts_v2 && python3 select_background_orca.py

# Step 5. Map the 555 proteins onto every genome (Miniprot)
THREADS=6 bash map_genomes.sh Orcinus_orca          # test on one genome first
THREADS=6 bash map_genomes.sh 2>&1 | tee map_all.log
GAMMA_CHECK=1 THREADS=6 bash map_genomes.sh         # land mammals, gamma-crystallin proteins only

# Step 6. Gene calls and false-break rates
python3 call_genes.py | tee call_genes.log

# Step 7. H2 test (Table 1)
python3 h2_test.py
EXCLUDE=Monodon_monoceros,Phocoena_sinus,Lipotes_vexillifer python3 h2_test.py

# Step 8. Locate every break
EXTRA=Platanista_gangetica:CNGB1,Inia_geoffrensis:CNGB1,Lipotes_vexillifer:ABCA4 THREADS=6 python3 locate_breaks.py --controls > locate_breaks_v5.log

# Step 9. The gamma-crystallin cluster
# gamma proteins: cow F, D, C, B from the panel; cow A (NP_001230499.1) and orca B-like (XP_012387347.2)
cd $LENS_HOME/data/gene_panel
# (download reconstructed: same accessions, but the original command was not recorded)
for acc in NP_001230499.1 XP_012387347.2; do
  curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=$acc&rettype=fasta&retmode=text" > g_$acc.faa; sleep 1
done
{ awk '/^>/{p = ($1 ~ /^>(CRYGF|CRYGD|CRYGC|CRYGB)$/)} p' panel_proteins.faa
  awk '/^>NP_001230499.1/{print ">CRYGA"; p=1; next} /^>/{p=0} p' g_*.faa
  awk '/^>XP_012387347.2/{print ">CRYGBL"; p=1; next} /^>/{p=0} p' g_*.faa; } > gamma_cluster_proteins.faa
cd $LENS_HOME/scripts_v2 && THREADS=6 python3 -u gamma_cluster.py | tee gamma_cluster_v2.log    # also writes gamma_breaks.tsv

# Step 10. Reference audit
python3 ref_audit.py | tee ref_audit.log

# Step 11. Read checks (reads streamed from the SRA)
cd $LENS_HOME/scripts_v2
# 11a. genome animal and second animal of each species with candidate losses
for job in "Platanista_gangetica SRR39498552" "Platanista_gangetica SRR13005646" \
           "Monodon_monoceros SRR8568866" "Monodon_monoceros SRR26534354" \
           "Phocoena_sinus SRR15435903" "Phocoena_sinus SRR15435913" \
           "Neophocaena_asiaeorientalis SRR6923834" "Neophocaena_asiaeorientalis SRR4292240"; do
  THREADS=6 python3 check_reads.py $job 100000000 || echo "FAILED: $job"
done 2>&1 | tee read_checks.log
# 11b. deeper run for the Platanista genome animal
THREADS=6 python3 check_reads.py Platanista_gangetica SRR39498552 400000000 2>&1 | tee read_check_pgan_deep.log
# 11c. P. minor reads on the P. gangetica windows; the run is position-sorted, so it is streamed in full (131.8 M pairs)
THREADS=6 python3 check_reads.py Platanista_gangetica SRR11431927 2000000000 2>&1 | tee read_check_pminor.log

# Step 12. The gamma-D deletion in reads (decoy: the Inia gamma-D gene)
cd $LENS_HOME
python3 - << 'EOF'
import gzip, glob
gz = glob.glob("data/genomes/Inia_geoffrensis/*.fna.gz")[0]; seq, on = [], False
with gzip.open(gz, "rt") as f:
    for line in f:
        if line.startswith(">"):
            if on: break
            on = line[1:].split()[0] == "CM070904.1"; continue
        if on: seq.append(line.strip())
s = "".join(seq)[106015745 - 1:106017376]
open("data/gene_panel/inia_CRYGD_gene.fa", "w").write(">IniaCRYGD\n" + s + "\n")
print("Inia gamma D gene:", len(s), "bp; N bases:", s.upper().count("N"))
EOF
cd $LENS_HOME/scripts_v2
REG=JBLRPT010000008.1:30225000-30268000
GOPTS="BREAKS=$LENS_HOME/analysis/gamma/gamma_breaks.tsv TAG=_gamma REGIONS=$REG DECOY_FASTA=$LENS_HOME/data/gene_panel/inia_CRYGD_gene.fa THREADS=6"
env $GOPTS python3 check_reads.py Platanista_gangetica SRR11430609 50000000 > gamma_control.log 2>&1   # positive control: Inia reads
env TAG=_gamma python3 region_report.py Platanista_gangetica SRR11430609 $REG
for job in "SRR13005646 100000000" "SRR39498552 200000000" "SRR11431927 2000000000"; do
  set -- $job
  env $GOPTS python3 check_reads.py Platanista_gangetica $1 $2 || echo "FAILED: $1"
  env TAG=_gamma python3 region_report.py Platanista_gangetica $1 $REG
done 2>&1 | tee gamma_reads.log

# Step 13. Light-gene breaks (CNGB1) in reads, with the gamma-S control
# decoy: the Inia gamma-S gene (CM070903.1:82154187-82159726), position taken from the gene calls
cd $LENS_HOME
python3 - << 'EOF'
import gzip, glob
for l in open("analysis/gene_calls/gene_status.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "Inia_geoffrensis" and f[1] == "CRYGS": st, sc, a, b = f[4], f[5], int(f[6]), int(f[7])
print("Inia CRYGS:", st, sc, a, b)
gz = glob.glob("data/genomes/Inia_geoffrensis/*.fna.gz")[0]; seq, on = [], False
with gzip.open(gz, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            if on: break
            on = line[1:].split()[0] == sc; continue
        if on: seq.append(line.strip())
s = "".join(seq)[a - 1:b]
open("data/gene_panel/inia_CRYGS_gene.fa", "w").write(">IniaCRYGS\n" + s + "\n")
print("Inia gamma S gene:", len(s), "bp; N bases:", s.upper().count("N"))
EOF
# (loop reconstructed from the settings recorded in light_reads.log)
cd $LENS_HOME/scripts_v2
REG=JBLRPT010000008.1:30225000-30268000
for job in "SRR13005646 100000000" "SRR39498552 200000000"; do
  set -- $job
  env TAG=_light REGIONS=$REG DECOY_FASTA=$LENS_HOME/data/gene_panel/inia_CRYGS_gene.fa THREADS=6 \
      python3 check_reads.py Platanista_gangetica $1 $2 || echo "FAILED: $1"
  env TAG=_light python3 region_report.py Platanista_gangetica $1 $REG
done 2>&1 | tee light_reads.log
# Inia CNGB1 stop: a reference artefact (Step 10), so not read-checked

# Step 14. Final calls and master tables
python3 -u build_master_table.py | tee master_table.log

# Step 15. False-break rates with the ancestral proteins (Table S5c)
THREADS=6 python3 -u ancestral_check.py | tee ancestral_check.log

# Step 16. Coding sequences, codon alignments, gene trees
python3 -u extract_cds.py | tee extract_cds.log      # call_genes.py has already written selected_bg_<species>.gff
bash align_genes.sh LENEP                             # one small gene first
JOBS=6 bash align_genes.sh 2>&1 | tail -5
python3 gene_trees.py LENEP                           # trial (DNA trees are the default)
DATA=NT JOBS=6 python3 -u gene_trees.py | tee gene_trees_nt.log

# Step 17. H1 with RERconverge (rer environment)
conda activate rer          # RERconverge installed with envs/install_rerconverge.sh
cd $LENS_HOME/scripts_v2
TREES=$LENS_HOME/analysis/trees_nt/all_gene_trees.tsv RER_OUT=$LENS_HOME/analysis/rer_nt NPERM=1000 Rscript rer_h1.R > rer_h1_nt_v2.log 2>&1 \
  && RER_OUT=$LENS_HOME/analysis/rer_nt Rscript lineage_rer.R > lineage_rer_v2.log 2>&1
conda activate river-dolphin-lens

# Step 18. RELAX on the Platanista branch
python3 relax_genes.py LGSN CRYAA                     # trial
JOBS=6 python3 -u relax_genes.py | tee relax_platanista.log

# Step 19. Dating (codeml branch models)
python3 date_losses.py LGSN                           # trial
JOBS=6 python3 -u date_losses.py | tee date_losses.log

# Step 20. Supplementary Tables S1-S10
conda activate supplement                             # envs/supplement.yml (pandas and openpyxl)
cd $LENS_HOME/scripts_v2 && python3 supplement/build_supplement.py
