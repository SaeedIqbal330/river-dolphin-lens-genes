# river-dolphin-lens-genes

Code for the 25-genome study of lens-gene decay in river cetaceans: *Have lens genes decayed convergently across the
independently evolved freshwater cetaceans, or only in* Platanista, *the one river dolphin without a functional lens?*

Muhammad Saeed Iqbal and Aqsa Ikram. Manuscript submitted to the Journal of Mammalian Evolution.

This repository contains every script behind the manuscript and Supplementary Tables S1–S10, in the versions that
produced the results. No genomes or reads are stored here:
all data are public, and the scripts download what they need.

## The study in brief

| Part | What | Size |
|---|---|---|
| Genomes | 23 cetaceans, hippopotamus and cow (Table S1); 4 land mammals for the γ-crystallin comparison; *Platanista minor* from raw reads | 25 + 4 assemblies |
| Lens panel | 16 core genes, 5 γ-crystallins, 3 secondary genes, *CRYAB* as control | 25 genes |
| Light-detection panel | 20 rod and visual-cycle genes; 10 cone genes as positive controls | 30 genes |
| Background | BUSCO genes complete and single-copy in all 25 genomes, as real orca proteins | 500 genes |
| Validation | Break location, reference audit, raw reads from the genome animal, a second animal and *P. minor*, assembly-gap rule | 10 read sets (Table S3) |
| Evolution | RERconverge (H1), HyPhy RELAX, codeml dating | 555 genes |

## Repository contents

```
README.md                  this file
CHANGES.md                 where each script came from, what was merged, what was dropped, what could not be recovered
LICENSE                    MIT
envs/                      conda environment files (versions of Table S4) and lock/ (full package lists as run)
data/
  species_selection.tsv    the 26 species: 25 genomes + P. minor (species, accession, role, habitat)
  gamma_check_species.tsv  the 4 land mammals of the γ-crystallin comparison
  species_tree.nwk         fixed species tree (topology from McGowen et al. 2020a)
  gene_panel/              lens_panel.tsv, light_panel.tsv (inputs); panel_references.tsv, background_genes.tsv,
                           background_genes.ancestral.tsv (the references and background genes chosen in Steps 3-4)
scripts/                   all pipeline scripts (see the table below)
  pipeline_commands.sh     every command, in order, with the settings used (run block by block)
  commands_reference.sh    one-off commands for genome choice, P. minor, the BUSCO gene set and the QC table
  supplement/              build_supplement.py and panel_evidence.py (Tables S1-S10)
```

## Requirements

- Linux with [Miniforge](https://github.com/conda-forge/miniforge) (conda and mamba), plus `pigz`, `unzip`, `wget`,
  `curl` and `tmux` from the system (`sudo apt install pigz unzip wget curl tmux` on Ubuntu).
- The analyses ran on an 8-core server with 23 GB of memory, a 15 GB swap file and 290 GB of disk. Miniprot needs up
  to about 23 GB of memory for the largest genomes. Genomes are downloaded and checked one at a time, then compressed.
- Internet access to NCBI (NCBI Datasets, E-utilities, SRA streaming with `fastq-dump`).

### Conda environments (versions as in Table S4)

```bash
conda env create -f envs/river-dolphin-lens.yml     # most steps
conda env create -f envs/river-dolphin-busco.yml    # BUSCO only
conda env create -f envs/phylo.yml                  # IQ-TREE and codeml (called from the main environment)
conda env create -f envs/rer.yml && conda activate rer && bash envs/install_rerconverge.sh
conda env create -f envs/supplement.yml             # pandas + openpyxl, for the supplement builder
```

| Software | Version | Environment |
|---|---|---|
| NCBI Datasets | 18.39.0 | river-dolphin-lens |
| BUSCO | 6.1.0 (cetartiodactyla_odb10, 2024-01-08) | river-dolphin-busco |
| Miniprot | 0.18-r281 | river-dolphin-lens |
| SRA Toolkit (fastq-dump) | 3.4.1 | river-dolphin-lens |
| minimap2 | 2.31-r1302 | river-dolphin-lens |
| SAMtools | 1.24 | river-dolphin-lens |
| Biopython | 1.88 | river-dolphin-lens |
| MACSE | 2.07 | river-dolphin-lens |
| HyPhy | 2.5.103 | river-dolphin-lens |
| IQ-TREE | 3.1.4 | phylo |
| PAML (codeml) | 4.10.10 | phylo |
| R / RERconverge | 4.5.3 / 0.3.0 (GitHub: nclark-lab/RERconverge) | rer |

`envs/lock/` holds the complete package list of each environment as it was when the analyses ran.

## Project folder

Every script reads the project folder from `LENS_HOME` (default `~/platanista_genomics`), so nothing else needs
editing. Scripts are run from `$LENS_HOME/scripts_v2`.

```bash
export LENS_HOME=~/platanista_genomics          # also add this line to ~/.bashrc
mkdir -p $LENS_HOME/{scripts_v2,data/genomes,data/gene_panel,analysis,busco_summaries}
cp scripts/*.py scripts/*.sh scripts/*.R $LENS_HOME/scripts_v2/ && cp -r scripts/supplement $LENS_HOME/scripts_v2/
cp data/species_selection.tsv data/gamma_check_species.tsv $LENS_HOME/
cp data/species_tree.nwk $LENS_HOME/data/
cp data/gene_panel/lens_panel.tsv data/gene_panel/light_panel.tsv $LENS_HOME/data/gene_panel/
```

Outputs named in the Supplementary Tables:

| Folder or file (under `$LENS_HOME`) | Contents | Tables |
|---|---|---|
| `busco_summaries/genome_qc_full.tsv`, `gamma_check_qc.tsv` | BUSCO scores of every genome | S1 |
| `data/gene_panel/panel_references.tsv` | Reference protein of each panel gene | S2 |
| `analysis/gene_calls/` | Gene calls, false-break rates, selected alignments, ancestral vs orca baselines | S5a–c |
| `analysis/breaks/`, `analysis/reference_audit*.tsv` | Break positions; reference audit | S6 |
| `analysis/reads/` | Read checks per species and run; region reports | S3, S6 |
| `analysis/gamma/` | γ-crystallin cluster by position, and its breaks | S7 |
| `analysis/final/` | Final calls: `candidate_losses_all_species.tsv`, `master_platanista.tsv` | S6 |
| `analysis/aln/`, `analysis/trees_nt/` | Codon alignments; gene trees (branch lengths on the fixed tree) | |
| `analysis/rer_nt/` | RERconverge results, calibration, lineage view | S8a–c |
| `analysis/relax_platanista/` | RELAX results and branch dN/dS | S9a–b |
| `analysis/dating/` | codeml dating | S10 |

## Steps, in order

The exact commands, with every setting used, are in `scripts/pipeline_commands.sh`. All Python scripts run in
`river-dolphin-lens` unless stated otherwise.

| Step | Script | What it does | Main inputs | Main outputs |
|---|---|---|---|---|
| 1 | `commands_reference.sh` (blocks) | Lists cetacean assemblies and keeps the most contiguous per species; finds outgroup and land-mammal genomes; downloads the *P. minor* assembly (CNCB) and the BUSCO gene set; BUSCO on *P. minor*; builds the full QC table | NCBI, CNCB | `species_best.txt`, `busco_downloads/`, `busco_summaries/genome_qc_full.tsv` |
| 2 | `fetch_and_busco.sh` | Downloads each genome, runs BUSCO (genome mode, cetartiodactyla_odb10, `--miniprot`, offline, 6 threads), keeps the summary and full table, compresses the genome; safe to rerun | `species_selection.tsv`, `gamma_check_species.tsv` | `data/genomes/<Species>/`, `busco_summaries/genome_qc.tsv`, `gamma_check_qc.tsv` |
| 3 | `fetch_references.py` | One reference protein per panel gene: the isoform closest in length (within 10%) to the longest curated human protein, from orca → bottlenose dolphin → cow → human (cow → human for γ-crystallins and cone genes); low-quality and partial models skipped; documented exceptions *LIM2* (173 aa) and *CRYBA1* (215 aa, 2%) | `lens_panel.tsv`, `light_panel.tsv` | `panel_proteins.faa`, `panel_references.tsv` |
| 4a | `select_background.py` | First background set: 500 BUSCO genes complete and single-copy in all 25 genomes, 50–4,000 aa, seed 20261026, as BUSCO's ancestral proteins (kept for the comparison in Step 15) | BUSCO full tables, gene set | `background_*.tsv/.faa`, later renamed `*.ancestral.*` |
| 4b | `select_background_orca.py` | Final background: the same rules with real orca RefSeq proteins (within 25% of the BUSCO protein length) | orca annotation (GCF_937001465.1) | `background_genes.tsv`, `background_proteins.faa` |
| 5 | `map_genomes.sh` | Maps the 555 proteins onto every genome with Miniprot; γ-crystallin proteins only for the land mammals (`GAMMA_CHECK=1`) | proteins, genomes | `analysis/miniprot/<Species>.gff`, `scaffold_lengths/` |
| 6 | `call_genes.py` | One gene per locus (best identity × coverage; conflicts only if coding exons overlap; panel and background assigned separately); MISSING / INCOMPLETE (< 80% aligned; at a scaffold end within 5 kb: uncertain) / DISRUPTED (frameshift or premature stop) / INTACT; false-break rate per genome from its background genes | Miniprot GFFs | `analysis/gene_calls/` (Tables S5a, S5b) |
| 7 | `h2_test.py` | H2: disrupted core lens genes per genome against its own false-break rate (Poisson, Holm); robustness without the three noisiest toothed-whale genomes; validated test | gene calls | printed (Table 1) |
| 8 | `locate_breaks.py` | Remaps candidate genes in residue-alignment mode and decodes every frameshift and stop: residue, exon, chromosome position; codons split by introns rejoined; severity (severe ≥ 40% of the protein after the first break, moderate 10–40%, tail < 10%) | gene calls | `analysis/breaks/` |
| 9 | `gamma_cluster.py` | Names γ-crystallin loci by position in the conserved cluster (F–D–C–B-like–B–A) in 29 genomes and calls each one | six γ proteins | `analysis/gamma/` (Table S7) |
| 10 | `ref_audit.py` | Aligns every reference with the curated human protein and flags breaks inside reference-only stretches (reference artefacts) | references, breaks | `analysis/reference_audit*.tsv` |
| 11 | `check_reads.py` | Streams reads from the SRA, maps them (minimap2) to assembly windows around each break, keeps near-perfect alignments (MAPQ ≥ 20, ≤ 3% mismatches) and judges each break: SUPPORTED / MIXED / CONTRADICTED / LOW_COVERAGE (< 4 reads); *P. minor* reads are mapped onto the *P. gangetica* windows | breaks, SRA runs | `analysis/reads/<Species>/<run>.checks.tsv` |
| 12–13 | `check_reads.py`, `region_report.py` | γD deletion test: *Platanista* reads against the whole γ region plus the *Inia* γD gene as a decoy, with read depth and clipped reads across the region; controls: *Inia* reads (must find γD) and the *Inia* γS gene (must be found); the light-gene break *CNGB1* checked in the same runs | γ breaks, decoys | `analysis/reads/Platanista_gangetica_gamma/`, `_light/` |
| 14 | `build_master_table.py` | Final call per candidate loss: reference artefact > assembly gap (any N within 50 bp) > not fixed (most reads disagree in any animal) > confirmed; *P. minor* tests sharing only | all of the above | `analysis/final/` (Table S6) |
| 15 | `ancestral_check.py` | False-break rates with the ancestral background proteins, beside the orca rates | Step 4a files | `analysis/gene_calls/ancestral_vs_orca_background.tsv` (Table S5c) |
| 16 | `extract_cds.py`, `align_genes.sh`, `gene_trees.py` | Coding sequences of the 555 genes; MACSE codon alignments (internal stops → NNN, frameshifts → gaps); IQ-TREE branch lengths on the fixed species tree (GTR+G4, `-te`, `--keep-ident`, topology checked) | selected alignments, genomes | `analysis/cds/`, `analysis/aln/`, `analysis/trees_nt/` |
| 17 | `rer_h1.R`, `lineage_rer.R` (rer) | H1 with RERconverge: expected branch rates from the background genes only; freshwater terminal branches as foreground (run A: all five; run B: without *Platanista*); each set against the background (AUC, Wilcoxon); 1,000 permulations (ccLegacy, seed 20261102); calibration with 200 random background sets; per-branch view. `lens_all` excludes the γ-cluster genes *CRYGB*, *CRYGC*, *CRYGD* and *CRYGF* | `trees_nt/all_gene_trees.tsv` | `analysis/rer_nt/` (Tables S8a–c) |
| 18 | `relax_genes.py` | HyPhy RELAX (Minimal models) with the *Platanista* branch as test, every gene; set enrichment against background (one-sided Fisher) and dN/dS shift (10,000 permutations) | codon alignments | `analysis/relax_platanista/` (Tables S9a–b) |
| 19 | `date_losses.py` | codeml branch models (M0, two-ratio, ω₁ = 1; F3×4) and the Meredith et al. (2009) fraction of the *Platanista* branch spent neutral; time = fraction × 26–34 Ma | codon alignments | `analysis/dating/dating.tsv` (Table S10) |
| 20 | `supplement/build_supplement.py` (supplement) | Builds the Supplementary Tables workbook from the result files | result files above | `supplement/Supplementary_Tables_S1-S10.xlsx` |

Notes:
- RERconverge reports no rates for gene trees whose topology it marks as discordant with the master tree (143 genes on
  these data), so the set tests use 12 core lens genes and 373 background genes.
- Steps 2, 5, 8, 11–13 and 16–19 are long; run them inside `tmux`. Every long script skips work already done, so it
  can be restarted after an interruption.
- NCBI updates annotations over time. Rerunning Step 3 or 4b later can return different protein models; the choices
  used are recorded in `data/gene_panel/panel_references.tsv` and `background_genes.tsv`.

## Data

Genome assemblies: `data/species_selection.tsv`, `data/gamma_check_species.tsv` and Table S1. *P. minor*:
assembly GWHEUUM00000000.1 (CNCB; 73.8% BUSCO, not analysed) and raw reads SRR11431927.

Read sets used to validate candidate losses (Table S3):

| Species | Run | Animal | Platform | Read pairs used |
|---|---|---|---|---|
| *Platanista gangetica* | SRR39498552 | genome animal | Illumina HiSeq X Ten | 400 million |
| *Platanista gangetica* | SRR13005646 | second animal | Illumina NovaSeq 6000 | whole run |
| *Platanista minor* | SRR11431927 | one animal (Indus) | Illumina HiSeq 2500 | whole run (position-sorted) |
| *Monodon monoceros* | SRR8568866 / SRR26534354 | genome / second animal | HiSeq X Ten / NovaSeq 6000 | 100 million |
| *Phocoena sinus* | SRR15435903 / SRR15435913 | genome / second animal | NovaSeq 6000 / HiSeq X Ten | 100 million |
| *Neophocaena a. asiaeorientalis* | SRR6923834 / SRR4292240 | Yangtze animals | HiSeq 2000 / Genome Analyzer | 100 million |
| *Inia geoffrensis* | SRR11430609 | one animal | Illumina HiSeq 2500 | 50 million (γD control) |

## Where the code came from

The analyses ran on a rented server that is no longer available. The scripts here are the server copies, taken from
the server in November 2026, with the later fixes merged in; `CHANGES.md` lists the source of each script, every
difference from the copy that ran, and what could not be recovered.

## License

MIT (see `LICENSE`).
