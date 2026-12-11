# Where the code came from, and what changed

The analyses ran on a rented server between 25 October and 19 November 2026. The server is no longer available. This
repository was rebuilt on 10 December 2026 from three records:

1. **Server copies.** The scripts folder (`scripts_v2`) and the result files were copied from the server on
   19 November 2026, with their original modification times. These are the versions that produced the results.
2. **The workflow guide of 4 November 2026.** It prints every script then in use, with its md5 fingerprint, and the
   exact commands of each step.
3. **The records of the development sessions with Claude.** These hold later changes (the RERconverge rerun of 19 November, the supplement builder of
   8 November and its later edits) and the run logs.

Fingerprints below are the first 8 characters of `md5sum`, for the files as they ran (see "Comments shortened" below).

## Scripts

| Script | Source | Fingerprint as run | Last run | Change in this repository |
|---|---|---|---|---|
| `fetch_and_busco.sh` | server copy | e8db63a1 | 25–26 Oct (main), 26 Oct (land mammals) | none (see note 1) |
| `select_background.py` | server copy | 2c12b167 | 26 Oct | none |
| `select_background_orca.py` | server copy | cf683c86 | 27 Oct | none |
| `fetch_references.py` | server copy (documented exceptions for *LIM2* and *CRYBA1* already merged) | 7cef5845 | 26 Oct | none |
| `map_genomes.sh` | server copy | a0ccbcb3 | 27 Oct | none |
| `call_genes.py` | server copy (exon-level overlap patch already merged) | 74400dd8 | 1 Nov | none |
| `h2_test.py` | guide of 4 Nov (not in the server folder) | e30bb6ae | 19 Nov, on copies of the gene calls; reproduced Table 1 | none |
| `locate_breaks.py` | server copy | f000f827 | 31 Oct | none |
| `gamma_cluster.py` | server copy | c809f6dc | 30 Oct | none |
| `ref_audit.py` | server copy | cda3b027 | 31 Oct | none |
| `check_reads.py` | server copy | eee7a8d7 | 30 Oct – 1 Nov (see note 2) | none |
| `region_report.py` | server copy | d431135e | 30 Oct – 1 Nov | none |
| `build_master_table.py` | server copy | 49b5f606 | 4 Nov | none |
| `ancestral_check.py` | server copy | a6320c79 | 8 Nov | none |
| `extract_cds.py` | server copy | 46aa8c49 | 1 Nov | none |
| `align_genes.sh` | server copy | e6327acb | 1–2 Nov | none |
| `gene_trees.py` | server copy | 6a073ad2 | 2 Nov (`DATA=NT`) | default changed to the setting used: `DATA=NT` (DNA trees, GTR+G4, `analysis/trees_nt/`); docstring updated |
| `rer_h1.R` | server copy + the edit made on the server on 19 Nov | ee954335 before the edit | 19 Nov (final rerun) | 19 Nov edit merged: `lens_all` excludes *CRYGB*, *CRYGC*, *CRYGD*, *CRYGF*; defaults changed to the settings used (`TREES=analysis/trees_nt/all_gene_trees.tsv`, `RER_OUT=analysis/rer_nt`, `NPERM=1000`) |
| `lineage_rer.R` | server copy + the edit made on the server on 19 Nov | 220738fb before the edit | 19 Nov (final rerun) | 19 Nov edit merged: the same `lens_all` exclusion |
| `relax_genes.py` | server copy (`TOLERATE_NUMERICAL_ERRORS` edit already merged) | 6da8bb58 | 3 Nov | none |
| `date_losses.py` | server copy | 7e2f1ee9 | 4 Nov | none |
| `commands_reference.sh` | guide of 4 Nov | 8e144cf8 | one-off commands, Oct | none |
| `supplement/build_supplement.py`, `panel_evidence.py` | session record of 8 Nov | – | 8 Nov; workbook edited 19–20 Nov | later edits merged (see below); input paths changed from the working copies to `$LENS_HOME` |
| `pipeline_commands.sh` | new | – | – | collects the commands of every step from the guide, the logs and the session records |

With the defaults above, running a script without environment variables gives the settings of the final run. The
commands in `pipeline_commands.sh` still set them explicitly, as they were typed at the time.

### Supplement builder

The builder written on 8 November reproduced the first workbook cell for cell, apart from Table S5c, which was added to
the workbook afterwards. The edits made to the workbook on 19–20 November are now part of the builder:
- Table S5c (false-break rates with ancestral versus orca proteins), read from `ancestral_vs_orca_background.tsv`;
- land-mammal BUSCO scores (S1), read from `gamma_check_qc.tsv`;
- final *LIM2* and *CRYBA1* reference proteins (S2), read from the final `panel_references.tsv`, with the *CRYBA1* note;
- platform, run size and BioSample of SRR11431927 and SRR11430609 (S3), from the SRA run records;
- software versions IQ-TREE 3.1.4, R 4.5.3 and PAML 4.10.10 (S4);
- the false-break column name and description (S5a);
- the RERconverge rerun without the γ-cluster genes (S8a values and note; S8b and S8c read from the rerun files);
- RELAX permutation p-values 0.013 and 0.027 (S9a); PAML version (S10).

Run on copies of the result files, the rebuilt builder gives the same value in every cell of
`Supplementary_Tables_S1-S10_v2.xlsx`. Two cells, the human target lengths of *LIM2* and *CRYBA1* in S2, are now stored as
text like the rest of that column instead of as numbers. Tables S3, S4, S8a, S9a and S10 are small summary tables that
were typed from the result files named in their descriptions, with the paper's rounding; they are kept as typed.

### Comments shortened (11 December 2026)

Header comments and docstrings were cut to short usage notes, and three view-only commands (a protein comparison and
disk and memory checks) were dropped from `commands_reference.sh`. Nothing else changed: each Python script parses to
the same code as before (docstrings aside), and every non-comment line of the shell and R scripts is unchanged.

### Table S2 references checked (11 December 2026)

The references in `panel_evidence.py` that were marked for checking were checked against Crossref and PubMed. Two
titles were corrected (Mackay et al. 2002; Wen et al. 2001). The source for the human CRYGF pseudogene changed from
Héon et al. (1999), which does not say so, to Brakenhoff et al. (1990). RetNet's access date was added.

## Dropped (dead ends, or superseded)

- `call_genes_v1.py`, `patch_callgenes.py`, `patch_overrides.py`: patch scripts, already applied to `call_genes.py` and
  `fetch_references.py`.
- `list_isoforms.py`: a one-off listing of isoforms used to decide the reference exceptions.
- `check_inserts.py`: an early check of two breaks against over-long orca models; replaced by `ref_audit.py`.
- Protein gene trees (`DATA=AA`, LG+G4, `analysis/trees/`) and the first RERconverge run on them: most genes were
  excluded by RERconverge, so DNA trees were used. The option is still in `gene_trees.py` but is no longer the default.
- The RERconverge run of 2 November with the γ-cluster genes in `lens_all` (kept on the server as `*.with_gamma`).
- The separate γS control run (`TAG=_gammaS`) proposed on 31 October: it is not among the server results. The γS
  control result on the server comes from the light-gene runs (`TAG=_light`, Step 13), which carried the same decoy.

## Notes, and what could not be recovered

1. **`fetch_and_busco.sh`.** The copy printed in the 4 November guide (fingerprint c41c916d) adds a 40 GB free-disk
   check and memory logging with `/usr/bin/time`. The server copy has neither, and the memory logging never produced
   output: `peak_memory_GB` is NA for every genome in `genome_qc_full.tsv`. The server copy is used here. It was last
   modified on 26 October, just before the land-mammal run. The copy used for the main run of 25–26 October was not
   kept; it wrote the same log lines.
2. **`check_reads.py`.** The read checks of 28–29 October (narwhal, vaquita, Yangtze finless porpoise, the first
   *P. gangetica* runs, the 400-million-pair run and the *P. minor* run) used an earlier version of this script, which
   was not kept. The version here (30 October) uses the same thresholds as stated in the Methods (4 reads; 20% and 80%;
   MAPQ 20; 3% mismatches). It adds the `BREAKS`, `TAG`, `REGIONS` and `DECOY_FASTA` options and changes the printed
   summary line. Whether anything else changed cannot be checked.
3. **Species lists.** `species_selection.tsv` and `gamma_check_species.tsv` were not among the server copies. They were
   rebuilt from `genome_qc_full.tsv`, `gamma_check_qc.tsv` and the order in the BUSCO log. The column headers and the
   land-mammal role label are reconstructed. The scripts skip the header and do not use the role of land mammals.
4. **Two γ-crystallin reference proteins.** The command that downloaded cow γA (NP_001230499.1) and the orca γB-like
   protein (XP_012387347.2) was not recorded. `pipeline_commands.sh` fetches the same accessions with NCBI E-utilities.
5. **Light-gene read runs (`TAG=_light`).** The loop was not recorded. Its settings are recorded in `light_reads.log`:
   all *P. gangetica* breaks, the γ region, the *Inia* γS decoy, and 100 and 200 million read pairs. The loop in
   `pipeline_commands.sh` is rebuilt from that log.
6. **`relax_genes.py`** was saved on the server one minute after the last RELAX run finished. It is the version printed
   in the guide, and nothing records what, if anything, changed in that minute.
7. **RERconverge** was installed from GitHub (version 0.3.0). The commit was not recorded.
8. **Not part of this code:** the figures and the main-text tables, which were made separately from the result files.
