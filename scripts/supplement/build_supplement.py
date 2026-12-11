#!/usr/bin/env python3
"""Step 20: build Supplementary Tables S1-S10 (one Excel workbook) from the result files under $LENS_HOME.

S3, S4, S8a, S9a and S10 are small tables typed from the result files named in each sheet; the gene-panel evidence (S2)
is in panel_evidence.py.
Usage: python3 build_supplement.py        (needs pandas and openpyxl)
Output: $LENS_HOME/supplement/Supplementary_Tables_S1-S10.xlsx (SUPP_OUT=<file> to change)
"""
import os, sys
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_evidence import rows as panel_rows, FULL_REFS

H = os.environ.get("LENS_HOME", os.path.expanduser("~/platanista_genomics"))
BS, GP, AN = f"{H}/busco_summaries/", f"{H}/data/gene_panel/", f"{H}/analysis/"
OUT = os.environ.get("SUPP_OUT", f"{H}/supplement/Supplementary_Tables_S1-S10.xlsx")
NAVY = "1F3A5F"
F = lambda **k: Font(name="Arial", **k)
thin = Side(style="thin", color="C9D1DB")

COMMON = {"Platanista_gangetica": "Ganges river dolphin", "Platanista_minor": "Indus river dolphin", "Lipotes_vexillifer": "Baiji",
          "Inia_geoffrensis": "Amazon river dolphin", "Neophocaena_asiaeorientalis": "Yangtze finless porpoise", "Sotalia_fluviatilis": "Tucuxi",
          "Pontoporia_blainvillei": "Franciscana", "Sotalia_guianensis": "Guiana dolphin", "Neophocaena_sunameri": "East Asian finless porpoise",
          "Sousa_chinensis": "Indo-Pacific humpback dolphin", "Tursiops_truncatus": "Common bottlenose dolphin", "Orcinus_orca": "Killer whale",
          "Delphinus_delphis": "Common dolphin", "Globicephala_melas": "Long-finned pilot whale", "Phocoena_phocoena": "Harbour porpoise",
          "Phocoena_sinus": "Vaquita", "Delphinapterus_leucas": "Beluga", "Monodon_monoceros": "Narwhal", "Physeter_macrocephalus": "Sperm whale",
          "Kogia_breviceps": "Pygmy sperm whale", "Mesoplodon_densirostris": "Blainville's beaked whale", "Balaenoptera_musculus": "Blue whale",
          "Eubalaena_glacialis": "North Atlantic right whale", "Eschrichtius_robustus": "Grey whale", "Hippopotamus_amphibius": "Common hippopotamus",
          "Bos_taurus": "Cow", "Homo_sapiens": "Human", "Sus_scrofa": "Pig", "Ovis_aries": "Sheep", "Canis_lupus_familiaris": "Dog"}
SISTER = {"Inia_geoffrensis": "Pontoporia blainvillei", "Sotalia_fluviatilis": "Sotalia guianensis",
          "Neophocaena_asiaeorientalis": "Neophocaena sunameri", "Pontoporia_blainvillei": "Inia geoffrensis",
          "Sotalia_guianensis": "Sotalia fluviatilis", "Neophocaena_sunameri": "Neophocaena a. asiaeorientalis"}
sp = lambda s: s.replace("_", " ")


def sheet(wb, name, title, desc, df, widths=None, notes=()):
    ws = wb.create_sheet(name)
    ws["A1"] = title; ws["A1"].font = F(bold=True, size=12, color=NAVY)
    ws["A2"] = desc; ws["A2"].font = F(size=9, italic=True, color="5A6472")
    r0 = 4
    for j, c in enumerate(df.columns, 1):
        cell = ws.cell(row=r0, column=j, value=c)
        cell.font = F(bold=True, size=9, color="FFFFFF"); cell.fill = PatternFill("solid", fgColor=NAVY)
        cell.alignment = Alignment(wrap_text=True, vertical="top"); cell.border = Border(bottom=thin)
    for i, row in enumerate(df.itertuples(index=False), r0 + 1):
        for j, v in enumerate(row, 1):
            if isinstance(v, float) and pd.isna(v): v = None
            cell = ws.cell(row=i, column=j, value=v)
            cell.font = F(size=9); cell.alignment = Alignment(vertical="top", wrap_text=isinstance(v, str) and len(v) > 40)
    end = r0 + len(df)
    for k, n in enumerate(notes):
        c = ws.cell(row=end + 2 + k, column=1, value=n); c.font = F(size=9, italic=True, color="5A6472")
    ws.freeze_panes = ws.cell(row=r0 + 1, column=2)
    for j, c in enumerate(df.columns, 1):
        w = (widths or {}).get(c)
        if w is None:
            vals = [len(str(c))] + [len(str(v)) for v in df[c].head(300) if v is not None]
            w = min(45, max(9, int(max(vals) * 0.95) + 2))
        ws.column_dimensions[get_column_letter(j)].width = w
    return ws


wb = Workbook(); wb.remove(wb.active)

# README
readme = wb.create_sheet("README")
lines = [("Supplementary Tables S1–S10", True),
         ("Lens-gene decay in river cetaceans: genome assemblies, gene panel, validation and evolutionary analyses.", False), ("", False),
         ("Sheet", True)]
toc = [("S1_Genomes", "Genome assemblies analysed, roles, sister pairs and BUSCO scores"),
       ("S2_Gene_panel", "The 55 panel genes: role, inclusion criteria, evidence, sources and reference protein"),
       ("S2_Sources", "Full references for the sources cited in Table S2"),
       ("S3_Read_sets", "Sequencing read sets used to validate candidate losses"),
       ("S4_Software", "Software and versions"),
       ("S5a_Genome_baselines", "Per-genome gene-call counts and false-break rates (background genes)"),
       ("S5b_Gene_calls", "Call for every panel and background gene in every genome"),
       ("S5c_Background_references", "False-break rates with ancestral versus real orca background proteins"),
       ("S6_Candidate_losses", "Every candidate loss: breaks, reference audit, assembly gaps, read checks and final call"),
       ("S7_Gamma_cluster", "γ-crystallin loci named by position, with calls and breaks"),
       ("S8a_RER_sets", "RERconverge gene-set results, with and without Platanista, and calibration"),
       ("S8b_RER_genes", "RERconverge gene-level results"),
       ("S8c_RER_lineages", "Lens-gene relative rates on each freshwater terminal branch"),
       ("S9a_RELAX_sets", "RELAX gene-set results on the Platanista branch"),
       ("S9b_RELAX_genes", "RELAX results and branch dN/dS for every gene"),
       ("S10_Dating", "Time since release from constraint on the Platanista branch")]
for t, b in lines:
    readme.append([t]); readme.cell(row=readme.max_row, column=1).font = F(bold=b, size=12 if t.startswith("Supp") else 10, color=NAVY if b else "000000")
readme.cell(row=4, column=2, value="Contents").font = F(bold=True, color=NAVY)
for s, d in toc:
    readme.append([s, d]); readme.cell(row=readme.max_row, column=1).font = F(size=10); readme.cell(row=readme.max_row, column=2).font = F(size=10)
readme.append([]); readme.append(["Notes", ""]); readme.cell(row=readme.max_row, column=1).font = F(bold=True, color=NAVY)
for n in ["Species are written with underscores in machine-readable tables (e.g. Platanista_gangetica).",
          "Background genes are identified by their BUSCO ID (cetartiodactyla_odb10).",
          "γA–γF rate and selection values from the main alignments are not interpreted (see Methods); γ genes are analysed by position in Table S7.",
          "All previously missing cells have been filled from the server files named in the sheet notes (checked 19 November 2026)."]:
    readme.append(["", n]); readme.cell(row=readme.max_row, column=2).font = F(size=10)
readme.column_dimensions["A"].width = 24; readme.column_dimensions["B"].width = 100

# S1
qc = pd.read_csv(BS + "genome_qc_full.tsv", sep="\t")
s1 = pd.DataFrame({"Species": qc.species.map(sp), "Common name": qc.species.map(COMMON), "Accession": qc.accession,
                   "Role": qc.role, "Habitat": qc.habitat, "Marine sister species": qc.species.map(SISTER).fillna(""),
                   "BUSCO complete (%)": qc.complete_pct, "Fragmented (%)": qc.fragmented_pct, "Missing (%)": qc.missing_pct,
                   "Complete genes with internal stop (%)": qc.stop_in_complete_pct, "Passes 90% threshold": qc.passes_90pct,
                   "Use": ["analysed" if p == "yes" else "excluded; studied from raw reads (Table S3)" for p in qc.passes_90pct]})
land = pd.read_csv(BS + "gamma_check_qc.tsv", sep="\t")      # the four land mammals of the gamma-crystallin comparison
s1 = pd.concat([s1, pd.DataFrame([{"Species": sp(r.species), "Common name": COMMON[r.species], "Accession": r.accession, "Role": "land mammal",
                                    "Habitat": "terrestrial", "Marine sister species": "", "BUSCO complete (%)": r.complete,
                                    "Fragmented (%)": r.fragmented, "Missing (%)": r.missing,
                                    "Complete genes with internal stop (%)": r.stop_in_complete,
                                    "Passes 90% threshold": "yes" if r.complete >= 90 else "NO",
                                    "Use": "γ-crystallin comparison only"} for r in land.itertuples()])], ignore_index=True)
sheet(wb, "S1_Genomes", "Table S1. Genome assemblies analysed",
      "BUSCO 6.1.0, genome mode, cetartiodactyla_odb10. Source: busco_summaries/genome_qc_full.tsv.", s1,
      notes=["Land-mammal BUSCO values from busco_summaries/gamma_check_qc.tsv (BUSCO 6.1.0, cetartiodactyla_odb10).",
             "Sister pairs follow McGowen et al. (2020a), Cunha et al. (2005) and Zhou et al. (2018)."])

# S2
pr = pd.read_csv(GP + "panel_references.tsv", sep="\t").set_index("gene")
p = pd.DataFrame(panel_rows())
p["Reference species"] = p.gene.map(lambda g: pr.loc[g, "species_used"] if g in pr.index else "")
p["Reference protein"] = p.gene.map(lambda g: pr.loc[g, "protein"] if g in pr.index else "")
p["Length (aa)"] = p.gene.map(lambda g: pr.loc[g, "length_aa"] if g in pr.index else "")
p["Human target length (aa)"] = p.gene.map(lambda g: pr.loc[g, "human_target_aa"] if g in pr.index else "")
s2 = p.rename(columns={"gene": "Gene", "panel": "Panel", "tier": "Set", "role": "Protein and role", "evidence": "Evidence of role",
                       "criteria": "Inclusion criteria met", "sources": "Sources", "note": "Note"})
sheet(wb, "S2_Gene_panel", "Table S2. Gene panels: role, inclusion criteria, evidence and reference proteins",
      "Lens genes were included if they had a documented role in the lens, were expressed mainly in the lens, and had a single ortholog in cow, hippopotamus and orca.",
      s2, widths={"Protein and role": 40, "Evidence of role": 34, "Inclusion criteria met": 30, "Sources": 38, "Note": 34},
      notes=["Full references: sheet S2_Sources.",
             "LIM2 and CRYBA1 are documented exceptions to the 10% length rule (target lengths 173 and 215 aa, 2% tolerance). Source: data/gene_panel/panel_references.tsv.",
             "Reference proteins: closest isoform (within 10%) to the longest curated human protein, from orca, bottlenose dolphin, cow or human in that order (cow first for γ-crystallins and cone genes)."])
sref = pd.DataFrame({"Reference": FULL_REFS})
sheet(wb, "S2_Sources", "Table S2 sources", "Full references for the sources cited in Table S2. Entries marked [confirm] need checking against the published version.",
      sref, widths={"Reference": 160})

# S3 (typed from the SRA run records)
s3 = pd.DataFrame([
    ["Platanista gangetica", "SRR39498552", "Genome animal", "Illumina HiSeq X Ten", 232.0, "SAMN46076716", "400 million", "Assembly errors; loss validation"],
    ["Platanista gangetica", "SRR13005646", "Second animal", "Illumina NovaSeq 6000", 20.4, "SAMN16703806", "Whole run", "Breaks shared within species; γD search"],
    ["Platanista minor", "SRR11431927", "One animal (Indus)", "Illumina HiSeq 2500", 65.9, "SAMN07678149", "Whole run (position-sorted)", "Breaks shared with P. minor; γD search"],
    ["Monodon monoceros", "SRR8568866", "Genome animal", "Illumina HiSeq X Ten", 112.7, "SAMN10872456", "100 million", "Assembly errors"],
    ["Monodon monoceros", "SRR26534354", "Second animal", "Illumina NovaSeq 6000", 74.5, "SAMN37748565", "100 million", "Breaks shared within species"],
    ["Phocoena sinus", "SRR15435903", "Genome animal", "Illumina NovaSeq 6000", 64.9, "SAMN12325353", "100 million", "Assembly errors"],
    ["Phocoena sinus", "SRR15435913", "Second animal", "Illumina HiSeq X Ten", 125.3, "SAMN20563461", "100 million", "Breaks shared within species"],
    ["Neophocaena a. asiaeorientalis", "SRR6923834", "Yangtze animal", "Illumina HiSeq 2000", 67.5, "SAMN08512128", "100 million", "Loss validation"],
    ["Neophocaena a. asiaeorientalis", "SRR4292240", "Yangtze animal", "Illumina Genome Analyzer", 34.6, "SAMN05818600", "100 million", "Loss validation"],
    ["Inia geoffrensis", "SRR11430609", "One animal", "Illumina HiSeq 2500", 96.0, "SAMN07678125", "50 million", "Positive control for the γD search"]],
    columns=["Species", "SRA run", "Animal", "Platform", "Run size (Gb)", "BioSample", "Read pairs used", "Purpose"])
sheet(wb, "S3_Read_sets", "Table S3. Sequencing read sets used for validation",
      "Reads were streamed from the Sequence Read Archive with fastq-dump; runs stored in sequencing order were sampled from their start.", s3,
      notes=["Genome animal: the BioSample matches the assembly's BioSample. Platform, run size and BioSample for SRR11431927 and SRR11430609 are from the SRA run records (Broad Institute; BioProjects PRJNA399467 and PRJNA399465).",
             "No public reads exist for the Lipotes genome animal; Lipotes calls rest on the assembly."])

# S4
s4 = pd.DataFrame([["NCBI Datasets", "18.39.0", "Genome, annotation and gene-record download"], ["BUSCO", "6.1.0", "Assembly completeness"],
                   ["Miniprot", "0.18-r281", "Protein-to-genome alignment"], ["SRA Toolkit (fastq-dump)", "3.4.1", "Streaming reads"],
                   ["minimap2", "2.31-r1302", "Read alignment"], ["SAMtools", "1.24", "Read filtering and pileups"],
                   ["Biopython", "1.88", "Pairwise alignment, trees, sequence handling"], ["MACSE", "2.07", "Codon alignment"],
                   ["IQ-TREE", "3.1.4", "Branch lengths on the fixed species tree"], ["R", "4.5.3", "RERconverge environment"],
                   ["RERconverge", "0.3.0", "Relative evolutionary rates, permulations"], ["HyPhy", "2.5.103", "RELAX"],
                   ["PAML (codeml)", "4.10.10", "Branch models and dating"]], columns=["Software", "Version", "Use"])
sheet(wb, "S4_Software", "Table S4. Software and versions", "All analyses ran in conda environments on a Linux server (8 cores, 23 GB memory).", s4)

# S5
gs = pd.read_csv(AN + "gene_calls/genome_summary.tsv", sep="\t")
s5a = gs.rename(columns={"species": "Species", "role": "Role", "habitat": "Habitat", "bg_intact": "Background intact", "bg_disrupted": "Background disrupted",
                         "bg_incomplete": "Background incomplete", "bg_scaffold_end": "Background at scaffold end", "bg_missing": "Background missing",
                         "false_break_rate": "Share of background genes disrupted", "false_breaks_per_1000aa": "Disrupted background genes per 1,000 aa of reference protein",
                         "lens_intact": "Lens intact", "lens_disrupted": "Lens disrupted", "lens_incomplete": "Lens incomplete", "lens_missing": "Lens missing",
                         "light_intact": "Light intact", "light_disrupted": "Light disrupted", "light_incomplete": "Light incomplete", "light_missing": "Light missing"})
sheet(wb, "S5a_Genome_baselines", "Table S5a. Gene calls per genome and false-break rates",
      "False-break rate: disrupted background genes per 1,000 amino acids of background reference protein (intact and disrupted genes), and the share of background genes called disrupted; raw calls, before validation. Source: analysis/gene_calls/genome_summary.tsv.", s5a)
st = pd.read_csv(AN + "gene_calls/gene_status.tsv", sep="\t")
sheet(wb, "S5b_Gene_calls", "Table S5b. Call for every gene in every genome",
      "Raw calls from Miniprot alignments, before break location, reference audit and read validation (Table S6). Source: analysis/gene_calls/gene_status.tsv.", st)
av = pd.read_csv(AN + "gene_calls/ancestral_vs_orca_background.tsv", sep="\t"); av["species"] = av.species.map(sp)
s5c = av.rename(columns={"species": "Species", "ancestral_intact": "Ancestral: intact", "ancestral_disrupted": "Ancestral: disrupted",
                         "ancestral_incomplete": "Ancestral: incomplete", "ancestral_missing": "Ancestral: missing",
                         "ancestral_share_disrupted": "Ancestral: share disrupted", "ancestral_per_1000aa": "Ancestral: false breaks per 1,000 residues",
                         "orca_intact": "Orca: intact", "orca_disrupted": "Orca: disrupted", "orca_share_disrupted": "Orca: share disrupted",
                         "orca_per_1000aa": "Orca: false breaks per 1,000 residues"})
sheet(wb, "S5c_Background_references", "Table S5c. False-break rates with ancestral and with real orca background proteins",
      "The 500 background genes called with BUSCO's reconstructed ancestral proteins and with real orca proteins, by the same rules. Source: analysis/gene_calls/ancestral_vs_orca_background.tsv (ancestral_check.py).",
      s5c, notes=["The orca's 0% with orca proteins is expected by construction (the proteins come from its own genome); the rate fell in all 25 genomes."])

# S6
cl = pd.read_csv(AN + "final/candidate_losses_all_species.tsv", sep="\t")
cl["species"] = cl.species.map(sp)
s6 = cl.rename(columns={"species": "Species", "gene": "Gene", "tier": "Set", "source": "Analysis", "breaks": "Breaks", "types": "Breaks: type, detail and residue",
                        "audit": "Reference audit", "assembly_gap": "Unknown bases within 50 bp", "reads": "Read checks (verdict, disagreeing/total reads)", "final_call": "Final call"})
s6["Analysis"] = s6["Analysis"].map({"main": "main gene calls", "gamma": "γ cluster (by position)"}).fillna(s6["Analysis"])
sheet(wb, "S6_Candidate_losses", "Table S6. Candidate losses: breaks, reference audit, read checks and final calls",
      "Final call order: reference artefact > assembly gap > not fixed (most reads disagree in any animal) > confirmed. Source: analysis/final/candidate_losses_all_species.tsv.",
      s6, widths={"Breaks: type, detail and residue": 50, "Read checks (verdict, disagreeing/total reads)": 60, "Final call": 28})

# S7
gc = pd.read_csv(AN + "gamma/gamma_cluster.tsv", sep="\t"); gc["species"] = gc.species.map(sp)
sheet(wb, "S7_Gamma_cluster", "Table S7. γ-crystallin cluster: loci named by position",
      "Conserved order F – D – C – (B-like) – B – A (cow and orca annotations). Source: analysis/gamma/gamma_cluster.tsv.", gc)

# S8 (S8a typed from analysis/rer_nt/set_results.tsv and calibration_summary.tsv)
s8a = pd.DataFrame([["Core lens", 12, 0.80, 0.050, 0.67, 0.25], ["All lens", 16, 0.79, 0.025, 0.66, 0.20], ["γ module (not interpreted)", 3, 0.65, 0.34, 0.55, 0.53],
                    ["Rod and visual cycle", 14, 0.56, 0.22, 0.52, 0.36], ["Cone controls", 6, 0.62, 0.47, 0.50, 0.66]],
                   columns=["Gene set", "Genes analysed", "All five freshwater: AUC", "All five freshwater: permulation p", "Without Platanista: AUC", "Without Platanista: permulation p"])
sheet(wb, "S8a_RER_sets", "Table S8a. Relative evolutionary rates: gene sets against 373 background genes",
      "RERconverge 0.3.0 on DNA gene trees; expected rates from background genes; 1,000 permulations (ccLegacy). Source: analysis/rer_nt/set_results.tsv.", s8a,
      notes=["Calibration: of 200 random background sets of the core-set size, 5.0% (all five freshwater) and 6.5% (without Platanista) reached p < 0.05; 1% reached p < 0.01.",
             "All lens = core, secondary and CRYGS genes; the γ-cluster genes CRYGB, CRYGC, CRYGD and CRYGF are excluded because their orthology cannot be assigned reliably (gene conversion and near-identical paralogues). Core lens results are unchanged by this exclusion."])
a = pd.read_csv(AN + "rer_nt/gene_results_A_all_freshwater.tsv", sep="\t"); b = pd.read_csv(AN + "rer_nt/gene_results_B_without_Platanista.tsv", sep="\t")
g = a.merge(b[["gene", "Rho", "P", "permP"]], on="gene", how="outer", suffixes=(" (all five)", " (without Platanista)"))
g = g.rename(columns={"gene": "Gene", "set": "Set", "N": "Branches (all five)", "p.adj": "BH-adjusted P (all five)"})
g = g[["Gene", "Set", "Rho (all five)", "P (all five)", "BH-adjusted P (all five)", "permP (all five)", "Branches (all five)", "Rho (without Platanista)", "P (without Platanista)", "permP (without Platanista)"]]
sheet(wb, "S8b_RER_genes", "Table S8b. Relative evolutionary rates: gene-level results",
      "Rho: Kendall correlation of relative rates with freshwater status (positive = faster on freshwater branches). Sources: gene_results_A_all_freshwater.tsv, gene_results_B_without_Platanista.tsv.", g)
lg = pd.read_csv(AN + "rer_nt/lineage_genes.tsv", sep="\t"); lg["species"] = lg.species.map(sp)
sheet(wb, "S8c_RER_lineages", "Table S8c. Lens-gene relative rates on each freshwater terminal branch",
      "Percentile: share of background genes slower than the lens gene on that branch. Descriptive only. Source: analysis/rer_nt/lineage_genes.tsv.",
      lg.rename(columns={"species": "Species", "gene": "Gene", "RER": "Relative rate", "percentile_among_background": "Percentile among background genes"}))

# S9 (S9a typed from relax_results.tsv, relax_sets.tsv and relax_dnds_sets.tsv)
s9a = pd.DataFrame([["Core lens", 16, "8 (50%)", 0.00006, 3.1, 0.87, 0.0001], ["All lens, excluding γA–γF", 20, "9 (45%)", 0.00006, 2.7, 0.86, 0.0001],
                    ["Rod and visual cycle", 20, "4 (20%)", 0.12, 1.5, 0.65, 0.013], ["Cone controls", 10, "4 (40%)", 0.011, 1.8, 0.68, 0.027],
                    ["Background", 500, "46 (9.2%)", None, 1.2, None, None]],
                   columns=["Gene set", "Genes", "Relaxed (K < 1, p < 0.05)", "Fisher p", "Median fold rise in dN/dS", "AUC", "Permutation p"])
sheet(wb, "S9a_RELAX_sets", "Table S9a. Relaxed selection on the Platanista branch: gene sets",
      "HyPhy RELAX (Minimal models); test branch: Platanista gangetica terminal branch. Fold rise: dN/dS on the Platanista branch / dN/dS elsewhere.", s9a)
rx = pd.read_csv(AN + "relax_platanista/relax_results.tsv", sep="\t")
sheet(wb, "S9b_RELAX_genes", "Table S9b. RELAX results and branch dN/dS for every gene",
      "dNdS_test: Platanista branch; dNdS_reference: all other branches (MG94xREV branch-set model). Source: analysis/relax_platanista/relax_results.tsv.", rx,
      notes=["γA–γF values come from alignments that named γ genes by best match and are not interpreted."])

# S10 (typed from analysis/dating/dating.tsv)
s10 = pd.DataFrame([["LGSN", 0.286, 0.644, None, 0.50, "", "13.0–17.0", 0.0025, 0.09],
                    ["BFSP2", 0.166, 0.602, 0.232, 0.52, "0.00–1.00", "13.6–17.8", 0.00056, 0.18],
                    ["CRYBB2", 0.027, 0.140, None, 0.12, "", "3.0–3.9", 0.12, 0.034],
                    ["LIM2", 0.071, 0.852, None, 0.84, "", "21.9–28.6", 0.001, 0.85],
                    ["CRYBA1", 0.101, 0.616, None, 0.57, "", "14.9–19.5", 0.0078, 0.46],
                    ["CRYBA2", 0.061, 0.707, None, 0.69, "", "17.9–23.4", 0.000056, 0.57],
                    ["CRYAA", 0.017, 0.149, None, 0.13, "", "3.5–4.6", 0.00019, 0.00052],
                    ["CRYBB1", 0.134, 0.481, None, 0.40, "", "10.4–13.6", 0.021, 0.21],
                    ["BFSP1", 0.309, 0.714, 0.215, 0.59, "0.00–1.00", "15.3–19.9", 0.0012, 0.23],
                    ["GJA3", 0.130, 0.198, 0.088, 0.08, "0.00–0.27", "2.0–2.6", 0.31, 0.00021],
                    ["CNGB1", 0.451, 0.633, 0.100, 0.33, "0.00–0.69", "8.6–11.3", 0.018, 0.0011]],
                   columns=["Gene", "ω₀ (rest of tree)", "ω₁ (Platanista branch)", "SE of ω₁", "Fraction of branch neutral",
                            "95% CI of fraction", "Time since release (million years)", "p (ω₁ > ω₀)", "p (ω₁ < 1)"])
sheet(wb, "S10_Dating", "Table S10. Time since release from constraint on the Platanista branch",
      "codeml branch models (PAML 4.10.10, F3x4). Fraction = (ω₁ − ω₀)/(1 − ω₀) (Meredith et al. 2009); time = fraction × 26–34 million years. Source: analysis/dating/dating.tsv.",
      s10, notes=["Blank SE / CI: standard errors could not be computed because of zero-length branches; the estimate and both tests are still valid.",
                  "γ genes were not dated (see Methods)."])

os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
wb.save(OUT)
print("saved", OUT, "| sheets:", wb.sheetnames)
print("S2 rows:", len(s2), "| S5b rows:", len(st), "| S6 rows:", len(s6), "| S9b rows:", len(rx))
