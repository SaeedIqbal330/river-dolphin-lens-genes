#!/usr/bin/env Rscript
# Step 17, H1 (RERconverge): are lens genes faster on freshwater branches than the background genes?
# Relative rates use expected branch rates from the 500 background genes only. Foreground: the freshwater terminal
# branches (run A: all five; run B: without Platanista). Per gene: Kendall's tau with foreground status; per set: AUC
# against background, with p from permulations (ccLegacy, the original method; the newer 'cc' failed on these trees in
# RERconverge 0.3.0). Calibration: NCAL random background sets the size of the core lens set (about 5% at p < 0.05).
# lens_all excludes CRYGB, CRYGC, CRYGD and CRYGF (orthology unreliable in the alignments; final run, 19 November 2026).
# Usage (rer environment): Rscript rer_h1.R      defaults: NPERM=1000, PERMMODE=ccLegacy, NCAL=200,
#   TREES=analysis/trees_nt/all_gene_trees.tsv, RER_OUT=analysis/rer_nt
# Output (RER_OUT): gene_results_<run>.tsv, set_results.tsv, calibration_*.tsv, rers.rds, trees.rds
suppressMessages(library(RERconverge))
H <- Sys.getenv("LENS_HOME", file.path(Sys.getenv("HOME"), "platanista_genomics"))
out <- Sys.getenv("RER_OUT", file.path(H, "analysis", "rer_nt")); dir.create(out, showWarnings = FALSE, recursive = TRUE)
treefile <- Sys.getenv("TREES", file.path(H, "analysis", "trees_nt", "all_gene_trees.tsv"))
nperm <- as.integer(Sys.getenv("NPERM", "1000")); set.seed(20261102)
permmode <- Sys.getenv("PERMMODE", "ccLegacy")   # original permulation method (Saputra et al. 2021); "cc" = newer rewrite
P <- file.path(H, "data", "gene_panel")

cat("== reading gene trees\n")
cat("   trees:", treefile, "\n")
trees <- readTrees(treefile, max.read = 5000)
cat("== relative evolutionary rates\n")
# expected branch rates from the background genes only, so accelerated panel genes cannot inflate them
bg_all <- read.delim(file.path(H, "data", "gene_panel", "background_genes.tsv"), stringsAsFactors = FALSE)[[1]]
tp <- RERconverge:::transformPaths(trees, transform = "sqrt", impute = TRUE)
bgrows <- which(names(trees$trees) %in% bg_all)                 # rows of the path matrix follow the order of trees$trees
nvAve <- tp$transformFunc(apply(tp$transformInv(tp$paths[bgrows, , drop = FALSE]), 2, mean, na.rm = TRUE, trim = 0.05))
if (length(bgrows) < 100 || any(is.na(nvAve))) stop("too few background genes to estimate expected branch rates")
cat("   expected branch rates from", length(bgrows), "background genes\n")
rers <- getAllResiduals(trees, transform = "sqrt", nvMod = model.matrix(~ 1 + nvAve))
saveRDS(trees, file.path(out, "trees.rds")); saveRDS(rers, file.path(out, "rers.rds"))

lens  <- read.delim(file.path(P, "lens_panel.tsv"), stringsAsFactors = FALSE)
light <- read.delim(file.path(P, "light_panel.tsv"), stringsAsFactors = FALSE)
bg    <- read.delim(file.path(P, "background_genes.tsv"), stringsAsFactors = FALSE)[[1]]
sets <- list(lens_core      = lens$gene[lens$tier == "core"],
             lens_gamma     = lens$gene[grepl("gamma", lens$tier)],
             lens_all       = lens$gene[lens$tier != "control" & !(lens$gene %in% c("CRYGB","CRYGC","CRYGD","CRYGF"))],
             light_rod      = light$gene[grepl("^retention", light$tier)],
             light_cone_ctl = light$gene[grepl("control", light$tier)])
runs <- list(A_all_freshwater = c("Platanista_gangetica", "Lipotes_vexillifer", "Inia_geoffrensis",
                                  "Neophocaena_asiaeorientalis", "Sotalia_fluviatilis"),
             B_without_Platanista = c("Lipotes_vexillifer", "Inia_geoffrensis", "Neophocaena_asiaeorientalis", "Sotalia_fluviatilis"))

auc <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < 2 || length(y) < 2) return(NA)
  r <- rank(c(x, y)); (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y)) }

setrows <- list(); calrows <- list()
for (rn in names(runs)) {
  fg <- runs[[rn]]
  cat("== run", rn, ":", length(fg), "freshwater branches\n")
  fgTree <- foreground2Tree(fg, trees, clade = "terminal", plotTree = FALSE)
  paths  <- tree2Paths(fgTree, trees)
  cors   <- correlateWithBinaryPhenotype(rers, paths, min.sp = 10, min.pos = 2, weighted = "auto")
  stat   <- getStat(cors)
  cat("   permulations:", nperm, "(", permmode, ")\n")
  perms  <- getPermsBinary(nperm, fg_vec = fg, sisters_list = NULL, root_sp = "Bos_taurus", RERmat = rers,
                           trees = trees, mastertree = trees$masterTree, permmode = permmode, min.pos = 2)
  pp <- permpvalcor(cors, perms)
  cors$permP <- pp[rownames(cors), "permpval"]
  cors$set <- sapply(rownames(cors), function(g) { s <- names(sets)[sapply(sets, function(v) g %in% v)]
                                                    if (length(s)) paste(s, collapse = ",") else if (g %in% bg) "background" else "other" })
  write.table(data.frame(gene = rownames(cors), cors, check.names = FALSE), file.path(out, paste0("gene_results_", rn, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  bgs <- intersect(bg, names(stat))
  for (sn in names(sets)) {
    g <- intersect(sets[[sn]], names(stat))
    a <- auc(stat[g], stat[bgs])
    w <- if (length(g) >= 2) wilcox.test(stat[g], stat[bgs], alternative = "greater", exact = FALSE)$p.value else NA
    null <- apply(perms$corStat, 2, function(v) auc(v[intersect(g, names(v))], v[intersect(bgs, names(v))]))
    pp <- (1 + sum(null >= a, na.rm = TRUE)) / (1 + sum(!is.na(null)))
    setrows[[length(setrows) + 1]] <- data.frame(run = rn, set = sn, genes = length(g), background = length(bgs),
      AUC = round(a, 3), median_Rho_set = round(median(cors[g, "Rho"], na.rm = TRUE), 3),
      median_Rho_background = round(median(cors[bgs, "Rho"], na.rm = TRUE), 3),
      wilcox_p_greater = signif(w, 3), permulation_p = signif(pp, 3), permulations = sum(!is.na(null)))
  }
  # calibration: random background sets the size of the core lens set, tested like the real sets
  ncal <- as.integer(Sys.getenv("NCAL", "200")); ncore <- length(intersect(sets$lens_core, names(stat)))
  if (ncal > 0 && ncore >= 2) {
    cal <- sapply(seq_len(ncal), function(k) {
      fake <- sample(bgs, ncore); rest <- setdiff(bgs, fake)
      a <- auc(stat[fake], stat[rest])
      null <- apply(perms$corStat, 2, function(v) auc(v[intersect(fake, names(v))], v[intersect(rest, names(v))]))
      (1 + sum(null >= a, na.rm = TRUE)) / (1 + sum(!is.na(null))) })
    calrows[[rn]] <- data.frame(run = rn, fake_sets = ncal, genes_per_set = ncore,
                                fraction_p_below_0.05 = round(mean(cal < 0.05), 3), fraction_p_below_0.01 = round(mean(cal < 0.01), 3))
    write.table(data.frame(run = rn, fake_set = seq_len(ncal), permulation_p = cal), file.path(out, paste0("calibration_", rn, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
res <- do.call(rbind, setrows)
write.table(res, file.path(out, "set_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n"); print(res, row.names = FALSE)
if (length(calrows)) { calres <- do.call(rbind, calrows)
  write.table(calres, file.path(out, "calibration_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\ncalibration (random background sets; about 0.05 and 0.01 expected):\n"); print(calres, row.names = FALSE) }
cat("\nwritten:", out, "\n")
