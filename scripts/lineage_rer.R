#!/usr/bin/env Rscript
# Step 17, per-branch view (descriptive): on each terminal branch, AUC of each gene set's relative rates against the
# background genes, and the branch's rank among all 25; also each lens gene's rate and background percentile on every
# freshwater branch. Uses rers.rds and trees.rds from rer_h1.R; lens_all excludes CRYGB, CRYGC, CRYGD and CRYGF.
# Usage (rer environment): RER_OUT=<folder with rers.rds and trees.rds> Rscript lineage_rer.R   (default analysis/rer_nt)
# Output (RER_OUT): lineage_view.tsv, lineage_genes.tsv
suppressMessages(library(RERconverge))
H <- Sys.getenv("LENS_HOME", file.path(Sys.getenv("HOME"), "platanista_genomics"))
out <- Sys.getenv("RER_OUT", file.path(H, "analysis", "rer_nt"))
rers <- readRDS(file.path(out, "rers.rds")); trees <- readRDS(file.path(out, "trees.rds"))
P <- file.path(H, "data", "gene_panel")
lens  <- read.delim(file.path(P, "lens_panel.tsv"), stringsAsFactors = FALSE)
light <- read.delim(file.path(P, "light_panel.tsv"), stringsAsFactors = FALSE)
bg    <- read.delim(file.path(P, "background_genes.tsv"), stringsAsFactors = FALSE)[[1]]
sets <- list(lens_core = lens$gene[lens$tier == "core"], lens_all = lens$gene[lens$tier != "control" & !(lens$gene %in% c("CRYGB","CRYGC","CRYGD","CRYGF"))],
             light_rod = light$gene[grepl("^retention", light$tier)])
fw <- c("Platanista_gangetica", "Lipotes_vexillifer", "Inia_geoffrensis", "Neophocaena_asiaeorientalis", "Sotalia_fluviatilis")
auc <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < 2 || length(y) < 2) return(NA)
  r <- rank(c(x, y)); (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y)) }
tips <- trees$masterTree$tip.label
col_of <- sapply(tips, function(s) {
  p <- suppressWarnings(tree2Paths(foreground2Tree(s, trees, clade = "terminal", plotTree = FALSE), trees))
  which(p == 1) })                          # one branch can occupy several columns (one per set of species present)
rows <- list()
branch_rer <- function(s) { j <- col_of[[s]]; if (!length(j)) return(NULL)
  m <- rers[, j, drop = FALSE]; v <- apply(m, 1, function(x) if (all(is.na(x))) NA else x[!is.na(x)][1]); names(v) <- rownames(rers); v }
for (s in tips) { v <- branch_rer(s); if (is.null(v)) next
  b <- v[intersect(bg, names(v))]
  for (sn in names(sets)) { g <- intersect(sets[[sn]], names(v))
    rows[[length(rows) + 1]] <- data.frame(species = s, freshwater = s %in% fw, set = sn,
      genes = sum(!is.na(v[g])), AUC = auc(v[g], b), median_RER_set = median(v[g], na.rm = TRUE), median_RER_background = median(b, na.rm = TRUE)) } }
res <- do.call(rbind, rows)
res$rank_among_branches <- ave(-res$AUC, res$set, FUN = function(x) rank(x, na.last = "keep", ties.method = "min"))
res$branches <- ave(res$AUC, res$set, FUN = function(x) sum(!is.na(x)))
write.table(res, file.path(out, "lineage_view.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Per-branch AUC (set vs background on that branch) and rank among all terminal branches (1 = most accelerated):\n")
for (sn in names(sets)) { x <- res[res$set == sn, ]; x <- x[order(-x$AUC), ]
  cat("\n==", sn, "\n")
  for (i in seq_len(nrow(x))) cat(sprintf("  %2d. %-28s %s AUC %.3f  (genes %d)\n", x$rank_among_branches[i], x$species[i],
                                          ifelse(x$freshwater[i], "FRESHWATER", "          "), x$AUC[i], x$genes[i])) }
pg <- list()
for (s in fw) { v <- branch_rer(s); if (is.null(v)) next
  b <- v[intersect(bg, names(v))]; b <- b[!is.na(b)]
  for (g in intersect(sets$lens_all, names(v))) if (!is.na(v[g]))
    pg[[length(pg) + 1]] <- data.frame(species = s, gene = g, RER = round(v[g], 3), percentile_among_background = round(100 * mean(b < v[g]), 1)) }
pg <- do.call(rbind, pg)
write.table(pg, file.path(out, "lineage_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nwritten:", file.path(out, "lineage_view.tsv"), "and lineage_genes.tsv\n")
