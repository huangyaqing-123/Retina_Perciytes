# =============================================================================
# 01_initial_pseudobulk.R
# Retina pericytes, diabetic vs non-diabetic: initial cohort = DR_datasets + healthy atlas (R-00646).
#
# Steps
#   1. Pericytes per donor                                 
#   2. Pseudobulk DE: raw counts summed per donor (donors with > 10 pericytes; argument "all" = every donor),
#      edgeR robust quasi-likelihood, TMM, filterByExpr, design ~ condition;
#      significant = BH FDR < 0.05                          
#   3. NOTCH genes: same model, with the NOTCH genes kept even if they fail filterByExpr
#      (so every detected NOTCH gene gets a result); genes with logFC < 0 are plotted with nominal p and padj (BH within NOTCH genes)
#   4. NOTCH target module score per donor (HES1, HES4, HEY1, HEY2, HEYL, NRARP):
#      score = mean z-scored log2 CPM of the target genes; p-value = edgeR fry gene-set test 
#
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix); library(edgeR); library(dplyr); library(tidyr)
  library(ggplot2); library(ggrepel)
})

## ---- Paths and parameters ----------------------------------------------------------------------
# Argument "all" = every donor (no cell-number limit), outputs in all_donors/; default = donors with > 10 pericytes
ALL_DONORS <- "all" %in% commandArgs(trailingOnly = TRUE)
MIN_CELLS  <- if (ALL_DONORS) 0 else 10                  # pseudobulk keeps donors with MORE than MIN_CELLS pericytes

INPUT <- "/hpc/group/gerechtlab/Yaqing/Emily_DR_data/DM_Pseudobulk/inputs/validated_raw_pericyte_counts.rds"
OUT   <- "/work/yh463/retina_09272026/final/initial pseudobulk"
if (ALL_DONORS) OUT <- file.path(OUT, "all_donors")
TAB   <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE); dir.create(FIG, showWarnings = FALSE)

COND      <- c("Non-diabetic", "Diabetic")               # reference level first
SOURCES   <- c("DR_datasets", "Healthy atlas")

NOTCH <- c("NOTCH1", "NOTCH2", "NOTCH3", "NOTCH4", "DLL1", "DLL3", "DLL4", "JAG1", "JAG2",   # NOTCH pathway genes
           "HES1", "HES4", "HEY1", "HEY2", "HEYL", "NRARP",
           "RBPJ", "MAML1", "MAML2", "MAML3", "ADAM10", "PSEN1", "NCSTN")
NOTCH_TARGETS <- c("HES1", "HES4", "HEY1", "HEY2", "HEYL", "NRARP")                          # canonical NOTCH/RBPJ targets

## ---- Plot style: Arial-metric font, large text, 600 dpi ------------------------------------------
FONT <- c("Arial", "Liberation Sans", "Arimo", "Nimbus Sans", "Helvetica")
FONT <- FONT[FONT %in% systemfonts::system_fonts()$family][1]; if (is.na(FONT)) FONT <- "sans"
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e4e3df"; NS <- "#cfcec8"
COL_COND  <- c(`Non-diabetic` = "#4682B4", Diabetic = "#B22222")
SHAPE_SRC <- c(DR_datasets = 21, `Healthy atlas` = 22)
BASE <- 30; TXT <- BASE / .pt * 0.8                      # TXT = geom_text size matching ~80% of base font

th <- theme_minimal(base_size = BASE, base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID),
        axis.text = element_text(colour = INK), axis.title = element_text(colour = INK),
        strip.text = element_text(face = "bold", colour = INK, size = BASE),
        legend.position = "top", legend.text = element_text(size = BASE * 0.9),
        plot.margin = margin(16, 20, 16, 16))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 600, device = ragg::agg_png, bg = "white")
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
}
fmt_p <- function(p, lab = "p") ifelse(p < 0.001, sprintf("%s = %.1e", lab, p), sprintf("%s = %.3f", lab, p))

## ---- 1. Load raw counts and cell metadata -------------------------------------------------------------
inh    <- readRDS(INPUT)
counts <- inh$counts
md     <- inh$metadata[colnames(counts), ]
meta <- data.frame(
  donor     = md$biological_id,
  source    = factor(ifelse(md$dataset == "DR_dataset", "DR_datasets", "Healthy atlas"), levels = SOURCES),
  condition = factor(ifelse(md$Condition == "DM", "Diabetic", "Non-diabetic"), levels = COND))
stopifnot(all(counts@x == round(counts@x)), !anyNA(meta))

donors <- meta |> count(source, condition, donor, name = "n_cells") |> mutate(in_pseudobulk = n_cells > MIN_CELLS)
write.csv(donors, file.path(TAB, "pericytes_per_donor.csv"), row.names = FALSE)

## ---- Fig 1: pericytes per donor ----------------------------------------------------------------------
d1 <- donors |> mutate(donor = factor(donor, levels = donor[order(source, condition, donor)]))
p1 <- ggplot(d1, aes(donor, n_cells, fill = condition)) +
  geom_col(aes(alpha = in_pseudobulk), width = 0.72) +
  geom_text(aes(label = n_cells), vjust = -0.4, size = TXT, family = FONT, colour = INK) +
  { if (!ALL_DONORS) geom_hline(yintercept = MIN_CELLS + 0.5, linetype = "dashed", colour = INK2, linewidth = 0.8) } +
  facet_grid(~ source, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = COL_COND, name = NULL) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  scale_y_continuous(expand = expansion(c(0, 0.12))) +
  labs(x = NULL, y = "Pericytes per donor") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank())
save_fig(p1, "fig1_pericytes_per_donor", 14, 9)

## ---- 2. Pseudobulk: sum raw counts per donor --------------------------------------------------------------
samples <- donors |> filter(in_pseudobulk) |> mutate(condition = droplevels(condition))
pb <- sapply(samples$donor, function(d) Matrix::rowSums(counts[, meta$donor == d, drop = FALSE]))
design <- model.matrix(~ condition, data = samples); rownames(design) <- samples$donor
write.csv(cbind(samples, design), file.path(TAB, "pseudobulk_design.csv"), row.names = FALSE)

# edgeR robust QL on a chosen set of genes; returns the fitted DGEList and the Diabetic-vs-Non-diabetic table
fit_edger <- function(keep) {
  y   <- calcNormFactors(DGEList(pb[keep, ], samples = samples), method = "TMM")
  y   <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  res <- topTags(glmQLFTest(fit, coef = "conditionDiabetic"), n = Inf)$table |> tibble::rownames_to_column("gene")
  list(y = y, res = res)
}

# Genome-wide DE (standard filterByExpr)
keep_main <- filterByExpr(DGEList(pb), design = design)
main <- fit_edger(keep_main)
write.csv(main$res, file.path(TAB, "DEG_pseudobulk_all.csv"), row.names = FALSE)
write.csv(filter(main$res, FDR < 0.05), file.path(TAB, "DEG_pseudobulk_significant_FDR0.05.csv"), row.names = FALSE)

## ---- Fig volcano (yellow = NOTCH genes) -------------------------------------------------------------------
v <- main$res |>
  mutate(class = case_when(FDR < 0.05 & logFC > 0 ~ "Up in diabetic",
                           FDR < 0.05 & logFC < 0 ~ "Down in diabetic", TRUE ~ "Not significant"),
         class = factor(class, levels = c("Down in diabetic", "Not significant", "Up in diabetic")),
         notch = gene %in% NOTCH)
lab <- bind_rows(v |> arrange(PValue) |> head(10), filter(v, notch)) |> distinct(gene, .keep_all = TRUE)
p2 <- ggplot(v, aes(logFC, -log10(PValue))) +
  geom_point(aes(colour = class), size = 2, alpha = 0.7) +
  geom_point(data = data.frame(class = factor(levels(v$class), levels = levels(v$class))),
             aes(x = 0, y = 0, colour = class), alpha = 0, inherit.aes = FALSE) +   # invisible: keeps every legend key
  geom_point(data = filter(v, notch), shape = 21, size = 4.5, fill = "#ffd400", colour = INK, stroke = 0.7) +
  geom_text_repel(data = lab, aes(label = gene, fontface = ifelse(notch, "bold.italic", "italic")),
                  family = FONT, size = TXT * 0.9, colour = INK, max.overlaps = 40,
                  box.padding = 0.5, min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = c(`Down in diabetic` = COL_COND[["Non-diabetic"]], `Not significant` = NS,
                                 `Up in diabetic` = COL_COND[["Diabetic"]]),
                      limits = levels(v$class), drop = FALSE, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 6, alpha = 1))) +
  labs(x = "log2 fold change (diabetic vs non-diabetic)", y = expression(-log[10]~italic(p))) + th
save_fig(p2, "fig2_volcano_pseudobulk", 12, 11)

## ---- 3. NOTCH genes: same model, NOTCH genes forced in ------------------------------------------------------
keep_notch <- keep_main | (rownames(pb) %in% NOTCH & rowSums(pb) > 0)
nfit <- fit_edger(keep_notch)
notch_tab <- nfit$res |> filter(gene %in% NOTCH) |>
  mutate(FDR_within_NOTCH = p.adjust(PValue, "BH"), passes_filterByExpr = gene %in% rownames(pb)[keep_main]) |>
  select(gene, logFC, logCPM, PValue, FDR, FDR_within_NOTCH, passes_filterByExpr) |> arrange(PValue)   # FDR = BH over all tested genes
write.csv(notch_tab, file.path(TAB, "NOTCH_genes_pseudobulk.csv"), row.names = FALSE)

lcpm <- cpm(nfit$y, log = TRUE, prior.count = 2)            # donor log2 CPM (TMM), for plotting
donor_long <- function(mat) as.data.frame(t(mat)) |> mutate(donor = colnames(mat)) |>
  left_join(samples, by = "donor") |> pivot_longer(-c(donor, source, condition, n_cells, in_pseudobulk), names_to = "feature")

# Fig 3 / Fig 4 share one layout: box + donor points per condition, one panel per feature, p-value on top
donor_panels <- function(d, pvals, ylab, ncol) {                 # pvals: feature + lab (label text)
  d$feature <- factor(d$feature, levels = pvals$feature)
  pv <- pvals |> mutate(feature = factor(feature, levels = feature))
  ggplot(d, aes(condition, value)) +
    geom_boxplot(aes(fill = condition), width = 0.55, alpha = 0.4, outlier.shape = NA, colour = INK2) +
    geom_point(aes(fill = condition, shape = source), size = 6, colour = INK, stroke = 0.6,
               position = position_jitter(width = 0.12, seed = 1)) +
    geom_text(data = pv, aes(x = 1.5, y = Inf, label = lab), vjust = 1.3, lineheight = 0.9, size = TXT, family = FONT, colour = INK) +
    facet_wrap(~ feature, scales = "free_y", ncol = ncol) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.35))) +   # head-room for the p-value
    scale_fill_manual(values = COL_COND, guide = "none") +
    scale_shape_manual(values = SHAPE_SRC, name = NULL) +
    guides(shape = guide_legend(override.aes = list(fill = "grey70", size = 6))) +
    labs(x = NULL, y = ylab) + th
}

down <- notch_tab |> filter(logFC < 0)                      # all down-regulated NOTCH genes (trends included)
p3 <- donor_panels(donor_long(lcpm[down$gene, , drop = FALSE]),
                   transmute(down, feature = gene, lab = paste0(fmt_p(PValue), "\n", fmt_p(FDR_within_NOTCH, "padj"))),
                   "log2 CPM", ncol = 4) +
  theme(strip.text = element_text(face = "bold.italic"))
save_fig(p3, "fig3_NOTCH_genes_down", 5 * 4, 6 * ceiling(nrow(down) / 4) + 1.5)

## ---- 4. NOTCH target module score (per donor) + fry gene-set test ---------------------------------------
tg <- intersect(NOTCH_TARGETS, rownames(lcpm))               # target genes used for the score
z <- t(scale(t(lcpm[tg, , drop = FALSE])))                   # z-score each gene across donors
score <- matrix(colMeans(z), nrow = 1, dimnames = list("NOTCH targets", colnames(z)))   # donor score = mean z
fr <- fry(nfit$y, index = list(`NOTCH targets` = tg), design = design, contrast = "conditionDiabetic")
mod_tab <- data.frame(set = "NOTCH targets", n_genes = length(tg), direction = fr$Direction,
                      fry_p = fr$PValue, genes = paste(tg, collapse = ";"))
write.csv(mod_tab, file.path(TAB, "NOTCH_target_module_score_fry.csv"), row.names = FALSE)
write.csv(cbind(samples, NOTCH_target_score = score[1, ]), file.path(TAB, "NOTCH_target_module_score_per_donor.csv"), row.names = FALSE)

p4 <- donor_panels(donor_long(score), transmute(mod_tab, feature = set, lab = fmt_p(fry_p)), "NOTCH target score", ncol = 1) +
  labs(title = "NOTCH targets", subtitle = paste(tg, collapse = ", ")) +      # genes in the score
  theme(strip.text = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5, size = BASE),
        plot.subtitle = element_text(face = "italic", hjust = 0.5, size = BASE * 0.8, margin = margin(b = 10)))
save_fig(p4, "fig4_NOTCH_target_module_score", 8, 9)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("donors in pseudobulk:", paste(samples$donor, samples$condition, collapse = ", "), "\n",
    "genes tested:", nrow(main$res), "| DEGs FDR<0.05:", sum(main$res$FDR < 0.05), "\n",
    "NOTCH genes tested:", nrow(notch_tab), "| down:", nrow(down), "\n", "font:", FONT, "\nDONE\n")
