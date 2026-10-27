# =============================================================================
# 02_NOTCH_module_score_cell_level.R
# Initial cohort (DR_datasets + Healthy atlas pericytes): NOTCH module scores per cell, diabetic vs non-diabetic.
# Steps
#   1. LogNormalize the raw counts (all cells)
#   2. AddModuleScore for the NOTCH pathway and NOTCH target gene sets
#   3. Diabetic vs non-diabetic per set: Wilcoxon test on cell scores (no source covariate)
# =============================================================================

suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2); library(patchwork) })

## ---- Paths and parameters ----------------------------------------------------------------------
INPUT <- "/hpc/group/gerechtlab/Yaqing/Emily_DR_data/DM_Pseudobulk/inputs/validated_raw_pericyte_counts.rds"
OUT   <- "/work/yh463/retina_09272026/final/initial pseudobulk"
TAB   <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures")
COND  <- c("Non-diabetic", "Diabetic")                       # reference level first
MODULES <- list(
  `NOTCH pathway` = c("NOTCH1", "NOTCH2", "NOTCH3", "NOTCH4", "DLL1", "DLL3", "DLL4", "JAG1", "JAG2",
                      "HES1", "HES4", "HEY1", "HEY2", "HEYL", "NRARP",
                      "RBPJ", "MAML1", "MAML2", "MAML3", "ADAM10", "PSEN1", "NCSTN"),
  `NOTCH targets` = c("HES1", "HES4", "HEY1", "HEY2", "HEYL", "NRARP"))

## ---- 1-2. Normalize; NOTCH module scores per cell ------------------------------------------------------
inh <- readRDS(INPUT)
md  <- inh$metadata[colnames(inh$counts), ]
meta <- data.frame(row.names = colnames(inh$counts), donor = md$biological_id,
                   condition = factor(ifelse(md$Condition == "DM", "Diabetic", "Non-diabetic"), levels = COND))
obj <- CreateSeuratObject(inh$counts, meta.data = meta) |>
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
MODULES <- lapply(MODULES, intersect, rownames(obj))
obj <- AddModuleScore(obj, features = MODULES, assay = "RNA", name = "NOTCHMS_", seed = 1)

## ---- 3. Wilcoxon per gene set ------------------------------------------------------------------------------
ms_cell <- bind_rows(lapply(seq_along(MODULES), function(i)
  data.frame(set = names(MODULES)[i], cell = colnames(obj), donor = obj$donor, condition = obj$condition,
             score = obj@meta.data[[paste0("NOTCHMS_", i)]])))
ms_test <- ms_cell |> group_by(set) |>
  summarise(mean_nondiabetic = mean(score[condition == "Non-diabetic"]), mean_diabetic = mean(score[condition == "Diabetic"]),
            p_wilcox = wilcox.test(score ~ condition)$p.value, .groups = "drop")
write.csv(ms_cell, file.path(TAB, "NOTCH_module_scores_cell_level.csv"), row.names = FALSE)
write.csv(ms_test, file.path(TAB, "NOTCH_module_scores_cell_level_wilcoxon.csv"), row.names = FALSE)

## ---- Plot style: Arial-metric font, large text, 600 dpi ------------------------------------------------
FONT <- c("Arial", "Liberation Sans", "Arimo", "Nimbus Sans", "Helvetica")
FONT <- FONT[FONT %in% systemfonts::system_fonts()$family][1]; if (is.na(FONT)) FONT <- "sans"
INK <- "#0b0b0b"; GRID <- "#e4e3df"
COL_COND <- c(`Non-diabetic` = "#4682B4", Diabetic = "#B22222")
BASE <- 30; TXT <- BASE / .pt * 0.8
th <- theme_minimal(base_size = BASE, base_family = FONT) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID),
        axis.text = element_text(colour = INK), axis.title = element_text(colour = INK),
        plot.title = element_text(face = "bold", hjust = 0.5, size = BASE),
        plot.subtitle = element_text(face = "italic", hjust = 0.5, size = BASE * 0.7, margin = margin(b = 10)),
        plot.margin = margin(16, 20, 16, 16))
fmt_p <- function(p) ifelse(p < 0.001, sprintf("p = %.1e", p), sprintf("p = %.3f", p))
gene_list <- function(g) paste(strwrap(paste(g, collapse = ", "), 45), collapse = "\n")

## ---- Fig 5: violins of cell scores (genes listed under each title), p = Wilcoxon -----------------------------
p5 <- wrap_plots(lapply(names(MODULES), function(s) {
  d <- filter(ms_cell, set == s)
  ggplot(d, aes(condition, score, fill = condition)) +
    geom_violin(scale = "width", colour = INK, linewidth = 0.8, alpha = 0.6) +
    geom_jitter(aes(colour = condition), width = 0.15, height = 0, size = 1.5, alpha = 0.7) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 5, fill = "white", colour = INK) +
    annotate("text", x = 1.5, y = Inf, vjust = 1.4, label = fmt_p(ms_test$p_wilcox[ms_test$set == s]),
             size = TXT, family = FONT, colour = INK) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    scale_fill_manual(values = COL_COND, guide = "none") + scale_colour_manual(values = COL_COND, guide = "none") +
    labs(x = NULL, y = "Module score", title = s, subtitle = gene_list(MODULES[[s]])) + th
}), nrow = 1)
ggsave(file.path(FIG, "fig5_NOTCH_module_scores_cell_level.png"), p5, width = 18, height = 11, dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(FIG, "fig5_NOTCH_module_scores_cell_level.pdf"), p5, width = 18, height = 11, device = cairo_pdf, bg = "white")

print(as.data.frame(ms_test))
cat("cells:", ncol(obj), "\nDONE\n")
