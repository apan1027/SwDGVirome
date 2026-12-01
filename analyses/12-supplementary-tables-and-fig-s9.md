Step 12: Supplementary tables and Figure S6
================
today

**Updated: 2026-11-28 22:33:42 CET.**

### Tables S4–S10

The archived per-sheet analysis records are described in
`data/00-raw/d12-supplementary-tables-and-fig-s9/README.md`. The
exporter recomputes the gene rankings from the full step 04 matrix and
assembles the seven workbooks using Excel default formatting. Each
contains a README and the data worksheets. The authors add Notes and
journal formatting when preparing the submission copies. The exporter
requires Python 3 with openpyxl 3.1+.

``` r
python <- Sys.getenv("P0057_PYTHON", unset = Sys.which("python3"))
args <- c(here::here("scripts", "build_supplementary_tables.py"),
          path_data, all_genes, path_target())
upstream <- Sys.getenv("P0057_REVISION_ANALYSES")
if (nzchar(upstream)) args <- c(args, "--upstream", upstream)
if (!nzchar(python) || system2(python, shQuote(args)) != 0L) {
  stop("Table generation failed. Check the Python dependencies and the step 04 inputs.")
}
```

### Figure S6a and S6b

Select the three aquifer libraries before ranking. Panel a orders
pathways by summed TPM and marks their KEGG classes. Panel b clusters
the top 20 gene labels by their log-transformed three-library profiles.
The four-library ranking in Fig. 4b and the three-library ranking in
Fig. S6b are checked against Table S8. The combined figure is exported
as a 600 dpi PNG for insertion into Word.

``` r
samples <- c("SA", "IA", "DA")
pathways <- openxlsx::read.xlsx(pathway_file)
genes <- utils::read.csv(all_genes, row.names = "gene_symbol", check.names = FALSE)
table_s8 <- path_target("Supplemental Table S8.xlsx")
ranks <- readxl::read_excel(table_s8, sheet = "gene_ranks")
path_ranks <- readxl::read_excel(table_s8, sheet = "pathway_ranks")
path_abundance <- as.matrix(pathways[, samples])
row_ids <- order(-rowSums(path_abundance), pathways$Pathway_ID)
path_abundance <- path_abundance[row_ids, , drop = FALSE]
rownames(path_abundance) <- sub(";.*", "", pathways$Pathway_Name[row_ids])
groups <- pathways$Pathway_Group[row_ids]

# Cross-check membership and tied pathway ranks using the independently archived table.
expected <- as.numeric(path_ranks$rank_three_aquifer[match(pathways$Pathway_ID[row_ids], path_ranks$pathway_id)])
stopifnot(nrow(path_abundance) == 49L,
          all(rank(-round(rowSums(path_abundance), 4), ties.method = "min") == expected))
top <- function(cols) {
  totals <- rowSums(genes[, cols, drop = FALSE])
  names(head(sort(totals, decreasing = TRUE), 20))
}
four <- top(c("BS", samples))
three <- top(samples)
stopifnot(setequal(four, ranks$gene_label[ranks$excluded_sample == "none" & ranks$rank <= 20]),
          setequal(three, ranks$gene_label[ranks$excluded_sample == "BS" & ranks$rank <= 20]))
scale_colours <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "YlOrRd"))(100)
breaks <- seq(0, 6, length.out = 101)
class_levels <- unique(pathways$Pathway_Group)
class_colours <- setNames(grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(
  length(class_levels)), class_levels)
legend_labels <- c(
  "Global and overview maps" = "Global and overview maps",
  "Energy metabolism" = "Energy metabolism",
  "Amino acid metabolism" = "Amino acid metabolism",
  "Nucleotide metabolism" = "Nucleotide metabolism",
  "Xenobiotics biodegradation and metabolism" = "Xenobiotic metabolism",
  "Glycan biosynthesis and metabolism" = "Glycan metabolism",
  "Biosynthesis of other secondary metabolites" = "Other secondary metabolites",
  "Metabolism of terpenoids and polyketides" = "Terpenoid/polyketide metabolism",
  "Metabolism of cofactors and vitamins" = "Cofactor and vitamin metabolism",
  "Carbohydrate metabolism" = "Carbohydrate metabolism",
  "Lipid metabolism" = "Lipid metabolism",
  "Metabolism of other amino acids" = "Other amino acid metabolism",
  "Unclassified metabolic pathway" = "Unclassified metabolic pathway"
)

# Match the submitted Fig. 4a, including its original class-to-colour mapping.
library(grid)
path_col <- circlize::colorRamp2(seq(0, 6, length.out = length(scale_colours)), scale_colours)
class_strip <- ComplexHeatmap::rowAnnotation(
  `KEGG class` = factor(groups, levels = class_levels),
  col = list(`KEGG class` = class_colours),
  simple_anno_size = unit(2.5, "mm"), show_annotation_name = FALSE,
  show_legend = FALSE
)
class_key <- ComplexHeatmap::Legend(
  title = "KEGG pathway class", at = class_levels, labels = unname(legend_labels[class_levels]),
  legend_gp = gpar(fill = unname(class_colours[class_levels])),
  labels_gp = gpar(fontsize = 8, fontfamily = "Times"),
  title_gp = gpar(fontsize = 9, fontfamily = "Times", fontface = "bold")
)
abundance_key <- ComplexHeatmap::Legend(
  col_fun = path_col, at = 0:6, legend_height = unit(5, "cm"),
  labels_gp = gpar(fontsize = 10, fontfamily = "Times")
)
path_panel <- ComplexHeatmap::Heatmap(
  log10(path_abundance + 1), name = "log10(TPM + 1)", col = path_col,
  cluster_rows = FALSE, cluster_columns = FALSE, left_annotation = class_strip,
  width = unit(2.5 * length(samples), "cm"), height = unit(18, "cm"),
  row_names_side = "left", row_names_max_width = unit(7, "cm"),
  row_names_gp = gpar(fontsize = 9, fontfamily = "Times"),
  column_names_side = "bottom", column_names_rot = 0,
  column_names_gp = gpar(fontsize = 18, fontfamily = "Times"),
  rect_gp = gpar(col = "white", lwd = 0.3), border = TRUE, show_heatmap_legend = FALSE
)

# Match Fig. 4b's left dendrogram, italic row labels and fixed abundance scale.
gene_panel <- pheatmap::pheatmap(
  log10(as.matrix(genes[three, samples]) + 1),
  color = scale_colours, breaks = breaks, legend_breaks = 0:6,
  cluster_cols = FALSE, cluster_rows = TRUE, clustering_distance_rows = "euclidean",
  clustering_method = "complete", labels_row = as.expression(lapply(three, function(g) bquote(italic(.(g))))),
  fontsize = 13, fontsize_row = 10, fontsize_col = 18, fontfamily = "Times",
  angle_col = 0, cellwidth = 35, cellheight = 12, border_color = "gray80", silent = TRUE
)

save_panel <- function(filename, width, height, draw) {
  grDevices::pdf(path_target(filename), width = width, height = height, useDingbats = FALSE)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device))
  force(draw)
}
draw_pathways <- function(newpage = TRUE) {
  ComplexHeatmap::draw(path_panel, newpage = newpage, heatmap_legend_side = "right",
                       heatmap_legend_list = list(class_key, abundance_key))
}
save_panel("Fig_S6a_three_aquifers.pdf", 8.2, 7.7, draw_pathways())
save_panel("Fig_S6b_three_aquifers.pdf", 3.7, 4.0, grid::grid.draw(gene_panel$gtable))

# Use the same layout for the vector PDF and the high-resolution Word image.
draw_figure_s6 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    2, 2, widths = unit(c(8.2, 3.8), "in"), heights = unit(c(0.5, 7.7), "in")
  )))
  for (i in 1:2) {
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = i))
    grid.text(letters[i], x = unit(0.2, "in"), just = "left",
              gp = gpar(fontfamily = "Times", fontface = "bold", fontsize = 23))
    popViewport()
  }
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  draw_pathways(newpage = FALSE)
  popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
  grid.draw(gene_panel$gtable)
  popViewport(2)
}
save_panel("Fig_S6_three_aquifers.pdf", 12, 8.2, draw_figure_s6())
save_word_figure <- function() {
  ragg::agg_png(path_target("Fig_S6_three_aquifers.png"), width = 12, height = 8.2,
                units = "in", res = 600, background = "white")
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device))
  draw_figure_s6()
}
save_word_figure()
```

## Files written

``` r
knitr::kable(data.frame(file = sort(list.files(path_target(), pattern = "\\.(pdf|png|xlsx)$"))))
```

| file                        |
|:----------------------------|
| Fig_S6_three_aquifers.pdf   |
| Fig_S6_three_aquifers.png   |
| Fig_S6a_three_aquifers.pdf  |
| Fig_S6b_three_aquifers.pdf  |
| Supplemental Table S10.xlsx |
| Supplemental Table S4.xlsx  |
| Supplemental Table S5.xlsx  |
| Supplemental Table S6.xlsx  |
| Supplemental Table S7.xlsx  |
| Supplemental Table S8.xlsx  |
| Supplemental Table S9.xlsx  |
