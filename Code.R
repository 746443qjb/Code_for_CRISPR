str(data)

library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)
library(patchwork)
library(openxlsx)
library(tidyr)
library(stringr)
library(ineq)
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(gground)
library(ggprism)
library(purrr)
library(AnnotationDbi)
library(ggVennDiagram)

sample_info <- data.frame(
  sample = colnames(data)[-1],
  group = c(rep("Control", 5), rep("ADR", 5), rep("H2O2", 5)),
  replicate = c(paste0("rep", 1:5), paste0("rep", 1:5), paste0("rep", 1:5))
)

sample_info$group <- factor(sample_info$group, levels = c("Control", "ADR", "H2O2"))
sample_info

filtered_data <- data %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean))

rownames(filtered_data) <- filtered_data$Gene
filtered_data <- filtered_data[, -1]
filtered_data <- log2(filtered_data + 1)
data_for_pca <- t(filtered_data)

sample_names <- colnames(data)[-1]
sample_info <- data.frame(
  sample = sample_names,
  group = ifelse(grepl("^HPC", sample_names), "Control",
                 ifelse(grepl("^A-HPC", sample_names), "ADR", "H2O2")),
  replicate = sample_names
)

sample_info$group <- factor(sample_info$group, levels = c("Control", "ADR", "H2O2"))

filtered_data <- filtered_data[rowMeans(filtered_data) > 1, ]
data_for_pca <- t(filtered_data)

pca_result <- prcomp(data_for_pca, center = TRUE, scale. = TRUE)

pca_scores <- as.data.frame(pca_result$x) %>%
  rownames_to_column("sample") %>%
  left_join(sample_info, by = "sample")

variance_explained <- summary(pca_result)$importance[2, ] * 100
pc1_var <- round(variance_explained[1], 2)
pc2_var <- round(variance_explained[2], 2)
pc3_var <- round(variance_explained[3], 2)

cat("\n=== PCA variance explained ===\n")
cat("PC1:", pc1_var, "%\n")
cat("PC2:", pc2_var, "%\n")
cat("PC3:", pc3_var, "%\n")
cat("Top 3 PCs total:", round(sum(variance_explained[1:3]), 2), "%\n")

color_palette <- brewer.pal(9, "Paired")
names(color_palette) <- levels(sample_info$group)

sample_names <- colnames(data)[-1]
sample_info <- data.frame(
  sample = sample_names,
  group = ifelse(grepl("^HPC", sample_names), "Control",
                 ifelse(grepl("^A-HPC", sample_names), "ADR", "H2O2")),
  replicate = sub(".*_", "", sample_names)
)

sample_info$group <- factor(sample_info$group, levels = c("Control", "ADR", "H2O2"))
pca_scores$replicate <- sub(".*_", "", pca_scores$sample)

P1 <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = group, shape = group)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_text_repel(aes(label = replicate), size = 5, max.overlaps = 20, box.padding = 0.5) +
  scale_color_manual(values = color_palette, name = "Group") +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 11, 12, 13, 14), name = "Group") +
  labs(x = paste0("PC1 (", pc1_var, "%)"), y = paste0("PC2 (", pc2_var, "%)")) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 15, hjust = 0.5, color = "#555555"),
    legend.position = "none",
    legend.title = element_text(face = "bold", size = 15),
    legend.text = element_text(size = 15),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.title = element_text(face = "bold", size = 15),
    axis.text = element_text(size = 15)
  )

p2 <- ggplot(pca_scores, aes(x = PC1, y = PC3, color = group, shape = group)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_text_repel(aes(label = replicate), size = 5, max.overlaps = 20, box.padding = 0.5) +
  scale_color_manual(values = color_palette, name = "Group") +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 11, 12, 13, 14), name = "Group") +
  labs(x = paste0("PC1 (", pc1_var, "%)"), y = paste0("PC3 (", pc3_var, "%)")) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 15, hjust = 0.5, color = "#555555"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 15),
    legend.text = element_text(size = 15),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.title = element_text(face = "bold", size = 15),
    axis.text = element_text(size = 15)
  )

P1 + p2

str(count)

sgrna_dist_raw <- count %>%
  rowwise() %>%
  mutate(
    mean_HPC = mean(c_across(starts_with("HPC_rep")), na.rm = TRUE),
    mean_AHPC = mean(c_across(starts_with("A-HPC_rep")), na.rm = TRUE),
    mean_HHPC = mean(c_across(starts_with("H-HPC_rep")), na.rm = TRUE)
  ) %>%
  ungroup() %>%
  select(Gene, mean_HPC, mean_AHPC, mean_HHPC) %>%
  pivot_longer(
    cols = c(mean_HPC, mean_AHPC, mean_HHPC),
    names_to = "condition",
    values_to = "count"
  ) %>%
  mutate(
    condition = factor(
      condition,
      levels = c("mean_HPC", "mean_AHPC", "mean_HHPC"),
      labels = c("Control", "ADR", "H2O2")
    )
  )

paired_colors <- brewer.pal(12, "Paired")
color_palette <- c(
  "Control" = paired_colors[3],
  "ADR" = paired_colors[2],
  "H2O2" = paired_colors[5]
)

ggplot(sgrna_dist_raw, aes(x = log10(count + 1), color = condition, fill = condition)) +
  geom_density(alpha = 0, linewidth = 1.1) +
  scale_color_manual(values = color_palette) +
  scale_fill_manual(values = color_palette) +
  labs(
    x = expression(log[10]("Mean sgRNA count + 1")),
    y = "Density"
  ) +
  theme_classic(base_size = 20) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 20),
    axis.title = element_text(face = "bold", size = 20),
    axis.text = element_text(size = 20),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

calculate_gini <- function(x) {
  x <- x[x > 0]
  if (length(x) < 2) return(NA_real_)
  ineq(x, type = "Gini")
}

gini_stats <- count %>%
  summarise(across(
    c(starts_with("HPC_rep"),
      starts_with("A-HPC_rep"),
      starts_with("H-HPC_rep")),
    calculate_gini
  )) %>%
  pivot_longer(
    everything(),
    names_to = "sample",
    values_to = "gini"
  ) %>%
  mutate(
    group = case_when(
      str_detect(sample, "^HPC_rep") ~ "Control",
      str_detect(sample, "^A-HPC_rep") ~ "ADR",
      str_detect(sample, "^H-HPC_rep") ~ "H2O2"
    ),
    label = sub(".*_", "", sample)
  )

gini_stats$sample <- factor(
  gini_stats$sample,
  levels = c(
    paste0("HPC_rep", 1:5),
    paste0("A-HPC_rep", 1:5),
    paste0("H-HPC_rep", 1:5)
  )
)

ggplot(gini_stats, aes(x = sample, y = gini, fill = group)) +
  geom_col(width = 0.75, color = "black", linewidth = 0.3) +
  geom_text(aes(label = round(gini, 3)), vjust = -0.5, size = 3.3) +
  scale_fill_manual(values = color_palette) +
  labs(
    x = NULL,
    y = "Gini index"
  ) +
  ylim(0, max(gini_stats$gini, na.rm = TRUE) * 1.15) +
  theme_classic(base_size = 20) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 20),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 20),
    axis.title = element_text(face = "bold", size = 20),
    axis.text.y = element_text(size = 20),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

coverage <- count %>%
  summarise(across(
    c(starts_with("HPC_rep"),
      starts_with("A-HPC_rep"),
      starts_with("H-HPC_rep")),
    ~ sum(. > 0)
  )) %>%
  pivot_longer(
    everything(),
    names_to = "sample",
    values_to = "detected_sgRNA"
  ) %>%
  mutate(
    group = case_when(
      grepl("^HPC_rep", sample) ~ "Control",
      grepl("^A-HPC_rep", sample) ~ "ADR",
      grepl("^H-HPC_rep", sample) ~ "H2O2"
    ),
    short_sample = case_when(
      group == "Control" ~ paste0("C", sub(".*rep", "", sample)),
      group == "ADR" ~ paste0("A", sub(".*rep", "", sample)),
      group == "H2O2" ~ paste0("H", sub(".*rep", "", sample))
    )
  )

ggplot(coverage, aes(x = short_sample, y = detected_sgRNA, color = group)) +
  geom_point(size = 4) +
  geom_line(aes(group = group), linewidth = 0.8) +
  scale_color_manual(values = color_palette) +
  labs(
    x = NULL,
    y = "Detected sgRNAs"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    axis.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

str(data)

df <- data %>%
  mutate(
    neg_p = as.numeric(`neg|p-value`),
    pos_p = as.numeric(`pos|p-value`),
    neg_lfc = as.numeric(`neg|lfc`),
    pos_lfc = as.numeric(`pos|lfc`),
    gene = rownames(data),
    direction = ifelse(neg_p <= pos_p, "neg", "pos"),
    signed_lfc = ifelse(direction == "neg", -abs(neg_lfc), abs(pos_lfc)),
    logp = ifelse(direction == "neg", -log10(neg_p), -log10(pos_p))
  )

p_cut <- 0.05
lfc_cut <- 1

df_plot <- df %>%
  mutate(
    significance = case_when(
      direction == "neg" & neg_p < p_cut & abs(neg_lfc) > lfc_cut ~ "Negative",
      direction == "pos" & pos_p < p_cut & abs(pos_lfc) > lfc_cut ~ "Positive",
      TRUE ~ "Not Significant"
    ),
    significance = factor(
      significance,
      levels = c("Not Significant", "Negative", "Positive")
    ),
    p_for_rank = case_when(
      direction == "neg" ~ neg_p,
      direction == "pos" ~ pos_p,
      TRUE ~ NA_real_
    ),
    color_value = case_when(
      significance == "Negative" ~ -logp,
      significance == "Positive" ~ logp,
      TRUE ~ NA_real_
    ),
    size_value = case_when(
      significance == "Not Significant" ~ 1.0,
      TRUE ~ pmin(4, 1.2 + logp / 3)
    ),
    alpha_value = case_when(
      significance == "Not Significant" ~ 0.35,
      TRUE ~ pmin(0.95, 0.45 + logp / 10)
    )
  )

top_neg <- df_plot %>%
  filter(significance == "Negative") %>%
  arrange(p_for_rank) %>%
  slice_head(n = 10)

top_pos <- df_plot %>%
  filter(significance == "Positive") %>%
  arrange(p_for_rank) %>%
  slice_head(n = 10)

label_df <- bind_rows(top_neg, top_pos)

spectral_cols <- rev(brewer.pal(11, "Spectral"))

p <- ggplot(df_plot, aes(x = signed_lfc, y = logp)) +
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed", color = "gray60", linewidth = 0.45) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "gray60", linewidth = 0.45) +
  geom_point(
    data = subset(df_plot, significance == "Not Significant"),
    shape = 21,
    fill = "gray80",
    color = "gray55",
    stroke = 0.15,
    size = 1.2,
    alpha = 0.5
  ) +
  geom_point(
    data = subset(df_plot, significance != "Not Significant"),
    aes(fill = color_value, size = size_value, alpha = alpha_value),
    shape = 21,
    color = "black",
    stroke = 0.22
  ) +
  geom_text_repel(
    data = label_df,
    aes(label = gene),
    color = "black",
    size = 4.3,
    fontface = "bold",
    box.padding = 0.65,
    point.padding = 0.35,
    segment.color = "gray40",
    segment.size = 0.35,
    max.overlaps = Inf,
    force = 4.5,
    show.legend = FALSE
  ) +
  scale_fill_gradientn(
    colors = spectral_cols,
    name = "Signed significance",
    limits = c(min(df_plot$color_value, na.rm = TRUE), max(df_plot$color_value, na.rm = TRUE)),
    oob = scales::squish,
    guide = guide_colorbar(
      barwidth = 1.0,
      barheight = 10,
      title.position = "top"
    )
  ) +
  scale_size(range = c(1.3, 3.8), guide = "none") +
  scale_alpha(range = c(0.45, 0.95), guide = "none") +
  labs(
    x = "← Depleted (Protective) | Enriched (Sensitizing) →",
    y = "-log10(P-value)",
    title = "Volcano Plot - CRISPR Screen"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.background = element_rect(fill = "white", color = "gray80", linewidth = 0.4),
    axis.title = element_text(face = "bold", size = 14.5),
    axis.text = element_text(color = "black", size = 12.5),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.1),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(25, 30, 25, 25),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16.5)
  )

print(p)

parse_counts <- function(count_string) {
  as.numeric(unlist(str_split(count_string, "/")))
}

sgrna_data <- data %>%
  mutate(gene_name = Gene)

sgrna_data_processed <- sgrna_data %>%
  rowwise() %>%
  mutate(
    control_counts = list(parse_counts(control_count)),
    treatment_counts = list(parse_counts(treatment_count)),
    lfc_values = list(log2((unlist(treatment_counts) + 1) / (unlist(control_counts) + 1))),
    mean_lfc_calc = mean(unlist(lfc_values), na.rm = TRUE),
    sd_lfc_calc = sd(unlist(lfc_values), na.rm = TRUE)
  ) %>%
  ungroup()

genes_of_interest <- top_neg %>%
  pull(gene) %>%
  unique() %>%
  .[1:10]

target_genes_data <- sgrna_data_processed %>%
  filter(Gene %in% genes_of_interest)

target_genes_data <- target_genes_data %>%
  mutate(Gene = factor(Gene, levels = genes_of_interest))

plot_data_list <- list()

for (gene in genes_of_interest) {
  gene_data <- target_genes_data %>%
    filter(Gene == gene)
  for (i in 1:nrow(gene_data)) {
    lfc_values <- unlist(gene_data$lfc_values[i])
    for (rep in seq_along(lfc_values)) {
      plot_data_list[[length(plot_data_list) + 1]] <- data.frame(
        gene = gene,
        sgrna_id = paste0("sg", i),
        replicate = paste0("Rep ", rep),
        lfc = lfc_values[rep]
      )
    }
  }
}

plot_data <- bind_rows(plot_data_list) %>%
  mutate(
    gene = factor(gene, levels = genes_of_interest),
    sgrna_id = factor(sgrna_id, levels = unique(sgrna_id)),
    replicate = factor(replicate, levels = paste0("Rep ", 1:5))
  )

paired_cols <- brewer.pal(12, "Paired")
facet_colors <- paired_cols[c(2, 4, 6, 8, 10, 12, 1, 3, 5, 7)]
names(facet_colors) <- genes_of_interest

ggplot(plot_data, aes(x = sgrna_id, y = lfc, fill = gene)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#d73027", linewidth = 0.5) +
  geom_boxplot(alpha = 0.75, outlier.shape = NA, width = 0.65, color = "black", linewidth = 0.3) +
  geom_jitter(
    width = 0.18,
    size = 1.8,
    alpha = 0.8,
    shape = 21,
    colour = "black",
    stroke = 0.35
  ) +
  facet_wrap(~gene, scales = "free_x", nrow = 2) +
  scale_fill_manual(values = facet_colors) +
  labs(
    x = "sgRNA",
    y = "LFC"
  ) +
  theme_classic(base_size = 18) +
  theme(
    strip.background = element_rect(fill = "#F2F2F2", color = "black", linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.title = element_text(face = "bold", size = 18),
    axis.text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.spacing = unit(0.8, "lines")
  )

p_cut <- 0.05
lfc_cut <- -1

protective_df <- df %>%
  filter(direction == "neg", neg_p < p_cut, neg_lfc <= lfc_cut) %>%
  distinct(gene, .keep_all = TRUE)

gene_list <- protective_df$gene
cat("Protective genes:", length(gene_list), "\n")
head(gene_list)

gene_list <- protective_df$gene
gene_entrez <- bitr(gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

cat("All gene ID converted:", nrow(gene_entrez), "/", length(gene_list), "\n")

ego_bp <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ego_mf <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ego_cc <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ekegg_all <- enrichKEGG(
  gene = gene_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ego_bpdata <- ego_bp@result
ego_ccdata <- ego_cc@result
ego_mfdata <- ego_mf@result
KEGGdata <- ekegg_all@result

str(KEGGdata)

BP <- ego_bpdata %>%
  mutate(ONTOLOGY = "BP")

CC <- ego_ccdata %>%
  mutate(ONTOLOGY = "CC")

MF <- ego_mfdata %>%
  mutate(ONTOLOGY = "MF")

GO <- bind_rows(BP, CC, MF)

KEGG <- KEGGdata %>%
  mutate(ONTOLOGY = "KEGG")

pal <- c("#FB9A99", "#A6CEE3", "#dcc6dc", "#B2DF8A")

go_top <- GO %>%
  group_by(ONTOLOGY) %>%
  slice_min(order_by = pvalue, n = 5, with_ties = TRUE) %>%
  arrange(ONTOLOGY, pvalue, desc(Count))

kegg_top <- KEGG %>%
  slice_min(order_by = pvalue, n = 5, with_ties = TRUE) %>%
  arrange(pvalue, desc(Count))

use_pathway <- bind_rows(go_top, kegg_top) %>%
  mutate(
    ONTOLOGY = factor(ONTOLOGY, levels = rev(c("BP", "CC", "MF", "KEGG")))
  ) %>%
  arrange(ONTOLOGY, p.adjust) %>%
  mutate(
    Description = factor(Description, levels = rev(unique(Description)))
  ) %>%
  rowid_to_column("index")

convert_geneID_to_symbol <- function(geneid_string) {
  ids <- unlist(str_split(geneid_string, "/"))
  symbols <- mapIds(
    org.Hs.eg.db,
    keys = ids,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
  )
  symbols <- unname(symbols)
  symbols <- symbols[!is.na(symbols)]
  paste(symbols, collapse = "/")
}

use_pathway <- use_pathway %>%
  mutate(geneID = map_chr(geneID, convert_geneID_to_symbol))

width <- 0.07

use_pathway$geneID_show <- sapply(use_pathway$geneID, function(x) {
  genes <- str_split(x, "/")[[1]]
  if (length(genes) > 12) {
    paste0(paste(genes[1:12], collapse = "/"), "...")
  } else {
    x
  }
})

rect.data <- group_by(use_pathway, ONTOLOGY) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  mutate(
    xmin = -3 * width,
    xmax = -2 * width,
    ymax = cumsum(n),
    ymin = lag(ymax, default = 0) + 0.6,
    ymax = ymax + 0.4,
    label_vertical = sapply(ONTOLOGY, function(x) {
      paste(str_split(x, "")[[1]], collapse = "\n")
    })
  )

plot_enrichment <- function() {
  p <- use_pathway %>%
    ggplot(aes(-log10(p.adjust), y = index, fill = ONTOLOGY)) +
    geom_round_col(aes(y = Description), width = 0.6, alpha = 0.8) +
    geom_text(aes(x = 0.05, label = Description), hjust = 0, vjust = 0.4, size = 6) +
    geom_text(
      aes(x = 0.1, label = geneID_show, colour = ONTOLOGY),
      hjust = 0, vjust = 2.2, size = 4, fontface = "italic",
      show.legend = FALSE
    ) +
    geom_point(aes(x = -width, size = Count), shape = 21) +
    geom_text(aes(x = -width, label = Count)) +
    scale_size_continuous(name = "Count", range = c(5, 12)) +
    geom_round_rect(
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = ONTOLOGY),
      data = rect.data,
      radius = unit(2, "mm"),
      inherit.aes = FALSE
    ) +
    geom_text(
      aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = ONTOLOGY),
      data = rect.data,
      inherit.aes = FALSE,
      angle = 90,
      size = 8
    ) +
    geom_segment(
      aes(x = 0, y = 0, xend = xaxis_max, yend = 0),
      linewidth = 1.5,
      inherit.aes = FALSE
    ) +
    labs(y = NULL) +
    scale_fill_manual(name = "Category", values = pal) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(breaks = seq(0, xaxis_max, 2)) +
    theme_prism() +
    theme(
      axis.text.y = element_blank(),
      axis.line = element_blank(),
      axis.ticks.y = element_blank(),
      legend.title = element_text()
    )
  return(p)
}

enrichment_plot <- plot_enrichment()
print(enrichment_plot)

Pro_H <- protective_df
Pro_A <- protective_df

str(Pro_H)
str(Pro_A)

genes_H <- unique(na.omit(Pro_H$gene))
genes_A <- unique(na.omit(Pro_A$gene))

length(genes_H)
length(genes_A)

common_genes <- intersect(genes_H, genes_A)
adr_unique_genes <- setdiff(genes_A, genes_H)
h2o2_unique_genes <- setdiff(genes_H, genes_A)

length(common_genes)
length(adr_unique_genes)
length(h2o2_unique_genes)

head(common_genes)
head(adr_unique_genes)

summary_df <- data.frame(
  Group = c("H2O2 protective", "ADR protective", "Common", "ADR-specific", "H2O2-specific"),
  Count = c(length(genes_H), length(genes_A), length(common_genes),
            length(adr_unique_genes), length(h2o2_unique_genes))
)

df_A <- Pro_A %>%
  dplyr::select(gene, lfc_A = neg_lfc)

df_H <- Pro_H %>%
  dplyr::select(gene, lfc_H = neg_lfc)

df_common <- df_A %>%
  filter(gene %in% common_genes) %>%
  inner_join(
    df_H %>% filter(gene %in% common_genes),
    by = "gene"
  )

n_genes <- nrow(df_common)
colors_unique <- colorRampPalette(brewer.pal(12, "Paired"))(n_genes)

ggplot(df_common, aes(x = lfc_A, y = lfc_H)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray65", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray65", linewidth = 0.6) +
  geom_point(
    aes(fill = gene),
    size = 4.5,
    shape = 21,
    stroke = 0.7,
    alpha = 0.92
  ) +
  geom_text_repel(
    aes(label = gene),
    size = 4,
    fontface = "bold",
    max.overlaps = Inf,
    box.padding = 0.7,
    segment.color = "gray40"
  ) +
  scale_fill_manual(values = colors_unique, name = "Gene") +
  labs(
    x = "ADR LFC",
    y = "H₂O₂ LFC",
    title = "Shared Protective Genes"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
    axis.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "gray93"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9),
    legend.position = "none"
  )

cat("All gene ID converted:", nrow(gene_entrez), "/", length(gene_list), "\n")

ego_bp <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ego_mf <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ego_cc <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ekegg_all <- enrichKEGG(
  gene = gene_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

ego_bpdata <- ego_bp@result
ego_ccdata <- ego_cc@result
ego_mfdata <- ego_mf@result
KEGGdata <- ekegg_all@result

str(KEGGdata)

BP <- ego_bpdata %>%
  mutate(ONTOLOGY = "BP")

CC <- ego_ccdata %>%
  mutate(ONTOLOGY = "CC")

MF <- ego_mfdata %>%
  mutate(ONTOLOGY = "MF")

GO <- bind_rows(BP, CC, MF)

KEGG <- KEGGdata %>%
  mutate(ONTOLOGY = "KEGG")

pal <- c("#FB9A99", "#A6CEE3", "#dcc6dc", "#B2DF8A")

bp_selected_names <- c(
  "intrinsic apoptotic signaling pathway in response to DNA damage",
  "acute inflammatory response",
  "ribonucleotide metabolic process",
  "ribose phosphate metabolic process",
  "oxidative phosphorylation"
)

BP_selected <- BP %>%
  filter(Description %in% bp_selected_names) %>%
  mutate(ONTOLOGY = "BP")

kegg_selected_names <- c(
  "beta-Alanine metabolism",
  "Propanoate metabolism",
  "DNA replication",
  "ATP-dependent chromatin remodeling",
  "Valine, leucine and isoleucine degradation"
)

KEGG_selected <- KEGG %>%
  filter(Description %in% kegg_selected_names) %>%
  mutate(ONTOLOGY = "KEGG")

MF_top <- MF %>%
  slice_min(order_by = pvalue, n = 5, with_ties = TRUE) %>%
  mutate(ONTOLOGY = "MF")

CC_top <- CC %>%
  slice_min(order_by = pvalue, n = 5, with_ties = TRUE) %>%
  mutate(ONTOLOGY = "CC")

use_pathway <- bind_rows(BP_selected, CC_top, MF_top, KEGG_selected) %>%
  mutate(
    ONTOLOGY = factor(ONTOLOGY, levels = rev(c("BP", "CC", "MF", "KEGG")))
  ) %>%
  arrange(ONTOLOGY, p.adjust) %>%
  mutate(
    Description = factor(Description, levels = rev(unique(Description)))
  ) %>%
  rowid_to_column("index")

use_pathway <- use_pathway %>%
  mutate(
    geneID = map_chr(geneID, convert_geneID_to_symbol)
  ) %>%
  mutate(
    geneID_show = sapply(geneID, function(x) {
      genes <- str_split(x, "/")[[1]]
      if (length(genes) > 12) {
        paste0(paste(genes[1:12], collapse = "/"), "...")
      } else {
        x
      }
    })
  )

print("BP selected pathways:")
BP_selected$Description %>% print()

print("KEGG selected pathways:")
KEGG_selected$Description %>% print()

glimpse(use_pathway)

use_pathway <- use_pathway %>%
  mutate(geneID = map_chr(geneID, convert_geneID_to_symbol))

width <- 0.07

use_pathway$geneID_show <- sapply(use_pathway$geneID, function(x) {
  genes <- str_split(x, "/")[[1]]
  if (length(genes) > 12) {
    paste0(paste(genes[1:12], collapse = "/"), "...")
  } else {
    x
  }
})

rect.data <- group_by(use_pathway, ONTOLOGY) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  mutate(
    xmin = -3 * width,
    xmax = -2 * width,
    ymax = cumsum(n),
    ymin = lag(ymax, default = 0) + 0.6,
    ymax = ymax + 0.4,
    label_vertical = sapply(ONTOLOGY, function(x) {
      paste(str_split(x, "")[[1]], collapse = "\n")
    })
  )

plot_enrichment <- function() {
  p <- use_pathway %>%
    ggplot(aes(-log10(p.adjust), y = index, fill = ONTOLOGY)) +
    geom_round_col(aes(y = Description), width = 0.6, alpha = 0.8) +
    geom_text(aes(x = 0.05, label = Description), hjust = 0, vjust = 0.4, size = 6) +
    geom_text(
      aes(x = 0.1, label = geneID_show, colour = ONTOLOGY),
      hjust = 0, vjust = 2.2, size = 4, fontface = "italic",
      show.legend = FALSE
    ) +
    geom_point(aes(x = -width, size = Count), shape = 21) +
    geom_text(aes(x = -width, label = Count)) +
    scale_size_continuous(name = "Count", range = c(5, 12)) +
    geom_round_rect(
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = ONTOLOGY),
      data = rect.data,
      radius = unit(2, "mm"),
      inherit.aes = FALSE
    ) +
    geom_text(
      aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = ONTOLOGY),
      data = rect.data,
      inherit.aes = FALSE,
      angle = 90,
      size = 8
    ) +
    geom_segment(
      aes(x = 0, y = 0, xend = xaxis_max, yend = 0),
      linewidth = 1.5,
      inherit.aes = FALSE
    ) +
    labs(y = NULL) +
    scale_fill_manual(name = "Category", values = pal) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(breaks = seq(0, xaxis_max, 2)) +
    theme_prism() +
    theme(
      axis.text.y = element_blank(),
      axis.line = element_blank(),
      axis.ticks.y = element_blank(),
      legend.title = element_text()
    )
  return(p)
}

enrichment_plot <- plot_enrichment()
print(enrichment_plot)