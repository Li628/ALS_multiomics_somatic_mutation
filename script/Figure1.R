# ==============================================================================
# Script: Figure1.R
#
# Description:
# This script contains all the necessary R code to reproduce the panels
# presented in Figure 1 of our manuscript.
#
# Usage:
# Run this script after obtaining the required input data and installing
# the necessary R packages.
# ==============================================================================

#Load Libraries
library(readr)
library(dplyr)
library(ggplot2)
library(rstatix)
library(ggpubr)
library(broom)
library(purrr)
library(tidyr)


####Create figure 1B
df_Bonsall_meta_SnATAC<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Bonsall_SnATAC_metadata.csv',',')
df_Bonsall_meta_SnRNA<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Bonsall_SnRNA_metadata.csv',',')
df_Pineda_meta_SnRNA<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Pineda_SnRNA_metadata.csv',',')
df_Li_meta_SnATAC<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Li_SnATAC_metadata.csv',',')
df_Li_meta_SnRNA<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Li_SnRNA_metadata.csv',',')

##1B.1 Transforming metadata
make_long_burden_df <- function(df, dataset_name) {
  df %>%
    pivot_longer(
      cols = c(
        neuron_mutational_burden,
        oligo_mutational_burden,
        astro_mutational_burden
      ),
      names_to = "Cell_types",
      values_to = "Count"
    ) %>%
    mutate(
      Cell_types = recode(
        Cell_types,
        neuron_mutational_burden = "Neuron",
        oligo_mutational_burden  = "Oligo",
        astro_mutational_burden  = "Astro"
      ),
      Dataset = dataset_name
    ) %>%
    select(Count, Cell_types, Dataset)
}

df_long_Bonsall_meta_SnATAC <- make_long_burden_df(
  df_Bonsall_meta_SnATAC,
  "Bonsall_SnATAC"
)

df_long_Bonsall_meta_SnRNA <- make_long_burden_df(
  df_Bonsall_meta_SnRNA,
  "Bonsall_SnRNA"
)

df_long_Pineda_meta_SnRNA <- make_long_burden_df(
  df_Pineda_meta_SnRNA,
  "Pineda_SnRNA"
)

df_long_Li_meta_SnATAC <- make_long_burden_df(
  df_Li_meta_SnATAC,
  "Li_SnATAC"
)

df_long_Li_meta_SnRNA <- make_long_burden_df(
  df_Li_meta_SnRNA,
  "Li_SnRNA"
)

##1B.2 Plot Figure 1B
df_all_burden_ct <- bind_rows(df_long_Li_meta_SnATAC,df_long_Bonsall_meta_SnATAC, df_long_Li_meta_SnRNA, df_long_Bonsall_meta_SnRNA, df_long_Pineda_meta_SnRNA)

celltype_colours <- c(
  "Astro"  = "#E64B35",
  "Neuron" = "#4DBBD5",
  "Oligo"  = "#00A087"
)

#set levels
df_all_burden_ct$Dataset <- factor(
  df_all_burden_ct$Dataset,
  levels = c(
    "Li_SnATAC",
    "Bonsall_SnATAC",
    "Li_SnRNA",
    "Bonsall_SnRNA",
    "Pineda_SnRNA"
  )
)

df_all_burden_ct <- df_all_burden_ct %>%
  mutate(
    Dataset_label = recode(
      Dataset,
      "Li_SnATAC" = "Li\nsnATAC",
      "Bonsall_SnATAC" = "Bonsall\nsnATAC",
      "Li_SnRNA" = "Li\nsnRNA",
      "Bonsall_SnRNA" = "Bonsall\nsnRNA",
      "Pineda_SnRNA" = "Pineda\nsnRNA"
    )
  )


#####Plot 1B

df_plot_1B <- df_all_burden_ct %>%
  filter(is.finite(Count), Count > 0) %>%
  mutate(
    Cell_types = factor(Cell_types, levels = c("Astro", "Neuron", "Oligo")),
    Dataset_label = factor(Dataset_label, levels = unique(Dataset_label))
  )

stat_pairwise_1B <- df_plot_1B %>%
  group_by(Dataset_label) %>%
  pairwise_wilcox_test(
    Count ~ Cell_types,
    p.adjust.method = "BH"
  ) %>%
  filter(!is.na(p.adj), p.adj < 0.05) %>%
  as_tibble()

dataset_pos <- tibble(
  Dataset_label = levels(df_plot_1B$Dataset_label),
  x_base = seq_along(levels(df_plot_1B$Dataset_label))
)

cell_pos_group1 <- tibble(
  group1 = c("Astro", "Neuron", "Oligo"),
  offset1 = c(-0.25, 0, 0.25)
)

cell_pos_group2 <- tibble(
  group2 = c("Astro", "Neuron", "Oligo"),
  offset2 = c(-0.25, 0, 0.25)
)

y_pos <- df_plot_1B %>%
  group_by(Dataset_label) %>%
  summarise(
    y_max = max(Count, na.rm = TRUE),
    .groups = "drop"
  )

bracket_1B_df <- stat_pairwise_1B %>%
  left_join(dataset_pos, by = "Dataset_label") %>%
  left_join(cell_pos_group1, by = "group1") %>%
  left_join(cell_pos_group2, by = "group2") %>%
  left_join(y_pos, by = "Dataset_label") %>%
  group_by(Dataset_label) %>%
  arrange(group1, group2, .by_group = TRUE) %>%
  mutate(
    bracket_id = row_number(),
    xmin = x_base + offset1,
    xmax = x_base + offset2,
    xmid = (xmin + xmax) / 2,
    y = y_max * (1.35 ^ bracket_id),
    y_tip = y / 1.08,
    label = p.adj.signif
  ) %>%
  ungroup()


figure_1B <- ggplot(df_plot_1B, aes(x = Dataset_label, y = Count, fill = Cell_types)) +
  geom_boxplot(
    position = position_dodge(width = 0.75),
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.35
  ) +
  geom_point(
    aes(colour = Cell_types),
    position = position_jitterdodge(
      jitter.width = 0.10,
      dodge.width = 0.75
    ),
    size = 1.1,
    alpha = 0.45
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    position = position_dodge(width = 0.75),
    shape = 21,
    size = 2,
    colour = "black",
    fill = "white"
  ) +
  geom_segment(
    data = bracket_1B_df,
    aes(x = xmin, xend = xmax, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  geom_segment(
    data = bracket_1B_df,
    aes(x = xmin, xend = xmin, y = y_tip, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  geom_segment(
    data = bracket_1B_df,
    aes(x = xmax, xend = xmax, y = y_tip, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  geom_text(
    data = bracket_1B_df,
    aes(x = xmid, y = y * 1.08, label = label),
    inherit.aes = FALSE,
    size = 3
  ) +
  scale_fill_manual(values = celltype_colours) +
  scale_colour_manual(values = celltype_colours) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.25))) +
  labs(
    x = NULL,
    y = "Log10(Somatic mutation burden)",
    fill = "Cell type",
    colour = "Cell type"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(colour = "black", size = 10),
    axis.text.y = element_text(colour = "black", size = 10),
    axis.title.y = element_text(size = 12),
    legend.position = "right",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
  )

figure_1B


####Create figure 1C

##1C.1 Prepare data
df_Li_meta_SnATAC_control<-df_Li_meta_SnATAC[df_Li_meta_SnATAC$Type=="Control",]
df_Bonsall_meta_SnATAC_control<-df_Bonsall_meta_SnATAC[df_Bonsall_meta_SnATAC$Type=="Control",]

df_Li_meta_SnATAC_control['group']='Li_SnATAC'
df_Bonsall_meta_SnATAC_control['group']='Bonsall_SnATAC'

df_Li_meta_SnATAC_control<-df_Li_meta_SnATAC_control %>% mutate( Zscore_Neuron_mutational_burden = (neuron_mutational_burden - mean(neuron_mutational_burden)) / sd(neuron_mutational_burden))
df_Bonsall_meta_SnATAC_control<-df_Bonsall_meta_SnATAC_control %>% mutate( Zscore_Neuron_mutational_burden = (neuron_mutational_burden - mean(neuron_mutational_burden)) / sd(neuron_mutational_burden))


df_snatac_control_combined <- bind_rows(
  df_Bonsall_meta_SnATAC %>%
    filter(Type == "Control") %>%
    mutate(group = "Bonsall_SnATAC"),
  
  df_Li_meta_SnATAC %>%
    filter(Type == "Control") %>%
    mutate(group = "Li_SnATAC")
) %>%
  group_by(group) %>%
  mutate(
    Zscore_Neuron_mutational_burden =
      as.numeric(scale(neuron_mutational_burden))
  ) %>%
  ungroup() %>%
  mutate(
    group = factor(
      group,
      levels = c("Bonsall_SnATAC", "Li_SnATAC")
    )
  )

stat_results_1C <- df_snatac_control_combined %>%
  group_by(group) %>%
  group_modify(~{
    model <- lm(Zscore_Neuron_mutational_burden ~ Age_at_death, data = .x)
    tidy(model)
  }) %>%
  filter(term == "Age_at_death") %>%
  select(group, estimate, p.value)

p_labels_1C <- stat_results_1C %>%
  mutate(
    label = paste0(
      "\nP = ", signif(p.value, 2)
    )
  )

dataset_colours_SnATAC <- c(
  "Bonsall_SnATAC" = "#0072B2",
  "Li_SnATAC" = "#D55E00"
)

p_anno_1C <- p_labels_1C %>%
  mutate(
    x = case_when(
      group == "Bonsall_SnATAC" ~ 76,
      group == "Li_SnATAC" ~ 70
    ),
    y = case_when(
      group == "Bonsall_SnATAC" ~ -0.25,
      group == "Li_SnATAC" ~ 0.35
    )
  )

##1C.2 Create plot
figure_1C <- ggplot(
  df_snatac_control_combined,
  aes(
    x = Age_at_death,
    y = Zscore_Neuron_mutational_burden,
    colour = group,
    fill = group
  )
) +
  geom_point(size = 2.2, alpha = 0.75) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.8,
    alpha = 0.18
  ) +
  geom_text(
    data = p_anno_2B,
    aes(x = x, y = y, label = label, colour = group),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.8
  ) +
  scale_colour_manual(
    values = dataset_colours_SnATAC,
    labels = c(
      "Bonsall_SnATAC" = "Bonsall snATAC",
      "Li_SnATAC" = "Li snATAC"
    )
  ) +
  scale_fill_manual(
    values = dataset_colours_SnATAC,
    labels = c(
      "Bonsall_SnATAC" = "Bonsall snATAC",
      "Li_SnATAC" = "Li snATAC"
    )
  ) +
  labs(
    x = "Age at death",
    y = "Z-scored neuronal somatic mutation burden in Healthy Controls",
    colour = "Dataset",
    fill = "Dataset"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 12),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
  )

figure_1C


####Create figure 1D

##Load librarirs for mutational signature analysis
library(MutationalPatterns)
library(gridExtra)
library(readr)
library(tidyverse)
library(RColorBrewer)
library(reshape2)
library(BSgenome)

options(timeout = 9999)
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38"
library(ref_genome, character.only = TRUE)

vcf_Li_snatac <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Li_SnATAC/motorcortex_als",pattern = "\\.vcf$",full.names = T)
vcf_Bonsall_snatac <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Bonsall_SnATAC",pattern = "\\.vcf$",full.names = T)
vcf_snatac_files <-c(vcf_Li_snatac,vcf_Bonsall_snatac)
basename_sample_name_snatac<-basename(vcf_snatac_files)
sample_name_snatac<-gsub(".full.vcf","",basename_sample_name_snatac)
grl_snatac <- read_vcfs_as_granges(vcf_snatac_files, sample_name_snatac, ref_genome)
grl_snatac_samplenames <-c(rep("Li snATAC", 12),rep("Bonsall snATAC", 67))

type_occurrences_snATAC <- mut_type_occurrences(grl_snatac, ref_genome)
figure_1D_ATAC <- plot_spectrum(type_occurrences_snATAC, by = grl_snatac_samplenames, CT = TRUE, legend = TRUE)

figure_1D_ATAC

vcf_Li_snrna <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Li_SnRNA/motorcortex",pattern = "\\.vcf$",full.names = T)
vcf_Pineda_snrna <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Pineda_SnRNA/als",pattern = "\\.vcf$",full.names = T)
vcf_Bonsall_snrna <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Bonsall_SnRNA",pattern = "\\.vcf$",full.names = T)
vcf_snrna_files <-c(vcf_Li_snrna,vcf_Pineda_snrna,vcf_Bonsall_snrna)
basename_sample_name_snrna<-basename(vcf_snrna_files)

sample_name_snrna<-gsub(".full.vcf","",basename_sample_name_snrna)
grl_snrna <- read_vcfs_as_granges(vcf_snrna_files, sample_name_snrna, ref_genome)
grl_snrna_samplenames <-c(rep("Li snRNA", 12),rep("Pineda snRNA", 39),rep("Bonsall snRNA", 66))
type_occurrences_snRNA <- mut_type_occurrences(grl_snrna, ref_genome)
figure_1D_RNA <- plot_spectrum(type_occurrences_snRNA, by = grl_snrna_samplenames, CT = TRUE, legend = TRUE)

figure_1D_RNA

####Create figure 1E
library(stringr)


df_Bonsall_meta_SnATAC <- df_Bonsall_meta_SnATAC %>%
  mutate(group = paste0("Bonsall ", Type))

df_Li_meta_SnATAC <- df_Li_meta_SnATAC %>%
  mutate(group = paste0("Li ", Type))

SnATAC_metadata <- bind_rows(data.frame(df_Bonsall_meta_SnATAC, Cohort="Bonsall"), 
                              data.frame(df_Li_meta_SnATAC, Cohort="Li"))

group_order_snatac <- c("Bonsall Control", "Bonsall ALS", "Li Control", "Li ALS")

SnATAC_metadata$group <- factor(SnATAC_metadata$group, 
                                levels = group_order_snatac, ordered = T)


mut_mat_SnATAC <- mut_matrix(vcf_list = grl_snatac, ref_genome = ref_genome)

signatures = get_known_signatures(muttype = "snv",incl_poss_artifacts=T)
brain.cosmic.sigs.snatac <- c('SBS5','SBS3','SBS1','SBS30')
refined_brain_cosmic_sigs_snatac <- signatures[, brain.cosmic.sigs.snatac]

snatac_cosmic_fit <- fit_to_signatures(mut_mat_SnATAC, refined_brain_cosmic_sigs_snatac)


snatac_cosmic_fit_contribution <- snatac_cosmic_fit$contribution

sig_order_snatac <- order(rowSums(snatac_cosmic_fit_contribution), decreasing = F)
snatac_cosmic_fit_contribution <- snatac_cosmic_fit_contribution[sig_order_snatac, ]
refined_brain_cosmic_sigs_snatac <- refined_brain_cosmic_sigs_snatac[, sig_order_snatac]

contrib_mat_snatac<-snatac_cosmic_fit$contribution

df_contrib_snatac <- as.data.frame(t(contrib_mat_snatac)) %>%
  rownames_to_column("Sample_ID") %>%
  left_join(SnATAC_metadata, by = "Sample_ID") %>%
  pivot_longer(
    cols = starts_with("SBS"),
    names_to = "Signature",
    values_to = "Contribution"
  )

sample_order_snatac <- df_contrib_snatac %>%
  distinct(group, Sample_ID) %>%
  arrange(group, Sample_ID) %>%
  pull(Sample_ID)

df_contrib_snatac$Sample <- factor(df_contrib_snatac$Sample_ID, levels = sample_order_snatac)

sig.colours.snatac <- c(
  SBS1  = "#8DD3C7",
  SBS3  = "#FFFFB3",
  SBS30  = "#BEBADA",
  SBS5 = "#FB8072"
)


df_contrib_snatac$group_wrap <- str_wrap(df_contrib_snatac$group, width = 4)

df_contrib_snatac <- df_contrib_snatac %>%
  mutate(
    Sample_ID = ifelse(
      grepl("^snATAC_", Sample_ID),
      sub("^snATAC_(C9ALS|Control)_([^_]+)_MotorCortex$", "\\2", Sample_ID),
      Sample_ID
    )
  )

df_contrib_snatac <- df_contrib_snatac %>%
  mutate(
    group = factor(group, levels = group_order_snatac)
  )


figure_1E_ATAC<-ggplot(df_contrib_snatac, aes(x = Sample_ID, y = Contribution, fill = Signature)) +
  geom_col(width = 0.9, colour = "black", linewidth = 0.2) +
  facet_grid(. ~ group_wrap, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = sig.colours.snatac) +
  theme_classic() +
  labs(
    x = NULL,
    y = "Number of mutations",
    fill = "Signature"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(size = 9),
    panel.spacing.x = unit(0.8, "lines")
  )

figure_1E_ATAC


#Figure1E, SnRNA
df_Bonsall_meta_SnRNA <- df_Bonsall_meta_SnRNA %>%
  mutate(group = paste0("Bonsall ", Type))
df_Li_meta_SnRNA <- df_Li_meta_SnRNA %>%
  mutate(group = paste0("Li ", Type))
df_Pineda_meta_SnRNA <- df_Pineda_meta_SnRNA %>%
  mutate(group = paste0("Pineda ", Type))

SnRNA_metadata <- bind_rows(data.frame(df_Bonsall_meta_SnRNA, Cohort="Cooper-Knock"), 
                              data.frame(df_Pineda_meta_SnRNA, Cohort="Manolis"),
                              data.frame(df_Li_meta_SnRNA, Cohort="Dracheva"))

group_order_snrna <- c("Bonsall Control", "Bonsall ALS","Pineda Control","Pineda ALS" ,"Li Control", "Li ALS")

SnRNA_metadata$Group <- factor(SnRNA_metadata$group,levels = group_order_snrna, ordered = T)

sample.order <- SnRNA_metadata$Sample_ID[order(SnRNA_metadata$group, SnRNA_metadata$Age_at_death, SnRNA_metadata$Sample_ID)]

SnRNA_metadata$ordered.Sample <- factor(SnRNA_metadata$Sample_ID, 
                                         levels=sample.order, ordered=T)


brain.cosmic.sigs.snrna<-c("SBS5","SBS1","SBS30","SBS6","SBS26","SBS17a","SBS54")
refined_brain_cosmic_sigs_snrna <- signatures[, brain.cosmic.sigs.snrna]

mut_mat_SnRNA <- mut_matrix(vcf_list = grl_snrna, ref_genome = ref_genome)

snrna_cosmic_fit <- fit_to_signatures(mut_mat_SnRNA, refined_brain_cosmic_sigs_snrna)


snrna_cosmic_fit_contribution <- snrna_cosmic_fit$contribution

sig_order_snrna <- order(rowSums(snrna_cosmic_fit_contribution), decreasing = F)
snrna_cosmic_fit_contribution <- snrna_cosmic_fit_contribution[sig_order_snrna, ]
refined_snrna_brain_cosmic_sigs <- refined_brain_cosmic_sigs_snrna[, sig_order_snrna]
snrna_contrib_mat<-snrna_cosmic_fit$contribution




df_contrib_snrna <- as.data.frame(t(snrna_contrib_mat)) %>%
  rownames_to_column("Sample_ID") %>%
  left_join(SnRNA_metadata, by = "Sample_ID") %>%
  pivot_longer(
    cols = starts_with("SBS"),
    names_to = "Signature",
    values_to = "Contribution"
  )

##Keep sample names for Li and Pineda datasets
df_contrib_snrna <- df_contrib_snrna %>%
  mutate(
    Sample_ID = ifelse(
      grepl("^snRNA_", Sample_ID),
      sub("^snRNA_(C9ALS|Control)_([^_]+)_MotorCortex$", "\\2", Sample_ID),
      Sample_ID
    )
  )

df_contrib_snrna <- df_contrib_snrna %>%
  mutate(
    Sample_ID = ifelse(
      grepl("_(ALS|PN)_[0-9]+_snRNA", df_contrib_snrna$Sample_ID),
      sub(".*_(ALS|PN)_([0-9]+)_snRNA.*", "\\2", Sample_ID),
      Sample_ID
    )
  )

sample_order <- df_contrib_snrna %>%
  distinct(group, Sample_ID) %>%
  arrange(group, Sample_ID) %>%
  pull(Sample_ID)

df_contrib_snrna$Sample <- factor(df_contrib_snrna$Sample_ID, levels = sample_order)


sig.colours <- c(
  SBS1  = "#8DD3C7",
  SBS30  = "#BEBADA",
  SBS5 = "#FB8072",
  SBS17a = "#80B1D3",
  SBS26 = "#FDB462",
  SBS54 = "#B3DE69",
  SBS6 = "#FCCDE5"
)


df_contrib_snrna$group_wrap <- str_wrap(df_contrib_snrna$group, width = 4)

df_contrib_snrna <- df_contrib_snrna %>%
  mutate(
    group = factor(group, levels = group_order_snrna),
  )


figure_1E_RNA<-ggplot(df_contrib_snrna, aes(x = Sample_ID, y = Contribution, fill = Signature)) +
  geom_col(width = 0.9, colour = "black", linewidth = 0.2) +
  facet_grid(. ~ group_wrap, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = sig.colours) +
  theme_classic() +
  labs(
    x = NULL,
    y = "Number of mutations",
    fill = "Signature"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(size = 9),
    panel.spacing.x = unit(0.8, "lines")
  )

figure_1E_RNA