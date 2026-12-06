# ==============================================================================
# Script: Figure2.R
#
# Description:
# This script contains all the necessary R code to reproduce the panels
# presented in Figure 2 of our manuscript.
#
# Usage:
# Run this script after obtaining the required input data and installing
# the necessary R packages.
# ==============================================================================

##load libraries
library(dplyr)
library(readr)
library(ggplot2)


###Create Figure 2A
## Read data
df_Bonsall_meta_SnATAC <- readr::read_delim(
  "/Users/lliu/Desktop/multiomics_manuscript/metadata/Bonsall_SnATAC_metadata.csv",
  delim = ","
)

## Prepare data
df_plot_2A <- df_Bonsall_meta_SnATAC %>%
  dplyr::filter(
    Type %in% c("Control", "ALS"),
    !is.na(Age_at_death),
    !is.na(neuron_mutational_burden)
  ) %>%
  dplyr::mutate(
    Type = factor(Type, levels = c("Control", "ALS"))
  )

## Fit separate regression models to calculate the intersection
lm_ctrl <- lm(
  neuron_mutational_burden ~ Age_at_death,
  data = df_plot_3 %>% dplyr::filter(Type == "Control")
)

lm_als <- lm(
  neuron_mutational_burden ~ Age_at_death,
  data = df_plot_3 %>% dplyr::filter(Type == "ALS")
)

coef_ctrl <- coef(lm_ctrl)
coef_als  <- coef(lm_als)

## Calculate intersection point
x_int <- (coef_als[1] - coef_ctrl[1]) /
  (coef_ctrl[2] - coef_als[2])

y_int <- coef_ctrl[1] + coef_ctrl[2] * x_int

intersection_df <- data.frame(
  Age_at_death = as.numeric(x_int),
  neuron_mutational_burden = as.numeric(y_int)
)

## Fit the full interaction model
model_fit <- lm(
  neuron_mutational_burden ~ Age_at_death * Type,
  data = df_plot_2A
)

coef_table <- summary(model_fit)$coefficients

coef_table

p_interaction <- coef_table[
  "Age_at_death:TypeALS",
  "Pr(>|t|)"
]

interaction_term <- grep(
  "Age_at_death.*:|:.*Age_at_death",
  rownames(coef_table),
  value = TRUE
)

p_interaction <- coef_table[
  interaction_term[1],
  "Pr(>|t|)"
]

p_label <- if (p_interaction < 0.001) {
  "Age × Type interaction: P < 0.001"
} else {
  paste0(
    "Age × Type interaction: P = ",
    format.pval(p_interaction, digits = 3, eps = 0.001)
  )
}


figure_2A <- ggplot(
  df_plot_2A,
  aes(
    x = Age_at_death,
    y = neuron_mutational_burden,
    color = Type
  )
) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 1
  ) +
  geom_point(
    data = intersection_df,
    aes(
      x = Age_at_death,
      y = neuron_mutational_burden
    ),
    inherit.aes = FALSE,
    size = 4,
    shape = 21,
    fill = "black",
    color = "black"
  ) +
  geom_text(
    data = intersection_df,
    aes(
      x = Age_at_death,
      y = neuron_mutational_burden,
      label = paste0(
        "Intersection\nAge = ",
        round(Age_at_death, 1)
      )
    ),
    inherit.aes = FALSE,
    vjust = -1,
    size = 4
  ) +
  annotate(
    geom = "text",
    x = min(df_plot_3$Age_at_death, na.rm = TRUE),
    y = max(df_plot_3$neuron_mutational_burden, na.rm = TRUE),
    label = p_label,
    hjust = 0,
    vjust = 1,
    size = 4.5
  ) +
  labs(
    x = "Age at death",
    y = "Neuronal somatic mutation burden",
    color = "Group"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(color = "black"),
    legend.title = element_blank()
  )

figure_2A


###Create Figure 2B

library(data.table)
library(ggplot2)
library(ggsignif)
burdens<-fread("/Users/lliu/Desktop/worklog/parklab-zhou_luquette_2026_genomic_damage_in_neurodegeneration-85d43b5/analysis/plots/burdens.csv")

als_control_snv_burden <- burdens[
  region != "CB" &
  burden.source == "scan2" &
  celltype == "neuron" &
  amp == "PTA" &
  !phenotype %in% c("AD", "FTD") &
  burden.type != "indel" &
  age > 50 & 
  region.collapse!='PFC'
]

# Create age groups
als_control_snv_burden[, age_group :=
  ifelse(age < 64, "Younger (<64 years)", "Older (≥64 years)")
]

# Control the left-right order
als_control_snv_burden[, age_group :=
  factor(
    age_group,
    levels = c(
      "Younger (<64 years)",
      "Older (≥64 years)"
    )
  )
]

# Control phenotype order
als_control_snv_burden[, phenotype :=
  factor(phenotype, levels = c("ALS", "Control"))
]


figure_2B <- ggplot(
  als_control_snv_burden,
  aes(
    x = phenotype,
    y = burden / expected.burden,
    fill = phenotype
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    linewidth = 0.4
  ) +
  geom_jitter(
    width = 0.15,
    size = 1.5,
    alpha = 0.7
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.3
  ) +
  geom_signif(
    comparisons = list(c("Control", "ALS")),
    test = "wilcox.test",
    textsize = 3,
    size = 0.3,
    margin_top = 0.05
  ) +
  facet_wrap(
    ~ age_group,
    nrow = 1
  ) +
  scale_y_continuous(
    trans = "log2",
    breaks = c(0.5, 0.75, 1, 1.5, 2),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  coord_cartesian(
    ylim = c(0.5, 2.25)
  ) +
  labs(
    x = NULL,
    y = "Observed / expected SNV burden (log2 scale)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text = element_text(color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    panel.spacing = grid::unit(1, "cm")
  )

figure_2B

###Create Figure 2C

#Load libraries
library(MutationalPatterns)
library('dplyr')
library('gridExtra')
library(readr)
library(tidyverse)
library("RColorBrewer")
library("reshape2")
library(BSgenome)

options(timeout = 9999)
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38"
library(ref_genome, character.only = TRUE)

##neuron
vcf_Bonsall_snatac_neuron <- list.files(path = "/Users/lliu/Desktop/multiomics_manuscript/refined_vcf/refined_vcf_Bonsall_SnATAC/Neuron",pattern = "\\.vcf$",full.names = T)
basename_sample_name_Bonsall_snatac_neuron<-basename(vcf_Bonsall_snatac_neuron)
sample_name_Bonsall_snatac_neuron<-gsub(".Neuron.vcf","",basename_sample_name_Bonsall_snatac_neuron)
grl_Bonsall_snatac_neuron <- read_vcfs_as_granges(vcf_Bonsall_snatac_neuron, sample_name_Bonsall_snatac_neuron, ref_genome)

signatures = get_known_signatures(muttype = "snv",incl_poss_artifacts=T)
refined.brain.neuron.snatac.cosmic.sigs<-c("SBS5","SBS3","SBS1","SBS30")
refined_brain_cosmic_sigs_neuron_snatac <- signatures[, refined.brain.neuron.snatac.cosmic.sigs]

mut_mat_Bonsall_SnATAC_neuron <- mut_matrix(vcf_list = grl_Bonsall_snatac_neuron, ref_genome = ref_genome)


Bonsall_snatac_neuron_cosmic_fit <- fit_to_signatures(mut_mat_Bonsall_SnATAC_neuron, refined_brain_cosmic_sigs_neuron_snatac)

Bonsall_snatac_neuron_cosmic_fit_contribution <- Bonsall_snatac_neuron_cosmic_fit$contribution

df_Bonsall_meta_SnATAC<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Bonsall_SnATAC_metadata.csv',',')
df_Li_meta_SnATAC<-read_delim('/Users/lliu/Desktop/multiomics_manuscript/metadata/Li_SnATAC_metadata.csv',',')

df_Bonsall_meta_SnATAC <- df_Bonsall_meta_SnATAC %>%
  mutate(group = paste0("Bonsall ", Type))

df_Li_meta_SnATAC <- df_Li_meta_SnATAC %>%
  mutate(group = paste0("Li ", Type))

SnATAC_metadata <- bind_rows(data.frame(df_Bonsall_meta_SnATAC, Cohort="Bonsall"), 
                              data.frame(df_Li_meta_SnATAC, Cohort="Li"))

group_order_snatac <- c("Bonsall Control", "Bonsall ALS", "Li Control", "Li ALS")

SnATAC_metadata$group <- factor(SnATAC_metadata$group, 
                                levels = group_order_snatac, ordered = T)


df_contrib_Bonsall_snatac_neuron <- as.data.frame(t(Bonsall_snatac_neuron_cosmic_fit_contribution)) %>%
  rownames_to_column("Sample_ID") %>%
  left_join(SnATAC_metadata, by = "Sample_ID") %>%
  pivot_longer(
    cols = starts_with("SBS"),
    names_to = "Signature",
    values_to = "Contribution"
  )

sample_order <- df_contrib_Bonsall_snatac_neuron %>%
  distinct(group, Sample_ID) %>%
  arrange(group, Sample_ID) %>%
  pull(Sample_ID)

df_contrib_Bonsall_snatac_neuron$Sample <- factor(df_contrib_Bonsall_snatac_neuron$Sample_ID, levels = sample_order)

sig.colours.snatac.neuron <- c(
  SBS1  = "#8DD3C7",
  SBS3  = "#FFFFB3",
  SBS30  = "#BEBADA",
  SBS5 = "#FB8072"
)

figure_2C<-ggplot(df_contrib_Bonsall_snatac_neuron, aes(x = Sample_ID, y = Contribution, fill = Signature)) +
  geom_col(width = 0.9, colour = "black", linewidth = 0.2) +
  facet_grid(. ~ group, scales = "free_x",space = "free_x") +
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
    strip.text = element_text(size = 10)
  )

figure_2C

###Create Figure 2D

library(MutationalPatterns)
library('dplyr')
library('gridExtra')
library(readr)
library(tidyverse)
library("RColorBrewer")
library("reshape2")
library(BSgenome)

options(timeout = 9999)
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38"
library(ref_genome, character.only = TRUE)


for (i in 1:ncol(Bonsall_snatac_neuron_cosmic_fit_contribution)) {
  Bonsall_snatac_neuron_cosmic_fit_contribution[, i] <- Bonsall_snatac_neuron_cosmic_fit_contribution[, i] * 
    df_Bonsall_meta_SnATAC$neuron_mutational_burden[match(colnames(Bonsall_snatac_neuron_cosmic_fit_contribution)[i], df_Bonsall_meta_SnATAC$Sample_ID)] / 
    sum(Bonsall_snatac_neuron_cosmic_fit$reconstructed[, i])
}

#rearrange order of mutational signatures. so SBS5 comes out first
snatac.neuron.sig.order <- order(rowSums(Bonsall_snatac_neuron_cosmic_fit_contribution), decreasing = F)
Bonsall_snatac_neuron_cosmic_fit_contribution <- Bonsall_snatac_neuron_cosmic_fit_contribution[snatac.neuron.sig.order, ]

Bonsall_snatac_neuron_cosmic_fit_contribution.df <- as.data.frame(t(Bonsall_snatac_neuron_cosmic_fit_contribution))
Bonsall_snatac_neuron_cosmic_fit_contribution.df$Sample_ID <- rownames(Bonsall_snatac_neuron_cosmic_fit_contribution.df)

Bonsall_snatac_neuron_cosmic_fit_contribution.df <- merge(Bonsall_snatac_neuron_cosmic_fit_contribution.df, df_Bonsall_meta_SnATAC)
Bonsall_snatac_neuron_cosmic_fit_contribution.df.long <- reshape2::melt(Bonsall_snatac_neuron_cosmic_fit_contribution.df, id.vars = colnames(df_Bonsall_meta_SnATAC))

als.type.colours <- c(`Control`="steelblue1",  `ALS`="blueviolet")

###updated version with P value
sbs.plots <- lapply(unique(Bonsall_snatac_neuron_cosmic_fit_contribution.df.long$variable)[4:1], function(x) {
  
  df_sub <- subset(Bonsall_snatac_neuron_cosmic_fit_contribution.df.long, variable == x)
  df_sub$Type <- factor(df_sub$Type)
  df_sub$Age_at_death <- as.numeric(df_sub$Age_at_death)
  
  # keep only complete rows for the model/plot
  df_sub <- df_sub[complete.cases(df_sub[, c("value", "Age_at_death", "Type")]), ]
  df_sub %>% filter(Type %in% c("ALS", "Control"))
  model <- lm(value ~ Age_at_death * factor(Type), data = df_sub)
  coef_table <- summary(model)$coefficients
  #print(summary(model))
  
  # extract all interaction rows
  interaction_rows <- grep("^Age_at_death:factor\\(Type\\)", rownames(coef_table), value = TRUE)
  
  # build label text
  if (length(interaction_rows) > 0) {
    interaction_labels <- sapply(interaction_rows, function(term) {
      grp <- sub("^Age_at_death:factor\\(Type\\)", "", term)
      pval <- coef_table[term, "Pr(>|t|)"]
      paste0(
        "Age_at_death*",grp, ": ",
        ifelse(is.na(pval), "p = NA",
               ifelse(pval < 0.001, "p < 0.001", paste0("p = ", signif(pval, 3))))
      )
    })
    p_label <- paste(interaction_labels, collapse = "\n")
  } else {
    p_label <- "interaction p = NA"
  }
  
  p <- ggplot(df_sub, aes(Age_at_death, value, colour = Type)) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE) +
    theme_classic() +
    scale_colour_manual(values = als.type.colours) +
    ylab(x) +
    theme(
      legend.position = c(0.22, 0.9),
      legend.title = element_blank()
    ) +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = p_label,
      hjust = 1.05, vjust = 1.1,
      size = 3.5
    )
  
  #if (x != "SBS1") p <- p + guides(colour = "none")
  p
})

#print(sbs.plots[[1]])


figure_2D<-sbs.plots[[1]]

figure_2D