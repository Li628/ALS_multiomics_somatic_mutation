# ==============================================================================
# Script: Extended_figures.R
#
# Description:
# This script contains all the necessary R code to reproduce the panels
# presented in Extended figures of our manuscript.
#
# Usage:
# Run this script after obtaining the required input data and installing
# the necessary R packages.
# ==============================================================================
###Extended figure 1a
library(readr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(purrr)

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



Ext_figure1A <- ggplot(SnATAC_metadata,
       aes(x = Cohort, y = Neuron_DP_based, fill = Cohort)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.6) +
  stat_compare_means(
    aes(label = after_stat(
      paste0("P = ", format(p, scientific = FALSE, digits = 2))
    )),
    method = "wilcox.test"
  ) +
  scale_y_continuous(
    labels = scales::label_number()
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = NULL,
    y = "Number of callable sites in Neuron, snATAC",
    fill = "Datasets"
  ) +
  theme(
    axis.text = element_text(color = "black"),
    legend.position = "none",
    panel.border = element_rect(
      color = "black", fill = NA, linewidth = 0.4
    )
  )

Ext_figure1A

###Extended figure 1b

# helper function to read all meandepth values from a set of files
read_depth <- function(path, pattern) {
  files <- list.files(path = path, pattern = pattern, full.names = TRUE)
  
  depths <- unlist(lapply(files, function(f) {
    df <- read_tsv(f, show_col_types = FALSE)
    
    if ("output_coverage" %in% colnames(df)) {
      return(df$output_coverage)
    } else if ("Dp" %in% colnames(df)) {
      return(df$Dp)
    } else {
      stop(paste("No depth column found in file:", f))
    }
  }))
  
  return(depths)
}

# read called and simulated depths
called_depth <- read_depth(
  path = "/Users/lliu/Desktop/multiomics_manuscript/SComatic_neuron_result_with_header/",
  pattern = "\\.calling.step2.filtered.neuron.tsv$"
)

simulated_depth <- read_depth(
  path = "/Users/lliu/Desktop/multiomics_manuscript/simulated_variant/",
  pattern = "\\.txt$"
)

# combine into one dataframe
df_depth_group_hist <- data.frame(
  Depth = c(simulated_depth, called_depth),
  Groups = c(
    rep("simulated", length(simulated_depth)),
    rep("called", length(called_depth))
  )
)



Ext_figure1B <- ggplot(df_depth_group_hist, aes(x = Depth, fill = Groups)) +
  geom_histogram(
    binwidth = 8,
    position = "identity",
    alpha = 0.45,
    color = "white",
    linewidth = 0.2
  ) +
  geom_vline(
    xintercept = 4,
    linetype = "dashed",
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = 20,
    y = 0.9 * max(ggplot_build(
      ggplot(df_depth_group_hist, aes(x = Depth, fill = Groups)) +
        geom_histogram(binwidth = 8)
    )$data[[1]]$count),
    label = "Cutoff: Depth = 4",
    hjust = 0,
    size = 4
  ) +
  scale_x_continuous(
    breaks = seq(0, max(df_depth_group_hist$Depth, na.rm = TRUE) + 8, by = 8),
    expand = c(0.01, 0)
  ) +
  scale_fill_manual(values = c(
    "called" = "#E64B35",
    "simulated" = "#4DBBD5"
  )) +
  labs(
    x = "Mean depth",
    y = "Variant count",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10, color = "black"),
    legend.position = c(0.82, 0.82),
    legend.background = element_blank(),
    legend.key = element_blank()
  )


Ext_figure1B


#ggsave(Ext_figure1B, filename = file.path("/Users/lliu/Desktop/multiomics_manuscript/", "figures", "Fig_1B.pdf"), 
#       width = unit(7, "cm"), height = unit(5, "cm"))


###Extended figure 1c
vafs <- c(0.001, 0.005, 0.01,0.05,0.1,0.5,1)
coverages <- seq(1, 50, by = 1)
min_alt_reads=1


detection_power=function(vaf, coverage, min_alt_reads) {
  1 - pbinom(
    q = min_alt_reads - 1,
    size = coverage,
    prob = vaf
  )
}

power_df = expand.grid(
  VAF = vafs,
  Coverage = coverages
) %>%
  mutate(
    Power = mapply(
      detection_power,
      vaf = VAF,
      coverage = Coverage,
      MoreArgs = list(
        min_alt_reads = min_alt_reads
      )
    )
  )

Ext_figure1C<-ggplot(
  power_df,
  aes(
    x = Coverage,
    y = Power,
    colour = factor(VAF),
    group = factor(VAF)
    )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 0.80,
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed"
  ) +
  labs(
    x = "Read coverage",
    y = paste0(
      "Probability of detecting ≥",
      min_alt_reads,
      " alternate reads"
    ),
    colour = "True VAF",
    title = paste0(
      "Somatic mutation detection power: ≥",
      min_alt_reads,
      " alternate reads"
    )
  ) +
  theme_classic()


Ext_figure1C

###Extended figure 1d
##use refined variants

##step 1: read called variants
files <- list.files(
  path = "/Users/lliu/Desktop/multiomics_manuscript/SComatic_neuron_result_with_header/",
  pattern = "\\.calling.step2.filtered.neuron.tsv$",
  full.names = TRUE
)

df_all <- map_dfr(files, function(f) {
  df <- read_tsv(f, col_types = cols(.default = col_character()) ,show_col_types = FALSE)
  print(problems(df))
  
  df %>%
    mutate(
      Sample = basename(f)   # track source file
    )
})


df_all$Sample <- sub("\\.calling\\.step2\\.filtered\\.neuron\\.tsv$", "", df_all$Sample)

head(df_all$Sample)

df_subset <- df_all[df_all$`#CHROM` == "chr21" & df_all$Cell_types == "Neuron", ]

##step2: read simulated variant

files <- list.files(
  path = "/Users/lliu/Desktop/multiomics_manuscript/intersection/",
  pattern = "\\.intersected.txt$",
  full.names = TRUE
)

df_simulated <- map_dfr(files, function(f) {
  df <- read_tsv(f, col_types = cols(.default = col_character()) ,show_col_types = FALSE)
  print(problems(df))
  
  df %>%
    mutate(
      Sample = basename(f)   # track source file
    )
})

df_simulated$Sample <- sub("\\.intersected\\.txt$", "", df_simulated$Sample)

####step3: get intersection of df_simulated & df_all
head(df_subset)
head(df_simulated)


df_intersect <- df_subset %>%
  inner_join(
    df_simulated,
    by = c(
      "#CHROM" = "chromosome",
      "End" = "end",
      "REF" = "ref_allele",
      "ALT" = "alt_allele",
      "Sample" = "Sample"
    )
  )



###calcutate sensitivities

# total simulated variants at each read depth
simulated_counts <- df_simulated %>%
  group_by(output_coverage) %>%
  summarise(simulated_variants = n(), .groups = "drop")


# total called variants at each read depth
called_counts <- df_intersect %>%
  group_by(Dp) %>%
  summarise(called_variants = n(), .groups = "drop")


df_sensitivity_table <- simulated_counts %>%
  left_join(called_counts, by = c("output_coverage" = "Dp")) %>%
  mutate(
    called_variants = ifelse(is.na(called_variants), 0, called_variants)
  ) %>%
  rename(read_depth = output_coverage)


df_sensitivity_table <- df_sensitivity_table %>%
  mutate(sensitivity = called_variants / simulated_variants)

df_sensitivity_table <- df_sensitivity_table %>%
  mutate(read_depth = as.numeric(read_depth)) %>%
  arrange(read_depth)


##reorganize dafaframe for plotting
df_plot_1d <- df_sensitivity_table %>%
  mutate(
    se = sqrt(sensitivity * (1 - sensitivity) / simulated_variants),
    lower = pmax(0, sensitivity - 1.96 * se),
    upper = pmin(1, sensitivity + 1.96 * se)
  )


Ext_figure1D <- ggplot(df_plot_1d, aes(x = read_depth, y = sensitivity)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_line(alpha = 0.7) +
  geom_smooth(method = "loess", se = FALSE, color = "#E64B35", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15) +
  theme_classic(base_size = 13) +
  scale_x_continuous(
    breaks = c(1,2,5,10,20,25,30,50,100),
    expand = c(0.01, 0)
  ) +
  scale_y_continuous(
    limits = c(0,1),
    breaks = seq(0,1,0.2)
  ) +
  geom_vline(xintercept = 4, linetype = "dashed", color = "grey40") +
  annotate("text", x = 5, y = 0.2, label = "Depth = 4", hjust = 0, size = 4) +
  geom_vline(xintercept = 25, linetype = "dashed", color = "#E64B35",linewidth = 1) +
  geom_vline(xintercept = 30, linetype = "dashed", color = "#E64B35",linewidth = 1) +
  labs(
    x = "Read depth (simulated)",
    y = "Detection sensitivity",
    title = "Sensitivity of variant detection as a function of read depth"
  ) +
  theme(
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11, color = "black"),
    plot.title = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  )

Ext_figure1D


###Extended figure 2a
library(pracma)

##sset up function for signature refit
refit_signature_stepwise <- function(mut_mat_input,sigs2fit){
  # Set all sigs to sum to 1
  for (i in 1:ncol(sigs2fit)) {
    sigs2fit[, i] <- sigs2fit[, i] / sum(sigs2fit[, i])
  }
  # Start with 0 fitted signatures - constant profile
  sig.used <- rep(F, ncol(sigs2fit))
  resid.0 <- sum(mut_mat_input^2)
  prev.resid <- resid.0
  # Find the first best-fitting signature
  next.resids <- sapply(which(!sig.used), function(i) {
    this.ssq <- do.call(sum, lapply(1:ncol(mut_mat_input), function(j) {
      lsqnonneg(sigs2fit[, i, drop=F], mut_mat_input[, j])$resid.norm
    }))
  })
  sig.used[!sig.used][which.min(next.resids)] <- T
  print(colnames(sigs2fit)[which(sig.used)]) # "SBS5" is best fitting signature
  next.resid <- min(next.resids)
  # Iteratively add signatures to the fit
  fit.resid <- rep(NA, ncol(sigs2fit))
  fit.resid[1] <- next.resid
  i <- 2
  while ((prev.resid - next.resid) / prev.resid > 0.01) {
    next.resids <- sapply(which(!sig.used), function(i) {
      this.sig.used <- sig.used
      this.sig.used[i] <- T
      this.ssq <- do.call(sum, lapply(1:ncol(mut_mat_input), function(j) {
        lsqnonneg(sigs2fit[, this.sig.used, drop=F], mut_mat_input[, j])$resid.norm
      }))
    })
    sig.used[!sig.used][which.min(next.resids)] <- T
    print(colnames(sigs2fit)[which(sig.used)])
    prev.resid <- next.resid
    next.resid <- min(next.resids)
    fit.resid[i] <- next.resid
    i <- i + 1
  }
  fit.resid.improvement <- - fit.resid[2:length(fit.resid)] + fit.resid[1:(length(fit.resid)-1)]
  return(fit.resid.improvement)
}

##Read SnATAC all data
vcf_Li_snatac <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Li_SnATAC/motorcortex_als",pattern = "\\.vcf$",full.names = T)
vcf_Bonsall_snatac <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Bonsall_SnATAC",pattern = "\\.vcf$",full.names = T)
vcf_snatac_files <-c(vcf_Li_snatac,vcf_Bonsall_snatac)
basename_sample_name_snatac<-basename(vcf_snatac_files)
sample_name_snatac<-gsub(".full.vcf","",basename_sample_name_snatac)
grl_snatac <- read_vcfs_as_granges(vcf_snatac_files, sample_name_snatac, ref_genome)
grl_snatac_samplenames <-c(rep("Li SnATAC", 12),rep("Bonsall SnATAC", 67))

signatures = get_known_signatures(muttype = "snv",incl_poss_artifacts=T)
brain.cosmic.sigs <- c('SBS18','SBS5','SBS3','SBS1','SBS8','SBS30','SBS6','SBS15','SBS26','SBS17a','SBS17b','SBS20','SBS42','SBS54','SBS88','SBS16','SBS19','SBS12','SBS89','SBS32')
brain_cosmic_sigs <- signatures[, brain.cosmic.sigs]

mut_mat_SnATAC <- mut_matrix(vcf_list = grl_snatac, ref_genome = ref_genome)

fit_resid_improvement_snatac<-refit_signature_stepwise(mut_mat_SnATAC,brain_cosmic_sigs)

##Plot S2A 
df_elbow_snatac <- data.frame(
  n_signatures = 2:(sum(!is.na(fit_resid_improvement_snatac)) + 1),
  improvement_sse = fit_resid_improvement_snatac[!is.na(fit_resid_improvement_snatac)]
)

sse_cutoff_atac <- 200000

Ext_figure2A <- ggplot(df_elbow_snatac, aes(x = n_signatures, y = improvement_sse)) +
  geom_line(linewidth = 0.7, colour = "black") +
  geom_point(size = 2.2, colour = "black") +
  geom_hline(
    yintercept = sse_cutoff_atac,
    colour = "red",
    linewidth = 0.5
  ) +
  scale_x_continuous(
    breaks = df_elbow_snatac$n_signatures
  ) +
  labs(
    x = "Number of COSMIC signatures",
    y = "Improvement in reconstructed profile SSE"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 12),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.4
    )
  )

Ext_figure2A

###Extended figure 2b
vcf_Li_snrna <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Li_SnRNA/motorcortex",pattern = "\\.vcf$",full.names = T)
vcf_Pineda_snrna <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Pineda_SnRNA/als",pattern = "\\.vcf$",full.names = T)
vcf_Bonsall_snrna <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Bonsall_SnRNA",pattern = "\\.vcf$",full.names = T)
vcf_snrna_files <-c(vcf_Li_snrna,vcf_Pineda_snrna,vcf_Bonsall_snrna)
basename_sample_name_snrna<-basename(vcf_snrna_files)
sample_name_snrna<-gsub(".full.vcf","",basename_sample_name_snrna)
grl_snrna <- read_vcfs_as_granges(vcf_snrna_files, sample_name_snrna, ref_genome)
grl_snrna_samplenames <-c(rep("Li SnRNA", 12),rep("Pineda SnRNA", 39),rep("Bonsall SnRNA", 66))


mut_mat_SnRNA <- mut_matrix(vcf_list = grl_snrna, ref_genome = ref_genome)
fit_resid_improvement_snrna<-refit_signature_stepwise(mut_mat_SnRNA,brain_cosmic_sigs)


##Plot S2B 
df_elbow_snrna <- data.frame(
  n_signatures = 2:(sum(!is.na(fit_resid_improvement_snrna)) + 1),
  improvement_sse = fit_resid_improvement_snrna[!is.na(fit_resid_improvement_snrna)]
)

sse_cutoff_rna <- 20000000

Ext_figure2B <- ggplot(df_elbow_snrna, aes(x = n_signatures, y = improvement_sse)) +
  geom_line(linewidth = 0.7, colour = "black") +
  geom_point(size = 2.2, colour = "black") +
  geom_hline(
    yintercept = sse_cutoff_rna,
    colour = "red",
    linewidth = 0.5
  ) +
  scale_x_continuous(
    breaks = df_elbow_snrna$n_signatures
  ) +
  labs(
    x = "Number of COSMIC signatures",
    y = "Improvement in reconstructed profile SSE"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 12),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.4
    )
  )

Ext_figure2B

###Extended figure 2c
vcf_Li_snatac_neuron <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Li_SnATAC/clean_vcf/ALS_Control_MotorCortex",pattern = "\\.vcf$",full.names = T)
vcf_Bonsall_snatac_neuron <- list.files(path = "/Users/lliu/Library/CloudStorage/OneDrive-UMCUtrecht/Bureaublad/multiomics_manuscript/refined_vcf/refined_vcf_Bonsall_SnATAC/Neuron",pattern = "\\.vcf$",full.names = T)
vcf_snatac_neuron_files <-c(vcf_Li_snatac_neuron,vcf_Bonsall_snatac_neuron)
basename_sample_name_snatac_neuron<-basename(vcf_snatac_neuron_files)
sample_name_snatac_neuron<-gsub(".Neuron.vcf","",basename_sample_name_snatac_neuron)
grl_snatac_neuron <- read_vcfs_as_granges(vcf_snatac_neuron_files, sample_name_snatac_neuron, ref_genome)
grl_snatac_samplenames <-c(rep("Li SnATAC", 11),rep("Bonsall SnATAC", 67))

mut_mat_SnATAC_neuron <- mut_matrix(vcf_list = grl_snatac_neuron, ref_genome = ref_genome)
fit_resid_improvement_snatac_neuron<-refit_signature_stepwise(mut_mat_SnATAC_neuron,brain_cosmic_sigs)

##Plot S2C

df_elbow_snatac_neuron <- data.frame(
  n_signatures = 2:(sum(!is.na(fit_resid_improvement_snatac_neuron)) + 1),
  improvement_sse = fit_resid_improvement_snatac_neuron[!is.na(fit_resid_improvement_snatac_neuron)]
)

sse_cutoff_atac_neuron <- 140000

Ext_figure2C <- ggplot(df_elbow_snatac_neuron, aes(x = n_signatures, y = improvement_sse)) +
  geom_line(linewidth = 0.7, colour = "black") +
  geom_point(size = 2.2, colour = "black") +
  geom_hline(
    yintercept = sse_cutoff_atac_neuron,
    colour = "red",
    linewidth = 0.5
  ) +
  scale_x_continuous(
    breaks = df_elbow_snatac_neuron$n_signatures
  ) +
  labs(
    x = "Number of COSMIC signatures",
    y = "Improvement in reconstructed profile SSE"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 12),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.4
    )
  )


Ext_figure2C

###Extended figure 3a
library(broom)

# Prepare data
df_snrna_combined <- bind_rows(
  df_Bonsall_meta_SnRNA %>%
    filter(Type == "Control") %>%
    mutate(group = "Bonsall_SnRNA"),
  
  df_Li_meta_SnRNA %>%
    filter(Type == "Control") %>%
    mutate(group = "Li_SnRNA"),

  df_Pineda_meta_SnRNA %>%
    filter(Type == "Control") %>%
    mutate(group = "Pineda_SnRNA"),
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
      levels = c("Bonsall_SnRNA", "Li_SnRNA","Pineda_SnRNA")
    )
  )

######Need to update code above


df_plot_snrna_control <- df_snrna_combined %>%
  filter(
    is.finite(Age_at_death),
    is.finite(Zscore_Neuron_mutational_burden),
    !is.na(group)
  )

snrna_control_results <- df_plot_snrna_control %>%
  group_by(group) %>%
  group_modify(~{
    model <- lm(Zscore_Neuron_mutational_burden ~ Age_at_death, data = .x)
    tidy(model)
  }) %>%
  filter(term == "Age_at_death") %>%
  select(group, estimate, p.value)

snrna_control_p_labels <- snrna_control_results %>%
  mutate(
    label = paste0(
      "\nP = ", signif(p.value, 2)
    )
  )

snrna_dataset_colours <- c(
  "Bonsall_SnRNA" = "#0072B2",
  "Li_SnRNA" = "#D55E00",
  "Pineda_SnRNA" = "#009E73"
)

snrna_control_p_anno <- snrna_control_p_labels %>%
  mutate(
    x = case_when(
      group == "Bonsall_SnRNA" ~ 90,
      group == "Li_SnRNA" ~ 75,
      group == "Pineda_SnRNA" ~ 60
    ),
    y = case_when(
      group == "Bonsall_SnRNA" ~ 1,
      group == "Li_SnRNA" ~ 0.5,
      group == "Pineda_SnRNA" ~ 1
    )
  )

Ext_figure3A <- ggplot(
  df_plot_snrna_control,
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
    data = snrna_control_p_anno,
    aes(x = x, y = y, label = label, colour = group),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.8
  ) +
  scale_colour_manual(
    values = snrna_dataset_colours,
    labels = c(
      "Bonsall_SnRNA" = "Bonsall snRNA",
      "Li_SnRNA" = "Li snRNA",
      "Pineda_SnRNA" = "Pineda snRNA"

    )
  ) +
  scale_fill_manual(
    values = snrna_dataset_colours,
    labels = c(
      "Bonsall_SnRNA" = "Bonsall snRNA",
      "Li_SnRNA" = "Li snRNA",
      "Pineda_SnRNA" = "Pineda snRNA"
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

Ext_figure3A


####Extended figure 3b
library(coin)



df_Bonsall_Pineda_PMI_control <- bind_rows(df_Pineda_meta_SnRNA_control, df_Bonsall_meta_SnRNA_control)
df_Bonsall_Pineda_PMI_control$group <- as.factor(df_Bonsall_Pineda_PMI_control$group)



df_Bonsall_Pineda_PMI_control <- bind_rows(
  df_Pineda_meta_SnRNA_control,
  df_Bonsall_meta_SnRNA_control
) %>%
  mutate(
    group = factor(
      group,
      levels = c("Pineda_snRNA", "Bonsall_snRNA"),
      labels = c("Pineda\nsnRNA", "Bonsall\nsnRNA")
    ),
    PMI = as.numeric(PMI)
  ) %>%
  filter(
    is.finite(PMI),
    !is.na(group)
  )

set.seed(666)

pmi_test <- independence_test(
  PMI ~ group,
  data = df_Bonsall_Pineda_PMI_control,
  distribution = "approximate"
)

p_val <- pvalue(pmi_test)

p_star <- case_when(
  p_val <= 0.0001 ~ "****",
  p_val <= 0.001  ~ "***",
  p_val <= 0.01   ~ "**",
  p_val <= 0.05   ~ "*",
  TRUE            ~ "ns"
)

p_label <- paste0(p_star, "\nP = ", signif(p_val, 3))


p_val <- pvalue(pmi_test)


stat_pmi <- data.frame(
  group1 = "Pineda\nsnRNA",
  group2 = "Bonsall\nsnRNA",
  y.position = max(df_Bonsall_Pineda_PMI_control$PMI, na.rm = TRUE) * 1.12,
  label = p_label
)

dataset_cols <- c(
  "Pineda\nsnRNA" = "#009E73",
  "Bonsall\nsnRNA" = "#0072B2"
)

Ext_figure3B <- ggplot(
  df_Bonsall_Pineda_PMI_control,
  aes(x = group, y = PMI, fill = group)
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.45,
    alpha = 0.75
  ) +
  geom_jitter(
    aes(colour = group),
    width = 0.10,
    size = 2,
    alpha = 0.75
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    shape = 21,
    size = 2.5,
    fill = "white",
    colour = "black",
    stroke = 0.5
  ) +
  scale_fill_manual(values = dataset_cols) +
  scale_colour_manual(values = dataset_cols) +
  labs(
    x = NULL,
    y = "Post-mortem interval (hours)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
  ) +
  coord_cartesian(
    ylim = c(
      0,
      max(df_Bonsall_Pineda_PMI_control$PMI, na.rm = TRUE) * 1.15
    )
  )

Ext_figure3B<-Ext_figure3B +
  stat_pvalue_manual(
    stat_pmi,
    label = "label",
    tip.length = 0.01,
    size = 4,
    bracket.size = 0.4
  ) +
  coord_cartesian(
    ylim = c(
      0,
      max(df_Bonsall_Pineda_PMI_control$PMI, na.rm = TRUE) * 1.25
    )
  )

Ext_figure3B
####Extended figure 3c

df_plot <- df_Pineda_meta_SnRNA_control %>%
  mutate(
    Age_at_death = as.numeric(Age_at_death),
    PMI = as.numeric(PMI),
    neuron_mutational_burden = as.numeric(neuron_mutational_burden)
  ) %>%
  filter(
    is.finite(Age_at_death),
    is.finite(PMI),
    is.finite(neuron_mutational_burden)
  )

# Step 1: model mutation burden as a function of age
fit_age <- lm(neuron_mutational_burden ~ Age_at_death, data = df_plot)

# Step 2: extract residual burden after removing age effect
df_plot <- df_plot %>%
  mutate(
    age_adjusted_residual = residuals(fit_age)
  )

# Step 3: test whether residual burden is associated with PMI
fit_resid_pmi <- lm(age_adjusted_residual ~ PMI, data = df_plot)

summary(fit_resid_pmi)


p_val <- summary(fit_resid_pmi)$coefficients["PMI", "Pr(>|t|)"]
beta_val <- summary(fit_resid_pmi)$coefficients["PMI", "Estimate"]

label_text <- paste0(
  #"β = ", signif(beta_val, 3),
  "\nP = ", signif(p_val, 3)
)

Ext_figure3C<-ggplot(df_plot, aes(x = PMI, y = age_adjusted_residual)) +
  geom_point(size = 2.2, alpha = 0.75) +
  geom_smooth(method = "lm", se = TRUE, colour = "black", linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  annotate(
    "text",
    x = min(df_plot$PMI, na.rm = TRUE),
    y = max(df_plot$age_adjusted_residual, na.rm = TRUE),
    label = label_text,
    hjust = 0,
    vjust = 1,
    size = 4
  ) +
  labs(
    x = "Post-mortem interval (PMI)",
    y = "Age-adjusted residual neuronal mutation burden"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
  )

Ext_figure3C



####Extended figure 4a
STMN2_all <- read.table("/Users/lliu/Desktop/multiomics_manuscript/stmn2/Neuron_barcode_STMN2_Cooper-knock_snrna_2026.2.19.csv",sep=',', header = TRUE)

counts_sample_df <- as.data.frame(table(STMN2_all$Sample_ID))
colnames(counts_sample_df) <- c("Sample_ID","count")

counts_sample_df <- STMN2_all %>%
  count(Sample_ID, Type)

Ext_figure4A<-ggplot(counts_sample_df,
       aes(x = reorder(Sample_ID, n), y = n, fill = Type)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_classic() +
  labs(
    x = "Sample",
    y = "Number of STMN2 Cryptic exon within neuron"
    #title = "Neuronal STMN2 Cryptic exon count per sample"
  )

Ext_figure4A


####Extended figure 4b
df_sample_fullinfo<-left_join(df_sample,df_Bonsall_meta_SnATAC, by = "Sample_ID")


#df_sample 
#df_Bonsall_meta_SnATAC 

df_sample_fullinfo['STMN2_fraction_neuron']=df_sample_fullinfo['n']/df_sample_fullinfo['Neuron']

df_sample_fullinfo$STMN2_percent_neuron <- df_sample_fullinfo$STMN2_fraction_neuron * 100

Ext_figure4B<-ggplot(df_sample_fullinfo, aes(x = Age_at_death.x, y = STMN2_percent_neuron, color = Type.x)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE) +
  stat_regline_equation(label.y = 0.58) +
  stat_cor(method = "spearman", label.y = 0.52) +
  theme_classic() +
  labs(
    x = "Age at death",
    y = "Neuronal STMN2 cryptic exon percentage (%)"
    #title = "Neuronal STMN2 cryptic exon percentage vs age at death, Bonsall snATAC"
  )

Ext_figure4B