# ALS_multiomics_somatic_mutation. 


## Custom Code for Manuscript Reproducibility 

This repository contains the custom scripts and associated metadata  
required to reproduce the figures and analyses presented in our manuscript.  

## Repository Structure 

The repository is organized into two main directories:  

- `script/`: Custom scripts used to perform the analyses and generate
  the main and supplementary figures.  
- `metadata/`: Metadata required for the analyses.  

### Data Availability and Reproducibility 

#### 1. Somatic Variant Calling and Mutational Signature Analysis 

To reproduce the mutational signature analysis, users will need to 
obtain access to the following datasets:

- [Pineda et al., 2024](https://www.cell.com/cell/fulltext/S0092-8674(24)00234-4)
- [Bonsall et al., 2026](doi.org/10.21203/rs.3.rs-9853460/v1)
- [Li et al., 2023](https://www.nature.com/articles/s41467-023-41033-y)

Data preprocessing and somatic variant calling should be performed 
using [SComatic](https://github.com/cortes-ciriano-lab/SComatic), following the parameters and 
procedures described in our manuscript and the original SComatic 
publication [Muyas et al. 2023](https://www.nature.com/articles/s41587-023-01863-z).

#### 2. Reanalysis of PTA-Based Somatic Mutation Data

To reproduce the reanalysis of PTA-based somatic mutation data from 
ALS motor cortex neurons published by [Zhou et al. 2026](https://www.cell.com/cell/fulltext/S0092-8674%2826%2900700-2), please download 
the relevant files from the following Zenodo repository:

- [Zhou et al., – Zenodo Repository](https://zenodo.org/records/20174164)

After downloading and extracting the files, update the corresponding 
file paths in the analysis scripts to reflect your local directory 
structure.

### Citation

If you use or adapt the code in this repository for your research, 
please cite our manuscript:

> Liu, L., van Dijk, C., Bonsall, S., Kazu, R. S., Zhang, S., Cooper-Knock, J., ... & Kenna, K. P. (2026). Altered age-dependent somatic mutational trajectories in ALS motor cortex neurons. bioRxiv, 2026-11.

DOI: 10.64898/2026.11.17.767052.
