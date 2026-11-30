# SHERLOC Model
This repository contains the code associated with the manuscript "Development and Validation of the SHERLOC Model (doi: 10.64898/2026.11.27.26369000): A Disease Model for Non-Small Cell Lung Cancer". Where the development and validation of the "Simulation for the Health Economics of Routine NSCLC Oncology in Canada" or SHERLOC model contained in this repository is described and a case study is performed evaluating the cost effectiveness of the FLAURA2 and MARIPOSA trials, two trials comparing Osimertinib plus platinum pemetrexed and Amivantimab plus Lazertinib against Osimertinib monotherapy in the first line EGFR positive setting. All code was created in R (version 4.3.2).

The article is available as a pre-print on medRxiv (to be updated upon publication in a peer reviewed journal), please cite as:
Griffin, D. C., Shamsi, S. I. A., Gibson, A. AW., Dean, M. L., Navani, V., Cheung, W. Y., Tremblay, A., & Spackman, E. (2026). Development and Validation of the SHERLOC Model: A Disease Model for Non-Small Cell Lung Cancer. medRxiv. https://doi.org/10.64898/2026.11.27.26369000

# Project Structure
```
├── README.md
├── NSCLC microsim scripts/
│   ├── SHERLOC microsim Het Data/          # Regression model parameters and covariance matrices
│   ├── SHERLOC microsim Het Data Alt/          # Regression model parameters and covariance matrices
│   ├── SHERLOC microsim git prob.R     # Probabilistic microsimulation model 
│   ├── Parms_sample_het.R            	  # Samples parametric distribution parameters
│   ├── Parms_sample_het_alt.R            	  # Samples parametric distribution parameters for alternate model
│   ├── 
│   ├── SHERLOC microsim git.R          # deterministic microsimulation model
│   ├── Probs_determ_het.R                # Computes transition probabilities for early stages
│   ├── Probs_determ_het_alt.R                # Computes transition probabilities for early stages in alternate model
│   ├── Probs_determ_het_late.R                # Computes transition probabilities for late stages
│   ├── Probs_determ_het_late_alt.R                # Computes transition probabilities for late stages in alternate model
│   ├── Outputs/                 
│   ├── Save_outputs_prob.R  		  # Save results from 'NSCLC microsim git prob.R' to 'outputs/'
│   ├── Save_outputs_determ.R   	  # Save results from 'NSCLC microsim git.R' to 'outputs/'
│   ├── Determ_analysis.R    		      # Summary statistics and plots for the deterministic model
│   └── Prob_analysis.R                 # Summary statistics and plots for the probabilistic model
```

# Requirements
```
install.packages(c("parallel","flexsurv","survival", "MASS","ggplot2","tidyverse","scales", "patchwork","truncnorm"))
```

# Reproducibility Instructions
To reproduce the results of the study the ‘R’ file should be downloaded and the working directory set to the ‘R’  folder. From there, the model need only be run. Uncommenting the various code chunks that contain parameters for the internal validation and alternate model should reproduce the alternate and internal model results
