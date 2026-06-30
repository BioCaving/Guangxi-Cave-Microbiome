# Guangxi Cave Microbiome

Code repository for the manuscript **"Guangxi Cave Microbiome"**. Contains the data processing and analysis pipeline used to generate all findings.

## Environment Setup
Dependencies are managed via Conda/Pip and R.

```bash
conda env create -f environment.yml
conda activate cave-microbiome
pip install -r requirements.txt
```
For R dependencies, refer to `r_packages.txt`.

## Execution
Scripts are organized sequentially into 4 modules. Run them from the `code/` directory to preserve relative paths.

```bash
cd code/

# 1. Data Preprocessing
# Core script: Collects initial bin information
python3 01_data_preprocessing/01_collect_bin_info.py

# 2. Diversity and Assembly (R scripts)
# Core script: Calculates alpha diversity indices
Rscript 02_diversity_and_assembly/01_alpha_diversity.R

# 3. Ecological Statistics
# Core script: Constructs co-occurrence networks
python3 03_ecological_statistics/01_cooccurrence_network.py

# 4. Functional and Novelty Analysis
# Core script: Analyzes ARG protection
python3 04_functional_and_novelty/01_ARG_protection_analysis.py
```

