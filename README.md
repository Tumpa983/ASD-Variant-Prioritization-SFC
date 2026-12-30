# SFC Variant Prioritization Pipeline

## Overview
This repository contains the computational validation pipeline, benchmark datasets, and diagnostic figures for the **SFC (SFARI × Func × CADD)** variant prioritization algorithm. The SFC score is a lightweight, deterministic, parameter-free formula designed to rank variants by general pathogenicity within SFARI-curated Autism Spectrum Disorder (ASD) candidate genes.

This repository serves as the supplementary code and reproducibility framework for a forthcoming peer-reviewed manuscript, demonstrating a transparent, CPU-accessible, and trio-free baseline for multi-consequence variant triage.

## Methodology
SFC provides a fully auditable, zero-training alternative to black-box deep learning predictors. For each variant $v$ in gene $g_v$, the score combines three complementary public annotations:

$$\text{SFC}(v) = S_{\text{tier}}(g_v) \times F_{\text{VEP}}(v) \times \frac{C_{\text{phred}}(v)}{10}$$

- **SFARI Gene Tier ($S_{\text{tier}}$):** `3.0`, `2.0`, and `1.0` for SFARI Tiers 1, 2, and 3, respectively (unassigned defaulting to `1.0`).
- **Functional Consequence ($F_{\text{VEP}}$):** Parsed from VariCarta's embedded ANNOVAR-style `func` field, mapping high-impact/splicing annotations to `3.0` and remaining populated classes to `1.0`.
- **Evolutionary Deleteriousness ($C_{\text{phred}}$):** Embedded CADD v1.3 PHRED score (missing values imputed to `10.0` for deterministic execution).

At inference time, SFC requires only a variant list, gene symbol, consequence annotation, and CADD score—no parental/trio segregation data, model training, or GPU hardware.

## Key Findings
1. **Full-Cohort Validation & Weight Sensitivity:** On 5,502 ClinVar-matched variant rows (2,070 unique genomic coordinates), SFC achieves an AUROC of **0.8421**, outperforming a same-set CADD v1.3 baseline (**0.8070**; paired bootstrap $\Delta\text{AUROC} = 0.0352$, 95% CI: `0.0281–0.0429`, *p* < 0.001) and a consequence-only baseline (**0.5413**). Perturbing the fixed 3/2/1 weights across five alternative schemes confirms robustness (all outperform CADD by `+0.0153` to `+0.0446` AUROC).
2. **Non-Missense Strength & Missense Boundary:** On non-missense variants (`N = 3,422` rows), SFC achieves an AUROC of **0.8983** vs. **0.7987** for CADD (deduplicated unique non-missense `N = 1,234`: **0.8802** vs. **0.7951**). On the strictly matched subset of `836` unique missense variants, dedicated missense predictors such as AlphaMissense (**0.8319**) and CADD (**0.7239**) outperform SFC (**0.6807** multiplicative, **0.7015** additive), clarifying that SFC is best suited for mixed or non-missense variant lists.
3. **Clinical Utility (Precision at K):** SFC achieves **100.0%** precision in the Top 10 (95% exact binomial CI: `69.2–100.0%`) and Top 50 (`92.9–100.0%`) ranked variants, compared to **70.0%** (`34.8–93.3%`) and **94.0%** (`83.5–98.7%`) for CADD (cohort base rate: 72.9%).
4. **Pathogenicity Enrichment by Score Decile:** Decile binning confirms a strong upward monotonic ranking enrichment (not probability calibration), with observed pathogenicity rising from **27%** in the lowest decile toward **~100%** in the highest deciles.
5. **Subject-Level Aggregation:** Across `2,866` subjects, summed SFC scores correlate with pathogenic variant burden (Spearman $\rho = 0.586$, *p* < 0.001) and retain substantial signal after controlling for total variant count ($\rho_{\text{partial}} = 0.501$, *p* < 0.001; random control $\rho = 0.040$).

## Repository Structure
Click on any file below to view it directly in this repository:

- 📄 **[`SFC_Master_Pipeline.ipynb`](./SFC_Master_Pipeline.ipynb)**: Complete Jupyter notebook containing the SFC pipeline, additive ablation, weight sensitivity analysis, non-missense/unique-coordinate benchmarks, AlphaMissense comparison, exact binomial Precision@K CIs, decile enrichment, and subject-level partial correlations.
- 🐳 **[`Dockerfile`](./Dockerfile)** & 📦 **[`requirements.txt`](./requirements.txt)**: Containerization configuration and pinned environment dependencies for reproducibility.
- 📊 **[`path_a_benchmark.csv`](./path_a_benchmark.csv)**: Head-to-head missense benchmarking results (CADD vs. SFC vs. AlphaMissense).
- 📊 **[`path_b_aggregation_diagnostic.csv`](./path_b_aggregation_diagnostic.csv)**: Statistical matrix evaluating subject-level aggregation schemes.
- 📈 **[`ROC_Comparison.png`](./ROC_Comparison.png)** & **[`PR_Comparison.png`](./PR_Comparison.png)**: Full-cohort ROC and Precision-Recall curves (SFC vs. CADD).
- 📈 **[`Precision_at_K.png`](./Precision_at_K.png)**: Clinical utility visualization comparing Top-*K* review precision.
- 📈 **[`Calibration_Plot_Decile.png`](./Calibration_Plot_Decile.png)**: Decile pathogenicity enrichment curve (ranking monotonicity).
- 📈 **[`Figure_PathB_BarChart.png`](./Figure_PathB_BarChart.png)**: Subject-level confounding diagnostic bar chart.

## Installation & Usage
The pipeline can be executed via the provided Docker container to ensure environment consistency.

**Method 1: Docker (Recommended)**
```bash
# 1. Build the container
docker build -t sfc-pipeline .

# 2. Run the container
docker run -p 8888:8888 sfc-pipeline
