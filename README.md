# Cellular Context-Dependent Role of SLC7A11 in Ferroptosis Resistance and Tumor Progression in Adult Diffuse Glioma

## Overview

This repository contains an integrative multi-cohort computational framework for investigating the cellular context-dependent role of SLC7A11 in adult diffuse gliomas.

The study combines bulk RNA-seq analysis (TCGA), external validation (CGGA), single-cell RNA sequencing (scRNA-seq), and explainable machine learning (XGBoost + SHAP) to develop a context-aware prognostic model for glioma using an 8-gene ferroptosis signature.

The framework addresses a critical clinical challenge: while SLC7A11 is significantly upregulated in Glioblastoma (GBM), its raw bulk expression fails to predict overall survival due to the "dilution effect" of the tumor microenvironment.

The pipeline bridges this gap through:

1. **Single-Cell Resolution:** Identifying that SLC7A11 is predominantly localized to malignant subpopulations (astrocytoma-like cells) rather than immune/stromal compartments.
2. **Ferroptosis Risk Score (FRS):** Constructing a multi-gene Cox regression model that outperforms single-gene biomarkers in TCGA.
3. **Cross-Cohort Generalization:** Overcoming platform-specific batch effects (RSEM vs. HiSeq) using XGBoost equipped with Quantile Transformation, achieving robust external validation in the Chinese CGGA cohort.

---

## Who Should Use This Repository

This repository is designed for:

- Bioinformatics researchers working on glioma and ferroptosis.
- Data scientists applying machine learning (XGBoost, SHAP) to multi-omics data.
- Researchers interested in single-cell RNA-seq analysis (Scanpy) and cellular deconvolution.
- Clinical researchers exploring prognostic biomarkers for brain tumors.

---

## Key Features

- **Multi-modal Integration:** Integrates Bulk RNA-seq (TCGA), external validation (CGGA), single-cell (CGGA scRNA-seq), and protein-level data (HPA).
- **Explainable AI (SHAP):** Identifies feature contributions (GCLM, TFRC, SLC7A11) driving GBM classification.
- **Batch Effect Mitigation:** Implements unsupervised Quantile Transformation to align distributions across TCGA and CGGA without data leakage.
- **Single-Cell Annotation:** Uses canonical marker genes (PTPRC, CD68, GFAP, OLIG2) to precisely localize SLC7A11.
- **Robust External Validation:** Achieves an AUC-ROC of 0.824, accuracy of 71.8%, and sensitivity of 83% for GBM detection in the independent CGGA cohort.

---

## Performance Results

### External Validation in CGGA Cohort

The XGBoost model (trained on TCGA) was evaluated on an independent Chinese cohort (CGGA; n = 692) after applying Quantile Transformation.

The model demonstrated robust and highly generalizable discriminatory performance.

**Note:** The linear Ferroptosis Risk Score (FRS) achieved exceptional stratification in TCGA (p < 0.0001) but failed in CGGA (p = 0.44), highlighting the necessity of non-linear ML models for cross-cohort generalization.

**Figure 1. ROC Curve for CGGA External Validation**

\<p align="center">   \<img src="./images/CGGA_ROC_Curve.png" alt="ROC Curve for CGGA External Validation" width="750"> \</p>

**Figure 2. Confusion Matrix on CGGA Cohort**

\<p align="center">   \<img src="./images/CGGA_Confusion_Matrix.png" alt="Confusion Matrix on CGGA Cohort" width="650"> \</p>

### Single-Cell RNA Sequencing

Single-cell analysis revealed that SLC7A11 is not uniformly expressed across all malignant cells.

It is predominantly localized to specific malignant subpopulations (GFAP+ astrocytoma-like and OLIG2+ oligodendrocyte-like cells), with minimal expression in immune (PTPRC+) and macrophage/microglia (CD68+) compartments.

**Figure 3. SLC7A11 Expression in CGGA Single Cells (UMAP)**

\<p align="center">   \<img src="./images/SingleCell_UMAP_SLC7A11_Final.png" alt="SLC7A11 Expression in CGGA Single Cells (UMAP)" width="850"> \</p>


---

## Quick Start

### Prerequisites

- Python 3.10 or higher
- R 4.2 or higher (for specific statistical analyses)
- 8GB+ RAM (16GB recommended for single-cell analysis)

### Installation

**1. Clone the repository:**

```bash
git clone https://github.com/AlirezaRahi/Cellular-Context-Dependent-Role-of-SLC7A11.git
cd Cellular-Context-Dependent-Role-of-SLC7A11
```

**2. Create a virtual environment (optional but recommended):**

```bash
python -m venv venv
```

Activate the environment:

```bash
# Linux / macOS
source venv/bin/activate

# Windows
venv\Scripts\activate
```

**3. Install required packages:**

```bash
pip install -r requirements.txt
```

### Requirements (`requirements.txt`)

```text
pandas>=1.5.0
numpy>=1.23.0
scikit-learn>=1.2.0
xgboost>=1.7.0
shap>=0.41.0
matplotlib>=3.6.0
seaborn>=0.12.0
lifelines>=0.27.0
scanpy>=1.9.0
openpyxl>=3.0.0
```

---

## Dataset Setup

### TCGA and CGGA Data Preparation

Download the required datasets:

- **TCGA-GBMLGG:** [UCSC Xena Platform](https://xenabrowser.net/)
- **CGGA (mRNAseq_693 & scRNAseq_6148):** [CGGA Database](http://www.cgga.org.cn/)

### Dataset Directory Structure

Organize the downloaded datasets as follows:

```text
data/
├── TCGA/
│   ├── HiSeqV2
│   ├── GBMLGG_clinicalMatrix
│   └── GBMLGG_survival.txt
│
├── CGGA/
│   ├── CGGA.mRNAseq_693.RSEM-genes.20200506.txt
│   └── CGGA.mRNAseq_693_clinical.20200506.txt
│
└── CGGA_scRNA/
    └── CGGA.scRNAseq_6148.count.matrix.tsv
```

**Data Usage Notice:** The TCGA and CGGA datasets are subject to their own licensing and usage terms. Users must ensure compliance with the original dataset agreements.

---

## Usage Instructions

### 1. Data Preprocessing & Integration

Run `Data Integration.py` to merge TCGA expression, clinical, and survival data.

```bash
python "Data Integration.py"
```

### 2. Differential Expression & Survival Analysis

Run `03_first_plots.py`, `04_survival_analysis.py`, and `06_cox_regression.py` to generate the survival curves and Cox regression results.

```bash
python 03_first_plots.py
python 04_survival_analysis.py
python 06_cox_regression.py
```

### 3. Machine Learning & SHAP Analysis

Run `08_machine_learning_shap.py` to train the XGBoost model and generate SHAP summary/waterfall plots.

```bash
python 08_machine_learning_shap.py
```

### 4. External Validation (CGGA)

Run `10_validation_plots.py` to apply Quantile Transformation and evaluate the model on the CGGA cohort.

This generates the ROC curve and confusion matrix.

```bash
python 10_validation_plots.py
```

### 5. Single-Cell Analysis

Run `Single-Cell.py` to process the CGGA scRNA-seq data, perform UMAP, and visualize SLC7A11 expression across cellular subpopulations.

```bash
python Single-Cell.py
```

---

## Model Architecture

### XGBoost Classifier

- **Input Features:** 8 ferroptosis-related genes (SLC7A11, GPX4, ACSL4, GCLC, GCLM, SLC3A2, TFRC, AIFM2) + Patient Age.
- **Hyperparameters:** Learning rate = 0.05, n_estimators = 200, max_depth = 4.
- **Class Imbalance:** Handled via `scale_pos_weight`.
- **Preprocessing:** Unsupervised Quantile Transformation (normal distribution) applied independently to TCGA and CGGA to prevent data leakage.

### Ferroptosis Risk Score (FRS)

**Formula:**

\[
FRS = \sum (\beta_i \times Expr_i)
\]

- **Method:** Multivariate Cox proportional hazards regression (Z-score normalized expression).
- **Stratification:** Patients divided into High/Low risk groups based on median FRS.

---

## Citation

If you use this code in your research, please cite:

> **[Citation will be updated upon publication]**

---

## Publication

- **Title:** Cellular Context-Dependent Role of SLC7A11 in Ferroptosis Resistance and Tumor Progression in Adult Diffuse Glioma: An Integrative Multi-Cohort, Single-Cell, and Machine Learning Study
- **Journal:** Under Review / To be updated
- **DOI:** To be updated
- **Publication Date:** To be updated

**GitHub Release:** v1.0.0

---

## License

This work is licensed under a **Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0)**.

### Summary of License Terms

- **Attribution:** You must give appropriate credit, provide a link to the license, and indicate if changes were made.
- **NonCommercial:** You may not use the material for commercial purposes.
- **NoDerivatives:** If you remix, transform, or build upon the material, you may not distribute the modified material.

*Commercial Use: For commercial licensing or collaboration inquiries, please contact the author directly.*

---

## Areas for Contribution

Contributions and future extensions to this project may include:

- Integration of spatial transcriptomics data.
- Extension to 3D single-cell embedding visualization.
- Development of a web-based interface for clinical risk prediction.
- Docker containerization for reproducible pipelines.

---

## Frequently Asked Questions (FAQ)

**Q1: Why did the linear Ferroptosis Risk Score (FRS) fail in the CGGA cohort?**

A: The FRS is a rigid linear model sensitive to platform-specific expression distributions (RSEM vs. HiSeq). Cross-cohort batch effects distort the absolute expression values, causing the model to lose prognostic significance (p = 0.44).

**Q2: How did the XGBoost model overcome this batch effect?**

A: We applied an unsupervised **Quantile Transformation** independently to each cohort. This maps features to a normal distribution, aligning the underlying probability distributions without using outcome labels, thereby preventing data leakage and allowing the model to generalize (AUC = 0.824).

**Q3: Why is SLC7A11 not a significant independent predictor of survival in bulk RNA-seq?**

A: Due to the **Dilution Effect**. Single-cell analysis revealed that SLC7A11 is highly expressed only in malignant subpopulations (astrocytoma-like cells). Bulk RNA-seq averages this signal across all cells (including immune/stromal cells), masking its true prognostic impact.

**Q4: What preprocessing is required for the single-cell data?**

A: The scRNA-seq data is processed using Scanpy. Cells with <200 genes and genes expressed in <3 cells are filtered. Data is normalized to 10,000 counts/cell, log-transformed, and clustered using canonical markers (PTPRC, CD68, GFAP, OLIG2).

**Q5: Can I use this framework for other cancer types?**

A: Yes. The XGBoost + Quantile Transformation pipeline is highly modular and can be adapted to other cancers by replacing the 8-gene ferroptosis signature with a context-specific gene panel.

---

## Troubleshooting

**Issue: XGBoost/SHAP compatibility errors in Python.**

- **Solution:** Ensure you are using `shap>=0.41.0` and `xgboost>=1.7.0`. If using `shap.TreeExplainer` fails, use the `shap.Explainer` fallback method implemented in `08_machine_learning_shap.py`.

**Issue: Reading `.zip` files from CGGA directly into Pandas fails.**

- **Solution:** Use the `zipfile` and `io.TextIOWrapper` modules as implemented in the scripts to read the `.txt` files directly from the compressed archives without extracting them manually.

**Issue: UMAP plot is empty or shows no clusters.**

- **Solution:** Ensure the expression matrix is not sparse. Check the `min_genes` and `min_cells` filters in `Single-Cell.py`. Also, verify that `sc.pp.highly_variable_genes` successfully identified variable features before PCA.

**Issue: Cox regression returns NaNs.**

- **Solution:** Ensure that survival times (`OS.time`) and event statuses (`OS`) are numeric and do not contain missing values. Convert them using `pd.to_numeric(errors='coerce')` and drop NaNs before fitting the `CoxPHFitter`.

---

## Future Work

- **Validation in Prospective Cohorts:** Testing the XGBoost model in prospective clinical trials.
- **Drug Repurposing:** Using the 8-gene signature to screen for FDA-approved ferroptosis inducers.
- **Spatial Transcriptomics:** Mapping SLC7A11 expression to the spatial architecture of the glioma microenvironment.

---

## Acknowledgments

- The Cancer Genome Atlas (TCGA) and Chinese Glioma Genome Atlas (CGGA) for providing the datasets.
- The Scanpy and XGBoost development teams for their open-source tools.
- The Human Protein Atlas (HPA) for protein-level validation data.

---

## Contact

**Alireza Rahi**

- Email: [alireza.rahi@outlook.com](mailto:alireza.rahi@outlook.com)
- LinkedIn: [Alireza Rahi](https://www.linkedin.com/in/alireza-rahi-6938b4154/)
- google scholar: [AlirezaRahi](https://scholar.google.com/citations?user=I2ASqS0AAAAJ&hl=en)

---

**Disclaimer:** This tool is intended for research purposes only. Clinical decisions should not be made solely based on the output of this software without verification by qualified medical professionals.

**Last Updated:** December 2026

**Version:** 1.0.0
