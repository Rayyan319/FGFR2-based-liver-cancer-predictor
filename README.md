# FGFR2-Associated Gene Signature for HCV-Induced Liver Cancer

A gene signature built around FGFR2 for hepatitis C (HCV) induced hepatocellular carcinoma
(HCC), and a web tool that uses gene expression data to predict, for each sample, the
probability that it is tumour rather than normal liver tissue.

BS Bioinformatics final year project, COMSATS University Islamabad (2025).

> **Research prototype.** This tool is for research and learning only. It is not a diagnostic
> tool and must not be used to make medical decisions.

## The problem
HCV infection is a major cause of liver cancer, yet many studies analyse HCC without separating
it by cause. FGFR2 has been linked to HCV-related HCC, but there is very little work on gene
signatures associated with it. This project asked whether a small panel of genes co-expressed
with FGFR2 could reliably separate HCV-related tumour tissue from normal liver tissue.

## Data
Three public HCV-HCC cohorts from NCBI GEO, downloaded as series matrix files through GEO2R:

| Dataset | Platform | Samples | Year |
|---|---|---|---|
| GSE107170 | GPL570 (Affymetrix Human Genome U133 Plus 2.0) | 242 HCC, 38 normal | 2017 |
| GSE69715 | GPL11154 (Illumina HiSeq 2000) | 15 HCC, 15 normal | 2015 |
| GSE41804 | GPL10558 (Illumina HumanHT-12 V4.0) | 20 HCC, 20 normal | 2013 |

## Method
1. **Differential expression:** genes with log fold change ≥ 0.5 and adjusted p-value ≤ 0.05
   in each dataset.
2. **Correlation with FGFR2:** Pearson correlation between FGFR2 and every upregulated gene.
   Only positively correlated, upregulated genes were kept.
3. **Common genes:** genes shared by all three datasets gave **93 differentially expressed genes**
   co-expressed with FGFR2.
4. **Network analysis:** STRING (v11.4, confidence ≥ 0.4) with MCL clustering gave a highly
   connected cluster of **52 genes**.
5. **Expression check:** all 52 genes were checked against TCGA liver data in GEPIA to confirm
   they are upregulated relative to normal tissue.
6. **Functional enrichment:** Gene Ontology analysis selected **19 genes** linked to
   extracellular matrix organisation and FGFR2 pathways, forming the final signature:

   ITGA9, ITGB8, LIFR, MFAP4, MXRA5, OLFML3, SVEP1, ZFP36, FGFR2, ADAMTS2,
   BGN, CCBE1, DCN, DPT, ECM1, EGR1, HGF, IGFBP3, ADAMTSL2

7. **Classification:** a Random Forest classifier (scikit-learn) trained on the 19-gene panel,
   with an 80/20 train-test split and 5-fold cross-validation on the training set. Logistic
   regression was used as a baseline.

## Results (19-gene signature)
| Metric | 5-fold cross-validation (mean ± SD) |
|---|---|
| Accuracy | 94.4% ± 2.5% |
| Precision | 94.7% ± 2.5% |
| Recall | 94.4% ± 2.5% |
| F1 score | 94.4% ± 2.6% |

**Final model test accuracy: 95.6%.**

## Web tool (`app/`)
- **Single sample:** upload a CSV with one row of expression values and see the tumour
  probability on a dial.
- **Whole dataset:** upload a GEO Series Matrix file. The tool strips the metadata, maps genes,
  puts them in the order the model expects, and returns a probability for every sample in a
  table.
- **Input checks:** rejects files that are not in GEO Series Matrix format, lists any genes the
  model needs that are missing, rejects non-numeric values in a single sample, and checks the
  number of values. Empty cells in a GEO file are filled by the model's KNN imputer, and the
  results page reports how many there were.

The model served by the tool is a scikit-learn pipeline (KNN imputer, standard scaler and a
Random Forest with 200 trees) trained on the 93 common FGFR2-correlated genes, so it accepts
the wider gene set rather than only the final 19.

## Stack
Python, pandas, NumPy, scikit-learn, FastAPI, HTML, CSS, JavaScript. Analysis was run in
Google Colab; network and expression validation used STRING and GEPIA.

## Run the tool
```bash
cd app
pip install -r requirements.txt
uvicorn app:app --reload
```
Then open http://localhost:8000.

## Repository layout
```
notebooks/
  Discovery_Cohort.ipynb                               loading and cleaning the GEO cohorts
  Discovery_Cohort_FGFR2.ipynb                         differential expression and FGFR2 correlation
  Expression_Machine_Learning_on_Training_Data.ipynb   model training and cross-validation
  Expression_Machine_Learning_with_Testing_Data.ipynb  evaluation on the held-out test data
app/                                                   FastAPI backend, preprocessing, trained model and web pages
```

## What I would improve
- **Validate on an independent cohort** that was not used to build the signature.
- **Serve the 19-gene model** in the web tool, and report its metrics next to the 93-gene version.
- **Map probe IDs automatically.** GEO files that list probe IDs instead of gene symbols need to
  be annotated first; the tool could do this from the platform file.
- **Explain each prediction** by showing which genes drove the result.

## Team
Ahmed Rehman, Rayyan Ahmed Minhas and Talha Shafqat

Supervised by Dr. Farhan Haq, Associate Professor, Department of Biosciences,
COMSATS University Islamabad.
