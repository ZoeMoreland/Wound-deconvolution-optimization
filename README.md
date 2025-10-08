# 🧬 Optimization of Cell Type Deconvolution in Wound Healing

## 📘 Overview

This repository implements an **optimization-based framework** to evaluate and refine **cell-type deconvolution** results from **CIBERSORTx** applied to wound healing transcriptomic data.  
The goal is to assess how well CIBERSORTx-predicted cell-type proportions align with **biologically expected cell dynamics** over time and to **optimize** these predictions using convex optimization.

---

## Background

**Dataset:**  
- The **DaVinci Wound Center dataset** provides *time-series bulk gene expression data* (`geneID × day`).  
- The **reference matrix** was derived from murine wound-healing studies and contains *cell-type-specific expression signatures* for:
  - Macrophages  
  - Neutrophils  
  - Epithelial Cells  
  - Fibroblasts  

**Problem:**  
CIBERSORTx deconvolution relies on external reference profiles, which may not perfectly match the dataset’s biological context.  
This can lead to systematic deviations in predicted cell-type proportions.

**Goal:**  
To quantify and minimize discrepancies between **predicted** and **expected (ground truth)** cell-type proportions using an **optimization-based alignment**.

---

## ⚙️ Methodology

### 1. Data Inputs
- **Predicted proportions (`y_pred`)**: Output from CIBERSORTx (`CiberSortx_Results_4cells.txt`).
- **Constructed ground truth (`y_true`)**: Synthetic but biologically informed cell-type proportions representing canonical wound healing phases.

### 2. Constructed Ground Truth
Since experimental ground truth cell-type proportions are unavailable, a **biologically guided synthetic ground truth** was created based on canonical wound healing kinetics:
- **Neutrophils** peak early (inflammatory phase).  
- **Macrophages** dominate during transition and decline later.  
- **Epithelial cells** and **fibroblasts** increase during proliferation and remodeling.

Intermediate timepoints were **interpolated** to create continuous, normalized trajectories of cell-type proportions over time.

> This approach provides a biologically consistent reference for evaluating and optimizing deconvolution outputs when empirical validation data are unavailable.

### 3. Optimization Framework
I define a nonnegative, normalized weight matrix `W` that maps predicted proportions to ground truth values:

\[
\min_W \frac{1}{n} \| Y_{true} - Y_{pred} W \|_2^2
\]

Subject to:
\[
W \ge 0, \quad \text{and} \quad \sum_j W_{ij} = 1
\]

This ensures that:
- All contributions remain **nonnegative**,  
- Weights for each cell type sum to **one**,  
- The optimization identifies systematic scaling or cross-cell-type biases.

The optimization is solved using **CVXPY**, guaranteeing a **convex, global optimum**.

---

## Outputs and Evaluation

### Optimized Weights
- A heatmap showing how predicted features contribute to each cell type.  
- Column-normalized to interpret relative contributions.

### Performance Metrics
- Mean Squared Error (MSE)  
- R² Score per cell type  
- Comparison of true vs predicted trajectories over time

### Visualizations
- **Heatmap** of optimized weights  
- **Time-series plots** of true vs predicted cell-type proportions  
- **Stacked area plots** showing dynamics across timepoints

---

## Results Summary

- **Neutrophils and epithelial cells** showed strong alignment between CIBERSORTx predictions and the constructed ground truth.  
- **Fibroblasts** exhibited larger deviations, consistent with their complex temporal dynamics in wound healing.  
- Optimization revealed distinct bias patterns across cell types, providing insights for refining deconvolution assumptions.

