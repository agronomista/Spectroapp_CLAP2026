# SpectroClass COMBINADO (Binario)

**SpectroClass COMBINADO** is a Shiny app for training and deploying a **single global binary classifier** (**crop vs. weed**) using **multiple training datasets** (“N trainings”). It is designed for reproducible mapping workflows with multispectral rasters and ROI polygons.

---

## Main modules

### A) Train (N trainings)
For each training set, upload:
- **3 raster bands** (`.tif`)  
- **ROIs** as `.gpkg`, `.shp`, or a **zipped shapefile**

The app will:
- **Map ROI labels to binary classes** using user-defined patterns (comma-separated).  
  - Example: `cultivo,crop,pineapple` vs. `maleza,weed,asystasia`
  - If a label matches both, the app prioritizes **weed** (conservative rule).
- Sample pixels from all trainings to fit a **global PCA**.
- Train a **global logistic regression** using **PC1–PC3** to predict weed probability.
- Evaluate using a simple **20% stratified hold-out**, reporting:
  - Confusion matrix
  - Hold-out accuracy

**Training outputs (auto-saved):**
- Model `.rds` (PCA + logistic + parameters)
- Optional `model_bank.rds` (keeps multiple models without overwriting)
- Logistic coefficients (`.csv`)
- Training pixels in PC space (`.csv`)
- PC1–PC2 diagnostic plot (`.png`)
- Text report (`.txt`)

All outputs can be downloaded as a **ZIP package**.

---

### B) Apply model (new rasters)
Load a model from:
- a single **model `.rds`**, or
- a **bank `.rds`** and select by tag

Upload the 3 raster bands to classify (Band 3 is used as reference for alignment). The app generates:

**Raster outputs:**
- `PC1.tif`, `PC2.tif`, `PC3.tif`
- `prob_maleza_PC123.tif` (weed probability, 0–1)
- `clas_0_1_PC123.tif` (binary map using threshold `thr`)
- `prop_maleza_agg.tif` (aggregated weed proportion using `fact_agg`)

**Vector outputs (grids):**
- `grid_1m_maleza_0_1_umbral_XX.gpkg` (full grid)
- `grid_1m_maleza_1_umbral_XX.gpkg` (cells above threshold)

You can export grids for one or more thresholds (e.g., `0.05`, `0.20`, `0.50`). Outputs can be downloaded as a **ZIP**.

---

## Key features
- **Multi-training → one combined model** (global PCA + global logistic regression)
- **Reproducible exports** (model + diagnostics + maps)
- Workflow supports large rasters and field-ready mapping outputs

