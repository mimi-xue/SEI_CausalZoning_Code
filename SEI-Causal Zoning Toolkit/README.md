# SEI-Causal Zoning Toolkit

This repository contains MATLAB scripts for the co-evolution analysis between land‑use carbon emissions and PM₂.₅.
It implements a Synergistic Evolution Index (SEI) (DTW+CCD), Bayesian causal insights, and density‑based spatial zoning.


---

## 📂 Directory Structure
```
SEI_CausalZoning_Code/
├─ 01_CCD/
│  └─ compute_CCD.m
├─ 02_DTW/
│  └─ compute_DTW.m
├─ 03_SEI/
│  └─ construct_SEI.m
├─ 04_Bayesian/
│  └─ bayesian_model.m
├─ 05_zoning/
│  └─ dbscan_zoning.m
├─ README.md
├─ LICENSE
├─ requirements.txt
└─ .gitignore
```
> Note: This repository does not include proprietary research data. Prepare your own inputs as described below.

---

## 📄 Contents
- **01_CCD / `compute_CCD.m`** – Coupling Coordination Degree from standardized indicators.
- **02_DTW / `compute_DTW.m`** – Dynamic Time Warping distances for annual CO₂–PM₂.₅ trajectories.
- **03_SEI / `construct_SEI.m`** – Integrates DTW and CCD into a process‑sensitive SEI.
- **04_Bayesian / `bayesian_model.m`** – Bayesian Network learning for scenario‑dependent causal insights.
- **05_zoning / `dbscan_zoning.m`** – DBSCAN clustering for spatially differentiated governance zones; with ANOVA hooks.

---

## 🚀 Quick Start

### Environment
- MATLAB R2023a or later  
- Toolboxes: *Statistics and Machine Learning*, *(optional) Mapping*

### Minimal run order
1. Run `01_CCD/compute_CCD.m` to compute coupling‑coordination metrics.  
2. Run `02_DTW/compute_DTW.m` to produce regional DTW distances.  
3. Run `03_SEI/construct_SEI.m` to generate the SEI series (DTW + CCD).  
4. (Optional) Run `04_Bayesian/bayesian_model.m` for causal insights.  
5. Run `05_zoning/dbscan_zoning.m` to produce zoning maps and regime labels.

### Expected inputs
- Region × year tidy table with CO₂ and PM₂.₅ series.  
- Optional covariates: NDVI, forest‑land ratio, nighttime lights, urban expansion rate.  
- A region key (ID/name) for joining outputs.

### Outputs
- SEI time series; spatial cluster labels; validation stats (e.g., ANOVA).

---

## 🔓 Access & License
- No login or credentials required to access or run the code.  
- Released under the MIT License.

---

## 📌 Notes
- This anonymous package contains only code; data and maps are excluded for privacy and licensing reasons.  
- After peer review, a non‑anonymous release may add citation and contact details.
