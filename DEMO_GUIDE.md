# GeneRisk AI — 5-Minute Project Demonstration Guide

> **Disclaimer:** GeneRisk AI is an educational research prototype, not a clinically validated diagnostic system. All patient records are synthetic.

## 1. Launch the Application (0:00 – 0:30)
```powershell
.\venv\Scripts\streamlit.exe run app.py
```
Open `http://localhost:8501` in your browser.

## 2. Dashboard Overview (0:30 – 1:15)
- Show dynamic SQLite metrics (Synthetic Patients, Variant Analyses, Generated Reports).
- Highlight the development cohort's class distribution. Use **Model Information** to compare the internal gene holdout with the separately queried ClinVar benchmark and review calibration.

## 3. Synthetic Patient & Family History (1:15 – 2:15)
- Navigate to **Patient Profile** and select `DEMO-001` (or create a new synthetic patient).
- Navigate to **Family History** to view the interactive Plotly pedigree diagram.

## 4. Genetic Explorer & ML / XAI Analysis (2:15 – 3:30)
- Navigate to **Genetic Explorer & ML Analysis**.
- Search `rs429358` (*APOE*) or `BRCA1` (or toggle **Use Real API** off for **Offline Demonstration Mode**).
- Open the **ML Analysis** tab to show:
  - Predicted pathogenicity class & model-estimated probability (not personal disease risk).
  - ClinVar agreement/disagreement.
  - Local and global SHAP charts when the variant has enough usable model inputs.

## 5. Mendelian Calculator & Evidence Interpretation (3:30 – 4:15)
- Open **Inheritance Calculator**, load *Cystic Fibrosis (CFTR)* (`Aa x Aa`), and show the Punnett square and conditional probabilities.
- Open **Genetic Risk Interpretation** to show how variant pathogenicity, ML probability, and Mendelian probability are separated from personal disease risk.

## 6. Downloadable PDF Report (4:15 – 5:00)
- Open **Reports**, preview the report, click **Generate PDF Report**, and download the formatted PDF.
