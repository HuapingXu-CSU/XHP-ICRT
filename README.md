# XHP-ICRT
**Xu Huaping Interactive Computational Research Tool**
*PATHWAY-As Multi-Criteria Decision Analysis for Arsenic Recovery Pathway Prioritization*

---

## 🎯 What is this?

An interactive web application that lets you **change inputs, re-compute MCDA, and re-run Monte Carlo robustness** for PATHWAY-As — entirely in your browser. Reviewers and collaborators can edit weights / data / matrices and instantly see how the ranking changes.

## 🚀 Quick start (local)

```bash
git clone <this-repo>
cd XHP-ICRT
pip install -r requirements.txt
streamlit run app.py
```

Browser opens to `http://localhost:8501`.

## 📁 Folder structure

```
XHP-ICRT/
├── app.py                       # Main Streamlit application (entry point)
├── modules/
│   ├── __init__.py
│   ├── compute.py               # MCDA + Monte Carlo computation engine
│   └── figures.py               # Matplotlib figure generators
├── data/                        # 13 default CSV files
│   ├── 01_residues_field_as.csv
│   ├── 02_pathways.csv
│   ├── 03_c1_thermo_matrix.csv
│   ├── 04_c2_chemical_matrix.csv
│   ├── 05_c3_maturity_matrix.csv
│   ├── 06_constants.csv
│   └── ... (8 more derived CSVs)
├── .streamlit/
│   └── config.toml              # Theme configuration
├── requirements.txt             # Python dependencies
├── Procfile                     # For Heroku / Railway deployment
├── runtime.txt                  # Python version pin
└── README.md                    # This file
```

## ✨ Features

### Sidebar (live controls)
- **Weight sliders**: w_C1, w_C2, w_C3 (auto-normalized to sum=1)
- **Monte Carlo config**: N trials (100–5000), perturbation ±%, random seed
- **Reset button** to restore defaults

### 10 Tabs

| # | Tab | Function |
|---|---|---|
| 1 | 🏠 Home | Framework overview + equations + how-to |
| 2 | 📊 Stage 1 FIELD-As | Editable residue + pathway tables, CRI bar |
| 3 | 🎯 Stage 2 MCDA Matrices | Editable C1, C2, C3 matrices + heatmaps |
| 4 | 🏆 Stage 2 Overall Score | Compatibility matrix + Top-1 + Radar plot |
| 5 | 🎲 Stage 3 Monte Carlo | Run simulation + view summary + flip trials |
| 6 | 🏅 Stage 4 Final Ranking | Combined Priority bar chart |
| 7 | 🗺️ Strategic Tier Map | CRI × Robustness scatter with 4 quadrants |
| 8 | 🔍 Sensitivity Tornado | Per-pair OAT sensitivity (selectable) |
| 9 | 📥 Download Center | CSV downloads (individual + bulk ZIP) |
| 10 | 📚 Documentation | Framework explanation + citation |

## 🌐 Deploy free (3 options)

### Option 1 — Streamlit Community Cloud (recommended)
1. Push folder to public GitHub repo
2. Visit [share.streamlit.io](https://share.streamlit.io)
3. Click **New app** → select repo → entry point `app.py`
4. Done! URL: `xhp-icrt-yourname.streamlit.app`

### Option 2 — Hugging Face Spaces
1. Create new Space at [huggingface.co/new-space](https://huggingface.co/new-space)
2. SDK: **Streamlit**
3. Upload all files (or git push)
4. URL: `huggingface.co/spaces/yourname/xhp-icrt`

### Option 3 — Railway / Render
1. Connect GitHub repo at [railway.app](https://railway.app) or [render.com](https://render.com)
2. They auto-detect `Procfile` and deploy
3. Free tier: 500 hours/month

## 🧪 Test the computation engine standalone

```python
from modules.compute import compute_overall_mcda, run_weight_monte_carlo
import pandas as pd, numpy as np

C1 = pd.read_csv("data/03_c1_thermo_matrix.csv").iloc[:,1:].values
C2 = pd.read_csv("data/04_c2_chemical_matrix.csv").iloc[:,1:].values
C3 = pd.read_csv("data/05_c3_maturity_matrix.csv").iloc[:,1:].values

W = np.array([0.375, 0.375, 0.250])
Overall = compute_overall_mcda(C1, C2, C3, W)
print(Overall)
```

## 📐 The 3-criteria framework

**Stage 2 — MCDA (technical scoring):**
```
Overall(R, P) = 0.375·C1(R,P) + 0.375·C2(R,P) + 0.250·C3(R,P)
```
where:
- C1 = Thermodynamic Feasibility (ΔG-based, 0–1)
- C2 = Chemical Compatibility (5-factor mineralogy × environment)
- C3 = Process Maturity = (TRL−1)/8

**Stage 4 — Economic gating (multiplicative):**
```
Combined Priority(R, P) = CRI(R) × Overall(R, P)
CRI(R) = (1 − (F1+F2)/100) · (1/EIS(R)) · V
```
where V = $4/kg As₂O₃ commercial price.

**Robustness validation:**
- Monte Carlo: 1000 trials with ±20% weight perturbation (seed=42)
- Threshold: P(Top-1) ≥ 95% = ROBUST

## 📊 Reference output (defaults)

| Rank | Residue | Top Pathway | Overall MAX | CRI | Combined |
|---|---|---|---|---|---|
| 1 | R1 Cu_matte | P2 H₂ | 0.8625 | 0.0532 | 0.0459 |
| 2 | R6 SS_cement | P7 Mechano | 0.7875 | 0.0187 | 0.0148 |
| 3 | R4 IAS | P3 TDO | 0.7688 | 0.0044 | 0.0034 |
| 4 | R8 POX/BIOX | P2 H₂ | 0.7875 | 0.0025 | 0.0020 |
| 5 | R5 Scorodite | P4 UV/SO₃ | 0.7375 | 0.0012 | 0.0009 |
| 6 | R3 SAS | P3 TDO | 0.8063 | 0.0010 | 0.0008 |
| 7 | R7 Lime_As | P7 Mechano | 0.6938 | 0.0012 | 0.0008 |
| 8 | R2 CSFD | P8 Vacuum | 0.9313 | 0.0005 | 0.0004 |

**Monte Carlo robustness:** all 8 residues ≥ 96.9% → ROBUST.

## 📚 Citation

If you use XHP-ICRT in academic work, please cite:

> Xu, H. (2026). XHP-ICRT: Xu Huaping Interactive Computational Research Tool —
> PATHWAY-As 3-Criteria MCDA for Arsenic Recovery Pathway Prioritization.
> Web tool, version 1.0.

## 🛠️ Tech stack

- **Streamlit** ≥ 1.30 — interactive web framework
- **NumPy** ≥ 1.24 — array math + PCG64 random generator
- **pandas** ≥ 2.0 — tabular data manipulation
- **matplotlib** ≥ 3.7 — figure rendering

## 📝 License

Research and educational use. Created by Xu Huaping (许华平), 2026.

---

## 🆘 Troubleshooting

**Browser shows blank page** → Check terminal for Python errors; try `streamlit cache clear` then re-run.

**ModuleNotFoundError** → Run `pip install -r requirements.txt` again.

**Slow Monte Carlo** → Lower N from 1000 to 500 in sidebar.

**Want to add new residue/pathway** → Edit `data/01_residues_field_as.csv` (or `02_pathways.csv`) and add a row; restart app.

---

## 📞 Contact

For questions or contributions:
- Author: **Xu Huaping (许华平)**
- Framework: **PATHWAY-As** (extension of FIELD-As)
- Tool version: **XHP-ICRT v1.0**
