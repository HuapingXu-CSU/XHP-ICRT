"""
========================================================================
XHP-ICRT — Xu Huaping Interactive Computational Research Tool
========================================================================
FIELD-As (300 samples) + PATHWAY-As (3-criteria MCDA) — One Website
Author: 许华平 (Xu Huaping)
========================================================================

Run locally:
    pip install -r requirements.txt
    streamlit run app.py
"""
import streamlit as st
import pandas as pd
import numpy as np
import io
import zipfile
from pathlib import Path

from modules.compute import (
    compute_overall_mcda, compute_top_per_residue,
    compute_combined_priority, compute_final_ranking,
    run_weight_monte_carlo, compute_tornado_sensitivity,
    recompute_eis_cri,
)
from modules.figures import (
    fig_heatmap_matrix, fig_overall_compatibility, fig_radar_top_pathway,
    fig_top_recommendation, fig_strategic_tier_map, fig_final_ranking,
    fig_tornado, fig_cri_bar,
)
from modules.field_as import (
    load_field_as_dataset, aggregate_by_residue_type, build_pathway_input_from_field_as,
    summary_statistics,
    fig_distribution_histogram, fig_boxplot_by_residue, fig_correlation_heatmap,
    fig_total_as_per_residue, fig_fraction_stacked_bar, fig_smelter_type_breakdown,
    fig_eis_vs_cri_scatter,
    FRACTION_COLS, OUTPUT_COLS, COMPOSITION_COLS, RATIO_COLS, TRACE_COLS, PSD_COLS,
    RESIDUE_MAP,
)

# ===================== PAGE CONFIG =====================
st.set_page_config(
    page_title="XHP-ICRT — FIELD-As + PATHWAY-As",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ===================== AUTHENTICATION (password gate) =====================
def check_password():
    """Password gate: only users who know the password proceed."""
    def password_entered():
        # Read password from Streamlit secrets (safe — not in code)
        correct_pw = st.secrets.get("APP_PASSWORD", "xhp-icrt-2026")
        if st.session_state["password"] == correct_pw:
            st.session_state["password_correct"] = True
            del st.session_state["password"]  # don't keep it in memory
        else:
            st.session_state["password_correct"] = False

    if "password_correct" not in st.session_state:
        # First visit — show login form
        st.markdown("# 🔬 XHP-ICRT")
        st.markdown("### *Xu Huaping Interactive Computational Research Tool*")
        st.info("🔐 This tool is access-restricted. Please enter the access password provided by Xu Huaping.")
        st.text_input("Access Password", type="password",
                       on_change=password_entered, key="password",
                       placeholder="Enter password to continue")
        st.caption("Don't have a password? Contact the author for access.")
        return False
    elif not st.session_state["password_correct"]:
        # Wrong password
        st.markdown("# 🔬 XHP-ICRT")
        st.error("❌ Incorrect password. Please try again or contact the author.")
        st.text_input("Access Password", type="password",
                       on_change=password_entered, key="password")
        return False
    else:
        # Authenticated
        return True

if not check_password():
    st.stop()

# ===================== STYLES =====================
st.markdown("""
<style>
.main-title { color: #2E5984; font-size: 2.6rem; font-weight: bold; margin-bottom: 0; }
.subtitle   { color: #555; font-size: 1.1rem; font-style: italic; margin-top: 0; }
.stTabs [data-baseweb="tab-list"] { gap: 6px; }
.stTabs [data-baseweb="tab"] {
    background-color: #f0f2f6; border-radius: 6px 6px 0 0;
    padding: 8px 16px; font-weight: 500; font-size: 0.95rem;
}
.stTabs [aria-selected="true"] { background-color: #2E5984; color: white; }
.metric-card {
    background-color: #f0f6ff; border-left: 4px solid #2E5984;
    padding: 12px; border-radius: 4px; margin-bottom: 8px;
}
.section-header { color: #2E5984; border-bottom: 2px solid #2E5984; padding-bottom: 6px; margin-top: 18px;}
</style>
""", unsafe_allow_html=True)

# ===================== DATA LOADING =====================
DATA_DIR = Path(__file__).resolve().parent / "data"

@st.cache_data
def load_default_data():
    """Load default CSV data."""
    field_as  = pd.read_csv(DATA_DIR / "00_field_as_300samples.csv")
    residues  = pd.read_csv(DATA_DIR / "01_residues_field_as.csv")
    pathways  = pd.read_csv(DATA_DIR / "02_pathways.csv")
    C1_df     = pd.read_csv(DATA_DIR / "03_c1_thermo_matrix.csv")
    C2_df     = pd.read_csv(DATA_DIR / "04_c2_chemical_matrix.csv")
    C3_df     = pd.read_csv(DATA_DIR / "05_c3_maturity_matrix.csv")
    return field_as, residues, pathways, C1_df, C2_df, C3_df

field_as_default, residues_default, pathways_default, C1_df, C2_df, C3_df = load_default_data()

# Init session state
if "field_as" not in st.session_state:
    st.session_state.field_as = field_as_default.copy()
if "residues" not in st.session_state:
    st.session_state.residues = residues_default.copy()
if "pathways" not in st.session_state:
    st.session_state.pathways = pathways_default.copy()
if "C1" not in st.session_state:
    st.session_state.C1 = C1_df.iloc[:, 1:].values.astype(float)
if "C2" not in st.session_state:
    st.session_state.C2 = C2_df.iloc[:, 1:].values.astype(float)
if "C3" not in st.session_state:
    st.session_state.C3 = C3_df.iloc[:, 1:].values.astype(float)
if "mc_results" not in st.session_state:
    st.session_state.mc_results = None

residue_ids = st.session_state.residues["ID"].tolist()
pathway_ids = st.session_state.pathways["ID"].tolist()

# ===================== HEADER =====================
col1, col2 = st.columns([4, 1])
with col1:
    st.markdown('<p class="main-title">🔬 XHP-ICRT</p>', unsafe_allow_html=True)
    st.markdown('<p class="subtitle">Xu Huaping Interactive Computational Research Tool</p>',
                unsafe_allow_html=True)
    st.markdown("**FIELD-As** (300-sample dataset) **+ PATHWAY-As** (3-criteria MCDA) — Integrated Web Tool")
with col2:
    st.info("**v1.1**  \nFIELD-As + PATHWAY-As  \n+ Monte Carlo")

st.markdown("---")

# ===================== SIDEBAR =====================
with st.sidebar:
    st.markdown("## ⚙️ Control Panel")

    st.markdown("### MCDA Weights")
    st.caption("Auto-normalized to sum=1.000")
    w_C1 = st.slider("w_C1 (Thermo)", 0.10, 0.60, 0.375, step=0.025)
    w_C2 = st.slider("w_C2 (Chemistry)", 0.10, 0.60, 0.375, step=0.025)
    w_C3 = st.slider("w_C3 (Maturity)", 0.10, 0.60, 0.250, step=0.025)

    w_raw = np.array([w_C1, w_C2, w_C3])
    weights = w_raw / w_raw.sum()
    st.markdown(f"**Normalized:**  \nw_C1 = {weights[0]:.3f}  \n"
                f"w_C2 = {weights[1]:.3f}  \nw_C3 = {weights[2]:.3f}")

    st.markdown("### Monte Carlo")
    n_trials = st.select_slider("N trials",
                                 options=[100, 500, 1000, 2000, 5000], value=1000)
    perturb_pct = st.slider("Perturbation ±%", 5, 50, 20, step=5) / 100
    seed = st.number_input("Random seed", 0, 9999, 42)

    st.markdown("---")
    if st.button("🔄 Reset to defaults", use_container_width=True):
        st.session_state.field_as = field_as_default.copy()
        st.session_state.residues = residues_default.copy()
        st.session_state.pathways = pathways_default.copy()
        st.session_state.C1 = C1_df.iloc[:, 1:].values.astype(float)
        st.session_state.C2 = C2_df.iloc[:, 1:].values.astype(float)
        st.session_state.C3 = C3_df.iloc[:, 1:].values.astype(float)
        st.session_state.mc_results = None
        st.rerun()

    st.markdown("---")
    st.caption("📘 **Framework:** FIELD-As → PATHWAY-As  \n"
               "📖 **Concept:** Xu Huaping (许华平)  \n"
               "🔓 **License:** Research use")

# ===================== COMPUTE MAIN =====================
C1 = st.session_state.C1
C2 = st.session_state.C2
C3 = st.session_state.C3

Overall = compute_overall_mcda(C1, C2, C3, weights)
top_table = compute_top_per_residue(Overall, pathway_ids, residue_ids)
combined = compute_combined_priority(st.session_state.residues, top_table)
final_rank = compute_final_ranking(combined)

# ===================== TABS =====================
tabs = st.tabs([
    "🏠 Home",
    "🌍 FIELD-As (300 samples)",
    "📊 PATHWAY-As Stage 1",
    "🎯 PATHWAY-As Stage 2 MCDA",
    "🏆 PATHWAY-As Overall",
    "🎲 Stage 3 Monte Carlo",
    "🏅 Stage 4 Ranking",
    "🗺️ Strategic Tier Map",
    "🔍 Sensitivity Tornado",
    "📥 Downloads",
    "📚 Docs",
])

# ===================================================================
# TAB 0: HOME
# ===================================================================
with tabs[0]:
    st.markdown("## Welcome to XHP-ICRT")
    st.markdown("""
    **XHP-ICRT** is an integrated interactive tool to perform the **FIELD-As → PATHWAY-As**
    two-stage workflow for arsenic recovery research, developed by **Xu Huaping (许华平)**.
    """)

    col1, col2 = st.columns(2)
    with col1:
        st.markdown('<div class="metric-card"><b>🌍 FIELD-As</b><br>'
                    '300-sample empirical/ML dataset with 38 columns (geochemistry, mineralogy, speciation, EIS, CRI). '
                    'Editable; aggregates to 8 residue archetypes that feed PATHWAY-As.</div>',
                    unsafe_allow_html=True)
    with col2:
        st.markdown('<div class="metric-card"><b>🎯 PATHWAY-As</b><br>'
                    '3-Criteria MCDA (C1 Thermo + C2 Chemistry + C3 Maturity) × 8 pathways × 8 residues. '
                    'Monte Carlo robustness validation. Combined Priority = CRI × Overall.</div>',
                    unsafe_allow_html=True)

    st.markdown("### 🔄 Workflow")
    st.markdown("""
    1. **FIELD-As tab** → edit 300-sample dataset (or use defaults) → aggregate by Residue Type → get R1-R8 inputs
    2. **PATHWAY-As Stage 1** → review/edit aggregated R1-R8 characteristics
    3. **Stage 2 MCDA** → edit C1/C2/C3 matrices if needed → see Overall MCDA score
    4. **Stage 3 Monte Carlo** → run 1000 trials to validate robustness
    5. **Stage 4 Ranking** → final ranking by Combined Priority
    6. **Strategic Tier Map** → identify deployment priority quadrant per residue
    """)

    st.markdown("### 📐 Core equations")
    st.latex(r"\text{EIS}(R) = \left[\sum_{k=1}^{5} \frac{F_k}{100} \cdot w_k\right] \cdot \frac{\text{Total As}\%}{11.2}")
    st.latex(r"\text{CRI}(R) = \left(1 - \frac{F_1 + F_2}{100}\right) \cdot \frac{1}{\text{EIS}(R)} \cdot V")
    st.latex(r"\text{Overall}(R, P) = 0.375 \cdot C_1 + 0.375 \cdot C_2 + 0.250 \cdot C_3")
    st.latex(r"\text{Combined Priority}(R, P) = \text{CRI}(R) \times \text{Overall}(R, P)")

# ===================================================================
# TAB 1: FIELD-As (300 samples)
# ===================================================================
with tabs[1]:
    st.markdown("## 🌍 FIELD-As — 300 Sample Dataset")
    st.markdown("Upstream empirical dataset feeding PATHWAY-As. Edit cells directly; "
                "click **Aggregate → PATHWAY-As** to push averages to Stage 1.")

    field_subtabs = st.tabs([
        "📋 Dataset (300 rows)",
        "📈 Summary Statistics",
        "📦 By Residue Type",
        "🎨 Visualizations",
        "➡️ Aggregate to PATHWAY-As",
    ])

    # ---------- Subtab 0: Editable dataset ----------
    with field_subtabs[0]:
        st.markdown(f"### 300 samples × 38 columns")
        st.caption("Filter by Residue Type, Smelter Type, or Ore Type before editing. "
                   "Direct cell editing supported.")

        col_a, col_b, col_c = st.columns(3)
        with col_a:
            filter_residue = st.multiselect("Filter Residue Type",
                options=sorted(st.session_state.field_as["Residue Type"].dropna().unique()),
                default=[])
        with col_b:
            filter_smelter = st.multiselect("Filter Smelter Type",
                options=sorted(st.session_state.field_as["Smelter Type"].dropna().unique()),
                default=[])
        with col_c:
            filter_ore = st.multiselect("Filter Ore Type",
                options=sorted(st.session_state.field_as["Ore Type"].dropna().unique()),
                default=[])

        df_view = st.session_state.field_as.copy()
        if filter_residue: df_view = df_view[df_view["Residue Type"].isin(filter_residue)]
        if filter_smelter: df_view = df_view[df_view["Smelter Type"].isin(filter_smelter)]
        if filter_ore:     df_view = df_view[df_view["Ore Type"].isin(filter_ore)]
        st.caption(f"Showing {len(df_view)} / {len(st.session_state.field_as)} samples")

        edited = st.data_editor(df_view, use_container_width=True,
                                  num_rows="dynamic", key="fieldas_editor",
                                  height=500)

        if not edited.equals(df_view):
            # Merge edits back to full dataset
            st.session_state.field_as.update(edited)
            st.success(f"✓ Updated {len(edited)} rows. Aggregation will reflect changes.")

        st.markdown("### Add / remove samples")
        col1, col2 = st.columns(2)
        with col1:
            uploaded = st.file_uploader("Upload new CSV (same column structure)", type="csv")
            if uploaded is not None:
                new_df = pd.read_csv(uploaded)
                st.session_state.field_as = new_df
                st.success(f"✓ Loaded {len(new_df)} samples from upload.")
                st.rerun()
        with col2:
            if st.button("🔄 Restore default 300 samples", use_container_width=True):
                st.session_state.field_as = field_as_default.copy()
                st.success("✓ Restored default dataset.")
                st.rerun()

    # ---------- Subtab 1: Summary statistics ----------
    with field_subtabs[1]:
        st.markdown("### Descriptive statistics")
        all_numeric_cols = st.session_state.field_as.select_dtypes(include=[np.number]).columns.tolist()
        sel_cols = st.multiselect("Select columns",
                                    options=all_numeric_cols,
                                    default=["Total As (mg/kg)"] + FRACTION_COLS + ["EIS", "CRI As metal"])
        if sel_cols:
            stats = summary_statistics(st.session_state.field_as, sel_cols)
            st.dataframe(stats, use_container_width=True)
        else:
            st.info("Select at least one column.")

    # ---------- Subtab 2: By Residue Type ----------
    with field_subtabs[2]:
        st.markdown("### Aggregated statistics per Residue Type")
        agg = aggregate_by_residue_type(st.session_state.field_as)

        # Numeric overview
        overview_cols = ["ID", "Residue Type", "n_samples", "Total As (mg/kg)",
                         "F1 exchangeable %", "F2 carbonate bound %",
                         "F3 FeMn oxide %", "F4 organic sulfide %", "F5 residual %",
                         "EIS", "CRI As metal"]
        overview = agg[overview_cols].copy()
        overview = overview.rename(columns={"n_samples": "n", "CRI As metal": "CRI"})
        st.dataframe(overview.round(4), use_container_width=True, hide_index=True)

    # ---------- Subtab 3: Visualizations ----------
    with field_subtabs[3]:
        st.markdown("### Visual analysis")
        viz_tab = st.tabs([
            "Total As per Residue", "Fraction stacked bar",
            "Distribution histogram", "Box plot by Residue",
            "Correlation heatmap", "Smelter pie", "EIS vs CRI",
        ])

        with viz_tab[0]:
            st.pyplot(fig_total_as_per_residue(st.session_state.field_as))

        with viz_tab[1]:
            st.pyplot(fig_fraction_stacked_bar(st.session_state.field_as))

        with viz_tab[2]:
            numeric_cols = st.session_state.field_as.select_dtypes(include=[np.number]).columns.tolist()
            col_hist = st.selectbox("Pick a column for histogram",
                                       numeric_cols, index=numeric_cols.index("Total As (mg/kg)")
                                       if "Total As (mg/kg)" in numeric_cols else 0,
                                       key="hist_col")
            st.pyplot(fig_distribution_histogram(st.session_state.field_as, col_hist))

        with viz_tab[3]:
            numeric_cols = st.session_state.field_as.select_dtypes(include=[np.number]).columns.tolist()
            col_box = st.selectbox("Pick a column for box plot",
                                      numeric_cols, index=numeric_cols.index("EIS")
                                      if "EIS" in numeric_cols else 0,
                                      key="box_col")
            st.pyplot(fig_boxplot_by_residue(st.session_state.field_as, col_box))

        with viz_tab[4]:
            st.pyplot(fig_correlation_heatmap(st.session_state.field_as))

        with viz_tab[5]:
            st.pyplot(fig_smelter_type_breakdown(st.session_state.field_as))

        with viz_tab[6]:
            st.pyplot(fig_eis_vs_cri_scatter(st.session_state.field_as))

    # ---------- Subtab 4: Aggregate to PATHWAY-As ----------
    with field_subtabs[4]:
        st.markdown("### Push FIELD-As averages → PATHWAY-As Stage 1")
        st.info("Click the button below to **re-aggregate** the current FIELD-As dataset by "
                "Residue Type and **replace** the PATHWAY-As Stage 1 residue table. "
                "Useful after editing samples or uploading new CSV.")

        preview = build_pathway_input_from_field_as(st.session_state.field_as)
        st.markdown("**Preview of aggregated table (8 rows):**")
        st.dataframe(preview, use_container_width=True, hide_index=True)

        if st.button("➡️ Push to PATHWAY-As Stage 1", type="primary", use_container_width=True):
            st.session_state.residues = preview.copy()
            st.session_state.mc_results = None  # invalidate previous MC
            st.success("✓ PATHWAY-As Stage 1 updated with FIELD-As aggregates. "
                       "Switch to 'PATHWAY-As Stage 1' tab to verify.")

# ===================================================================
# TAB 2: PATHWAY-As STAGE 1 (residues + pathways, no Grade/Tonnage)
# ===================================================================
with tabs[2]:
    st.markdown("## 📊 PATHWAY-As Stage 1 — Residue & Pathway Inputs")

    st.markdown("### Residue characteristics (aggregated from FIELD-As)")
    edited_residues = st.data_editor(
        st.session_state.residues,
        use_container_width=True, num_rows="fixed", key="residues_editor",
        column_config={
            "ID":              st.column_config.TextColumn(width="small", disabled=True),
            "Residue":         st.column_config.TextColumn(width="medium"),
            "n_samples":       st.column_config.NumberColumn(format="%d", help="Number of samples in aggregation"),
            "Total_As_mg_kg":  st.column_config.NumberColumn(format="%d"),
            "F1_pct":          st.column_config.NumberColumn(format="%.2f"),
            "F2_pct":          st.column_config.NumberColumn(format="%.2f"),
            "F3_pct":          st.column_config.NumberColumn(format="%.2f"),
            "F4_pct":          st.column_config.NumberColumn(format="%.2f"),
            "F5_pct":          st.column_config.NumberColumn(format="%.2f"),
            "EIS":             st.column_config.NumberColumn(format="%.2f"),
            "CRI":             st.column_config.NumberColumn(format="%.5f"),
        },
    )
    if not edited_residues.equals(st.session_state.residues):
        st.session_state.residues = edited_residues
        st.rerun()

    st.markdown("### Pathway characteristics")
    with st.expander("ℹ️ Column explanation", expanded=False):
        st.markdown("""
        - **TRL** — Technology Readiness Level (1–9), EU H2020 Annex G framework
        - **C3_maturity** — Process maturity score = (TRL − 1) / 8, used in MCDA
        - **Recovery_midpoint** — Midpoint of literature recovery range (decimal 0–1)
          - P1, P8: 50–70% → 0.60 ; P2: 40–60% → 0.50 ; P3, P5: 30–50% → 0.40
          - P4: 35–55% → 0.45 ; P6: 25–45% → 0.35 ; P7: 40–60% → 0.50
        - **Source** — Literature citation supporting TRL + recovery estimates
        """)
    edited_pathways = st.data_editor(
        st.session_state.pathways, use_container_width=True, num_rows="fixed",
        key="pathways_editor",
        column_config={
            "TRL": st.column_config.NumberColumn(min_value=1, max_value=9, format="%d",
                help="Technology Readiness Level (1=basic principles → 9=full commercial)"),
            "C3_maturity": st.column_config.NumberColumn(min_value=0.0, max_value=1.0, format="%.3f",
                help="MCDA C3 score = (TRL−1)/8"),
            "Recovery_midpoint": st.column_config.NumberColumn(min_value=0.0, max_value=1.0, format="%.2f",
                help="Midpoint of literature recovery range, η ∈ [0,1]"),
            "Source": st.column_config.TextColumn(width="large",
                help="Literature citation"),
        },
    )
    if not edited_pathways.equals(st.session_state.pathways):
        st.session_state.pathways = edited_pathways
        st.rerun()

    st.markdown("### CRI visualisation")
    st.pyplot(fig_cri_bar(st.session_state.residues))

# ===================================================================
# TAB 3: STAGE 2 — MCDA MATRICES
# ===================================================================
with tabs[3]:
    st.markdown("## 🎯 PATHWAY-As Stage 2 — MCDA Matrices (C1, C2, C3)")
    sub_c1, sub_c2, sub_c3 = st.tabs(["C1 Thermo (ΔG)", "C2 Chemistry (5-factor)", "C3 Maturity (TRL/8)"])

    def edit_matrix(M, name, residue_ids, pathway_ids):
        df = pd.DataFrame(M, index=residue_ids, columns=pathway_ids)
        df.index.name = "Residue"
        df = df.reset_index()
        edited = st.data_editor(df, use_container_width=True, num_rows="fixed",
                                  key=f"{name}_editor",
                                  column_config={"Residue": st.column_config.TextColumn(
                                      width="small", disabled=True)})
        return edited.iloc[:, 1:].values.astype(float)

    with sub_c1:
        st.markdown("**C1 Thermodynamic Feasibility** — ΔG of dominant reduction reaction → rubric")
        new_C1 = edit_matrix(st.session_state.C1, "C1", residue_ids, pathway_ids)
        st.session_state.C1 = new_C1
        st.pyplot(fig_heatmap_matrix(new_C1, residue_ids, pathway_ids,
                                       "C1 Thermodynamic Feasibility Matrix", "C1 Score"))

    with sub_c2:
        st.markdown("**C2 Chemical Compatibility** — 5-factor mineralogy × environment match")
        new_C2 = edit_matrix(st.session_state.C2, "C2", residue_ids, pathway_ids)
        st.session_state.C2 = new_C2
        st.pyplot(fig_heatmap_matrix(new_C2, residue_ids, pathway_ids,
                                       "C2 Chemical Compatibility Matrix", "C2 Score"))

    with sub_c3:
        st.markdown("**C3 Process Maturity** — `(TRL−1)/8` normalised")
        new_C3 = edit_matrix(st.session_state.C3, "C3", residue_ids, pathway_ids)
        st.session_state.C3 = new_C3
        st.pyplot(fig_heatmap_matrix(new_C3, residue_ids, pathway_ids,
                                       "C3 Maturity Matrix", "C3 Score"))

# ===================================================================
# TAB 4: STAGE 2 — OVERALL SCORE
# ===================================================================
with tabs[4]:
    st.markdown("## 🏆 PATHWAY-As Stage 2 — Overall MCDA Score")
    col1, col2, col3 = st.columns(3)
    col1.metric("w_C1", f"{weights[0]:.3f}")
    col2.metric("w_C2", f"{weights[1]:.3f}")
    col3.metric("w_C3", f"{weights[2]:.3f}")

    st.pyplot(fig_overall_compatibility(Overall, residue_ids, pathway_ids))

    st.markdown("### Top-1 pathway per residue")
    display_top = combined[["Residue", "Top_pathway", "Overall_MAX", "CRI", "Combined_Priority"]].copy()
    display_top = display_top.round({"Overall_MAX": 4, "CRI": 5, "Combined_Priority": 6})
    st.dataframe(display_top, use_container_width=True, hide_index=True)

    st.markdown("### Radar profile (C1/C2/C3 of Top pathway)")
    st.pyplot(fig_radar_top_pathway(Overall, C1, C2, C3, residue_ids, pathway_ids))

# ===================================================================
# TAB 5: STAGE 3 — MONTE CARLO
# ===================================================================
with tabs[5]:
    st.markdown("## 🎲 Stage 3 — Monte Carlo Sensitivity")
    st.markdown(f"**Configuration:** N = **{n_trials}**, ±{perturb_pct*100:.0f}%, seed = **{seed}**.")

    if st.button("▶ Run Monte Carlo", type="primary", use_container_width=True):
        progress_bar = st.progress(0.0, text="Running Monte Carlo trials...")
        def update_progress(frac):
            progress_bar.progress(frac, text=f"Trial {int(frac*n_trials)}/{n_trials}")
        result = run_weight_monte_carlo(
            C1, C2, C3, weights, residue_ids, pathway_ids,
            n_trials=n_trials, perturb_pct=perturb_pct, seed=seed,
            progress_callback=update_progress,
        )
        progress_bar.empty()
        st.session_state.mc_results = result
        st.success(f"✓ Monte Carlo complete ({n_trials} trials).")

    if st.session_state.mc_results:
        result = st.session_state.mc_results
        st.markdown("### Robustness summary")
        st.dataframe(result["summary"], use_container_width=True, hide_index=True)

        st.markdown("### Top Recommendation chart")
        st.pyplot(fig_top_recommendation(result["summary"], top_table))

        with st.expander("📋 First 20 trial details"):
            st.dataframe(result["all_trials"].head(20), use_container_width=True)

        with st.expander("📋 All flip trials (Top-1 ≠ default)"):
            all_trials = result["all_trials"]
            flip_mask = np.zeros(len(all_trials), dtype=bool)
            for i, r in enumerate(residue_ids):
                default = result["default_top"][i]
                flip_mask |= (all_trials[f"{r}_top"] != default)
            flips = all_trials[flip_mask]
            st.dataframe(flips, use_container_width=True)
            st.caption(f"Total {len(flips)} flip trials out of {n_trials}")
    else:
        st.info("👆 Click **Run Monte Carlo** to start.")

# ===================================================================
# TAB 6: STAGE 4 — FINAL RANKING
# ===================================================================
with tabs[6]:
    st.markdown("## 🏅 Stage 4 — Final Ranking")
    st.dataframe(final_rank, use_container_width=True, hide_index=True)
    st.pyplot(fig_final_ranking(final_rank))

# ===================================================================
# TAB 7: STRATEGIC TIER MAP
# ===================================================================
with tabs[7]:
    st.markdown("## 🗺️ Strategic Tier Map")
    st.markdown("CRI × P(Top-1) plot with 4 strategic quadrants.")

    if st.session_state.mc_results:
        st.pyplot(fig_strategic_tier_map(
            st.session_state.mc_results["summary"],
            st.session_state.residues,
            top_table,
        ))
    else:
        st.warning("⚠️ Run Monte Carlo first (Stage 3 tab).")

# ===================================================================
# TAB 8: SENSITIVITY TORNADO
# ===================================================================
with tabs[8]:
    st.markdown("## 🔍 Sensitivity Tornado")
    st.markdown("Per-pair OAT: how does ±20% perturbation of each weight change Overall?")

    col1, col2 = st.columns(2)
    with col1:
        sel_res = st.selectbox("Select residue:", residue_ids, index=0)
    with col2:
        res_idx = residue_ids.index(sel_res)
        default_top_idx = int(np.argmax(Overall[res_idx]))
        sel_path = st.selectbox("Select pathway:", pathway_ids, index=default_top_idx)

    path_idx = pathway_ids.index(sel_path)
    tornado_df, base = compute_tornado_sensitivity(C1, C2, C3, weights,
                                                     res_idx, path_idx, perturb_pct)
    st.pyplot(fig_tornado(tornado_df, base, sel_res, sel_path))
    st.dataframe(tornado_df, use_container_width=True, hide_index=True)

# ===================================================================
# TAB 9: DOWNLOADS
# ===================================================================
with tabs[9]:
    st.markdown("## 📥 Download Center")
    st.markdown("Save current results as CSV or ZIP for offline analysis / paper supplementary.")

    col1, col2, col3 = st.columns(3)

    with col1:
        st.markdown("### FIELD-As data")
        st.download_button("⬇ FIELD-As 300 samples",
            data=st.session_state.field_as.to_csv(index=False).encode(),
            file_name="field_as_300samples.csv", mime="text/csv", use_container_width=True)
        st.download_button("⬇ FIELD-As aggregated",
            data=build_pathway_input_from_field_as(st.session_state.field_as).to_csv(index=False).encode(),
            file_name="field_as_aggregated.csv", mime="text/csv", use_container_width=True)
        st.download_button("⬇ Residues (PATHWAY-As Stage 1)",
            data=st.session_state.residues.to_csv(index=False).encode(),
            file_name="residues.csv", mime="text/csv", use_container_width=True)
        st.download_button("⬇ Pathways",
            data=st.session_state.pathways.to_csv(index=False).encode(),
            file_name="pathways.csv", mime="text/csv", use_container_width=True)

    with col2:
        st.markdown("### MCDA matrices")
        for name, M in [("C1_Thermo", C1), ("C2_Chemical", C2), ("C3_Maturity", C3)]:
            df = pd.DataFrame(M, index=residue_ids, columns=pathway_ids); df.index.name="Residue"
            st.download_button(f"⬇ {name}",
                data=df.to_csv().encode(),
                file_name=f"{name.lower()}.csv", mime="text/csv", use_container_width=True)
        st.download_button("⬇ Overall MCDA",
            data=pd.DataFrame(Overall, index=residue_ids, columns=pathway_ids).to_csv().encode(),
            file_name="overall_mcda.csv", mime="text/csv", use_container_width=True)
        st.download_button("⬇ Final Ranking",
            data=final_rank.to_csv(index=False).encode(),
            file_name="final_ranking.csv", mime="text/csv", use_container_width=True)

    with col3:
        st.markdown("### Monte Carlo")
        if st.session_state.mc_results:
            st.download_button("⬇ MC Summary",
                data=st.session_state.mc_results["summary"].to_csv(index=False).encode(),
                file_name="mc_summary.csv", mime="text/csv", use_container_width=True)
            st.download_button("⬇ MC All trials",
                data=st.session_state.mc_results["all_trials"].to_csv(index=False).encode(),
                file_name="mc_all_trials.csv", mime="text/csv", use_container_width=True)
        else:
            st.caption("Run Monte Carlo first")

    st.markdown("### 📦 Bulk ZIP")
    if st.button("Create ZIP of all CSVs", use_container_width=True):
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("field_as_300samples.csv", st.session_state.field_as.to_csv(index=False))
            zf.writestr("field_as_aggregated.csv",
                         build_pathway_input_from_field_as(st.session_state.field_as).to_csv(index=False))
            zf.writestr("residues.csv", st.session_state.residues.to_csv(index=False))
            zf.writestr("pathways.csv", st.session_state.pathways.to_csv(index=False))
            zf.writestr("overall_mcda.csv",
                         pd.DataFrame(Overall, index=residue_ids, columns=pathway_ids).to_csv())
            zf.writestr("final_ranking.csv", final_rank.to_csv(index=False))
            for n, M in [("c1_thermo", C1), ("c2_chemical", C2), ("c3_maturity", C3)]:
                df = pd.DataFrame(M, index=residue_ids, columns=pathway_ids); df.index.name="Residue"
                zf.writestr(f"{n}.csv", df.to_csv())
            if st.session_state.mc_results:
                zf.writestr("mc_summary.csv",
                             st.session_state.mc_results["summary"].to_csv(index=False))
                zf.writestr("mc_all_trials.csv",
                             st.session_state.mc_results["all_trials"].to_csv(index=False))
            zf.writestr("README.txt",
                         f"XHP-ICRT results bundle\nWeights: w_C1={weights[0]:.3f}, "
                         f"w_C2={weights[1]:.3f}, w_C3={weights[2]:.3f}\n"
                         f"Seed: {seed}, N trials: {n_trials}\n")
        buf.seek(0)
        st.download_button("⬇ Download ZIP",
            data=buf.getvalue(),
            file_name=f"XHP-ICRT-results-seed{seed}.zip",
            mime="application/zip", use_container_width=True)

# ===================================================================
# TAB 10: DOCS
# ===================================================================
with tabs[10]:
    st.markdown("## 📚 Documentation")

    with st.expander("🌍 FIELD-As Framework", expanded=True):
        st.markdown("""
        **FIELD-As** is the upstream empirical/ML dataset of arsenic-bearing industrial residues:
        - **300 samples** across 8 residue archetypes (Cu_matte, CSFD, SAS, IAS, Scorodite, SS_cement, Lime_arsenate, POX/BIOX)
        - **38 columns**: Sample Code, Residue Type, Smelter Type, Ore Type, Total As, geochemistry (Fe₂O₃, CaO, SiO₂, Al₂O₃, SO₃, MgO, Na₂O, K₂O), trace metals (Sb, Bi, Ga, Ge), particle size (D10/D50/D90), ratios (Fe:As, CaO:As, S:As, Oxide basicity), 5-fraction speciation (F1-F5), EIS, EIT, F stable, CRI As metal
        - **Aggregation by Residue Type** produces 8-row input feeding PATHWAY-As Stage 1.
        """)

    with st.expander("🎯 PATHWAY-As Framework"):
        st.markdown("""
        **PATHWAY-As** prioritises arsenic recovery pathways via 2-stage approach:
        - **Stage 2 — MCDA (technical):** 3 criteria
          - C1: Thermodynamic feasibility (ΔG-based)
          - C2: Chemical compatibility (5-factor mineralogy × environment)
          - C3: Process maturity (TRL/8)
        - **Stage 4 — Economic gating:** CRI multiplicative factor
        - **Combined Priority** = CRI × Overall MCDA → final ranking
        - **Robustness:** Monte Carlo weight perturbation (1000 trials, ±20%)
        """)

    with st.expander("🎲 Monte Carlo methodology"):
        st.markdown("""
        For each of 1000 trials:
        1. Generate 3 random multipliers from Uniform(0.8, 1.2) — ±20% perturbation
        2. Apply to default weights, then renormalize to sum=1.0
        3. Recompute Overall MCDA for all 64 (residue × pathway) cells
        4. Find new Top-1 pathway per residue
        5. Count flips: cases where Top-1 ≠ default winner

        **P(Top-1)% = (1000 − flips) / 1000 × 100**

        - ≥95% → ROBUST (deploy with confidence)
        - 80–95% → BORDERLINE (pilot study recommended)
        - <80% → CONTESTED (urgent pilot study)

        Reference: Saltelli et al. (2008) *Global Sensitivity Analysis: The Primer*.
        """)

    with st.expander("📝 Citation"):
        st.markdown("""
        If you use XHP-ICRT in academic work, please cite:

        > Xu, H. (2026). XHP-ICRT: Xu Huaping Interactive Computational Research Tool —
        > FIELD-As + PATHWAY-As Integrated Web Tool for Arsenic Recovery Research.
        """)

    with st.expander("🌐 Deployment"):
        st.markdown("""
        **Streamlit Community Cloud (free):**
        1. Push folder to public GitHub repo
        2. Visit https://share.streamlit.io and connect repo
        3. Set `app.py` as entry point
        4. Deploy — URL: `xhp-icrt.streamlit.app`

        **Local:**
        ```bash
        pip install -r requirements.txt
        streamlit run app.py
        ```
        """)

st.markdown("---")
st.markdown(
    "<p style='text-align: center; color: #888; font-size: 0.9rem;'>"
    "XHP-ICRT v1.1 · FIELD-As + PATHWAY-As · "
    "Xu Huaping (许华平) · 2026"
    "</p>",
    unsafe_allow_html=True,
)
