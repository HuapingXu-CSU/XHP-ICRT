"""
field_as.py — FIELD-As 300-sample dataset analysis module
=========================================================
Handles loading, statistics, aggregation, and figure generation
for the upstream FIELD-As ML/empirical dataset (300 samples × 38 columns).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path


# ===== Residue Type → ID mapping (so FIELD-As aggregates feed PATHWAY-As) =====
RESIDUE_MAP = {
    "Cu matte":                  "R1",
    "CSFD":                      "R2",
    "SAS":                       "R3",
    "IAS":                       "R4",
    "Scorodite tailing":         "R5",
    "SS cement":                 "R6",
    "Lime arsenate":             "R7",
    "Refractory gold POX/BIOX":  "R8",
}

RESIDUE_FULL_NAME = {
    "R1": "Cu_matte",
    "R2": "CSFD_smelter_flue_dust",
    "R3": "SAS_smelter_acid_sludge",
    "R4": "IAS_industrial_acid_sludge",
    "R5": "Scorodite_tailing",
    "R6": "SS_cement_solidification",
    "R7": "Lime_arsenate",
    "R8": "POX_BIOX_residue",
}


# ===== Numeric column groups =====
COMPOSITION_COLS = [
    "Fe2O3 wt%", "CaO wt%", "SiO2 wt%", "Al2O3 wt%", "SO3 wt%",
    "MgO wt%", "Na2O wt%", "K2O wt%",
]
TRACE_COLS = ["Sb mg/kg", "Bi mg/kg", "Ga mg/kg", "Ge mg/kg"]
PSD_COLS = ["D10 μm", "D50 μm", "D90 μm"]
RATIO_COLS = ["Fe to As ratio", "CaO to As ratio", "S to As ratio", "Oxide basicity"]
FRACTION_COLS = [
    "F1 exchangeable %", "F2 carbonate bound %", "F3 FeMn oxide %",
    "F4 organic sulfide %", "F5 residual %",
]
OUTPUT_COLS = ["EIS", "EIT", "F stable %", "CRI As metal"]


def load_field_as_dataset(path: Path) -> pd.DataFrame:
    """Load 300-sample dataset."""
    return pd.read_csv(path)


def aggregate_by_residue_type(df: pd.DataFrame) -> pd.DataFrame:
    """
    Group 300 samples by Residue Type and compute mean for numeric columns.
    Returns 8-row DataFrame ready to feed PATHWAY-As Stage 1.
    """
    numeric = df.select_dtypes(include=[np.number])
    agg = df.groupby("Residue Type")[numeric.columns.tolist()].mean()
    counts = df["Residue Type"].value_counts()
    agg["n_samples"] = counts
    agg["ID"] = agg.index.map(RESIDUE_MAP)
    agg["Residue"] = agg["ID"].map(RESIDUE_FULL_NAME)
    agg = agg.reset_index().sort_values("ID").reset_index(drop=True)
    return agg


def build_pathway_input_from_field_as(df_300: pd.DataFrame) -> pd.DataFrame:
    """
    Aggregate 300-sample dataset to 8-row PATHWAY-As Stage 1 input table.
    Returns DataFrame with columns matching `01_residues_field_as.csv`.
    """
    agg = aggregate_by_residue_type(df_300)
    pathway_input = pd.DataFrame({
        "ID":              agg["ID"],
        "Residue":         agg["Residue"],
        "n_samples":       agg["n_samples"].astype(int),
        "Total_As_mg_kg":  agg["Total As (mg/kg)"].round(0).astype(int),
        "F1_pct":          agg["F1 exchangeable %"].round(2),
        "F2_pct":          agg["F2 carbonate bound %"].round(2),
        "F3_pct":          agg["F3 FeMn oxide %"].round(2),
        "F4_pct":          agg["F4 organic sulfide %"].round(2),
        "F5_pct":          agg["F5 residual %"].round(2),
        "F1_plus_F2":      (agg["F1 exchangeable %"] + agg["F2 carbonate bound %"]).round(2),
        "F4_plus_F5":      (agg["F4 organic sulfide %"] + agg["F5 residual %"]).round(2),
        "EIS":             agg["EIS"].round(2),
        "EIT":             agg["EIT"].round(2),
        "CRI":             agg["CRI As metal"].round(6),
        "Mineralogy":      [
            "Sulfide molten matte",
            "Sublimate fine dust",
            "H2SO4 + Ca/Mg arsenate",
            "Amorphous Fe-arsenate",
            "Crystalline FeAsO4.2H2O",
            "Cement matrix C-S-H",
            "Calcium arsenate Ca3(AsO4)2",
            "Fe-As-O amorphous + biomass",
        ],
    })
    return pathway_input


def summary_statistics(df: pd.DataFrame, cols: list = None) -> pd.DataFrame:
    """Mean, median, std, min, max per numeric column."""
    if cols is None:
        cols = df.select_dtypes(include=[np.number]).columns.tolist()
    return df[cols].describe().T.round(3)


# ===== FIGURE GENERATORS =====

def fig_distribution_histogram(df: pd.DataFrame, column: str):
    """Histogram of a single numeric column across all 300 samples."""
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.hist(df[column].dropna(), bins=30, color="#2E5984",
            edgecolor="black", alpha=0.8)
    ax.set_xlabel(column, fontweight="bold")
    ax.set_ylabel("Sample count", fontweight="bold")
    ax.set_title(f"Distribution: {column} (N = {df[column].notna().sum()})",
                 fontweight="bold", pad=10)
    ax.axvline(df[column].mean(), color="red", linestyle="--", linewidth=2,
               label=f"Mean = {df[column].mean():.2f}")
    ax.axvline(df[column].median(), color="orange", linestyle=":", linewidth=2,
               label=f"Median = {df[column].median():.2f}")
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    return fig


def fig_boxplot_by_residue(df: pd.DataFrame, column: str):
    """Box plot of `column` grouped by Residue Type."""
    fig, ax = plt.subplots(figsize=(12, 6))
    residue_types = sorted(df["Residue Type"].dropna().unique(),
                            key=lambda r: RESIDUE_MAP.get(r, "Z"))
    data = [df[df["Residue Type"] == r][column].dropna() for r in residue_types]
    bp = ax.boxplot(data, tick_labels=residue_types, patch_artist=True)
    colors = plt.cm.Set2(np.linspace(0, 1, len(residue_types)))
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c); patch.set_alpha(0.7)
    ax.set_ylabel(column, fontweight="bold")
    ax.set_title(f"{column} distribution per Residue Type", fontweight="bold", pad=10)
    ax.grid(True, alpha=0.3, axis="y")
    plt.xticks(rotation=20)
    plt.tight_layout()
    return fig


def fig_correlation_heatmap(df: pd.DataFrame, cols: list = None):
    """Correlation heatmap of selected numeric columns."""
    if cols is None:
        cols = (FRACTION_COLS + OUTPUT_COLS + RATIO_COLS[:2])
    corr = df[cols].corr()
    fig, ax = plt.subplots(figsize=(10, 9))
    im = ax.imshow(corr, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(cols))); ax.set_yticklabels(cols, fontsize=9)
    ax.set_title("Pearson correlation — fractions, ratios, outputs",
                 fontweight="bold", pad=10)
    for i in range(len(cols)):
        for j in range(len(cols)):
            ax.text(j, i, f"{corr.iloc[i,j]:.2f}", ha="center", va="center",
                    fontsize=8, color="white" if abs(corr.iloc[i,j])>0.5 else "black")
    fig.colorbar(im, ax=ax, label="Pearson r", shrink=0.8)
    plt.tight_layout()
    return fig


def fig_total_as_per_residue(df: pd.DataFrame):
    """Bar chart: mean Total As per Residue Type, log scale."""
    fig, ax = plt.subplots(figsize=(11, 5.5))
    grp = df.groupby("Residue Type")["Total As (mg/kg)"].agg(["mean", "std", "count"]).reset_index()
    grp["ID"] = grp["Residue Type"].map(RESIDUE_MAP)
    grp = grp.sort_values("ID")
    colors = plt.cm.tab10(np.linspace(0, 1, len(grp)))
    ax.bar(range(len(grp)), grp["mean"], yerr=grp["std"], capsize=4,
           color=colors, edgecolor="black", linewidth=0.8)
    ax.set_yscale("log")
    ax.set_xticks(range(len(grp)))
    ax.set_xticklabels([f"{r['ID']}\n{r['Residue Type']}\n(n={r['count']})"
                         for _, r in grp.iterrows()], fontsize=9)
    ax.set_ylabel("Total As (mg/kg) — log scale", fontweight="bold")
    ax.set_title("Mean Total As per Residue Type ± std (FIELD-As 300 samples)",
                 fontweight="bold", pad=10)
    for i, (_, row) in enumerate(grp.iterrows()):
        ax.text(i, row["mean"]*1.3, f"{row['mean']:.0f}",
                ha="center", fontsize=9, fontweight="bold")
    ax.grid(True, alpha=0.3, axis="y")
    plt.tight_layout()
    return fig


def fig_fraction_stacked_bar(df: pd.DataFrame):
    """Stacked bar: F1-F5 average per Residue Type."""
    fig, ax = plt.subplots(figsize=(12, 6))
    grp = df.groupby("Residue Type")[FRACTION_COLS].mean()
    grp["ID"] = grp.index.map(RESIDUE_MAP)
    grp = grp.sort_values("ID").drop(columns="ID")

    bottom = np.zeros(len(grp))
    colors = ["#2E7D32", "#558B2F", "#9E9D24", "#F57F17", "#C62828"]
    for k, frac in enumerate(FRACTION_COLS):
        ax.bar(range(len(grp)), grp[frac], bottom=bottom,
               label=frac, color=colors[k], edgecolor="black", linewidth=0.6)
        bottom += grp[frac].values

    ax.set_xticks(range(len(grp)))
    ax.set_xticklabels([f"{RESIDUE_MAP[r]}\n{r}" for r in grp.index], fontsize=9)
    ax.set_ylabel("Sum of fractions %", fontweight="bold")
    ax.set_title("Speciation: F1-F5 average per Residue Type (FIELD-As 300 samples)",
                 fontweight="bold", pad=10)
    ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=9, title="Fraction")
    ax.grid(True, alpha=0.3, axis="y")
    plt.tight_layout()
    return fig


def fig_smelter_type_breakdown(df: pd.DataFrame):
    """Pie chart of Smelter Type distribution."""
    fig, ax = plt.subplots(figsize=(8, 6))
    counts = df["Smelter Type"].value_counts()
    colors = plt.cm.Pastel1(np.linspace(0, 1, len(counts)))
    ax.pie(counts.values, labels=counts.index, autopct="%1.1f%%",
           colors=colors, startangle=90, wedgeprops={"edgecolor":"black", "linewidth":1})
    ax.set_title(f"Smelter Type distribution (N = {len(df)} samples)",
                 fontweight="bold", pad=10)
    plt.tight_layout()
    return fig


def fig_eis_vs_cri_scatter(df: pd.DataFrame):
    """Scatter: EIS vs CRI, colored by Residue Type."""
    fig, ax = plt.subplots(figsize=(11, 6.5))
    residue_types = sorted(df["Residue Type"].dropna().unique(),
                            key=lambda r: RESIDUE_MAP.get(r, "Z"))
    colors = plt.cm.tab10(np.linspace(0, 1, len(residue_types)))

    for r, c in zip(residue_types, colors):
        sub = df[df["Residue Type"] == r]
        ax.scatter(sub["EIS"], sub["CRI As metal"], s=50, alpha=0.6,
                   c=[c], label=f"{RESIDUE_MAP[r]} {r}", edgecolors="black", linewidth=0.5)

    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("EIS — Environmental Impact Score (log)", fontweight="bold")
    ax.set_ylabel("CRI As metal (log)", fontweight="bold")
    ax.set_title("EIS vs CRI per sample (color = Residue Type)",
                 fontweight="bold", pad=10)
    ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=8)
    ax.grid(True, alpha=0.3, which="both")
    plt.tight_layout()
    return fig
