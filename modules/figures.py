"""
figures.py — Matplotlib figure generators for XHP-ICRT
=======================================================
All figures return a Figure object that Streamlit can render via st.pyplot().
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

PATHWAY_COLORS = {
    "P1":"#E57373", "P2":"#1F77B4", "P3":"#FF7F0E", "P4":"#2CA02C",
    "P5":"#A0522D", "P6":"#8C564B", "P7":"#9467BD", "P8":"#D62728",
}


def fig_heatmap_matrix(M, residue_ids, pathway_ids, title, label_short=None):
    """Generic 8x8 heatmap with annotated values."""
    fig, ax = plt.subplots(figsize=(10, 6))
    im = ax.imshow(M, cmap="RdYlGn", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(pathway_ids))); ax.set_xticklabels(pathway_ids, fontsize=9)
    ax.set_yticks(range(len(residue_ids))); ax.set_yticklabels(residue_ids, fontsize=9)
    ax.set_title(title, fontweight="bold", pad=10)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i,j]:.2f}", ha="center", va="center", fontsize=8,
                    color="white" if M[i,j]<0.55 else "black")
    fig.colorbar(im, ax=ax, label=label_short or "Score", shrink=0.8)
    plt.tight_layout()
    return fig


def fig_overall_compatibility(Overall, residue_ids, pathway_ids):
    """Compatibility matrix with red boxes on Top-1 per row."""
    fig, ax = plt.subplots(figsize=(11, 6.5))
    im = ax.imshow(Overall, cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(pathway_ids))); ax.set_xticklabels(pathway_ids, fontsize=9)
    ax.set_yticks(range(len(residue_ids))); ax.set_yticklabels(residue_ids, fontsize=9)
    ax.set_title("Compatibility Matrix — Overall MCDA Score\n(red box = Top-1 per residue)",
                 fontweight="bold", pad=10)
    for i in range(Overall.shape[0]):
        j = int(np.argmax(Overall[i]))
        rect = plt.Rectangle((j-0.45, i-0.45), 0.9, 0.9, fill=False,
                             edgecolor="red", linewidth=2.5)
        ax.add_patch(rect)
    for i in range(Overall.shape[0]):
        for j in range(Overall.shape[1]):
            ax.text(j, i, f"{Overall[i,j]:.3f}", ha="center", va="center", fontsize=8,
                    color="white" if Overall[i,j]<Overall.mean() else "black")
    fig.colorbar(im, ax=ax, label="Overall MCDA", shrink=0.8)
    plt.tight_layout()
    return fig


def fig_radar_top_pathway(Overall, C1, C2, C3, residue_ids, pathway_ids):
    """8-panel radar: C1/C2/C3 profile of Top pathway per residue."""
    fig, axes = plt.subplots(2, 4, figsize=(16, 8), subplot_kw=dict(polar=True))
    axes = axes.flatten()
    categories = ["C1\nThermo", "C2\nChem", "C3\nMat"]
    N = len(categories)
    angles = [n / N * 2 * np.pi for n in range(N)]
    angles += angles[:1]

    for i in range(len(residue_ids)):
        ax = axes[i]
        top_idx = int(np.argmax(Overall[i]))
        top_path = pathway_ids[top_idx]
        values = [C1[i,top_idx], C2[i,top_idx], C3[i,top_idx]]
        values_closed = values + values[:1]
        ax.plot(angles, values_closed, "o-", linewidth=2, color="#2E5984")
        ax.fill(angles, values_closed, alpha=0.25, color="#2E5984")
        ax.set_xticks(angles[:-1]); ax.set_xticklabels(categories, fontsize=8)
        ax.set_ylim(0, 1); ax.set_yticks([0.25, 0.5, 0.75, 1.0])
        ax.set_yticklabels(["0.25","0.50","0.75","1.0"], fontsize=7)
        ax.set_title(f"{residue_ids[i]} → {top_path}", fontsize=10, pad=15, fontweight="bold")

    fig.suptitle("Top Pathway C1/C2/C3 Radar per Residue", fontsize=14, fontweight="bold", y=1.02)
    plt.tight_layout()
    return fig


def fig_top_recommendation(mc_summary, top_table):
    """Horizontal bar: P(Top-1)% per residue + Overall MAX."""
    fig, ax = plt.subplots(figsize=(13, 6.5))
    merged = mc_summary.merge(top_table[["Residue","Overall_MAX","Top_pathway"]], on="Residue")
    merged = merged.sort_values(["P_Top1_pct","Overall_MAX"], ascending=[True, True])

    def color_for_pct(p):
        return "#1B5E20" if p>=99.5 else "#388E3C" if p>=95 else "#F57F17" if p>=80 else "#C62828"

    colors = [color_for_pct(p) for p in merged["P_Top1_pct"]]
    y = range(len(merged))
    ax.barh(y, merged["P_Top1_pct"], color=colors, edgecolor="black", linewidth=0.8)

    ylabels = [f"{r}  →  {p}" for r, p in zip(merged["Residue"], merged["Top_pathway"])]
    ax.set_yticks(y); ax.set_yticklabels(ylabels, fontsize=10, fontweight="bold")
    for i, (idx, row) in enumerate(merged.iterrows()):
        ax.text(row["P_Top1_pct"]+0.4, i,
                f"{row['P_Top1_pct']:.1f}%  (Overall MAX = {row['Overall_MAX']:.3f})",
                va="center", fontsize=9.5, fontweight="bold")

    ax.axvline(95, color="#2E7D32", linestyle="--", alpha=0.8, linewidth=1.5, label="ROBUST (≥95%)")
    ax.axvline(80, color="#F57F17", linestyle="--", alpha=0.8, linewidth=1.5, label="BORDERLINE (≥80%)")
    ax.set_xlabel("P(Top-1) % — probability default Top-1 wins over weight scenarios",
                  fontweight="bold")
    ax.set_title("Top Recommendation per Residue (Monte Carlo Robustness)",
                 fontweight="bold", pad=10)
    ax.set_xlim(70, 117); ax.grid(True, alpha=0.3, axis="x")
    ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=9, title="Thresholds")
    plt.tight_layout()
    return fig


def fig_strategic_tier_map(mc_summary, residues, top_table):
    """Strategic Tier Map: CRI (x) × P(Top-1) (y), uniform bubbles."""
    fig, ax = plt.subplots(figsize=(13, 8))
    merged = mc_summary.merge(top_table[["Residue","Top_pathway"]], on="Residue")
    merged = merged.merge(residues[["ID","CRI"]], left_on="Residue", right_on="ID")

    cri    = merged["CRI"].values
    p_top1 = merged["P_Top1_pct"].values
    paths  = merged["Top_pathway"].values
    colors = [PATHWAY_COLORS.get(p, "#7F7F7F") for p in paths]

    ax.scatter(cri, p_top1, s=350, c=colors, alpha=0.8,
               edgecolors="black", linewidth=1.3, zorder=3)

    OFFSETS = {
        "R1": (-22, 0, "right"), "R2": (-22, -28, "right"),
        "R3": (0, 28, "center"), "R5": (22, -28, "left"),
        "R8": (0, 28, "center"), "R4": (0, -28, "center"),
        "R6": (22, 0, "left"),   "R7": (22, 0, "left"),
    }
    for i, r in enumerate(merged["Residue"]):
        dx, dy, ha = OFFSETS.get(r, (15, 0, "left"))
        ax.annotate(f"{r} → {paths[i]}",
                    xy=(cri[i], p_top1[i]),
                    xytext=(dx, dy), textcoords="offset points",
                    fontsize=9.5, fontweight="bold", ha=ha, va="center",
                    bbox=dict(boxstyle="round,pad=0.28", facecolor="white",
                              edgecolor="#666666", linewidth=0.7, alpha=0.95),
                    arrowprops=dict(arrowstyle="-", color="#888", lw=0.7, alpha=0.55),
                    zorder=6)

    ax.axhline(99, color="gray", linestyle=":", alpha=0.5, linewidth=1)
    ax.axvline(np.median(cri), color="gray", linestyle=":", alpha=0.5, linewidth=1)

    quad_props = dict(boxstyle="round,pad=0.4", linewidth=1.2, alpha=0.95)
    ax.text(0.012, 0.978, "TACTICAL\n(Low CRI · High stability)\n→ scale-up secondary",
            transform=ax.transAxes, fontsize=8.5, va="top", ha="left",
            bbox=dict(facecolor="#E3F2FD", edgecolor="#1976D2", **quad_props), zorder=10)
    ax.text(0.988, 0.978, "STRATEGIC / BEST\n(High CRI · High stability)\n→ priority deployment",
            transform=ax.transAxes, fontsize=8.5, va="top", ha="right",
            bbox=dict(facecolor="#C8E6C9", edgecolor="#2E7D32", **quad_props), zorder=10)
    ax.text(0.012, 0.022, "MONITOR\n(Low CRI · Lower stability)\n→ pilot for confirmation",
            transform=ax.transAxes, fontsize=8.5, va="bottom", ha="left",
            bbox=dict(facecolor="#FFF9C4", edgecolor="#F9A825", **quad_props), zorder=10)
    ax.text(0.988, 0.022, "CONTESTED\n(High CRI · Lower stability)\n→ urgent pilot study",
            transform=ax.transAxes, fontsize=8.5, va="bottom", ha="right",
            bbox=dict(facecolor="#FFCCBC", edgecolor="#D84315", **quad_props), zorder=10)

    ax.set_xscale("log")
    ax.set_xlim(cri.min()*0.35, cri.max()*2.2)
    ax.set_ylim(93.5, 102)
    ax.set_xlabel("CRI — Criticality-Recovery Index (log scale)", fontweight="bold")
    ax.set_ylabel("P(Top-1) % — Monte Carlo Robustness", fontweight="bold")
    ax.set_title("Strategic Tier Map (CRI × Monte Carlo Robustness)", fontweight="bold", pad=10)
    ax.grid(True, alpha=0.3)

    unique_paths = sorted(set(paths))
    legend_elements = [Patch(facecolor=PATHWAY_COLORS.get(p, "#7F7F7F"),
                              edgecolor="black", label=f"Top = {p}")
                       for p in unique_paths]
    ax.legend(handles=legend_elements, loc="center right",
              fontsize=9, framealpha=0.95, title="Pathway color")
    plt.tight_layout()
    return fig


def fig_final_ranking(final_rank):
    """Final ranking bar (Combined Priority, log scale)."""
    fig, ax = plt.subplots(figsize=(11, 6.5))
    rank_colors = ["#2E7D32" if r==1 else "#558B2F" if r<=3 else "#9E9D24"
                   if r<=5 else "#F57F17" if r<=7 else "#C62828"
                   for r in final_rank["Rank"]]
    ax.bar(range(len(final_rank)), final_rank["Combined_Priority"],
           color=rank_colors, edgecolor="black", linewidth=0.8)
    ax.set_xticks(range(len(final_rank)))
    ax.set_xticklabels([f"{r['Rank']}.\n{r['Residue']}\n→{r['Top_pathway']}"
                       for _, r in final_rank.iterrows()], fontsize=9)
    ax.set_ylabel("Combined Priority = CRI × Overall MAX", fontweight="bold")
    ax.set_title("Final Ranking (descending)", fontweight="bold", pad=10)
    ax.set_yscale("log")
    for i, (_, row) in enumerate(final_rank.iterrows()):
        ax.text(i, row["Combined_Priority"]*1.15, f"{row['Combined_Priority']:.4f}",
                ha="center", fontsize=9, fontweight="bold")
    ax.grid(True, alpha=0.3, axis="y")
    plt.tight_layout()
    return fig


def fig_tornado(tornado_df, base, residue_id, pathway_id):
    """Tornado sensitivity for a single (residue × pathway) pair."""
    fig, ax = plt.subplots(figsize=(9, 4.5))
    pos = tornado_df[tornado_df["perturbation"].str.contains(r"\+")]
    neg = tornado_df[tornado_df["perturbation"].str.contains(r"-")]

    weights = sorted(tornado_df["weight"].unique(),
                     key=lambda w: tornado_df[tornado_df["weight"]==w]["Delta"].abs().max(),
                     reverse=True)
    y_pos = np.arange(len(weights))

    high_change = [pos[pos["weight"]==w]["Delta"].iloc[0] for w in weights]
    low_change  = [neg[neg["weight"]==w]["Delta"].iloc[0] for w in weights]

    ax.barh(y_pos, low_change,  color="#E57373", edgecolor="black", linewidth=0.6, label="−20%")
    ax.barh(y_pos, high_change, color="#81C784", edgecolor="black", linewidth=0.6, label="+20%")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y_pos); ax.set_yticklabels(weights, fontsize=10)
    ax.set_xlabel("Δ Overall MCDA Score", fontweight="bold")
    ax.set_title(f"Sensitivity Tornado — {residue_id} → {pathway_id}  (baseline {base:.4f})",
                 fontweight="bold", pad=10)
    for k, (lo, hi) in enumerate(zip(low_change, high_change)):
        ax.text(lo - 0.001, k, f"{lo:+.4f}", va="center", ha="right",
                fontsize=8, color="#C62828")
        ax.text(hi + 0.001, k, f"{hi:+.4f}", va="center", ha="left",
                fontsize=8, color="#2E7D32")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3, axis="x")
    plt.tight_layout()
    return fig


def fig_cri_bar(residues):
    """CRI per residue, log scale."""
    fig, ax = plt.subplots(figsize=(11, 5.5))
    sorted_cri = residues.sort_values("CRI", ascending=False)
    colors = plt.cm.RdYlGn(np.linspace(0.2, 0.85, len(sorted_cri)))
    ax.bar(range(len(sorted_cri)), sorted_cri["CRI"], color=colors,
           edgecolor="black", linewidth=0.8)
    ax.set_xticks(range(len(sorted_cri)))
    ax.set_xticklabels(sorted_cri["ID"], fontsize=10, fontweight="bold")
    ax.set_yscale("log")
    ax.set_ylabel("CRI (Criticality-Recovery Index)", fontweight="bold")
    ax.set_title("CRI per Residue (sorted descending)", fontweight="bold", pad=10)
    for i, (_, row) in enumerate(sorted_cri.iterrows()):
        ax.text(i, row["CRI"]*1.1, f"{row['CRI']:.4f}", ha="center",
                fontsize=9, fontweight="bold")
    ax.grid(True, alpha=0.3, axis="y")
    plt.tight_layout()
    return fig
