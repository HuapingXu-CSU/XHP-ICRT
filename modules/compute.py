"""
compute.py — MCDA & Monte Carlo computation engine for XHP-ICRT
================================================================
Pure-function modules that take input arrays and return results.
No Streamlit imports here — keeps logic testable and reusable.
"""
import numpy as np
import pandas as pd


def compute_overall_mcda(C1: np.ndarray, C2: np.ndarray, C3: np.ndarray,
                          weights: np.ndarray) -> np.ndarray:
    """
    Compute weighted-additive Overall MCDA score.

    Parameters
    ----------
    C1, C2, C3 : 8x8 ndarray
        Per-cell scores for Thermo, Chemistry, Maturity.
    weights : array of shape (3,)
        [w_C1, w_C2, w_C3]. Must sum to 1.0.

    Returns
    -------
    Overall : 8x8 ndarray
    """
    return weights[0]*C1 + weights[1]*C2 + weights[2]*C3


def compute_top_per_residue(Overall: np.ndarray, pathway_ids: list,
                             residue_ids: list = None) -> pd.DataFrame:
    """For each residue (row), return Top-1 pathway + Overall MAX."""
    top_idx = np.argmax(Overall, axis=1)
    top_paths = [pathway_ids[j] for j in top_idx]
    top_scores = Overall[np.arange(len(Overall)), top_idx]
    data = {
        "Top_pathway":  top_paths,
        "Top_idx":      top_idx,
        "Overall_MAX":  top_scores,
    }
    if residue_ids is not None:
        data = {"Residue": list(residue_ids), **data}
    return pd.DataFrame(data)


def compute_combined_priority(residues: pd.DataFrame, top_table: pd.DataFrame) -> pd.DataFrame:
    """Combined Priority = CRI × Overall MAX (Stage 4)."""
    result = top_table.copy()
    if "Residue" not in result.columns:
        result.insert(0, "Residue", residues["ID"].values)
    result["CRI"] = residues["CRI"].values
    result["Combined_Priority"] = result["CRI"] * result["Overall_MAX"]
    return result


def compute_final_ranking(combined: pd.DataFrame) -> pd.DataFrame:
    """Sort descending by Combined Priority and add Rank column."""
    fr = combined.sort_values("Combined_Priority", ascending=False).reset_index(drop=True)
    fr.insert(0, "Rank", fr.index + 1)
    return fr


def run_weight_monte_carlo(C1, C2, C3, weights, residue_ids, pathway_ids,
                            n_trials=1000, perturb_pct=0.20, seed=42,
                            progress_callback=None) -> dict:
    """
    Weight perturbation Monte Carlo (Eksperimen A).

    Returns
    -------
    dict with:
        'summary'      : DataFrame with P(Top-1)% per residue
        'all_trials'   : DataFrame with all 1000 trial details
        'flip_counter' : dict {residue_id: n_flips}
        'mean_scores'  : ndarray (8,)
    """
    rng = np.random.default_rng(seed=seed)
    default_top = []
    for i in range(len(residue_ids)):
        ov = weights[0]*C1[i] + weights[1]*C2[i] + weights[2]*C3[i]
        default_top.append(pathway_ids[int(np.argmax(ov))])

    flip_counter = {r: 0 for r in residue_ids}
    mean_scores  = np.zeros(len(residue_ids))
    records      = []

    for t in range(1, n_trials+1):
        mult   = rng.uniform(1-perturb_pct, 1+perturb_pct, size=3)
        w_raw  = weights * mult
        w_norm = w_raw / w_raw.sum()

        rec = {"trial": t, "mult_C1": mult[0], "mult_C2": mult[1], "mult_C3": mult[2],
               "w_C1": w_norm[0], "w_C2": w_norm[1], "w_C3": w_norm[2]}

        for i, r in enumerate(residue_ids):
            ov = w_norm[0]*C1[i] + w_norm[1]*C2[i] + w_norm[2]*C3[i]
            top_idx = int(np.argmax(ov))
            top = pathway_ids[top_idx]
            rec[f"{r}_top"]   = top
            rec[f"{r}_score"] = float(ov[top_idx])
            mean_scores[i]   += ov[top_idx]
            if top != default_top[i]:
                flip_counter[r] += 1

        records.append(rec)
        if progress_callback and t % 100 == 0:
            progress_callback(t / n_trials)

    mean_scores /= n_trials

    summary_rows = []
    for i, r in enumerate(residue_ids):
        n_flip = flip_counter[r]
        p_top1 = 100 * (n_trials - n_flip) / n_trials
        status = "ROBUST" if p_top1 >= 95 else ("BORDERLINE" if p_top1 >= 80 else "CONTESTED")
        summary_rows.append({
            "Residue":          r,
            "Default_Top":      default_top[i],
            "P_Top1_pct":       round(p_top1, 2),
            "Flips":            n_flip,
            "Mean_Overall_MAX": round(mean_scores[i], 4),
            "Status":           status,
        })

    return {
        "summary":      pd.DataFrame(summary_rows),
        "all_trials":   pd.DataFrame(records),
        "flip_counter": flip_counter,
        "mean_scores":  mean_scores,
        "default_top":  default_top,
    }


def compute_tornado_sensitivity(C1, C2, C3, weights, residue_idx, pathway_idx,
                                  perturb_pct=0.20) -> pd.DataFrame:
    """One-at-a-time sensitivity for a single (residue × pathway) pair."""
    base = weights[0]*C1[residue_idx, pathway_idx] + \
           weights[1]*C2[residue_idx, pathway_idx] + \
           weights[2]*C3[residue_idx, pathway_idx]

    weight_labels = ["w_C1 (Thermo)", "w_C2 (Chemistry)", "w_C3 (Maturity)"]
    rows = []
    for k in range(3):
        for sign, label in [(+perturb_pct, "+"), (-perturb_pct, "-")]:
            w_pert = weights.copy()
            w_pert[k] *= (1 + sign)
            w_pert /= w_pert.sum()
            ov = w_pert[0]*C1[residue_idx, pathway_idx] + \
                 w_pert[1]*C2[residue_idx, pathway_idx] + \
                 w_pert[2]*C3[residue_idx, pathway_idx]
            rows.append({"weight": weight_labels[k],
                         "perturbation": f"{label}{perturb_pct*100:.0f}%",
                         "Overall_new": ov,
                         "Delta": ov - base})
    return pd.DataFrame(rows), base


def recompute_eis_cri(residues: pd.DataFrame, V_usd_per_kg=4.0,
                       total_as_norm_pct=11.2) -> pd.DataFrame:
    """
    Re-compute EIS and CRI from F1-F5 fractions and Total_As.
    Useful when user edits residue inputs.

    EIS = ((F1/100)·1.0 + (F2/100)·0.8 + (F3/100)·0.6 + (F4/100)·0.4 + (F5/100)·0.2)
          × (Total_As_pct / 11.2)
    CRI = (1 - (F1+F2)/100) × (1/EIS) × V
    """
    df = residues.copy()
    total_as_pct = df["Total_As_mg_kg"] / 10000  # mg/kg → wt%

    eis = ((df["F1_pct"]/100)*1.0 + (df["F2_pct"]/100)*0.8 +
           (df["F3_pct"]/100)*0.6 + (df["F4_pct"]/100)*0.4 +
           (df["F5_pct"]/100)*0.2) * (total_as_pct / (total_as_norm_pct/100))
    df["EIS_computed"] = eis
    df["CRI_computed"] = (1 - (df["F1_pct"]+df["F2_pct"])/100) * (1/eis) * V_usd_per_kg
    df["Grade_pct_As"] = total_as_pct
    return df
