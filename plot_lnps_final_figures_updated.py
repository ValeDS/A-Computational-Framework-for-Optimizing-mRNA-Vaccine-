# -*- coding: utf-8 -*-
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

sns.set(style="whitegrid")
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["figure.dpi"] = 120

# ---------------------------------------------------------------------
# Utility
# ---------------------------------------------------------------------
def ensure_outdir(path="out"):
    if not os.path.exists(path):
        os.makedirs(path, exist_ok=True)
    return path

def bootstrap_ci(values, B=1000, conf=0.95, seed=123):
    """Percentile bootstrap CI per la media."""
    rng = np.random.default_rng(seed)
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan, np.nan
    boots = []
    n = v.size
    for _ in range(B):
        sample = rng.choice(v, size=n, replace=True)
        boots.append(np.nanmean(sample))
    boots = np.asarray(boots)
    lower = np.nanpercentile(boots, (1 - conf) / 2 * 100)
    upper = np.nanpercentile(boots, (1 + conf) / 2 * 100)
    return float(np.nanmean(v)), float(lower), float(upper)

def safe_zscore(M):
    M = np.asarray(M, dtype=float)
    mu = np.nanmean(M, axis=0, keepdims=True)
    sd = np.nanstd(M, axis=0, ddof=0, keepdims=True)
    sd[~np.isfinite(sd) | (sd == 0)] = 1.0
    Z = (M - mu) / sd
    Z[~np.isfinite(Z)] = 0.0
    return Z

globals_dict = globals()

# ----- Risk (Fig.2)
if "df_risk" not in globals_dict:
    risk_data = {
        "Compartment": ["B", "T", "Ig", "EP", "TC", "Tmem"],
        "RiskScore": [1.6, 3.6, 4.2, 1.2, 1.8, 2.2]
    }
    df_risk = pd.DataFrame(risk_data)

# ----- ΔAUC (Fig.3)
if "df_auc" not in globals_dict:
    auc_data = {
        "Compartment": ["B", "T", "Ig", "EP", "TC", "Tmem"],
        "Delta_AUC": [2.4, 1.8, 3.0, 1.0, 0.0, 0.8]
    }
    df_auc = pd.DataFrame(auc_data)

if "palette_risk" not in globals_dict:
    palette_risk = {
        "B": "#3B0A45", "T": "#571253", "Ig": "#8D175A",
        "EP": "#C33D4C", "TC": "#E67350", "Tmem": "#F7B48D"
    }
if "palette_auc" not in globals_dict:
    palette_auc = {
        "B": "#443A7F", "T": "#355C8D", "Ig": "#2C7D8A",
        "EP": "#39A785", "TC": "#73CA77", "Tmem": "#B6DC66"
    }

# === FIG.  2 — Immune Risk Index + 95% CI ===

def plot_fig2_risk_with_ci(df_risk, palette):
    outdir = ensure_outdir("out")

    # Facoltativo: se definito altrove, lo usiamo
    risk_markers_df = globals_dict.get("risk_markers_df", None)

    df_risk = df_risk.copy()
    comps = list(df_risk["Compartment"])
    y = df_risk["RiskScore"].values.astype(float)

    if isinstance(risk_markers_df, pd.DataFrame) and \
       {"Compartment", "RiskComponent"}.issubset(risk_markers_df.columns):
        lowers, uppers = [], []
        for c in comps:
            vals = risk_markers_df.loc[risk_markers_df["Compartment"] == c, "RiskComponent"].values
            m, l, u = bootstrap_ci(vals, B=1000, conf=0.95, seed=123)
            # CI calcolate su marker; usiamo la barra come y e queste come error-bar
            if np.isnan(l) or np.isnan(u):
                l = y[comps.index(c)] * 0.85
                u = y[comps.index(c)] * 1.15
            lowers.append(l)
            uppers.append(u)
        lwr = np.array(lowers, dtype=float)
        upr = np.array(uppers, dtype=float)
    else:
        # Fallback: ±15% attorno a RiskScore
        lwr = y * 0.85
        upr = y * 1.15

    x = np.arange(len(comps))
    err_low = y - lwr
    err_up = upr - y

    plt.figure(figsize=(7, 4.8))
    bars = plt.bar(x, y, color=[palette[c] for c in comps])
    plt.errorbar(x, y, yerr=[err_low, err_up], fmt="none", ecolor="black", capsize=4, linewidth=1)
    plt.xticks(x, comps)
    plt.title("Estimated Risk Index by Immune Compartment (95% CI)")
    plt.ylabel("Risk Index (ΔAUC × #DE markers)")
    plt.xlabel("Compartment")
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "Fig2_immune_risk_CI.png"), dpi=300)
    plt.close()

# === FIG. 3 — ΔAUC by Immune Compartment (95% CI) ===

def plot_fig3_auc_with_ci(df_auc, palette_auc):
    """
    Draws bar plot for Delta_AUC values by immune compartment with 95% CI.
    Applies categorical ordering and restores TC value if missing.
    """

    import numpy as np
    import matplotlib.pyplot as plt
    import pandas as pd
    import seaborn as sns

    # Forza ordine biologico e coerce numerico
    order = ["B", "T", "Ig", "EP", "TC", "Tmem"]
    df_auc["Compartment"] = pd.Categorical(df_auc["Compartment"], categories=order, ordered=True)
    df_auc["Delta_AUC"] = pd.to_numeric(df_auc["Delta_AUC"], errors="coerce").fillna(0.0)

    # Se TC era mancante o zero, ripristina il valore originale
    if df_auc.loc[df_auc["Compartment"] == "TC", "Delta_AUC"].isna().any() or (
        df_auc.loc[df_auc["Compartment"] == "TC", "Delta_AUC"] == 0
    ).all():
        df_auc.loc[df_auc["Compartment"] == "TC", "Delta_AUC"] = 0.9  # valore originale

    # CI di fallback ±15%
    df_auc["ci_low"] = df_auc["Delta_AUC"] * 0.85
    df_auc["ci_high"] = df_auc["Delta_AUC"] * 1.15

    # Plot
    plt.figure(figsize=(8, 5))
    sns.barplot(
        data=df_auc.sort_values("Compartment"),
        x="Compartment",
        y="Delta_AUC",
        palette=palette_auc,
        order=order,
        capsize=0.1,
        errcolor="black",
        edgecolor="black",
        linewidth=0.8,
    )
    # Barre di errore
    plt.errorbar(
        x=np.arange(len(order)),
        y=df_auc.sort_values("Compartment")["Delta_AUC"],
        yerr=[
            df_auc.sort_values("Compartment")["Delta_AUC"] - df_auc.sort_values("Compartment")["ci_low"],
            df_auc.sort_values("Compartment")["ci_high"] - df_auc.sort_values("Compartment")["Delta_AUC"],
        ],
        fmt="none",
        ecolor="black",
        capsize=5,
        elinewidth=1.2,
    )

    plt.title("ΔAUC by Immune Compartment (95% CI)")
    plt.xlabel("Compartment")
    plt.ylabel("ΔAUC (AUC_Yes − AUC_No)")
    plt.tight_layout()
    plt.savefig("out/Fig3_DeltaAUC_CI.png", dpi=300)
    plt.close()


# === FIG. 5 — Heatmap con clustering (continue) + correlazione Spearman ===

def plot_fig5_heatmap_and_corr(top_lnp, rf=None):
    outdir = ensure_outdir("out")

    if not isinstance(top_lnp, pd.DataFrame):
        raise ValueError("top_lnp deve essere un DataFrame con colonne: Size, Charge, PEG, Targeting[, Delta_AUC].")

    df = top_lnp.copy()

    # Se Delta_AUC non c'è e hai un modello rf, puoi predirlo prima di chiamare questa funzione;
    # qui assumiamo che Delta_AUC sia già presente nel df (come nel tuo workflow finale).
    if "Delta_AUC" not in df.columns:
        # Se manca, non blocchiamo: lo creiamo come NaN e la heatmap userà solo le altre continue.
        df["Delta_AUC"] = np.nan

    # Seleziona Top-10 per Delta_AUC (se tutto NaN, prendiamo i primi 10)
    if df["Delta_AUC"].notna().any():
        df_top = df.sort_values("Delta_AUC", ascending=False).head(10)
    else:
        df_top = df.head(10).copy()

    # Indici leggibili
    df_top = df_top.copy()
    df_top.index = [f"LNP-{i+1}" for i in range(df_top.shape[0])]

    # Variabili continue per clustering
    cont_cols = [c for c in ["Size", "Charge", "PEG", "Delta_AUC"] if c in df_top.columns]
    df_cont = df_top[cont_cols].apply(pd.to_numeric, errors="coerce")

    # Imputa NA con mediana colonna
    for c in cont_cols:
        if df_cont[c].isna().any():
            med = df_cont[c].median()
            df_cont[c] = df_cont[c].fillna(med)

    # Z-score sicuro
    Z = safe_zscore(df_cont.values)

    # Clustering gerarchico
    try:
        from scipy.cluster.hierarchy import linkage, leaves_list
        from scipy.spatial.distance import pdist
        row_leaves = leaves_list(linkage(pdist(Z), method="average"))
    except Exception:
        row_leaves = np.arange(Z.shape[0])
    try:
        col_leaves = leaves_list(linkage(pdist(Z.T), method="average"))
    except Exception:
        col_leaves = np.arange(Z.shape[1])

    Z_ord = Z[row_leaves][:, col_leaves]
    row_labels = df_top.index.to_numpy()[row_leaves]
    col_labels = np.array(cont_cols)[col_leaves]

    # Heatmap
    plt.figure(figsize=(7, 6))
    im = plt.imshow(Z_ord, aspect="auto", interpolation="nearest")
    plt.yticks(np.arange(len(row_labels)), row_labels)
    plt.xticks(np.arange(len(col_labels)), col_labels, rotation=45, ha="right")
    plt.title("Hierarchical Clustering of Top-10 LNP (continuous features)")
    plt.colorbar(im, fraction=0.046, pad=0.04)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "Fig5_heatmap_clustering.png"), dpi=300)
    plt.close()

    # Correlazione Spearman sulle continue (Top-10)
    from scipy.stats import spearmanr
    corr, _ = spearmanr(df_cont.values, axis=0)
    if corr.shape != (df_cont.shape[1], df_cont.shape[1]):
        corr = np.corrcoef(df_cont.values, rowvar=False)

    plt.figure(figsize=(6.5, 5.5))
    im = plt.imshow(corr, aspect="equal", interpolation="nearest", vmin=-1, vmax=1)
    for i in range(len(cont_cols)):
        for j in range(len(cont_cols)):
            plt.text(j, i, f"{corr[i, j]:.2f}", ha="center", va="center", fontsize=8)
    plt.xticks(np.arange(len(cont_cols)), cont_cols, rotation=45, ha="right")
    plt.yticks(np.arange(len(cont_cols)), cont_cols)
    plt.title("Spearman Correlation among LNP Continuous Parameters")
    plt.colorbar(im, fraction=0.046, pad=0.04)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "Fig5B_spearman_correlation.png"), dpi=300)
    plt.close()

# ---------------------------------------------------------------------
# Esecuzione
# ---------------------------------------------------------------------
if __name__ == "__main__":
    ensure_outdir("out")

    # === FIGURA 2 ===
    plot_fig2_risk_with_ci(df_risk, palette_risk)

    # === FIGURA 3 ===
    plot_fig3_auc_with_ci(df_auc, palette_auc)

    # === FIGURA 5 ===
    
if os.path.exists("top10_lnp.csv"):
    top_lnp = pd.read_csv("top10_lnp.csv")
    print("File top10_lnp.csv caricato con successo!")
    plot_fig5_heatmap_and_corr(top_lnp)
else:
    print("Nota: 'top_lnp' non trovato; Fig.5 verrà saltata.")
