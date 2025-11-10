
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd

# Imposta stile
sns.set(style="whitegrid")
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["figure.dpi"] = 120

# === 1. Estimated Risk Index by Immune Compartment ===
risk_data = {
    "Compartment": ["B", "T", "Ig", "EP", "TC", "Tmem"],
    "RiskIndex": [1.6, 3.6, 4.2, 1.2, 1.8, 2.2]
}
df_risk = pd.DataFrame(risk_data)

palette_risk = {
    "B": "#3B0A45", "T": "#571253", "Ig": "#8D175A",
    "EP": "#C33D4C", "TC": "#E67350", "Tmem": "#F7B48D"
}

plt.figure(figsize=(6, 4))
sns.barplot(data=df_risk, x="Compartment", y="RiskIndex", palette=palette_risk)
plt.ylabel("Risk Index (ΔAUC × #DE Markers)")
plt.title("Estimated Risk Index by Immune Compartment")
plt.tight_layout()
plt.savefig("risk_index_barplot.png")
plt.close()

# === 2. Top 10 LNP Formulations ===
top10_auc = [1.73, 1.60, 1.55, 1.48, 1.45, 1.42, 1.38, 1.35, 1.32, 0.99]
top10_labels = [f"LNP-{i+1}" for i in range(10)]
df_top10 = pd.DataFrame({"LNP": top10_labels, "Delta_AUC": top10_auc})

plt.figure(figsize=(7, 4))
sns.barplot(data=df_top10, x="LNP", y="Delta_AUC", color="forestgreen")
plt.ylabel("Predicted ΔAUC")
plt.title("Top 10 LNP Formulations by Predicted ΔAUC")
plt.xticks(rotation=45)
plt.tight_layout()
plt.savefig("top10_lnps_barplot.png")
plt.close()

# === 3. ΔAUC by Immune Compartment (Targeted vs Non-targeted) ===
auc_data = {
    "Compartment": ["B", "T", "Ig", "EP", "TC", "Tmem"],
    "Delta_AUC": [0.8, 1.2, 1.4, 0.6, 0.9, 1.1]
}
df_auc = pd.DataFrame(auc_data)

palette_auc = {
    "B": "#443A7F", "T": "#355C8D", "Ig": "#2C7D8A",
    "EP": "#39A785", "TC": "#73CA77", "Tmem": "#B6DC66"
}

plt.figure(figsize=(6, 4))
sns.barplot(data=df_auc, x="Compartment", y="Delta_AUC", palette=palette_auc)
plt.ylabel("ΔAUC (AUC_Targeted - AUC_NonTargeted)")
plt.title("ΔAUC by Immune Compartment")
plt.tight_layout()
plt.savefig("delta_auc_barplot.png")
plt.close()
