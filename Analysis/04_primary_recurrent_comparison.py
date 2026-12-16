from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# 1. Set project paths
ROOT = Path(__file__).resolve().parents[1]

DATA_FILE = ROOT / "Data" / "processed" / "circRNA_BSJ_count_matrix.csv"
RESULTS = ROOT / "Reports" / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

# 2. Load BSJ count matrix
df = pd.read_csv(DATA_FILE)

print("Original matrix shape:", df.shape)

# 3. Select primary and recurrent GBM samples
primary_samples = [
    col for col in df.columns
    if col.startswith("P") and col[1:].isdigit()
]

recurrent_samples = ["R1", "R2", "R3"]

print("\nPrimary samples:", len(primary_samples))
print("Recurrent samples:", len(recurrent_samples))

# 4. Extract raw BSJ counts
selected_samples = primary_samples + recurrent_samples

counts = df[selected_samples].apply(
    pd.to_numeric, errors="coerce"
).fillna(0)

# 5. Filter low-support circRNAs
# Retain junctions with at least 2 reads
# in at least 2 samples
keep = (counts >= 2).sum(axis=1) >= 2

filtered = df.loc[keep].copy()
filtered_counts = counts.loc[keep].copy()

print("\nCircRNAs before filtering:", len(df))
print("CircRNAs after filtering:", len(filtered))

# 6. Calculate group mean counts
filtered["primary_mean_BSJ"] = (
    filtered_counts[primary_samples].mean(axis=1)
)

filtered["recurrent_mean_BSJ"] = (
    filtered_counts[recurrent_samples].mean(axis=1)
)

# 7. Calculate exploratory log2 fold change
filtered["log2FC_recurrent_vs_primary"] = np.log2(
    (filtered["recurrent_mean_BSJ"] + 0.5) /
    (filtered["primary_mean_BSJ"] + 0.5)
)

# 8. Sort candidate junctions
filtered = filtered.sort_values(
    "log2FC_recurrent_vs_primary",
    ascending=False
)

# 9. Save results
output = RESULTS / "primary_vs_recurrent_exploratory.csv"
filtered.to_csv(output, index=False)

# 10. Display top candidates
print("\nTop 15 exploratory candidates:")
print(
    filtered[
        [
            "circRNA_id",
            "gene_id",
            "primary_mean_BSJ",
            "recurrent_mean_BSJ",
            "log2FC_recurrent_vs_primary"
        ]
    ].head(15).to_string(index=False)
)

# 11. Plot top 20 candidates
top = filtered.head(20).sort_values(
    "log2FC_recurrent_vs_primary"
)

plt.figure(figsize=(10, 8))

plt.barh(
    top["circRNA_id"],
    top["log2FC_recurrent_vs_primary"]
)

plt.xlabel("log2 fold change (recurrent vs primary)")
plt.ylabel("circRNA junction")
plt.title("Exploratory GBM circRNA comparison")

plt.tight_layout()

plot_file = RESULTS / "primary_vs_recurrent_candidates.png"
plt.savefig(plot_file, dpi=300)
plt.close()

print("\nSaved:")
print(output)
print(plot_file)

print("\nExploratory comparison completed.")
