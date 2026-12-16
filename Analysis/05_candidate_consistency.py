from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# 1. Locate project folders

ROOT = Path(__file__).resolve().parents[1]

DATA_FILE = ROOT / "Data" / "processed" / "circRNA_BSJ_count_matrix.csv"
RESULTS = ROOT / "Reports" / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

print("\nClockCirc-GBM: Candidate consistency analysis")
print("=" * 55)

# 2. Load the count matrix

df = pd.read_csv(DATA_FILE)

print("Original matrix shape:", df.shape)

# Sample columns
primary_samples = [
    col for col in df.columns if col.startswith("P")
    and col[1:].isdigit()
]

recurrent_samples = ["R1", "R2", "R3"]

missing = [
    col for col in recurrent_samples + primary_samples
    if col not in df.columns
]

if missing:
    raise ValueError(f"Missing expected sample columns: {missing}")

print("Primary samples:", len(primary_samples))
print("Recurrent samples:", len(recurrent_samples))

# 3. Calculate detection across samples

df["primary_mean_BSJ"] = df[primary_samples].mean(axis=1)
df["recurrent_mean_BSJ"] = df[recurrent_samples].mean(axis=1)

df["primary_detected_samples"] = (
    df[primary_samples] > 0
).sum(axis=1)

df["recurrent_detected_samples"] = (
    df[recurrent_samples] > 0
).sum(axis=1)

df["primary_detection_percent"] = (
    df["primary_detected_samples"] / len(primary_samples) * 100
)

df["recurrent_detection_percent"] = (
    df["recurrent_detected_samples"] / len(recurrent_samples) * 100
)

# 4. Calculate exploratory fold change

pseudocount = 0.5

df["log2FC_recurrent_vs_primary"] = np.log2(
    (df["recurrent_mean_BSJ"] + pseudocount) /
    (df["primary_mean_BSJ"] + pseudocount)
)

# 5. Select consistent recurrent candidates
# Detected in at least 2 of 3 recurrent samples
# and at least 2 times the mean primary expression.

candidates = df[
    (df["recurrent_detected_samples"] >= 2) &
    (df["recurrent_mean_BSJ"] >=
     2 * (df["primary_mean_BSJ"] + pseudocount))
].copy()

candidates = candidates.sort_values(
    by=[
        "recurrent_detected_samples",
        "log2FC_recurrent_vs_primary"
    ],
    ascending=[False, False]
)

# 6. Save candidate results

columns = [
    "circRNA_id",
    "chr",
    "start",
    "end",
    "strand",
    "gene_id",
    "primary_mean_BSJ",
    "recurrent_mean_BSJ",
    "primary_detected_samples",
    "recurrent_detected_samples",
    "primary_detection_percent",
    "recurrent_detection_percent",
    "log2FC_recurrent_vs_primary"
]

candidate_file = RESULTS / "consistent_recurrent_candidates.csv"

candidates[columns].to_csv(candidate_file, index=False)

# Save complete results too
all_file = RESULTS / "all_candidate_consistency_results.csv"

df[columns].to_csv(all_file, index=False)

# 7. Create a graph of the top candidates

top = candidates.head(15).copy()

if len(top) > 0:
    top = top.sort_values("recurrent_mean_BSJ")

    plt.figure(figsize=(11, 7))

    plt.barh(
        top["circRNA_id"],
        top["recurrent_mean_BSJ"]
    )

    plt.xlabel("Mean BSJ reads in recurrent GBM")
    plt.ylabel("circRNA junction")
    plt.title("Consistent recurrent GBM circRNA candidates")

    plt.tight_layout()

    plot_file = RESULTS / "consistent_recurrent_candidates.png"

    plt.savefig(plot_file, dpi=300)
    plt.close()

else:
    plot_file = None


# 8. Print summary

print("\nANALYSIS SUMMARY")
print("=" * 55)

print("Total circRNA junctions:", len(df))
print("Consistent recurrent candidates:", len(candidates))

print("\nCandidates by recurrent detection:")
print(
    candidates["recurrent_detected_samples"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nTop 15 candidates:")
print(
    candidates[columns]
    .head(15)
    .to_string(index=False)
)

print("\nSaved files:")
print(candidate_file)
print(all_file)

if plot_file:
    print(plot_file)

print("\nCandidate consistency analysis completed.")
print(
    "IMPORTANT: Exploratory results only. "
    "Only 3 recurrent samples are available."
)
