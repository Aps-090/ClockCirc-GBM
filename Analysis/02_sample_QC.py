import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Project folders
PROJECT_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = PROJECT_DIR / "Data" / "processed"
REPORT_DIR = PROJECT_DIR / "Reports" / "results"

REPORT_DIR.mkdir(parents=True, exist_ok=True)

# Load the count matrix and metadata
matrix = pd.read_csv(
    DATA_DIR / "circRNA_BSJ_count_matrix.csv"
)

metadata = pd.read_csv(
    PROJECT_DIR / "Data" / "metadata"
    / "GSE196695_sample_metadata.csv"
)

# Identify sample columns
annotation_columns = [
    "circRNA_id",
    "chr",
    "start",
    "end",
    "strand",
    "gene_id",
    "circRNA_type"
]

sample_columns = [
    col for col in matrix.columns
    if col not in annotation_columns
]

# Calculate sample-level statistics
qc = []

for sample in sample_columns:

    counts = pd.to_numeric(
        matrix[sample],
        errors="coerce"
    )

    sample_info = metadata[
        metadata["sample_id"] == sample
    ]

    if sample_info.empty:
        raise ValueError(
            f"Missing metadata for {sample}"
        )

    qc.append({
        "sample_id": sample,
        "group": sample_info.iloc[0]["group"],
        "detected_junctions": int(
            (counts > 0).sum()
        ),
        "total_BSJ_reads": int(counts.sum()),
        "mean_BSJ_reads": float(counts.mean()),
        "zero_count_junctions": int(
            (counts == 0).sum()
        )
    })

qc_df = pd.DataFrame(qc)

# Save QC report
output_file = REPORT_DIR / "sample_level_QC.csv"

qc_df.to_csv(output_file, index=False)

print("\nSAMPLE-LEVEL QC REPORT")
print("=" * 60)

print(qc_df.to_string(index=False))

print("\nSummary by group:")

print(
    qc_df.groupby("group")[
        ["detected_junctions", "total_BSJ_reads"]
    ].agg(["mean", "median", "min", "max"]).to_string()
)

# Plot detected junctions per sample
plt.figure(figsize=(14, 6))

plt.bar(
    qc_df["sample_id"],
    qc_df["detected_junctions"]
)

plt.xticks(rotation=90)
plt.ylabel("Number of detected circRNA junctions")
plt.xlabel("Sample")
plt.title("GSE196695: Detected circRNA junctions per sample")

plt.tight_layout()

plot_file = REPORT_DIR / "detected_junctions_per_sample.png"

plt.savefig(plot_file, dpi=300)
plt.close()

print("\nSaved files:")
print(output_file)
print(plot_file)

print("\nInitial sample-level QC completed.")
