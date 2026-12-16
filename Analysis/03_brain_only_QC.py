from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# 1. Locate project folders
ROOT = Path(__file__).resolve().parents[1]

RESULTS = ROOT / "Reports" / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

# 2. Load the correct QC file
qc_file = RESULTS / "sample_level_QC.csv"
qc = pd.read_csv(qc_file)

# 3. Select brain samples only
brain_groups = [
    "healthy_brain",
    "primary_GBM",
    "recurrent_GBM"
]

brain_qc = qc[
    qc["group"].isin(brain_groups)
].copy()

# 4. Save filtered data
brain_qc.to_csv(
    RESULTS / "brain_only_QC.csv",
    index=False
)

# 5. Display sample information
print("\nBRAIN-ONLY QC REPORT")
print("=" * 45)

print("\nSamples per group:")
print(brain_qc["group"].value_counts())

print("\nDetected junction summary:")
print(
    brain_qc.groupby("group")["detected_junctions"]
    .describe()
)

# 6. Create graph
plt.figure(figsize=(12, 6))

for group in brain_groups:
    subset = brain_qc[
        brain_qc["group"] == group
    ]

    plt.scatter(
        subset["sample_id"],
        subset["detected_junctions"],
        label=group,
        s=60
    )

plt.xticks(rotation=90)
plt.ylabel("Detected circRNA junctions")
plt.xlabel("Sample")
plt.title("GSE196695: Brain-only sample QC")
plt.legend()
plt.tight_layout()

# 7. Save graph
plt.savefig(
    RESULTS / "brain_only_QC.png",
    dpi=300
)

plt.close()

print("\nSaved files:")
print(RESULTS / "brain_only_QC.csv")
print(RESULTS / "brain_only_QC.png")

print("\nBrain-only QC completed successfully!")
