# ClockCirc - GBM
# Step 1: Process GSE196695 Circular RNA Data

import re
import tarfile
from pathlib import Path
from collections import Counter

import pandas as pd

# 1. project Paths

PROJECT_DIR = Path(__file__).resolve().parent.parent

ARCHIVE_PATH = (
    PROJECT_DIR / "Data" / "raw" / "GSE196695_RAW (1).tar"
)

OUTPUT_DIR = PROJECT_DIR / "Data" / "processed"
METADATA_DIR = PROJECT_DIR / "Data" / "metadata"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
METADATA_DIR.mkdir(parents=True, exist_ok=True)

# 2. Expected data columns

EXPECTED_COLUMNS = [
    "circRNA_ID",
    "chr",
    "circRNA_start",
    "circRNA_end",
    "#junction_reads",
    "SM_MS_SMS",
    "#non_junction_reads",
    "junction_reads_ratio",
    "circRNA_type",
    "gene_id",
    "strand",
    "junction_reads_ID"
]

# 3. Identify sample groups

def identify_sample(sample_id):

    if sample_id.startswith("hb"):
        group = "healthy_brain"

    elif re.fullmatch(r"P\d+", sample_id):
        group = "primary_GBM"

    elif re.fullmatch(r"R\d+", sample_id):
        group = "recurrent_GBM"

    elif sample_id.startswith("blood_H"):
        group = "healthy_blood"

    elif sample_id.startswith("blood_P"):
        group = "GBM_blood"

    else:
        group = "unknown"

    return group

# 4. Check the archive

if not ARCHIVE_PATH.exists():
    raise FileNotFoundError(
        f"Archive not found: {ARCHIVE_PATH}"
    )

print("\nClockCirc-GBM: GSE196695 processing")
print("=" * 55)

all_records = []
metadata_records = []
qc_records = []

with tarfile.open(ARCHIVE_PATH, mode="r:") as archive:

    members = [
        member for member in archive.getmembers()
        if member.isfile()
        and member.name.endswith("_circ.txt.gz")
    ]

    print(f"circRNA files found: {len(members)}")

    if len(members) != 54:
        raise ValueError(
            f"Expected 54 circRNA files, found {len(members)}. "
            "Please inspect the archive before continuing."
        )

    # 5. Process each sample

    for member in sorted(members, key=lambda member: member.name):

        filename = Path(member.name).name

        match = re.match(
            r"GSM(\d+)_(.+)_circ\.txt\.gz$",
            filename
        )

        if not match:
            raise ValueError(
                f"Unexpected sample filename: {filename}"
            )

        geo_accession = "GSM" + match.group(1)
        sample_id = match.group(2)
        group = identify_sample(sample_id)

        print(f"Processing {sample_id} ({group})")

        compressed_file = archive.extractfile(member)

        if compressed_file is None:
            raise ValueError(
                f"Could not read archive member: {filename}"
            )

        try:
            with compressed_file:
                df = pd.read_csv(
                    compressed_file,
                    sep="\t",
                    compression="gzip",
                    dtype={
                        "circRNA_ID": "string",
                        "chr": "string",
                        "SM_MS_SMS": "string",
                        "circRNA_type": "string",
                        "gene_id": "string",
                        "strand": "string",
                        "junction_reads_ID": "string"
                    },
                    on_bad_lines="error"
                )

        except Exception as error:
            raise RuntimeError(
                f"Failed to read {filename}: {error}"
            ) from error

        # 6. Validate column structure

        if list(df.columns) != EXPECTED_COLUMNS:
            raise ValueError(
                f"Unexpected columns in {filename}.\n"
                f"Found: {list(df.columns)}"
            )

        original_rows = len(df)

        # 7. Convert numeric fields

        numeric_columns = [
            "circRNA_start",
            "circRNA_end",
            "#junction_reads",
            "#non_junction_reads",
            "junction_reads_ratio"
        ]

        for column in numeric_columns:
            df[column] = pd.to_numeric(
                df[column],
                errors="coerce"
            )

        required_columns = [
            "circRNA_ID",
            "chr",
            "circRNA_start",
            "circRNA_end",
            "#junction_reads",
            "strand"
        ]

        invalid_rows = (
            df[required_columns].isna().any(axis=1)
        )

        invalid_rows |= (
            (df["circRNA_start"] < 0)
            | (df["circRNA_end"] < df["circRNA_start"])
            | (df["#junction_reads"] < 0)
        )

        invalid_count = int(invalid_rows.sum())

        if invalid_count > 0:
            raise ValueError(
                f"{filename} contains {invalid_count} "
                "invalid required records. "
                "No records have been silently discarded."
            )

        if not df["strand"].isin(["+", "-"]).all():
            raise ValueError(
                f"Unexpected strand values in {filename}"
            )

        # 8. Add sample information

        df["sample_id"] = sample_id
        df["geo_accession"] = geo_accession
        df["group"] = group

        df = df.rename(
            columns={
                "circRNA_start": "start",
                "circRNA_end": "end",
                "#junction_reads": "bsj_count",
                "#non_junction_reads": "non_bsj_count"
            }
        )

        # Clean gene identifier whitespace and trailing commas
        df["gene_id"] = (
            df["gene_id"]
            .fillna("unknown")
            .astype(str)
            .str.strip()
            .str.rstrip(",")
        )

        # 9. Record QC information

        duplicate_count = int(
            df.duplicated(
                subset=[
                    "chr", "start", "end", "strand"
                ]
            ).sum()
        )

        qc_records.append({
            "sample_id": sample_id,
            "geo_accession": geo_accession,
            "group": group,
            "original_records": original_rows,
            "duplicate_junction_records": duplicate_count,
            "invalid_records": invalid_count
        })

        # 10. Save sample-level records in memory

        all_records.append(df)

        metadata_records.append({
            "sample_id": sample_id,
            "geo_accession": geo_accession,
            "group": group,
            "source_file": filename
        })

#11. Combine all sample records

print("\nCombining sample records...")

combined = pd.concat(
    all_records,
    ignore_index=True
)

# Use genomic junction identity, not host gene alone
junction_key = [
    "chr",
    "start",
    "end",
    "strand"
]

#12. Building the sample-level BSJ count matrix

count_matrix = combined.pivot_table(
    index=junction_key,
    columns="sample_id",
    values="bsj_count",
    aggfunc="sum",
    fill_value=0
)

count_matrix = count_matrix.reset_index()

count_matrix.columns.name = None

#13. Create a gene annotation table

gene_annotations = (
    combined[
        junction_key + ["gene_id", "circRNA_type"]
    ]
    .groupby(junction_key, as_index=False)
    .agg({
        "gene_id": lambda x: Counter(
            value for value in x
            if value not in ["n/a", "unknown", ""]
        ).most_common(1)[0][0]
        if any(
            value not in ["n/a", "unknown", ""]
            for value in x
        ) else "unknown",
        "circRNA_type": lambda x: x.mode().iloc[0]
        if not x.mode().empty else "unknown"
    })
)

count_matrix = count_matrix.merge(
    gene_annotations,
    on=junction_key,
    how="left"
)

# Add a stable coordinate-based identifier
count_matrix.insert(
    0,
    "circRNA_id",
    count_matrix["chr"].astype(str)
    + ":"
    + count_matrix["start"].astype(str)
    + "|"
    + count_matrix["end"].astype(str)
    + ":"
    + count_matrix["strand"].astype(str)
)

#14. Create sample metadata

sample_metadata = pd.DataFrame(metadata_records)

qc_summary = pd.DataFrame(qc_records)

# 15. SAVE OUTPUT FILES

long_output = OUTPUT_DIR / "circRNA_per_sample_long.csv"

matrix_output = OUTPUT_DIR / "circRNA_BSJ_count_matrix.csv"

metadata_output = METADATA_DIR / "GSE196695_sample_metadata.csv"

qc_output = OUTPUT_DIR / "GSE196695_QC_summary.csv"

combined.to_csv(long_output, index=False)

count_matrix.to_csv(matrix_output, index=False)

sample_metadata.to_csv(metadata_output, index=False)

qc_summary.to_csv(qc_output, index=False)

#16. Print processing summary

print("\n" + "=" * 55)
print("PROCESSING COMPLETED")
print("=" * 55)

print(f"Samples processed: {len(sample_metadata)}")

print(f"Total sample-level records: {len(combined)}")

print(
    "Unique genomic circRNA junctions:",
    len(count_matrix)
)

print("\nSamples by group:")

print(
    sample_metadata["group"].value_counts().to_string()
)

print("\nOutput files:")

print(long_output)
print(matrix_output)
print(metadata_output)
print(qc_output)

print("\nPlease inspect the QC summary before downstream analysis.")
