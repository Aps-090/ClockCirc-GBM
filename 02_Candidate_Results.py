from pathlib import Path

import pandas as pd
import streamlit as st

# 1. Project paths

ROOT = Path(__file__).resolve().parents[2]

RESULTS = ROOT / "Reports" / "results"

CANDIDATE_FILE = RESULTS / "consistent_recurrent_candidates.csv"

# Fallback: check the main repository folder
if not CANDIDATE_FILE.exists():
    CANDIDATE_FILE = ROOT / "consistent_recurrent_candidates.csv"

st.write("Project root:", ROOT)
st.write("Candidate file path:", CANDIDATE_FILE)
st.write("Candidate file exists:", CANDIDATE_FILE.exists())


# 2. Page heading


st.title("🧬 Candidate Results Explorer")

st.write(
    "Explore circRNA candidates identified from "
    "the GSE196695 primary and recurrent GBM samples."
)

st.info(
    "These are exploratory computational candidates. "
    "They are not confirmed biomarkers or statistically "
    "validated findings."
)

# 3. Load candidate data

if not CANDIDATE_FILE.exists():
    st.error(
        "Candidate results file not found. "
        "Please run Analysis/05_candidate_consistency.py first."
    )
    st.stop()

df = pd.read_csv(CANDIDATE_FILE)

# Add clock-gene annotations
clock_gene_map = {
    "ENSG00000133794": "ARNTL (BMAL1)",
    "ENSG00000134852": "CLOCK",
    "ENSG00000132326": "PER2"
}

df["gene_id_base"] = (
    df["gene_id"]
    .astype(str)
    .str.extract(r"(ENSG\d+)")[0]
)

df["clock_gene"] = (
    df["gene_id_base"]
    .map(clock_gene_map)
    .fillna("Other genes")
)

# Classify recurrent detection evidence
df["evidence_class"] = df["recurrent_detected_samples"].apply(
    lambda x:
        "Not detected" if x == 0
        else "Detected in 1 sample" if x == 1
        else "Detected in 2+ samples"
)

if df.empty:
    st.warning("No candidates are available.")
    st.stop()

# 4. Summary metrics


col1, col2, col3 = st.columns(3)

with col1:
    st.metric("Shortlisted circRNAs", f"{len(df):,}")

with col2:
    detected_all = (
        df["recurrent_detected_samples"] == 3
    ).sum()

    st.metric("Detected in all 3 recurrent samples", f"{detected_all:,}")

with col3:
    st.metric(
        "Detected in 2 or more recurrent samples",
        f"{len(df):,}"
    )

st.divider()

# 5. Filters


st.subheader("Filter candidates")

col1, col2, col3 = st.columns(3)

with col1:
    min_detection = st.selectbox(
        "Minimum recurrent samples detected",
        options=[1, 2, 3],
        index=0
    )

with col2:
    min_fold_change = st.slider(
        "Minimum log2 fold change",
        min_value=0.0,
        max_value=6.0,
        value=1.0,
        step=0.25
    )

with col3:
    search_text = st.text_input(
        "Search circRNA ID or gene ID"
    )

filtered = df.copy()

filtered = filtered[
    (filtered["recurrent_detected_samples"] >= min_detection) &
    (filtered["log2FC_recurrent_vs_primary"] >= min_fold_change)
]

if search_text:
    mask = (
        filtered["circRNA_id"].astype(str).str.contains(
            search_text, case=False, na=False
        ) |
        filtered["gene_id"].astype(str).str.contains(
            search_text, case=False, na=False
        )
    )

    filtered = filtered[mask]

    # Clock-gene filter
clock_options = [
    "All genes",
    "ARNTL (BMAL1)",
    "CLOCK",
    "PER2",
    "Other genes"
]

selected_clock = st.selectbox(
    "Filter by clock gene",
    options=clock_options
)

if selected_clock != "All genes":
    filtered = filtered[
        filtered["clock_gene"] == selected_clock
    ]

filtered = filtered.sort_values(
    "log2FC_recurrent_vs_primary",
    ascending=False
)

st.write(f"**Candidates matching filters: {len(filtered):,}**")

# 6. Candidate table


st.subheader("Candidate circRNA records")

display_columns = [
    "circRNA_id",
    "gene_id",
    "clock_gene",
    "evidence_class",
    "primary_mean_BSJ",
    "recurrent_mean_BSJ",
    "primary_detected_samples",
    "recurrent_detected_samples",
    "log2FC_recurrent_vs_primary"
]

st.dataframe(
    filtered[display_columns],
    use_container_width=True,
    hide_index=True
)

# Individual circRNA evidence profile

st.divider()
st.subheader("Individual circRNA evidence profile")

if not filtered.empty:

    selected_circ = st.selectbox(
        "Select a circRNA to inspect",
        filtered["circRNA_id"].tolist()
    )

    selected_row = filtered[
        filtered["circRNA_id"] == selected_circ
    ].iloc[0]

    st.markdown(f"### {selected_circ}")

    st.subheader("Primary vs recurrent expression")

    expression_data = pd.DataFrame({
        "GBM group": ["Primary", "Recurrent"],
        "Mean BSJ reads": [
            selected_row["primary_mean_BSJ"],
            selected_row["recurrent_mean_BSJ"]
        ]
    })

    st.bar_chart(
        expression_data.set_index("GBM group")
    )
    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Primary mean BSJ reads",
        round(selected_row["primary_mean_BSJ"], 3)
    )

    col2.metric(
        "Recurrent mean BSJ reads",
        round(selected_row["recurrent_mean_BSJ"], 3)
    )

    col3.metric(
        "Log2 fold change",
        round(selected_row["log2FC_recurrent_vs_primary"], 3)
    )

    st.write("**Host gene:**", selected_row["gene_id"])
    st.write("**Clock gene:**", selected_row["clock_gene"])
    st.write("**Evidence:**", selected_row["evidence_class"])

    st.write(
        "**Primary samples detected:**",
        int(selected_row["primary_detected_samples"])
    )

    st.write(
        "**Recurrent samples detected:**",
        int(selected_row["recurrent_detected_samples"])
    )

    st.info(
        "Interpretation: This is an exploratory circRNA candidate. "
        "Host-gene annotation does not prove direct circadian regulation."
    )



    st.divider()


    
    st.subheader("Automatic biological interpretation")
    
    primary = float(selected_row["primary_mean_BSJ"])
    recurrent = float(selected_row["recurrent_mean_BSJ"])
    log2fc = float(selected_row["log2FC_recurrent_vs_primary"])
    
    if recurrent > primary:
        st.success(
            "Higher average BSJ read counts in recurrent GBM."
        )
    elif recurrent < primary:
        st.warning(
            "Lower average BSJ read counts in recurrent GBM."
        )
    else:
        st.info("Equal average BSJ read counts in both groups.")
    
    st.write(f"Exploratory log2 fold change: {log2fc:.3f}")
    

    
    st.caption(
        "Descriptive comparison only; this does not establish "
        "statistical significance or direct circadian regulation."
    )


else:
    st.warning("No candidates match the current filters.")

    


# 6A. Download filtered candidate results

st.subheader("Download candidate results")

export_df = filtered[display_columns].copy()

col1, col2 = st.columns(2)

with col1:
    csv_data = export_df.to_csv(index=False).encode("utf-8")
    st.download_button(
        label="Download filtered results (CSV)",
        data=csv_data,
        file_name="ClockCirc_GBM_filtered_candidates.csv",
        mime="text/csv"
    )

with col2:
    import io

    excel_buffer = io.BytesIO()
    with pd.ExcelWriter(excel_buffer, engine="openpyxl") as writer:
        export_df.to_excel(
            writer,
            index=False,
            sheet_name="Candidates"
        )

    st.download_button(
        label="Download filtered results (Excel)",
        data=excel_buffer.getvalue(),
        file_name="ClockCirc_GBM_filtered_candidates.xlsx",
        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
    )

# 7. Top candidate graph


st.subheader("Leading recurrent GBM candidates")

top_n = st.slider(
    "Number of candidates to display",
    min_value=5,
    max_value=30,
    value=15
)

top = filtered.head(top_n).copy()

if not top.empty:
    chart_data = top.set_index("circRNA_id")[
        ["primary_mean_BSJ", "recurrent_mean_BSJ"]
    ]

    st.bar_chart(chart_data)
else:
    st.warning("No candidates match the selected filters.")

# 8. Download results

st.subheader("Export results")

csv_data = filtered.to_csv(index=False).encode("utf-8")

st.download_button(
    label="Download filtered candidates CSV",
    data=csv_data,
    file_name="ClockCirc_GBM_filtered_candidates.csv",
    mime="text/csv"
)

# 9. Candidate interpretation

st.divider()

st.subheader("How to interpret these results")

st.markdown(
    """
    - **Primary mean BSJ:** Average back-splice junction reads
      across the 26 primary GBM samples.
    - **Recurrent mean BSJ:** Average back-splice junction reads
      across the 3 recurrent GBM samples.
    - **Detection:** Number of samples in which the junction
      has at least one supporting read.
    - **Log2 fold change:** Exploratory difference between
      recurrent and primary mean BSJ counts.

    These comparisons are not adjusted for sequencing depth
    and are not a substitute for formal differential-expression
    testing.
    """
)

st.caption(
    "ClockCirc-GBM | Candidate Results Explorer | Version 0.2"
)
