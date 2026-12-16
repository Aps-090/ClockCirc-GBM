from pathlib import Path
import pandas as pd
import streamlit as st

# 1. Paths

ROOT = Path(__file__).resolve().parents[2]

CANDIDATE_FILE = (
    ROOT / "Reports" / "results" /
    "all_candidate_consistency_results.csv"
)

st.set_page_config(
    page_title="Clock Gene Explorer",
    page_icon="⏰",
    layout="wide"
)

# 2. Heading

st.title("⏰ Circadian Clock Gene Explorer")

st.write(
    "Explore whether recurrent GBM circRNA candidates "
    "have host-gene annotations involving core clock genes."
)

st.info(
    "A matching host-gene annotation is not proof that "
    "a circRNA is controlled by the circadian clock."
)

# 3. Clock gene information

clock_genes = {
    "BMAL1 (ARNTL)": "ARNTL",
    "CLOCK": "CLOCK",
    "PER2": "PER2"
}

selected_label = st.selectbox(
    "Select a circadian clock gene",
    list(clock_genes.keys())
)

selected_gene = clock_genes[selected_label]

st.subheader(selected_label)

descriptions = {
    "ARNTL": (
        "BMAL1 is a core transcriptional activator "
        "of the molecular circadian clock."
    ),
    "CLOCK": (
        "CLOCK partners with BMAL1 to regulate "
        "clock-controlled gene transcription."
    ),
    "PER2": (
        "PER2 participates in the negative feedback "
        "arm of the circadian clock."
    )
}

st.write(descriptions[selected_gene])

# 4. Load candidate data

if not CANDIDATE_FILE.exists():
    st.error("Candidate results file not found.")
    st.stop()

df = pd.read_csv(CANDIDATE_FILE)

if "gene_id" not in df.columns:
    st.error("The candidate file has no gene_id column.")
    st.stop()

# 5. Host-gene annotation screen

st.divider()

st.subheader("Host-gene annotation screen")

st.write(
    "The current dataset uses Ensembl gene identifiers. "
    "A gene-symbol mapping file is required to identify "
    "which candidates belong to ARNTL, CLOCK or PER2."
)

mapping_file = st.file_uploader(
    "Upload an Ensembl-to-gene-symbol mapping CSV",
    type=["csv"]
)

if mapping_file is not None:

    mapping = pd.read_csv(
        mapping_file,
        encoding="utf-8-sig",
        skipinitialspace=True
    )

    # Clean column names
    mapping.columns = (
        mapping.columns
        .str.replace("\ufeff", "", regex=False)
        .str.strip()
    )

    st.write("Detected mapping columns:", mapping.columns.tolist())
    required = ["gene_id", "gene_symbol"]
    missing = [
        col for col in required
        if col not in mapping.columns
    ]

    if missing:
        st.error(
            f"Mapping file is missing columns: {missing}"
        )
        st.stop()

    mapping["gene_id"] = (
    mapping["gene_id"]
    .astype(str)
    .str.strip()
    .str.split(".")
    .str[0]
)

    mapping["gene_symbol"] = (
        mapping["gene_symbol"]
        .astype(str)
        .str.upper()
    )

    df["gene_id_base"] = (
        df["gene_id"]
        .fillna("")
        .astype(str)
        .str.split(".")
        .str[0]
        .str.split(",")
    )

    df = df.explode("gene_id_base")

    mapping = mapping.drop_duplicates("gene_id")

    df = df.merge(
        mapping,
        left_on="gene_id_base",
        right_on="gene_id",
        how="left",
        suffixes=("", "_mapping")
    )

    # COMBINED CLOCK GENE SUMMARY

    st.divider()
    st.header("Combined Circadian Clock Gene Summary")

    st.write(
        "Overview of recurrent GBM circRNA candidates "
        "annotated to the three core clock genes."
    )

    clock_symbols = ["ARNTL", "CLOCK", "PER2"]

    clock_summary = (
        df[df["gene_symbol"].isin(clock_symbols)]
        .groupby("gene_symbol")
        .agg(
            candidate_count=("circRNA_id", "nunique"),
            mean_recurrent_BSJ=("recurrent_mean_BSJ", "mean"),
            mean_log2FC=("log2FC_recurrent_vs_primary", "mean")
        )
        .reindex(clock_symbols, fill_value=0)
        .reset_index()
    )

    clock_summary["gene_symbol"] = (
        clock_summary["gene_symbol"].replace({
            "ARNTL": "BMAL1 (ARNTL)",
            "CLOCK": "CLOCK",
            "PER2": "PER2"
        })
    )

    col1, col2, col3 = st.columns(3)

    for col, (_, row) in zip(
        [col1, col2, col3],
        clock_summary.iterrows()
    ):
        with col:
            st.metric(
                label=row["gene_symbol"],
                value=int(row["candidate_count"])
            )

    st.subheader("Clock gene candidate table")

    st.dataframe(
        clock_summary,
        use_container_width=True,
        hide_index=True
    )

    st.caption(
        "These are exploratory host-gene annotations. "
        "They do not establish direct circadian regulation."
    )

    matches = df[
        df["gene_symbol"].str.upper()
        == selected_gene
    ].copy()

    st.metric(
        f"Candidates annotated to {selected_gene}",
        len(matches)
    )

    if not matches.empty:

        st.dataframe(
            matches[
                [
                    "circRNA_id",
                    "gene_id_base",
                    "gene_symbol",
                    "recurrent_mean_BSJ",
                    "log2FC_recurrent_vs_primary"
                ]
            ],
            use_container_width=True,
            hide_index=True
        )

        st.download_button(
            "Download matching candidates",
            matches.to_csv(index=False).encode("utf-8"),
            file_name=f"{selected_gene}_circRNA_candidates.csv",
            mime="text/csv"
        )

    else:
        st.warning(
            "No matching host-gene annotations were found "
            "for this clock gene in the uploaded mapping."
        )

else:
    st.warning(
        "Upload a gene mapping file to perform the "
        "host-gene annotation screen."
    )

# 6. Evidence interpretation

st.divider()

st.subheader("Evidence interpretation")

st.markdown(
    """
    **Evidence levels**

    - Host-gene match: the circRNA is annotated to a clock gene.
    - Expression association: circRNA abundance correlates
      with clock-gene expression in matched samples.
    - Direct clock regulation: perturbation of clock genes
      changes circRNA production, ideally supported by rescue.

    The current page supports only the first level when a
    valid gene mapping file is supplied.
    """
)

st.caption(
    "ClockCirc-GBM | Clock Gene Explorer | Version 0.1"
)
