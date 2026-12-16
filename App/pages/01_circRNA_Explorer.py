#ClockCirc - GBM
# Module 1: circRNA explorer
#version 0.1

# 1. Import Libraries

import streamlit as st
import pandas as pd

# 2. Page configuration

st.set_page_config(
    page_title="circRNA Explorer | ClockCirc-GBM",
    page_icon="🧬",
    layout="wide"
)

# 3. Page title

st.title("🧬 circRNA Explorer")

st.subheader(
    "Explore and inspect circular RNA candidates in glioblastoma"
)

st.write(
    """
    This module allows researchers to search for circRNAs,
    inspect their genomic coordinates and examine supporting
    back-splice junction (BSJ) read counts.
    
    Only validated research data should be interpreted
    as biological findings.
    """
)

st.divider()

# 4. Explain the scientific data

with st.expander("What information does this module use?"):
    st.markdown(
        """
        **circRNA identifier:** Unique name or identifier
        for a detected circular RNA.

        **Host gene:** Gene from which the circRNA originates.

        **Chromosome:** Genomic chromosome containing the circRNA.

        **Start and end:** Genomic coordinates of the circRNA.

        **Strand:** Genomic orientation (+ or -).

        **Sample ID:** Individual biological sample.

        **BSJ count:** Number of sequencing reads supporting
        the back-splice junction.
        """
    )

# data upload

st.header("Upload circRNA data")

st.info(
    """
    No research dataset has been imported yet.

    Upload a CSV file using the standard ClockCirc-GBM
    data format when the GSE196695 files have been inspected
    and converted.
    """
)

uploaded_file = st.file_uploader(
    "Upload a circRNA CSV file",
    type=["csv"],
    help="Upload a prepared circRNA table."
)


# 6. DEFINE REQUIRED COLUMNS

required_columns = [
    "circRNA_id",
    "host_gene",
    "chromosome",
    "start",
    "end",
    "strand",
    "sample_id",
    "bsj_count"
]

# 7. Process uploaded data

if uploaded_file is not None:

    try:
        df = pd.read_csv(uploaded_file)

        # Check required columns
        missing_columns = [
            column
            for column in required_columns
            if column not in df.columns
        ]

        if missing_columns:
            st.error(
                "Missing columns: "
                + ", ".join(missing_columns)
            )

        elif df.empty:
            st.warning("The uploaded CSV contains no data rows.")

        else:
            # Convert numeric columns
            for column in ["start", "end", "bsj_count"]:
                df[column] = pd.to_numeric(
                    df[column], errors="coerce"
                )

            # Check missing or invalid values
            required_data = [
                "circRNA_id",
                "host_gene",
                "chromosome",
                "start",
                "end",
                "strand",
                "sample_id",
                "bsj_count"
            ]

            invalid_rows = df[required_data].isna().any(axis=1)

            if invalid_rows.any():
                st.error(
                    f"{invalid_rows.sum()} rows contain "
                    "missing or invalid values."
                )

            elif (
                (df["start"] < 0).any()
                or (df["end"] < df["start"]).any()
                or (df["bsj_count"] < 0).any()
            ):
                st.error(
                    "Invalid coordinates or BSJ counts detected."
                )

            elif not df["strand"].isin(["+", "-"]).all():
                st.error("Strand values must be '+' or '-'.")

            else:
                st.success("Basic data validation passed.")

                # 8. DATASET SUMMARY
                st.header("Dataset Summary")

                col1, col2, col3 = st.columns(3)

                col1.metric("CircRNA records", len(df))
                col2.metric(
                    "Unique circRNAs",
                    df["circRNA_id"].nunique()
                )
                col3.metric(
                    "Unique samples",
                    df["sample_id"].nunique()
                )

                st.divider()

                # 9. SEARCH AND FILTER
                st.header("Search circRNA candidates")

                search_term = st.text_input(
                    "Search by circRNA ID or host gene",
                    placeholder="Enter an identifier or gene name"
                )

                filtered_df = df.copy()

                if search_term:
                    matches = (
                        filtered_df["circRNA_id"]
                        .astype(str)
                        .str.contains(
                            search_term,
                            case=False,
                            na=False
                        )
                        |
                        filtered_df["host_gene"]
                        .astype(str)
                        .str.contains(
                            search_term,
                            case=False,
                            na=False
                        )
                    )

                    filtered_df = filtered_df[matches]

                genes = sorted(
                    filtered_df["host_gene"]
                    .astype(str)
                    .unique()
                )

                selected_gene = st.selectbox(
                    "Filter by host gene",
                    ["All genes"] + genes
                )

                if selected_gene != "All genes":
                    filtered_df = filtered_df[
                        filtered_df["host_gene"] == selected_gene
                    ]

                # 10. DISPLAY RECORDS
                st.subheader("CircRNA Records")

                st.dataframe(
                    filtered_df,
                    use_container_width=True,
                    hide_index=True
                )

                # 11. INSPECT INDIVIDUAL CIRC RNA
                st.divider()
                st.header("Inspect an individual circRNA")

                candidate_ids = sorted(
                    filtered_df["circRNA_id"]
                    .astype(str)
                    .unique()
                )

                if candidate_ids:
                    selected_candidate = st.selectbox(
                        "Select a circRNA",
                        candidate_ids
                    )

                    candidate_data = filtered_df[
                        filtered_df["circRNA_id"].astype(str)
                        == selected_candidate
                    ]

                    first_record = candidate_data.iloc[0]

                    st.subheader(
                        f"Candidate: {selected_candidate}"
                    )

                    col1, col2 = st.columns(2)

                    with col1:
                        st.write("**Host gene:**", first_record["host_gene"])
                        st.write("**Chromosome:**", first_record["chromosome"])
                        st.write("**Strand:**", first_record["strand"])

                    with col2:
                        st.write("**Start:**", first_record["start"])
                        st.write("**End:**", first_record["end"])
                        st.write(
                            "**Observations:**",
                            len(candidate_data)
                        )

                    # 12. BSJ READ SUPPORT
                    st.subheader("Back-splice junction read support")

                    st.dataframe(
                        candidate_data[["sample_id", "bsj_count"]],
                        use_container_width=True,
                        hide_index=True
                    )

                    st.metric(
                        "Total BSJ read counts",
                        int(candidate_data["bsj_count"].sum())
                    )

                else:
                    st.info("No candidates match your search.")

                # 13. EXPORT FILTERED DATA
                st.divider()

                csv_output = filtered_df.to_csv(
                    index=False
                ).encode("utf-8")

                st.download_button(
                    label="Download filtered circRNA records",
                    data=csv_output,
                    file_name="ClockCirc_filtered_circRNAs.csv",
                    mime="text/csv"
                )

    except Exception as error:
        st.error("An error occurred while processing the uploaded data.")
        st.exception(error)

# 14. empty data state

else:

    st.header("CircRNA Explorer Status")

    st.info(
        """
        The Explorer is ready, but no circRNA dataset
        has been uploaded.

        We will connect the verified GSE196695 data
        after inspecting and preparing the original files.
        """
    )

    st.write(
        """
        Planned functionality:

        - Search for circRNA identifiers.
        - Inspect host genes and genomic coordinates.
        - Examine BSJ read support.
        - Compare candidate detection across samples.
        - Export filtered candidate records.
        """
    )

#15.footer

st.divider()

st.caption(
    "ClockCirc-GBM | circRNA Explorer | Version 0.1"
)

st.caption(
    "No biological conclusions are generated from "
    "unverified or demonstration data."
)
