# CLOCKCIRC - GBM
# Integrated Circadian circRNA Discovery Platform
# version 0.1

# importing required libraries
import streamlit as st
import pandas as pd
import numpy as np
import plotly.express as px

# configuring the application

st.set_page_config(
    page_title="ClockCirc-GBM",
    page_icon="🧬",
    layout="wide"
)

# Application Header

st.title("🧬 ClockCirc-GBM")

st.subheader(
    "Integrated Circadian circRNA Discovery Platform"
)

st.markdown(
    """
    A computational research platform for exploring
    circular RNAs in glioblastoma and investigating
    their possible relationships with circadian-clock biology.
    """
)

st.divider()

# Research objective

st.header("Research Objective")

st.write(
    """
    The aim of ClockCirc-GBM is to develop a reproducible
    computational platform for identifying and analysing
    circular RNAs (circRNAs) in glioblastoma.

    The platform will also investigate possible relationships
    between circRNAs and circadian-clock genes, including
    BMAL1, CLOCK and PER2.

    Our ultimate goal is to prioritise promising candidates
    for further biological and clinical investigation.
    """
)

# main dataset information

st.header("Research Dataset")

col1, col2, col3 = st.columns(3)

with col1:
    st.metric(
        label="Main GBM Dataset",
        value="GSE196695"
    )

with col2:
    st.metric(
        label="Clock Genes of Interest",
        value="3"
    )

with col3:
    st.metric(
        label="Application Version",
        value="0.1"
    )

st.caption(
    "Clock genes: BMAL1, CLOCK and PER2"
)

st.divider()

# research modules

st.header("Research Modules")

modules = [
    "circRNA Explorer",
    "GBM Comparison Laboratory",
    "Clock Connection Lab",
    "Evidence Integration",
    "Candidate Prioritisation",
    "Clinical Analysis",
    "Research Reports"
]

for module in modules:
    st.write("🔹", module)


st.divider()

# dataset status

st.header("Dataset Preparation")

st.info(
    """
    GSE196695 has not yet been downloaded or imported.

    The research analysis modules will be connected
    after the actual dataset has been inspected,
    processed and validated.
    """
)

# scientific disclaimer

st.warning(
    """
    This is an initial application prototype.

    No actual biological findings are being reported yet.
    Demonstration values, if added later, will be labelled
    separately from real experimental results.
    """
)

# footer

st.divider()

st.caption(
    "ClockCirc-GBM | Glioblastoma circRNA Research Platform"
)

st.caption(
    "Research prototype | Version 0.1"
)