
import streamlit as st
import pandas as pd
import plotly.express as px
import os

st.set_page_config(
    page_title="E. coli Resistome Explorer",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 E. coli Resistome Explorer")
st.caption(
    "Bioinformatics analysis of CARD/RGI resistance-associated "
    "matches in Escherichia coli K-12 MG1655"
)

DATA_PATH = os.path.join(
    os.path.dirname(__file__),
    "E_coli_Resistome_Explorer_Final.csv"
)

@st.cache_data
def load_data():
    return pd.read_csv(DATA_PATH, low_memory=False)

try:
    df = load_data()
except Exception as e:
    st.error(f"Could not load dataset: {e}")
    st.stop()

st.sidebar.header("Analysis filters")

confidence_options = sorted(
    df["Cut_Off"].dropna().unique().tolist()
)
selected_confidence = st.sidebar.multiselect(
    "Match confidence",
    confidence_options,
    default=confidence_options
)

drug_values = (
    df["Drug Class"].dropna()
    .astype(str).str.split(";").explode().str.strip()
    .unique().tolist()
)
drug_values = sorted(drug_values)

selected_drugs = st.sidebar.multiselect(
    "Drug class",
    drug_values
)

filtered = df[df["Cut_Off"].isin(selected_confidence)].copy()

if selected_drugs:
    filtered = filtered[
        filtered["Drug Class"].fillna("").apply(
            lambda x: any(
                drug in [v.strip() for v in str(x).split(";")]
                for drug in selected_drugs
            )
        )
    ]

# Overview metrics
c1, c2, c3, c4 = st.columns(4)
c1.metric("RGI matches", len(filtered))
c2.metric("Unique CARD models", filtered["Best_Hit_ARO"].nunique())
c3.metric(
    "Perfect matches",
    int((filtered["Cut_Off"] == "Perfect").sum())
)
c4.metric(
    "Mean sequence identity",
    f"{filtered['Best_Identities'].mean():.2f}%"
)

overview, profiles, explorer, mapping, qc, data_tab = st.tabs([
    "Overview",
    "Resistance profiles",
    "Match explorer",
    "Gene mapping",
    "Quality control",
    "Data table"
])

with overview:
    st.subheader("Analysis overview")
    st.write(
        "This dashboard presents computational CARD/RGI matches "
        "identified in the E. coli K-12 MG1655 reference genome."
    )

    confidence = (
        filtered["Cut_Off"].value_counts()
        .rename_axis("Confidence")
        .reset_index(name="Count")
    )

    if not confidence.empty:
        fig = px.pie(
            confidence,
            names="Confidence",
            values="Count",
            title="CARD/RGI match confidence"
        )
        st.plotly_chart(fig, use_container_width=True)

    st.info(
        "CARD/RGI matches are computational predictions. "
        "They do not establish phenotypic antimicrobial resistance."
    )

with profiles:
    st.subheader("Resistance-associated profiles")

    drug_series = (
        filtered["Drug Class"].dropna()
        .astype(str).str.split(";").explode().str.strip()
    )
    drug_summary = (
        drug_series.value_counts()
        .rename_axis("Drug class")
        .reset_index(name="Annotations")
    )

    if not drug_summary.empty:
        fig = px.bar(
            drug_summary.head(15),
            x="Annotations",
            y="Drug class",
            orientation="h",
            title="Drug class annotations",
            color="Annotations"
        )
        fig.update_layout(yaxis={"categoryorder": "total ascending"})
        st.plotly_chart(fig, use_container_width=True)

    family_series = (
        filtered["AMR Gene Family"].dropna()
        .astype(str).str.split(";").explode().str.strip()
    )
    family_summary = (
        family_series.value_counts()
        .rename_axis("Gene family")
        .reset_index(name="Annotations")
    )

    if not family_summary.empty:
        fig = px.bar(
            family_summary.head(15),
            x="Annotations",
            y="Gene family",
            orientation="h",
            title="Resistance-associated gene families",
            color="Annotations"
        )
        fig.update_layout(yaxis={"categoryorder": "total ascending"})
        st.plotly_chart(fig, use_container_width=True)

with explorer:
    st.subheader("CARD match explorer")

    search = st.text_input(
        "Search CARD model, gene, antibiotic or mechanism"
    )

    searchable = [
        "Best_Hit_ARO",
        "Mapped_Gene",
        "Drug Class",
        "Resistance Mechanism",
        "AMR Gene Family"
    ]

    results = filtered.copy()
    if search:
        mask = results[searchable].fillna("").astype(str).apply(
            lambda col: col.str.contains(search, case=False, regex=False)
        ).any(axis=1)
        results = results[mask]

    st.write(f"Records found: {len(results)}")
    st.dataframe(results, use_container_width=True, hide_index=True)

with mapping:
    st.subheader("GenBank gene mapping")

    if "Mapping_Status_Updated" in filtered.columns:
        mapping_summary = (
            filtered["Mapping_Status_Updated"]
            .fillna("Unmapped")
            .value_counts()
            .rename_axis("Mapping status")
            .reset_index(name="Count")
        )

        fig = px.bar(
            mapping_summary,
            x="Count",
            y="Mapping status",
            orientation="h",
            title="Gene mapping classification"
        )
        st.plotly_chart(fig, use_container_width=True)

    if "Mapped_Gene" in filtered.columns:
        review = filtered[
            filtered["Mapping_Status_Updated"] ==
            "Different gene name - biological review"
        ]
        st.write("Matches requiring biological review")
        st.dataframe(review, use_container_width=True, hide_index=True)

with qc:
    st.subheader("Quality control")

    if "Best_Identities" in filtered.columns:
        fig = px.histogram(
            filtered,
            x="Best_Identities",
            nbins=20,
            title="Sequence identity distribution"
        )
        st.plotly_chart(fig, use_container_width=True)

    if "Model_type" in filtered.columns:
        model_counts = (
            filtered["Model_type"].value_counts()
            .rename_axis("Model type")
            .reset_index(name="Count")
        )
        fig = px.bar(
            model_counts,
            x="Model type",
            y="Count",
            title="CARD model types"
        )
        st.plotly_chart(fig, use_container_width=True)

    st.warning(
        "Protein variant model matches require independent validation "
        "of mutation identity and numbering. Alignment-based candidate "
        "matches are not confirmed resistance mutations."
    )

with data_tab:
    st.subheader("Full results dataset")
    st.dataframe(filtered, use_container_width=True, hide_index=True)

    csv = filtered.to_csv(index=False).encode("utf-8")
    st.download_button(
        "Download filtered results",
        data=csv,
        file_name="E_coli_Resistome_Explorer_Filtered.csv",
        mime="text/csv"
    )

st.divider()
st.caption(
    "Research prototype | Reference genome: NC_000913.3 | "
    "No phenotypic antimicrobial susceptibility testing performed."
)
