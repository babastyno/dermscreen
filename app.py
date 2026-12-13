import pandas as pd
import streamlit as st
from engine import audit_formulation_auto, build_chemical_space_figure

st.set_page_config(
    page_title="DermScreen | Dermal Permeability & EU CosIng Auditor",
    page_icon="icon.png",
    layout="wide",
)

# Force crisp black text and style secondary buttons (Export CSV) to match logo teal
st.markdown(
    """
    <style>
    .stApp, .stApp p, .stApp label, .stApp h1, .stApp h2, .stApp h3 {
        color: #000000 !important;
    }
    [data-testid="stBaseButton-primary"] p, button[kind="primary"] p {
        color: #FFFFFF !important;
    }
    [data-testid="stBaseButton-secondary"], button[kind="secondary"] {
        border: 1.5px solid #0D7377 !important;
        background-color: #FFFFFF !important;
    }
    [data-testid="stBaseButton-secondary"] p, button[kind="secondary"] p {
        color: #0D7377 !important;
        font-weight: 600 !important;
    }
    [data-testid="stBaseButton-secondary"]:hover, button[kind="secondary"]:hover {
        background-color: #0D7377 !important;
    }
    [data-testid="stBaseButton-secondary"]:hover p, button[kind="secondary"]:hover p {
        color: #FFFFFF !important;
    }
    </style>
    """,
    unsafe_allow_html=True,
)

# Square icon in the collapsible sidebar & browser tab
st.logo("icon.png", icon_image="icon.png", size="large")

# Horizontal wordmark on the main page (make sure st.title("DermScreen") is deleted)
st.image("logo.png", width=380)
st.caption(
    "In-silico percutaneous absorption (Potts–Guy / Cleek–Bunge), SMARTS skin sensitization screening, "
    "and EU Regulation (EC) No 1223/2009 CosIng compliance auditor."
)


PRESETS = {
    "Brightening Serum (With Violations)": [
        {"name": "Retinol", "conc_pct": 0.5},
        {"name": "Kojic Acid", "conc_pct": 1.0},
        {"name": "Hydroquinone", "conc_pct": 2.0},
        {"name": "Niacinamide", "conc_pct": 5.0},
        {"name": "Phenoxyethanol", "conc_pct": 0.8},
        {"name": "Cinnamaldehyde", "conc_pct": 0.02},
    ],
    "Compliant Daily SPF Moisturizer": [
        {"name": "Niacinamide", "conc_pct": 4.0},
        {"name": "Benzophenone-3", "conc_pct": 4.0},
        {"name": "Avobenzone", "conc_pct": 3.0},
        {"name": "Glycerin", "conc_pct": 5.0},
        {"name": "Methylparaben", "conc_pct": 0.3},
    ],
}

with st.sidebar:
    st.header("Formulation Settings")
    product_type = st.radio("Product Category", ["leave-on", "rinse-off"], horizontal=True)
    preset_choice = st.selectbox("Load Example Formulation", list(PRESETS.keys()))

    st.markdown("---")
    st.subheader("Edit Ingredients (% w/w)")
    st.caption("Add, edit, or delete rows. Structures resolve automatically via PubChem.")

    edited_df = st.data_editor(
        pd.DataFrame(PRESETS[preset_choice]),
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "name": st.column_config.TextColumn("INCI / Active Name", required=True),
            "conc_pct": st.column_config.NumberColumn("Conc (% w/w)", min_value=0.0, max_value=100.0, step=0.05),
        },
    )

    run_audit = st.button("Run Formulation Audit", type="primary", use_container_width=True)

if run_audit or "report_df" not in st.session_state:
    with st.spinner("Resolving structures via PubChem and running QSAR / EU CosIng audit..."):
        ingredients_list = edited_df.dropna(subset=["name"]).to_dict(orient="records")
        st.session_state["report_df"] = audit_formulation_auto(ingredients_list, product_type=product_type)

report_df = st.session_state["report_df"]

if report_df.empty:
    st.info("Add at least one ingredient in the sidebar and click **Run Formulation Audit**.")
    st.stop()

# KPI Summary Row
non_compliant = report_df["status"].str.contains("PROHIBITED|NON-COMPLIANT", na=False).sum()
allergen_flags = (
    report_df["status"].str.contains("LABELING", na=False) |
    (~report_df["sensitization_alerts"].isin(["None", "N/A"]))
).sum()
mean_log_kp = report_df["log_kp_cm_h"].dropna().mean()

col1, col2, col3, col4 = st.columns(4)
col1.metric("Ingredients Audited", len(report_df))
col2.metric("EU Non-Compliant / Banned", int(non_compliant))
col3.metric("Sensitization / Allergen Flags", int(allergen_flags))
col4.metric("Mean log Kp (cm/h)", f"{mean_log_kp:.2f}" if pd.notna(mean_log_kp) else "N/A")

st.markdown("---")

# Main Visual: Dermal Chemical Space
st.subheader("Dermal Permeability & Regulatory Chemical Space")
fig = build_chemical_space_figure(report_df)
st.plotly_chart(fig, use_container_width=True)

# Detailed Audit Table + CSV Export
st.subheader("Formulation Audit Monograph")
display_cols = [
    "inci", "conc_pct", "annex", "status", "mw", "logp",
    "log_kp_cm_h", "permeability_class", "sensitization_alerts", "notes",
]
st.dataframe(report_df[display_cols], use_container_width=True, hide_index=True)

csv_bytes = report_df[display_cols].to_csv(index=False).encode("utf-8")
st.download_button(
    label="Export Audit Report (CSV)",
    data=csv_bytes,
    file_name="dermscreen_audit_report.csv",
    mime="text/csv",
)
