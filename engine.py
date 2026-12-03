import math
import time
import urllib.parse
from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

# 1. Mechanistic SMARTS alerts for skin sensitization (electrophilic reactivity domains)
SENSITIZATION_SMARTS: Dict[str, str] = {
    "Michael Acceptor": "[CX3]=[CX3]-[CX3]=[OX1]",
    "Aldehyde": "[CX3H1](=O)[#6]",
    "Epoxide": "[OX2r3]1[#6r3][#6r3]1",
    "Acylating Agent": "[CX3](=[OX1])[F,Cl,Br,I,OX2]",
    "Aromatic Amine": "[NX3;H2,H1;!$(NC=O)]-[c]",
    "Isocyanate": "[NX2]=[CX2]=[OX1,SX1]",
}

COMPILED_ALERTS = {
    name: Chem.MolFromSmarts(smarts)
    for name, smarts in SENSITIZATION_SMARTS.items()
}

# 2. Curated EU Regulation (EC) No 1223/2009 (CosIng) Reference Table
COSING_DATA = [
    {"inci": "TRETINOIN", "common_name": "Tretinoin", "annex": "Annex II", "max_leave_on_pct": 0.0, "max_rinse_off_pct": 0.0, "is_allergen": False, "notes": "Prohibited in cosmetics (Entry 375: Retinoic acid); prescription drug only."},
    {"inci": "CLOBETASOL PROPIONATE", "common_name": "Clobetasol Propionate", "annex": "Annex II", "max_leave_on_pct": 0.0, "max_rinse_off_pct": 0.0, "is_allergen": False, "notes": "Prohibited in cosmetics (Entry 300: Glucocorticoids); prescription drug only."},
    {"inci": "HYDROQUINONE", "common_name": "Hydroquinone", "annex": "Annex II", "max_leave_on_pct": 0.0, "max_rinse_off_pct": 0.0, "is_allergen": False, "notes": "Prohibited in skin-lightening cosmetics (only permitted in artificial nail systems at 0.02%)."},
    {"inci": "SALICYLIC ACID", "common_name": "Salicylic Acid", "annex": "Annex III", "max_leave_on_pct": 2.0, "max_rinse_off_pct": 3.0, "is_allergen": False, "notes": "Max 2.0% in leave-on face/body products; 3.0% in rinse-off hair products. Not for children under 3."},
    {"inci": "RETINOL", "common_name": "Retinol", "annex": "Annex III", "max_leave_on_pct": 0.3, "max_rinse_off_pct": 0.3, "is_allergen": False, "notes": "EU Reg 2024/996: Max 0.3% Retinol Equivalents (RE) in face/hand products; 0.05% in body lotions."},
    {"inci": "KOJIC ACID", "common_name": "Kojic Acid", "annex": "Annex III", "max_leave_on_pct": 1.0, "max_rinse_off_pct": 1.0, "is_allergen": False, "notes": "EU Reg 2024/996: Max 1.0% in face and hand products."},
    {"inci": "CINNAMAL", "common_name": "Cinnamaldehyde", "annex": "Annex III", "max_leave_on_pct": 0.001, "max_rinse_off_pct": 0.01, "is_allergen": True, "notes": "Fragrance allergen: mandatory INCI label declaration if >0.001% (leave-on) or >0.01% (rinse-off)."},
    {"inci": "PHENOXYETHANOL", "common_name": "Phenoxyethanol", "annex": "Annex V", "max_leave_on_pct": 1.0, "max_rinse_off_pct": 1.0, "is_allergen": False, "notes": "Permitted preservative up to 1.0%."},
    {"inci": "METHYLPARABEN", "common_name": "Methylparaben", "annex": "Annex V", "max_leave_on_pct": 0.4, "max_rinse_off_pct": 0.4, "is_allergen": False, "notes": "Permitted preservative up to 0.4% (as acid) for single ester."},
    {"inci": "BENZOPHENONE-3", "common_name": "Oxybenzone", "annex": "Annex VI", "max_leave_on_pct": 6.0, "max_rinse_off_pct": 6.0, "is_allergen": False, "notes": "Max 6.0% in face/hand/lip products; 2.2% in body products."},
    {"inci": "BUTYL METHOXYDIBENZOYLMETHANE", "common_name": "Avobenzone", "annex": "Annex VI", "max_leave_on_pct": 5.0, "max_rinse_off_pct": 5.0, "is_allergen": False, "notes": "Permitted UVA filter up to 5.0%."},
]

COSING_DF = pd.DataFrame(COSING_DATA)
_PUBCHEM_CACHE: Dict[str, Optional[str]] = {}


@dataclass
class DermalProfile:
    name: str
    mw: float
    logp: float
    tpsa: float
    log_kp_cm_h: float
    cleek_bunge_kp_cm_h: float
    passes_500_da: bool
    permeability_class: str
    sensitization_alerts: List[str]


def resolve_smiles_pubchem(name: str) -> Optional[str]:
    key = name.strip().lower()
    if key in _PUBCHEM_CACHE:
        return _PUBCHEM_CACHE[key]

    encoded_name = urllib.parse.quote(name.strip())
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{encoded_name}/property/CanonicalSMILES,IsomericSMILES/JSON"

    try:
        response = requests.get(url, timeout=8)
        if response.status_code == 200:
            props = response.json()["PropertyTable"]["Properties"][0]
            smiles = (
                props.get("CanonicalSMILES")
                or props.get("IsomericSMILES")
                or props.get("SMILES")
            )
            _PUBCHEM_CACHE[key] = smiles
            time.sleep(0.2)
            return smiles
    except Exception:
        pass

    _PUBCHEM_CACHE[key] = None
    return None


def evaluate_molecule(name: str, smiles: str) -> DermalProfile:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for {name}")

    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)

    log_kp_cm_s = -6.3 + (0.71 * logp) - (0.0061 * mw)
    log_kp_cm_h = log_kp_cm_s + math.log10(3600)

    kp_cm_h = 10 ** log_kp_cm_h
    kp_cb = kp_cm_h / (1.0 + (kp_cm_h * math.sqrt(mw)) / 2.6)

    if log_kp_cm_h >= -1.5:
        perm_class = "High"
    elif log_kp_cm_h >= -3.0:
        perm_class = "Moderate"
    else:
        perm_class = "Low"

    alerts = [
        alert for alert, pat in COMPILED_ALERTS.items()
        if pat is not None and mol.HasSubstructMatch(pat)
    ]

    return DermalProfile(
        name=name,
        mw=round(mw, 2),
        logp=round(logp, 2),
        tpsa=round(tpsa, 2),
        log_kp_cm_h=round(log_kp_cm_h, 3),
        cleek_bunge_kp_cm_h=round(kp_cb, 5),
        passes_500_da=(mw <= 500.0) and (-1.0 <= logp <= 4.0),
        permeability_class=perm_class,
        sensitization_alerts=alerts,
    )


def audit_ingredient(inci_name: str, conc_pct: float, product_type: str = "leave-on") -> Dict:
    query = inci_name.strip().upper()
    match = COSING_DF[
        (COSING_DF["inci"] == query) |
        (COSING_DF["common_name"].str.upper() == query)
    ]

    if match.empty:
        return {
            "inci": inci_name.strip(),
            "conc_pct": conc_pct,
            "annex": "None",
            "status": "PERMITTED (Not Annex-Restricted)",
            "max_limit_pct": None,
            "notes": "No specific Annex II-VI restriction; general CPSR applies.",
        }

    row = match.iloc[0]
    limit = row["max_leave_on_pct"] if product_type == "leave-on" else row["max_rinse_off_pct"]

    if row["annex"] == "Annex II":
        status = "PROHIBITED (Annex II)"
    elif row["is_allergen"]:
        status = "LABELING REQUIRED (Allergen)" if conc_pct > limit else "COMPLIANT (Below Label Threshold)"
    elif conc_pct > limit:
        status = f"NON-COMPLIANT (Exceeds {limit}% Max)"
    else:
        status = "COMPLIANT (Within Limit)"

    return {
        "inci": row["inci"],
        "conc_pct": conc_pct,
        "annex": row["annex"],
        "status": status,
        "max_limit_pct": limit,
        "notes": row["notes"],
    }


def audit_formulation_auto(ingredients: List[Dict], product_type: str = "leave-on") -> pd.DataFrame:
    audit_rows = []
    for item in ingredients:
        name = str(item.get("name", "")).strip()
        if not name:
            continue
        conc = float(item.get("conc_pct", 0.0))

        reg = audit_ingredient(name, conc, product_type)
        smiles = item.get("smiles") or resolve_smiles_pubchem(name)

        if smiles:
            phys = evaluate_molecule(name, smiles)
            reg["mw"] = phys.mw
            reg["logp"] = phys.logp
            reg["log_kp_cm_h"] = phys.log_kp_cm_h
            reg["cleek_bunge_kp"] = phys.cleek_bunge_kp_cm_h
            reg["permeability_class"] = phys.permeability_class
            reg["sensitization_alerts"] = ", ".join(phys.sensitization_alerts) if phys.sensitization_alerts else "None"
        else:
            reg["mw"] = None
            reg["logp"] = None
            reg["log_kp_cm_h"] = None
            reg["cleek_bunge_kp"] = None
            reg["permeability_class"] = "Unresolved (Complex/Polymer)"
            reg["sensitization_alerts"] = "N/A"

        audit_rows.append(reg)

    return pd.DataFrame(audit_rows)


def build_chemical_space_figure(report_df: pd.DataFrame) -> go.Figure:
    plot_df = report_df.dropna(subset=["mw", "logp"]).copy()
    fig = go.Figure()

    if plot_df.empty:
        return fig

    mw_vals = np.linspace(50, 600, 100)
    logp_vals = np.linspace(-3, 7, 100)
    MW_grid, LOGP_grid = np.meshgrid(mw_vals, logp_vals)
    LOG_KP_H = -6.3 + (0.71 * LOGP_grid) - (0.0061 * MW_grid) + np.log10(3600)

    fig.add_trace(go.Contour(
        x=mw_vals,
        y=logp_vals,
        z=LOG_KP_H,
        colorscale="Greys",
        opacity=0.22,
        showscale=True,
        colorbar=dict(title="log Kp<br>(cm/h)", thickness=14),
        contours=dict(
            coloring="lines",
            showlabels=True,
            labelfont=dict(size=10, color="#555555"),
            start=-5.0,
            end=2.0,
            size=1.0,
        ),
        hoverinfo="skip",
        name="log Kp Contours",
    ))

    fig.add_shape(
        type="rect",
        x0=50, x1=500, y0=-1.0, y1=4.0,
        line=dict(color="#111111", width=1.5, dash="dash"),
        fillcolor="rgba(0, 0, 0, 0.03)",
    )
    fig.add_annotation(
        x=495, y=3.85,
        text="500 Da Passive Diffusion Window",
        showarrow=False,
        xanchor="right",
        font=dict(size=10, color="#333333"),
    )

    def status_style(status: str):
        if "PROHIBITED" in status or "NON-COMPLIANT" in status:
            return ("#b91c1c", "x", "Non-Compliant / Prohibited")
        if "LABELING" in status:
            return ("#d97706", "diamond", "Allergen Labeling Required")
        return ("#111827", "circle", "Compliant / Permitted")

    plot_df[["color", "symbol", "group"]] = plot_df["status"].apply(lambda s: pd.Series(status_style(s)))

    for group_name, grp in plot_df.groupby("group"):
        fig.add_trace(go.Scatter(
            x=grp["mw"],
            y=grp["logp"],
            mode="markers+text",
            name=group_name,
            text=grp["inci"].str.title(),
            textposition="top center",
            textfont=dict(size=11, color="#111111"),
            marker=dict(
                size=12,
                color=grp["color"].iloc[0],
                symbol=grp["symbol"].iloc[0],
                line=dict(width=1.2, color="white"),
            ),
            customdata=np.stack((
                grp["conc_pct"],
                grp["annex"],
                grp["status"],
                grp["log_kp_cm_h"],
                grp["permeability_class"],
                grp["sensitization_alerts"],
            ), axis=-1),
            hovertemplate=(
                "<b>%{text}</b><br>"
                "Conc: %{customdata[0]}% w/w<br>"
                "MW: %{x} Da | logP: %{y}<br>"
                "log Kp: %{customdata[3]} cm/h (%{customdata[4]})<br>"
                "EU Annex: %{customdata[1]}<br>"
                "Status: %{customdata[2]}<br>"
                "Sensitization Alerts: %{customdata[5]}"
                "<extra></extra>"
            ),
        ))

    fig.update_layout(
        xaxis=dict(title="Molecular Weight (Da)", range=[50, 560], showgrid=False, zeroline=False),
        yaxis=dict(title="Lipophilicity (Wildman–Crippen logP)", range=[-2.5, 6.5], showgrid=False, zeroline=True, zerolinecolor="#dddddd"),
        template="plotly_white",
        height=540,
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1),
        margin=dict(l=50, r=30, t=50, b=50),
    )
    return fig
