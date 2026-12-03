
# DermScreen

**In-silico percutaneous absorption modeling, structural skin sensitization screening, and EU Regulation (EC) No 1223/2009 (CosIng) formulation auditor.**

DermScreen is a Python and Streamlit application built for translational dermatopharmacology and cosmetic formulation screening. Given an INCI or active ingredient list with concentrations (% w/w), the tool resolves chemical structures live via the PubChem PUG REST API, computes physicochemical descriptors and predicted *stratum corneum* permeability using RDKit, screens for electrophilic skin sensitization alerts, and audits compliance against EU cosmetic regulatory annexes.

---

## Core Capabilities

* **Automated Structure Resolution:** Queries the PubChem PUG REST API to convert INCI or common chemical names into canonical SMILES strings on the fly, with session caching and graceful handling of unresolved botanical extracts or polymers.
* **Percutaneous Absorption Modeling:** Computes Molecular Weight ($\text{MW}$), Wildman–Crippen lipophilicity ($\log P$), and Topological Polar Surface Area ($\text{TPSA}$) to predict skin permeability ($\log K_p$) and viable epidermis resistance corrections.
* **Mechanistic Skin Sensitization Screening:** Applies RDKit SMARTS pattern matching to detect electrophilic reactivity domains associated with hapten–protein binding in allergic contact dermatitis.
* **EU CosIng Regulatory Auditing:** Cross-references formulation ingredients and concentrations against curated EU Regulation (EC) No 1223/2009 rules (Annexes II, III, V, and VI), distinguishing between leave-on and rinse-off thresholds.
* **Interactive Chemical-Space Mapping:** Visualizes formulation ingredients over a Potts–Guy $\log K_p$ contour plot ($\text{MW}$ vs. $\log P$), highlighting the 500 Dalton passive diffusion window and regulatory compliance status, with one-click CSV monograph export.

---

## Scientific Methodology

### 1. Percutaneous Absorption (QSPR)
Permeability across the *stratum corneum* from an aqueous vehicle is estimated using the **Potts–Guy equation (1992)**:

$$\log K_p\ (\text{cm/s}) = -6.3 + 0.71 \log P - 0.0061 \cdot \text{MW}$$

Values are converted to $\text{cm/h}$ ($\log K_p + \log_{10}(3600)$) for standard dermal pharmacokinetic reporting. For highly lipophilic compounds where diffusion across the aqueous viable epidermis becomes rate-limiting, the **Cleek–Bunge modification (1993)** is applied:

$$K_{p,\text{CB}} = \frac{K_p}{1 + \frac{K_p \sqrt{\text{MW}}}{2.6}}$$

Passive diffusion feasibility is additionally flagged against the **Bos & Meinardi 500 Dalton Rule** ($\text{MW} \le 500\text{ Da}$ and $-1.0 \le \log P \le 4.0$).

### 2. Skin Sensitization Structural Alerts
Substructure matching (`rdkit.Chem.MolFromSmarts`) screens resolved small molecules for six electrophilic reactivity motifs linked to covalent protein binding (the Molecular Initiating Event of the OECD Adverse Outcome Pathway for skin sensitization):
* Michael acceptors ($\alpha,\beta$-unsaturated carbonyls)
* Aldehydes (Schiff base formers)
* Epoxides / oxiranes ($S_N2$ electrophiles)
* Acyl halides and anhydrides (acylating agents)
* Aromatic amines / anilines (pro-haptens)
* Isocyanates and isothiocyanates

### 3. EU Cosmetic Regulatory Logic
Ingredients are audited against a curated reference table based on **Regulation (EC) No 1223/2009** and **Commission Regulation (EU) 2024/996**:
* **Annex II:** Prohibited substances (e.g., tretinoin, clobetasol propionate, hydroquinone).
* **Annex III:** Restricted actives (e.g., salicylic acid, retinol 0.3% leave-on cap, kojic acid 1.0% cap) and fragrance allergens requiring mandatory label declaration above 0.001% (leave-on) or 0.01% (rinse-off).
* **Annex V:** Permitted preservatives and maximum concentration limits.
* **Annex VI:** Permitted UV filters and maximum concentration limits.

---

## Repository Structure

~~~text
dermscreen/
├── app.py              # Streamlit interactive dashboard and CSV exporter
├── engine.py           # RDKit QSPR engine, SMARTS alerts, PubChem resolver, CosIng auditor, Plotly builder
├── requirements.txt    # Python dependencies
└── README.md           # Project documentation
~~~

---

## Local Installation & Usage

~~~bash
git clone https://github.com/babastyno/dermscreen.git
cd dermscreen
pip install -r requirements.txt
streamlit run app.py
~~~

The application will open locally at `http://localhost:8501`.

---

## Limitations & Scope

* **Vehicle Effects:** The Potts–Guy model assumes an infinite-dose aqueous vehicle; real-world emulsions, penetration enhancers, and occlusion can significantly alter *in-vivo* flux.
* **Regulatory Coverage:** The built-in CosIng table is a curated subset of high-priority dermatological actives, preservatives, UV filters, and allergens for demonstration and rapid prototyping. It does not replace a formal Cosmetic Product Safety Report (CPSR).
* **Sensitization Alerts:** SMARTS matching identifies qualitative structural hazards (electrophilic potential) rather than quantitative potency (e.g., LLNA $\text{EC}_3$ values).

---

## References

1. Potts, R. O., & Guy, R. H. (1992). Predicting skin permeability. *Pharmaceutical Research*, 9(5), 663–669.
2. Cleek, R. L., & Bunge, A. L. (1993). A new method for estimating dermal absorption from chemical exposure. *Pharmaceutical Research*, 10(4), 497–506.
3. Bos, J. D., & Meinardi, M. M. H. M. (2000). The 500 Dalton rule for the skin penetration of chemical compounds and drugs. *Experimental Dermatology*, 9(3), 165–169.
4. European Parliament and Council. Regulation (EC) No 1223/2009 on cosmetic products (and Commission Regulation (EU) 2024/996).
