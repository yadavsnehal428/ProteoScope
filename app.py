import streamlit as st
import pandas as pd
import requests
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# -----------------------------
# PAGE CONFIG
# -----------------------------
st.set_page_config(page_title="ProteoScope", layout="wide")

# -----------------------------
# DARK UI
# -----------------------------
st.markdown("""
<style>
.stApp {
    background-color: #0e1117;
    color: white;
}

/* Title gradient (only visual) */
h1 {
    background: linear-gradient(90deg, #58a6ff, #79c0ff, #1f6feb);
    -webkit-background-clip: text;
    -webkit-text-fill-color: transparent;
    font-weight: 700;
}

/* Keep same structure, only color refinement */
h2, h3 {
    color: #58a6ff;
}

/* Cards - same layout, just refined shadow */
.card {
    background-color: #161b22;
    padding: 20px;
    border-radius: 12px;
    margin-bottom: 15px;
    box-shadow: 0 4px 12px rgba(0,0,0,0.5);
}

/* Highlight banner - same, just smoother gradient */
.highlight {
    background: linear-gradient(90deg, #58a6ff, #1f6feb);
    padding: 15px;
    border-radius: 10px;
    text-align: center;
}

/* Sidebar footer style only */
.sidebar-footer {
    text-align: center;
    font-size: 12px;
    color: #8b949e;
}
</style>
""", unsafe_allow_html=True)

# -----------------------------
# CLEAN SEQUENCE
# -----------------------------
def clean_sequence(seq):
    seq = seq.replace(" ", "").replace("\n", "").upper()
    seq = seq.replace("U", "C")
    seq = seq.replace("O", "K")
    return seq

# -----------------------------
# FETCH SEQUENCE
# -----------------------------
def fetch_sequence(uid):
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
    r = requests.get(url)
    if r.status_code == 200:
        return "".join(r.text.split("\n")[1:])
    return None

# -----------------------------
# FETCH ISOFORMS
# -----------------------------
def fetch_isoforms(uid):
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.json"
    r = requests.get(url)

    isoforms = []
    if r.status_code == 200:
        data = r.json()

        for c in data.get("comments", []):
            if c["commentType"] == "ALTERNATIVE PRODUCTS":
                for iso in c.get("isoforms", []):
                    iso_id = iso.get("isoformIds", [None])[0]

                    if iso_id:
                        fasta_url = f"https://rest.uniprot.org/uniprotkb/{iso_id}.fasta"
                        res = requests.get(fasta_url)

                        if res.status_code == 200:
                            seq = "".join(res.text.split("\n")[1:])
                            isoforms.append((iso_id, seq))
    return isoforms

# -----------------------------
# ANALYSIS
# -----------------------------
def analyze(seq):
    seq = clean_sequence(seq)
    p = ProteinAnalysis(seq)

    return {
        "Molecular Weight": round(p.molecular_weight(), 2),
        "Isoelectric Point": round(p.isoelectric_point(), 2),
        "Instability Index": round(p.instability_index(), 2),
        "GRAVY": round(p.gravy(), 2)
    }

# -----------------------------
# INTERPRETATION (slight wording polish only)
# -----------------------------
def functional_interpretation(res):
    insights = []

    if res["Instability Index"] < 40:
        insights.append("Predicted to be stable under physiological conditions.")
    else:
        insights.append("May exhibit structural instability.")

    if res["GRAVY"] > 0:
        insights.append("Displays hydrophobic characteristics.")
    else:
        insights.append("Predominantly hydrophilic in nature.")

    if res["Isoelectric Point"] > 7:
        insights.append("Classified as a basic protein.")
    else:
        insights.append("Classified as an acidic protein.")

    return insights

# -----------------------------
# COMPARE ISOFORMS
# -----------------------------
def compare_isoforms(isoforms):
    data = []
    for name, seq in isoforms:
        res = analyze(seq)
        res["Isoform"] = name
        data.append(res)

    return pd.DataFrame(data).set_index("Isoform")

# -----------------------------
# REPORT
# -----------------------------
def generate_report(res, insights):
    text = "Protein Characterization Report\n\n"

    for k, v in res.items():
        text += f"{k}: {v}\n"

    text += "\nInsights:\n"
    for i in insights:
        text += f"- {i}\n"

    return text

# -----------------------------
# SIDEBAR
# -----------------------------
st.sidebar.title("Navigation")
section = st.sidebar.radio("Go to", ["Home", "Tool", "About", "Team"])

if section == "Tool":
    st.sidebar.markdown("---")
    tool = st.sidebar.selectbox("Select Tool", ["Protein Analysis", "Isoform Analysis"])

st.sidebar.markdown("---")
st.sidebar.subheader("Usage Guide")

st.sidebar.markdown("""
1. Select an analysis module  
2. Enter a protein sequence or UniProt ID  
3. Run the analysis  
4. Review computed properties  
5. Download report if required  
""")

# =============================
# HOME
# =============================
if section == "Home":

    st.title("ProteoScope")
    st.caption("• Protein Characterization & Isoform Analysis Platform")

    st.markdown('<div class="highlight">Computational platform for protein characterization and isoform analysis</div>', unsafe_allow_html=True)

    col1, col2, col3 = st.columns(3)

    with col1:
        st.markdown('<div class="card"><h3>Protein Analysis</h3><p>Evaluate physicochemical properties of protein sequences.</p></div>', unsafe_allow_html=True)

    with col2:
        st.markdown('<div class="card"><h3>Isoform Comparison</h3><p>Analyze and compare protein isoforms from UniProt.</p></div>', unsafe_allow_html=True)

    with col3:
        st.markdown('<div class="card"><h3>Interpretation</h3><p>Generate structured insights from computed properties.</p></div>', unsafe_allow_html=True)

# =============================
# TOOL MAIN
# =============================
elif section == "Tool":

    st.title("Protein Characterization Platform")

    if tool == "Protein Analysis":

        mode = st.radio("Input Type", ["Sequence", "UniProt ID"])

        if mode == "Sequence":
            seq = st.text_area("Enter Protein Sequence")
        else:
            uid = st.text_input("Enter UniProt ID")
            seq = fetch_sequence(uid) if uid else None

        if st.button("Analyze Protein"):

            if not seq:
                st.error("Invalid input")
            else:
                res = analyze(seq)
                insights = functional_interpretation(res)

                st.subheader("Computed Properties")
                st.dataframe(pd.DataFrame(res.items(), columns=["Property", "Value"]))

                st.subheader("Insights")
                for i in insights:
                    st.write(f"• {i}")

                # ✅ EXACT SAME AS YOUR ORIGINAL
                st.subheader("🔗 External Validation (ProtParam)")
                st.markdown("[Open ExPASy ProtParam](https://web.expasy.org/protparam/)")
                st.code(clean_sequence(seq), language="text")
                st.caption("Copy the sequence above and paste into ProtParam for validation.")

                report = generate_report(res, insights)
                st.download_button("Download Report", report)

    else:

        uid = st.text_input("Enter UniProt ID")

        if st.button("Compare Isoforms"):

            isoforms = fetch_isoforms(uid)

            if len(isoforms) < 2:
                st.warning("Not enough isoforms found")
            else:
                df = compare_isoforms(isoforms)

                st.subheader("Isoform Comparison")
                st.dataframe(df)

                st.subheader("Visualization")

                col1, col2 = st.columns(2)

                with col1:
                    st.bar_chart(df["Molecular Weight"])
                    st.bar_chart(df["Isoelectric Point"])

                with col2:
                    st.bar_chart(df["Instability Index"])
                    st.bar_chart(df["GRAVY"])

                st.subheader("Key Insights")

                st.write(f"• Most stable isoform: {df['Instability Index'].idxmin()}")
                st.write(f"• Most hydrophobic isoform: {df['GRAVY'].idxmax()}")
                st.write(f"• Largest protein: {df['Molecular Weight'].idxmax()}")
                st.write(f"• Highest pI: {df['Isoelectric Point'].idxmax()}")

# =============================
# ABOUT
# =============================
elif section == "About":
    st.title("About ProteoScope")

    st.markdown("""
ProteoScope is a sequence-based protein analysis platform designed to support rapid and structured characterization of protein data.

The application enables users to compute key physicochemical properties directly from amino acid sequences, including molecular weight, isoelectric point, instability index, and hydropathicity (GRAVY). These parameters provide an initial understanding of protein stability, solubility, and biochemical behavior.

In addition to single-sequence analysis, ProteoScope integrates with UniProt to retrieve and compare protein isoforms. This allows users to examine variation across different forms of the same protein and identify differences in structural and physicochemical properties.

The platform is designed with a focus on clarity and usability — requiring minimal input while delivering organized outputs and concise interpretation. It is particularly useful for preliminary analysis, academic work, and exploratory research where quick insights are needed.

### Key Features
- Protein property computation from sequence input  
- UniProt-based isoform retrieval and comparison  
- Automated interpretation of computed parameters  
- Visual comparison through charts and tables  
- Exportable reports for documentation  

ProteoScope is intended for use in bioinformatics, molecular biology, and related computational workflows where efficient protein analysis is required.
""")
# =============================
# TEAM
# =============================
elif section == "Team":
    st.title("Team")

    st.markdown("""
### Development Team
Snehal Yadav  
Aakash Roy  
Harshada Risbud  

### Project Guide
Aditi Gotkhindikar  

---

ProteoScope was developed as a focused bioinformatics application with the objective of creating a practical and user-friendly tool for protein analysis. The development emphasizes clarity of results, ease of use, and integration with standard biological data sources to support real-world analytical workflows.
""")