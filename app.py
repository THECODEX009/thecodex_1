import os
import tempfile

import pandas as pd
import streamlit as st

from vcf_parser import parse_vcf


DRUGS = [
    "Warfarin",
    "Codeine",
    "Clopidogrel",
    "Simvastatin",
    "Abacavir",
    "Carbamazepine",
]

MAX_UPLOAD_MB = 5
MAX_UPLOAD_BYTES = MAX_UPLOAD_MB * 1024 * 1024


def _as_gene_profile_df(diplotypes: dict[str, str]) -> pd.DataFrame:
    if not diplotypes:
        return pd.DataFrame(columns=["Gene", "Diplotype/Call"])
    return (
        pd.DataFrame(
            [{"Gene": gene, "Diplotype/Call": call} for gene, call in sorted(diplotypes.items())]
        )
        .reset_index(drop=True)
    )


def _has_any(call: str, needles: tuple[str, ...]) -> bool:
    call_u = str(call).upper()
    return any(n.upper() in call_u for n in needles)


def assess_drug_safety(drug: str, diplotypes: dict[str, str]) -> tuple[str, str]:
    """
    Returns (status, message) where status is 'safe' or 'risk'.
    """
    if drug == "Codeine":
        call = diplotypes.get("CYP2D6")
        if not call:
            return ("risk", "CYP2D6 call not found in this VCF; cannot assess codeine safely.")
        if _has_any(call, ("*4/*4", "*5/*5", "*4/*5", "*5/*4", "*3/*4", "*4/*3")):
            return ("risk", f"CYP2D6 suggests poor metabolism ({call}); codeine may be ineffective or unsafe.")
        return ("safe", f"CYP2D6 call present ({call}); no high-risk pattern detected for codeine.")

    if drug == "Clopidogrel":
        call = diplotypes.get("CYP2C19")
        if not call:
            return ("risk", "CYP2C19 call not found in this VCF; cannot assess clopidogrel safely.")
        if _has_any(call, ("*2", "*3")):
            return ("risk", f"CYP2C19 includes reduced-function allele ({call}); clopidogrel response may be reduced.")
        return ("safe", f"CYP2C19 call present ({call}); no reduced-function allele detected.")

    if drug == "Warfarin":
        call = diplotypes.get("CYP2C9")
        if not call:
            return ("risk", "CYP2C9 call not found in this VCF; warfarin sensitivity cannot be assessed.")
        if _has_any(call, ("*2", "*3")):
            return ("risk", f"CYP2C9 indicates reduced metabolism ({call}); higher bleeding risk at standard dosing.")
        return ("safe", f"CYP2C9 call present ({call}); no reduced-function allele detected.")

    if drug == "Simvastatin":
        call = diplotypes.get("SLCO1B1")
        if not call:
            return ("risk", "SLCO1B1 call not found in this VCF; simvastatin myopathy risk cannot be assessed.")
        if _has_any(call, ("*5", "*15", "C.521T>C", "C521T>C")):
            return ("risk", f"SLCO1B1 suggests higher myopathy risk ({call}); consider lower dose/alternative statin.")
        return ("safe", f"SLCO1B1 call present ({call}); no high-risk pattern detected.")

    if drug == "Abacavir":
        return ("risk", "Abacavir safety typically requires HLA-B*57:01 typing; this app does not infer HLA from VCF.")

    if drug == "Carbamazepine":
        return ("risk", "Carbamazepine safety typically requires HLA-B*15:02 (and HLA-A*31:01) typing; not inferred here.")

    return ("risk", "Unknown drug selection.")


def render_risk_card(drug: str, status: str, message: str) -> None:
    st.markdown(
        """
        <style>
          .pgx-card {
            border: 1px solid rgba(49, 51, 63, 0.2);
            border-radius: 16px;
            padding: 18px 18px 14px 18px;
            background: rgba(255, 255, 255, 0.04);
          }
          .pgx-title {
            font-weight: 700;
            font-size: 1.05rem;
            margin-bottom: 6px;
          }
          .pgx-subtitle {
            color: rgba(255, 255, 255, 0.75);
            font-size: 0.95rem;
            margin-bottom: 10px;
          }
        </style>
        """,
        unsafe_allow_html=True,
    )

    with st.container():
        st.markdown(
            f"""
            <div class="pgx-card">
              <div class="pgx-title">Risk Assessment</div>
              <div class="pgx-subtitle">Selected drug: <b>{drug}</b></div>
            </div>
            """,
            unsafe_allow_html=True,
        )

    if status == "safe":
        st.success(message)
    else:
        st.error(message)


def main() -> None:
    st.set_page_config(page_title="PharmaGuard", page_icon="🧬", layout="wide")
    st.title("PharmaGuard")
    st.caption("Upload a VCF file and get a quick pharmacogenomics risk check (educational only).")

    with st.sidebar:
        st.header("Inputs")
        drug = st.selectbox("Select a drug", DRUGS, index=0)
        uploaded = st.file_uploader(
            f"Upload a VCF file (.vcf) — max {MAX_UPLOAD_MB}MB",
            type=["vcf"],
        )
        st.divider()
        st.markdown(
            "- **Tip**: VCFs annotated with INFO fields like `GENE=` and `DIPLOTYPE=` work best.\n"
            "- **Privacy**: Processing happens locally in this app session."
        )

    if not uploaded:
        st.info("Upload a `.vcf` file to view the genetic profile and risk assessment.")
        if st.button("Sample VCF se try karein"):
            st.warning("Demo/sample VCF feature abhi uplabdh nahin hai.")
        return

    if getattr(uploaded, "size", None) is not None and uploaded.size > MAX_UPLOAD_BYTES:
        st.error(f"File too large: {uploaded.size / (1024 * 1024):.2f}MB. Max allowed is {MAX_UPLOAD_MB}MB.")
        return

    try:
        with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
            tmp.write(uploaded.getvalue())
            tmp_path = tmp.name

        diplotypes = parse_vcf(tmp_path)
    except Exception as e:
        st.error(f"Could not parse the VCF: {e}")
        return
    finally:
        try:
            if "tmp_path" in locals() and os.path.exists(tmp_path):
                os.unlink(tmp_path)
        except Exception:
            pass

    left, right = st.columns([1.2, 1.0], gap="large")

    with left:
        st.subheader("Genetic Profile")
        profile_df = _as_gene_profile_df(diplotypes)
        st.dataframe(profile_df, use_container_width=True, hide_index=True)

    with right:
        status, message = assess_drug_safety(drug, diplotypes)
        render_risk_card(drug, status, message)


if __name__ == "__main__":
    main()

