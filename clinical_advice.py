"""
Generate pharmacogenomics-oriented clinical advice using OpenAI.

This is NOT a substitute for professional medical judgment.
"""

from __future__ import annotations

import json
import re
from typing import Any, Literal, TypedDict


class ClinicalAdvice(TypedDict):
    risk_level: Literal["Safe", "Toxic"]
    dosage_recommendation: str
    biological_explanation: str


SYSTEM_PROMPT = (
    "You are a Pharmacogenomics Expert. "
    "Given a gene, a variant (or diplotype/phenotype), and a drug, you will produce "
    "practical medication safety guidance grounded in known pharmacokinetics/pharmacodynamics. "
    "Return ONLY a JSON object with keys: "
    "risk_level (exactly 'Safe' or 'Toxic'), dosage_recommendation (string), "
    "biological_explanation (string of exactly 2 sentences)."
)


def _coerce_two_sentences(text: str) -> str:
    s = " ".join(str(text).strip().split())
    if not s:
        return (
            "Mechanism could not be determined from the provided inputs. "
            "Please consult CPIC/DPWG guidance and clinical context."
        )

    # Rough sentence split; keep punctuation with sentence.
    parts = re.split(r"(?<=[.!?])\s+", s)
    parts = [p.strip() for p in parts if p.strip()]

    if len(parts) == 1:
        return parts[0].rstrip() + " " + (
            "Overall risk depends on exposure changes driven by altered enzyme/transporter activity."
        )
    if len(parts) == 2:
        return f"{parts[0]} {parts[1]}"
    return f"{parts[0]} {parts[1]}"


def get_clinical_advice(gene: str, variant: str, drug: str) -> ClinicalAdvice:
    """
    Call the OpenAI API to obtain pharmacogenomics clinical advice.

    Requirements:
      - Set env var OPENAI_API_KEY
      - Install dependency: openai
    """
    from openai import OpenAI

    client = OpenAI()

    prompt = (
        "Return clinical advice for the following inputs.\n"
        f"Gene: {gene}\n"
        f"Variant/Diplotype/Phenotype: {variant}\n"
        f"Drug: {drug}\n"
        "\n"
        "Constraints:\n"
        "- risk_level must be exactly Safe or Toxic.\n"
        "- biological_explanation must be exactly 2 sentences.\n"
    )

    schema = {
        "name": "clinical_advice",
        "schema": {
            "type": "object",
            "additionalProperties": False,
            "properties": {
                "risk_level": {"type": "string", "enum": ["Safe", "Toxic"]},
                "dosage_recommendation": {"type": "string"},
                "biological_explanation": {"type": "string"},
            },
            "required": ["risk_level", "dosage_recommendation", "biological_explanation"],
        },
        "strict": True,
    }

    resp = client.responses.create(
        model="gpt-4.1-mini",
        input=[
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": prompt},
        ],
        response_format={"type": "json_schema", "json_schema": schema},
    )

    raw = resp.output_text
    data: Any = json.loads(raw)

    risk_level = data.get("risk_level")
    if risk_level not in ("Safe", "Toxic"):
        risk_level = "Toxic"

    dosage_recommendation = str(data.get("dosage_recommendation", "")).strip()
    if not dosage_recommendation:
        dosage_recommendation = "Consult CPIC/DPWG guidance and consider therapeutic drug monitoring if available."

    biological_explanation = _coerce_two_sentences(data.get("biological_explanation", ""))

    return {
        "risk_level": risk_level,
        "dosage_recommendation": dosage_recommendation,
        "biological_explanation": biological_explanation,
    }

