# PharmaGuard (Streamlit)

PharmaGuard is a simple Streamlit app that uploads a `.vcf` file, shows a parsed pharmacogenomics genetic profile, and displays a drug-specific **Risk Assessment**.

## Run

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Notes

- Best results come from VCFs annotated with INFO fields such as `GENE=` and `DIPLOTYPE=`, which `vcf_parser.py` can extract into gene → diplotype calls.
- This project is for educational/demo use and is **not** a substitute for professional medical judgment.

