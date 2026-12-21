# E. coli Resistome Explorer

An interactive bioinformatics dashboard exploring CARD/RGI
resistance-associated matches in E. coli K-12 MG1655.

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Scientific limitations

- CARD/RGI matches are computational predictions.
- No phenotypic antimicrobial susceptibility testing was performed.
- Protein variant matches require independent validation.
- The reference genome is a laboratory strain, not a clinical isolate.
