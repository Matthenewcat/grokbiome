# Contributing

grokbiome is a scientific reference tool. Additions should stay reproducible and should not invent taxonomy.

## Development

```bash
python -m pip install -e ".[dev]"
ruff check src tests scripts
pytest
```

Tests run offline. Do not put an API key in CI. `GROKBIOME_OFFLINE=1` is the expected mode for automated checks.

## Culturomics records

- Do not add a species, accession, type strain, or DOI that you have not opened in NCBI, LPSN, or the paper.
- Leave unknown fields as JSON `null`.
- Do not commit the curator workbook. It contains internal catalogue identifiers. `scripts/refresh_culturomics.py` reads it locally and writes only public fields.
- Do not bulk-download LPSN HTML. Use the LPSN API (`LPSN_API_TOKEN`) or cite an individual page you actually read.
- Genome FASTA files stay outside the git tree. Use `scripts/fetch_genomes.py`.

## Grok

Prompts must tell the model to say `unknown` rather than guess, and must not ask it to compute abundances or resolved-by-culturomics percentages. Those numbers are produced by the deterministic code.
