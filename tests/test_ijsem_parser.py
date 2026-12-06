"""Parser checks for IJSEM validation-list tables. No network."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "fetch_ijsem_validation_lists",
    ROOT / "scripts" / "fetch_ijsem_validation_lists.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)

XML = """<?xml version="1.0"?>
<article>
<table>
<tr><td>Name/authors</td><td>Proposed as</td><td>Nomenclatural type</td><td>Reference</td></tr>
<tr>
<td><italic>Neobacillus</italic> <italic>camarae</italic> Sarr <italic>et al</italic>. 2026</td>
<td>sp. nov.</td>
<td>Marseille-QA0830 (=CECT 31295=CSUR QA0830)</td>
<td><xref rid="R44">44</xref></td>
</tr>
</table>
<ref id="R44"><ext-link ext-link-type="doi">10.1007/s10482-026-02359-x</ext-link></ref>
</article>
"""


def test_validation_row_keeps_split_italics_and_strain():
    rows = MODULE.parse_names(
        XML,
        {
            "list_type": "validation",
            "list_number": "232",
            "doi": "10.1099/ijsem.0.007303",
            "date": "2026-11-30",
            "pmcid": "PMC13819379",
        },
    )
    assert len(rows) == 1
    assert rows[0]["name"] == "Neobacillus camarae"
    assert "CSUR QA0830" in rows[0]["type_strain"]
    assert rows[0]["effective_publication_doi"] == "10.1007/s10482-026-02359-x"
    tokens = MODULE._strain_tokens(rows[0]["type_strain"])
    assert "csurqa0830" in tokens
    assert "marseille-qa0830" in tokens
    assert "cect31295" in tokens
