"""Optional local demo. Install with `pip install -e '.[demo]'` and run `streamlit run src/grokbiome/demo_streamlit.py`."""

from __future__ import annotations

import tempfile
from pathlib import Path

import streamlit as st

from grokbiome.annotate import annotate_profile
from grokbiome.culturomics import load_library
from grokbiome.parsers import read_profile
from grokbiome.report import to_markdown
from grokbiome.traits import load_traits


def main() -> None:
    st.title("grokbiome")
    st.caption("Offline name matching against the culturomics library. Not for clinical decision-making.")
    upload = st.file_uploader("Taxonomic profile (TSV)", type=["tsv", "txt", "csv"])
    if upload is None:
        st.write("Columns: `taxon` and `abundance`. Synonyms such as Fournierella massiliensis resolve to the current name.")
        return
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / upload.name
        path.write_bytes(upload.getvalue())
        result = annotate_profile(read_profile(path, None), load_library(), load_traits(), offline=True)
    abundance = result["culturomics_abundance"]["fraction_of_abundance"]
    st.metric("Abundance in culturomics taxa", "unknown" if abundance is None else f"{abundance:.1%}")
    st.markdown(to_markdown(result))


if __name__ == "__main__":
    main()
