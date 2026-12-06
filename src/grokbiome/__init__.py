"""grokbiome: microbiome annotation with a culturomics reference and optional Grok narratives."""

__version__ = "0.0.0"


def __getattr__(name: str):
    if name == "annotate_profile":
        from grokbiome.annotate import annotate_profile

        return annotate_profile
    if name == "load_library":
        from grokbiome.culturomics import load_library

        return load_library
    if name == "CulturomicsLibrary":
        from grokbiome.culturomics import CulturomicsLibrary

        return CulturomicsLibrary
    if name == "resolve_16s":
        from grokbiome.resolve16s import resolve_16s

        return resolve_16s
    if name == "resolve_shotgun":
        from grokbiome.shotgun import resolve_shotgun

        return resolve_shotgun
    if name == "resolve_mags":
        from grokbiome.mags import resolve_mags

        return resolve_mags
    raise AttributeError(name)
