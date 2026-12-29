"""Measure what a trained density functional learned, against the Kohn-Sham calculation it replaces.

    python -m probe.run gdb_14            one report for one molecule
    python -m probe.library gdb_14 ...    can the learned part be written down as a library of atoms?
    python -m probe.collect               one table over the molecules in geometries/index.json

See README.md for what is measured and docs/methods.md for how.
"""
# First of all, because it sets DFT_MODELS and DFT_DATA if they are not set. Otherwise mldft 0.0.2 sets them on import
# from a .env file inside the package, to folders that exist only on a developer's machine.
from probe import paths  # noqa: F401
