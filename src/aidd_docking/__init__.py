"""AIDD docking platform engineering preview; the root namespace stays thin.

Contracts and stage APIs live in their owning subpackages. The shared Python
entry is aidd_docking.entry.run; source-tree CLI usage is python -m aidd_docking.
Execution requires explicit authorization. No API stability, installed CLI,
chemical suitability, method validation or release acceptance is implied.
"""

__version__ = "0.1.0a5"

__all__ = ["__version__"]
