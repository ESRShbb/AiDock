"""Public review layer for docking artifacts.

Thin package on purpose: importing it must not pull engines, private trees,
or heavy science dependencies (rdkit / posebusters / prolif / pymol / plip /
Bio / gemmi). Submodules are imported explicitly by callers.

The layer now covers the ``ReviewArtifactBundle`` wire contract and its
verification, the Rigid pose source, target profile initialization, the
reviewer skeleton, the claim boundary, and the coordinate / interaction /
pose-materialization provider seams.

No default QC backend is selected: every stage without an injected provider is
``NOT_ASSESSED``, which holds the verdict at ``INCONCLUSIVE``. The explicit
optional ``prolif_provider`` submodule supplies bounded heavy-geometry interaction
facts only; it is never imported or selected here. There is no
scene module, profile init never invents a residue anchor, a SMARTS anchor,
a pass requirement, a structure-activity reading or a binding-mode
conclusion, and a review verdict never changes an engine's
method-validation status.
"""

from __future__ import annotations

__all__: tuple[str, ...] = ()
