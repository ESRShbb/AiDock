# Local heavy-atom repair (core alpha0.1.0a5)

The existing approved-plan transaction and native `PDBFixerAdapter` remain the
only execution path. Plan/import/preflight do not execute repair. No new config,
state inference, loop generation, receptor cache or public API is introduced.

Missing sidechain atoms still use inspected stock PDBFixer1.12.0/OpenMM8.6.1
first, with the original seed/CPU policy and stock conditional internal dynamics.
This is not a zero-dynamics replacement or a separate dynamics opt-in. Observed
atoms remain fixed; existing0.001 A serialization tolerance is unchanged. Do not
restore original XYZ to conceal builder movement. No additional whole-protein
minimization, force field, rotamer library, pH selection or dependency patch.

## Planned OXT

The exact stock missing-atom inventory must equal the approved additions.
Terminal additions are then cleared from stock placement. When only OXT is
missing, stock `addMissingAtoms` is not called (inventory construction still is).
Each planned OXT uses the observed CA/C/O exterior unit-vector bisector with
C–OXT1.255 A. Degenerate/collinear anchors refuse. Source CA/C/O are untouched;
OXT is written in its original residue with a distinct serial and occupancy1.

`oxt_roles` distinguishes the last observed source chain residue
(`chain_terminus`) from an internal explicitly reviewed `charged_fragment_end`.
Neither role proves that a biological terminus was experimentally resolved.
Both preserve the approved charged-end state and all missing-loop caveats.

## Conditional sidechain recovery

Only residues with defective newly added sidechain atoms enter recovery. Clean
stock placements are retained. The missing names must form one connected heavy
subgraph with exactly one observed attachment A and a nondegenerate observed
G–P–A frame. Ring tails are connected subgraphs; an internal missing bridge or
multiple attachments refuse. The already loaded standard PDBFixer template is
mapped by a right-handed frame anchored at the exact observed A. No download or
new template chemistry is permitted.

Evaluate exactly12 rigid rotations about P–A (0,30,…330 degrees). Each goes
through the same added-geometry checker. Among valid candidates maximize minimum
heavy-atom clearance over nonbonded same-residue and other-residue atoms, with
the lowest index on arithmetic ties within1e-9 A (far below PDB precision).
Nothing is accepted if all candidates fail. Pair measurements in initial QC and
the scan share a5,000,000-work cap; no coarse retry or relaxed guard. A final
check uses serialized PDB coordinates. Coupled/multiple-residue relaxation is
unsupported; a remaining defect blocks the transaction with
`REPAIR_NEW_GEOMETRY`, rather than returning a clean receptor claim.

## Provisional QC

Only terms involving at least one addition are checked, using existing frozen
`_model_topology.TOPOLOGY` bonds and alpha/beta stereocenter authority. These
are gross chemistry-aware engineering guards, not validated universal safety:

| Term | Bound |
|---|---|
| All named covalent bonds, including ring closures |1.10–1.95 A|
| C–OXT |1.15–1.40 A|
| Explicit declared SG–SG |existing1.5–2.5 A disulfide bound|
| Bond angles |85–145 degrees|
| CA–C–OXT / O–C–OXT |100–140 degrees|
| OXT out of observed CA/C/O plane |at most20 degrees|
| Nonbonded same-residue heavy pairs (including1,3) |at least1.80 A|
| Nonbonded inter-residue heavy pairs |at least1.50 A|
| Touched alpha / ILE,THR beta center |template handedness; absolute signed volume at least0.05 A³|

Direct covalent neighbors (including reviewed peptide/disulfide edges) are not
nonbonded clashes. The separate explicit SG–SG bond range preserves legitimate
sulfur chemistry. A1.91 A inter-residue polar contact is not a2 A overlap failure.
Observed-only geometry is not retroactively assessed. Standard3D molecular,
Meeko mapping and all existing preparation checks still apply.

## Metadata / retained evidence

New native execution identifies `pdbfixer-standard-heavy-atoms-v2` and records
frozen geometry bounds, OXT roles, placement-only `pdbfixer_invoked`, separate
`pdbfixer_constructed`, stock output SHA, initial violations after deterministic
OXT but before recovery, recovered residue IDs, template-coordinate digests,
observed anchors and every scan candidate/selected index. Stock conditional
dynamics remain possible/steps unknown whenever stock placement runs; otherwise
control flow establishes no placement/dynamics. Intermediate stock-output hashes
and scan observations are retained execution claims, not authentication. Final
geometry/identity/state/report are independently recomputed on replay without
PDBFixer/OpenMM. Source/manifest hashes retain their existing integrity meaning.

Exact historical `pdbfixer-standard-heavy-atoms-v1` settings remain accepted with
their original checks and report bytes; old derivatives do not gain v2 geometry
or execution provenance. Policy/plan schema fields and old digests are unchanged.
Coordinate-only/new custom-adapter validation applies new QC to additions.

Software/mock success, installed-wheel native receptor acceptance, subsequent
docking/delivery, method validation and biological interpretation remain separate.
Independent public receptor validation and identical derivative/PDBQT hashes are
required before any separately authorized downstream lane. Use the same original
source/plan/site through the standard entry per lane; never transplant a derivative
as a new strict source or hide its repair history. This source is not released.
