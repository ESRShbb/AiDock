# AiDock — Phase 1 experimental preview

## All retained poses as receptor–ligand complexes

Version0.1.0a5 adds a standalone text-only export, separate from the unchanged
seven-file results bundle and `present` outputs. A supported bound-derived bundle
requires its exact same-run `receptor_derived.pdb` and preparation manifest. RDKit
reads the retained SDF; no ProLIF, PyMOL, docking or preparation is used to export.

```sh
aidd-docking export-complexes --bundle run/results \
  --receptor run/preparation/receptor_derived.pdb \
  --preparation-manifest run/preparation/preparation_manifest.json \
  --output fresh-delivery/structures/ligand/complexes.pdb
```

The owned output parent must already exist; the output must be new and outside
`results/`. The command prints a JSON audit receipt. Python uses the identical
`aidd_docking.presentation.export_complexes(bundle, receptor, output,
preparation_manifest=manifest)` function and returns that receipt.

Normal customer handoff includes this file alongside byte-identical `poses.sdf`
and `scores.csv`; retroactive export is optional for retained analysis. Keep the
established three delivery-folder names, copy an old delivery only to a fresh
sibling, and never overwrite the old zip, figures, sessions, scores or molecular
files. Follow the single [Agent workflow](skills/aidock/SKILL.md#all-pose-complex-file-for-customer-handoff)
for permissions, exact bindings, receipt review and byte-preserving migration.
Strict/source-only receipts remain unsupported for this bound-derived reader;
disclose that gap without relabeling a source or re-preparing/redocking.

MODEL k corresponds to retained rank k/score in CSV; actual1..20 states are
preserved, including failed/not_assessed QC. Open the file in a molecular viewer
and use its state selector; in PyMOL, state arrows or `frame k`. This is a rigid
docking pose series, **not MD**. Verify every state, not only rank1. SDF remains
authority for ligand graph, bond orders, charge, isotope and stereo. Symmetric
ligand-only CONECT occurs once after the final model; viewers may still infer
proximity bonds, which are not asserted interactions. Receptor atom bytes and
occupancies remain source data; ligand occupancy1.00 is a format placeholder.
Mapped heavy/H coordinates follow each same-rank PDBQT; merged carbon-bound H
coordinates come from SDF, with separate counts in the receipt.

All models use identical atom identities and ordered receptor boundaries. Valid
unique TER serials are retained; a colliding boundary serial alone is reassigned
deterministically in the display file and recorded with old/new/endpoint/reason,
separate from immutable source hashes and atom maps. Actual atom collisions,
ambiguous boundaries, nonfinite/unrepresentable PDB values and size>64 MiB refuse.
The complete file is validated/fsynced in a temporary inode before exclusive
atomic publication; it never replaces an existing target. No scientific or
release acceptance follows from a successful text export.

## Fresh Agent start (offline source/sdist)

Read [skills/aidock/SKILL.md](skills/aidock/SKILL.md), the **single authoritative
operator workflow**, from the extracted source release matching the installed
distribution. Open it with the Agent's normal local file reader; no particular
provider is required. It links the blank decision worksheet/v2 template and
covers preflight, supported modeling judgment, hash-bound handoff, plan/authorized
inputs/run, present/reopen and receipt review under one up-front scope. The skill
may propose a stage; it cannot grant its permission. Pip does **not** automatically
install/register an Agent skill; retain matching sources for offline access.

[BRD4 public quickstart inputs](examples/agent-handoff/BRD4_PUBLIC_INPUTS.md)
provide official endpoints/accepted input hashes, not filled receptor decisions.
P38 is **retained-only same-version regression**: anonymous retrieval of its
exact separate ligand authority was not demonstrated. Do not describe two
public quickstarts or treat this source candidate as a completed case/release.
Source candidate version is0.1.0a5; a built artifact, clean Linux installation
and same-wheel case delivery are separate pending gates. No install, execution or release permission
comes from these instructions.

## 0.1.0a5 core alpha candidate: advisory preflight first

[Local repair geometry](docs/REPAIR_GEOMETRY.md) describes planned terminal OXT,
stock-first conditional sidechain recovery, provisional added-atom QC and legacy
evidence replay. Software and installed-wheel native acceptance remain pending.

This source tree targets **0.1.0a5** and derives from the hash-verified development
candidate. A source version string is not an installed or accepted wheel. The
matching wheel/sdist must be built and independently checked before use as a
release artifact; no public release or same-wheel case acceptance is claimed here.
The installation instructions below describe the established separate-dependency
workflow; do not confuse an existing a2 installation with this candidate.

Before a full execution configuration exists, inspect a raw complex and explicit
reference using the installed candidate command (once independently built):

```sh
aidd-docking preflight --complex complex.pdb --model 1 --chain A \
  --reference-chain A --reference-number 1 --reference-name EAM \
  --authority-sdf authority_ideal.sdf
```

Repeat `--chain` for each selected protein chain. Use `--reference-insertion`
and `--reference-altloc` explicitly when present; blank defaults mean blank,
never “first match.” The authority defines the reference graph/stereo. Original
selected reference atoms define geometry; this role need not be the eventual
docking ligand. `--padding` is fixed at 6.0 A in this advisory interface.
Default stdout is only JSON (`aidd-preflight-v1`); `--format text` gives readable
evidence and decisions instead. Exit 0 means no blocker detected, **not approval**;
2 means blocked, review required or incomplete; 1 means invocation/IO/internal
error. Errors go to stderr. No run directory, process, Vina probe, conformer
generation, preparation or executable config is produced.

Python uses the same read-only implementation:

```python
from aidd_docking.entry import preflight
report = preflight("complex.pdb", model=1, chains=["A"],
    reference={"chain":"A", "number":"1", "insertion":"", "name":"EAM"},
    reference_altloc="", authority_sdf="authority_ideal.sdf")
```

Independent ligand, component, connectivity, receptor and raw-site checks run
together. Failed prerequisites explicitly leave mapping/site-bound diagnosis
`NOT_ASSESSED`. A protein-only diagnostic view is not a cleaned runnable
receptor. PDB element columns accept canonical/uppercase spellings of known symbols
without atom-name guessing; SDF syntax and molecular capability guards are unchanged.
Backbone continuity uses declared conformers and shared blank records, or all
compatible unselected pairs; mixed/unknown evidence remains review-required.
A format refusal concerns representation/required fields, not a modeling choice.
Actionable review findings instead identify observed alternatives or missing
state/input evidence; do not silence them by changing spelling or thresholds.
For lower-level repair plans, pass declared `altloc_choices` to
`diagnose_receptor` before assembling decisions/segments. Plan readiness alone
is not preparation, docking or delivery acceptance.
Missing N/CA/C/O is `REPAIR_BACKBONE` and needs another supported
method; a missing sidechain is a specific review decision. Metals/LINK, CIP
budget exhaustion and >30 A site edges remain blockers. Do not shrink a box,
remove a component or truncate a receptor to make this report pass.

Seven-membered SSSR rings have one narrow supported path: supplied trusted 3D,
no ring >=8, each seven-ring orthofused at exactly two atoms/one bond to every
intersecting ring, at least two distinct five/six-ring fusion partners, and at
most two non-fused sp3 ring atoms. Spiro/bridged/unverified patterns and
SMILES/2D generation remain unsupported. This subset is **not a rigidity
theorem**: the supplied pucker stays fixed; no pucker sampling is done. New
preparation manifests carry checked optional `ligand_ring_conformation` and a
warning. Old manifests without it stay readable. The CIP algorithm and its
100000-iteration limit, 15–30 A box policy, scoring and all QC thresholds are
unchanged. A declared stereo mismatch fails; an independently declared valid R
enantiomer is not forbidden just for being R.

Read-only diagnostics do not approve a model or authorize a job. Operate only
within the stages and finite attempt budget in the actual dispatch; unsupported
chemistry and failed QC remain refusals rather than automatic rescue paths.

AiDock prepares a protein and a small molecule for **known-pocket, rigid-receptor** docking with external AutoDock Vina 1.2.7. It delivers ranked coordinates, scores and optional pose-specific PyMOL figures/sessions. It does not predict an unknown pocket or establish binding affinity. The API is provisional; method validation and product recommendation are not claimed.

Repository name: AiDock. Python distribution: aidd-docking. Import: aidd_docking. Console command: aidd-docking. Use a noneditable release wheel with separately provisioned scientific dependencies, not pip-only extras. Linux x86-64 is the acceptance target. No external executables or dependency environments are redistributed.

## Linux x86-64 offline-wheel installation
Set SRC to this extracted source tree and WHEEL to the absolute release wheel path. Pick two fresh prefix paths DOCK and PRES. MEEKO must be the separate Meeko 0.8.0 wheel with SHA256 38e73da7f0b11f7f8f0bfb2c481ccd148b8dfb9957522655b5cb0c4f6d68d1d6. VINA must be the official Linux x86-64 1.2.7 executable with SHA256 f31f774f723bba7bbe6e9d1c47577020eea9a8da16424284c043d22593570644; a version banner alone is insufficient. Obtain these separately; no software is downloaded by the docking workflow.

    unset PYTHONHOME PYTHONPATH; export PYTHONNOUSERSITE=1
    micromamba create -y -p "$DOCK" -f "$SRC/environment/docking-linux-64.explicit"
    micromamba create -y -p "$PRES" -f "$SRC/environment/presentation-linux-64.explicit"
    for P in "$DOCK" "$PRES"; do
      "$P/bin/python" -m pip install --no-index --no-deps "$MEEKO" "$WHEEL" || exit 1
      "$P/bin/python" -m pip check || exit 1
    done

Use the activated docking prefix for plan/check-vina/run and the presentation prefix for present/figure. See DATA.md before trying the following example. Report problems to the release maintainer with package version, platform and error; do not submit confidential structures.

## Retained-only P38 regression example (not the public quickstart)
Place the exact reference complex and authoritative ligand next to examples/single-entry/p38.toml; this config binds both files by SHA256. Keep the no-execute template. From a clean work directory copy the three files, then use the installed CLI:

    aidd-docking plan --config p38.toml --run-dir run
    aidd-docking check-vina --executable /absolute/path/to/vina

After reviewing the modeled states and box, make a separate approved.toml with allow_execute=true and the same absolute executable under [vina]. Use a new run directory:

    aidd-docking run --config approved.toml --run-dir run

See run/results/scores.csv and poses.sdf in the same directory. In the separate presentation environment, with the same wheel:

    aidd-docking present --bundle run/results --receptor run/preparation/receptor_derived.pdb --output presentation
    python -m aidd_docking.presentation.figure --presentation presentation --rank 1 --output figure-r1

Read figure-r1/caption.txt with composed.png; open Overview/Pocket in scene.pse. The example retains zero-occupancy modeled atoms including pocket residue ARG173: not experimentally observed contacts. Missing labels are disclosed; unassessed interactions are not absent. Reference-free RMSD is not assessed.

**Staging status:** exact public example supply and final-wheel independent Linux acceptance pending. Not a published release.
