# Turn preflight findings into a reviewed plan

Use this reference when the user delegates known-pocket, rigid, dry docking and provides no conflicting modeling requirements. It does not change supported chemistry or grant permission. Follow explicit user requirements first. The no-execute plan is a checkpoint. If the user requested a full docking job, advance to the authorized run and result delivery once the checks in the main skill pass. For review-only or plan-only scope, stop at the requested boundary. For inputs-only scope, stop after authorized inputs; never launch docking. A successful plan cannot override an unresolved worksheet decision.

1. Separate tool verdicts from modeling work. An explicit unsupported or invalid-input finding is a stop for that route. A review-required finding is a task: investigate it and write down its resolution, not a request to ask automatically. Missing evidence is not a pass.
2. Preserve PASS findings and bind the exact sources. Check meaningful review findings against the raw source and site-bound report. Use one decision row per meaningful exception; group only verified equivalent routine items. Each row names the source evidence, choice, rationale, remaining uncertainty and existing config field.
3. For alternate conformers compare affected atoms, actual box (and attention buffer), observed reference, retained components, contacts and clashes. Compare coupled conformers jointly and check adjacent peptide continuity. For an exploratory single model, use the pocket-alternatives guidance below. Ask one focused question if the evidence does not support any working choice for the user's question. For truly equivalent remote choices use the declared deterministic tie convention. Inside the attention buffer, distance or label alone does not justify a choice; prefer an evidence-supported local alternative, otherwise ask.
4. Dry receptor is an explicit modeling assumption. Distinguish cosolvents from essential or linked components and inspect observed possible water-mediated contacts. If the task is an exploratory dry baseline, record what the model intentionally omits and restrict interpretation. If the user needs those interactions represented, or an essential component is unsupported, stop rather than strip it silently.
5. Check source evidence for supported atom-only repairs, observed occupancy and continuity, termini, ionization and disulfides. For a diagnosed fragment break, use the decision below. Use the existing supported state preset only after review; explicitly record exceptions and uncertainty. Never assume that every residual uncertainty warrants a user question; ask when resolving it would change the requested model in a meaningful way and the evidence is insufficient.
6. Write the existing worksheet and fill the existing no-execute TOML by hand from recorded decisions. Keep allow_execute=false. Copy frozen backend policy fields verbatim from the public template, including exact provenance strings; do not paraphrase them. Check actual plan exit, blockers, confirmations, selector and box. If any consequential decision remains unresolved, retain an incomplete worksheet; do not invent a complete TOML or a successful plan. Where execution is authorized and there are no unresolved blockers, follow the main skill to freeze inputs and use one separately scoped derivative without changing chemistry or geometry.

## Actual docking ligand stereo

In cross-docking, the reference preflight's ligand axis describes the **reference authority** (e.g. OHT defines the 3ERT pocket), not a separately supplied docking ligand (e.g. EST). For a trusted 3D single-record SDF, run this read-only check with the installed docking Python and the actual submitted file:

```sh
python - EST_ideal.sdf <<'PY'
import hashlib, json, sys
from pathlib import Path
from aidd_docking.preparation.sdf_format import normalize_sdf_format
from aidd_docking.preparation.ligand import inspect_ligand
path = Path(sys.argv[1])
raw = path.read_bytes()
data, _ = normalize_sdf_format(raw)
record = inspect_ligand(data, "sdf_3d_trusted")
print(json.dumps({"file": str(path), "source_sha256": hashlib.sha256(raw).hexdigest(),
                  "stereo_method": record.stereo_method["method"],
                  "stereo": record.stereo}, indent=2))
PY
```

Bind the original file hash and reported method and source-index keys to the actual ligand's state; do not renumber them or copy the reference map. Compare against the intended ligand and parsed configuration before freezing. If diagnosis fails, configuration disagrees, or intended stereo is unclear, resolve the identity/state rather than guessing, clearing the map or changing the method until it passes. This does not change complex-reference redocking or verify experimental absolute stereochemistry.

## Exploratory pocket alternatives

Equal occupancy is neither a veto nor a preference for label A. Where a single exploratory receptor was requested, compare complete deposited alternatives, coupled neighbors, peptide continuity, clashes and plausible dry-site contacts. B factors can add context but do not establish population or correctness. Choose a chemically defensible working model **before scores**; enter exact residue labels in `repair.altloc_choices`, not a mixture of atoms from competing alternatives. The two choices need not be equivalent for a conditional single-model run. If none is defensible, the required chemistry or pocket geometry is unresolved, or the question requires identifying the definitive state, report the specific gap. Do not silently run a second model.

In the handoff state which alternative was chosen, the evidence, what contacts change in the untested alternative and that the poses depend on this choice. Passing pose QC or computing RMSD does not mean the highest-ranked pose is close to the crystal or establish that the chosen conformer caused the ranking.

## Fragment breaks: choose a supported model

1. Confirm the break from sequence/missing records, TER records and observed
   flanks. Record the missing interval (or what is unknown) and the observed
   fragments. Inspect flanks against the actual box and observed site-reference
   atoms and check what is known about the missing segment's role. Report the
   distances as distances to observed atoms only. Neither distance nor the box
   boundary alone resolves a missing segment's effect.
2. Continue without a separate approval when positive structural evidence
   supports the observed-fragment approximation for this question. Identify
   which observed atoms define the relevant pocket features and why they
   suffice despite the gap. Check each artificial charged end and planned OXT
   for plausible effects on contacts, electrostatics and pocket shape. A
   supported endpoint template is not evidence of a benign pocket effect.
   If the missing feature or endpoint effect remains materially uncertain,
   stop before execution; absence of coordinates is not evidence of absence. Use the existing
   `pocket_aware` path, explicitly record the supported charged fragment
   endpoints and required atom-only completions, and leave missing residues
   unmodeled. Put the rationale in the worksheet and `repair.reason`; record
   in `limitations` what the gap and endpoint treatment leave uncertain.
   Distinguish added endpoint atoms from loop reconstruction.
3. If evidence instead indicates that the gap could remove a feature central
   to this job (for example, a known ligand contact or required pocket wall),
   look for a more complete experimental input when retrieval is within scope.
   Check receptor/site identity, state and suitability before proposing it.
   Never silently swap an explicitly requested structure. Use a replacement
   only if the choice is within scope and start again from its actual source
   and site bindings. If a reliable model remains unavailable, explain the
   missing feature and ask one focused question or request a suitable structure.
   AiDock's atom-only repair does not reconstruct loops or independently cap
   breaks. An externally modeled receptor would be a separate reviewed input,
   not a repair claimed by this workflow.

Acceptance examples: a supported observed-fragment case under full-job scope
should reach verified pose delivery without a new question about the break.
An unsupported connectivity finding must not lead to execution. A consequential
unresolved local tie or missing site-defining segment must stop with the
concrete unresolved choice. A plan, successful preparation or completed run is
not method validation.

### One distal C-terminal N-only stub

Use `omit_distal_incomplete_terminal_stub_v1` only in site-first original-complex intake with
`repair.mode = "pocket_aware"`, a selected observed ligand, and a confirmed fixed box. Review
the deposited construct sequence, terminal function, assembly interfaces, and any chemical
components first. Record the evidence supporting each determination. Choose this option only after
resolving material unknowns on all three axes. Use the following declaration fields.

```toml
[repair.projection]
policy = "omit_distal_incomplete_terminal_stub_v1"
residue = "A:168"
reviewed_by = "agent-or-reviewer"
role_evidence = "Record the source supporting absence of a terminal functional role"
assembly_evidence = "Record the assembly and interface evidence reviewed"
component_evidence = "Record the source and treatment of observed components"
```

The policy supports a single N-only residue at the end of the observed chain and a
complete peptide-linked neighbor. A recorded entirely missing terminal tail can follow the
stub. On the selected chain and model, the observed residues and any REMARK 465 terminal
extensions must map contiguously to SEQRES. Contradictions or internal gaps block this route.
The scoring model leaves the recorded missing residues unmodeled.

For each additional non-water component, supply the exact `complex.exclude_residues` intake
exclusion and a matching entry under `repair.projection.component_exclusions`. Each
entry requires an `instance` with chain, number, insertion and name, a
`decision = "exclude_nonessential_noncovalent"`, and `evidence` supporting that determination.
A metal, special connectivity, an essential or unresolved component, or an ambiguous mask
or neighbor requires a separate route. The 8 Å clearance outside the actual box applies to the omitted N and the new endpoint, including added
and serialized atoms. It is an engineering threshold. An ineligible declaration blocks with its
reason. Omit the table to use the existing strict or atom-completion behavior.

Plan records the decision and charged endpoint without running preparation. Preparation retains the
original complex and the selected observations. `receptor_derived.pdb` and `receptor.pdbqt` are the
scoring representations. `receptor_projection_map.json` binds the omission, original coordinates,
retained correspondence, recorded unobserved tail, per-instance exclusions, artificial endpoint,
companion additions, and charge check. Results,
presentation, and multi-model export use the checked scoring receptor and carry the omission note.
